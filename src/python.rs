use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

mod asa;
pub mod core;
pub mod gpu;
pub mod gpu_assembly;
pub mod matrix;
pub mod pivot_sharded;
pub mod pivot_sorted;
pub mod types;
pub mod utils;

use core::{lower_from_condensed, rips_dm_sparse_with_callback_and_interval, rips_lower};
use matrix::dense::CompressedDistanceMatrix;
use std::sync::OnceLock;
#[cfg(feature = "parallel")]
use std::sync::{Arc, Mutex};
use types::RipsResults;

// pub mod ripser_old;
// use ripser_old::{
//     rips_dm, rips_dm_sparse,                            // High-performance versions
//     rips_dm_sparse_with_callback_and_interval, // Full-feature versions
//     rips_dm_with_callback_and_interval,
//     RipsResults,
// };

/// Birth, death, birth, death, ... for every dimension.
fn flat_pairs(by_dim: Vec<Vec<types::PersistencePair>>) -> Vec<Vec<f32>> {
    by_dim
        .into_iter()
        .map(|pairs| pairs.iter().flat_map(|p| [p.birth, p.death]).collect())
        .collect()
}

/// Convert RipsResults to Python dictionary matching original ripser.py interface
fn results_to_python_dict(py: Python, results: RipsResults) -> PyResult<Py<PyAny>> {
    let dict = PyDict::new(py);

    let births_and_deaths_by_dim = flat_pairs(results.births_and_deaths_by_dim);

    // Use flat cocycles format directly (compatible with original ripser.py)
    let cocycles_by_dim = results.flat_cocycles_by_dim;

    // Keep flat format as backup
    let flat_cocycles_by_dim = cocycles_by_dim.clone();

    dict.set_item("births_and_deaths_by_dim", births_and_deaths_by_dim)?;
    dict.set_item("cocycles_by_dim", cocycles_by_dim)?;
    dict.set_item("flat_cocycles_by_dim", flat_cocycles_by_dim)?;
    dict.set_item("num_edges", results.num_edges)?;

    Ok(dict.into())
}

/// Ripser implementation for dense distance matrices
///
/// Parameters:
/// - D: Lower triangular distance matrix as 1D array
/// - maxdim: Maximum dimension for persistent homology
/// - thresh: Distance threshold for Rips complex construction  
/// - coeff: Coefficient field (prime number)
/// - do_cocycles: Whether to compute representative cocycles
/// - verbose: Whether to show debug output
/// - progress_bar: Whether to show progress bar
/// - progress_callback: Optional Python callback function for progress reporting
/// - progress_update_interval: Progress update interval in seconds (default 3.0)
#[pyfunction]
#[pyo3(signature = (d, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_bar = false, progress_callback = None, progress_update_interval = 3.0))]
fn ripser_dm(
    py: Python,
    d: PyReadonlyArray1<f32>,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Py<PyAny>> {
    // The lower layout is an owned snapshot: PyReadonlyArray guards this borrow
    // but does not stop another Python thread from writing to the array once
    // the reduction has detached.
    let dist = lower_from_condensed(d.as_slice()?).map_err(PyValueError::new_err)?;
    let results = run_dense(
        py,
        dist,
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        progress_update_interval,
    )?;
    results_to_python_dict(py, results)
}

/// A square distance matrix as numpy holds it.
#[derive(FromPyObject)]
enum Square<'py> {
    Single(PyReadonlyArray2<'py, f32>),
    Double(PyReadonlyArray2<'py, f64>),
}

/// `ripser_dm` on a square matrix, of which the upper triangle is read. The
/// caller needs no second copy of the distances. The cocycles come back as
/// int64 arrays, under "flat_cocycles_by_dim" only.
#[pyfunction]
#[pyo3(signature = (d, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_bar = false, progress_callback = None, progress_update_interval = 3.0))]
#[allow(clippy::too_many_arguments)]
fn ripser_square(
    py: Python,
    d: Square,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Py<PyAny>> {
    fn lower<T: numpy::Element + Copy>(
        d: &PyReadonlyArray2<T>,
        single: impl Fn(T) -> f32,
    ) -> Result<CompressedDistanceMatrix<true>, String> {
        let view = d.as_array();
        let (n, columns) = view.dim();
        if n != columns {
            return Err("Distance matrix is not square".to_string());
        }
        if n == 0 {
            return Err("Distance matrix is empty".to_string());
        }
        match view.to_slice() {
            Some(s) => {
                CompressedDistanceMatrix::from_upper_triangle(n, |i, j| single(s[i * n + j]))
            }
            None => CompressedDistanceMatrix::from_upper_triangle(n, |i, j| single(view[[i, j]])),
        }
    }
    let dist = match &d {
        Square::Single(d) => lower(d, |x| x),
        Square::Double(d) => lower(d, |x| x as f32),
    }
    .map_err(PyValueError::new_err)?;
    let results = run_dense(
        py,
        dist,
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        progress_update_interval,
    )?;

    let dict = PyDict::new(py);
    dict.set_item(
        "births_and_deaths_by_dim",
        flat_pairs(results.births_and_deaths_by_dim),
    )?;
    let by_dim = PyList::empty(py);
    for cocycles in results.flat_cocycles_by_dim {
        let list = PyList::empty(py);
        for c in cocycles {
            list.append(PyArray1::from_iter(py, c.into_iter().map(i64::from)))?;
        }
        by_dim.append(list)?;
    }
    dict.set_item("flat_cocycles_by_dim", by_dim)?;
    dict.set_item("num_edges", results.num_edges)?;
    Ok(dict.into())
}

/// Run `job`, without the GIL unless it reports progress to Python.
///
/// A forked child inherits the state of rayon's global pool but not its
/// threads, and would wait for them forever. It gets a pool of its own.
fn compute<R: Send>(py: Python, attached: bool, job: impl FnOnce() -> R + Send) -> R {
    #[cfg(feature = "parallel")]
    if let Some(pool) = pool_after_fork() {
        return py.detach(|| pool.install(job));
    }
    if attached {
        job()
    } else {
        py.detach(job)
    }
}

/// The process that imported the module.
static FIRST_PROCESS: OnceLock<u32> = OnceLock::new();

#[cfg(feature = "parallel")]
fn pool_after_fork() -> Option<Arc<rayon::ThreadPool>> {
    static POOL: Mutex<Option<(u32, Arc<rayon::ThreadPool>)>> = Mutex::new(None);
    let me = std::process::id();
    if *FIRST_PROCESS.get_or_init(|| me) == me {
        return None;
    }
    let mut pool = POOL.lock().unwrap_or_else(|e| e.into_inner());
    if pool.as_ref().map(|p| p.0) != Some(me) {
        // The pool of a parent has no threads here either: never drop it.
        std::mem::forget(pool.take());
        *pool = Some((me, Arc::new(rayon::ThreadPoolBuilder::new().build().ok()?)));
    }
    pool.as_ref().map(|p| p.1.clone())
}

#[allow(clippy::too_many_arguments)]
fn run_dense(
    py: Python,
    dist: CompressedDistanceMatrix<true>,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<RipsResults> {
    let attached = progress_bar || verbose || progress_callback.is_some();
    let run = move || {
        rips_lower(
            dist,
            coeff,
            maxdim,
            thresh,
            do_cocycles,
            verbose,
            progress_bar,
            progress_callback,
            progress_update_interval,
        )
    };
    compute(py, attached, run).map_err(PyValueError::new_err)
}

/// Ripser implementation for sparse distance matrices (COO format)
///
/// Parameters:
/// - I: Row indices
/// - J: Column indices
/// - V: Values
/// - N: Matrix size
/// - maxdim: Maximum dimension for persistent homology
/// - thresh: Distance threshold for Rips complex construction
/// - coeff: Coefficient field (prime number)
/// - do_cocycles: Whether to compute representative cocycles
/// - verbose: Whether to show debug output
/// - progress_bar: Whether to show progress bar
/// - progress_callback: Optional Python callback function for progress reporting
/// - progress_update_interval: Progress update interval in seconds (default 3.0)
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (i, j, v, n, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_bar = false, progress_callback = None, progress_update_interval = 3.0))]
fn ripser_dm_sparse(
    py: Python,
    i: PyReadonlyArray1<i32>,
    j: PyReadonlyArray1<i32>,
    v: PyReadonlyArray1<f32>,
    n: i32,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Py<PyAny>> {
    let i_slice = i.as_slice()?;
    let j_slice = j.as_slice()?;
    let v_slice = v.as_slice()?;
    let n_edges = i_slice.len() as i32;

    // As in the dense path, NumPy readonly borrows do not exclude Python writers
    // after detach: work on copies.
    let rows = i_slice.to_vec();
    let cols = j_slice.to_vec();
    let values = v_slice.to_vec();
    let attached = progress_bar || verbose || progress_callback.is_some();
    let results = compute(py, attached, move || {
        rips_dm_sparse_with_callback_and_interval(
            &rows,
            &cols,
            &values,
            n_edges,
            n,
            coeff,
            maxdim,
            thresh,
            do_cocycles,
            verbose,
            progress_bar,
            progress_callback,
            progress_update_interval,
        )
    })
    .map_err(PyValueError::new_err)?;

    results_to_python_dict(py, results)
}

/// Refuse the removed neuron-distance null rather than silently applying it to ASA.
///
/// The old private API treated neurons as points and bypassed the caller's
/// timepoint selection, PCA and graph construction. It is intentionally not an
/// alias for the new API: the old arguments cannot identify that pipeline.
#[pyfunction]
#[pyo3(signature = (*_args, **_kwargs))]
fn shuffle_null_model(
    _args: &Bound<'_, pyo3::types::PyTuple>,
    _kwargs: Option<&Bound<'_, PyDict>>,
) -> PyResult<()> {
    Err(PyValueError::new_err(
        "The private neuron-distance shuffle API has been removed: its null \
         does not match ASA time-state persistence. Use \
         canns_lib.ripser.shuffle_null_model(X, num_shuffles, metric=..., \
         maxdim=..., thresh=..., coeff=...) for raw feature-column shifts and \
         row-distance Ripser. Complete ASA shuffles must use the companion \
         canns full-pipeline API instead. No pipeline= callback is accepted. \
         See docs/shuffle.md for migration and compatible canns versions.",
    ))
}

/// Register ripser functions to the provided Python module
///
/// This function is called from the main canns_lib module to register
/// ripser-specific functionality under the _ripser_core submodule.
pub fn register_functions(m: &Bound<'_, PyModule>) -> PyResult<()> {
    FIRST_PROCESS.get_or_init(std::process::id);
    m.add_function(wrap_pyfunction!(asa::fuzzy_union, m)?)?;
    m.add_function(wrap_pyfunction!(ripser_dm, m)?)?;
    m.add_function(wrap_pyfunction!(ripser_square, m)?)?;
    m.add_function(wrap_pyfunction!(ripser_dm_sparse, m)?)?;
    m.add_function(wrap_pyfunction!(shuffle_null_model, m)?)?;
    Ok(())
}
