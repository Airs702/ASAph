// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The Python module `asaph._core`. What callers see is in
//! python/asaph/__init__.py, which checks and converts their arguments.

// one argument per option of the Python function
#![allow(clippy::too_many_arguments)]

use crate::engine::{rips_dense, rips_sparse, Options, Progress};
use crate::matrix::DenseDistanceMatrix;
use crate::types::RipsResults;
use numpy::{PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::sync::OnceLock;
#[cfg(feature = "parallel")]
use std::sync::{Arc, Mutex};
use std::time::Duration;

/// A square distance matrix as numpy holds it.
#[derive(FromPyObject)]
enum Square<'py> {
    Single(PyReadonlyArray2<'py, f32>),
    Double(PyReadonlyArray2<'py, f64>),
}

/// The upper triangle of a square matrix, as a copy: `compute` runs without the
/// interpreter lock, and numpy does not keep another thread from writing to an
/// array that is being read. `ripser_condensed` and `ripser_sparse` copy their
/// input for the same reason.
fn upper_triangle<T: numpy::Element + Copy>(
    d: &PyReadonlyArray2<T>,
    single: impl Fn(T) -> f32,
) -> Result<DenseDistanceMatrix, String> {
    let view = d.as_array();
    let (n, columns) = view.dim();
    if n != columns {
        return Err("Distance matrix is not square".to_string());
    }
    if n == 0 {
        return Err("Distance matrix is empty".to_string());
    }
    match view.to_slice() {
        Some(s) => DenseDistanceMatrix::from_upper_triangle(n, |i, j| single(s[i * n + j])),
        None => DenseDistanceMatrix::from_upper_triangle(n, |i, j| single(view[[i, j]])),
    }
}

fn options(
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    callback: Option<Py<PyAny>>,
    interval: f64,
) -> PyResult<Options> {
    let progress_interval = Duration::try_from_secs_f64(interval)
        .map_err(|e| PyValueError::new_err(format!("progress_update_interval: {e}")))?;
    let progress = callback.map(|callback| -> Progress {
        Box::new(move |done, total, what| {
            Python::attach(|py| {
                // a display that fails must not cost the result
                let _ = callback.call1(py, (done, total, what));
            })
        })
    });
    Ok(Options {
        max_dim: maxdim,
        threshold: thresh,
        modulus: coeff,
        cocycles: do_cocycles,
        verbose,
        progress,
        progress_interval,
    })
}

/// Bars as rows of birth and death; a cocycle as rows of the vertices of a
/// simplex and its coefficient.
fn to_python(py: Python<'_>, results: RipsResults) -> PyResult<Bound<'_, PyDict>> {
    let dgms = PyList::empty(py);
    for bars in &results.births_and_deaths_by_dim {
        let flat = bars.iter().flat_map(|b| [b.birth, b.death]).map(f64::from);
        dgms.append(PyArray1::from_iter(py, flat).reshape([bars.len(), 2])?)?;
    }
    let cocycles = PyList::empty(py);
    for (dim, of_dim) in results.flat_cocycles_by_dim.iter().enumerate() {
        let list = PyList::empty(py);
        for c in of_dim {
            let flat = PyArray1::from_iter(py, c.iter().map(|&x| i64::from(x)));
            list.append(flat.reshape([c.len() / (dim + 2), dim + 2])?)?;
        }
        cocycles.append(list)?;
    }
    let dict = PyDict::new(py);
    dict.set_item("dgms", dgms)?;
    dict.set_item("cocycles", cocycles)?;
    dict.set_item("num_edges", results.num_edges)?;
    Ok(dict)
}

/// Run `job` without the interpreter lock.
///
/// A forked child inherits the state of rayon's global pool but not its
/// threads, and would wait for them forever. It gets a pool of its own, of one
/// thread if the system gives it no more.
fn compute(
    py: Python<'_>,
    job: impl FnOnce() -> Result<RipsResults, String> + Send,
) -> PyResult<Bound<'_, PyDict>> {
    let results = py.detach(|| {
        #[cfg(feature = "parallel")]
        match pool_after_fork() {
            Ok(None) => {}
            Ok(Some(pool)) => return pool.install(job),
            Err(_) => {
                let alone = rayon::ThreadPoolBuilder::new().num_threads(1);
                // An error means that an earlier call has done it: this thread
                // stays the pool of all that it calls.
                let _ = alone.use_current_thread().build().map(std::mem::forget);
            }
        }
        job()
    });
    to_python(py, results.map_err(PyValueError::new_err)?)
}

/// The process that imported the module.
static FIRST_PROCESS: OnceLock<u32> = OnceLock::new();

#[cfg(feature = "parallel")]
fn pool_after_fork() -> Result<Option<Arc<rayon::ThreadPool>>, rayon::ThreadPoolBuildError> {
    static POOL: Mutex<Option<(u32, Arc<rayon::ThreadPool>)>> = Mutex::new(None);
    let me = std::process::id();
    if *FIRST_PROCESS.get_or_init(|| me) == me {
        return Ok(None);
    }
    let mut pool = POOL.lock().unwrap_or_else(|e| e.into_inner());
    if pool.as_ref().map(|p| p.0) != Some(me) {
        // The pool of a parent has no threads here either: never drop it.
        std::mem::forget(pool.take());
        *pool = Some((me, Arc::new(rayon::ThreadPoolBuilder::new().build()?)));
    }
    Ok(pool.as_ref().map(|p| p.1.clone()))
}

/// From a square matrix, of which the upper triangle is read.
#[pyfunction]
#[pyo3(signature = (d, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_callback = None, progress_update_interval = 3.0))]
fn ripser_square<'py>(
    py: Python<'py>,
    d: Square<'py>,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let options = options(
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress_callback,
        progress_update_interval,
    )?;
    let dist = match &d {
        Square::Single(d) => upper_triangle(d, |x| x),
        Square::Double(d) => upper_triangle(d, |x| x as f32),
    }
    .map_err(PyValueError::new_err)?;
    compute(py, || rips_dense(dist, options))
}

/// From the upper triangle row by row, as `scipy.spatial.distance.pdist` gives
/// it.
#[pyfunction]
#[pyo3(signature = (d, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_callback = None, progress_update_interval = 3.0))]
fn ripser_condensed<'py>(
    py: Python<'py>,
    d: PyReadonlyArray1<'py, f32>,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let options = options(
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress_callback,
        progress_update_interval,
    )?;
    let dist = DenseDistanceMatrix::from_condensed(d.as_slice()?).map_err(PyValueError::new_err)?;
    compute(py, || rips_dense(dist, options))
}

/// From the entries (i, j, v) with i < j of a sparse matrix of n points; those
/// on the diagonal are the births of the points.
#[pyfunction]
#[pyo3(signature = (i, j, v, n, maxdim, thresh, coeff, do_cocycles, verbose = false, progress_callback = None, progress_update_interval = 3.0))]
fn ripser_sparse<'py>(
    py: Python<'py>,
    i: PyReadonlyArray1<'py, i32>,
    j: PyReadonlyArray1<'py, i32>,
    v: PyReadonlyArray1<'py, f32>,
    n: i32,
    maxdim: i32,
    thresh: f32,
    coeff: i32,
    do_cocycles: bool,
    verbose: bool,
    progress_callback: Option<Py<PyAny>>,
    progress_update_interval: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let options = options(
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress_callback,
        progress_update_interval,
    )?;
    let rows = i.as_slice()?.to_vec();
    let cols = j.as_slice()?.to_vec();
    let values = v.as_slice()?.to_vec();
    compute(py, move || rips_sparse(&rows, &cols, &values, n, options))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    FIRST_PROCESS.get_or_init(std::process::id);
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(ripser_square, m)?)?;
    m.add_function(wrap_pyfunction!(ripser_condensed, m)?)?;
    m.add_function(wrap_pyfunction!(ripser_sparse, m)?)?;
    Ok(())
}
