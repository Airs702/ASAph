//! Persistent cohomology of Vietoris-Rips filtrations.
//!
//! Up to dimension 2 the bars come from one pass over the edges, shortest
//! first: an edge is looked at together with the common neighbours of its two
//! ends, and one representative cocycle is kept for every class that is alive.
//! No column of the coboundary matrix is built. What this pass does not take
//! (higher dimensions, large primes, many edges of one length) goes through a
//! column reduction in the manner of Ripser. Both give the same bars and the
//! same cocycles, bit for bit. docs/METHOD.md explains the pass, README.md
//! says how to call it from Python.
//!
//! ```
//! use asaph::{rips_dense, DenseDistanceMatrix, Options};
//!
//! // The corners of a square, one after the other: sides 1, diagonals 1.5.
//! // The lengths are those of (1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2).
//! let lengths = vec![1.0, 1.5, 1.0, 1.0, 1.5, 1.0];
//! let square = DenseDistanceMatrix::from_lower_triangle(lengths)?;
//! let results = rips_dense(square, Options::default())?;
//! let loops = &results.births_and_deaths_by_dim[1];
//! assert_eq!(loops.len(), 1);
//! assert_eq!((loops[0].birth, loops[0].death), (1.0, 1.5));
//! # Ok::<(), String>(())
//! ```
//!
//! A report is a `Box`, as in 1.0.0:
//!
//! ```
//! use asaph::{rips_dense, DenseDistanceMatrix, Options};
//!
//! let mut options = Options::default();
//! options.progress = Some(Box::new(|_: usize, _: usize, _: &str| {}));
//! let d = DenseDistanceMatrix::from_lower_triangle(vec![1.0; 3])?;
//! rips_dense(d, options)?;
//! # Ok::<(), String>(())
//! ```

#[cfg(not(target_pointer_width = "64"))]
compile_error!("ASAph needs a 64-bit system");

mod batch;
mod engine;
mod matrix;
#[cfg(feature = "python")]
mod python;
mod switches;
#[cfg(test)]
mod testing;
mod types;
mod utils;

pub use batch::{batch, Batch};
pub use engine::{
    prepare_dense, prepare_sparse, rips_dense, rips_sparse, run_prepared, Options, Prepared,
    Progress,
};
pub use matrix::DenseDistanceMatrix;
#[doc(hidden)]
pub use switches::read_threads;
pub use types::{PersistencePair, RipsResults};
#[doc(hidden)]
pub use utils::huge_pages;
