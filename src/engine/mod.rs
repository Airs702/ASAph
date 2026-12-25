// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! From lengths to bars.
//!
//! `algorithm` takes a matrix, does dimension 0 and chooses the route.
//! Up to dimension 2 that is one pass over the edges by length: `stars` for
//! dimension 2 (or 1 alone), `one_pass` for the groups of edges of equal
//! length and for dimension 1 below a higher one. What they leave goes the
//! way of Ripser, column by column: `assembly` lists the columns, `reduction`
//! reduces them into `store`, `apparent` recognises the pairs that need no
//! work, `sweep` finishes long columns without a queue of all cofacets.

pub mod algorithm;
pub mod apparent;
pub mod assembly;
pub mod one_pass;
pub mod reduction;
pub mod stars;
pub mod store;
pub mod sweep;

pub use algorithm::{
    prepare_dense, prepare_sparse, rips_dense, rips_sparse, run_prepared, Options, Prepared,
};
pub use assembly::ColumnAssembler;
pub use reduction::MatrixReducer;

/// Called now and then as `progress(done, total, what)`: the steps done, the
/// steps in all, and a line that says what is being done. A `Box`, as in
/// 1.0.0: `Options` owns it and is not `Clone`, and every matrix of a batch
/// has its own (docs/adr/0022).
pub type Progress = Box<dyn Fn(usize, usize, &str) + Send + Sync>;
