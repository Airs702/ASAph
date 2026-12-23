// Core algorithm modules
pub mod algorithm;
pub mod apparent;
pub mod assembly;
#[cfg(feature = "parallel")]
pub mod lockfree;
pub mod one_pass;
#[cfg(test)]
mod pivot_micro;
pub mod reduction;
pub mod stars;
pub mod sweep;

// Re-export public API
pub use algorithm::{
    lower_from_condensed, rips_dm, rips_dm_sparse, rips_dm_sparse_with_callback_and_interval,
    rips_dm_with_callback_and_interval, rips_lower, Ripser,
};

// Re-export internal components
pub use assembly::ColumnAssembler;
pub use reduction::MatrixReducer;
