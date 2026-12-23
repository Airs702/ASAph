//! Numbering of simplices, arithmetic modulo a prime, disjoint sets.

pub mod binomial;
pub mod field;
pub mod union_find;

pub use binomial::{edge_ends, BinomialCoeffTable};
pub use union_find::UnionFind;
