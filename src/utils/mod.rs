// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Numbering of simplices, arithmetic modulo a prime, disjoint sets.

pub mod binomial;
pub mod field;
pub mod union_find;

pub use binomial::{edge_ends, BinomialCoeffTable};
pub use union_find::UnionFind;
