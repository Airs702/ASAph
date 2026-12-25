// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

/// A bar. Its death is infinite when it does not end at the threshold or
/// before it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PersistencePair {
    pub birth: f32,
    pub death: f32,
}

#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct RipsResults {
    /// The bars of dimension 0, 1, ...; those of length zero are left out.
    pub births_and_deaths_by_dim: Vec<Vec<PersistencePair>>,
    /// A cocycle for every bar from dimension 1 on, in the same order, if they
    /// were asked for. It is the vertices and the coefficient of its first
    /// simplex, then of its second, and so on. An edge has its larger vertex
    /// first, any other simplex its smallest. The list of dimension 0 is empty.
    pub flat_cocycles_by_dim: Vec<Vec<Vec<i32>>>,
    /// Edges up to the threshold.
    pub num_edges: usize,
}
