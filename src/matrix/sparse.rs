// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Points of which only some pairs are joined.

use super::{
    cuts_short_at, longest_finite, negative_lengths_are_rounding, DenseDistanceMatrix,
    DistanceMatrix,
};
use crate::types::{DiameterIndexT, IndexDiameterT, IndexT, ValueT};
#[cfg(feature = "parallel")]
use rayon::prelude::ParallelSliceMut;

/// For every point its neighbours, by rising index.
#[derive(Debug, Clone)]
pub struct SparseDistanceMatrix {
    neighbors: Vec<Vec<IndexDiameterT>>,
    vertex_births: Vec<ValueT>,
    cuts_short: bool,
}

impl SparseDistanceMatrix {
    /// The pairs of a full matrix up to the threshold.
    pub fn from_dense(dense: &DenseDistanceMatrix, threshold: ValueT) -> Self {
        let n = dense.size();
        let mut neighbors = vec![Vec::new(); n];
        let mut lengths = dense.distances().iter();
        // Every list comes out sorted: first the smaller points, with the
        // point's own row, then the larger ones, row after row.
        for i in 1..n {
            for (j, &d) in (0..i).zip(&mut lengths) {
                if d <= threshold && d.is_finite() {
                    neighbors[i].push(IndexDiameterT::new(j as IndexT, d));
                    neighbors[j].push(IndexDiameterT::new(i as IndexT, d));
                }
            }
        }
        for list in &mut neighbors {
            list.shrink_to_fit();
        }
        Self {
            neighbors,
            vertex_births: vec![0.0; n],
            cuts_short: false,
        }
    }

    /// From the entries (row, column, value) with row < column up to the
    /// threshold; an entry on the diagonal is the birth of its point. Entries
    /// below the diagonal are passed over.
    pub fn from_coo(
        rows: &[i32],
        cols: &[i32],
        values: &[f32],
        n: i32,
        threshold: ValueT,
    ) -> Result<Self, String> {
        let entries = values.len();
        if rows.len() != entries || cols.len() != entries {
            return Err(format!(
                "The sparse matrix has {} rows, {} columns and {entries} values",
                rows.len(),
                cols.len()
            ));
        }
        let size = usize::try_from(n).map_err(|_| format!("The sparse matrix has size {n}"))?;
        let mut neighbors = vec![Vec::new(); size];
        let mut vertex_births = vec![0.0; size];

        for (k, ((&row, &col), &d)) in rows.iter().zip(cols).zip(values).enumerate() {
            let d = d + 0.0; // -0.0 becomes 0.0
            if d.is_nan() {
                return Err(format!("NaN distance found at sparse matrix index {k}"));
            }
            if row.min(col) < 0 || row.max(col) >= n {
                return Err(format!(
                    "The sparse matrix has an entry at ({row}, {col}), outside its size of {n}"
                ));
            }
            let (i, j) = (row as usize, col as usize);
            if i < j && d <= threshold && d.is_finite() {
                neighbors[i].push(IndexDiameterT::new(j as IndexT, d));
                neighbors[j].push(IndexDiameterT::new(i as IndexT, d));
            } else if i == j {
                vertex_births[i] = d;
            }
        }

        for list in &mut neighbors {
            list.sort_unstable_by_key(|e| e.index);
            let twice =
                |w: &[IndexDiameterT]| w[0].index == w[1].index && w[0].diameter != w[1].diameter;
            if let Some(w) = list.windows(2).find(|w| twice(w)) {
                return Err(format!(
                    "The sparse matrix gives a pair with point {} twice, with lengths {} and {}",
                    w[0].index, w[0].diameter, w[1].diameter
                ));
            }
            list.dedup_by_key(|e| e.index);
        }

        Ok(Self {
            neighbors,
            vertex_births,
            cuts_short: false,
        })
    }

    pub fn longest_edge(&self) -> ValueT {
        let lengths = self.neighbors.iter().flatten().map(|e| e.diameter);
        lengths.fold(0.0, f32::max)
    }

    /// Refuse negative lengths, or read them as zero where they are rounding
    /// errors. H0 alone compares the lengths as numbers and does not need this,
    /// so a filtration with negative values (births on the diagonal) can still
    /// be given for it.
    pub fn check_lengths(&mut self) -> Result<(), String> {
        let lengths = || self.neighbors.iter().flatten().map(|e| e.diameter);
        let shortest = lengths().fold(0.0, f32::min);
        match negative_lengths_are_rounding(shortest, longest_finite(lengths())) {
            Ok(false) => Ok(()),
            Ok(true) => {
                for e in self.neighbors.iter_mut().flatten() {
                    e.diameter = e.diameter.max(0.0);
                }
                Ok(())
            }
            Err(()) => Err(format!(
                "Negative length {shortest} found in the sparse matrix; maxdim >= 1 needs \
                 nonnegative values (add a constant to all values, the diagonal included)"
            )),
        }
    }
}

impl DistanceMatrix for SparseDistanceMatrix {
    fn size(&self) -> usize {
        self.neighbors.len()
    }

    #[inline(always)]
    fn get(&self, i: usize, j: usize) -> f32 {
        if i == j {
            return 0.0;
        }
        // For efficiency, search in the shorter adjacency list.
        let (a, b) = if self.neighbors[i].len() <= self.neighbors[j].len() {
            (i, j)
        } else {
            (j, i)
        };
        let neighbors = &self.neighbors[a];
        match neighbors.binary_search_by_key(&(b as IndexT), |x| x.index) {
            Ok(pos) => neighbors[pos].diameter,
            Err(_) => f32::INFINITY,
        }
    }

    fn vertex_birth(&self, i: IndexT) -> ValueT {
        self.vertex_births[i as usize]
    }

    fn edges_under_threshold(&self, threshold: ValueT) -> Vec<DiameterIndexT> {
        let mut edges = Vec::new();
        for (u, neighbors) in (0..).zip(&self.neighbors) {
            for e in neighbors.iter().take_while(|e| e.index < u) {
                if e.diameter <= threshold {
                    edges.push(DiameterIndexT::new(e.diameter, u * (u - 1) / 2 + e.index));
                }
            }
        }
        #[cfg(feature = "parallel")]
        edges.par_sort_unstable_by(|a, b| b.cmp(a));
        #[cfg(not(feature = "parallel"))]
        edges.sort_unstable_by(|a, b| b.cmp(a));
        edges
    }

    fn set_rejected_share(&mut self, share: f64) {
        self.cuts_short = cuts_short_at(share);
    }

    fn cuts_short(&self) -> bool {
        self.cuts_short
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::random_matrix;
    use rand::{rngs::StdRng, SeedableRng};

    /// The lists taken from a full matrix hold its pairs up to the threshold,
    /// sorted, and are those read from its entries in any order.
    #[test]
    fn both_readers_give_the_same_lists() {
        let mut rng = StdRng::seed_from_u64(3);
        for kind in 0..5 {
            for n in [1usize, 2, 7, 40] {
                let dense = random_matrix(n, kind, &mut rng);
                for threshold in [0.5f32, 1.5, 100.0] {
                    let sparse = SparseDistanceMatrix::from_dense(&dense, threshold);
                    let (mut rows, mut cols, mut values) = (vec![], vec![], vec![]);
                    for j in (0..n).rev() {
                        for i in 0..j {
                            rows.push(i as i32);
                            cols.push(j as i32);
                            values.push(dense.get(i, j));
                        }
                    }
                    let read =
                        SparseDistanceMatrix::from_coo(&rows, &cols, &values, n as i32, threshold)
                            .unwrap();
                    for i in 0..n {
                        for m in [&sparse, &read] {
                            assert!(m.neighbors[i].windows(2).all(|w| w[0].index < w[1].index));
                        }
                        for j in 0..n {
                            let d = dense.get(i, j);
                            let kept = if d <= threshold { d } else { f32::INFINITY };
                            assert_eq!((sparse.get(i, j), read.get(i, j)), (kept, kept));
                        }
                    }
                    let edges = dense.edges_under_threshold(threshold);
                    assert_eq!(sparse.edges_under_threshold(threshold), edges);
                    let short = sparse.short_edges_under_threshold(threshold);
                    assert_eq!(short, dense.short_edges_under_threshold(threshold));
                }
            }
        }
    }

    #[test]
    fn entries_that_make_no_sense_are_refused() {
        let read = |rows: &[i32], cols: &[i32], values: &[f32], n| {
            SparseDistanceMatrix::from_coo(rows, cols, values, n, f32::INFINITY)
        };
        let error = |rows: &[i32], cols: &[i32], values: &[f32], n| {
            read(rows, cols, values, n).unwrap_err()
        };
        assert!(error(&[0, 1], &[1, 3], &[1.0, 1.0], 3).contains("(1, 3)"));
        assert!(error(&[-1], &[1], &[1.0], 3).contains("(-1, 1)"));
        assert!(error(&[0], &[1], &[1.0, 2.0], 3).contains("2 values"));
        assert!(error(&[0], &[1], &[1.0], -3).contains("size -3"));
        assert!(error(&[0], &[1], &[f32::NAN], 3).contains("index 0"));
        assert!(error(&[0, 0], &[1, 1], &[1.0, 2.0], 3).contains("twice"));
        // the same pair twice with one length, a birth, and one below the diagonal
        let m = read(&[0, 0, 2, 2], &[1, 1, 2, 0], &[1.0, 1.0, 0.5, 9.0], 3).unwrap();
        assert_eq!((m.get(1, 0), m.get(0, 2)), (1.0, f32::INFINITY));
        assert_eq!(m.vertex_birth(2), 0.5);
        assert_eq!(m.edges_under_threshold(5.0).len(), 1);
    }
}
