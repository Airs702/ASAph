// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Distance matrices, and the cofacets of a simplex in them.

pub mod cofacets;
pub mod dense;
pub mod sparse;

pub use cofacets::Cofacets;
pub use dense::DenseDistanceMatrix;
pub use sparse::SparseDistanceMatrix;

use crate::types::{DiameterIndexT, IndexT, ShortEdge, ValueT};
use crate::utils::edge_ends;

/// What the engine asks of a matrix.
pub trait DistanceMatrix: Sync {
    fn size(&self) -> usize;

    /// Zero on the diagonal, infinite for a pair that is not joined.
    fn get(&self, i: usize, j: usize) -> ValueT;

    /// When a point enters the filtration.
    fn vertex_birth(&self, _i: IndexT) -> ValueT {
        0.0
    }

    /// Every pair up to the threshold, shortest first, ties by falling index:
    /// the order of the filtration.
    fn edges_under_threshold(&self, threshold: ValueT) -> Vec<DiameterIndexT>;

    /// The same list in 8 bytes per edge; None above `ShortEdge::MAX_POINTS`.
    fn short_edges_under_threshold(&self, threshold: ValueT) -> Option<Vec<ShortEdge>> {
        (self.size() as IndexT <= ShortEdge::MAX_POINTS).then(|| {
            self.edges_under_threshold(threshold)
                .iter()
                .map(|e| {
                    let (u, v) = edge_ends(e.get_index());
                    ShortEdge::new(e.get_diameter(), u, v)
                })
                .collect()
        })
    }

    /// The whole matrix row by row, `rows()[i * size + j] == get(i, j)`, when
    /// the type keeps such a copy; empty otherwise.
    fn rows(&self) -> &[ValueT] {
        &[]
    }

    /// Make the copy `rows` returns, if the type can keep one.
    fn fill_rows(&mut self) {}

    /// Told once, before the reduction: the share of the pairs that the
    /// threshold rejects.
    fn set_rejected_share(&mut self, share: f64);

    /// Should the diameter of a cofacet be compared with the threshold after
    /// every length instead of once at the end?
    fn cuts_short(&self) -> bool;
}

/// Share of rejected pairs from which the diameter of a cofacet is compared
/// with the threshold after every length. That saves reads where most
/// candidates are rejected, and costs more than it saves where most are kept
/// (docs/adr/0010).
const CUT_SHORT_FROM: f64 = 0.7;

fn cuts_short_at(share: f64) -> bool {
    crate::switches::forced("ASAPH_COFACET_EARLY_EXIT").unwrap_or(share >= CUT_SHORT_FROM)
}

/// A negative length no larger than this share of the longest one is a rounding
/// error of zero, as in `-log(1 + 1e-7)` or `1 - correlation` (docs/adr/0009).
const ROUNDING: f32 = 1e-6;

/// The reduction orders lengths by their bits, which is right for
/// `0 <= length` only: -0.0 would come after infinity and negative lengths in
/// reverse. The readers turn -0.0 into 0.0; given the shortest and the longest
/// finite length, this says whether negative ones may be read as zero (true),
/// do not occur (false), or make the input invalid.
fn negative_lengths_are_rounding(shortest: f32, longest: f32) -> Result<bool, ()> {
    if shortest >= 0.0 {
        Ok(false)
    } else if -shortest <= ROUNDING * longest {
        Ok(true)
    } else {
        Err(())
    }
}

fn longest_finite(lengths: impl Iterator<Item = f32>) -> f32 {
    lengths.filter(|d| d.is_finite()).fold(0.0, f32::max)
}
