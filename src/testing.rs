//! What the unit tests share.

use crate::matrix::{DenseDistanceMatrix, DistanceMatrix};
use crate::types::{CoefficientT, DiameterEntryT, IndexT};
use crate::utils::BinomialCoeffTable;
use rand::{rngs::StdRng, Rng};

/// 0 generic, 1 heavy ties with zero edges, 2 missing pairs with heavy ties,
/// 3 missing pairs without ties, 4 generic with a few tied lengths.
pub(crate) fn random_matrix(n: usize, kind: u32, rng: &mut StdRng) -> DenseDistanceMatrix {
    let d = (0..n * (n - 1) / 2)
        .map(|_| match kind {
            0 => rng.gen_range(0.1f32..2.0),
            1 => rng.gen_range(0..5) as f32,
            2 if rng.gen_bool(0.3) => f32::INFINITY,
            2 => rng.gen_range(1..40) as f32 / 8.0,
            3 if rng.gen_bool(0.3) => f32::INFINITY,
            4 if rng.gen_bool(0.1) => rng.gen_range(1..30) as f32 / 16.0,
            _ => rng.gen_range(0.1f32..2.0),
        })
        .collect();
    DenseDistanceMatrix::from_lower_triangle(d).unwrap()
}

pub(crate) fn with_rows(mut matrix: DenseDistanceMatrix) -> DenseDistanceMatrix {
    matrix.fill_rows();
    matrix
}

/// The simplex of dimension `dim` with this index, its diameter read pair by
/// pair.
pub(crate) fn simplex(
    matrix: &impl DistanceMatrix,
    binomial: &BinomialCoeffTable,
    dim: IndexT,
    index: IndexT,
    coefficient: CoefficientT,
) -> DiameterEntryT {
    let mut vertices = [0; 16];
    let count = binomial.fill_vertices(index, dim, matrix.size() as IndexT, &mut vertices);
    let mut diameter = 0f32;
    for a in 0..count {
        for b in 0..a {
            diameter = diameter.max(matrix.get(vertices[a] as usize, vertices[b] as usize));
        }
    }
    DiameterEntryT::new(diameter, index, coefficient)
}

/// Bars, or any lengths, to be compared bit for bit.
pub(crate) fn bits(lengths: &[f32]) -> Vec<u32> {
    lengths.iter().map(|x| x.to_bits()).collect()
}
