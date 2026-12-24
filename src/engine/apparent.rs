// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! Apparent pairs of length zero: a simplex and a cofacet of its own diameter
//! that need no reduction to be paired.
//!
//! Everything here is a pure function of the simplex and the matrix: it never
//! looks at the pivots found so far. That is what lets assembly drop the birth
//! side of a pair before the column is ever stored, and lets the reduction
//! recover the same pair later from its death side, with no table in between.
//! This is the scheme of Ripser 1.2 (`get_zero_apparent_facet`,
//! `get_zero_apparent_cofacet`).

use crate::matrix::cofacets::MAX_VERTICES;
use crate::matrix::{Cofacets, DistanceMatrix};
use crate::switches::forced;
use crate::types::{CoefficientT, DiameterEntryT, IndexT, ValueT};
use crate::utils::BinomialCoeffTable;

pub fn filter_apparent_requested() -> bool {
    forced("ASAPH_FILTER_APPARENT").unwrap_or(true)
}

#[inline]
fn none() -> DiameterEntryT {
    DiameterEntryT::new(-1.0, -1, 0)
}

/// Borrowed view of the inputs the apparent-pair tests need.
pub struct ApparentOracle<'a, M> {
    pub dist: &'a M,
    pub n: IndexT,
    pub threshold: ValueT,
    pub binomial_coeff: &'a BinomialCoeffTable,
    pub modulus: CoefficientT,
}

impl<'a, M: DistanceMatrix> ApparentOracle<'a, M> {
    #[inline(always)]
    pub fn cofacets(&self, simplex: DiameterEntryT, dim: IndexT) -> Cofacets<'a, M> {
        Cofacets::new(
            simplex,
            dim,
            self.dist,
            self.binomial_coeff,
            self.modulus,
            self.threshold,
        )
    }

    /// First cofacet (largest index) with the simplex's own diameter.
    #[inline]
    pub fn zero_pivot_cofacet(&self, simplex: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        let target = simplex.get_diameter();
        let mut cofacets = self.cofacets(simplex, dim);
        while cofacets.has_next(true) {
            let cofacet = cofacets.next();
            // A diameter above the threshold need not be exact
            // (`Cofacets::new`), so such a cofacet is no match. Only a guard:
            // `simplex` itself is up to the threshold.
            if cofacet.get_diameter() <= self.threshold && cofacet.get_diameter() == target {
                return cofacet;
            }
        }
        none()
    }

    /// Facet of smallest index with the simplex's own diameter, carrying the
    /// coefficient of that facet in the boundary of `simplex`:
    /// `(-1)^k * coeff(simplex)`, `k` = position of the removed vertex. This is
    /// the same sign the coboundary enumerator attaches to `simplex` when it
    /// is reached from that facet, so the two multiply to `coeff(simplex)`.
    ///
    /// Removing a larger vertex gives a smaller facet index, so walking the
    /// removed position downwards visits facets by increasing index and the
    /// first match is the answer (Ripser's boundary enumeration order).
    #[inline]
    pub fn zero_pivot_facet(&self, simplex: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        let target = simplex.get_diameter();
        let mut verts = [0 as IndexT; MAX_VERTICES];
        let index = simplex.get_index();
        let nv = self
            .binomial_coeff
            .fill_vertices(index, dim, self.n, &mut verts);
        verts[..nv].reverse(); // smallest first
        for remove in (0..nv).rev() {
            let mut facet_diam: ValueT = 0.0;
            for a in (0..nv).filter(|&a| a != remove) {
                for b in ((a + 1)..nv).filter(|&b| b != remove) {
                    facet_diam =
                        facet_diam.max(self.dist.get(verts[a] as usize, verts[b] as usize));
                }
            }
            if facet_diam == target {
                let mut facet_index: IndexT = 0;
                let mut rank = 1;
                for (a, &v) in verts.iter().take(nv).enumerate() {
                    if a != remove {
                        facet_index += self.binomial_coeff.get(v, rank);
                        rank += 1;
                    }
                }
                let sign: i32 = if remove & 1 != 0 {
                    self.modulus as i32 - 1
                } else {
                    1
                };
                let coeff = sign * simplex.get_coefficient() as i32 % self.modulus as i32;
                return DiameterEntryT::new(target, facet_index, coeff as CoefficientT);
            }
        }
        none()
    }

    /// Birth side: the paired cofacet if `simplex` is the facet of a
    /// zero-apparent pair, else index -1.
    #[inline]
    pub fn zero_apparent_cofacet(&self, simplex: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        // A simplex of infinite diameter contains a missing pair. Under an
        // infinite threshold a sparse matrix accepts such cofacets, but it has
        // no column for a missing pair, so `zero_apparent_facet` could name a
        // facet that is no column. So nothing infinite is paired, there or
        // here: such a column is stored and reduced.
        if !simplex.get_diameter().is_finite() {
            return none();
        }
        let cofacet = self.zero_pivot_cofacet(simplex, dim);
        if cofacet.get_index() != -1
            && self.zero_pivot_facet(cofacet, dim + 1).get_index() == simplex.get_index()
        {
            cofacet
        } else {
            none()
        }
    }

    /// Death side: the paired facet (with its boundary coefficient) if
    /// `simplex` is the cofacet of a zero-apparent pair, else index -1.
    #[inline]
    pub fn zero_apparent_facet(&self, simplex: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        if !simplex.get_diameter().is_finite() {
            return none();
        }
        let facet = self.zero_pivot_facet(simplex, dim);
        if facet.get_index() != -1
            && self.zero_pivot_cofacet(facet, dim - 1).get_index() == simplex.get_index()
        {
            facet
        } else {
            none()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::algorithm::Ripser;
    use crate::matrix::{DenseDistanceMatrix, SparseDistanceMatrix};
    use crate::testing::{bits, random_matrix, simplex};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    /// Both sides must describe the same matching, and the facet, with its
    /// coefficient negated, must cancel the pivot it was derived from.
    #[test]
    fn birth_and_death_side_agree_and_coefficients_cancel() {
        let mut rng = StdRng::seed_from_u64(7);
        for kind in 0..3 {
            for modulus in [2i16, 3, 47, 251] {
                let n = 13i64;
                let m = random_matrix(n as usize, kind, &mut rng);
                let binom = BinomialCoeffTable::new(n, 6).unwrap();
                let o = ApparentOracle {
                    dist: &m,
                    n,
                    threshold: f32::INFINITY,
                    binomial_coeff: &binom,
                    modulus,
                };
                for dim in 1i64..=3 {
                    let mut pairs = 0;
                    for idx in 0..binom.get(n, dim + 1) {
                        let s = simplex(&m, &binom, dim, idx, 1);
                        let t = o.zero_apparent_cofacet(s, dim);
                        if t.get_index() != -1 {
                            pairs += 1;
                            assert_eq!(o.zero_apparent_facet(t, dim + 1).get_index(), idx);
                        }
                    }
                    let mut back = 0;
                    for idx in 0..binom.get(n, dim + 2) {
                        let c = rng.gen_range(1..modulus);
                        let t = simplex(&m, &binom, dim + 1, idx, c);
                        let mut e = o.zero_apparent_facet(t, dim + 1);
                        if e.get_index() == -1 {
                            continue;
                        }
                        back += 1;
                        assert_eq!(o.zero_apparent_cofacet(e, dim).get_index(), idx);
                        e.set_coefficient(modulus - e.get_coefficient());
                        let hit = o.zero_pivot_cofacet(e, dim);
                        assert_eq!(hit.get_index(), idx);
                        assert_eq!(
                            (hit.get_coefficient() as i32 + c as i32) % modulus as i32,
                            0,
                            "facet coboundary must cancel the pivot"
                        );
                    }
                    assert_eq!(pairs, back);
                    assert!(pairs > 0);
                }
            }
        }
    }

    struct Run {
        bars: Vec<Vec<u32>>,
        cocycles: Vec<Vec<Vec<i32>>>,
        /// Columns the last dimension handed to the reduction.
        stored: usize,
    }

    /// Highest dimension, threshold, modulus, and whether cocycles are wanted.
    type Setting = (IndexT, f32, CoefficientT, bool);

    fn run<M: DistanceMatrix>(m: M, setting: Setting, filter: bool) -> Run {
        let (dim_max, threshold, modulus, cocycles) = setting;
        let mut r = Ripser::new(m, dim_max, threshold, 1.0, modulus, cocycles).unwrap();
        r.filter_apparent = filter;
        r.by_links = false;
        r.compute_barcodes();
        Run {
            bars: r.births_and_deaths_by_dim.iter().map(|b| bits(b)).collect(),
            cocycles: r.cocycles_by_dim,
            stored: r.stored_columns,
        }
    }

    /// The filter must leave bars and cocycles bit for bit unchanged, the order
    /// of the bars included, on the dense and on the sparse matrix, with and
    /// without cocycles. Also checks that it really removed columns, so the
    /// comparison cannot pass by doing nothing, and that there were cocycles.
    #[test]
    fn the_filter_changes_nothing() {
        let mut rng = StdRng::seed_from_u64(23);
        let mut cocycles_seen = 0usize;
        for (kind, n) in (0..3).flat_map(|kind| [6usize, 15, 26].map(|n| (kind, n))) {
            for _ in 0..3 {
                let m: DenseDistanceMatrix = random_matrix(n, kind, &mut rng);
                for threshold in [1.0f32, 3.0, f32::INFINITY] {
                    for (dim_max, modulus) in (1..=3).flat_map(|d| [2, 3, 47].map(|p| (d, p))) {
                        for cocycles in [false, true] {
                            let setting = (dim_max, threshold, modulus, cocycles);
                            let ctx = format!("{kind} {n} {setting:?}");
                            let all = run(m.clone(), setting, false);
                            let few = run(m.clone(), setting, true);
                            assert_eq!(all.bars, few.bars, "dense bars {ctx}");
                            assert_eq!(all.cocycles, few.cocycles, "dense cocycles {ctx}");
                            assert!(few.stored <= all.stored, "{ctx}");
                            // Only without missing pairs: a simplex of infinite
                            // diameter never pairs, so with 30% missing pairs
                            // most columns stay stored.
                            if kind < 2 && n == 26 && threshold == f32::INFINITY {
                                assert!(few.stored * 2 < all.stored, "{ctx}: filter idle");
                            }
                            cocycles_seen += all.cocycles.iter().map(Vec::len).sum::<usize>();
                            let dense_bars = all.bars;

                            let sparse = || SparseDistanceMatrix::from_dense(&m, threshold);
                            let all = run(sparse(), setting, false);
                            let few = run(sparse(), setting, true);
                            assert_eq!(all.bars, few.bars, "sparse bars {ctx}");
                            assert_eq!(all.cocycles, few.cocycles, "sparse cocycles {ctx}");
                            assert!(few.stored <= all.stored, "sparse {ctx}");
                            // The sparse path must give the dense barcode. Not
                            // with missing pairs under an infinite threshold:
                            // there the dense one keeps simplices of infinite
                            // diameter.
                            if kind < 2 || threshold.is_finite() {
                                assert_eq!(all.bars, dense_bars, "sparse against dense {ctx}");
                            }
                        }
                    }
                }
            }
        }
        assert!(cocycles_seen > 1000, "too few cocycles: {cocycles_seen}");
    }
}
