//! Zero-apparent-pair tests shared by assembly and reduction.
//!
//! Everything here is a pure function of (simplex, dim, distance matrix): it
//! never looks at the pivot map. That is what lets assembly drop the birth
//! side of a pair before the column is ever stored, and lets the reduction
//! recover the same pair later from its death side, with no table in between.
//! This is the scheme of Ripser 1.2 (`get_zero_apparent_facet` /
//! `get_zero_apparent_cofacet`) and giotto-ph.

use crate::ripser::matrix::traits::{CofacetEnumerator, DistanceMatrix, HasCofacets};
use crate::ripser::types::{CoefficientT, DiameterEntryT, IndexT, ValueT};
use crate::ripser::utils::BinomialCoeffTable;

pub(crate) const MAX_V: usize = 16;

/// On by default. `CANNS_RIPSER_FILTER_APPARENT=0` turns the filter off and
/// restores the stored-column path (kept for A/B checks).
pub fn filter_apparent_requested() -> bool {
    super::reduction::env_forced("CANNS_RIPSER_FILTER_APPARENT").unwrap_or(true)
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

impl<M> ApparentOracle<'_, M>
where
    M: DistanceMatrix + HasCofacets,
{
    /// Vertices of a simplex, ascending. Binary-search unranking.
    #[inline]
    pub fn fill_vertices(&self, index: IndexT, dim: IndexT, out: &mut [IndexT]) -> usize {
        let count = (dim + 1) as usize;
        let mut idx = index;
        let mut k = dim + 1;
        let mut hi = self.n;
        while k > 0 {
            let mut lo = k - 1;
            let mut top = hi;
            while lo + 1 < top {
                let mid = lo + ((top - lo) >> 1);
                if self.binomial_coeff.get(mid, k) <= idx {
                    lo = mid;
                } else {
                    top = mid;
                }
            }
            out[(k - 1) as usize] = lo;
            idx -= self.binomial_coeff.get(lo, k);
            hi = lo;
            k -= 1;
        }
        count
    }

    /// First cofacet (largest index) with the simplex's own diameter.
    #[inline]
    pub fn zero_pivot_cofacet(&self, simplex: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        let target = simplex.get_diameter();
        let mut cofacets = self.dist.cofacet_enumerator(
            simplex,
            dim,
            self.n,
            self.binomial_coeff,
            self.modulus,
            self.threshold,
        );
        while cofacets.has_next(true) {
            let cofacet = cofacets.next();
            super::reduction::apparent_stats::count_cofacet();
            // A cofacet above the threshold may carry a partial maximum, so the
            // threshold test has to come before the equality test.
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
        let mut verts = [0 as IndexT; MAX_V];
        let nv = self.fill_vertices(simplex.get_index(), dim, &mut verts);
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
        // An infinite diameter means a missing pair. The sparse path never
        // builds simplices made only of missing pairs, so this test must not
        // pair through them; the death side below uses the same rule, so an
        // infinite column is simply stored and reduced as before.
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
    use crate::ripser::core::Ripser;
    use crate::ripser::matrix::dense::CompressedDistanceMatrix;
    use crate::ripser::matrix::sparse::SparseDistanceMatrix;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn matrix(n: usize, kind: u32, rng: &mut StdRng) -> CompressedDistanceMatrix<true> {
        let d = (1..n)
            .flat_map(|i| (0..i).map(move |_| 0))
            .map(|_| match kind {
                0 => rng.gen_range(0.1f32..2.0),
                1 => rng.gen_range(0..5) as f32, // heavy ties, zero edges
                _ if rng.gen_bool(0.3) => f32::INFINITY,
                _ => rng.gen_range(1..40) as f32 / 8.0,
            })
            .collect();
        CompressedDistanceMatrix::<true>::from_distances(d).unwrap()
    }

    /// Both sides of the test must describe the same matching, the facet must
    /// be the one the reducer's own (non-early-exit) facet search finds, and
    /// the coefficient must cancel the pivot it was derived from.
    #[test]
    fn birth_and_death_side_agree_and_coefficients_cancel() {
        let mut rng = StdRng::seed_from_u64(7);
        for kind in 0..3 {
            for modulus in [2i16, 3, 47, 251] {
                let n = 13i64;
                let m = matrix(n as usize, kind, &mut rng);
                let binom = BinomialCoeffTable::new(n, 6).unwrap();
                let o = ApparentOracle {
                    dist: &m,
                    n,
                    threshold: f32::INFINITY,
                    binomial_coeff: &binom,
                    modulus,
                };
                for dim in 1i64..=3 {
                    let diam = |idx: IndexT, dim: IndexT| {
                        let mut v = [0; MAX_V];
                        let nv = o.fill_vertices(idx, dim, &mut v);
                        let mut d = 0f32;
                        for a in 0..nv {
                            for b in 0..a {
                                d = d.max(m.get(v[a] as usize, v[b] as usize));
                            }
                        }
                        d
                    };
                    let mut pairs = 0;
                    for idx in 0..binom.get(n, dim + 1) {
                        let s = DiameterEntryT::new(diam(idx, dim), idx, 1);
                        let t = o.zero_apparent_cofacet(s, dim);
                        if t.get_index() != -1 {
                            pairs += 1;
                            assert_eq!(o.zero_apparent_facet(t, dim + 1).get_index(), idx);
                        }
                    }
                    let mut back = 0;
                    for idx in 0..binom.get(n, dim + 2) {
                        let c = rng.gen_range(1..modulus);
                        let t = DiameterEntryT::new(diam(idx, dim + 1), idx, c);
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

    fn barcode(
        m: &CompressedDistanceMatrix<true>,
        dim_max: i64,
        threshold: f32,
        modulus: i16,
        filter: bool,
    ) -> (Vec<Vec<u32>>, usize) {
        let mut r = Ripser::new(m.clone(), dim_max, threshold, 1.0, modulus, false).unwrap();
        r.filter_apparent = filter;
        r.by_links = false;
        r.compute_barcodes().unwrap();
        (
            r.births_and_deaths_by_dim
                .iter()
                .map(|v| v.iter().map(|x| x.to_bits()).collect())
                .collect(),
            r.stored_columns,
        )
    }

    /// Bit-for-bit, bar order included. Also checks that the filter really
    /// removed columns, so the comparison cannot pass by doing nothing.
    #[test]
    fn filtered_barcodes_are_bitwise_identical() {
        let mut rng = StdRng::seed_from_u64(11);
        for kind in 0..3 {
            for n in [6usize, 15, 26] {
                for _ in 0..4 {
                    let m = matrix(n, kind, &mut rng);
                    for threshold in [1.0f32, 3.0, f32::INFINITY] {
                        for dim_max in 1..=3 {
                            for modulus in [2i16, 3, 47] {
                                let (a, ca) = barcode(&m, dim_max, threshold, modulus, false);
                                let (b, cb) = barcode(&m, dim_max, threshold, modulus, true);
                                let ctx = format!("{kind} {n} {threshold} {dim_max} {modulus}");
                                assert_eq!(a, b, "{ctx}");
                                assert!(cb <= ca, "{ctx}");
                                // Only without missing pairs: a simplex of
                                // infinite diameter never pairs, so with 30%
                                // missing pairs most columns stay stored.
                                if kind < 2 && n == 26 && threshold == f32::INFINITY {
                                    assert!(cb * 2 < ca, "{ctx}: filter idle");
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    type Run = (Vec<Vec<u32>>, Vec<Vec<Vec<i32>>>, usize);

    /// Bars as bits, cocycles, and the number of columns the last dimension
    /// handed to the reduction.
    fn run<Mx>(
        m: Mx,
        dim_max: i64,
        threshold: f32,
        modulus: i16,
        cocycles: bool,
        filter: bool,
    ) -> Run
    where
        Mx: DistanceMatrix
            + crate::ripser::matrix::traits::VertexBirth
            + crate::ripser::matrix::traits::EdgeProvider
            + Sync
            + HasCofacets,
    {
        let mut r = Ripser::new(m, dim_max, threshold, 1.0, modulus, cocycles).unwrap();
        r.filter_apparent = filter;
        r.by_links = false;
        r.compute_barcodes().unwrap();
        (
            r.births_and_deaths_by_dim
                .iter()
                .map(|v| v.iter().map(|x| x.to_bits()).collect())
                .collect(),
            r.cocycles_by_dim.clone(),
            r.stored_columns,
        )
    }

    /// With cocycles on, the filter must leave bars AND representative
    /// cocycles bit-for-bit unchanged, on the dense and on the sparse matrix.
    /// Also checks the filter really removed columns, so the comparison cannot
    /// pass by doing nothing, and that some cocycles were actually produced.
    #[test]
    fn filtered_cocycles_are_identical_dense_and_sparse() {
        let mut rng = StdRng::seed_from_u64(23);
        let mut checked_cocycles = 0usize;
        for kind in 0..3 {
            for n in [6usize, 15, 26] {
                for _ in 0..3 {
                    let m = matrix(n, kind, &mut rng);
                    for threshold in [1.0f32, 3.0, f32::INFINITY] {
                        for dim_max in 1..=3 {
                            for modulus in [2i16, 3, 47] {
                                let ctx = format!("{kind} {n} {threshold} {dim_max} {modulus}");
                                let a = run(m.clone(), dim_max, threshold, modulus, true, false);
                                let b = run(m.clone(), dim_max, threshold, modulus, true, true);
                                assert_eq!(a.0, b.0, "dense bars {ctx}");
                                assert_eq!(a.1, b.1, "dense cocycles {ctx}");
                                assert!(b.2 <= a.2, "{ctx}");
                                if kind < 2 && n == 26 && threshold == f32::INFINITY {
                                    assert!(b.2 * 2 < a.2, "{ctx}: filter idle");
                                }
                                checked_cocycles += a.1.iter().map(Vec::len).sum::<usize>();
                                for cocycles in [false, true] {
                                    let sp = || SparseDistanceMatrix::from_dense(&m, threshold);
                                    let c = run(sp(), dim_max, threshold, modulus, cocycles, false);
                                    let d = run(sp(), dim_max, threshold, modulus, cocycles, true);
                                    assert_eq!(c.0, d.0, "sparse bars {cocycles} {ctx}");
                                    assert_eq!(c.1, d.1, "sparse cocycles {cocycles} {ctx}");
                                    assert!(d.2 <= c.2, "sparse {ctx}");
                                    // The sparse path must give the dense barcode.
                                    // Not with missing pairs under an infinite
                                    // threshold: there the two paths already
                                    // disagree with the filter off (the dense
                                    // one keeps simplices of infinite diameter).
                                    if kind < 2 || threshold.is_finite() {
                                        assert_eq!(
                                            c.0, a.0,
                                            "sparse vs dense bars {cocycles} {ctx}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(
            checked_cocycles > 1000,
            "too few cocycles compared: {checked_cocycles}"
        );
    }

    /// With the variable unset the filter is on.
    #[test]
    fn filter_is_on_by_default() {
        if std::env::var_os("CANNS_RIPSER_FILTER_APPARENT").is_none() {
            assert!(filter_apparent_requested());
        }
    }
}
