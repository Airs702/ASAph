// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The cofacets of a simplex, from the largest new vertex down.

use super::DistanceMatrix;
use crate::switches::forced;
use crate::types::{CoefficientT, DiameterEntryT, IndexT, ValueT};
use crate::utils::field::mul_mod;
use crate::utils::BinomialCoeffTable;
use std::sync::OnceLock;

/// The most vertices a simplex can have whose cofacets are asked for. They are
/// kept in place, so that making an enumerator allocates nothing.
pub const MAX_VERTICES: usize = 16;

fn block_scan_requested() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| forced("ASAPH_BLOCK_SCAN").unwrap_or(true))
}

/// Candidates tested per step of the batched scan: one bit each in a `u64`.
const SCAN_BLOCK: usize = 64;

/// Bit `i` is set when candidate `at + i` gives a cofacet up to `threshold`:
/// when neither `own`, the diameter of the simplex, nor `rows[start + at + i]`
/// for any of `starts` is larger. The vertices of the simplex get a bit too;
/// the caller leaves them out. A NaN in `rows` is passed over, as by `f32::max`
/// in `next`.
///
/// The caller guarantees `len <= 64`, an `own` that is not NaN, and
/// `start + at + len <= rows.len()`: the reads are not checked in release
/// builds.
#[inline(always)]
fn accept_mask(
    rows: &[f32],
    starts: &[usize],
    at: usize,
    len: usize,
    own: ValueT,
    threshold: ValueT,
) -> u64 {
    debug_assert!(len <= SCAN_BLOCK);
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::{
            _mm_cmple_ps, _mm_loadu_ps, _mm_max_ps, _mm_movemask_ps, _mm_set1_ps,
        };
        let mut mask = 0u64;
        let mut i = 0;
        // SSE2 is part of every x86_64 target, so no detection is needed.
        // SAFETY: the caller guarantees `start + at + len <= rows.len()`, so
        // the four entries read are inside `rows`.
        unsafe {
            let limit = _mm_set1_ps(threshold);
            let floor = _mm_set1_ps(own);
            while i + 4 <= len {
                let mut max = floor;
                for &start in starts {
                    debug_assert!(start + at + i + 4 <= rows.len());
                    let d = _mm_loadu_ps(rows.as_ptr().add(start + at + i));
                    // returns `max` when `d` is NaN
                    max = _mm_max_ps(d, max);
                }
                mask |= (_mm_movemask_ps(_mm_cmple_ps(max, limit)) as u64) << i;
                i += 4;
            }
        }
        while i < len {
            let mut max = own;
            for &start in starts {
                max = max.max(rows[start + at + i]);
            }
            mask |= ((max <= threshold) as u64) << i;
            i += 1;
        }
        mask
    }
    #[cfg(target_arch = "aarch64")]
    {
        use std::arch::aarch64::{
            vaddvq_u32, vandq_u32, vcleq_f32, vdupq_n_f32, vld1q_f32, vld1q_u32, vmaxnmq_f32,
        };
        const BITS: [u32; 4] = [1, 2, 4, 8];
        let mut mask = 0u64;
        let mut i = 0;
        // NEON is part of every aarch64 target, so no detection is needed.
        // SAFETY: the caller guarantees `start + at + len <= rows.len()`, so
        // the four entries read are inside `rows`.
        unsafe {
            let limit = vdupq_n_f32(threshold);
            let floor = vdupq_n_f32(own);
            while i + 4 <= len {
                let mut max = floor;
                for &start in starts {
                    debug_assert!(start + at + i + 4 <= rows.len());
                    let d = vld1q_f32(rows.as_ptr().add(start + at + i));
                    // returns `max` when `d` is NaN
                    max = vmaxnmq_f32(d, max);
                }
                let ok = vcleq_f32(max, limit);
                mask |= (vaddvq_u32(vandq_u32(ok, vld1q_u32(BITS.as_ptr()))) as u64) << i;
                i += 4;
            }
        }
        while i < len {
            let mut max = own;
            for &start in starts {
                max = max.max(rows[start + at + i]);
            }
            mask |= ((max <= threshold) as u64) << i;
            i += 1;
        }
        mask
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        accept_mask_portable(rows, starts, at, len, own, threshold)
    }
}

/// `accept_mask` without architecture-specific instructions: row by row
/// into a buffer, which the compiler turns into vector code where it can.
#[cfg_attr(any(target_arch = "x86_64", target_arch = "aarch64"), allow(dead_code))]
#[inline(always)]
fn accept_mask_portable(
    rows: &[f32],
    starts: &[usize],
    at: usize,
    len: usize,
    own: ValueT,
    threshold: ValueT,
) -> u64 {
    let mut max = [own; SCAN_BLOCK];
    for &start in starts {
        for (m, &d) in max[..len]
            .iter_mut()
            .zip(&rows[start + at..start + at + len])
        {
            *m = m.max(d);
        }
    }
    let mut mask = 0u64;
    for (i, &m) in max[..len].iter().enumerate() {
        mask |= ((m <= threshold) as u64) << i;
    }
    mask
}

/// The coefficient of a cofacet in the coboundary of a simplex with
/// coefficient `base`, when `k` of the simplex's vertices lie below the new
/// vertex. A simplex by itself has the coefficient 1, which needs no division.
#[inline(always)]
fn cofacet_coefficient(k: IndexT, base: CoefficientT, modulus: CoefficientT) -> CoefficientT {
    let sign = if k & 1 != 0 { modulus - 1 } else { 1 };
    if base == 1 {
        sign
    } else {
        mul_mod(sign, base, modulus)
    }
}

/// The diameter of a cofacet: the maximum of `diameter` and `distances`. With
/// `cut_short` it stops at the first distance of `reject_at` or more. The
/// result is then above a finite threshold but may be less than the diameter,
/// so whoever calls `next` compares it with the threshold first.
#[inline(always)]
fn running_max(
    mut diameter: ValueT,
    reject_at: ValueT,
    cut_short: bool,
    distances: impl Iterator<Item = ValueT>,
) -> ValueT {
    for d in distances {
        diameter = diameter.max(d);
        if cut_short && d >= reject_at {
            break;
        }
    }
    diameter
}

/// Ripser's coboundary enumerator: the new vertex goes from the largest point
/// to the smallest, so the cofacets come by falling index.
pub struct Cofacets<'a, M> {
    idx_below: IndexT,
    idx_above: IndexT,
    v: IndexT,
    k: IndexT,
    vertices: [IndexT; MAX_VERTICES],
    num_vertices: usize,
    simplex: DiameterEntryT,
    modulus: CoefficientT,
    dist: &'a M,
    /// `dist.rows()`. Empty where there is no copy by rows: distances are then
    /// read through `get`.
    rows: &'a [f32],
    /// Where the row of each vertex of the simplex starts in `rows`.
    row_starts: [usize; MAX_VERTICES],
    binomial_coeff: &'a BinomialCoeffTable,
    /// The distance at which `running_max` may stop: the next f32 above a
    /// finite threshold, which rejects the cofacet. Under an infinite threshold
    /// it is infinity: nothing is rejected, but the maximum cannot grow any
    /// more. The threshold must not be -0.0, which has a negative number as the
    /// next one by its bits; `run` in `engine/algorithm.rs` sees to that.
    reject_at: ValueT,
    cut_short: bool,
}

impl<'a, M: DistanceMatrix> Cofacets<'a, M> {
    /// The cofacets of `simplex`. The caller must drop every one above
    /// `threshold`: its diameter may be too small (`running_max`). Up to the
    /// threshold diameters are exact.
    pub fn new(
        simplex: DiameterEntryT,
        dim: IndexT,
        dist: &'a M,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: CoefficientT,
        threshold: ValueT,
    ) -> Self {
        let size = dist.size();
        let n = size as IndexT;
        let mut vertices = [0 as IndexT; MAX_VERTICES];
        let num_vertices = binomial_coeff.fill_vertices(simplex.get_index(), dim, n, &mut vertices);
        let rows = dist.rows();
        let mut row_starts = [0usize; MAX_VERTICES];
        if !rows.is_empty() {
            for (start, &w) in row_starts.iter_mut().zip(&vertices[..num_vertices]) {
                *start = w as usize * size;
            }
        }

        Self {
            idx_below: simplex.get_index(),
            idx_above: 0,
            v: n - 1,
            k: dim + 1,
            vertices,
            num_vertices,
            simplex,
            modulus,
            dist,
            rows,
            row_starts,
            binomial_coeff,
            reject_at: if threshold.is_finite() {
                f32::from_bits(threshold.to_bits() + 1)
            } else {
                f32::INFINITY
            },
            cut_short: dist.cuts_short(),
        }
    }

    /// Is there another one? Without `all_cofacets` only those count whose new
    /// vertex is larger than all of the simplex: every simplex is then the
    /// cofacet of one other.
    #[inline(always)]
    pub fn has_next(&self, all_cofacets: bool) -> bool {
        self.v >= self.k
            && (all_cofacets || self.binomial_coeff.get(self.v, self.k) > self.idx_below)
    }

    /// The simplex's vertices, largest first.
    #[inline(always)]
    pub fn simplex_vertices(&self) -> &[IndexT] {
        &self.vertices[..self.num_vertices]
    }

    /// The vertex that `next` last added to the simplex.
    #[inline(always)]
    pub fn last_vertex(&self) -> IndexT {
        // `next` steps `v` down after it has used it
        self.v + 1
    }

    /// The next cofacet. Only after `has_next` has returned true: the reads are
    /// not checked in release builds.
    #[allow(clippy::should_implement_trait)]
    #[inline(always)]
    pub fn next(&mut self) -> DiameterEntryT {
        while self.binomial_coeff.get(self.v, self.k) <= self.idx_below {
            self.idx_below -= self.binomial_coeff.get(self.v, self.k);
            self.idx_above += self.binomial_coeff.get(self.v, self.k + 1);
            self.v -= 1;
            self.k -= 1;
            debug_assert!(self.k >= 0, "k should not be negative");
        }

        let reject_at = self.reject_at;
        let cut_short = self.cut_short;
        let v = self.v as usize;
        let cofacet_diameter = if self.rows.is_empty() {
            let dist = self.dist;
            let vertices = &self.vertices[..self.num_vertices];
            running_max(
                self.simplex.get_diameter(),
                reject_at,
                cut_short,
                vertices.iter().map(|&w| dist.get(v, w as usize)),
            )
        } else {
            let rows = self.rows;
            let starts = &self.row_starts[..self.num_vertices];
            running_max(
                self.simplex.get_diameter(),
                reject_at,
                cut_short,
                // SAFETY: `start` is `w * size` with `w < size`. `v` begins at
                // `size - 1` and only falls. It is at least `k`, which is not
                // negative: `has_next` has said so, and the loop above lowers
                // both together.
                starts
                    .iter()
                    .map(|&start| unsafe { *rows.get_unchecked(start + v) }),
            )
        };

        let cofacet_index =
            self.idx_above + self.binomial_coeff.get(self.v, self.k + 1) + self.idx_below;
        self.v -= 1;

        let coefficient = cofacet_coefficient(self.k, self.simplex.get_coefficient(), self.modulus);

        DiameterEntryT::new(cofacet_diameter, cofacet_index, coefficient)
    }

    /// Calls `f(cofacet, new_vertex)` for the remaining cofacets of diameter <=
    /// `threshold`, in the order of `next`, until `f` returns false.
    /// `threshold` must be the one given to `new`. The enumerator is not to be
    /// used afterwards.
    ///
    /// With a copy by rows 64 candidates are tested at a time (`accept_mask`).
    /// The calls are the same, bit for bit.
    #[inline(always)]
    pub fn for_each_under<F>(&mut self, threshold: ValueT, mut f: F)
    where
        F: FnMut(DiameterEntryT, IndexT) -> bool,
    {
        let own = self.simplex.get_diameter();
        if self.rows.is_empty() || self.v < 0 || own.is_nan() || !block_scan_requested() {
            while self.has_next(true) {
                let cofacet = self.next();
                if cofacet.get_diameter() <= threshold && !f(cofacet, self.last_vertex()) {
                    return;
                }
            }
            return;
        }

        let rows = self.rows;
        let count = self.num_vertices;
        let binomial = self.binomial_coeff;
        let modulus = self.modulus;
        let base = self.simplex.get_coefficient();
        let top = self.v as usize;
        // `k` of the simplex's vertices (stored largest first) lie at or
        // below the candidate being looked at; `next_own` is the largest.
        let mut k = self.k;
        let mut idx_below = self.idx_below;
        let mut idx_above = self.idx_above;
        let mut next = count - k as usize;
        let mut next_own: IndexT = if next < count {
            self.vertices[next]
        } else {
            -1
        };
        let mut coefficient = cofacet_coefficient(k, base, modulus);
        // used up, whichever way this returns
        self.v = -1;
        self.k = 0;
        let vertices = &self.vertices[..count];
        let starts = &self.row_starts[..count];

        let mut block = top / SCAN_BLOCK;
        loop {
            let at = block * SCAN_BLOCK;
            let len = (top + 1 - at).min(SCAN_BLOCK);
            let mut mask = accept_mask(rows, starts, at, len, own, threshold);
            while mask != 0 {
                let bit = 63 - mask.leading_zeros() as usize;
                mask ^= 1u64 << bit;
                let v = (at + bit) as IndexT;
                // Step over the simplex's own vertices down to `v`, exactly
                // as `next` does when its cursor reaches one. Their bits are
                // set whenever the simplex itself is under the threshold.
                let mut is_own = false;
                while next_own >= v {
                    is_own |= next_own == v;
                    idx_below -= binomial.get(next_own, k);
                    idx_above += binomial.get(next_own, k + 1);
                    k -= 1;
                    next += 1;
                    next_own = if next < count { vertices[next] } else { -1 };
                    coefficient = cofacet_coefficient(k, base, modulus);
                }
                if is_own {
                    continue;
                }
                let mut diameter = own;
                for &start in starts {
                    // SAFETY: `start` is `w * size` with `w < size`, and `v < size`.
                    diameter = diameter.max(unsafe { *rows.get_unchecked(start + v as usize) });
                }
                debug_assert!(diameter <= threshold);
                let index = idx_above + binomial.get(v, k + 1) + idx_below;
                if !f(DiameterEntryT::new(diameter, index, coefficient), v) {
                    return;
                }
            }
            if block == 0 {
                return;
            }
            block -= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::DenseDistanceMatrix;
    use crate::testing::{random_matrix, simplex, with_rows};
    use crate::types::coboundary_heap::simplex_index;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    /// A cofacet as (diameter bits, index, coefficient, new vertex).
    type Found = (u32, IndexT, CoefficientT, IndexT);

    fn found(cofacet: DiameterEntryT, new_vertex: IndexT) -> Found {
        (
            cofacet.get_diameter().to_bits(),
            cofacet.get_index(),
            cofacet.get_coefficient(),
            new_vertex,
        )
    }

    /// What `next` yields one at a time: how many candidates, and those up to
    /// the threshold, each with its place among them.
    fn one_by_one<M: DistanceMatrix>(
        mut e: Cofacets<'_, M>,
        threshold: f32,
        all_cofacets: bool,
    ) -> (usize, Vec<(usize, Found)>) {
        let (mut candidates, mut kept) = (0, Vec::new());
        while e.has_next(all_cofacets) {
            let cofacet = e.next();
            candidates += 1;
            if cofacet.get_diameter() <= threshold {
                kept.push((candidates, found(cofacet, e.last_vertex())));
            }
        }
        (candidates, kept)
    }

    fn modulus_and_coefficient(index: IndexT) -> (CoefficientT, CoefficientT) {
        match index % 3 {
            0 => (2, 1),
            1 => (47, 1),
            _ => (47, 5),
        }
    }

    /// The new vertex, put together with the simplex's own, must give the
    /// cofacet's index: the diameter table of the queue addresses it so.
    #[test]
    fn cofacets_name_their_new_vertex() {
        let mut rng = StdRng::seed_from_u64(7);
        let mut checked = 0usize;
        for n in [5usize, 6, 33, 70] {
            let matrix = random_matrix(n, 0, &mut rng);
            let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
            for dim in 1..=2 {
                for index in 0..binomial.get(n as IndexT, dim + 1) {
                    let s = DiameterEntryT::new(0.0, index, 1);
                    let mut e = Cofacets::new(s, dim, &matrix, &binomial, 47, f32::INFINITY);
                    let own: Vec<usize> =
                        e.simplex_vertices().iter().map(|&v| v as usize).collect();
                    assert_eq!(own.len(), dim as usize + 1);
                    assert!(own.windows(2).all(|w| w[0] > w[1]), "largest first");
                    while e.has_next(true) {
                        let cofacet = e.next();
                        let w = e.last_vertex() as usize;
                        assert!(w < n && !own.contains(&w));
                        let mut all = own.clone();
                        all.push(w);
                        all.sort_unstable_by(|a, b| b.cmp(a));
                        assert_eq!(simplex_index(&all), cofacet.get_index());
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 1_000_000, "checked {checked}");
    }

    /// Reading rows must give, for every simplex, the same candidates and the
    /// same accepted cofacets, bit for bit and in order, as reading through
    /// `get`, whether or not the reads are cut short.
    #[test]
    fn row_reads_enumerate_the_same_cofacets() {
        let mut rng = StdRng::seed_from_u64(31);
        let (mut simplices, mut accepted) = (0usize, 0usize);
        for kind in 0..5 {
            for n in [6usize, 33, 70, 140] {
                let through_get = random_matrix(n, kind, &mut rng);
                let by_rows = with_rows(through_get.clone());
                assert_eq!(by_rows.rows().len(), n * n);
                assert!(through_get.rows().is_empty());
                let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
                for dim in 1..=2 {
                    // Every simplex where that is cheap, every 23rd otherwise.
                    let count = binomial.get(n as IndexT, dim + 1);
                    let step = if count > 60_000 { 23 } else { 1 };
                    for index in (0..count).step_by(step) {
                        let (modulus, coefficient) = modulus_and_coefficient(index);
                        let s = simplex(&by_rows, &binomial, dim, index, coefficient);
                        for threshold in [1.0f32, 3.0, f32::INFINITY] {
                            for all in [true, false] {
                                let run = |m: &DenseDistanceMatrix, cut_short: bool| {
                                    let mut e =
                                        Cofacets::new(s, dim, m, &binomial, modulus, threshold);
                                    e.cut_short = cut_short;
                                    one_by_one(e, threshold, all)
                                };
                                let expected = run(&through_get, false);
                                let others =
                                    [(&through_get, true), (&by_rows, false), (&by_rows, true)];
                                for (m, cut_short) in others {
                                    assert_eq!(
                                        run(m, cut_short),
                                        expected,
                                        "{kind} {n} {dim} {index} {threshold} {all} {cut_short}"
                                    );
                                }
                                accepted += expected.1.len();
                            }
                        }
                        simplices += 1;
                    }
                }
            }
        }
        // The comparison must not pass on empty enumerations.
        assert!(
            simplices > 100_000 && accepted > 1_000_000,
            "{simplices} {accepted}"
        );
    }

    /// `for_each_under` must call back with exactly the cofacets the
    /// one-at-a-time loop accepts, bit for bit and in order, with the vertex
    /// each adds: from a fresh enumerator and from one `next` has already
    /// advanced, and it must stop where the callback says so.
    #[test]
    fn block_scan_enumerates_the_same_cofacets() {
        assert!(block_scan_requested());
        let mut rng = StdRng::seed_from_u64(57);
        let (mut simplices, mut accepted, mut rejected) = (0usize, 0usize, 0usize);
        for kind in 0..5 {
            for n in [6usize, 33, 64, 65, 70, 129, 200] {
                let matrix = with_rows(random_matrix(n, kind, &mut rng));
                let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
                for dim in 1..=2 {
                    let count = binomial.get(n as IndexT, dim + 1);
                    let step = (count / 3_000).max(1) as usize;
                    for index in (0..count).step_by(step) {
                        let (modulus, coefficient) = modulus_and_coefficient(index);
                        let s = simplex(&matrix, &binomial, dim, index, coefficient);
                        for threshold in [1.0f32, 3.0, f32::INFINITY] {
                            let ctx = format!("{kind} {n} {dim} {index} {threshold}");
                            let make =
                                || Cofacets::new(s, dim, &matrix, &binomial, modulus, threshold);
                            let (candidates, expected) = one_by_one(make(), threshold, true);
                            rejected += candidates - expected.len();
                            accepted += expected.len();
                            // `skip` candidates through `next` first, then the
                            // rest in one call
                            for skip in [0, 1, candidates / 3, candidates] {
                                let mut e = make();
                                for _ in 0..skip {
                                    e.next();
                                }
                                let mut got = Vec::new();
                                e.for_each_under(threshold, |c, v| {
                                    got.push(found(c, v));
                                    true
                                });
                                let rest = expected.iter().filter(|x| x.0 > skip).map(|x| x.1);
                                assert_eq!(got, rest.collect::<Vec<_>>(), "{ctx} {skip}");
                                assert!(!e.has_next(true) && !e.has_next(false));
                            }
                            // stopped by the callback after `stop` cofacets
                            for stop in [1, 2, 7] {
                                let mut got = Vec::new();
                                make().for_each_under(threshold, |c, v| {
                                    got.push(found(c, v));
                                    got.len() < stop
                                });
                                let first = expected.iter().take(stop).map(|x| x.1);
                                assert_eq!(got, first.collect::<Vec<_>>(), "{ctx} stop {stop}");
                            }
                        }
                        simplices += 1;
                    }
                }
            }
        }
        // The comparison must not pass on empty enumerations, nor on
        // enumerations the threshold never cuts.
        assert!(
            simplices > 100_000 && accepted > 1_000_000 && rejected > 1_000_000,
            "{simplices} {accepted} {rejected}"
        );
    }

    /// The two forms of the mask agree, with NaN and infinite distances in
    /// the rows, and a NaN never rejects a candidate.
    #[test]
    fn accept_masks_agree() {
        let mut rng = StdRng::seed_from_u64(91);
        let size = 150usize;
        let mut rows = vec![0f32; 3 * size];
        let mut set = 0u64;
        for round in 0..4_000 {
            for d in rows.iter_mut() {
                *d = match rng.gen_range(0..40) {
                    0 => f32::NAN,
                    1 => f32::INFINITY,
                    2 => 0.0,
                    _ => rng.gen_range(0.0f32..4.0),
                };
            }
            let starts = [0usize, size, 2 * size];
            let starts = &starts[..1 + round % 3];
            let at = rng.gen_range(0..size - 1);
            let len = rng.gen_range(1..=(size - at).min(SCAN_BLOCK));
            let own = rng.gen_range(0.0f32..2.0);
            for threshold in [1.5f32, 3.0, f32::INFINITY] {
                let mask = accept_mask(&rows, starts, at, len, own, threshold);
                assert_eq!(
                    mask,
                    accept_mask_portable(&rows, starts, at, len, own, threshold)
                );
                for i in 0..len {
                    let mut max = own;
                    for &start in starts {
                        max = max.max(rows[start + at + i]);
                    }
                    assert_eq!(mask >> i & 1 == 1, max <= threshold);
                }
                assert_eq!(mask >> (len - 1) >> 1, 0);
                set += mask.count_ones() as u64;
            }
        }
        assert!(set > 100_000, "{set}");
    }
}
