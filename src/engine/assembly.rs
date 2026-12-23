// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The columns of a dimension: its simplices, longest first, without the
//! pivots of the dimension below and, in the last dimension, without the ones
//! an apparent pair settles.

use super::apparent::ApparentOracle;
use crate::matrix::DistanceMatrix;
use crate::switches::forced;
use crate::types::{
    CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, PivotVal, ShortEdge, ValueT,
};
use crate::utils::{edge_ends, BinomialCoeffTable};
use rustc_hash::FxHashMap;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// The edge filter keeps one row of n bits per vertex. Above this size
/// (n = 23,170) the simplices are looked at one by one instead.
const EDGE_FILTER_MAX_BITSET_BYTES: usize = 1 << 26;

pub struct ColumnAssembler<'a, M> {
    dist: &'a M,
    n: IndexT,
    threshold: ValueT,
    binomial_coeff: &'a BinomialCoeffTable,
    modulus: CoefficientT,
    /// Find what an apparent pair settles edge by edge, with rows of bits,
    /// instead of simplex by simplex.
    edge_filter: bool,
}

/// What `append_cofacets` has to do with the simplices it finds.
#[derive(Clone, Copy)]
struct Wanted<'a> {
    /// Their dimension.
    dim: IndexT,
    /// The pivots of the dimension below; they are no columns.
    pivots: &'a FxHashMap<IndexT, PivotVal>,
    /// The birth sides of zero-apparent pairs are no columns either.
    filter_apparent: bool,
    /// List every simplex too, for the assembly of the next dimension.
    keep_simplices: bool,
}

impl<'a, M: DistanceMatrix> ColumnAssembler<'a, M> {
    pub fn new(
        dist: &'a M,
        threshold: ValueT,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: CoefficientT,
    ) -> Self {
        Self {
            dist,
            n: dist.size() as IndexT,
            threshold,
            binomial_coeff,
            modulus,
            edge_filter: forced("EDGEWISE_EDGE_FILTER").unwrap_or(true),
        }
    }

    fn oracle(&self) -> ApparentOracle<'a, M> {
        ApparentOracle {
            dist: self.dist,
            n: self.n,
            threshold: self.threshold,
            binomial_coeff: self.binomial_coeff,
            modulus: self.modulus,
        }
    }

    /// Is `simplex` the birth side of a zero-apparent pair? Such a column
    /// reduces to a zero-length bar without any work, and the reduction can
    /// find it again from the death side, so it need not be stored.
    fn is_apparent_birth(&self, simplex: DiameterEntryT, dim: IndexT) -> bool {
        self.oracle()
            .zero_apparent_cofacet(simplex, dim)
            .get_index()
            != -1
    }

    /// Remove apparent birth columns from an existing list, keeping the order.
    /// `edges` is every edge of the filtration, shortest first, if at hand.
    pub fn drop_apparent_birth_columns(
        &self,
        columns: &mut Vec<DiameterIndexT>,
        dim: IndexT,
        edges: &[ShortEdge],
    ) {
        if dim == 1 && self.edge_filter && !columns.is_empty() {
            let mut left = columns.len();
            let kept = self.edges_without_apparent_cofacet(edges, left, |i| {
                let listed = left > 0 && columns[left - 1].get_index() == edges[i].get_index();
                left -= listed as usize;
                listed
            });
            if let Some(kept) = kept {
                *columns = kept;
                return;
            }
        }
        let stored = |c: &DiameterIndexT| {
            !self.is_apparent_birth(DiameterEntryT::new(c.get_diameter(), c.get_index(), 1), dim)
        };
        #[cfg(feature = "parallel")]
        {
            *columns = columns.par_iter().copied().filter(stored).collect();
        }
        #[cfg(not(feature = "parallel"))]
        columns.retain(stored);
    }

    /// The loops among `edges` (every edge, shortest first) that are not the
    /// birth side of a zero-apparent pair, longest first. `tree` holds the
    /// ranks of the edges that close no loop. None as below.
    pub fn loops_without_apparent_cofacet(
        &self,
        edges: &[ShortEdge],
        tree: &[usize],
    ) -> Option<Vec<DiameterIndexT>> {
        if !self.edge_filter {
            return None;
        }
        let mut tree = tree.iter().peekable();
        self.edges_without_apparent_cofacet(edges, edges.len() - tree.len(), |i| {
            tree.next_if(|&&t| t == i).is_none()
        })
    }

    /// The columns that are not the birth side of a zero-apparent pair: the
    /// same set `is_apparent_birth` keeps, found with one bit row per vertex
    /// instead of a cofacet search per edge. `edges` is every edge, shortest
    /// first; `is_column(i)` says whether `edges[i]` is one of the `left`
    /// columns and is asked in that order. None when the list does not have
    /// that form.
    ///
    /// The cofacets of e = (u, v) of the same diameter are (e, w) with w in
    /// L(e) = { w : d(u, w) <= |e| and d(v, w) <= |e| }, and the one of largest
    /// index has the largest w. If both its other edges are shorter than e,
    /// then e is its only facet of that diameter and the two are a pair. If one
    /// of them is as long as e, the per-edge test decides.
    fn edges_without_apparent_cofacet(
        &self,
        edges: &[ShortEdge],
        mut left: usize,
        mut is_column: impl FnMut(usize) -> bool,
    ) -> Option<Vec<DiameterIndexT>> {
        // `edge_filter_applies` only looks at the two ends and the length
        let ends = edges.first().zip(edges.last());
        let ends = ends.map(|(a, b)| [a.get_diameter(), b.get_diameter()]);
        if !self.edge_filter_applies(ends, edges.len()) {
            return None;
        }
        let n = self.n as usize;
        let words = n.div_ceil(64);
        let mut rows = vec![0u64; n * words];
        let mut kept = Vec::new();
        let mut from = 0;
        while from < edges.len() && left > 0 {
            let length = edges[from].get_diameter();
            let mut to = from;
            // Equal lengths count as joined, so the whole class goes in first.
            while to < edges.len() && edges[to].get_diameter() == length {
                let (u, v) = edges[to].ends();
                rows[u * words + (v >> 6)] |= 1u64 << (v & 63);
                rows[v * words + (u >> 6)] |= 1u64 << (u & 63);
                to += 1;
            }
            if to == from {
                return None; // not a number
            }
            for (i, e) in edges.iter().enumerate().take(to).skip(from) {
                if !is_column(i) {
                    continue; // an edge that joined two components
                }
                left -= 1;
                let (u, v) = e.ends();
                let (row_u, row_v) = (&rows[u * words..][..words], &rows[v * words..][..words]);
                let top = (0..words).rev().find_map(|k| {
                    let both = row_u[k] & row_v[k];
                    (both != 0).then(|| k * 64 + 63 - both.leading_zeros() as usize)
                });
                let paired = match top {
                    None => false,
                    Some(_) if to - from == 1 => true,
                    Some(w) => {
                        let shorter =
                            |x: usize| self.dist.get(x.max(w) as _, x.min(w) as _) < length;
                        (shorter(u) && shorter(v))
                            || self
                                .is_apparent_birth(DiameterEntryT::new(length, e.get_index(), 1), 1)
                    }
                };
                if !paired {
                    kept.push((*e).into());
                }
            }
            from = to;
        }
        if left > 0 {
            return None;
        }
        kept.reverse();
        Some(kept)
    }

    /// Can the triangles be assembled edge by edge? The bit rows stand in for
    /// the distance matrix, so the listed edges must be exactly the pairs the
    /// cofacet enumerator accepts, all of finite length. An infinite
    /// threshold accepts every pair, so the list must then be complete.
    /// `ends` are the lengths at the two ends of the sorted list, `count` its
    /// length.
    fn edge_filter_applies(&self, ends: Option<[ValueT; 2]>, count: usize) -> bool {
        let n = self.n as usize;
        ends.is_some_and(|e| e.iter().all(|d| d.is_finite()))
            && (self.threshold.is_finite() || count == n * (n - 1) / 2)
            && n * n.div_ceil(64) * 8 <= EDGE_FILTER_MAX_BITSET_BYTES
    }

    /// The triangle on three vertices, with its diameter computed the way the
    /// cofacet enumerator does it (the edge of the two smaller vertices, then
    /// the largest vertex against each), so the bits are the same.
    #[inline]
    fn triangle(&self, u: usize, v: usize, w: usize) -> DiameterIndexT {
        let mut t = [u, v, w];
        t.sort_unstable();
        let [c, b, a] = t;
        let diameter = self
            .dist
            .get(b, c)
            .max(self.dist.get(a, b))
            .max(self.dist.get(a, c));
        let index = self.binomial_coeff.get(a as IndexT, 3)
            + self.binomial_coeff.get(b as IndexT, 2)
            + c as IndexT;
        DiameterIndexT::new(diameter, index)
    }

    /// The columns of a filtered last dimension when it is dimension 2: every
    /// triangle that is neither the birth side of a zero-apparent pair nor a
    /// pivot of dimension 1. The same as `append_cofacets` finds, without
    /// visiting each triangle on its own.
    ///
    /// A triangle is its longest edge e = (u, v) plus a vertex w of the lune
    /// L(e) = { w : d(u, w) <= |e| and d(v, w) <= |e| }. Edges are taken from
    /// short to long and each vertex keeps a bit row of the vertices it is
    /// joined to so far, so L(e) is one AND of two rows.
    ///
    /// If no other edge has the length of e, the cofacets of (e, w) of the
    /// same diameter are (e, w, x) with x in L(e) and d(w, x) <= |e|, the one
    /// of largest index has the largest such x, and its facets of that
    /// diameter are the two that contain e. So (e, w) is the birth side of a
    /// zero-apparent pair exactly when some x > w lies in L(e) and in the row
    /// of w.
    ///
    /// Edges that share their length break that argument: a triangle may
    /// have several longest edges. It then belongs to the one of smallest
    /// index and takes the per-triangle test.
    ///
    /// `edges` is in assembly order (longest first). The list is cut into
    /// pieces between lengths; a piece first joins every shorter edge, so the
    /// pieces are independent and run on all threads.
    fn triangles_by_longest_edge(
        &self,
        edges: &[DiameterIndexT],
        pivots: &FxHashMap<IndexT, PivotVal>,
    ) -> Vec<DiameterIndexT> {
        #[cfg(feature = "parallel")]
        let wanted = match rayon::current_num_threads() {
            1 => 1,
            threads => 4 * threads,
        };
        #[cfg(not(feature = "parallel"))]
        let wanted = 1;
        let mut cuts = vec![0];
        for piece in 1..wanted {
            let mut cut = edges.len() * piece / wanted;
            while cut > 0
                && cut < edges.len()
                && edges[cut - 1].get_diameter() == edges[cut].get_diameter()
            {
                cut += 1;
            }
            if cut > *cuts.last().unwrap() && cut < edges.len() {
                cuts.push(cut);
            }
        }
        cuts.push(edges.len());
        let piece = |ends: &[usize]| self.triangles_of_edges(edges, ends[0], ends[1], pivots);
        #[cfg(feature = "parallel")]
        let found: Vec<_> = cuts.par_windows(2).map(piece).collect();
        #[cfg(not(feature = "parallel"))]
        let found: Vec<_> = cuts.windows(2).map(piece).collect();
        let joined = found.into_iter().reduce(|mut columns, more| {
            columns.extend(more);
            columns
        });
        joined.unwrap_or_default()
    }

    /// One piece of `triangles_by_longest_edge`: the columns whose longest edge
    /// is in `edges[from..to]`. `from` and `to` lie between lengths.
    fn triangles_of_edges(
        &self,
        edges: &[DiameterIndexT],
        from: usize,
        to: usize,
        pivots: &FxHashMap<IndexT, PivotVal>,
    ) -> Vec<DiameterIndexT> {
        let n = self.n as usize;
        let words = n.div_ceil(64);
        let mut rows = vec![0u64; n * words];
        let mut lune = vec![0u64; words];
        let mut stored = Vec::new();
        let join = |rows: &mut [u64], e: &DiameterIndexT| {
            let (u, v) = edge_ends(e.get_index());
            rows[u * words + (v >> 6)] |= 1u64 << (v & 63);
            rows[v * words + (u >> 6)] |= 1u64 << (u & 63);
        };
        for e in &edges[to..] {
            join(&mut rows, e);
        }

        // Longest first in the list, so walk it backwards, one length at a time.
        let mut end = to;
        while end > from {
            let length = edges[end - 1].get_diameter();
            let mut start = end - 1;
            while start > from && edges[start - 1].get_diameter() == length {
                start -= 1;
            }
            let class = &edges[start..end];
            end = start;

            // Equal lengths count as joined, so the whole class goes in first.
            for e in class {
                join(&mut rows, e);
            }
            let unique = class.len() == 1;

            for e in class {
                let (u, v) = edge_ends(e.get_index());
                let row_u = &rows[u * words..(u + 1) * words];
                let row_v = &rows[v * words..(v + 1) * words];
                let mut top = None;
                for (k, (slot, (a, b))) in lune.iter_mut().zip(row_u.iter().zip(row_v)).enumerate()
                {
                    *slot = a & b;
                    if *slot != 0 {
                        top = Some(k);
                    }
                }
                let Some(top) = top else {
                    continue;
                };
                for k in 0..=top {
                    let mut left = lune[k];
                    while left != 0 {
                        let bit = left.trailing_zeros() as usize;
                        left &= left - 1;
                        let w = k * 64 + bit;
                        if unique {
                            let row_w = &rows[w * words..(w + 1) * words];
                            let above = if bit == 63 { 0 } else { !0u64 << (bit + 1) };
                            let mut paired = lune[k] & row_w[k] & above != 0;
                            let mut s = k + 1;
                            while !paired && s <= top {
                                paired = lune[s] & row_w[s] != 0;
                                s += 1;
                            }
                            if !paired {
                                let triangle = self.triangle(u, v, w);
                                if !pivots.contains_key(&triangle.get_index()) {
                                    stored.push(triangle);
                                }
                            }
                        } else {
                            let owned_by_other = |x: usize| {
                                let (hi, lo) = if x > w { (x, w) } else { (w, x) };
                                self.dist.get(hi, lo) == length
                                    && self.binomial_coeff.get(hi as IndexT, 2) + (lo as IndexT)
                                        < e.get_index()
                            };
                            if owned_by_other(u) || owned_by_other(v) {
                                continue;
                            }
                            // Its youngest cofacet of the same length adds s.
                            // Of the facets of that length, the one left by
                            // removing the largest vertex is the oldest: the
                            // pair is apparent if no vertex above s leaves one.
                            let row_w = &rows[w * words..(w + 1) * words];
                            let above_w = (k..=top).rev().find_map(|j| {
                                let both = lune[j] & row_w[j];
                                (both != 0).then(|| j * 64 + 63 - both.leading_zeros() as usize)
                            });
                            let paired = above_w.is_some_and(|s| {
                                let long = |a: usize, b: usize| {
                                    self.dist.get(a.max(b), a.min(b)) == length
                                };
                                let older = |x: usize, y: usize| {
                                    x > s && (long(y, w) || long(y, s) || long(w, s))
                                };
                                s > w && !older(u, v) && !older(v, u)
                            });
                            if !paired {
                                let triangle = self.triangle(u, v, w);
                                if !pivots.contains_key(&triangle.get_index()) {
                                    stored.push(triangle);
                                }
                            }
                        }
                    }
                }
            }
        }
        stored
    }

    /// The simplices whose facet without their largest vertex is `simplex`:
    /// so every simplex is found once, from one parent. A pivot is no column
    /// but still a parent of simplices of the next dimension.
    fn append_cofacets(
        &self,
        simplex: &DiameterIndexT,
        wanted: Wanted<'_>,
        columns: &mut Vec<DiameterIndexT>,
        simplices: &mut Vec<DiameterIndexT>,
    ) {
        let entry = DiameterEntryT::new(simplex.get_diameter(), simplex.get_index(), 1);
        let mut cofacets = self.oracle().cofacets(entry, wanted.dim - 1);
        while cofacets.has_next(false) {
            let cofacet = cofacets.next();
            if cofacet.get_diameter() <= self.threshold {
                let index = cofacet.get_index();
                let entry = DiameterIndexT::new(cofacet.get_diameter(), index);
                if wanted.keep_simplices {
                    simplices.push(entry);
                }
                // The apparent pairs first: they settle nearly all, which then
                // never reach the hash map.
                if wanted.filter_apparent && self.is_apparent_birth(cofacet, wanted.dim) {
                    continue;
                }
                if !wanted.pivots.contains_key(&index) {
                    columns.push(entry);
                }
            }
        }
    }

    /// `append_cofacets` for every parent.
    fn append_all_cofacets(
        &self,
        parents: &[DiameterIndexT],
        wanted: Wanted<'_>,
        columns: &mut Vec<DiameterIndexT>,
        simplices: &mut Vec<DiameterIndexT>,
    ) {
        #[cfg(feature = "parallel")]
        if rayon::current_num_threads() > 1 {
            // What the threads find is held twice until it is put together. So
            // the parents go in batches with at most 2^18 cofacets, unless only
            // the few columns that pass the filter are kept.
            let (batch, piece) = if wanted.filter_apparent && !wanted.keep_simplices {
                (parents.len().max(1), 64)
            } else {
                let of_one_parent = (self.n - wanted.dim + 1).max(1) as usize;
                (((1 << 18) / of_one_parent).clamp(1, 4096), 1)
            };
            for batch in parents.chunks(batch) {
                let find = |parents: &[DiameterIndexT]| {
                    let (mut columns, mut simplices) = (Vec::new(), Vec::new());
                    for simplex in parents {
                        self.append_cofacets(simplex, wanted, &mut columns, &mut simplices);
                    }
                    (columns, simplices)
                };
                let found: Vec<_> = batch.par_chunks(piece).map(find).collect();
                columns.reserve(found.iter().map(|f| f.0.len()).sum());
                for (some_columns, some_simplices) in found {
                    columns.extend(some_columns);
                    simplices.extend(some_simplices);
                }
            }
            return;
        }
        for simplex in parents {
            self.append_cofacets(simplex, wanted, columns, simplices);
        }
    }

    /// The columns of dimension `dim`, longest first. `simplices` holds every
    /// simplex of the dimension below and receives those of `dim` when a later
    /// dimension will need them (`dim < dim_max`).
    ///
    /// With `filter_apparent` the birth sides of zero-apparent pairs are left
    /// out. `compute_pairs` must then run with `apparent_on_the_fly`, or the
    /// pairs are lost.
    pub fn assemble_columns_to_reduce(
        &self,
        simplices: &mut Vec<DiameterIndexT>,
        columns: &mut Vec<DiameterIndexT>,
        pivots: &FxHashMap<IndexT, PivotVal>,
        dim: IndexT,
        dim_max: IndexT,
        filter_apparent: bool,
    ) {
        let wanted = Wanted {
            dim,
            pivots,
            filter_apparent,
            keep_simplices: dim < dim_max,
        };
        let parents = std::mem::take(simplices);
        let ends = parents.first().zip(parents.last());
        let ends = ends.map(|(a, b)| [a.get_diameter(), b.get_diameter()]);
        if self.edge_filter
            && filter_apparent
            && !wanted.keep_simplices
            && dim == 2
            && self.edge_filter_applies(ends, parents.len())
        {
            *columns = self.triangles_by_longest_edge(&parents, pivots);
        } else {
            columns.clear();
            self.append_all_cofacets(&parents, wanted, columns, simplices);
        }
        drop(parents);

        #[cfg(feature = "parallel")]
        columns.par_sort_unstable();
        #[cfg(not(feature = "parallel"))]
        columns.sort_unstable();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::{DenseDistanceMatrix, SparseDistanceMatrix};
    use crate::testing::{random_matrix, with_rows};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    const PRIME: CoefficientT = 47;

    /// Runs `check` on one thread and on several.
    fn on_threads(check: impl Fn() + Send + Sync) {
        #[cfg(feature = "parallel")]
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
            pool.build().unwrap().install(&check);
        }
        #[cfg(not(feature = "parallel"))]
        check();
    }

    /// Diameters bit for bit, and indices.
    type Keys = Vec<(u32, IndexT)>;

    fn keys(columns: &[DiameterIndexT]) -> Keys {
        columns
            .iter()
            .map(|c| (c.get_diameter().to_bits(), c.get_index()))
            .collect()
    }

    /// Every simplex with `size` vertices up to the threshold in the order of
    /// the reduction, found without the enumerator.
    fn cliques(
        matrix: &DenseDistanceMatrix,
        binomial: &BinomialCoeffTable,
        size: usize,
        threshold: f32,
    ) -> Vec<DiameterIndexT> {
        let mut found: Vec<(Vec<usize>, f32, IndexT)> = vec![(vec![], 0.0, 0)];
        for k in 1..=size {
            let mut larger = Vec::new();
            for (vertices, diameter, index) in &found {
                for v in vertices.last().map_or(0, |v| v + 1)..matrix.size() {
                    let lengths = vertices.iter().map(|&w| matrix.get(v, w));
                    let diameter = lengths.fold(*diameter, f32::max);
                    if diameter <= threshold {
                        let index = index + binomial.get(v as IndexT, k as IndexT);
                        larger.push(([&vertices[..], &[v]].concat(), diameter, index));
                    }
                }
            }
            found = larger;
        }
        let mut simplices: Vec<_> = found
            .iter()
            .map(|(_, diameter, index)| DiameterIndexT::new(*diameter, *index))
            .collect();
        simplices.sort_unstable_by(|a, b| {
            b.get_diameter()
                .total_cmp(&a.get_diameter())
                .then_with(|| a.get_index().cmp(&b.get_index()))
        });
        simplices
    }

    /// The columns are the simplices without the pivots, the simplices for the
    /// next dimension are all of them, and there are none after the last.
    fn check_against_cliques(matrix: &DenseDistanceMatrix, threshold: f32, dim: IndexT) {
        let n = matrix.size() as IndexT;
        let binomial = BinomialCoeffTable::new(n, dim + 3).unwrap();
        let every = cliques(matrix, &binomial, dim as usize + 1, threshold);
        let third = every.iter().step_by(3).enumerate();
        let pivots: FxHashMap<_, _> = third
            .map(|(i, e)| (e.get_index(), PivotVal::new(i, 1)))
            .collect();
        let mut expected = every.clone();
        expected.retain(|e| !pivots.contains_key(&e.get_index()));
        let assembler = ColumnAssembler::new(matrix, threshold, &binomial, PRIME);
        for dim_max in [dim, dim + 1] {
            let ctx = format!("{n} {threshold} {dim} {dim_max}");
            let mut simplices = cliques(matrix, &binomial, dim as usize, threshold);
            let mut columns = vec![DiameterIndexT::new(99.0, -1)];
            assembler.assemble_columns_to_reduce(
                &mut simplices,
                &mut columns,
                &pivots,
                dim,
                dim_max,
                false,
            );
            assert_eq!(columns, expected, "{ctx}");
            simplices.sort_unstable();
            assert_eq!(simplices, if dim < dim_max { &every[..] } else { &[] }, "{ctx}");
        }
    }

    #[test]
    fn columns_are_the_simplices_without_the_pivots() {
        on_threads(|| {
            let mut rng = StdRng::seed_from_u64(11);
            for kind in 0..5 {
                let matrix = random_matrix(9, kind, &mut rng);
                for threshold in [1.0, 2.0, f32::INFINITY] {
                    for dim in 2..=4 {
                        check_against_cliques(&matrix, threshold, dim);
                    }
                }
            }
            // 8,128 edges, in batches of 2,064
            check_against_cliques(&random_matrix(128, 1, &mut rng), 4.0, 2);
        });
    }

    /// The columns of a filtered dimension 2, triangle by triangle and edge by
    /// edge, and whether the second way applies.
    fn filtered_triangles<M: DistanceMatrix>(
        dist: &M,
        threshold: f32,
    ) -> ([Keys; 2], bool) {
        let n = dist.size() as IndexT;
        let binomial = BinomialCoeffTable::new(n, 5).unwrap();
        let mut edges = dist.edges_under_threshold(threshold);
        edges.reverse();
        // Some triangles are already pivots, as after a reduction.
        let pivots: FxHashMap<_, _> = (0..binomial.get(n, 3))
            .step_by(7)
            .map(|index| (index, PivotVal::new(0, 1)))
            .collect();
        let mut assembler = ColumnAssembler::new(dist, threshold, &binomial, PRIME);
        let found = [false, true].map(|edge_filter| {
            assembler.edge_filter = edge_filter;
            let (mut parents, mut columns) = (edges.clone(), Vec::new());
            assembler.assemble_columns_to_reduce(
                &mut parents,
                &mut columns,
                &pivots,
                2,
                2,
                true,
            );
            assert!(parents.is_empty());
            keys(&columns)
        });
        let ends = [edges[0], edges[edges.len() - 1]].map(|e| e.get_diameter());
        let applies = assembler.edge_filter_applies(Some(ends), edges.len());
        (found, applies)
    }

    /// Same columns, same order, same bits, on the dense and on the sparse
    /// matrix. Sizes above 64 and 128 put the lune in two and three words.
    #[test]
    fn edge_filter_matches_the_assembly_by_triangles() {
        on_threads(|| {
            let mut rng = StdRng::seed_from_u64(5);
            let (mut cases, mut stored, mut triangles) = (0usize, 0usize, 0usize);
            for kind in 0..5 {
                for n in [6usize, 33, 70, 140] {
                    let m = random_matrix(n, kind, &mut rng);
                    let missing = kind == 2 || kind == 3;
                    for threshold in [1.0f32, 3.0, f32::INFINITY] {
                        let ctx = format!("{kind} {n} {threshold}");
                        let ([one_by_one, by_edges], applied) = filtered_triangles(&m, threshold);
                        assert_eq!(one_by_one, by_edges, "dense {ctx}");
                        assert_eq!(applied, threshold.is_finite() || !missing, "dense {ctx}");
                        if applied {
                            cases += 1;
                            stored += by_edges.len();
                            triangles += n * (n - 1) * (n - 2) / 6;
                        }
                        if threshold.is_finite() {
                            let sparse = SparseDistanceMatrix::from_dense(&m, threshold);
                            let ([one_by_one, by_edges], applied) =
                                filtered_triangles(&sparse, threshold);
                            assert_eq!(one_by_one, by_edges, "sparse {ctx}");
                            assert!(applied, "sparse {ctx}");
                            cases += 1;
                        }
                    }
                }
            }
            // The comparison must not pass by taking one route twice or by
            // keeping nothing or everything.
            assert!(cases >= 90, "{cases}");
            assert!(
                stored > 1000 && stored * 2 < triangles,
                "{stored} of {triangles}"
            );
        });
    }

    /// The bit rows must keep exactly the edges the test of one edge keeps, in
    /// the same order, with many equal lengths, zero lengths and missing pairs.
    #[test]
    fn edge_rows_keep_the_same_edges() {
        let mut rng = StdRng::seed_from_u64(3);
        let (mut used, mut dropped) = (0, 0);
        for round in 0..600 {
            let n = rng.gen_range(3..90usize);
            let m = with_rows(random_matrix(n, round % 5, &mut rng));
            let binomial = BinomialCoeffTable::new(n as IndexT, 4).unwrap();
            for threshold in [1.0f32, 3.0, 12.0, f32::INFINITY] {
                let edges = m.short_edges_under_threshold(threshold).unwrap();
                // some edges are gone already, as after dimension 0
                let (mut tree, mut columns) = (Vec::new(), Vec::new());
                for (i, &e) in edges.iter().enumerate() {
                    if rng.gen_bool(0.1) {
                        tree.push(i);
                    } else {
                        columns.push(DiameterIndexT::from(e));
                    }
                }
                columns.reverse();
                let mut a = ColumnAssembler::new(&m, threshold, &binomial, PRIME);
                a.edge_filter = false;
                let mut one_by_one = columns.clone();
                a.drop_apparent_birth_columns(&mut one_by_one, 1, &edges);
                a.edge_filter = true;
                if let Some(by_rows) = a.loops_without_apparent_cofacet(&edges, &tree) {
                    let mut from_list = columns.clone();
                    a.drop_apparent_birth_columns(&mut from_list, 1, &edges);
                    assert_eq!(keys(&from_list), keys(&by_rows));
                    assert_eq!(keys(&by_rows), keys(&one_by_one), "{round} {n} {threshold}");
                    used += 1;
                    dropped += columns.len() - by_rows.len();
                }
            }
        }
        assert!(used > 1500 && dropped > 100_000, "{used} {dropped}");
    }
}
