use crate::ripser::core::apparent::ApparentOracle;
use crate::ripser::matrix::dense::get_max_vertex;
use crate::ripser::matrix::traits::{DistanceMatrix, EdgeProvider, HasCofacets, VertexBirth};
use crate::ripser::types::{
    CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, PivotVal, ShortEdge, ValueT,
};
use crate::ripser::utils::BinomialCoeffTable;
use rustc_hash::FxHashMap;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// Call counters for the assembly phase, gated behind `apparent-stats`.
/// Atomics rather than thread_local for the same reason as the pre-pass
/// counters: assembly runs on rayon workers while the STATS line prints on the
/// calling thread, so per-thread counters read back as zero.
///
/// These exist to decide one question: could the pivot map be replaced by a
/// SORTED ARRAY (ripser++'s design) without making assembly quadratic-ish?
/// `contains_key` on a sorted array is O(log n) with a cache miss per probe,
/// so the call count is what decides whether that trade is viable.
#[cfg(feature = "apparent-stats")]
pub mod assembly_stats {
    use std::sync::atomic::{AtomicU64, Ordering};
    pub static MEMBERSHIP: AtomicU64 = AtomicU64::new(0);
    pub static COFACET_VISITS: AtomicU64 = AtomicU64::new(0);
    #[inline]
    pub fn count_membership() {
        MEMBERSHIP.fetch_add(1, Ordering::Relaxed);
    }
    #[inline]
    pub fn count_cofacet_visit() {
        COFACET_VISITS.fetch_add(1, Ordering::Relaxed);
    }
}

#[cfg(not(feature = "apparent-stats"))]
pub mod assembly_stats {
    #[inline(always)]
    pub fn count_membership() {}
    #[inline(always)]
    pub fn count_cofacet_visit() {}
}

/// One line per dimension when CANNS_RIPSER_STATS is set.
pub fn report_assembly_stats(dim: IndexT) {
    #[cfg(feature = "apparent-stats")]
    if std::env::var("CANNS_RIPSER_STATS").is_ok() {
        use std::sync::atomic::Ordering;
        eprintln!(
            "ASSEMBLYSTATS dim={dim} membership_calls={} cofacet_visits={}",
            assembly_stats::MEMBERSHIP.load(Ordering::Relaxed),
            assembly_stats::COFACET_VISITS.load(Ordering::Relaxed)
        );
    }
    #[cfg(not(feature = "apparent-stats"))]
    let _ = dim;
}

/// On by default. `CANNS_RIPSER_EDGE_FILTER=0` sends the last dimension's
/// triangles back through the per-triangle assembly (kept for A/B checks).
pub fn edge_filter_requested() -> bool {
    super::reduction::env_forced("CANNS_RIPSER_EDGE_FILTER").unwrap_or(true)
}

/// The edge filter keeps one row of n bits per vertex. Above this size
/// (n = 23,170) the per-triangle assembly is used instead.
const EDGE_FILTER_MAX_BITSET_BYTES: usize = 1 << 26;

// Column assembly coordinator
pub struct ColumnAssembler<M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + HasCofacets + Sync,
{
    pub dist: M,
    pub n: IndexT,
    pub threshold: ValueT,
    pub binomial_coeff: BinomialCoeffTable,
    pub modulus: CoefficientT,
    pub verbose: bool,
    /// CANNS_RIPSER_EDGE_FILTER: assemble the triangles of a filtered last
    /// dimension edge by edge (`assemble_triangles_by_longest_edge`).
    pub edge_filter: bool,
}

impl<M> ColumnAssembler<M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + HasCofacets + Sync,
{
    pub fn new(
        dist: M,
        n: IndexT,
        threshold: ValueT,
        binomial_coeff: BinomialCoeffTable,
        modulus: CoefficientT,
        verbose: bool,
    ) -> Self {
        Self {
            dist,
            n,
            threshold,
            binomial_coeff,
            modulus,
            verbose,
            edge_filter: edge_filter_requested(),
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

    fn oracle(&self) -> ApparentOracle<'_, M> {
        ApparentOracle {
            dist: &self.dist,
            n: self.n,
            threshold: self.threshold,
            binomial_coeff: &self.binomial_coeff,
            modulus: self.modulus,
        }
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

    /// Endpoints (larger, smaller) of the edge `C(u, 2) + v`.
    #[inline]
    fn edge_ends(&self, index: IndexT) -> (usize, usize) {
        let u = get_max_vertex(index, 2, self.n - 1, &self.binomial_coeff);
        (u as usize, (index - self.binomial_coeff.get(u, 2)) as usize)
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
    /// pivot of dimension 1. Same set as `append_cofacets` with
    /// `filter_apparent`, found without visiting each triangle on its own.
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
    fn assemble_triangles_by_longest_edge(
        &self,
        edges: &[DiameterIndexT],
        pivot_column_index: &FxHashMap<IndexT, PivotVal>,
        columns: &mut Vec<DiameterIndexT>,
    ) {
        let t_start = std::time::Instant::now();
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
        let piece =
            |ends: &[usize]| self.triangles_of_edges(edges, ends[0], ends[1], pivot_column_index);
        #[cfg(feature = "parallel")]
        let found: Vec<_> = cuts.par_windows(2).map(piece).collect();
        #[cfg(not(feature = "parallel"))]
        let found: Vec<_> = cuts.windows(2).map(piece).collect();

        let (mut tied_edges, mut tied_triangles) = (0usize, 0usize);
        columns.reserve_exact(found.iter().map(|f| f.0.len()).sum());
        for (stored, tied_e, tied_t) in found {
            columns.extend(stored);
            tied_edges += tied_e;
            tied_triangles += tied_t;
        }
        if std::env::var("CANNS_RIPSER_STATS").is_ok() {
            eprintln!(
                "EDGESTATS dim=2 edges={} pieces={} tied_edges={tied_edges} \
                 tied_triangles={tied_triangles} stored_columns={} s={:.3}",
                edges.len(),
                cuts.len() - 1,
                columns.len(),
                t_start.elapsed().as_secs_f64()
            );
        }
    }

    /// One piece of `assemble_triangles_by_longest_edge`: the stored
    /// triangles whose longest edge is in `edges[from..to]`, and how many
    /// tied edges and triangles took the per-triangle test. `from` and `to`
    /// lie between lengths.
    fn triangles_of_edges(
        &self,
        edges: &[DiameterIndexT],
        from: usize,
        to: usize,
        pivot_column_index: &FxHashMap<IndexT, PivotVal>,
    ) -> (Vec<DiameterIndexT>, usize, usize) {
        let n = self.n as usize;
        let words = n.div_ceil(64);
        let mut rows = vec![0u64; n * words];
        let mut lune = vec![0u64; words];
        let mut stored = Vec::new();
        let (mut tied_edges, mut tied_triangles) = (0usize, 0usize);
        let join = |rows: &mut [u64], e: &DiameterIndexT| {
            let (u, v) = self.edge_ends(e.get_index());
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
            if !unique {
                tied_edges += class.len();
            }

            for e in class {
                let (u, v) = self.edge_ends(e.get_index());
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
                                assembly_stats::count_membership();
                                if !pivot_column_index.contains_key(&triangle.get_index()) {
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
                            tied_triangles += 1;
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
                                if !pivot_column_index.contains_key(&triangle.get_index()) {
                                    stored.push(triangle);
                                }
                            }
                        }
                    }
                }
            }
        }
        (stored, tied_edges, tied_triangles)
    }

    /// Keep the original enumerator arithmetic and threshold comparison.
    /// Clearing only removes reduction columns; it MUST NOT remove parent
    /// simplices needed for a subsequent dimension.
    #[allow(clippy::too_many_arguments)] // Explicit inputs keep shared and per-batch buffers separate.
    fn append_cofacets(
        &self,
        simplex: &DiameterIndexT,
        actual_dim: IndexT,
        dim: IndexT,
        keep_next_simplices: bool,
        filter_apparent: bool,
        pivot_column_index: &FxHashMap<IndexT, PivotVal>,
        columns: &mut Vec<DiameterIndexT>,
        next_simplices: &mut Vec<DiameterIndexT>,
    ) {
        let mut cofacets = self.dist.make_enumerator(
            DiameterEntryT::new(simplex.get_diameter(), simplex.get_index(), 1),
            actual_dim,
            self.n,
            &self.binomial_coeff,
            self.modulus,
            self.threshold,
        );
        while cofacets.has_next(false) {
            let cofacet = cofacets.next();
            assembly_stats::count_cofacet_visit();
            if cofacet.get_diameter() <= self.threshold {
                let idx = cofacet.get_index();
                let entry = DiameterIndexT::new(cofacet.get_diameter(), idx);
                if keep_next_simplices {
                    next_simplices.push(entry);
                }
                // Before the membership probe: at 1200 points it settles 99.9%
                // of the triangles, which then never reach the hash map.
                // `next()` gives coefficient +-1; the test needs only the index.
                if filter_apparent && self.is_apparent_birth(cofacet, dim) {
                    continue;
                }
                assembly_stats::count_membership();
                // NEGATIVE RESULT, kept so it is not retried: a 256 MB Bloom
                // filter in front of this measured 3.2% SLOWER (68.2 s -> 70.4 s
                // over two interleaved passes).
                //
                // The reason is a wrong assumption, not a bad filter. Each
                // dimension's assembly only ever sees THAT dimension's pivot
                // map: assembling dim=2 uses dim=1's map, which has 718,201
                // entries (~4.4 MB) and is entirely cache-resident. The 2.87e8
                // membership queries therefore never touch the 13.1 GB table,
                // so there is no DRAM round trip to hide and the filter is pure
                // overhead. A filter only pays where the probed structure
                // actually misses cache.
                let is_pivot = pivot_column_index.contains_key(&idx);
                if !is_pivot {
                    columns.push(entry);
                }
            }
        }
    }

    pub fn assemble_columns_to_reduce(
        &self,
        simplices: &mut Vec<DiameterIndexT>,
        columns_to_reduce: &mut Vec<DiameterIndexT>,
        pivot_column_index: &mut FxHashMap<IndexT, PivotVal>,
        dim: IndexT,
        dim_max: IndexT,
        // Drop the birth side of zero-apparent pairs. The caller must then run
        // `compute_pairs` with `apparent_on_the_fly`, or the pairs are lost.
        filter_apparent: bool,
    ) {
        let actual_dim = dim - 1;
        columns_to_reduce.clear();

        // `dim` is the dimension being assembled. Its simplices are only
        // needed as parents if a later dimension will be assembled.
        let keep_next_simplices = dim < dim_max;
        let mut next_simplices = Vec::new();

        // CPU fallback paths, skipped when the GPU path succeeded.
        #[allow(unused_mut)]
        // True when the device already returned the columns in the order the
        // reduction needs, so the host-side sort can be skipped.
        let mut assembled_sorted = false;
        let mut assembled_on_gpu = {
            #[cfg(feature = "gpu")]
            {
                false
            }
            #[cfg(not(feature = "gpu"))]
            {
                false
            }
        };

        // GPU path. Assembly is the one remaining large phase with no
        // ordering dependency between simplices, so it maps directly onto the
        // device. Validated on the real matrix: 287,260,957 output entries
        // compared one by one against this CPU branch, zero mismatches, GPU
        // side 0.102 s against ~12.3 s here.
        //
        // It is tried before the rayon branch and falls back on ANY device
        // problem -- correctness must never depend on having a GPU.
        #[cfg(feature = "gpu")]
        {
            // Only worth it at scale. The device round trip costs more than the
            // whole phase for small problems, and the regression fixtures are
            // n<=300. Expected cofacet visits is the quantity that decides.
            let expected_visits = simplices.len() as i64 * (self.n - actual_dim).max(1);
            if !filter_apparent && !simplices.is_empty() && expected_visits >= (1 << 20) {
                let t_prep = std::time::Instant::now();
                let mut pivots: Vec<IndexT> = pivot_column_index.keys().copied().collect();
                pivots.sort_unstable();
                let t_pivots = t_prep.elapsed().as_secs_f64();
                // `densify` transposes the lower triangle into a dense n*n
                // matrix, and the second write of each pair is STRIDED, so
                // every one of the n(n-1)/2 pairs touches a fresh cache line.
                // ripser++ does not do this: it uploads the packed lower
                // triangle (n*(n-1)/2 floats) and the kernel indexes it
                // directly. Timed separately because it is a prime suspect
                // for the assembly gap.
                let t_densify = std::time::Instant::now();
                let dense = crate::ripser::gpu::densify(&self.dist, self.n);
                let t_densify = t_densify.elapsed().as_secs_f64();
                let t0 = std::time::Instant::now();
                match crate::ripser::gpu_assembly::assemble(
                    &dense,
                    self.n,
                    &self.binomial_coeff,
                    simplices,
                    actual_dim,
                    self.threshold,
                    &pivots,
                    keep_next_simplices,
                ) {
                    Ok((cols, next, sorted_on_gpu)) => {
                        *columns_to_reduce = cols;
                        next_simplices = next;
                        // The device already put the columns in
                        // (diameter DESC, index ASC) order, so the host sort
                        // below would be a 2.43 s no-op.
                        assembled_sorted = sorted_on_gpu;
                        if std::env::var("CANNS_RIPSER_STATS").is_ok() {
                            eprintln!(
                                "ASSEMBLYGPU dim={dim} cols={} next={} s={:.3} \
                                 pivots_s={:.3} densify_s={:.3} gpu_s={:.3}",
                                columns_to_reduce.len(),
                                next_simplices.len(),
                                t0.elapsed().as_secs_f64(),
                                t_pivots,
                                t_densify,
                                t0.elapsed().as_secs_f64()
                            );
                        }
                        assembled_on_gpu = true;
                    }
                    Err(e) => {
                        if std::env::var("CANNS_RIPSER_STATS").is_ok() {
                            eprintln!("ASSEMBLYGPU dim={dim} unavailable: {e}");
                        }
                    }
                }
            }
        }

        if self.edge_filter
            && filter_apparent
            && !keep_next_simplices
            && actual_dim == 1
            && self.edge_filter_applies(
                simplices
                    .first()
                    .zip(simplices.last())
                    .map(|(a, b)| [a.get_diameter(), b.get_diameter()]),
                simplices.len(),
            )
        {
            self.assemble_triangles_by_longest_edge(
                simplices,
                pivot_column_index,
                columns_to_reduce,
            );
        } else if !assembled_on_gpu {
            #[cfg(feature = "parallel")]
            {
                if rayon::current_num_threads() == 1 {
                    // A one-thread Rayon pool still compiles the parallel branch.
                    // Stream directly instead of retaining per-parent vectors for
                    // the entire triangle/tetrahedron population.
                    for simplex in simplices.iter() {
                        self.append_cofacets(
                            simplex,
                            actual_dim,
                            dim,
                            keep_next_simplices,
                            filter_apparent,
                            pivot_column_index,
                            columns_to_reduce,
                            &mut next_simplices,
                        );
                    }
                } else if filter_apparent && !keep_next_simplices {
                    // Only the survivors are kept, so there is nothing to bound
                    // with small batches and no barrier between them.
                    let survivors: Vec<Vec<DiameterIndexT>> = simplices
                        .par_chunks(64)
                        .map(|parents| {
                            let mut local = Vec::new();
                            for simplex in parents {
                                self.append_cofacets(
                                    simplex,
                                    actual_dim,
                                    dim,
                                    false,
                                    true,
                                    pivot_column_index,
                                    &mut local,
                                    &mut Vec::new(),
                                );
                            }
                            local
                        })
                        .collect();
                    columns_to_reduce.reserve_exact(survivors.iter().map(Vec::len).sum());
                    for local in survivors {
                        columns_to_reduce.extend(local);
                    }
                } else {
                    // At most this many potential cofacets are represented by one
                    // batch (except one unavoidable parent when n exceeds the cap).
                    // Indexed parallel iteration plus ordered merge preserves the
                    // parent order used by the unmodified implementation.
                    let max_local_cofacets = 1_usize << 18;
                    let per_parent_bound =
                        (self.n as usize).saturating_sub(actual_dim as usize).max(1);
                    let batch_len = (max_local_cofacets / per_parent_bound).clamp(1, 4096);
                    for batch in simplices.chunks(batch_len) {
                        let results: Vec<(Vec<DiameterIndexT>, Vec<DiameterIndexT>)> = batch
                            .par_iter()
                            .map(|simplex| {
                                let mut local_columns = Vec::new();
                                let mut local_simplices = Vec::new();
                                self.append_cofacets(
                                    simplex,
                                    actual_dim,
                                    dim,
                                    keep_next_simplices,
                                    filter_apparent,
                                    pivot_column_index,
                                    &mut local_columns,
                                    &mut local_simplices,
                                );
                                (local_columns, local_simplices)
                            })
                            .collect();
                        for (columns, next) in results {
                            columns_to_reduce.extend(columns);
                            next_simplices.extend(next);
                        }
                    }
                }
            }

            #[cfg(not(feature = "parallel"))]
            {
                for simplex in simplices.iter() {
                    self.append_cofacets(
                        simplex,
                        actual_dim,
                        dim,
                        keep_next_simplices,
                        filter_apparent,
                        pivot_column_index,
                        columns_to_reduce,
                        &mut next_simplices,
                    );
                }
            }
        }

        *simplices = next_simplices;

        // Sorting and deduplication.
        //
        // The SORT can be skipped when the GPU radix sort already produced
        // the exact same order -- see `radix_sort_device`. Sorting 286,562,199
        // records on the host cost 2.43 s; on the device it is a handful of
        // passes with no comparisons. Same comparator, same tie-break, so
        // this is a pure removal of work, not a change of semantics.
        //
        // NOTE: The DEDUP CANNOT BE SKIPPED WITH IT. The kernel writes one entry
        // per (parent simplex, cofacet) pair, and a d-simplex is a cofacet of
        // d+1 different (d-1)-simplices, so the same column index is written
        // d+1 times -- always with the same diameter, because a cofacet's
        // diameter is a property of the cofacet, not of the parent it was
        // reached from. The host sort made those duplicates ADJACENT, which
        // is the precondition `dedup_by` needs. The radix sort orders by
        // (diameter DESC, index ASC), so they are still adjacent -- but the
        // removal itself still has to happen, or the reduction sees the same
        // simplex twice and pairs it twice.
        let t_sort = std::time::Instant::now();
        if !assembled_sorted {
            #[cfg(feature = "parallel")]
            {
                use rayon::prelude::*;
                columns_to_reduce.par_sort_unstable_by(|a, b| {
                    b.get_diameter()
                        .total_cmp(&a.get_diameter())
                        .then_with(|| a.get_index().cmp(&b.get_index()))
                });
            }

            #[cfg(not(feature = "parallel"))]
            {
                columns_to_reduce.sort_unstable_by(|a, b| {
                    b.get_diameter()
                        .total_cmp(&a.get_diameter())
                        .then_with(|| a.get_index().cmp(&b.get_index()))
                });
            }
        }
        let t_sorted = t_sort.elapsed().as_secs_f64();

        // Differential test: the device order must be byte-for-byte the host
        // order. The final barcode md5 CANNOT catch a wrong order here --
        // the gate hashes each dimension's bars AFTER sorting them, so it is
        // blind to the assembly order. This compares the two orders element
        // by element instead, which is the check that actually constrains the
        // radix sort. Off by default: it clones the column vector twice.
        if assembled_sorted && std::env::var("CANNS_RIPSER_VERIFY_SORT").is_ok() {
            let t_v = std::time::Instant::now();
            // Host order: sort a copy, then dedup -- exactly what the
            // non-GPU path does.
            let mut host = columns_to_reduce.clone();
            host.sort_unstable_by(|a, b| {
                b.get_diameter()
                    .total_cmp(&a.get_diameter())
                    .then_with(|| a.get_index().cmp(&b.get_index()))
            });
            host.dedup_by(|a, b| a.get_index() == b.get_index());
            // Device order: dedup only -- the sort is what is under test.
            let mut dev = columns_to_reduce.clone();
            dev.dedup_by(|a, b| a.get_index() == b.get_index());
            let mut mismatch = 0usize;
            let mut first = String::new();
            for (i, (dv, hv)) in dev.iter().zip(host.iter()).enumerate() {
                if dv.get_diameter().to_bits() != hv.get_diameter().to_bits()
                    || dv.get_index() != hv.get_index()
                {
                    mismatch += 1;
                    if first.is_empty() {
                        first = format!(
                            "i={i} dev=(d={},i={}) host=(d={},i={})",
                            dv.get_diameter(),
                            dv.get_index(),
                            hv.get_diameter(),
                            hv.get_index()
                        );
                    }
                }
            }
            let len_mismatch = dev.len() != host.len();
            eprintln!(
                "SORTVERIFY dim={dim} gpu_n={} host_n={} order_mismatch={} \
                 len_mismatch={} first=[{}] s={:.3}",
                dev.len(),
                host.len(),
                mismatch,
                len_mismatch,
                first,
                t_v.elapsed().as_secs_f64()
            );
        }

        let t_dedup = std::time::Instant::now();
        columns_to_reduce.dedup_by(|a, b| a.get_index() == b.get_index());
        let t_deduped = t_dedup.elapsed().as_secs_f64();
        if std::env::var("CANNS_RIPSER_STATS").is_ok() {
            eprintln!(
                "ASSEMBLYSORT dim={dim} n={} sorted_on_gpu={} sort_s={:.3} dedup_s={:.3}",
                columns_to_reduce.len(),
                assembled_sorted,
                t_sorted,
                t_deduped
            );
        }

        // Columns assembly complete
        if self.verbose {
            eprintln!(
                "DEBUG: assemble dim={} complete, unique columns={}, unique next_simplices={}",
                dim,
                columns_to_reduce.len(),
                simplices.len()
            );
        }
    }
}

#[cfg(test)]
pub(crate) mod allocation_assembly_tests {
    use super::*;
    use crate::ripser::matrix::dense::CompressedDistanceMatrix;
    use crate::ripser::matrix::sparse::SparseDistanceMatrix;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    // Brute-force clique oracle independent of cofacet enumeration.
    fn cliques(
        matrix: &CompressedDistanceMatrix<true>,
        binomial: &BinomialCoeffTable,
        size: usize,
        threshold: f32,
    ) -> Vec<DiameterIndexT> {
        fn visit(
            matrix: &CompressedDistanceMatrix<true>,
            binomial: &BinomialCoeffTable,
            vertices: &mut Vec<usize>,
            size: usize,
            threshold: f32,
            out: &mut Vec<DiameterIndexT>,
        ) {
            if vertices.len() == size {
                let mut diameter = 0_f32;
                for i in 0..vertices.len() {
                    for j in 0..i {
                        diameter = diameter.max(matrix.get(vertices[i], vertices[j]));
                    }
                }
                if diameter <= threshold {
                    let index = vertices
                        .iter()
                        .enumerate()
                        .map(|(i, &v)| binomial.get(v as i64, i as i64 + 1))
                        .sum();
                    out.push(DiameterIndexT::new(diameter, index));
                }
                return;
            }
            let first = vertices.last().map_or(0, |v| v + 1);
            for v in first..matrix.size() {
                vertices.push(v);
                visit(matrix, binomial, vertices, size, threshold, out);
                vertices.pop();
            }
        }
        let mut out = Vec::new();
        visit(matrix, binomial, &mut Vec::new(), size, threshold, &mut out);
        out
    }

    fn sort_entries(entries: &mut [DiameterIndexT]) {
        entries.sort_unstable_by(|a, b| {
            b.get_diameter()
                .total_cmp(&a.get_diameter())
                .then_with(|| a.get_index().cmp(&b.get_index()))
        });
    }

    fn check_assembly() {
        let n = 8_i64;
        for sparse in [false, true] {
            let mut distances = Vec::new();
            for i in 1..n {
                for j in 0..i {
                    distances.push(if sparse && (i + 2 * j) % 7 == 0 {
                        f32::INFINITY
                    } else {
                        ((i + j) % 3) as f32 // ties and zero edges
                    });
                }
            }
            let matrix = CompressedDistanceMatrix::<true>::from_distances(distances).unwrap();
            let binomial = BinomialCoeffTable::new(n, 6).unwrap();
            for threshold in [1_f32, 2_f32, f32::INFINITY] {
                for dim in 2_i64..=4 {
                    for dim_max in [dim, dim + 1] {
                        let mut expected = cliques(&matrix, &binomial, dim as usize + 1, threshold);
                        sort_entries(&mut expected);
                        // Existing pivots must disappear only from columns,
                        // never from the next dimension's parent simplices.
                        let mut pivots = FxHashMap::default();
                        for (i, entry) in expected.iter().enumerate() {
                            if i % 3 == 0 {
                                pivots.insert(entry.get_index(), PivotVal::new(i, 1));
                            }
                        }
                        let expected_columns: Vec<_> = expected
                            .iter()
                            .copied()
                            .filter(|entry| !pivots.contains_key(&entry.get_index()))
                            .collect();
                        let mut parents = cliques(&matrix, &binomial, dim as usize, threshold);
                        sort_entries(&mut parents);
                        let mut columns = vec![DiameterIndexT::new(99.0, -1)];
                        let assembler = ColumnAssembler::new(
                            &matrix,
                            n,
                            threshold,
                            binomial.clone(),
                            47,
                            false,
                        );
                        assembler.assemble_columns_to_reduce(
                            &mut parents,
                            &mut columns,
                            &mut pivots,
                            dim,
                            dim_max,
                            false,
                        );
                        assert_eq!(
                            columns, expected_columns,
                            "columns dim={dim} max={dim_max} threshold={threshold}"
                        );
                        if dim < dim_max {
                            sort_entries(&mut parents);
                            assert_eq!(
                                parents, expected,
                                "parents dim={dim} max={dim_max} threshold={threshold}"
                            );
                        } else {
                            assert!(
                                parents.is_empty(),
                                "terminal dimension retained unused parents"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn assembly_matches_clique_oracle_and_terminal_storage() {
        #[cfg(feature = "parallel")]
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(check_assembly);
        }
        #[cfg(not(feature = "parallel"))]
        check_assembly();
    }

    fn check_multiple_batches() {
        // 8,128 edge parents exceed the 2,064-parent batch size at n=128.
        let n = 128_i64;
        let matrix = CompressedDistanceMatrix::<true>::from_distances(
            (1..n)
                .flat_map(|i| (0..i).map(move |j| ((i + 2 * j) % 4) as f32))
                .collect(),
        )
        .unwrap();
        let binomial = BinomialCoeffTable::new(n, 5).unwrap();
        let mut expected = cliques(&matrix, &binomial, 3, 3.0);
        sort_entries(&mut expected);
        assert_eq!(expected.len(), 341376);
        for dim_max in [2, 3] {
            let mut pivots = FxHashMap::default();
            for (i, entry) in expected.iter().enumerate() {
                if i % 5 == 0 {
                    pivots.insert(entry.get_index(), PivotVal::new(i, 1));
                }
            }
            let expected_columns: Vec<_> = expected
                .iter()
                .copied()
                .filter(|entry| !pivots.contains_key(&entry.get_index()))
                .collect();
            let mut parents = cliques(&matrix, &binomial, 2, 3.0);
            sort_entries(&mut parents);
            let mut columns = Vec::new();
            ColumnAssembler::new(&matrix, n, 3.0, binomial.clone(), 47, false)
                .assemble_columns_to_reduce(
                    &mut parents,
                    &mut columns,
                    &mut pivots,
                    2,
                    dim_max,
                    false,
                );
            assert_eq!(columns, expected_columns);
            if dim_max == 3 {
                sort_entries(&mut parents);
                assert_eq!(parents, expected);
            } else {
                assert!(parents.is_empty());
            }
        }
    }

    /// 0 generic, 1 heavy ties with zero edges, 2 missing pairs with heavy
    /// ties, 3 missing pairs without ties, 4 generic with a few tied lengths.
    pub(crate) fn random_matrix(
        n: usize,
        kind: u32,
        rng: &mut StdRng,
    ) -> CompressedDistanceMatrix<true> {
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
        CompressedDistanceMatrix::<true>::from_distances(d).unwrap()
    }

    /// Columns of a filtered dimension 2 with the edge filter off and on, as
    /// (diameter bits, index), and whether the edge filter took the case.
    #[allow(clippy::type_complexity)]
    fn filtered_triangles<M>(
        dist: &M,
        n: IndexT,
        threshold: f32,
    ) -> (Vec<(u32, IndexT)>, Vec<(u32, IndexT)>, bool)
    where
        M: DistanceMatrix + VertexBirth + EdgeProvider + HasCofacets + Sync,
    {
        let binomial = BinomialCoeffTable::new(n, 5).unwrap();
        let mut edges = dist.edges_under_threshold(threshold, n, &binomial);
        edges.reverse();
        // Some triangles are already pivots, as after a dimension-1 reduction.
        let mut pivots = FxHashMap::default();
        for index in (0..binomial.get(n, 3)).step_by(7) {
            pivots.insert(index, PivotVal::new(0, 1));
        }
        let mut assembler = ColumnAssembler::new(dist, n, threshold, binomial, 47, false);
        let mut run = |edge_filter: bool| {
            assembler.edge_filter = edge_filter;
            let mut parents = edges.clone();
            let mut columns = Vec::new();
            assembler.assemble_columns_to_reduce(
                &mut parents,
                &mut columns,
                &mut pivots,
                2,
                2,
                true,
            );
            assert!(parents.is_empty());
            columns
                .iter()
                .map(|c| (c.get_diameter().to_bits(), c.get_index()))
                .collect::<Vec<_>>()
        };
        let (per_triangle, per_edge) = (run(false), run(true));
        (
            per_triangle,
            per_edge,
            assembler.edge_filter_applies(
                Some([
                    edges[0].get_diameter(),
                    edges[edges.len() - 1].get_diameter(),
                ]),
                edges.len(),
            ),
        )
    }

    /// Same columns, same order, same bits, on the dense and on the sparse
    /// matrix. Sizes above 64 and 128 put the lune in two and three words.
    fn check_edge_filter() {
        let mut rng = StdRng::seed_from_u64(5);
        let (mut cases, mut stored, mut triangles) = (0usize, 0usize, 0usize);
        for kind in 0..5 {
            for n in [6usize, 33, 70, 140] {
                let m = random_matrix(n, kind, &mut rng);
                let missing = kind == 2 || kind == 3;
                for threshold in [1.0f32, 3.0, f32::INFINITY] {
                    let ctx = format!("{kind} {n} {threshold}");
                    let (old, new, applied) = filtered_triangles(&m, n as IndexT, threshold);
                    assert_eq!(old, new, "dense {ctx}");
                    assert_eq!(applied, threshold.is_finite() || !missing, "dense {ctx}");
                    if applied {
                        cases += 1;
                        stored += new.len();
                        triangles += (0..n).map(|a| a * a.saturating_sub(1) / 2).sum::<usize>();
                    }
                    if threshold.is_finite() {
                        let sparse = SparseDistanceMatrix::from_dense(&m, threshold);
                        let (old, new, applied) =
                            filtered_triangles(&sparse, n as IndexT, threshold);
                        assert_eq!(old, new, "sparse {ctx}");
                        assert!(applied, "sparse {ctx}");
                        cases += 1;
                    }
                }
            }
        }
        // The comparison must not pass by taking the old path or by keeping
        // nothing or everything.
        assert!(cases >= 90, "{cases}");
        assert!(
            stored > 1000 && stored * 2 < triangles,
            "{stored} of {triangles}"
        );
    }

    #[test]
    fn edge_filter_matches_the_per_triangle_assembly() {
        #[cfg(feature = "parallel")]
        for threads in [1, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(check_edge_filter);
        }
        #[cfg(not(feature = "parallel"))]
        check_edge_filter();
    }

    #[test]
    fn multiple_batches_match_clique_oracle() {
        #[cfg(feature = "parallel")]
        for threads in [1, 2, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(check_multiple_batches);
        }
        #[cfg(not(feature = "parallel"))]
        check_multiple_batches();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ripser::matrix::dense::CompressedDistanceMatrix;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    /// The bit rows must keep exactly the edges the per-edge test keeps, in the
    /// same order, with many equal lengths, zero lengths and missing pairs.
    #[test]
    fn edge_rows_keep_the_same_edges() {
        let mut rng = StdRng::seed_from_u64(3);
        let (mut used, mut dropped) = (0, 0);
        for round in 0..600 {
            let n = rng.gen_range(3..90usize);
            let d: Vec<f32> = (0..n * (n - 1) / 2)
                .map(|_| match round % 4 {
                    0 => rng.gen_range(0.1f32..2.0),
                    1 => rng.gen_range(0..5) as f32,
                    2 if rng.gen_bool(0.3) => f32::INFINITY,
                    _ => rng.gen_range(1..200) as f32 / 8.0,
                })
                .collect();
            let m = CompressedDistanceMatrix::<true>::from_distances(d)
                .unwrap()
                .with_rows();
            for threshold in [1.0f32, 3.0, 12.0, f32::INFINITY] {
                let mut edges = Vec::new();
                for u in 1..n as IndexT {
                    for v in 0..u {
                        let d = m.get(u as _, v as _);
                        if d <= threshold {
                            edges.push(ShortEdge::new(d, u as usize, v as usize));
                        }
                    }
                }
                ShortEdge::sort(&mut edges);
                assert!(edges.windows(2).all(|w| {
                    let (a, b) = (DiameterIndexT::from(w[0]), DiameterIndexT::from(w[1]));
                    b < a // `Ord` puts the longest first
                }));
                // some edges are gone already, as after the H0 pass
                let columns: Vec<_> = edges
                    .iter()
                    .rev()
                    .map(|&e| e.into())
                    .filter(|_| rng.gen_bool(0.9))
                    .collect();
                let mut a = ColumnAssembler::new(
                    &m,
                    n as IndexT,
                    threshold,
                    BinomialCoeffTable::new(n as IndexT, 4).unwrap(),
                    47,
                    false,
                );
                a.edge_filter = false;
                let mut slow = columns.clone();
                a.drop_apparent_birth_columns(&mut slow, 1, &edges);
                a.edge_filter = true;
                let tree: Vec<usize> = (0..edges.len())
                    .filter(|&i| {
                        let listed = |c: &DiameterIndexT| c.get_index() == edges[i].get_index();
                        !columns.iter().any(listed)
                    })
                    .collect();
                if let Some(fast) = a.loops_without_apparent_cofacet(&edges, &tree) {
                    let mut listed = columns.clone();
                    a.drop_apparent_birth_columns(&mut listed, 1, &edges);
                    assert_eq!(listed, fast);
                    let key = |c: &[DiameterIndexT]| -> Vec<(u32, IndexT)> {
                        c.iter()
                            .map(|e| (e.get_diameter().to_bits(), e.get_index()))
                            .collect()
                    };
                    assert_eq!(key(&fast), key(&slow), "{round} {n} {threshold}");
                    used += 1;
                    dropped += columns.len() - fast.len();
                }
            }
        }
        assert!(used > 1500 && dropped > 100_000, "{used} {dropped}");
    }
}
