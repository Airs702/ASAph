use crate::ripser::matrix::dense::CompressedDistanceMatrix;
use crate::ripser::matrix::sparse::SparseDistanceMatrix;
use crate::ripser::matrix::traits::{DistanceMatrix, EdgeProvider, HasCofacets, VertexBirth};
use crate::ripser::types::{
    CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, PivotVal, RipsResults, ShortEdge, ValueT,
};
use crate::ripser::utils::field::checked_modulus;
use crate::ripser::utils::{modp, multiplicative_inverse_vector, BinomialCoeffTable};
use rustc_hash::FxHashMap;

#[cfg(debug_assertions)]
use std::time::Duration;

#[cfg(feature = "parallel")]
use crate::ripser::core::lockfree;

fn checked_options(modulus: i32, dim_max: i32, threshold: f32) -> Result<CoefficientT, String> {
    if dim_max < 0 {
        return Err(format!("maxdim must be nonnegative, got {dim_max}"));
    }
    if threshold.is_nan() {
        return Err("thresh is NaN".to_string());
    }
    checked_modulus(modulus)
}

pub fn rips_dm(
    distances: &[f32],
    modulus: i32,
    dim_max: i32,
    threshold: f32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    progress_update_interval_secs: f64,
) -> Result<RipsResults, String> {
    rips_dm_with_callback_and_interval(
        distances,
        modulus,
        dim_max,
        threshold,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        progress_update_interval_secs,
    )
}

/// Whether the sparse distance matrix should be used instead of the dense one.
///
/// The rule has three parts, and the third one is the one that was missing:
///
/// * `threshold < max_finite` -- the filtration stops below the largest
///   finite distance, so the matrix is mostly irrelevant above it.
/// * `max_finite` is finite -- otherwise the comparison above is vacuous.
/// * **the matrix actually contains missing pairs** -- a fully dense matrix
///   has nothing for the sparse representation to save, and in this
///   implementation the sparse path is the SLOWER one anyway.
///
/// The third clause exists because of the ASA pipeline: it replaces the
/// ~30% of `+inf` pairs with `M = 2*max_finite + 1` so the matrix can be
/// written to a text file, and `M` then becomes `max_finite`. With only the
/// first two clauses, `threshold = T < M` sends that ordinary dense matrix
/// down the sparse path, which measured 51.0 s against the dense path's
/// 12.0 s on the same matrix with the same barcode.
///
/// The `legacy-auto-sparse` feature restores the pre-fix condition. It
/// exists for the ablation table -- "all switches on against exactly this
/// one off" -- and it is never enabled in a shipped build. The unit tests
/// below pin the FIXED behaviour, so they fail with the feature on: that
/// is by design, and the point of the feature is to measure the old
/// behaviour, not to endorse it.
#[cfg(not(feature = "legacy-auto-sparse"))]
pub fn use_sparse_representation(threshold: f32, max_finite: f32, has_non_finite: bool) -> bool {
    threshold < max_finite && max_finite.is_finite() && has_non_finite
}

#[cfg(feature = "legacy-auto-sparse")]
pub fn use_sparse_representation(threshold: f32, max_finite: f32, _has_non_finite: bool) -> bool {
    threshold < max_finite && max_finite.is_finite()
}

pub fn rips_dm_with_callback_and_interval(
    d: &[f32],
    modulus: i32,
    dim_max: i32,
    threshold: f32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    progress_update_interval_secs: f64,
) -> Result<RipsResults, String> {
    rips_lower(
        lower_from_condensed(d)?,
        modulus,
        dim_max,
        threshold,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        progress_update_interval_secs,
    )
}

/// The matrix the reduction runs on, from the upper triangle row by row.
pub fn lower_from_condensed(d: &[f32]) -> Result<CompressedDistanceMatrix<true>, String> {
    let size = (1.0 + (1.0 + 8.0 * d.len() as f64).sqrt()) / 2.0;
    let wrong = size.fract() != 0.0;
    if let Some(i) = d.iter().position(|x| x.is_nan()).filter(|_| wrong) {
        return Err(format!("NaN distance found at index {i}"));
    }
    if wrong {
        return Err("Invalid number of distances for a compressed matrix.".to_string());
    }
    let n = size as usize;
    CompressedDistanceMatrix::from_upper_triangle(n, |row, col| {
        d[row * (2 * n - row - 1) / 2 + col - row - 1]
    })
}

/// The largest finite length (minus infinity if there is none), whether one is
/// not finite, and how many are up to the threshold.
fn scan_lengths(lengths: &[f32], threshold: f32) -> (f32, bool, usize) {
    let (mut max_finite, mut has_non_finite, mut count) = (f32::NEG_INFINITY, false, 0);
    for block in lengths.chunks(4096) {
        // Whole numbers of 32 bits only, so that it goes in wide registers: the
        // bits of a float, but for the sign, are ordered as its size is.
        let (mut here, mut finite) = (0u32, 0u32);
        let (mut above, mut below) = (-1i32, i32::MAX);
        for &d in block {
            let size = (d.to_bits() & 0x7fff_ffff) as i32;
            let is_finite = size < 0x7f80_0000;
            let negative = d.to_bits() as i32 >> 31;
            here += (d <= threshold) as u32;
            finite += is_finite as u32;
            above = above.max(if is_finite { size | negative } else { -1 });
            below = below.min(if is_finite { size } else { i32::MAX });
        }
        count += here as usize;
        has_non_finite |= finite < block.len() as u32;
        if above >= 0 {
            max_finite = max_finite.max(f32::from_bits(above as u32));
        } else if finite > 0 {
            // all of them negative: the smallest size is the largest length
            max_finite = max_finite.max(-f32::from_bits(below as u32));
        }
    }
    (max_finite, has_non_finite, count)
}

/// Persistence of a dense distance matrix that is already in the lower layout.
pub fn rips_lower(
    dist: CompressedDistanceMatrix<true>,
    modulus: i32,
    dim_max: i32,
    mut threshold: f32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    progress_update_interval_secs: f64,
) -> Result<RipsResults, String> {
    let ratio: f32 = 1.0;
    let modulus = checked_options(modulus, dim_max, threshold)?;

    // Use enclosing radius when users does not set threshold or
    // when users uses infinity as a threshold.
    if threshold == f32::MAX || threshold == f32::INFINITY {
        let mut enclosing_radius = f32::INFINITY;
        for i in 0..dist.size() {
            let mut r_i = f32::NEG_INFINITY;
            for j in 0..dist.size() {
                r_i = r_i.max(dist.get(i, j));
            }
            enclosing_radius = enclosing_radius.min(r_i);
        }
        threshold = enclosing_radius;
    }

    let (max_finite, has_non_finite, num_edges) = scan_lengths(&dist.distances, threshold);

    // Decide whether to use dense or sparse representation.
    //
    // NOTE: THE MATRIX MUST ACTUALLY HAVE MISSING PAIRS. The original condition
    // was only `threshold < max_finite`, and that mis-fires on a FULLY DENSE
    // matrix whose largest value happens to be an artificial cap: the ASA
    // pipeline replaces the ~30% of +inf pairs with M = 2*max_finite + 1, so
    // `max_finite` becomes M, any threshold T < M satisfies the condition, and
    // an ordinary dense matrix is sent down the sparse path.
    //
    // MEASURED on the ASA matrix (1200^2, 30.0% of the off-diagonal pairs
    // originally +inf), same barcode (md5 ee1f5283...) in every arm:
    //
    //     capped matrix, thresh = T, DENSE  : 12.0 s
    //     capped matrix, thresh = T, SPARSE : 51.0 s   <- 4.3x slower
    //     inf matrix,   thresh = T, DENSE  : 12.0 s
    //
    // The dense path is CORRECT for a matrix with +inf entries: a cofacet that
    // contains a missing pair has an infinite diameter, and `inf <= T` is
    // false, so it is filtered out exactly like the sparse path filters it.
    // The sparse representation only pays off when the matrix really is
    // missing pairs -- and in this implementation it does not even pay off
    // then, because the dense enumerator rejects a capped pair with one
    // comparison while the sparse enumerator walks adjacency lists.
    if use_sparse_representation(threshold, max_finite, has_non_finite) {
        if verbose {
            eprintln!(
                "DEBUG: Switching to sparse representation: threshold={}, max_finite={}",
                threshold, max_finite
            );
        }

        // Convert to sparse representation
        let sparse_dist = SparseDistanceMatrix::from_dense(&dist, threshold);
        drop(dist);

        // Create and run sparse ripser with callback
        let mut ripser = Ripser::new_with_callback_and_interval(
            sparse_dist,
            dim_max as IndexT,
            threshold,
            ratio,
            modulus,
            do_cocycles,
            verbose,
            progress_bar,
            progress_callback,
            std::time::Duration::from_secs_f64(progress_update_interval_secs),
        )?;

        ripser.compute_barcodes()?;
        let mut result = ripser.into_results();
        result.num_edges = num_edges;
        return Ok(result);
    } else if verbose {
        eprintln!(
            "DEBUG: Using dense representation: threshold={}, max_finite={}",
            threshold, max_finite
        );
    }

    // Create and run dense ripser with callback
    let mut ripser = Ripser::new_with_callback_and_interval(
        dist,
        dim_max as IndexT,
        threshold,
        ratio,
        modulus,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        std::time::Duration::from_secs_f64(progress_update_interval_secs),
    )?;

    ripser.compute_barcodes()?;
    let mut result = ripser.into_results();
    result.num_edges = num_edges;

    Ok(result)
}

pub fn rips_dm_sparse(
    i: &[i32],
    j: &[i32],
    v: &[f32],
    n_edges: i32,
    n: i32,
    modulus: i32,
    dim_max: i32,
    threshold: f32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    progress_update_interval_secs: f64,
) -> Result<RipsResults, String> {
    rips_dm_sparse_with_callback_and_interval(
        i,
        j,
        v,
        n_edges,
        n,
        modulus,
        dim_max,
        threshold,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        progress_update_interval_secs,
    )
}

pub fn rips_dm_sparse_with_callback_and_interval(
    i: &[i32],
    j: &[i32],
    v: &[f32],
    n_edges: i32,
    n: i32,
    modulus: i32,
    dim_max: i32,
    threshold: f32,
    do_cocycles: bool,
    verbose: bool,
    progress_bar: bool,
    progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    progress_update_interval_secs: f64,
) -> Result<RipsResults, String> {
    let ratio: f32 = 1.0;
    let modulus = checked_options(modulus, dim_max, threshold)?;

    let mut sparse_dist = SparseDistanceMatrix::from_coo(i, j, v, n_edges, n, threshold)?;
    if dim_max >= 1 {
        sparse_dist.check_lengths()?;
    }
    // A pair that is not listed is infinitely far apart. Without a finite
    // threshold its triangles would enter the filtration at infinity.
    let threshold = threshold.min(sparse_dist.longest_edge());

    // Count actual edges that were added
    let mut num_edges = 0;
    for idx in 0..n_edges as usize {
        if i[idx] < j[idx] && v[idx] <= threshold {
            num_edges += 1;
        }
    }

    let mut ripser = Ripser::new_with_callback_and_interval(
        sparse_dist,
        dim_max as IndexT,
        threshold,
        ratio,
        modulus,
        do_cocycles,
        verbose,
        progress_bar,
        progress_callback,
        std::time::Duration::from_secs_f64(progress_update_interval_secs),
    )?;

    ripser.compute_barcodes()?;
    let mut result = ripser.into_results();
    result.num_edges = num_edges;

    Ok(result)
}

// Main Ripser struct - core algorithm coordinator
#[allow(dead_code)]
pub struct Ripser<M> {
    pub dist: M,
    pub n: IndexT,
    pub dim_max: IndexT,
    pub threshold: ValueT,
    pub ratio: f32,
    pub modulus: CoefficientT,
    pub binomial_coeff: BinomialCoeffTable,
    pub multiplicative_inverse: Vec<CoefficientT>,
    pub do_cocycles: bool,
    pub verbose: bool,
    pub progress_bar: bool,
    pub progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
    pub last_progress_update: Option<std::time::Instant>,
    pub progress_update_interval: std::time::Duration,
    pub births_and_deaths_by_dim: Vec<Vec<ValueT>>,
    pub cocycles_by_dim: Vec<Vec<Vec<i32>>>,
    #[cfg(feature = "parallel")]
    pub lockfree_enabled: bool,
    /// CANNS_RIPSER_FILTER_APPARENT: do not store the zero-apparent columns of
    /// the last dimension, find them on the fly from their death side instead.
    pub filter_apparent: bool,
    /// Up to dimension 2: no columns, one pass over the edges where it applies.
    pub by_links: bool,
    /// Columns handed to the reduction in the last dimension.
    pub stored_columns: usize,
}

impl<M> Ripser<M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + Sync + HasCofacets,
{
    pub fn new(
        dist: M,
        dim_max: IndexT,
        threshold: ValueT,
        ratio: f32,
        modulus: CoefficientT,
        do_cocycles: bool,
    ) -> Result<Self, String> {
        Self::new_with_options(
            dist,
            dim_max,
            threshold,
            ratio,
            modulus,
            do_cocycles,
            false,
            false,
        )
    }

    pub fn new_with_options(
        dist: M,
        dim_max: IndexT,
        threshold: ValueT,
        ratio: f32,
        modulus: CoefficientT,
        do_cocycles: bool,
        _verbose: bool,
        _progress_bar: bool,
    ) -> Result<Self, String> {
        let n = dist.size() as IndexT;
        let binomial_coeff = BinomialCoeffTable::new(n, dim_max + 2)?;
        let multiplicative_inverse = multiplicative_inverse_vector(modulus)?;

        Ok(Self {
            dist,
            n,
            dim_max,
            threshold,
            ratio,
            modulus,
            binomial_coeff,
            multiplicative_inverse,
            do_cocycles,
            verbose: false,
            progress_bar: false,
            progress_callback: None,
            last_progress_update: None,
            progress_update_interval: std::time::Duration::from_secs(0),
            births_and_deaths_by_dim: vec![Vec::new(); (dim_max + 1) as usize],
            cocycles_by_dim: vec![Vec::new(); (dim_max + 1) as usize],
            #[cfg(feature = "parallel")]
            lockfree_enabled: lockfree_default(),
            filter_apparent: crate::ripser::core::apparent::filter_apparent_requested(),
            by_links: true,
            stored_columns: 0,
        })
    }

    pub fn new_with_callback_and_interval(
        dist: M,
        dim_max: IndexT,
        threshold: ValueT,
        ratio: f32,
        modulus: CoefficientT,
        do_cocycles: bool,
        verbose: bool,
        progress_bar: bool,
        progress_callback: Option<pyo3::Py<pyo3::PyAny>>,
        progress_update_interval: std::time::Duration,
    ) -> Result<Self, String> {
        let n = dist.size() as IndexT;
        let binomial_coeff = BinomialCoeffTable::new(n, dim_max + 2)?;
        let multiplicative_inverse = multiplicative_inverse_vector(modulus)?;

        Ok(Self {
            dist,
            n,
            dim_max,
            threshold,
            ratio,
            modulus,
            binomial_coeff,
            multiplicative_inverse,
            do_cocycles,
            verbose,
            progress_bar,
            progress_callback,
            last_progress_update: None,
            progress_update_interval,
            births_and_deaths_by_dim: vec![Vec::new(); (dim_max + 1) as usize],
            cocycles_by_dim: vec![Vec::new(); (dim_max + 1) as usize],
            #[cfg(feature = "parallel")]
            lockfree_enabled: lockfree_default(),
            filter_apparent: crate::ripser::core::apparent::filter_apparent_requested(),
            by_links: true,
            stored_columns: 0,
        })
    }

    // Helper method to get simplex vertices
    pub fn get_simplex_vertices(&self, index: IndexT, dim: IndexT, n: IndexT) -> Vec<IndexT> {
        get_simplex_vertices_helper(index, dim, n, &self.binomial_coeff)
    }

    pub fn get_vertex_birth(&self, i: IndexT) -> ValueT {
        self.dist.vertex_birth(i)
    }

    pub fn get_edge_vertices(&self, idx: IndexT, n: IndexT) -> (IndexT, IndexT) {
        // Ensure idx is within valid range
        debug_assert!(idx >= 0, "Edge index must be non-negative");
        debug_assert!(
            idx < self.binomial_coeff.get(n, 2),
            "Edge index out of bounds"
        );

        // Use safe binary search
        let mut i = n - 1;
        let mut step = i >> 1;

        while step > 0 {
            let mid = i - step;
            let binom_mid = self.binomial_coeff.get(mid, 2);
            if binom_mid > idx {
                i = mid;
            }
            step >>= 1;
        }

        // Final check
        while self.binomial_coeff.get(i, 2) > idx {
            i -= 1;
        }

        let j = idx - self.binomial_coeff.get(i, 2);
        (i, j)
    }

    pub fn get_edges(&self) -> Vec<DiameterIndexT> {
        self.dist
            .edges_under_threshold(self.threshold, self.n, &self.binomial_coeff)
    }

    /// H0 from the edges, shortest first, `at(i)` being the i-th of `count`.
    /// Returns the ranks of the edges that joined two components, in order.
    pub fn compute_dim_0_pairs(
        &mut self,
        count: usize,
        at: impl Fn(usize) -> DiameterIndexT,
    ) -> Vec<usize> {
        let mut dset = crate::ripser::utils::UnionFind::new(self.n);

        // Set vertex births
        for i in 0..self.n {
            dset.set_birth(i, self.get_vertex_birth(i));
        }

        let mut tree = Vec::new();
        let mut parts = self.n;

        for i in 0..count {
            if parts == 1 && !self.verbose {
                break; // everything is connected: the rest close loops
            }
            let e = at(i);
            let (vertex_i, vertex_j) = self.get_edge_vertices(e.get_index(), self.n);
            let u = dset.find(vertex_i);
            let v = dset.find(vertex_j);

            if self.verbose {
                eprintln!(
                    "DEBUG H0: edge[{}] = ({},{}) diameter={}, u={}, v={}",
                    i,
                    vertex_i,
                    vertex_j,
                    e.get_diameter(),
                    u,
                    v
                );
            }

            if u != v {
                let birth = dset.get_birth(u).max(dset.get_birth(v));
                let death = e.get_diameter();

                if self.verbose {
                    eprintln!(
                        "DEBUG H0: Connecting components u={}, v={}, birth={}, death={}",
                        u, v, birth, death
                    );
                }

                if death > birth {
                    if self.verbose {
                        eprintln!("DEBUG H0: Recording H0 pair [{}, {}]", birth, death);
                    }
                    self.births_and_deaths_by_dim[0].push(birth);
                    self.births_and_deaths_by_dim[0].push(death);
                } else if self.verbose {
                    eprintln!(
                        "DEBUG H0: Skipping H0 pair [{}, {}] (death <= birth)",
                        birth, death
                    );
                }

                dset.link(u, v);
                parts -= 1;
                tree.push(i);
            } else if self.verbose {
                eprintln!(
                    "DEBUG H0: Found cycle edge, adding to columns_to_reduce: diameter={}",
                    e.get_diameter()
                );
            }
        }

        // Add infinite intervals for connected components
        for i in 0..self.n {
            if dset.find(i) == i {
                self.births_and_deaths_by_dim[0].push(dset.get_birth(i));
                self.births_and_deaths_by_dim[0].push(f32::INFINITY);
            }
        }

        tree
    }

    pub fn compute_barcodes(&mut self) -> Result<(), String> {
        if self.verbose {
            eprintln!(
                "DEBUG: Starting compute_barcodes with dim_max={}",
                self.dim_max
            );
        }
        if self.dim_max < 0 {
            return Ok(());
        }

        // Enumerate + sort edges once (ascending by diameter, descending by
        // index) and reuse for both H0 union-find and the descending-order
        // simplex list, avoiding a second O(E) enumeration and O(E log E) sort.
        // ---------------------------------------------------------------------
        // PHASE1 SPLIT (measurement only, behind CANNS_RIPSER_STATS).
        //
        // `STATS` in reduction.rs accounts for the walk per dimension, but the
        // wall time also contains H0, the edge enumeration, and -- the part we
        // had NO number for -- simplex assembly. ripser++ reports its assembly
        // as an explicit line (ASSEMBLE COLS 3.42 s + hash copy 0.68 s), so
        // without our own equivalent the "unattributed remainder" is just a
        // difference of two unnamed numbers and nothing can be concluded from
        // comparing it to theirs.
        //
        // This block changes no algorithm state; it only reads clocks and
        // /proc, and it is off unless CANNS_RIPSER_STATS is set.
        let ph_stats = std::env::var("CANNS_RIPSER_STATS").is_ok();
        if ph_stats {
            crate::ripser::types::coboundary_heap::reset_bucket_stats();
        }
        let rss_kb = || -> u64 {
            let Ok(s) = std::fs::read_to_string("/proc/self/status") else {
                return 0;
            };
            for line in s.lines() {
                if let Some(rest) = line.strip_prefix("VmRSS:") {
                    return rest
                        .split_whitespace()
                        .next()
                        .and_then(|v| v.parse().ok())
                        .unwrap_or(0);
                }
            }
            0
        };
        let t_entry = std::time::Instant::now();
        let rss_start = rss_kb();

        // 8 bytes per edge where the points can be numbered with 16 bits.
        let short = self
            .dist
            .short_edges_under_threshold(self.threshold, self.n, &self.binomial_coeff)
            .map(std::sync::Arc::new);
        let long = match short {
            Some(_) => Vec::new(),
            None => self.get_edges(),
        };
        let edges: &[ShortEdge] = short.as_deref().map_or(&[], |e| e);
        let count = edges.len().max(long.len());
        let edge_at = |i: usize| -> DiameterIndexT {
            if short.is_some() {
                edges[i].into()
            } else {
                long[i]
            }
        };
        let ph_edges_s = t_entry.elapsed().as_secs_f64();
        let rss_after_edges = rss_kb();

        // HOW MUCH OF THE MATRIX THE THRESHOLD REJECTS. The cofacet early
        // exit saves the distance reads of the candidates the threshold
        // rejects, and it costs one comparison per read, so it pays when
        // the rejection rate is high and loses when it is low -- measured on
        // the benchmark host, the same switch is 1.9x faster where 98.7% of
        // the candidates are rejected and 16-32% slower where 30% are. The
        // filtration knows the answer exactly: the edges it holds are the
        // pairs the threshold KEEPS, and every other pair is one it
        // rejects.
        {
            let pairs = (self.n as f64) * (self.n as f64 - 1.0) / 2.0;
            let kept = count as f64;
            let rejected = if pairs > 0.0 { 1.0 - kept / pairs } else { 0.0 };
            crate::ripser::matrix::dense::set_rejection_fraction(rejected);
        }

        // H0: get dim=1 columns_to_reduce (edges that form cycles)
        let t_dim0 = std::time::Instant::now();
        let tree = self.compute_dim_0_pairs(count, edge_at);
        let mut columns_to_reduce: Vec<DiameterIndexT> = Vec::new();
        let ph_dim0_s = t_dim0.elapsed().as_secs_f64();
        let rss_after_dim0 = rss_kb();
        let mut ph_reduce_s = 0.0f64;
        let mut ph_assemble_s = 0.0f64;
        let rss_before_loop = rss_kb();
        if self.verbose {
            eprintln!(
                "DEBUG: H0 complete, got {} columns for dim=1",
                count - tree.len()
            );
        }

        let mut simplices: Vec<DiameterIndexT> = Vec::new();

        // A ratio below 1 would turn zero-length pairs into reported bars, so
        // it keeps the stored-column path. Cocycles do not need it: a dropped
        // column is one simplex with an empty reduction record, and the
        // reducer pushes that simplex into the working reduction column with
        // the same coefficient, at the same step, as the stored column would
        // have been pushed (`PivotOwner::Apparent`), so the cocycles match.
        let filter_apparent = self.filter_apparent
            && self.ratio >= 1.0
            && self.dim_max + 2 <= crate::ripser::core::apparent::MAX_V as IndexT;
        // Assembly time of the dimension about to be reduced.
        let mut dim_assembly_s = 0.0f64;

        // Up to dimension 2 all is done in one pass over the edges where that
        // applies, without columns.
        #[cfg(feature = "parallel")]
        let lockfree_asked =
            self.lockfree_enabled && self.dim_max == 1 && self.modulus == 2 && !self.do_cocycles;
        #[cfg(not(feature = "parallel"))]
        let lockfree_asked = false;
        let by_links = self.by_links && short.is_some() && !lockfree_asked;
        if by_links && matches!(self.dim_max, 1 | 2) {
            let mut reducer = crate::ripser::core::MatrixReducer::new(
                &self.dist,
                self.n,
                self.threshold,
                self.ratio,
                self.modulus,
                self.binomial_coeff.clone(),
                self.verbose,
            )
            .map_err(|e| format!("Failed to create MatrixReducer: {}", e))?;
            reducer.sorted_edges = short.clone();
            if reducer.compute_by_links(
                self.dim_max,
                &mut self.births_and_deaths_by_dim,
                &mut self.cocycles_by_dim,
                self.do_cocycles,
                &self.progress_callback,
                self.progress_update_interval,
            ) {
                return Ok(());
            }
        }

        for dim in 1..=self.dim_max {
            if self.verbose {
                eprintln!("DEBUG: ===== Processing dimension {} =====", dim);
            }
            // Only the last dimension: an earlier one must leave a complete
            // pivot map behind, because the next assembly clears through it.
            let filter_this_dim = filter_apparent && dim == self.dim_max;
            let mut pivot_column_index = FxHashMap::default();
            #[cfg(feature = "parallel")]
            let try_lockfree = self.lockfree_enabled
                && dim == 1
                && self.dim_max == 1
                && self.modulus == 2
                && !self.do_cocycles;
            #[cfg(not(feature = "parallel"))]
            let try_lockfree = false;
            // At dim_max = 1 the apparent columns need not even be listed.
            let mut filtered = false;
            if dim == 1 {
                let t = std::time::Instant::now();
                let kept = if filter_this_dim && !try_lockfree && short.is_some() {
                    crate::ripser::core::ColumnAssembler::new(
                        &self.dist,
                        self.n,
                        self.threshold,
                        self.binomial_coeff.clone(),
                        self.modulus,
                        self.verbose,
                    )
                    .loops_without_apparent_cofacet(edges, &tree)
                } else {
                    None
                };
                filtered = kept.is_some();
                columns_to_reduce = kept.unwrap_or_else(|| {
                    // every edge that closes a loop, longest first
                    let mut loops = Vec::with_capacity(count - tree.len());
                    let mut joins = tree.iter().rev().peekable();
                    for i in (0..count).rev() {
                        if joins.next_if(|&&t| t == i).is_none() {
                            loops.push(edge_at(i));
                        }
                    }
                    loops
                });
                dim_assembly_s += t.elapsed().as_secs_f64();
            }
            // The reserve is NOT done here. Only `compute_pairs` knows whether
            // the sharded apparent table gets built for this dimension, and
            // that decides how many pivots this map will actually hold. When
            // the table exists, apparent columns never insert into this map
            // (`if _apparent_index.is_none()`), so reserving for all
            // `columns_to_reduce` over-allocates by ~99.9% on the ASA matrix.
            // See the reserve in reduction.rs, next to the table decision.

            if self.verbose {
                eprintln!(
                    "DEBUG: dim={}, input columns_to_reduce.len()={}",
                    dim,
                    columns_to_reduce.len()
                );
            }

            #[cfg(feature = "parallel")]
            let mut used_lockfree = false;
            #[cfg(not(feature = "parallel"))]
            let used_lockfree = false;

            #[cfg(feature = "parallel")]
            {
                // Lock-free parallel reduction is only used for the final
                // dimension when that dimension is 1 (dim_max == 1). It yields a
                // correct H1 barcode but a different pivot set than the
                // sequential reducer, which would corrupt any higher-dimension
                // assembly that depends on those pivots. It also needs mod-2 and
                // no cocycles. All other cases use the sequential reducer.
                if try_lockfree && !columns_to_reduce.is_empty() {
                    self.dist.fill_rows();
                    match self.try_lockfree_dimension(
                        dim,
                        &columns_to_reduce,
                        &mut pivot_column_index,
                    ) {
                        Ok(result) => used_lockfree = result,
                        Err(err) => {
                            if self.verbose {
                                eprintln!("Lock-free reduction failed: {}. Falling back to sequential reduction.", err);
                            }
                        }
                    }
                }
            }

            if !used_lockfree {
                // At dim_max = 1 the last dimension's columns come from the H0
                // pass, not from assembly, so the filter is applied here.
                if filter_this_dim && dim == 1 && !filtered {
                    let t = std::time::Instant::now();
                    self.dist.fill_rows();
                    crate::ripser::core::ColumnAssembler::new(
                        &self.dist,
                        self.n,
                        self.threshold,
                        self.binomial_coeff.clone(),
                        self.modulus,
                        self.verbose,
                    )
                    .drop_apparent_birth_columns(
                        &mut columns_to_reduce,
                        dim,
                        edges,
                    );
                    dim_assembly_s += t.elapsed().as_secs_f64();
                }
                self.stored_columns = columns_to_reduce.len();

                let t_red = if ph_stats {
                    Some(std::time::Instant::now())
                } else {
                    None
                };
                // Dimension 1 is done in one pass over the edges where that
                // applies, unless `compute_by_links` has just given it up. The
                // column reduction reads the distances by rows.
                let given_up = by_links && self.dim_max == 1;
                for one_pass in [true, false] {
                    if one_pass && (dim != 1 || short.is_none() || given_up) {
                        continue;
                    }
                    if !one_pass {
                        self.dist.fill_rows();
                    }
                    let mut reducer = crate::ripser::core::MatrixReducer::new(
                        &self.dist,
                        self.n,
                        self.threshold,
                        self.ratio,
                        self.modulus,
                        self.binomial_coeff.clone(),
                        self.verbose,
                    )
                    .map_err(|e| format!("Failed to create MatrixReducer: {}", e))?;
                    reducer.sorted_edges = short.clone();
                    let bars = &mut self.births_and_deaths_by_dim[dim as usize];
                    let cocycles = &mut self.cocycles_by_dim[dim as usize];
                    if one_pass {
                        if reducer.compute_pairs_in_one_pass(
                            &columns_to_reduce,
                            &mut pivot_column_index,
                            bars,
                            cocycles,
                            self.do_cocycles,
                            dim < self.dim_max,
                            &self.progress_callback,
                        ) {
                            break;
                        }
                        continue;
                    }
                    reducer.compute_pairs(
                        &columns_to_reduce,
                        &mut pivot_column_index,
                        dim,
                        &self.progress_callback,
                        self.progress_update_interval,
                        &mut self.last_progress_update,
                        bars,
                        cocycles,
                        self.do_cocycles,
                        // Assembly will consume this map iff another dimension
                        // follows. Only then does it need real O(1) membership.
                        dim < self.dim_max,
                        filter_this_dim,
                    );
                }
                if let Some(t) = t_red {
                    let reduce_s = t.elapsed().as_secs_f64();
                    ph_reduce_s += reduce_s;
                    eprintln!(
                        "COLUMNSTATS dim={dim} filter_apparent={} stored_columns={} \
                         assembly_s={dim_assembly_s:.3} reduction_s={reduce_s:.3}",
                        filter_this_dim as u8,
                        columns_to_reduce.len()
                    );
                }
            }

            if self.verbose {
                eprintln!(
                    "DEBUG: dim={} reduction complete, pivot_map size={}",
                    dim,
                    pivot_column_index.len()
                );
            }

            // Diagnostic for the pivot-map sizing question. Off unless
            // CANNS_RIPSER_STATS is set, and when on it costs one extra pass
            // over the keys -- which is why it is gated here rather than done
            // unconditionally.
            //
            // The question it answers: `reserve(columns_to_reduce.len())`
            // pre-allocates a table sized for EVERY enumerated column, but the
            // number of entries actually inserted can be far smaller. On the ASA
            // matrix that reservation is ~13.4 GB. If `len` comes back near
            // `columns_to_reduce.len()` the reservation is honest and the only
            // way down is a denser container; if `len` is small the
            // reservation is simply oversized and can be cut for free.
            //
            // `max_key` matters too: the keys are combinatorial simplex indices
            // bounded by C(n, dim+1), so a dense direct-indexed array is viable
            // exactly when max_key is close to the key space size.
            if std::env::var("CANNS_RIPSER_STATS").is_ok() {
                let mut max_key: IndexT = -1;
                for k in pivot_column_index.keys() {
                    if *k > max_key {
                        max_key = *k;
                    }
                }
                eprintln!(
                    "PIVOTSTATS dim={dim} len={} capacity={} key_space_hint={} max_key={} \
                     density={:.6}",
                    pivot_column_index.len(),
                    pivot_column_index.capacity(),
                    columns_to_reduce.len(),
                    max_key,
                    pivot_column_index.len() as f64 / (max_key.max(1) as f64 + 1.0)
                );
            }

            // Then: assemble next dimension's columns if needed
            if dim < self.dim_max {
                if self.verbose {
                    eprintln!("DEBUG: Assembling columns for dim={}", dim + 1);
                }
                // Assembly starts from the edges, longest first, and replaces the
                // columns just reduced.
                columns_to_reduce = Vec::new();
                if dim == 1 {
                    simplices = (0..count).rev().map(edge_at).collect();
                }
                self.dist.fill_rows();
                let old_simplices_len = simplices.len();

                let assembler = crate::ripser::core::ColumnAssembler::new(
                    &self.dist,
                    self.n,
                    self.threshold,
                    self.binomial_coeff.clone(),
                    self.modulus,
                    self.verbose,
                );

                let t_asm = std::time::Instant::now();
                assembler.assemble_columns_to_reduce(
                    &mut simplices,
                    &mut columns_to_reduce,
                    &mut pivot_column_index,
                    dim + 1,
                    self.dim_max,
                    filter_apparent && dim + 1 == self.dim_max,
                );
                dim_assembly_s = t_asm.elapsed().as_secs_f64();
                if ph_stats {
                    ph_assemble_s += dim_assembly_s;
                }

                if self.verbose {
                    eprintln!("DEBUG: Assemble complete for dim={}, simplices: {} -> {}, columns_to_reduce: {}",
                             dim + 1, old_simplices_len, simplices.len(), columns_to_reduce.len());
                }
            }

            crate::ripser::core::assembly::report_assembly_stats(dim + 1);
        }
        if self.verbose {
            eprintln!("DEBUG: compute_barcodes complete");
        }
        if ph_stats {
            let wall = t_entry.elapsed().as_secs_f64();
            let mb = |kb: u64| kb as f64 / 1024.0;
            eprintln!(
                "PHASESTATS wall={wall:.3} edges={ph_edges_s:.3} dim0={ph_dim0_s:.3} \
                 reduce={ph_reduce_s:.3} assemble={ph_assemble_s:.3} \
                 other={:.3} rss_start={:.0}MB rss_edges={:.0}MB rss_dim0={:.0}MB \
                 rss_loop_pre={:.0}MB rss_end={:.0}MB",
                (wall - ph_edges_s - ph_dim0_s - ph_reduce_s - ph_assemble_s).max(0.0),
                mb(rss_start),
                mb(rss_after_edges),
                mb(rss_after_dim0),
                mb(rss_before_loop),
                mb(rss_kb())
            );
            eprintln!(
                "ENUMSTATS row_reads={} row_copy_mb={:.1}",
                !self.dist.rows().is_empty(),
                std::mem::size_of_val(self.dist.rows()) as f64 / 1048576.0
            );
            let (splits, refills, refilled) = crate::ripser::types::coboundary_heap::bucket_stats();
            let at = crate::ripser::types::coboundary_heap::spill_threshold();
            let (binds, table_pops) = crate::ripser::types::coboundary_heap::table_stats();
            eprintln!(
                "QUEUESTATS bucket_queue={} split_at={} splits={splits} refills={refills} refilled_entries={refilled} table_binds={binds} table_pops={table_pops}",
                at != usize::MAX,
                if at == usize::MAX { 0 } else { at }
            );
        }
        Ok(())
    }

    pub fn into_results(self) -> crate::ripser::types::RipsResults {
        let births_and_deaths_by_dim = self
            .births_and_deaths_by_dim
            .iter()
            .map(|dim_data| {
                dim_data
                    .chunks_exact(2)
                    .map(|pair| crate::ripser::types::PersistencePair {
                        birth: pair[0],
                        death: pair[1],
                    })
                    .collect()
            })
            .collect();
        crate::ripser::types::RipsResults {
            births_and_deaths_by_dim,
            flat_cocycles_by_dim: self.cocycles_by_dim,
            num_edges: 0, // Will be set by caller
        }
    }
}

#[cfg(feature = "parallel")]
impl<M> Ripser<M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + Sync + HasCofacets,
{
    fn try_lockfree_dimension(
        &mut self,
        dim: IndexT,
        columns_to_reduce: &[DiameterIndexT],
        pivot_column_index: &mut FxHashMap<IndexT, PivotVal>,
    ) -> Result<bool, String> {
        if columns_to_reduce.is_empty() {
            return Ok(true);
        }

        let should_report_progress = self.progress_callback.is_some();
        if should_report_progress {
            if let Some(ref callback) = self.progress_callback {
                pyo3::Python::attach(|py| {
                    let _ = callback.call1(
                        py,
                        (
                            0,
                            columns_to_reduce.len(),
                            format!("Lock-free H{} reduction", dim),
                        ),
                    );
                });
            }
            self.last_progress_update = Some(std::time::Instant::now());
        }

        let verify_lockfree = should_verify_lockfree();
        let pivot_seed = if verify_lockfree {
            Some(pivot_column_index.clone())
        } else {
            None
        };

        let mut columns: Vec<lockfree::LockFreeColumn> =
            Vec::with_capacity(columns_to_reduce.len());
        let mut emergent_flags = vec![false; columns_to_reduce.len()];
        let mut lockfree_pivot_updates: Vec<(IndexT, PivotVal)> = Vec::new();
        let mut lockfree_births: Vec<ValueT> = Vec::new();

        for (col_idx, simplex) in columns_to_reduce.iter().enumerate() {
            let simplex_entry = DiameterEntryT::new(simplex.get_diameter(), simplex.get_index(), 1);
            let mut enumerator = self.dist.make_enumerator(
                simplex_entry,
                dim,
                self.n,
                &self.binomial_coeff,
                self.modulus,
                self.threshold,
            );

            let mut coeff_map: FxHashMap<IndexT, CoefficientT> = FxHashMap::default();
            let mut diam_map: FxHashMap<IndexT, ValueT> = FxHashMap::default();
            // Emergent-pair shortcut disabled on the lock-free path: it produced
            // wrong pairings. All columns are built in full and paired by the
            // (rank-correct) reduction instead.
            let mut check_for_emergent_pair = false;
            let mut emergent_pair: Option<DiameterEntryT> = None;

            while enumerator.has_next(true) {
                let entry = enumerator.next();
                if entry.get_diameter() > self.threshold {
                    continue;
                }

                if check_for_emergent_pair && simplex_entry.get_diameter() == entry.get_diameter() {
                    if !pivot_column_index.contains_key(&entry.get_index()) {
                        emergent_pair = Some(entry);
                        break;
                    }
                    check_for_emergent_pair = false;
                }

                let idx = entry.get_index();
                let coeff = modp(entry.get_coefficient(), self.modulus);
                if coeff != 0 {
                    coeff_map
                        .entry(idx)
                        .and_modify(|c| *c = modp(*c + coeff, self.modulus))
                        .or_insert(coeff);
                    diam_map.entry(idx).or_insert(entry.get_diameter());
                }
            }

            if let Some(pivot) = emergent_pair {
                emergent_flags[col_idx] = true;
                let birth = simplex_entry.get_diameter();
                let death = pivot.get_diameter();
                if death > birth * self.ratio {
                    lockfree_births.push(birth);
                    lockfree_births.push(death);
                }
                lockfree_pivot_updates.push((
                    pivot.get_index(),
                    PivotVal::new(col_idx, modp(pivot.get_coefficient(), self.modulus)),
                ));
                columns.push(lockfree::LockFreeColumn {
                    birth,
                    entries: Vec::new(),
                });
                continue;
            }

            let mut entries: Vec<DiameterEntryT> = coeff_map
                .into_iter()
                .filter_map(|(idx, coeff)| {
                    if coeff == 0 {
                        None
                    } else {
                        let diameter = diam_map
                            .get(&idx)
                            .copied()
                            .unwrap_or(simplex_entry.get_diameter());
                        Some(DiameterEntryT::new(diameter, idx, coeff))
                    }
                })
                .collect();
            entries.sort_unstable_by(|a, b| a.get_index().cmp(&b.get_index()));

            columns.push(lockfree::LockFreeColumn {
                birth: simplex_entry.get_diameter(),
                entries,
            });
        }

        if self.verbose {
            for (i, column) in columns.iter().take(3).enumerate() {
                eprintln!(
                    "DEBUG lf build column {} birth={} entries {:?}",
                    i, column.birth, column.entries
                );
            }
        }

        let (reduced_columns, _pivot_assignments) =
            lockfree::reduce_columns(columns, dim, self.modulus)?;

        for (col_idx, column) in reduced_columns.iter().enumerate() {
            if emergent_flags[col_idx] {
                continue;
            }

            if let Some(pivot) = column.pivot_entry() {
                let birth = column.birth;
                let death = pivot.get_diameter();
                if death > birth * self.ratio {
                    lockfree_births.push(birth);
                    lockfree_births.push(death);
                }
                lockfree_pivot_updates.push((
                    pivot.get_index(),
                    PivotVal::new(col_idx, pivot.get_coefficient()),
                ));
            } else {
                lockfree_births.push(column.birth);
                lockfree_births.push(f32::INFINITY);
            }
        }

        if std::env::var("CANNS_RIPSER_DEBUG_LOCKFREE").is_ok() {
            let total = reduced_columns.len();
            let emergent_count = emergent_flags.iter().filter(|flag| **flag).count();
            let pivot_count = reduced_columns
                .iter()
                .enumerate()
                .filter(|(idx, column)| !emergent_flags[*idx] && column.pivot_entry().is_some())
                .count();
            eprintln!(
                "Lock-free debug dim={} total_cols={} emergent={} pivots={} cycles={}",
                dim,
                total,
                emergent_count,
                pivot_count,
                total - emergent_count - pivot_count
            );
        }

        #[cfg(debug_assertions)]
        {
            if verify_lockfree {
                let pivot_seed = pivot_seed.as_ref().expect("pivot seed present");
                let (seq_pairs, seq_births) =
                    self.compute_sequential_reference(columns_to_reduce, dim, pivot_seed)?;

                let mut lf_pairs_sorted = lockfree_pivot_updates.clone();
                lf_pairs_sorted.sort_unstable_by(|a, b| a.0.cmp(&b.0));
                let mut seq_pairs_sorted = seq_pairs.clone();
                seq_pairs_sorted.sort_unstable_by(|a, b| a.0.cmp(&b.0));

                if lf_pairs_sorted != seq_pairs_sorted || lockfree_births != seq_births {
                    if self.verbose {
                        eprintln!(
                        "Lock-free reduction mismatched sequential reference in dim {}: lf_pairs={} seq_pairs={} lf_births_len={} seq_births_len={}",
                        dim,
                        lf_pairs_sorted.len(),
                        seq_pairs_sorted.len(),
                        lockfree_births.len(),
                        seq_births.len()
                    );
                    }
                    return Err("Lock-free reduction mismatch".to_string());
                }
            }
        }

        let births_and_deaths = &mut self.births_and_deaths_by_dim[dim as usize];
        births_and_deaths.extend_from_slice(&lockfree_births);
        for (row, value) in lockfree_pivot_updates {
            pivot_column_index.insert(row, value.into());
        }

        if should_report_progress {
            if let Some(ref callback) = self.progress_callback {
                pyo3::Python::attach(|py| {
                    let _ = callback.call1(
                        py,
                        (
                            columns_to_reduce.len(),
                            columns_to_reduce.len(),
                            format!("Completed lock-free H{}", dim),
                        ),
                    );
                });
            }
            self.last_progress_update = Some(std::time::Instant::now());
        }

        Ok(true)
    }

    fn compute_sequential_reference(
        &self,
        columns_to_reduce: &[DiameterIndexT],
        dim: IndexT,
        pivot_seed: &FxHashMap<IndexT, PivotVal>,
    ) -> Result<(Vec<(IndexT, PivotVal)>, Vec<ValueT>), String> {
        let reducer = crate::ripser::core::MatrixReducer::new(
            &self.dist,
            self.n,
            self.threshold,
            self.ratio,
            self.modulus,
            self.binomial_coeff.clone(),
            self.verbose,
        )
        .map_err(|e| format!("Failed to create MatrixReducer: {}", e))?;

        let mut pivot_map = pivot_seed.clone();
        let mut births: Vec<ValueT> = Vec::new();
        let mut cocycles: Vec<Vec<i32>> = Vec::new();
        let mut last_progress_update: Option<std::time::Instant> = None;

        reducer.compute_pairs(
            columns_to_reduce,
            &mut pivot_map,
            dim,
            &None,
            std::time::Duration::from_secs(0),
            &mut last_progress_update,
            &mut births,
            &mut cocycles,
            false,
            // the lockfree path rebuilds pairs from the map afterwards
            true,
            false,
        );

        let pairs: Vec<(IndexT, PivotVal)> = pivot_map
            .into_iter()
            .filter(|(row, _)| !pivot_seed.contains_key(row))
            .collect();
        Ok((pairs, births))
    }
}

// Helper function to extract simplex vertices
fn get_simplex_vertices_helper(
    mut index: IndexT,
    dim: IndexT,
    _n: IndexT,
    binomial_coeff: &BinomialCoeffTable,
) -> Vec<IndexT> {
    let mut vertices = Vec::with_capacity((dim + 1) as usize);
    let mut k = dim + 1;

    for i in (0.._n).rev() {
        if k > 0 && index >= binomial_coeff.get(i, k) {
            index -= binomial_coeff.get(i, k);
            vertices.push(i);
            k -= 1;
        }
        if k == 0 {
            break;
        }
    }

    vertices.reverse();
    vertices
}

#[cfg(feature = "parallel")]
fn lockfree_default() -> bool {
    // Off by default. The lock-free reducer is now CORRECT (filtration-rank
    // relabeling in lockfree.rs + emergent shortcut disabled), verified against
    // ripser.py, but it is ~30x SLOWER than the sequential reducer: it must
    // materialize every column's full coboundary upfront (hash maps + a global
    // rank sort) instead of the sequential path's lazy, single-pivot scan. The
    // parallel speedup does not come close to recovering that overhead. Kept
    // behind an opt-in env flag only; not recommended for real use.
    std::env::var("CANNS_RIPSER_USE_LOCKFREE")
        .map(|v| {
            matches!(
                v.trim(),
                "1" | "true" | "TRUE" | "True" | "yes" | "YES" | "Yes"
            )
        })
        .unwrap_or(false)
}

#[cfg(not(feature = "parallel"))]
fn lockfree_default() -> bool {
    false
}

#[cfg(feature = "parallel")]
fn should_verify_lockfree() -> bool {
    if let Ok(value) = std::env::var("CANNS_RIPSER_LOCKFREE_VERIFY") {
        matches!(
            value.trim(),
            "1" | "true" | "TRUE" | "True" | "yes" | "YES" | "Yes"
        )
    } else {
        cfg!(debug_assertions)
    }
}

#[cfg(test)]
mod sparse_representation_tests {
    use super::use_sparse_representation;

    #[test]
    fn scan_agrees_with_one_length_after_another() {
        let mut state = 3u64;
        let mut draw = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for n in [0usize, 1, 5, 4095, 4096, 9000] {
            for kind in 0..6 {
                let lengths: Vec<f32> = (0..n)
                    .map(|_| match kind {
                        0 => draw() as u32 as f32 / u32::MAX as f32,
                        1 => -(draw() as u32 as f32),
                        2 => (draw() % 9) as f32 - 4.0,
                        3 => [0.0, -0.0, f32::INFINITY, 2.0][(draw() % 4) as usize],
                        4 => [f32::INFINITY, f32::NEG_INFINITY][(draw() % 2) as usize],
                        _ => -0.0,
                    })
                    .collect();
                for threshold in [f32::INFINITY, 0.5, 0.0, -1.0] {
                    let finite = lengths.iter().filter(|d| d.is_finite());
                    let plain = (
                        finite.fold(f32::NEG_INFINITY, |m, &d| m.max(d)),
                        lengths.iter().any(|d| !d.is_finite()),
                        lengths.iter().filter(|&&d| d <= threshold).count(),
                    );
                    assert_eq!(super::scan_lengths(&lengths, threshold), plain);
                }
            }
        }
    }

    /// The regression this rule exists for: a FULLY DENSE matrix whose largest
    /// value is an artificial cap (the ASA pipeline's `M = 2*max_finite + 1`)
    /// must stay on the dense path. Before the `has_non_finite` clause this
    /// combination took the sparse path and ran 4.3x slower.
    #[test]
    fn dense_matrix_with_an_artificial_cap_stays_dense() {
        let t = 200.287_496_5_f32;
        let cap = 401.574_993_1_f32;
        assert!(!use_sparse_representation(t, cap, false));
    }

    /// A matrix that really is missing pairs, with the threshold below the
    /// largest finite distance, still takes the sparse path.
    #[test]
    fn matrix_with_missing_pairs_takes_the_sparse_path() {
        let t = 200.287_496_5_f32;
        let cap = 401.574_993_1_f32;
        assert!(use_sparse_representation(t, cap, true));
    }

    /// A threshold at or above the largest finite distance never needs the
    /// sparse representation, whatever the matrix looks like.
    #[test]
    fn threshold_at_or_above_max_finite_stays_dense() {
        let t = 200.287_496_5_f32;
        assert!(!use_sparse_representation(t, t, true));
        assert!(!use_sparse_representation(t, t, false));
        assert!(!use_sparse_representation(500.0, t, true));
    }

    /// An infinite `max_finite` makes the first clause vacuous.
    #[test]
    fn infinite_max_finite_stays_dense() {
        assert!(!use_sparse_representation(200.0, f32::INFINITY, true));
    }
}
