use crate::ripser::matrix::traits::{
    CofacetEnumerator, DistanceMatrix, EdgeProvider, HasCofacets, IndexableMatrix, VertexBirth,
};
use crate::ripser::types::{
    CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, ShortEdge, ValueT,
};
use crate::ripser::utils::{modp, BinomialCoeffTable};
use std::sync::OnceLock;

/// How the cofacet enumerator may stop reading distances as soon as the
/// running maximum is already above the threshold.
#[derive(Clone, Copy, PartialEq, Eq)]
enum EarlyExitMode {
    /// The environment asked for it, whatever the data says.
    ForcedOn,
    /// The environment asked for the old behaviour.
    ForcedOff,
    /// The data decides.
    Gated,
}

/// The fraction of the pairs the threshold REJECTS, in millionths.
///
/// WHAT DECIDES THE EARLY EXIT. The early exit saves the distance reads of
/// the candidates the threshold rejects, and it costs one comparison per
/// read. So it pays when the rejection rate is high, and it LOSES when the
/// rejection rate is low -- measured on the 1,200-vertex scale-scan instance,
/// where the matrix is 5.76 MB and every read is a cache hit:
///
/// | threshold | early exit off | early exit on | |
/// |---|---|---|---|
/// | T (the maximum finite distance) | 12.63 s | 14.67 s | 1.16x, a loss |
/// | T/2 | 7.92 s | 10.48 s | 1.32x, a loss |
/// | T/4 | 1.15 s | 1.04 s | 0.90x, a win |
/// | T/10 | 0.65 s | 0.27 s | 0.41x, a win |
///
/// The same switch is 1.9x FASTER on `o3_4096`, where 98.7% of the
/// candidates are rejected and the matrix is 33.5 MB, so every read it skips
/// is a DRAM miss. The sign of the effect is therefore a property of the
/// DATA, not of the code.
///
/// The fraction is the complement of the fraction of pairs the threshold
/// keeps, which the algorithm layer knows exactly: it is the number of edges
/// in the filtration against the number of pairs. It is set once per call,
/// before the reduction starts.
static REJECTION_FRACTION: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);

/// The rejection rate above which the early exit pays for itself.
///
/// Measured on the benchmark host: the crossover sits between a rejection
/// rate of about 40% (where the early exit loses 32%) and about 80% (where
/// it wins 10%), on a matrix whose reads are cache hits. On a matrix whose
/// reads are DRAM misses the crossover is much lower, which is the case the
/// early exit was written for.
const EARLY_EXIT_REJECTION_GATE: u32 = 700_000;

/// The fraction of pairs the threshold rejects, as the gate sees it.
///
/// Reported in the STATS line, because the early exit's effect depends on it
/// and a table that does not say which way the gate went cannot be read.
pub fn rejection_fraction() -> f64 {
    REJECTION_FRACTION.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1_000_000.0
}

/// Whether the early exit is in force for this call.
pub fn early_exit_active() -> bool {
    early_exit_allowed()
}

/// Set the fraction of pairs the threshold rejects. Called by the algorithm
/// layer, once per call, before the reduction.
pub fn set_rejection_fraction(fraction: f64) {
    let millionths = if fraction.is_finite() && fraction > 0.0 {
        (fraction * 1_000_000.0).min(1_000_000.0) as u32
    } else {
        0
    };
    REJECTION_FRACTION.store(millionths, std::sync::atomic::Ordering::Relaxed);
}

/// Whether the early exit may stop reading distances early.
///
/// `CANNS_RIPSER_COFACET_EARLY_EXIT=0` restores the old behaviour of paying
/// all `dim + 1` distance reads for every candidate; `=1` forces the early
/// exit on whatever the data says, which is what the A/B table measures.
/// With neither, the data decides.
fn early_exit_allowed() -> bool {
    static MODE: OnceLock<EarlyExitMode> = OnceLock::new();
    let mode = *MODE.get_or_init(|| match std::env::var("CANNS_RIPSER_COFACET_EARLY_EXIT") {
        Ok(v) => match v.trim() {
            "0" | "false" | "False" | "no" | "No" | "off" | "OFF" => EarlyExitMode::ForcedOff,
            "1" | "true" | "True" | "yes" | "Yes" | "on" | "ON" => EarlyExitMode::ForcedOn,
            _ => EarlyExitMode::Gated,
        },
        Err(_) => EarlyExitMode::Gated,
    });
    match mode {
        EarlyExitMode::ForcedOn => true,
        EarlyExitMode::ForcedOff => false,
        EarlyExitMode::Gated => {
            REJECTION_FRACTION.load(std::sync::atomic::Ordering::Relaxed)
                >= EARLY_EXIT_REJECTION_GATE
        }
    }
}

// Note: Removed ripser compatibility traits since we're eliminating ripser_old

/// On by default. `CANNS_RIPSER_ROW_READS=0` keeps the matrix compressed only,
/// so the cofacet enumerator reads through `get` as before (kept for A/B checks).
pub fn row_reads_requested() -> bool {
    crate::ripser::core::reduction::env_forced("CANNS_RIPSER_ROW_READS").unwrap_or(true)
}

/// The row-major copy takes 4 n^2 bytes. Above this size (n = 16,384) the
/// matrix stays compressed only. The edge sweep and the block scan need the
/// copy; the edge list of a dense matrix that large takes more than it does.
const ROW_COPY_MAX_BYTES: usize = 1 << 30;

/// Row-major n x n copy of a lower-triangular `distances`, zero on the
/// diagonal. Empty when switched off or above `ROW_COPY_MAX_BYTES`.
fn full_rows(distances: &[f32], size: usize) -> Vec<f32> {
    if !row_reads_requested() || size * size * std::mem::size_of::<f32>() > ROW_COPY_MAX_BYTES {
        return Vec::new();
    }
    let mut rows = vec![0.0f32; size * size];
    let mut next = 0;
    for i in 1..size {
        for j in 0..i {
            rows[i * size + j] = distances[next];
            rows[j * size + i] = distances[next];
            next += 1;
        }
    }
    rows
}

/// On by default. `CANNS_RIPSER_BLOCK_SCAN=0` makes `for_each_under` test one
/// candidate at a time, as before (kept for A/B checks).
pub fn block_scan_requested() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        crate::ripser::core::reduction::env_forced("CANNS_RIPSER_BLOCK_SCAN").unwrap_or(true)
    })
}

/// Candidates tested per step of the batched scan: one bit each in a `u64`.
const SCAN_BLOCK: usize = 64;

/// Which of the `len <= 64` candidates `at..at + len` give a cofacet of
/// diameter <= `threshold`: bit `i` is set when the maximum of `own` (the
/// simplex's diameter, not NaN) and entry `at + i` of each row that begins at
/// one of `starts` is.
///
/// A NaN distance leaves the maximum as it is, as `f32::max` does in the
/// one-at-a-time loop, so the two accept exactly the same candidates. The
/// diameters themselves are not taken from here.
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
        // SAFETY: each row holds `size` entries from its start and
        // `at + len <= size`, so the four entries read are inside it.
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
    #[cfg(not(target_arch = "x86_64"))]
    {
        accept_mask_portable(rows, starts, at, len, own, threshold)
    }
}

/// `accept_mask` without architecture-specific instructions: row by row
/// into a buffer, which the compiler turns into vector code where it can.
#[cfg_attr(target_arch = "x86_64", allow(dead_code))]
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
/// vertex: `sign * base mod modulus`. Two divisions avoided, both provably
/// behaviour-preserving: `modp` on an already-reduced value is the identity,
/// and when `base == 1` (the initial coboundary of a simplex always has
/// coefficient 1) `sign` is already in [0, modulus).
#[inline(always)]
fn cofacet_coefficient(k: IndexT, base: CoefficientT, modulus: CoefficientT) -> CoefficientT {
    let sign: i32 = if k & 1 != 0 { (modulus - 1) as i32 } else { 1 };
    let base = base as i32;
    if base == 1 {
        sign as CoefficientT
    } else {
        modp(((sign * base) % (modulus as i32)) as CoefficientT, modulus)
    }
}

#[derive(Debug, Clone)]
pub struct CompressedDistanceMatrix<const LOWER: bool> {
    pub(crate) distances: Vec<f32>,
    size: usize,
    // Optimize row_offsets only for lower triangular matrices (safer)
    row_offsets: Vec<usize>,
    /// `full_rows` of the lower layout, the one the reduction runs on; empty
    /// for the upper layout and until `fill_rows` is called.
    rows: Vec<f32>,
}

impl<const LOWER: bool> CompressedDistanceMatrix<LOWER> {
    pub fn convert_layout<const NEW_LOWER: bool>(&self) -> CompressedDistanceMatrix<NEW_LOWER> {
        if LOWER == NEW_LOWER {
            return CompressedDistanceMatrix {
                distances: self.distances.clone(),
                size: self.size,
                row_offsets: self.row_offsets.clone(),
                rows: self.rows.clone(),
            };
        }
        CompressedDistanceMatrix::<NEW_LOWER>::from_matrix(self)
    }

    pub fn from_distances(distances: Vec<f32>) -> Result<Self, String> {
        // Validate distances - reject NaN values
        for (i, &d) in distances.iter().enumerate() {
            if d.is_nan() {
                return Err(format!("NaN distance found at index {}", i));
            }
        }

        // compute the size of the matrix based on the number of distances
        // L = N * (N - 1) / 2  =>  8L + 1 = 4N^2 - 4N + 1 = (2N - 1)^2
        // => sqrt(8L + 1) = 2N - 1  =>  N = (sqrt(8L + 1) + 1) / 2
        let len = distances.len() as f64;
        let size_float = (1.0 + (1.0 + 8.0 * len).sqrt()) / 2.0;

        // make sure the size is an integer
        if size_float.fract() != 0.0 {
            return Err("Invalid number of distances for a compressed matrix.".to_string());
        }
        let size = size_float as usize;

        // Optimize row_offsets only for lower triangular matrices (safe)
        let mut row_offsets = Vec::with_capacity(size);
        for i in 0..size {
            if LOWER {
                // Lower triangular: row i contains i elements (j < i)
                // offset = 0 + 1 + 2 + ... + (i-1) = i*(i-1)/2
                // Row zero has no entries; avoid unsigned underflow in debug builds.
                row_offsets.push(i * i.saturating_sub(1) / 2);
            } else {
                // Upper triangular: use original calculation, no optimization
                row_offsets.push(0); // placeholder, not used
            }
        }

        Ok(Self {
            distances,
            size,
            row_offsets,
            rows: Vec::new(),
        })
    }

    /// The same matrix with the row-major copy the cofacet enumerator reads.
    #[cfg(test)]
    pub(crate) fn with_rows(mut self) -> Self {
        DistanceMatrix::fill_rows(&mut self);
        self
    }

    /// return the size of the matrix
    pub fn size(&self) -> usize {
        self.size
    }

    /// get the distance between two indices
    #[inline(always)]
    pub fn get(&self, i: usize, j: usize) -> f32 {
        if i == j {
            return 0.0;
        }

        if LOWER {
            // Lower: i > j - use optimized row_offsets
            let (row, col) = if i > j { (i, j) } else { (j, i) };
            debug_assert!(row < self.row_offsets.len(), "Row {} out of bounds", row);
            debug_assert!(col < row, "Invalid column {} for row {}", col, row);
            let index = unsafe { *self.row_offsets.get_unchecked(row) + col };
            unsafe { *self.distances.get_unchecked(index) }
        } else {
            // Upper: i < j - keep original safe implementation
            let (row, col) = if i < j { (i, j) } else { (j, i) };
            // minus the number of edges in the rows after 'row'
            let total_edges = self.distances.len();
            let n = self.size;

            let tail_rows = n - 1 - row;
            let tail_edges = tail_rows * (tail_rows + 1) / 2;
            let index = total_edges - tail_edges + (col - row - 1);
            unsafe { *self.distances.get_unchecked(index) }
        }
    }

    /// Convert from any matrix that implements the `IndexableMatrix` trait.
    pub fn from_matrix<M: IndexableMatrix>(mat: &M) -> Self {
        let size = mat.size();
        if size <= 1 {
            return Self {
                distances: vec![],
                size,
                row_offsets: vec![],
                rows: vec![],
            };
        }

        let num_distances = size * (size - 1) / 2;
        let mut distances = Vec::with_capacity(num_distances);

        // Fill the `distances` vector according to the layout
        if LOWER {
            // Lower triangular
            for i in 1..size {
                for j in 0..i {
                    distances.push(mat.get(i, j));
                }
            }
        } else {
            // Upper triangular
            for i in 0..size - 1 {
                for j in i + 1..size {
                    distances.push(mat.get(i, j));
                }
            }
        }

        // Calculate row_offsets
        let mut row_offsets = Vec::with_capacity(size);
        for i in 0..size {
            if LOWER {
                // Lower triangular: row i contains i elements (j < i)
                if i == 0 {
                    row_offsets.push(0);
                } else {
                    row_offsets.push(i * (i - 1) / 2);
                }
            } else {
                // Upper triangular: no optimization, use placeholder
                row_offsets.push(0);
            }
        }

        Self {
            distances,
            size,
            row_offsets,
            rows: Vec::new(),
        }
    }
}

/// A negative length no larger than this share of the longest one is a rounding
/// error of zero, as in `-log(1 + 1e-7)` or `1 - correlation`.
const ROUNDING: f32 = 1e-6;

/// The reduction orders lengths by their bits, which is right for
/// `0 <= length` only: -0.0 would come after infinity and negative lengths in
/// reverse. The readers turn -0.0 into 0.0; given the shortest and the longest
/// finite length, this says whether negative ones may be read as zero (true),
/// do not occur (false), or make the input invalid.
pub(crate) fn negative_lengths_are_rounding(shortest: f32, longest: f32) -> Result<bool, ()> {
    if shortest >= 0.0 {
        Ok(false)
    } else if -shortest <= ROUNDING * longest {
        Ok(true)
    } else {
        Err(())
    }
}

pub(crate) fn longest_finite(lengths: impl Iterator<Item = f32>) -> f32 {
    lengths.filter(|d| d.is_finite()).fold(0.0, f32::max)
}

impl CompressedDistanceMatrix<true> {
    /// From the upper triangle of a square matrix, read as `entry(row, col)`
    /// with row < col. This is the layout the reduction runs on, so nothing
    /// is copied twice.
    pub fn from_upper_triangle(
        size: usize,
        entry: impl Fn(usize, usize) -> f32,
    ) -> Result<Self, String> {
        // The caller's rows are our columns: go by blocks of them.
        const BLOCK: usize = 64;
        let size = size.max(1);
        let start = |i: usize| i * i.saturating_sub(1) / 2;
        let mut distances = vec![0.0f32; start(size)];
        let (mut missing, mut shortest) = (false, 0.0f32);
        for from in (0..size).step_by(BLOCK) {
            for i in from + 1..size {
                let to = i.min(from + BLOCK);
                let row = &mut distances[start(i) + from..start(i) + to];
                for (j, d) in (from..to).zip(row) {
                    *d = entry(j, i) + 0.0; // -0.0 becomes 0.0
                    missing |= d.is_nan();
                    shortest = shortest.min(*d);
                }
            }
        }
        let pairs = || (0..size).flat_map(|j| (j + 1..size).map(move |i| (j, i)));
        if missing {
            let first = pairs().position(|(j, i)| distances[start(i) + j].is_nan());
            return Err(format!(
                "NaN distance found at index {}",
                first.unwrap_or_default()
            ));
        }
        if shortest < 0.0 {
            let longest = longest_finite(distances.iter().copied());
            if negative_lengths_are_rounding(shortest, longest).is_err() {
                let worst = pairs().find(|&(j, i)| distances[start(i) + j] == shortest);
                let (j, i) = worst.unwrap_or_default();
                return Err(format!(
                    "Negative distance {shortest} found between points {j} and {i}; \
                     distances must be nonnegative"
                ));
            }
            for d in &mut distances {
                *d = d.max(0.0);
            }
        }
        Ok(Self {
            distances,
            size,
            row_offsets: (0..size).map(start).collect(),
            rows: Vec::new(),
        })
    }
}

pub type CompressedLowerDistanceMatrix = CompressedDistanceMatrix<true>;
pub type CompressedUpperDistanceMatrix = CompressedDistanceMatrix<false>;

impl<const LOWER: bool> IndexableMatrix for CompressedDistanceMatrix<LOWER> {
    fn size(&self) -> usize {
        self.size()
    }
    fn get(&self, i: usize, j: usize) -> f32 {
        self.get(i, j)
    }
}

impl<const LOWER: bool> DistanceMatrix for CompressedDistanceMatrix<LOWER> {
    fn size(&self) -> usize {
        CompressedDistanceMatrix::size(self)
    }

    fn get(&self, i: usize, j: usize) -> f32 {
        CompressedDistanceMatrix::get(self, i, j)
    }

    fn rows(&self) -> &[f32] {
        &self.rows
    }

    fn fill_rows(&mut self) {
        if LOWER && self.rows.is_empty() {
            self.rows = full_rows(&self.distances, self.size);
        }
    }
}

impl<const LOWER: bool> VertexBirth for CompressedDistanceMatrix<LOWER> {
    fn vertex_birth(&self, _i: IndexT) -> ValueT {
        0.0
    }
}

impl<const LOWER: bool> EdgeProvider for CompressedDistanceMatrix<LOWER> {
    fn edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        binom: &BinomialCoeffTable,
    ) -> Vec<DiameterIndexT> {
        let n_usize = n as usize;
        // Pre-allocate with estimated capacity to reduce reallocations
        let mut edges = Vec::with_capacity((n_usize * (n_usize - 1)) / 4);

        // Use row-by-row generation like C++ ripser to avoid O(n) vertex decoding
        for i in 1..n_usize {
            for j in 0..i {
                let length = self.get(i, j);
                if length <= threshold {
                    let idx = binom.get(i as IndexT, 2) + j as IndexT;
                    edges.push(DiameterIndexT::new(length, idx));
                }
            }
        }

        // Sort edges by diameter (ascending), then by index (descending) for H0 compatibility
        edges.sort_unstable_by(|a, b| {
            a.get_diameter()
                .total_cmp(&b.get_diameter())
                .then_with(|| b.get_index().cmp(&a.get_index()))
        });
        edges
    }

    fn short_edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        _binom: &BinomialCoeffTable,
    ) -> Option<Vec<ShortEdge>> {
        if n > ShortEdge::MAX_POINTS {
            return None;
        }
        if LOWER {
            return Some(ShortEdge::sorted_from(&self.distances, threshold));
        }
        let count = self.distances.iter().filter(|&&d| d <= threshold).count();
        let mut edges = Vec::with_capacity(count);
        for u in 1..n as usize {
            for v in 0..u {
                let d = self.get(u, v);
                if d <= threshold {
                    edges.push(ShortEdge::new(d, u, v));
                }
            }
        }
        ShortEdge::sort(&mut edges);
        Some(edges)
    }
}

/// The cofacet diameter: the maximum of the simplex's own diameter and the
/// distances from the new vertex to the simplex vertices, read in order.
///
/// EARLY EXIT. Every caller keeps a cofacet only when its diameter is <= the
/// threshold, and the true diameter is >= the running maximum, so once the
/// running maximum is above the threshold the cofacet is rejected either way
/// and the remaining distances cannot change that. At o3_4096 (threshold 1.4)
/// that is 98.7% of the candidates, and each skipped read is a scattered miss
/// into a 33.5 MB matrix.
///
/// The test is on the distance, not on the running maximum: the running
/// maximum can only reach `reject_at` through a read, because the simplex's
/// own diameter is <= the threshold. So one comparison instead of two, and
/// one link shorter on the critical path. The value returned after an early
/// exit is a partial maximum, but it is already above the threshold, so no
/// caller can observe it: a caller that kept it would keep the exact diameter
/// too. The iterator is lazy, so a skipped distance is not read.
#[inline(always)]
fn running_max(
    mut diameter: ValueT,
    reject_at: ValueT,
    early_exit: bool,
    distances: impl Iterator<Item = ValueT>,
) -> ValueT {
    for d in distances {
        diameter = diameter.max(d);
        if early_exit && d >= reject_at {
            break;
        }
    }
    diameter
}

// Maximum simplex vertices stored inline in the coboundary enumerator. A
// simplex of homology dimension d has d+1 vertices; persistence beyond a
// handful of dimensions is computationally infeasible, so a small stack array
// removes the per-enumerator heap allocation that a Vec would incur.
const MAX_COFACET_SIMPLEX_VERTICES: usize = 16;

// Dense coboundary enumerator for compressed distance matrices
pub struct SimplexCoboundaryEnumerator<'a, M>
where
    M: DistanceMatrix,
{
    idx_below: IndexT,
    idx_above: IndexT,
    v: IndexT,
    k: IndexT,
    vertices: [IndexT; MAX_COFACET_SIMPLEX_VERTICES],
    num_vertices: usize,
    simplex: DiameterEntryT,
    modulus: CoefficientT,
    dist: &'a M,
    /// `dist.rows()`, and where the row of each simplex vertex starts in it.
    /// Candidates are visited by decreasing vertex, so each simplex vertex
    /// gives one contiguous stream of reads; through `get` every candidate
    /// above a simplex vertex is in a row of its own. Empty: read through
    /// `get`.
    rows: &'a [f32],
    row_starts: [usize; MAX_COFACET_SIMPLEX_VERTICES],
    binomial_coeff: &'a BinomialCoeffTable,
    /// The value a distance has to reach for the cofacet to be rejected.
    ///
    /// ONE comparison per read, for both kinds of threshold. A finite
    /// threshold T rejects on `d > T`, and `d >= next_up(T)` is exactly that
    /// for every finite d, with an infinite distance covered by the same
    /// comparison. An infinite threshold rejects nothing but an infinite
    /// distance, and `d >= INFINITY` is exactly `d == INFINITY`. That is why
    /// the test cannot simply be `d > T`: with an infinite threshold it
    /// would never be true, so it would be pure overhead on every read, and
    /// the corpus runs at threshold = infinity with cheap cache-resident
    /// reads. Measured on the 1,200-vertex ASA matrix, the two-comparison
    /// form made the run 7% slower.
    reject_at: ValueT,
    /// Whether the early exit is enabled.
    ///
    /// The ablation arm turns it off, and it has to restore the OLD
    /// behaviour exactly: a partly-on early exit is not an ablation, it is
    /// a third thing that no table describes.
    early_exit: bool,
}

impl<M> CofacetEnumerator for SimplexCoboundaryEnumerator<'_, M>
where
    M: DistanceMatrix,
{
    fn has_next(&self, all_cofacets: bool) -> bool {
        self.v >= self.k
            && (all_cofacets || self.binomial_coeff.get(self.v, self.k) > self.idx_below)
    }

    #[inline(always)]
    fn simplex_vertices(&self) -> &[IndexT] {
        &self.vertices[..self.num_vertices]
    }

    // `next` steps `v` down after it has used it
    #[inline(always)]
    fn last_vertex(&self) -> IndexT {
        self.v + 1
    }

    // Inlined into the enumeration loops, so the enumerator's state stays in
    // registers from one candidate to the next. Measured on one thread, with
    // the row reads: grid_1 7.36 s -> 7.06 s, X-maze 3.70 s -> 3.50 s.
    #[allow(clippy::should_implement_trait)]
    #[inline(always)]
    fn next(&mut self) -> DiameterEntryT {
        while self.binomial_coeff.get(self.v, self.k) <= self.idx_below {
            self.idx_below -= self.binomial_coeff.get(self.v, self.k);
            self.idx_above += self.binomial_coeff.get(self.v, self.k + 1);
            self.v -= 1;
            self.k -= 1;
            debug_assert!(self.k >= 0, "k should not be negative");
        }

        // The cofacet diameter is the maximum of the simplex's own diameter
        // and the distances from the new vertex to the simplex vertices.
        //
        // Two variants of the read through `get` were measured at
        // n = 300..500 and both came out NEUTRAL, so do not retry them: a row
        // view that reads row_offsets[v] once instead of per element (+0.04%
        // at n=300, +1.6% at n=500, the compiler already hoists that load),
        // and a software prefetch of the next rows (+4.1% and -1.5% in two
        // interleaved passes, inside the run-to-run noise). The row-major
        // copy changes which lines are read, not how: see `rows`.
        //
        // The loop's state is hoisted out of it: a call through the matrix may
        // write through `self`, so the compiler reloads these fields on every
        // iteration. A local cannot be aliased.
        let reject_at = self.reject_at;
        let early_exit = self.early_exit;
        let v = self.v as usize;
        let cofacet_diameter = if self.rows.is_empty() {
            let dist = self.dist;
            let vertices = &self.vertices[..self.num_vertices];
            running_max(
                self.simplex.get_diameter(),
                reject_at,
                early_exit,
                vertices.iter().map(|&w| dist.get(v, w as usize)),
            )
        } else {
            let rows = self.rows;
            let starts = &self.row_starts[..self.num_vertices];
            running_max(
                self.simplex.get_diameter(),
                reject_at,
                early_exit,
                // In bounds: `start` is `w * size` with `w < size`, and `v < size`.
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

    /// With the row-major copy: the candidates are tested 64 at a time
    /// (`accept_mask`), and an entry is built only for those the threshold
    /// keeps. One at a time, every candidate paid for its index and its
    /// coefficient (a division, when the simplex's coefficient is not 1)
    /// before the threshold was looked at: on a matrix cut at its 40th
    /// percentile, where 84% of the candidates are rejected, that was three
    /// quarters of the time spent adding columns.
    ///
    /// The accepted candidates, their order and their entries are those of
    /// the one-at-a-time loop: the diameter of an accepted candidate is
    /// computed by the same `max` fold over the same reads (an early exit
    /// cannot fire for a candidate the threshold keeps, except on an infinite
    /// distance under an infinite threshold, where the maximum is infinite
    /// either way), the index by the same sums, the coefficient by the same
    /// function.
    #[inline(always)]
    fn for_each_under<F>(&mut self, threshold: ValueT, mut f: F)
    where
        F: FnMut(DiameterEntryT, IndexT) -> bool,
    {
        let own = self.simplex.get_diameter();
        if self.rows.is_empty() || self.v < 0 || own.is_nan() || !block_scan_requested() {
            while self.has_next(true) {
                let cofacet = self.next();
                if cofacet.get_diameter() <= threshold && !f(cofacet, self.v + 1) {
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
                    // In bounds: `start` is `w * size` with `w < size`, and `v < size`.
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

impl<'a, M> SimplexCoboundaryEnumerator<'a, M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + Sync,
{
    pub fn new(
        simplex: DiameterEntryT,
        dim: IndexT,
        n: IndexT,
        dist: &'a M,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: CoefficientT,
        threshold: ValueT,
    ) -> Self {
        // Fill the simplex vertices into an inline stack buffer (no heap alloc).
        let mut vertices = [0 as IndexT; MAX_COFACET_SIMPLEX_VERTICES];
        let num_vertices =
            fill_simplex_vertices(simplex.get_index(), dim, n, binomial_coeff, &mut vertices);
        let rows = dist.rows();
        let mut row_starts = [0usize; MAX_COFACET_SIMPLEX_VERTICES];
        if !rows.is_empty() {
            let size = dist.size();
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
                // The next float above the threshold: `d >= reject_at` is
                // then exactly `d > threshold`.
                f32::from_bits(threshold.to_bits() + 1)
            } else {
                // An infinite threshold rejects nothing except an infinite
                // distance, and `d >= INFINITY` is exactly `d == INFINITY`.
                f32::INFINITY
            },
            early_exit: early_exit_allowed(),
        }
    }
}

// Extract simplex vertices into a caller-provided buffer, returning the count.
// Avoids the heap allocation of returning a Vec on the hot enumeration path.
fn fill_simplex_vertices(
    mut idx: IndexT,
    dim: IndexT,
    mut n: IndexT,
    binomial_coeff: &BinomialCoeffTable,
    out: &mut [IndexT; MAX_COFACET_SIMPLEX_VERTICES],
) -> usize {
    let count = (dim + 1) as usize;
    debug_assert!(
        count <= MAX_COFACET_SIMPLEX_VERTICES,
        "simplex dimension {} exceeds inline vertex buffer",
        dim
    );
    n -= 1;

    // Diameter uses max over vertices, so ordering is irrelevant; write directly.
    for (slot, k) in out.iter_mut().zip((1..=dim + 1).rev()) {
        n = get_max_vertex(idx, k, n, binomial_coeff);
        *slot = n;
        idx -= binomial_coeff.get(n, k);
    }
    count
}

#[inline(always)]
pub fn get_max_vertex(
    idx: IndexT,
    k: IndexT,
    n: IndexT,
    binomial_coeff: &BinomialCoeffTable,
) -> IndexT {
    // Fast path for k=2 using closed-form solution (most common case)
    if k == 2 {
        // For k=2: binom(n, 2) = n*(n-1)/2 = idx
        // => n^2 - n - 2*idx = 0
        // => n = (1 + sqrt(1 + 8*idx)) / 2
        let discriminant = 1.0 + 8.0 * (idx as f64);
        let n_float = (1.0 + discriminant.sqrt()) / 2.0;
        return n_float.floor() as IndexT;
    }

    // General case: binary search
    let mut top = n;
    let bottom = k - 1;

    let binom_top = binomial_coeff.get(top, k);

    if binom_top > idx {
        let mut count = top - bottom;

        while count > 0 {
            let step = count >> 1;
            let mid = top - step;

            let binom_mid = binomial_coeff.get(mid, k);

            if binom_mid > idx {
                top = mid - 1;
                count -= step + 1;
            } else {
                count = step;
            }
        }
    }

    top
}

impl<const LOWER: bool> HasCofacets for CompressedDistanceMatrix<LOWER> {
    type Enumerator<'a> = SimplexCoboundaryEnumerator<'a, Self>;

    fn cofacet_enumerator<'a>(
        &'a self,
        simplex: DiameterEntryT,
        dim: IndexT,
        n: IndexT,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: CoefficientT,
        threshold: ValueT,
    ) -> Self::Enumerator<'a> {
        SimplexCoboundaryEnumerator::new(simplex, dim, n, self, binomial_coeff, modulus, threshold)
    }
}

// Note: Removed ripser compatibility traits - no longer needed

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ripser::core::assembly::allocation_assembly_tests::random_matrix;
    use rand::{rngs::StdRng, SeedableRng};

    /// Everything an enumerator yields: how many candidates, and the accepted
    /// ones as (diameter bits, index, coefficient).
    fn drain(
        mut e: SimplexCoboundaryEnumerator<'_, CompressedDistanceMatrix<true>>,
        threshold: f32,
        all_cofacets: bool,
        early_exit: bool,
    ) -> (usize, Vec<(u32, IndexT, CoefficientT)>) {
        e.early_exit = early_exit;
        let (mut candidates, mut accepted) = (0, Vec::new());
        while e.has_next(all_cofacets) {
            let c = e.next();
            candidates += 1;
            if c.get_diameter() <= threshold {
                accepted.push((
                    c.get_diameter().to_bits(),
                    c.get_index(),
                    c.get_coefficient(),
                ));
            }
        }
        (candidates, accepted)
    }

    /// The diameter table addresses a cofacet by the vertex the enumerator
    /// added. So: that vertex, put together with the simplex's own, must give
    /// the cofacet's index under `simplex_index`, for edges and triangles.
    #[test]
    fn cofacets_name_their_new_vertex() {
        use crate::ripser::types::coboundary_heap::simplex_index;
        let mut rng = StdRng::seed_from_u64(7);
        let mut checked = 0usize;
        for n in [5usize, 6, 33, 70] {
            let matrix = random_matrix(n, 0, &mut rng);
            let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
            for dim in 1..=2 as IndexT {
                for index in 0..binomial.get(n as IndexT, dim + 1) {
                    let simplex = DiameterEntryT::new(0.0, index, 1);
                    let mut e = SimplexCoboundaryEnumerator::new(
                        simplex,
                        dim,
                        n as IndexT,
                        &matrix,
                        &binomial,
                        47,
                        f32::INFINITY,
                    );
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
    /// `get`, with the early exit off and on.
    #[test]
    fn row_reads_enumerate_the_same_cofacets() {
        let mut rng = StdRng::seed_from_u64(31);
        let (mut simplices, mut accepted_total) = (0usize, 0usize);
        for kind in 0..5 {
            for n in [6usize, 33, 70, 140] {
                let through_get = random_matrix(n, kind, &mut rng);
                let with_rows = through_get.clone().with_rows();
                assert_eq!(with_rows.rows().len(), n * n);
                assert!(through_get.rows().is_empty());
                let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
                for dim in 1..=2 as IndexT {
                    // Every simplex where that is cheap, every 23rd otherwise.
                    let count = binomial.get(n as IndexT, dim + 1);
                    let step = if count > 60_000 { 23 } else { 1 };
                    for index in (0..count).step_by(step) {
                        let mut vertices = [0 as IndexT; MAX_COFACET_SIMPLEX_VERTICES];
                        let nv = fill_simplex_vertices(
                            index,
                            dim,
                            n as IndexT,
                            &binomial,
                            &mut vertices,
                        );
                        let mut diameter = 0f32;
                        for a in 0..nv {
                            for b in 0..a {
                                diameter = diameter
                                    .max(with_rows.get(vertices[a] as usize, vertices[b] as usize));
                            }
                        }
                        let (modulus, coefficient) = match index % 3 {
                            0 => (2, 1),
                            1 => (47, 1),
                            _ => (47, 5),
                        };
                        let simplex = DiameterEntryT::new(diameter, index, coefficient);
                        for threshold in [1.0f32, 3.0, f32::INFINITY] {
                            for all_cofacets in [true, false] {
                                for early_exit in [false, true] {
                                    let run = |m| {
                                        let e = SimplexCoboundaryEnumerator::new(
                                            simplex,
                                            dim,
                                            n as IndexT,
                                            m,
                                            &binomial,
                                            modulus,
                                            threshold,
                                        );
                                        drain(e, threshold, all_cofacets, early_exit)
                                    };
                                    let (old, new) = (run(&through_get), run(&with_rows));
                                    assert_eq!(
                                        old, new,
                                        "{kind} {n} {dim} {index} {threshold} {all_cofacets} {early_exit}"
                                    );
                                    accepted_total += new.1.len();
                                }
                            }
                        }
                        simplices += 1;
                    }
                }
            }
        }
        // The comparison must not pass on empty enumerations.
        assert!(
            simplices > 100_000 && accepted_total > 1_000_000,
            "{simplices} {accepted_total}"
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
        let (mut simplices, mut accepted_total, mut rejected_total) = (0usize, 0usize, 0usize);
        for kind in 0..5 {
            for n in [6usize, 33, 64, 65, 70, 129, 200] {
                let matrix = random_matrix(n, kind, &mut rng).with_rows();
                assert_eq!(matrix.rows().len(), n * n);
                let binomial = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
                for dim in 1..=2 as IndexT {
                    let count = binomial.get(n as IndexT, dim + 1);
                    let step = (count / 3_000).max(1) as usize;
                    for index in (0..count).step_by(step) {
                        let mut vertices = [0 as IndexT; MAX_COFACET_SIMPLEX_VERTICES];
                        let nv = fill_simplex_vertices(
                            index,
                            dim,
                            n as IndexT,
                            &binomial,
                            &mut vertices,
                        );
                        let mut diameter = 0f32;
                        for a in 0..nv {
                            for b in 0..a {
                                diameter = diameter
                                    .max(matrix.get(vertices[a] as usize, vertices[b] as usize));
                            }
                        }
                        let (modulus, coefficient) = match index % 3 {
                            0 => (2, 1),
                            1 => (47, 1),
                            _ => (47, 5),
                        };
                        let simplex = DiameterEntryT::new(diameter, index, coefficient);
                        for threshold in [1.0f32, 3.0, f32::INFINITY] {
                            for early_exit in [false, true] {
                                let make = || {
                                    let mut e = SimplexCoboundaryEnumerator::new(
                                        simplex,
                                        dim,
                                        n as IndexT,
                                        &matrix,
                                        &binomial,
                                        modulus,
                                        threshold,
                                    );
                                    e.early_exit = early_exit;
                                    e
                                };
                                // one at a time: every candidate, the accepted ones kept
                                let mut one = make();
                                let mut expected = Vec::new();
                                let mut candidates = 0usize;
                                while one.has_next(true) {
                                    let c = one.next();
                                    candidates += 1;
                                    if c.get_diameter() <= threshold {
                                        expected.push((
                                            candidates,
                                            c.get_diameter().to_bits(),
                                            c.get_index(),
                                            c.get_coefficient(),
                                            one.last_vertex(),
                                        ));
                                    }
                                }
                                rejected_total += candidates - expected.len();
                                // `skip` candidates through `next` first, then the rest in one call
                                for skip in [0, 1, candidates / 3, candidates] {
                                    let mut e = make();
                                    for _ in 0..skip {
                                        e.next();
                                    }
                                    let mut got = Vec::new();
                                    e.for_each_under(threshold, |c, v| {
                                        got.push((
                                            c.get_diameter().to_bits(),
                                            c.get_index(),
                                            c.get_coefficient(),
                                            v,
                                        ));
                                        true
                                    });
                                    let rest: Vec<_> = expected
                                        .iter()
                                        .filter(|x| x.0 > skip)
                                        .map(|x| (x.1, x.2, x.3, x.4))
                                        .collect();
                                    assert_eq!(
                                        got, rest,
                                        "{kind} {n} {dim} {index} {threshold} {early_exit} {skip}"
                                    );
                                    assert!(!e.has_next(true) && !e.has_next(false));
                                }
                                // stopped by the callback after `stop` cofacets
                                for stop in [1usize, 2, 7] {
                                    let mut got = Vec::new();
                                    make().for_each_under(threshold, |c, v| {
                                        got.push((
                                            c.get_diameter().to_bits(),
                                            c.get_index(),
                                            c.get_coefficient(),
                                            v,
                                        ));
                                        got.len() < stop
                                    });
                                    let head: Vec<_> = expected
                                        .iter()
                                        .take(stop)
                                        .map(|x| (x.1, x.2, x.3, x.4))
                                        .collect();
                                    assert_eq!(got, head, "{kind} {n} {dim} {index} stop {stop}");
                                }
                                accepted_total += expected.len();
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
            simplices > 100_000 && accepted_total > 1_000_000 && rejected_total > 1_000_000,
            "{simplices} {accepted_total} {rejected_total}"
        );
    }

    /// The two forms of the mask agree, with NaN and infinite distances in
    /// the rows, and a NaN never rejects a candidate.
    #[test]
    fn accept_masks_agree() {
        use rand::Rng;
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

    #[test]
    fn lower_triangle_offsets_include_empty_first_row() {
        let single = CompressedDistanceMatrix::<true>::from_distances(vec![]).unwrap();
        assert_eq!(single.size(), 1);
        assert_eq!(single.row_offsets, [0]);
        assert_eq!(single.get(0, 0), 0.0);

        let matrix =
            CompressedDistanceMatrix::<true>::from_distances(vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
                .unwrap();
        assert_eq!(matrix.size(), 4);
        assert_eq!(matrix.row_offsets, [0, 0, 1, 3]);
        let mut index = 0;
        for i in 0..matrix.size() {
            assert_eq!(matrix.get(i, i), 0.0);
            for j in 0..i {
                let expected = (index + 1) as f32;
                assert_eq!(matrix.get(i, j), expected);
                assert_eq!(matrix.get(j, i), expected);
                index += 1;
            }
        }
    }
}
