// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The entry points `rips_dense` and `rips_sparse`, what is prepared before the
//! pass over the edges, dimension 0, and the choice between the pass over the
//! edges and the column reduction for the others.

use super::{apparent, one_pass::applies, ColumnAssembler, MatrixReducer, Progress};
use crate::matrix::cofacets::MAX_VERTICES;
use crate::matrix::{DenseDistanceMatrix, DistanceMatrix, SparseDistanceMatrix};
use crate::switches::prep_threads;
use crate::types::{
    CoefficientT, DiameterIndexT, IndexT, PersistencePair, RipsResults, ShortEdge, ValueT,
};
use crate::utils::field::checked_modulus;
use crate::utils::{edge_ends, BinomialCoeffTable, UnionFind};
use rustc_hash::FxHashMap;
use std::sync::Arc;
use std::time::Duration;

/// What to compute, and how to tell about it. Take `Options::default()` and
/// change its fields.
#[non_exhaustive]
pub struct Options {
    /// The highest dimension wanted.
    pub max_dim: i32,
    /// Edges longer than this are left out. Infinity stands for the enclosing
    /// radius of a dense matrix, past which nothing more happens, and for the
    /// longest listed length of a sparse one.
    pub threshold: f32,
    /// Coefficients are taken modulo this prime, at most 251.
    pub modulus: i32,
    /// Give a representative cocycle with every bar above dimension 0.
    pub cocycles: bool,
    /// Say on stderr what is being done.
    pub verbose: bool,
    /// Called now and then while the computation runs.
    pub progress: Option<Progress>,
    /// The least time between two such calls.
    pub progress_interval: Duration,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            max_dim: 1,
            threshold: f32::INFINITY,
            modulus: 2,
            cocycles: false,
            verbose: false,
            progress: None,
            progress_interval: Duration::from_secs(3),
        }
    }
}

fn checked_options(o: &Options) -> Result<CoefficientT, String> {
    if o.max_dim < 0 {
        return Err(format!("maxdim must be nonnegative, got {}", o.max_dim));
    }
    if o.threshold.is_nan() {
        return Err("thresh is NaN".to_string());
    }
    checked_modulus(o.modulus)
}

/// The largest finite length (minus infinity if there is none), whether one is
/// not finite, how many are up to the threshold, and how many are zero.
fn scan_lengths(lengths: &[f32], threshold: f32, threads: usize) -> (f32, bool, usize, usize) {
    let block = |block: &[f32]| {
        // 32-bit integers only, so that the compiler vectorizes the loop.
        // Without the sign bit, the bits of a float are ordered like its
        // absolute value.
        let (mut here, mut finite, mut zero) = (0u32, 0u32, 0u32);
        let (mut above, mut below) = (-1i32, i32::MAX);
        for &d in block {
            let size = (d.to_bits() & 0x7fff_ffff) as i32;
            let is_finite = size < 0x7f80_0000;
            let negative = d.to_bits() as i32 >> 31;
            here += (d <= threshold) as u32;
            finite += is_finite as u32;
            zero += (size == 0) as u32;
            above = above.max(if is_finite { size | negative } else { -1 });
            below = below.min(if is_finite { size } else { i32::MAX });
        }
        (above, below, finite as usize, here as usize, zero as usize)
    };
    let (above, below, finite, count, zeros) = crate::utils::over_blocks(
        lengths,
        4096,
        threads,
        (-1i32, i32::MAX, 0usize, 0usize, 0usize),
        block,
        |a, b| (a.0.max(b.0), a.1.min(b.1), a.2 + b.2, a.3 + b.3, a.4 + b.4),
    );
    let mut max_finite = f32::NEG_INFINITY;
    if above >= 0 {
        max_finite = f32::from_bits(above as u32);
    } else if finite > 0 {
        // all of them negative: the smallest size is the largest length
        max_finite = -f32::from_bits(below as u32);
    }
    (max_finite, finite < lengths.len(), count, zeros)
}

/// Lists of neighbours are made only where pairs are really missing and the
/// threshold cuts into the lengths that are there. A full matrix with one large
/// value written in place of the missing pairs is not such a case. What the
/// lists are worth: docs/adr/0010.
fn use_sparse_representation(threshold: f32, max_finite: f32, has_non_finite: bool) -> bool {
    threshold < max_finite && max_finite.is_finite() && has_non_finite
}

/// The bars of a full distance matrix.
pub fn rips_dense(dist: DenseDistanceMatrix, options: Options) -> Result<RipsResults, String> {
    Ok(run_prepared(prepare_dense(dist, options)?))
}

/// What is done to a full distance matrix before the pass over its edges; all
/// of it can be done on many threads (docs/adr/0022).
pub fn prepare_dense(dist: DenseDistanceMatrix, options: Options) -> Result<Prepared, String> {
    let modulus = checked_options(&options)?;
    let threshold = match options.threshold {
        f32::MAX | f32::INFINITY => dist.enclosing_radius(),
        finite => finite,
    };
    let lengths = dist.distances();
    let (max_finite, has_non_finite, num_edges, zeros) =
        scan_lengths(lengths, threshold, prep_threads(lengths.len()));
    // From dimension 1 on, points that lie on one another are taken once if
    // only bars are wanted (docs/METHOD.md, "Copies of a point"). They are
    // looked for if more than n pairs are at distance zero: in a fuzzy
    // neighbour graph every point has one such neighbour that is no copy. A
    // cocycle has values on the copies too, and below a threshold of zero
    // nothing is joined.
    let given = dist.size();
    let bars_only = options.max_dim >= 1 && !options.cocycles;
    let dist = if zeros > given && threshold >= 0.0 && bars_only {
        dist.without_copies()
    } else {
        dist
    };
    if options.verbose && dist.size() < given {
        let copies = given - dist.size();
        eprintln!("asaph: {copies} of {given} points left out, copies of others");
    }
    if use_sparse_representation(threshold, max_finite, has_non_finite) {
        let sparse = SparseDistanceMatrix::from_dense(&dist, threshold);
        drop(dist);
        Ok(Prepared::Sparse(prepared(
            sparse, threshold, modulus, options, num_edges,
        )?))
    } else {
        Ok(Prepared::Dense(prepared(
            dist, threshold, modulus, options, num_edges,
        )?))
    }
}

/// The bars of `n` points of which the pairs (`rows[k]`, `cols[k]`) with
/// row < column are `values[k]` apart; a pair that is not listed is never
/// joined. An entry on the diagonal is the birth of its point.
pub fn rips_sparse(
    rows: &[i32],
    cols: &[i32],
    values: &[f32],
    n: i32,
    options: Options,
) -> Result<RipsResults, String> {
    Ok(run_prepared(prepare_sparse(
        rows, cols, values, n, options,
    )?))
}

/// What is done to a sparse matrix before the pass over its edges.
pub fn prepare_sparse(
    rows: &[i32],
    cols: &[i32],
    values: &[f32],
    n: i32,
    options: Options,
) -> Result<Prepared, String> {
    let modulus = checked_options(&options)?;
    let mut dist = SparseDistanceMatrix::from_coo(rows, cols, values, n, options.threshold)?;
    if options.max_dim >= 1 {
        dist.check_lengths()?;
    }
    // A pair that is not listed is infinitely far apart. Without a finite
    // threshold its triangles would enter the filtration at infinity.
    let threshold = options.threshold.min(dist.longest_edge());
    let listed = rows.iter().zip(cols).zip(values);
    let edges = listed.filter(|&((i, j), &d)| i < j && d <= threshold);
    let num_edges = edges.count();
    Ok(Prepared::Sparse(prepared(
        dist, threshold, modulus, options, num_edges,
    )?))
}

/// A matrix of which everything is known that does not take the pass over its
/// edges: what `run_prepared` takes, and what a batch has for every matrix
/// before it runs any pass (docs/adr/0022).
pub enum Prepared {
    Dense(PreparedMatrix<DenseDistanceMatrix>),
    Sparse(PreparedMatrix<SparseDistanceMatrix>),
}

/// A matrix with its edges in the order of the filtration.
pub struct PreparedMatrix<M> {
    ripser: Ripser<M>,
    sorted: Sorted,
    num_edges: usize,
}

fn prepared<M: DistanceMatrix>(
    dist: M,
    threshold: ValueT,
    modulus: CoefficientT,
    options: Options,
    num_edges: usize,
) -> Result<PreparedMatrix<M>, String> {
    let dim_max = options.max_dim as IndexT;
    // -0.0 becomes 0.0: `Cofacets::new` adds 1 to the bits of the threshold to
    // have the next larger number. This has to come after the last minimum:
    // `f32::min` may return a zero of either sign, so the compiler leaves out a
    // `+ 0.0` before it (docs/adr/0009).
    let threshold = threshold + 0.0;
    let mut ripser = Ripser::new(dist, dim_max, threshold, 1.0, modulus, options.cocycles)?;
    ripser.verbose = options.verbose;
    ripser.progress = options.progress;
    ripser.progress_interval = options.progress_interval;
    let sorted = ripser.prepare();
    Ok(PreparedMatrix {
        ripser,
        sorted,
        num_edges,
    })
}

/// The bars of a prepared matrix.
pub fn run_prepared(prepared: Prepared) -> RipsResults {
    match prepared {
        Prepared::Dense(prepared) => prepared.run(),
        Prepared::Sparse(prepared) => prepared.run(),
    }
}

impl<M: DistanceMatrix> PreparedMatrix<M> {
    fn run(mut self) -> RipsResults {
        self.ripser.compute(self.sorted);
        let mut results = self.ripser.into_results();
        results.num_edges = self.num_edges;
        results
    }
}

/// One computation, from the matrix to the bars.
pub struct Ripser<M> {
    pub dist: M,
    pub n: IndexT,
    pub dim_max: IndexT,
    pub threshold: ValueT,
    /// Only bars with death > birth * ratio are reported.
    pub ratio: f32,
    pub modulus: CoefficientT,
    pub binomial_coeff: BinomialCoeffTable,
    pub do_cocycles: bool,
    pub verbose: bool,
    pub progress: Option<Progress>,
    pub progress_interval: Duration,
    /// Birth, death, birth, death, ... for every dimension.
    pub births_and_deaths_by_dim: Vec<Vec<ValueT>>,
    /// A cocycle is the vertices and the coefficient of its first simplex,
    /// then of its second, and so on.
    pub cocycles_by_dim: Vec<Vec<Vec<i32>>>,
    /// Do not store the columns of the last dimension that an apparent pair
    /// settles: the reduction finds them again from their death side.
    pub filter_apparent: bool,
    /// Up to dimension 2: no columns, one pass over the edges where it applies.
    pub by_links: bool,
    /// Columns handed to the reduction in the last dimension.
    pub stored_columns: usize,
}

type Edges = Option<Arc<Vec<ShortEdge>>>;

/// The edges of a matrix in the order of the filtration, and what one pass
/// over them needs to know.
struct Sorted {
    short: Edges,
    long: Vec<DiameterIndexT>,
    /// Whether one pass can take the edges, and the sum over the edges of how
    /// many there are of the same length (`one_pass::applies`).
    applies: Option<usize>,
}

impl<M: DistanceMatrix> Ripser<M> {
    pub fn new(
        dist: M,
        dim_max: IndexT,
        threshold: ValueT,
        ratio: f32,
        modulus: CoefficientT,
        do_cocycles: bool,
    ) -> Result<Self, String> {
        let n = dist.size() as IndexT;
        let most = MAX_VERTICES as IndexT;
        if dim_max >= most && n > most {
            return Err(format!("maxdim can be at most {}, got {dim_max}", most - 1));
        }
        let dimensions = (dim_max + 1) as usize;
        Ok(Self {
            dist,
            n,
            dim_max,
            threshold,
            ratio,
            modulus,
            binomial_coeff: BinomialCoeffTable::new(n, dim_max + 2)?,
            do_cocycles,
            verbose: false,
            progress: None,
            progress_interval: Duration::ZERO,
            births_and_deaths_by_dim: vec![Vec::new(); dimensions],
            cocycles_by_dim: vec![Vec::new(); dimensions],
            filter_apparent: apparent::filter_apparent_requested(),
            by_links: true,
            stored_columns: 0,
        })
    }

    /// Dimension 0 from the edges, shortest first, `at(i)` being the i-th of
    /// `count`. Returns the ranks of the edges that joined two components, in
    /// order.
    fn compute_dim_0_pairs(
        &mut self,
        count: usize,
        at: impl Fn(usize) -> DiameterIndexT,
    ) -> Vec<usize> {
        let mut sets = UnionFind::new(self.n);
        for i in 0..self.n {
            sets.set_birth(i, self.dist.vertex_birth(i));
        }
        let bars = &mut self.births_and_deaths_by_dim[0];
        let mut tree = Vec::new();
        let mut parts = self.n;
        for i in 0..count {
            if parts == 1 {
                break; // everything is connected: the rest close loops
            }
            let e = at(i);
            let (a, b) = edge_ends(e.get_index());
            let (u, v) = (sets.find(a as IndexT), sets.find(b as IndexT));
            if u != v {
                let birth = sets.get_birth(u).max(sets.get_birth(v));
                let death = e.get_diameter();
                if death > birth {
                    bars.extend([birth, death]);
                }
                sets.link(u, v);
                parts -= 1;
                tree.push(i);
            }
        }
        // what is still apart lives forever
        for i in 0..self.n {
            if sets.find(i) == i {
                bars.extend([sets.get_birth(i), f32::INFINITY]);
            }
        }
        tree
    }

    fn assembler(&self) -> ColumnAssembler<'_, M> {
        ColumnAssembler::new(
            &self.dist,
            self.threshold,
            &self.binomial_coeff,
            self.modulus,
        )
    }

    fn reducer(&self, edges: &Edges, applies: Option<usize>) -> MatrixReducer<'_, M> {
        MatrixReducer::new(
            &self.dist,
            self.threshold,
            self.ratio,
            self.modulus,
            &self.binomial_coeff,
            edges.clone(),
            applies,
        )
    }

    /// The edges in the order of the filtration, and what one pass over them
    /// needs to know. What can be done on many threads, and before any pass
    /// (docs/adr/0022).
    fn prepare(&mut self) -> Sorted {
        // 8 bytes per edge where the points can be numbered with 16 bits
        let short: Edges = self
            .dist
            .short_edges_under_threshold(self.threshold)
            .map(Arc::new);
        let long = match short {
            Some(_) => Vec::new(),
            None => self.dist.edges_under_threshold(self.threshold),
        };
        let edges: &[ShortEdge] = short.as_deref().map_or(&[], |e| e);
        let count = edges.len().max(long.len());

        let pairs = (self.n as f64) * (self.n as f64 - 1.0) / 2.0;
        self.dist.set_rejected_share(if pairs > 0.0 {
            1.0 - count as f64 / pairs
        } else {
            0.0
        });

        // Both passes ask whether one pass can take the edges; it is looked at
        // once, here. Dimension 0 has no pass.
        let applies = if self.dim_max == 0 {
            None
        } else {
            short
                .as_deref()
                .and_then(|edges| applies(edges, self.n as usize, self.modulus))
        };
        Sorted {
            short,
            long,
            applies,
        }
    }

    #[cfg(test)]
    pub fn compute_barcodes(&mut self) {
        let sorted = self.prepare();
        self.compute(sorted);
    }

    /// Dimension 0 and the passes over the edges of a prepared matrix.
    fn compute(&mut self, sorted: Sorted) {
        let Sorted {
            short,
            long,
            applies,
        } = sorted;
        let edges: &[ShortEdge] = short.as_deref().map_or(&[], |e| e);
        let count = edges.len().max(long.len());
        let edge_at = |i: usize| -> DiameterIndexT {
            if short.is_some() {
                edges[i].into()
            } else {
                long[i]
            }
        };

        let tree = self.compute_dim_0_pairs(count, edge_at);
        if self.verbose {
            eprintln!(
                "asaph: {} points, {count} edges up to {}, {} parts",
                self.n,
                self.threshold,
                self.n as usize - tree.len()
            );
        }

        // Up to dimension 2 all is done in one pass over the edges where that
        // applies, without columns.
        let by_links = self.by_links && short.is_some();
        if by_links && matches!(self.dim_max, 1 | 2) {
            let mut bars = std::mem::take(&mut self.births_and_deaths_by_dim);
            let mut cocycles = std::mem::take(&mut self.cocycles_by_dim);
            let done = self.reducer(&short, applies).compute_by_links(
                self.dim_max,
                &mut bars,
                &mut cocycles,
                self.do_cocycles,
                self.progress.as_ref(),
                self.progress_interval,
            );
            self.births_and_deaths_by_dim = bars;
            self.cocycles_by_dim = cocycles;
            if self.verbose {
                let route = if done { "in one pass" } else { "by columns" };
                eprintln!("asaph: dimensions 1 to {} {route}", self.dim_max);
            }
            if done {
                return;
            }
        }

        // A ratio below 1 would turn pairs of length zero into reported bars,
        // so it keeps every column. Cocycles do not need that: a column that is
        // left out is one simplex, and the reduction adds that simplex with the
        // same coefficient, at the same step, as it would add the column.
        let filter_apparent =
            self.filter_apparent && self.ratio >= 1.0 && self.dim_max + 2 <= MAX_VERTICES as IndexT;

        let mut columns: Vec<DiameterIndexT> = Vec::new();
        let mut simplices: Vec<DiameterIndexT> = Vec::new();
        for dim in 1..=self.dim_max {
            // Only the last dimension is filtered: the assembly after an
            // earlier one looks for its pivots in the map.
            let last = dim == self.dim_max;
            let filter = filter_apparent && last;
            if dim == 1 {
                // where possible the apparent columns are not even listed
                let kept = if filter && short.is_some() {
                    self.assembler()
                        .loops_without_apparent_cofacet(edges, &tree)
                } else {
                    None
                };
                let filtered = kept.is_some();
                columns = kept.unwrap_or_else(|| {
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
                if filter && !filtered {
                    self.dist.fill_rows();
                    self.assembler()
                        .drop_apparent_birth_columns(&mut columns, dim, edges);
                }
            }
            self.stored_columns = columns.len();

            let mut pivots = FxHashMap::default();
            let mut bars = std::mem::take(&mut self.births_and_deaths_by_dim[dim as usize]);
            let mut cocycles = std::mem::take(&mut self.cocycles_by_dim[dim as usize]);
            // Dimension 1 is done in one pass over the edges where that applies,
            // unless `compute_by_links` has just given it up.
            let given_up = by_links && self.dim_max == 1;
            let in_one_pass = dim == 1
                && short.is_some()
                && !given_up
                && self.reducer(&short, applies).compute_pairs_in_one_pass(
                    &columns,
                    &mut pivots,
                    &mut bars,
                    &mut cocycles,
                    self.do_cocycles,
                    !last,
                    self.progress.as_ref(),
                );
            if !in_one_pass {
                // the column reduction reads the lengths by rows
                self.dist.fill_rows();
                self.reducer(&short, applies).compute_pairs(
                    &columns,
                    &mut pivots,
                    dim,
                    self.progress.as_ref(),
                    self.progress_interval,
                    &mut bars,
                    &mut cocycles,
                    self.do_cocycles,
                    filter,
                );
            }
            if self.verbose {
                let route = if in_one_pass { "one pass" } else { "columns" };
                eprintln!(
                    "asaph: dimension {dim} by {route}, {} columns, {} bars",
                    self.stored_columns,
                    bars.len() / 2
                );
            }
            self.births_and_deaths_by_dim[dim as usize] = bars;
            self.cocycles_by_dim[dim as usize] = cocycles;

            if !last {
                // free the old list before the new one is built
                columns = Vec::new();
                if dim == 1 {
                    // the first assembly starts from the edges, longest first
                    simplices = (0..count).rev().map(edge_at).collect();
                }
                self.dist.fill_rows();
                self.assembler().assemble_columns_to_reduce(
                    &mut simplices,
                    &mut columns,
                    &pivots,
                    dim + 1,
                    self.dim_max,
                    filter_apparent && dim + 1 == self.dim_max,
                );
            }
        }
    }

    /// The bars as pairs. The caller fills in the number of edges.
    pub fn into_results(self) -> RipsResults {
        let pairs = |bars: Vec<ValueT>| {
            bars.chunks_exact(2)
                .map(|b| PersistencePair {
                    birth: b[0],
                    death: b[1],
                })
                .collect()
        };
        let by_dim = self.births_and_deaths_by_dim.into_iter();
        RipsResults {
            births_and_deaths_by_dim: by_dim.map(pairs).collect(),
            flat_cocycles_by_dim: self.cocycles_by_dim,
            num_edges: 0,
        }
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
                        lengths.iter().filter(|&&d| d == 0.0).count(),
                    );
                    for threads in [1, 3] {
                        assert_eq!(
                            super::scan_lengths(&lengths, threshold, threads),
                            plain,
                            "n {n} kind {kind} {threshold} threads {threads}"
                        );
                    }
                }
            }
        }
    }

    /// A full matrix whose largest value stands for the missing pairs stays
    /// dense.
    #[test]
    fn dense_matrix_with_an_artificial_cap_stays_dense() {
        let t = 200.287_49_f32;
        let cap = 401.574_98_f32;
        assert!(!use_sparse_representation(t, cap, false));
    }

    #[test]
    fn matrix_with_missing_pairs_takes_the_sparse_path() {
        let t = 200.287_49_f32;
        let cap = 401.574_98_f32;
        assert!(use_sparse_representation(t, cap, true));
    }

    #[test]
    fn threshold_at_or_above_max_finite_stays_dense() {
        let t = 200.287_49_f32;
        assert!(!use_sparse_representation(t, t, true));
        assert!(!use_sparse_representation(t, t, false));
        assert!(!use_sparse_representation(500.0, t, true));
    }

    /// `threshold < max_finite` then holds for every finite threshold, so
    /// `is_finite` has to catch it. Only a guard: `scan_lengths` never returns
    /// infinity.
    #[test]
    fn infinite_max_finite_stays_dense() {
        assert!(!use_sparse_representation(200.0, f32::INFINITY, true));
    }
}

#[cfg(test)]
mod preparation_tests {
    use super::{DenseDistanceMatrix, Ripser};

    /// Dimension 0 has no pass over the edges: the groups of equal length are
    /// not looked at for it.
    #[test]
    fn dimension_0_does_not_look_at_the_groups_of_equal_length() {
        // five points on a line, one apart
        let lengths: Vec<f32> = (1..5)
            .flat_map(|u| (0..u).map(move |v| (u - v) as f32))
            .collect();
        let dist = DenseDistanceMatrix::from_lower_triangle(lengths).unwrap();
        let applies = |dim_max| {
            let mut ripser =
                Ripser::new(dist.clone(), dim_max, f32::INFINITY, 1.0, 2, false).unwrap();
            ripser.prepare().applies
        };
        assert!(applies(1).is_some());
        assert_eq!(applies(0), None);
    }
}
