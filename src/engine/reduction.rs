// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The column reduction: Ripser's, for what the one pass over the edges leaves.
//!
//! Columns are taken from the longest simplex to the shortest. A column whose
//! first cofacet of its own length belongs to nobody is done at once. The
//! columns of the last dimension that assembly left out are found again from
//! their death side (`PivotOwner::Apparent`). A column that takes many
//! additions is finished by the edge sweep.

use super::apparent::ApparentOracle;
use super::store::ColumnStore;
use super::sweep::{sweep_at, Column, Sweeper};
use super::Progress;
use crate::matrix::cofacets::MAX_VERTICES;
use crate::matrix::{Cofacets, DistanceMatrix};
use crate::switches::{forced, number, stats};
use crate::types::{
    CoboundaryHeap, CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, PivotVal, ShortEdge,
    ValueT,
};
use crate::utils::field::{mul_mod, multiplicative_inverse_vector};
use crate::utils::{edge_ends, BinomialCoeffTable};
use rustc_hash::FxHashMap;
use std::sync::Arc;
use std::time::{Duration, Instant};

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// Columns looked at ahead of the reduction at a time: enough to occupy the
/// threads, few enough that the answers take little room.
const LOOK_AHEAD: usize = 1 << 16;

/// From this many columns on, looking for apparent pairs ahead of the
/// reduction pays for itself (docs/adr/0006).
const LOOK_AHEAD_FROM: usize = 1 << 18;

fn looks_ahead(columns: usize) -> bool {
    forced("ASAPH_APPARENT").unwrap_or(columns >= LOOK_AHEAD_FROM)
}

/// What the pivot of a working column collides with.
#[derive(Clone, Copy)]
pub(crate) enum PivotOwner {
    /// An earlier column, from the pivot map.
    Stored(PivotVal),
    /// A column that assembly did not store: the birth side of the
    /// zero-apparent pair the pivot is the death side of. Carries its
    /// coefficient in the boundary of the pivot.
    Apparent(DiameterEntryT),
    /// Nobody: this is a persistence pair.
    Nobody,
}

pub struct MatrixReducer<'a, M> {
    pub dist: &'a M,
    pub n: IndexT,
    pub threshold: ValueT,
    /// Only bars with death > birth * ratio are reported. Every caller passes
    /// 1.0 (docs/adr/0012).
    pub ratio: f32,
    pub modulus: CoefficientT,
    pub binomial_coeff: &'a BinomialCoeffTable,
    pub multiplicative_inverse: Vec<CoefficientT>,
    /// Every edge of the filtration, shortest first, if the caller has it.
    pub sorted_edges: Option<Arc<Vec<ShortEdge>>>,
    /// Whether one pass can take the edges, and the sum over the edges of how
    /// many there are of the same length: what `one_pass::applies` gave the
    /// caller for `sorted_edges`.
    pub applies: Option<usize>,
}

impl<'a, M: DistanceMatrix> MatrixReducer<'a, M> {
    pub fn new(
        dist: &'a M,
        threshold: ValueT,
        ratio: f32,
        modulus: CoefficientT,
        binomial_coeff: &'a BinomialCoeffTable,
        sorted_edges: Option<Arc<Vec<ShortEdge>>>,
        applies: Option<usize>,
    ) -> Self {
        Self {
            dist,
            n: dist.size() as IndexT,
            threshold,
            ratio,
            modulus,
            binomial_coeff,
            multiplicative_inverse: multiplicative_inverse_vector(modulus),
            sorted_edges,
            applies,
        }
    }

    #[inline(always)]
    pub(crate) fn oracle(&self) -> ApparentOracle<'a, M> {
        ApparentOracle {
            dist: self.dist,
            n: self.n,
            threshold: self.threshold,
            binomial_coeff: self.binomial_coeff,
            modulus: self.modulus,
        }
    }

    #[inline(always)]
    pub(crate) fn cofacets(&self, simplex: DiameterEntryT, dim: IndexT) -> Cofacets<'a, M> {
        self.oracle().cofacets(simplex, dim)
    }

    /// Who owns `pivot` (a simplex of dimension `dim + 1`)? The map is asked
    /// first; only a miss pays for the geometric test.
    #[inline]
    pub(crate) fn pivot_owner(
        &self,
        pivot: DiameterEntryT,
        dim: IndexT,
        pivots: &FxHashMap<IndexT, PivotVal>,
        apparent_on_the_fly: bool,
    ) -> PivotOwner {
        if let Some(&stored) = pivots.get(&pivot.get_index()) {
            return PivotOwner::Stored(stored);
        }
        if apparent_on_the_fly {
            let facet = self.oracle().zero_apparent_facet(pivot, dim + 1);
            if facet.get_index() != -1 {
                return PivotOwner::Apparent(facet);
            }
        }
        PivotOwner::Nobody
    }

    /// The cofacet `entry` makes a zero-apparent pair with, or index -1. Unlike
    /// `ApparentOracle::zero_apparent_cofacet` this takes simplices of infinite
    /// diameter too, as the reduction of their column would.
    fn apparent_cofacet(&self, entry: DiameterEntryT, dim: IndexT) -> DiameterEntryT {
        let oracle = self.oracle();
        let cofacet = oracle.zero_pivot_cofacet(entry, dim);
        if cofacet.get_index() != -1
            && oracle.zero_pivot_facet(cofacet, dim + 1).get_index() == entry.get_index()
        {
            cofacet
        } else {
            DiameterEntryT::new(-1.0, -1, 0)
        }
    }

    /// The apparent cofacet of each of `columns`.
    fn apparent_cofacets(&self, columns: &[DiameterIndexT], dim: IndexT) -> Vec<DiameterEntryT> {
        let of = |c: &DiameterIndexT| {
            self.apparent_cofacet(DiameterEntryT::new(c.get_diameter(), c.get_index(), 1), dim)
        };
        #[cfg(feature = "parallel")]
        if columns.len() > 1
            && rayon::current_num_threads() > 1
            && forced("ASAPH_APPARENT_PAR").unwrap_or(true)
        {
            return columns.par_iter().map(of).collect();
        }
        columns.iter().map(of).collect()
    }

    /// Take the first simplex whose coefficients do not add up to zero, or
    /// index -1 when there is none left.
    #[inline(always)]
    fn pop_pivot(&self, column: &mut CoboundaryHeap) -> DiameterEntryT {
        // The plain calls leave out the test for a split, so they are only for
        // a heap that is not split. The result is the same.
        if column.is_plain() {
            self.pop_pivot_with(column, |c| c.pop_plain(), |c, e| c.push_plain(e))
        } else {
            self.pop_pivot_with(column, |c| c.pop(), |c, e| c.push(e))
        }
    }

    #[inline(always)]
    fn pop_pivot_with(
        &self,
        column: &mut CoboundaryHeap,
        pop: impl Fn(&mut CoboundaryHeap) -> Option<DiameterEntryT>,
        push: impl Fn(&mut CoboundaryHeap, DiameterEntryT),
    ) -> DiameterEntryT {
        let mut pivot = DiameterEntryT::new(-1.0, -1, 0);

        while let Some(entry) = pop(column) {
            if pivot.get_coefficient() == 0 {
                pivot = entry;
            } else if entry.get_index() != pivot.get_index() {
                push(column, entry);
                return pivot;
            } else {
                // Both are in [0, p), so one subtraction takes the place of a
                // division.
                let m = self.modulus as i32;
                let s = pivot.get_coefficient() as i32 + entry.get_coefficient() as i32;
                pivot.set_coefficient((if s >= m { s - m } else { s }) as CoefficientT);
            }
        }

        if pivot.get_coefficient() == 0 {
            DiameterEntryT::new(-1.0, -1, 0)
        } else {
            pivot
        }
    }

    /// Like `pop_pivot`, but the simplex stays in the queue, as one entry.
    #[inline(always)]
    fn get_pivot(&self, column: &mut CoboundaryHeap) -> DiameterEntryT {
        let result = self.pop_pivot(column);
        if result.get_index() != -1 {
            if column.is_plain() {
                column.push_plain(result);
            } else {
                column.push(result);
            }
        }
        result
    }

    /// The pivot of the coboundary of one simplex, and who owns it already,
    /// from one walk over the cofacets and without a queue: they are all
    /// different, so nothing cancels and the pivot is the first of them in the
    /// order of the queue. Returns as soon as that is a cofacet nobody owns
    /// (an emergent pair); index -1 if there is no cofacet.
    ///
    /// `cofacets` receives what was walked over, for the queue of a column
    /// that has to be reduced after all.
    fn scan_coboundary_pivot(
        &self,
        simplex: DiameterEntryT,
        dim: IndexT,
        pivots: &FxHashMap<IndexT, PivotVal>,
        apparent_on_the_fly: bool,
        cofacets: &mut Vec<DiameterEntryT>,
    ) -> (DiameterEntryT, PivotOwner) {
        let mut may_be_emergent = true;
        let mut pivot = DiameterEntryT::new(-1.0, -1, 0);
        let mut first_owner = None;
        let mut emergent = None;
        cofacets.clear();

        let mut enumerator = self.cofacets(simplex, dim);
        enumerator.for_each_under(self.threshold, |cofacet, _| {
            if may_be_emergent && simplex.get_diameter() == cofacet.get_diameter() {
                let owner = self.pivot_owner(cofacet, dim, pivots, apparent_on_the_fly);
                if let PivotOwner::Nobody = owner {
                    emergent = Some(cofacet);
                    return false;
                }
                may_be_emergent = false;
                // No other cofacet beats this one: the diameter cannot be
                // smaller, and later ones have a smaller index.
                first_owner = Some(owner);
            }
            cofacets.push(cofacet);
            // the negative diameter of the placeholder has no place in the order
            if pivot.get_index() == -1 || cofacet > pivot {
                pivot = cofacet;
            }
            true
        });
        if let Some(cofacet) = emergent {
            return (cofacet, PivotOwner::Nobody);
        }
        let owner = match first_owner {
            Some(owner) => owner,
            None if pivot.get_index() == -1 => PivotOwner::Nobody,
            None => self.pivot_owner(pivot, dim, pivots, apparent_on_the_fly),
        };
        (pivot, owner)
    }

    /// Add `simplex` to the column and its cofacets to the queue.
    fn add_simplex_coboundary(
        &self,
        simplex: DiameterEntryT,
        dim: IndexT,
        working_reduction_column: &mut CoboundaryHeap,
        working_coboundary: &mut CoboundaryHeap,
    ) {
        working_reduction_column.push(simplex);
        let mut cofacets = self.cofacets(simplex, dim);

        if working_coboundary.is_plain() {
            // one size test after the loop instead of one per cofacet
            cofacets.for_each_under(self.threshold, |cofacet, _| {
                working_coboundary.push_plain(cofacet);
                true
            });
            working_coboundary.after_plain_pushes();
        } else if let Some(key) = working_coboundary.table_key(
            simplex.get_diameter(),
            cofacets.simplex_vertices(),
            |i, j| self.dist.get(i, j),
            self.n as usize,
            self.modulus,
        ) {
            // This simplex contains the edge the diameter table is bound to:
            // its cofacets of the simplex's own diameter go into the table
            // under the vertex they add, the others through `push`.
            let own = simplex.get_diameter().to_bits();
            cofacets.for_each_under(self.threshold, |cofacet, new_vertex| {
                if cofacet.get_diameter().to_bits() == own {
                    working_coboundary
                        .table_add(key.of(new_vertex as usize), cofacet.get_coefficient());
                } else {
                    working_coboundary.push(cofacet);
                }
                true
            });
        } else {
            cofacets.for_each_under(self.threshold, |cofacet, _| {
                working_coboundary.push(cofacet);
                true
            });
        }
    }

    /// Add `factor` times the reduced column `position`: its own simplex,
    /// which is not stored, and what is.
    #[allow(clippy::too_many_arguments)]
    fn add_stored_column(
        &self,
        store: &ColumnStore,
        columns: &[DiameterIndexT],
        position: usize,
        factor: CoefficientT,
        dim: IndexT,
        working_reduction_column: &mut CoboundaryHeap,
        working_coboundary: &mut CoboundaryHeap,
    ) {
        let own = columns[position];
        self.add_simplex_coboundary(
            DiameterEntryT::new(own.get_diameter(), own.get_index(), factor),
            dim,
            working_reduction_column,
            working_coboundary,
        );
        let (diameters, indices, coefficients) = store.subrange(position);
        for i in 0..diameters.len() {
            let coefficient = mul_mod(coefficients[i], factor, self.modulus);
            self.add_simplex_coboundary(
                DiameterEntryT::new(diameters[i], indices[i], coefficient),
                dim,
                working_reduction_column,
                working_coboundary,
            );
        }
    }

    /// The simplices of a column, first to last, each as its vertices and its
    /// coefficient. An edge has its larger vertex first, any other simplex its
    /// smallest.
    fn cocycle(&self, column: &CoboundaryHeap, dim: IndexT) -> Vec<i32> {
        let mut column = column.clone();
        let mut flat = Vec::new();
        let mut vertices = [0 as IndexT; MAX_VERTICES];
        loop {
            let simplex = self.pop_pivot(&mut column);
            if simplex.get_index() == -1 {
                return flat;
            }
            if dim == 1 {
                let (u, v) = edge_ends(simplex.get_index());
                flat.extend([u as i32, v as i32]);
            } else {
                let index = simplex.get_index();
                let count = self
                    .binomial_coeff
                    .fill_vertices(index, dim, self.n, &mut vertices);
                flat.extend(vertices[..count].iter().rev().map(|&v| v as i32));
            }
            flat.push(simplex.get_coefficient() as i32);
        }
    }

    /// Reduce `columns`, longest first, of dimension `dim`.
    ///
    /// `pivots` receives, for every pivot, the column it belongs to and its
    /// coefficient there. With `apparent_on_the_fly` assembly has dropped the
    /// birth side of every zero-apparent pair, so a pivot the map does not know
    /// is tested for being the death side of one; the map is then not complete.
    #[allow(clippy::too_many_arguments)]
    pub fn compute_pairs(
        &self,
        columns: &[DiameterIndexT],
        pivots: &mut FxHashMap<IndexT, PivotVal>,
        dim: IndexT,
        progress: Option<&Progress>,
        progress_interval: Duration,
        births_and_deaths: &mut Vec<ValueT>,
        cocycles: &mut Vec<Vec<i32>>,
        do_cocycles: bool,
        apparent_on_the_fly: bool,
    ) {
        let total = columns.len();
        let progress = progress.filter(|_| total > 0);
        let started = Instant::now();
        let what = format!("Computing H{dim} pairs");
        if let Some(tell) = progress {
            tell(0, total, &what);
        }
        let mut told = started;

        // Bounded: most columns store nothing.
        let mut store = ColumnStore::with_capacity(total.saturating_mul(10).min(1 << 20));
        let working_size = total.min(1000);
        let mut working_reduction_column = CoboundaryHeap::with_capacity(working_size);
        let mut working_coboundary = CoboundaryHeap::with_capacity(working_size);
        let mut cofacets: Vec<DiameterEntryT> = Vec::with_capacity(working_size);
        pivots.reserve(total);

        let look_ahead = !apparent_on_the_fly
            && !do_cocycles
            && dim + 2 <= MAX_VERTICES as IndexT
            && looks_ahead(total);
        let chunk = number("ASAPH_APPARENT_CHUNK").filter(|&c| c > 0);
        let chunk = chunk.unwrap_or(LOOK_AHEAD);
        let mut ahead: Vec<DiameterEntryT> = Vec::new();

        let sweep_at = sweep_at();
        // made for the first column that needs it; Some(None) where the sweep
        // does not apply
        let mut sweeper: Option<Option<Sweeper>> = None;
        let (mut all_rounds, mut swept_rounds) = (0u64, 0u64);

        for (position, column) in columns.iter().enumerate() {
            if let Some(tell) = progress {
                if position % 10 == 0 && told.elapsed() >= progress_interval {
                    tell(position, total, &what);
                    told = Instant::now();
                }
            }
            store.begin_column(position);
            let diameter = column.get_diameter();

            if look_ahead {
                // Apparent pairs do not depend on the pivots found so far, so
                // all threads look for them, a chunk of columns at a time.
                if position % chunk == 0 {
                    let to = total.min(position + chunk);
                    ahead = self.apparent_cofacets(&columns[position..to], dim);
                }
                let cofacet = ahead[position % chunk];
                if cofacet.get_index() != -1 {
                    let death = cofacet.get_diameter();
                    if death > diameter * self.ratio {
                        births_and_deaths.extend([diameter, death]);
                    }
                    let own = PivotVal::new(position, cofacet.get_coefficient());
                    pivots.insert(cofacet.get_index(), own);
                    continue;
                }
            }

            working_reduction_column.clear();
            working_coboundary.clear();
            // give back what an unusually long column took
            if working_reduction_column.capacity() > working_size * 16 {
                working_reduction_column.shrink_to_fit();
            }
            if working_coboundary.capacity() > working_size * 16 {
                working_coboundary.shrink_to_fit();
            }

            let simplex = DiameterEntryT::new(diameter, column.get_index(), 1);
            working_reduction_column.push(simplex);
            let (mut pivot, mut owner) = self.scan_coboundary_pivot(
                simplex,
                dim,
                pivots,
                apparent_on_the_fly,
                &mut cofacets,
            );
            if !matches!(owner, PivotOwner::Nobody) {
                // the queue was just cleared, so it is a plain one
                for &cofacet in &cofacets {
                    working_coboundary.push_plain(cofacet);
                }
                working_coboundary.after_plain_pushes();
                pivot = self.get_pivot(&mut working_coboundary);
            }

            let mut rounds = 0u64;
            loop {
                // A long column goes to the edge sweep. That reads the terms
                // with `plain_entries`, so the column's own heap must not have
                // been split.
                if rounds == sweep_at
                    && pivot.get_index() != -1
                    && !matches!(owner, PivotOwner::Nobody)
                    && (dim == 1 || dim == 2)
                    && working_reduction_column.is_plain()
                {
                    let sweeper = sweeper.get_or_insert_with(|| {
                        Sweeper::new(
                            self.dist.rows(),
                            self.n as usize,
                            self.threshold,
                            self.modulus,
                            self.sorted_edges.clone(),
                        )
                    });
                    if let Some(sweeper) = sweeper {
                        working_coboundary.clear();
                        let mut column = Column {
                            dim,
                            pivots: &*pivots,
                            apparent: apparent_on_the_fly,
                            store: &store,
                            columns,
                            reduction: &mut working_reduction_column,
                            rounds: 0,
                        };
                        pivot = self.sweep_column(sweeper, &mut column, pivot);
                        rounds += column.rounds;
                        swept_rounds += column.rounds;
                        owner = PivotOwner::Nobody;
                    }
                }
                if pivot.get_index() == -1 {
                    births_and_deaths.extend([diameter, f32::INFINITY]);
                    if do_cocycles {
                        cocycles.push(self.cocycle(&working_reduction_column, dim));
                    }
                    break;
                }
                match owner {
                    PivotOwner::Nobody => {
                        let death = pivot.get_diameter();
                        if death > diameter * self.ratio {
                            births_and_deaths.extend([diameter, death]);
                            if do_cocycles {
                                cocycles.push(self.cocycle(&working_reduction_column, dim));
                            }
                        }
                        let own = PivotVal::new(position, pivot.get_coefficient());
                        pivots.insert(pivot.get_index(), own);

                        // the column's own simplex comes first and is not stored
                        self.pop_pivot(&mut working_reduction_column);
                        loop {
                            let e = self.pop_pivot(&mut working_reduction_column);
                            if e.get_index() == -1 {
                                break;
                            }
                            store.push_back(e.get_diameter(), e.get_index(), e.get_coefficient());
                        }
                        break;
                    }
                    PivotOwner::Apparent(mut facet) => {
                        // A column of one simplex that was never stored. `facet`
                        // carries the pivot's coefficient times the sign of the
                        // boundary, so its negative cancels the pivot.
                        facet.set_coefficient(self.modulus - facet.get_coefficient());
                        working_coboundary.note_pivot(pivot.get_diameter());
                        self.add_simplex_coboundary(
                            facet,
                            dim,
                            &mut working_reduction_column,
                            &mut working_coboundary,
                        );
                    }
                    PivotOwner::Stored(stored) => {
                        let inverse = self.multiplicative_inverse[stored.coeff() as usize];
                        let quotient = mul_mod(pivot.get_coefficient(), inverse, self.modulus);
                        working_coboundary.note_pivot(pivot.get_diameter());
                        self.add_stored_column(
                            &store,
                            columns,
                            stored.pos(),
                            self.modulus - quotient,
                            dim,
                            &mut working_reduction_column,
                            &mut working_coboundary,
                        );
                    }
                }
                rounds += 1;
                pivot = self.get_pivot(&mut working_coboundary);
                if pivot.get_index() != -1 {
                    owner = self.pivot_owner(pivot, dim, pivots, apparent_on_the_fly);
                }
            }
            all_rounds += rounds;
        }

        if stats() {
            let swept = sweeper.flatten().map_or((0, 0, 0, 0), |s| {
                (
                    s.columns,
                    s.edges_walked,
                    s.classes_by_edges,
                    s.classes_by_column,
                )
            });
            eprintln!(
                "COLUMNSTATS dim={dim} s={:.3} columns={total} pivots={} rounds={all_rounds} \
                 swept_columns={} swept_edges={} swept_rounds={swept_rounds} by_edges={} \
                 by_column={}",
                started.elapsed().as_secs_f64(),
                pivots.len(),
                swept.0,
                swept.1,
                swept.2,
                swept.3
            );
        }
        if let Some(tell) = progress {
            tell(total, total, &format!("Completed H{dim} computation"));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn looking_ahead_starts_at_the_column_threshold() {
        if std::env::var_os("ASAPH_APPARENT").is_none() {
            assert!(!looks_ahead(0));
            assert!(!looks_ahead(LOOK_AHEAD_FROM - 1));
            assert!(looks_ahead(LOOK_AHEAD_FROM));
        }
    }
}
