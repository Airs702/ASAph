use crate::ripser::types::{DiameterEntryT, DiameterIndexT, IndexT, ShortEdge, ValueT};
use crate::ripser::utils::BinomialCoeffTable;

// Trait for basic matrix access
pub trait IndexableMatrix {
    fn size(&self) -> usize;
    fn get(&self, i: usize, j: usize) -> f32;
}

// Trait for distance matrices
pub trait DistanceMatrix: Sync {
    fn size(&self) -> usize;
    fn get(&self, i: usize, j: usize) -> f32;

    /// The whole matrix row by row, `rows()[i * size + j] == get(i, j)`, when
    /// the type keeps such a copy; empty otherwise. The cofacet enumerator
    /// reads one contiguous row per simplex vertex from it.
    fn rows(&self) -> &[f32] {
        &[]
    }

    /// Build the copy `rows` returns, if the type can keep one.
    fn fill_rows(&mut self) {}
}

// Trait for vertex birth times
pub trait VertexBirth {
    fn vertex_birth(&self, i: IndexT) -> ValueT;
}

// Trait for edge enumeration
pub trait EdgeProvider {
    fn edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        binom: &BinomialCoeffTable,
    ) -> Vec<DiameterIndexT>;

    /// The same list in 8 bytes per edge; None above `ShortEdge::MAX_POINTS`.
    fn short_edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        binom: &BinomialCoeffTable,
    ) -> Option<Vec<ShortEdge>> {
        (n <= ShortEdge::MAX_POINTS).then(|| {
            self.edges_under_threshold(threshold, n, binom)
                .iter()
                .map(|e| {
                    let index = e.get_index() as usize;
                    let u = (1.0 + (1.0 + 8.0 * index as f64).sqrt()) as usize / 2;
                    ShortEdge::new(e.get_diameter(), u, index - u * (u - 1) / 2)
                })
                .collect()
        })
    }
}

// Trait for cofacet enumeration strategies
pub trait CofacetEnumerator {
    fn has_next(&self, all_cofacets: bool) -> bool;
    fn next(&mut self) -> DiameterEntryT;
    /// The simplex's vertices, largest first. Empty when the enumerator
    /// cannot name the vertex of the cofacet it last returned.
    fn simplex_vertices(&self) -> &[IndexT] {
        &[]
    }
    /// The vertex that `next` last added to the simplex. Only meaningful
    /// when `simplex_vertices` is not empty.
    fn last_vertex(&self) -> IndexT {
        -1
    }
    /// Calls `f(cofacet, new_vertex)` for every remaining cofacet whose
    /// diameter is <= `threshold`, in the order `next` yields them, until `f`
    /// returns false. `threshold` is the one the enumerator was made with.
    /// The enumerator is not to be used afterwards.
    ///
    /// This is the loop every caller in the reduction wrote out by hand; as a
    /// method, an enumerator can test many candidates at once before it
    /// builds the entry of any (see the dense enumerator).
    #[inline(always)]
    fn for_each_under<F>(&mut self, threshold: ValueT, mut f: F)
    where
        Self: Sized,
        F: FnMut(DiameterEntryT, IndexT) -> bool,
    {
        while self.has_next(true) {
            let cofacet = self.next();
            if cofacet.get_diameter() <= threshold && !f(cofacet, self.last_vertex()) {
                return;
            }
        }
    }
}

// Trait for distance matrices that can provide cofacet enumerators
pub trait HasCofacets: DistanceMatrix {
    // Concrete enumerator type, enabling static dispatch on the hot reduction
    // path (no per-column heap allocation / vtable indirection).
    type Enumerator<'a>: CofacetEnumerator + 'a
    where
        Self: 'a;

    /// The threshold is the diameter above which EVERY caller of this
    /// enumerator rejects a cofacet. It is passed in so the enumerator can
    /// stop reading distances once the cofacet is already known to be
    /// rejected -- see `SimplexCoboundaryEnumerator::next`.
    fn cofacet_enumerator<'a>(
        &'a self,
        simplex: DiameterEntryT,
        dim: IndexT,
        n: IndexT,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: crate::ripser::types::CoefficientT,
        threshold: crate::ripser::types::ValueT,
    ) -> Self::Enumerator<'a>;

    // Boxed variant for dynamic callers (parallel assembly). Defaults to boxing
    // the concrete enumerator so implementors only write the logic once.
    fn make_enumerator<'a>(
        &'a self,
        simplex: DiameterEntryT,
        dim: IndexT,
        n: IndexT,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: crate::ripser::types::CoefficientT,
        threshold: crate::ripser::types::ValueT,
    ) -> Box<dyn CofacetEnumerator + 'a>
    where
        Self: Sized,
    {
        Box::new(self.cofacet_enumerator(simplex, dim, n, binomial_coeff, modulus, threshold))
    }
}

// Blanket implementations for references to make trait bounds work with borrowed values
impl<T: DistanceMatrix> DistanceMatrix for &T {
    fn size(&self) -> usize {
        (*self).size()
    }

    fn get(&self, i: usize, j: usize) -> f32 {
        (*self).get(i, j)
    }

    fn rows(&self) -> &[f32] {
        (*self).rows()
    }
}

impl<T: VertexBirth> VertexBirth for &T {
    fn vertex_birth(&self, i: IndexT) -> ValueT {
        (*self).vertex_birth(i)
    }
}

impl<T: EdgeProvider> EdgeProvider for &T {
    fn edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        binom: &BinomialCoeffTable,
    ) -> Vec<DiameterIndexT> {
        (*self).edges_under_threshold(threshold, n, binom)
    }

    fn short_edges_under_threshold(
        &self,
        threshold: ValueT,
        n: IndexT,
        binom: &BinomialCoeffTable,
    ) -> Option<Vec<ShortEdge>> {
        (*self).short_edges_under_threshold(threshold, n, binom)
    }
}

impl<T: HasCofacets> HasCofacets for &T {
    type Enumerator<'a>
        = T::Enumerator<'a>
    where
        Self: 'a;

    fn cofacet_enumerator<'a>(
        &'a self,
        simplex: DiameterEntryT,
        dim: IndexT,
        n: IndexT,
        binomial_coeff: &'a BinomialCoeffTable,
        modulus: crate::ripser::types::CoefficientT,
        threshold: crate::ripser::types::ValueT,
    ) -> T::Enumerator<'a> {
        (**self).cofacet_enumerator(simplex, dim, n, binomial_coeff, modulus, threshold)
    }
}
