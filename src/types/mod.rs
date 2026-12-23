// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The words the engine works with.

pub mod coboundary_heap;
pub mod edge;
pub mod primitives;
pub mod results;

pub use coboundary_heap::CoboundaryHeap;
pub use edge::ShortEdge;
pub use primitives::{
    CoefficientT, DiameterEntryT, DiameterIndexT, EntryT, IndexDiameterT, IndexT, PivotVal, ValueT,
};
pub use results::{PersistencePair, RipsResults};
