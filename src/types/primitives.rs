// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.
use crate::types::ShortEdge;

// The names are those of Ripser.
pub type ValueT = f32;
pub type IndexT = i64;
pub type CoefficientT = i16;

/// Low bits of a packed entry that hold the coefficient. The constant of the
/// same name in utils/binomial.rs, by which indices too large for the other
/// bits are refused, must be equal.
const NUM_COEFFICIENT_BITS: u32 = 8;
const COEFFICIENT_MASK: i64 = (1 << NUM_COEFFICIENT_BITS) - 1;

/// The index and the coefficient of a simplex in one word, the coefficient in
/// the low 8 bits, as in Ripser. Coefficients are in 0..modulus and the
/// modulus is below 2^8, so they fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct EntryT {
    data: i64,
}

impl EntryT {
    #[inline(always)]
    pub fn new(index: IndexT, coefficient: CoefficientT) -> Self {
        Self {
            data: (index << NUM_COEFFICIENT_BITS) | ((coefficient as i64) & COEFFICIENT_MASK),
        }
    }

    #[inline(always)]
    pub fn get_index(&self) -> IndexT {
        // Arithmetic shift preserves the sign of the -1 sentinel index.
        self.data >> NUM_COEFFICIENT_BITS
    }

    #[inline(always)]
    pub fn get_coefficient(&self) -> CoefficientT {
        (self.data & COEFFICIENT_MASK) as CoefficientT
    }

    #[inline(always)]
    pub fn set_coefficient(&mut self, coefficient: CoefficientT) {
        self.data = (self.data & !COEFFICIENT_MASK) | ((coefficient as i64) & COEFFICIENT_MASK);
    }
}

/// A simplex with its diameter and its coefficient; index -1 means none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiameterEntryT {
    pub diameter: ValueT,
    pub entry: EntryT,
}

impl DiameterEntryT {
    pub fn new(diameter: ValueT, index: IndexT, coefficient: CoefficientT) -> Self {
        Self {
            diameter,
            entry: EntryT::new(index, coefficient),
        }
    }

    pub fn get_diameter(&self) -> ValueT {
        self.diameter
    }

    pub fn get_index(&self) -> IndexT {
        self.entry.get_index()
    }

    pub fn get_coefficient(&self) -> CoefficientT {
        self.entry.get_coefficient()
    }

    pub fn set_coefficient(&mut self, coefficient: CoefficientT) {
        self.entry.set_coefficient(coefficient);
    }
}

impl Eq for DiameterEntryT {}

/// The greatest is the first in the order of the reduction: the smallest
/// diameter, and among equal ones the largest index.
impl Ord for DiameterEntryT {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        // Every reader makes sure that a diameter is neither negative nor -0.0,
        // so its bits order it (docs/adr/0009).
        other
            .diameter
            .to_bits()
            .cmp(&self.diameter.to_bits())
            .then_with(|| self.get_index().cmp(&other.get_index()))
    }
}

impl PartialOrd for DiameterEntryT {
    #[inline(always)]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// A simplex with its diameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiameterIndexT {
    pub diameter: ValueT,
    pub index: IndexT,
}

impl DiameterIndexT {
    pub fn new(diameter: ValueT, index: IndexT) -> Self {
        Self { diameter, index }
    }

    pub fn get_diameter(&self) -> ValueT {
        self.diameter
    }

    pub fn get_index(&self) -> IndexT {
        self.index
    }
}

impl From<ShortEdge> for DiameterIndexT {
    fn from(e: ShortEdge) -> Self {
        Self::new(e.get_diameter(), e.get_index())
    }
}

/// The longest first, and among equal lengths the smallest index: the order in
/// which columns are reduced.
impl Ord for DiameterIndexT {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other
            .diameter
            .total_cmp(&self.diameter)
            .then_with(|| self.index.cmp(&other.index))
    }
}

impl PartialOrd for DiameterIndexT {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Eq for DiameterIndexT {}

/// A neighbour of a point, and how far it is.
#[derive(Debug, Clone, Copy)]
pub struct IndexDiameterT {
    pub index: IndexT,
    pub diameter: ValueT,
}

impl IndexDiameterT {
    pub fn new(index: IndexT, diameter: ValueT) -> Self {
        Self { index, diameter }
    }
}

/// What the pivot map knows about a pivot: the column that has it, and its
/// coefficient there. In one word, because the map can hold an entry for every
/// column.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PivotVal {
    /// `pos << 16 | (coeff as u16)`.
    packed: u64,
}

impl PivotVal {
    /// The low 16 bits hold the coefficient, the 48 above them the position.
    const COEFF_BITS: u32 = 16;
    /// Largest position that survives the shift.
    const MAX_POS: usize = (1usize << (64 - Self::COEFF_BITS)) - 1;

    #[inline]
    pub fn new(pos: usize, coeff: CoefficientT) -> Self {
        debug_assert!(
            pos <= Self::MAX_POS,
            "pivot column position {pos} exceeds the 48-bit field"
        );
        Self {
            packed: ((pos as u64) << Self::COEFF_BITS) | (coeff as u16 as u64),
        }
    }

    #[inline]
    pub fn pos(&self) -> usize {
        (self.packed >> Self::COEFF_BITS) as usize
    }

    #[inline]
    pub fn coeff(&self) -> CoefficientT {
        self.packed as u16 as CoefficientT
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_words_give_their_parts_back() {
        assert_eq!(std::mem::size_of::<DiameterEntryT>(), 16);
        for index in [-1, 0, 1, 255, 256, 1_000_003, (1 << 55) - 1] {
            for coefficient in [0, 1, 47, 250] {
                let mut e = DiameterEntryT::new(1.5, index, coefficient);
                assert_eq!((e.get_index(), e.get_coefficient()), (index, coefficient));
                e.set_coefficient(3);
                assert_eq!((e.get_index(), e.get_coefficient()), (index, 3));
            }
        }
        for position in [0, 1, (1 << 48) - 1] {
            for coefficient in [1, 47, 250] {
                let p = PivotVal::new(position, coefficient);
                assert_eq!((p.pos(), p.coeff()), (position, coefficient));
            }
        }
    }

    #[test]
    fn orders_are_those_of_the_reduction() {
        let entry = |d, i| DiameterEntryT::new(d, i, 1);
        assert!(entry(1.0, 5) > entry(2.0, 9), "the shorter one comes first");
        assert!(entry(1.0, 9) > entry(1.0, 5), "then the larger index");
        let column = DiameterIndexT::new;
        assert!(
            column(2.0, 9) < column(1.0, 5),
            "the longest column comes first"
        );
        assert!(column(1.0, 5) < column(1.0, 9), "then the smaller index");
    }
}
