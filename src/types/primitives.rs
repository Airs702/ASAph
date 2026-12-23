// Core types matching C++ implementation
pub type ValueT = f32;
pub type IndexT = i64;
pub type CoefficientT = i16;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatrixLayout {
    LowerTriangular,
    UpperTriangular,
}

// Number of low bits reserved for the coefficient when packing (index,
// coefficient) into a single word. Must match binomial.rs's overflow bound.
const NUM_COEFFICIENT_BITS: u32 = 8;
const COEFFICIENT_MASK: i64 = (1 << NUM_COEFFICIENT_BITS) - 1;

// Entry type for homology computation.
//
// Index and coefficient are packed into a single 64-bit word (index in the high
// bits, coefficient in the low 8 bits) to match ripser's compact representation.
// This halves the footprint of DiameterEntryT (24 -> 16 bytes) and, since the
// reduction working columns are binary heaps of these entries, materially cuts
// the memory traffic of the reduction hot loop. Coefficients are always
// normalised into [0, modulus) with modulus < 2^8, so they fit the low bits.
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

// Diameter-entry pair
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

// Ordering for priority queue (greater diameter or smaller index)
impl Ord for DiameterEntryT {
    #[inline(always)]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        // For BinaryHeap (max-heap) to behave like C++ min-heap:
        // - smaller diameter should be considered "greater"
        // - on tie, larger index should be considered "greater"
        // Diameters here are finite, non-negative distances, so their IEEE-754
        // bit patterns compare as unsigned integers in the same order as the
        // floats. This is a single integer compare vs. total_cmp's bit-twiddling
        // and is called on every heap sift, so it matters for the hot loop.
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

    /// Direct `<=`, the test `BinaryHeap::sift_up` actually performs.
    ///
    /// The default `PartialOrd::le` goes through `partial_cmp`, which here
    /// wraps the three-way `cmp` in an `Option` and then matches on it. That
    /// comparison runs on EVERY sift of EVERY push -- 45,156,214 pushes at
    /// dim 1 and 78,969,010 at dim 2 on the ASA matrix -- so the `Option`
    /// round trip is worth removing. The two branches below are the same
    /// order `cmp` implements, written out:
    ///
    ///   * different diameters: `cmp` compares `other` against `self`, so
    ///     `self <= other` exactly when `other.diameter < self.diameter`
    ///     (smaller diameter is the "greater" one, which is what makes the
    ///     max-heap behave like the C++ min-heap).
    ///   * equal diameters: `cmp` compares `self.index` against
    ///     `other.index`, so `self <= other` exactly when
    ///     `self.index <= other.index`.
    #[inline(always)]
    fn le(&self, other: &Self) -> bool {
        let a = self.diameter.to_bits();
        let b = other.diameter.to_bits();
        if a != b {
            b < a
        } else {
            self.get_index() <= other.get_index()
        }
    }
}

// Working column type for matrix reduction.
//
// The default is the hand-rolled `CoboundaryHeap`, whose `pop` does the
// CLASSIC top-down sift-down and stops as soon as the element fits -- the
// same algorithm `std::priority_queue::pop` (what ripser++ uses) implements.
//
// `std::collections::BinaryHeap`, which this replaces, pops with
// `sift_down_to_bottom`: it moves the hole all the way to the BOTTOM of the
// tree and then sifts the element back up. Fewer comparisons, but it ALWAYS
// touches the bottom of the tree -- and the reduction's coboundary heap
// reaches 9-11 million entries (148-185 MB), so the bottom of the tree is a
// cold cache line on every one of the 23 levels.
//
// MEASURED on the ASA matrix (2026-10-20, three interleaved reps, the
// barcode byte-for-byte identical in every run):
//
//     inf input    11.791 s -> 11.024 s   (-6.5%)
//     capped input 11.806 s -> 10.988 s   (-6.9%)
//
// UNVERIFIED IN THE CURRENT DELIVERY: that measurement has no table behind
// it. See the same note in Cargo.toml, and the re-measurement in
// `benchmarks/ripser/harness/unified_ablation.py`.
//
// The `binary-heap` feature restores `std::collections::BinaryHeap` (it is the
// opt-OUT now). The two heaps are verified to yield the SAME pop order by
// `coboundary_heap::pop_order_matches_binary_heap`.
#[cfg(not(feature = "binary-heap"))]
pub type WorkingT = crate::ripser::types::coboundary_heap::CoboundaryHeap;
#[cfg(feature = "binary-heap")]
pub type WorkingT = std::collections::BinaryHeap<DiameterEntryT>;

// Diameter-index pair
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

/// An edge u > v of a filtration on at most `MAX_POINTS` points, in 8 bytes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShortEdge {
    diameter: ValueT,
    u: u16,
    v: u16,
}

impl ShortEdge {
    pub const MAX_POINTS: IndexT = 1 << 16;

    #[inline(always)]
    pub fn new(diameter: ValueT, u: usize, v: usize) -> Self {
        debug_assert!(v < u && (u as IndexT) < Self::MAX_POINTS);
        Self {
            diameter,
            u: u as u16,
            v: v as u16,
        }
    }

    #[inline(always)]
    pub fn get_diameter(&self) -> ValueT {
        self.diameter
    }

    #[inline(always)]
    pub fn ends(&self) -> (usize, usize) {
        (self.u as usize, self.v as usize)
    }

    #[inline(always)]
    pub fn get_index(&self) -> IndexT {
        let u = self.u as IndexT;
        u * (u - 1) / 2 + self.v as IndexT
    }

    /// A number that orders lengths as `total_cmp` does.
    #[inline(always)]
    fn rank(diameter: ValueT) -> i32 {
        let bits = diameter.to_bits() as i32;
        bits ^ ((bits >> 31) as u32 >> 1) as i32
    }

    /// Orders by `total_cmp` of the diameters, then by falling index.
    #[inline(always)]
    fn key(&self) -> u64 {
        let length = Self::rank(self.diameter) as u32 ^ 1 << 31;
        let ends = (self.u as u32) << 16 | self.v as u32;
        (length as u64) << 32 | !ends as u64
    }

    /// Shortest first, ties by falling index: the order of the filtration.
    pub fn sort(edges: &mut [Self]) {
        edges.sort_unstable_by_key(Self::key);
    }

    /// How many lengths are up to the threshold, and the least and the largest
    /// rank among them.
    fn kept(lengths: &[ValueT], threshold: ValueT) -> (usize, i32, i32) {
        let (mut count, mut low, mut high) = (0, i32::MAX, i32::MIN);
        for block in lengths.chunks(4096) {
            // 32 bits for everything, so that it goes in wide registers
            let mut here = 0u32;
            for &d in block {
                let keep = d <= threshold;
                let k = Self::rank(d);
                here += keep as u32;
                low = low.min(if keep { k } else { i32::MAX });
                high = high.max(if keep { k } else { i32::MIN });
            }
            count += here as usize;
        }
        (count, low, high)
    }

    /// The edges up to the threshold, sorted, from the lengths of (1, 0),
    /// (2, 0), (2, 1), ... They go into pieces by the leading bits of their
    /// length, longest index first, and every piece is sorted by the other bits,
    /// up to 11 at a time. No step changes the order of equal lengths.
    pub fn sorted_from(lengths: &[ValueT], threshold: ValueT) -> Vec<Self> {
        let (count, low, high) = Self::kept(lengths, threshold);
        if count == 0 {
            return Vec::new();
        }
        let offset = |d: ValueT| Self::rank(d).wrapping_sub(low) as u32;
        let span = high.wrapping_sub(low) as u32;
        // some thousand edges to a piece
        let leading = (count >> 10).clamp(2, 1 << 11).ilog2();
        let shift = (32 - span.leading_zeros()).saturating_sub(leading);
        let pieces = (span >> shift) as usize + 1;
        // The pieces of a block of lengths; one that is too long gets the number
        // `pieces`. In a loop of its own, for the wide registers again.
        let number = |to: &mut [u32], block: &[ValueT]| {
            for (to, &d) in to.iter_mut().zip(block) {
                let piece = offset(d) >> shift;
                *to = if d <= threshold { piece } else { pieces as u32 };
            }
        };
        let points = (1..)
            .find(|n| n * (n + 1) / 2 >= lengths.len())
            .unwrap_or(0)
            + 1;
        let mut numbers = vec![0u32; points.max(1024)];

        // where the next edge of a piece goes
        let mut next = vec![0u32; pieces + 1];
        for block in lengths.chunks(1024) {
            let numbers = &mut numbers[..block.len()];
            number(numbers, block);
            for &k in &*numbers {
                next[k as usize] += 1;
            }
        }
        let mut sum = 0;
        for k in &mut next {
            sum += std::mem::replace(k, sum);
        }
        // the one place more is written by every length that is left out
        let nothing = Self::new(0.0, 1, 0);
        let mut edges = vec![nothing; count + 1];
        let mut rest = lengths;
        for u in (1..points).rev() {
            let (below, row) = rest.split_at(rest.len() - u);
            let numbers = &mut numbers[..u];
            number(numbers, row);
            for v in (0..u).rev() {
                let at = &mut next[numbers[v] as usize];
                edges[*at as usize] = Self::new(row[v], u, v);
                *at += (numbers[v] != pieces as u32) as u32;
            }
            rest = below;
        }
        edges.pop();
        if shift == 0 {
            return edges;
        }

        // every entry of `next` has moved to the end of its piece
        let ends = &next[..pieces];
        let largest = (0..pieces)
            .map(|k| ends[k] - if k > 0 { ends[k - 1] } else { 0 })
            .max();
        let mut other = vec![nothing; largest.unwrap_or(0) as usize];
        let digits = shift.div_ceil(11);
        let width = shift.div_ceil(digits);
        let digit =
            |e: &Self, i: u32| (offset(e.diameter) >> (i * width)) as usize & ((1 << width) - 1);
        let mut counts = vec![0u32; (digits as usize) << width];
        let mut from = 0;
        for &to in ends {
            let piece = &mut edges[from as usize..to as usize];
            from = to;
            if piece.len() < 64 {
                Self::sort(piece);
                continue;
            }
            counts.fill(0);
            for e in &*piece {
                for i in 0..digits {
                    counts[(i as usize) << width | digit(e, i)] += 1;
                }
            }
            let other = &mut other[..piece.len()];
            let (mut a, mut b) = (&mut *piece, &mut *other);
            for i in 0..digits {
                let counts = &mut counts[(i as usize) << width..][..1 << width];
                let mut sum = 0;
                for k in counts.iter_mut() {
                    sum += std::mem::replace(k, sum);
                }
                for e in &*a {
                    let at = &mut counts[digit(e, i)];
                    b[*at as usize] = *e;
                    *at += 1;
                }
                std::mem::swap(&mut a, &mut b);
            }
            if digits % 2 == 1 {
                b.copy_from_slice(a);
            }
        }
        edges
    }
}

#[cfg(test)]
mod short_edge_tests {
    use super::*;

    #[test]
    fn buckets_give_the_sorted_list() {
        let mut state = 7u64;
        let mut draw = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for n in [0usize, 1, 2, 3, 5, 40, 200, 700] {
            for kind in 0..6 {
                let lengths: Vec<ValueT> = (0..n * n.saturating_sub(1) / 2)
                    .map(|_| match kind {
                        0 => draw() as u32 as ValueT / u32::MAX as ValueT,
                        1 => (draw() % 5) as ValueT,
                        2 => (draw() % 1000) as ValueT - 500.0,
                        3 => f32::from_bits((draw() as u32) & 0x7f7f_ffff),
                        4 => [0.0, -0.0, 1.0, f32::INFINITY][(draw() % 4) as usize],
                        _ => 2.5,
                    })
                    .collect();
                for threshold in [f32::INFINITY, f32::MAX, 0.5, 0.0, -1.0] {
                    let mut plain = Vec::new();
                    let mut at = 0;
                    for u in 1..n {
                        for v in 0..u {
                            if lengths[at] <= threshold {
                                plain.push(ShortEdge::new(lengths[at], u, v));
                            }
                            at += 1;
                        }
                    }
                    ShortEdge::sort(&mut plain);
                    let quick = ShortEdge::sorted_from(&lengths, threshold);
                    let keys = |e: &[ShortEdge]| e.iter().map(ShortEdge::key).collect::<Vec<_>>();
                    assert_eq!(keys(&plain), keys(&quick), "n {n} kind {kind} {threshold}");
                }
            }
        }
    }
}

impl From<ShortEdge> for DiameterIndexT {
    fn from(e: ShortEdge) -> Self {
        Self::new(e.get_diameter(), e.get_index())
    }
}

impl Ord for DiameterIndexT {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        // Use total_cmp for consistent ordering without NaN panic paths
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

// Index-diameter pair for sparse matrices
#[derive(Debug, Clone, Copy)]
pub struct IndexDiameterT {
    pub index: IndexT,
    pub diameter: ValueT,
}

impl IndexDiameterT {
    pub fn new(index: IndexT, diameter: ValueT) -> Self {
        Self { index, diameter }
    }

    pub fn get_index(&self) -> IndexT {
        self.index
    }

    pub fn get_diameter(&self) -> ValueT {
        self.diameter
    }
}

/// Compact value stored in the pivot map: which column first made a simplex a
/// pivot, and with what coefficient.
///
/// The map holds one entry per enumerated column. Measured on the real ASA
/// matrix at dim=2 that is 286,562,199 entries, whose keys are 3-simplex
/// indices spanning [0, C(1200,4)) -- 86 billion distinct values. hashbrown
/// therefore allocates 2^29 buckets, and the entry width decides the whole
/// bill:
///
/// ```text
/// (i64, (usize, i16)) = 24 B/entry -> 13.1 GB
/// (i64, PivotVal)     = 16 B/entry ->  9.1 GB
/// ```
///
/// An isolated micro-benchmark of exactly 286,562,199 inserts prices the
/// difference: 64.9 ns/insert against a ~8.0 ns floor for the same inserts
/// into a cache-resident table, i.e. 57 of every 65 ns is memory-system cost
/// rather than hashing. Narrower entries mean fewer bytes touched.
///
/// The position is packed into the high 48 bits rather than narrowed to u32 so
/// no runtime range check is needed: 2^48 columns is 2.8e14, far beyond any
/// enumeration this library can produce (a u32 position would overflow at
/// C(3000,3) = 4.5e9).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PivotVal {
    /// `pos << 16 | (coeff as u16)`.
    packed: u64,
}

impl PivotVal {
    /// Bits reserved for the coefficient in the low half.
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
        // Sign-extend: the low 16 bits hold a two's-complement coefficient.
        (self.packed as u16 as i16) as CoefficientT
    }

    /// Raw `pos << 16 | coeff`. Used by the sharded pivot table, which stores
    /// the value in its own atomic word and must not re-pack it per probe.
    #[inline]
    pub fn to_packed(&self) -> u64 {
        self.packed
    }

    #[inline]
    pub fn from_packed(packed: u64) -> Self {
        Self { packed }
    }
}

impl From<(usize, CoefficientT)> for PivotVal {
    #[inline]
    fn from((pos, coeff): (usize, CoefficientT)) -> Self {
        PivotVal::new(pos, coeff)
    }
}

impl From<PivotVal> for (usize, CoefficientT) {
    #[inline]
    fn from(v: PivotVal) -> Self {
        (v.pos(), v.coeff())
    }
}

#[cfg(test)]
mod layout_tests {
    use super::*;
    /// The GPU hands the apparent population back as three separate arrays.
    /// If `DiameterEntryT` were 16 bytes AND had a fixed field order, the
    /// kernel could write one record per column and the host could read the
    /// pinned buffer in place -- no host-side copy at all. This test pins
    /// down what the layout actually is, so the decision is made on a
    /// measurement rather than on Rust's default-repr rules.
    #[test]
    fn apparent_entry_layout() {
        // The GPU writes the apparent population as 16-byte records that the
        // host reads IN PLACE as `&[DiameterEntryT]` (see `ApparentRec` in
        // kernel/ripser_kernels.cu). That only works while the two layouts
        // agree bit for bit, and Rust's default repr does NOT promise an
        // order -- so the order is pinned HERE, by assertion.
        //
        // If a compiler ever reorders the fields, this test fails and the
        // .cu has to be updated. The alternative -- trusting the default
        // repr -- would silently read the wrong bytes and produce a wrong
        // barcode, which is the failure mode this whole project keeps
        // running into.
        assert_eq!(std::mem::size_of::<DiameterEntryT>(), 16);
        assert_eq!(std::mem::align_of::<DiameterEntryT>(), 8);
        assert_eq!(std::mem::size_of::<EntryT>(), 8);

        let e = DiameterEntryT::new(1.5f32, 7i64, 3i16);
        let bytes: &[u8] = unsafe {
            std::slice::from_raw_parts(
                &e as *const DiameterEntryT as *const u8,
                std::mem::size_of::<DiameterEntryT>(),
            )
        };
        // bytes 0..8: the packed entry -- coefficient in the low 8 bits,
        // index above it; bytes 8..12: the diameter.
        //
        // The last four bytes are PADDING and are deliberately NOT asserted:
        // Rust does not zero a struct's padding, so a value built on the
        // stack carries whatever was there. On the GPU path the padding
        // comes from the device's zeroed allocation, so it is always zero --
        // but nothing reads it, and the kernel does not write it either.
        assert_eq!(
            &bytes[0..12],
            &[
                3, 7, 0, 0, 0, 0, 0, 0, // (7 << 8) | 3, little endian
                0, 0, 192, 63, // 1.5f32
            ]
        );

        // And the accessors must round-trip the packed form, because that is
        // what the kernel writes.
        assert_eq!(e.get_index(), 7);
        assert_eq!(e.get_coefficient(), 3);
        assert_eq!(e.get_diameter(), 1.5f32);
    }
}

#[cfg(test)]
mod ordering_tests {
    use super::{DiameterEntryT, EntryT};

    /// `PartialOrd::le` is hand-written (see the impl above) so that the
    /// heap sift does not pay for an `Option<Ordering>` round trip. It must
    /// agree with `cmp` EXACTLY, or the reduction would pick different
    /// pivots and the barcode would change. This test checks the agreement
    /// on a deterministic spread of values, including the ties that decide
    /// the pivot.
    #[test]
    fn le_agrees_with_cmp() {
        let mut state: u64 = 0x2545_F491_4F6C_DD1D;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut a = Vec::new();
        let mut b = Vec::new();
        for i in 0..4000u64 {
            // Deliberately coarse diameters so ties are common: a tie is
            // resolved by the index, which is the branch that is easy to
            // get backwards.
            let d = ((next() % 7) as f32) * 0.25;
            let idx = (next() % 1000) as i64;
            a.push(DiameterEntryT::new(d, idx, 1));
            b.push(DiameterEntryT::new(
                d,
                (next() % 1000) as i64,
                (next() % 47) as i16,
            ));
        }
        for i in 0..a.len() {
            for j in 0..a.len() {
                let x = a[i];
                let y = b[j];
                // `le` is "not Greater" and `ge` is "not Less". They are NOT
                // complements: when `cmp` is Equal -- same diameter AND
                // same index, differing only in the coefficient, which the
                // packed entry allows -- BOTH are true.
                let want_le = x.cmp(&y) != std::cmp::Ordering::Greater;
                let want_ge = x.cmp(&y) != std::cmp::Ordering::Less;
                assert_eq!(x.le(&y), want_le, "le disagrees with cmp for {x:?} / {y:?}");
                assert_eq!(x.ge(&y), want_ge, "ge disagrees with cmp for {x:?} / {y:?}");
            }
        }
    }

    /// The index is packed into the low bits of the entry, so the heap
    /// comparison has to shift it back out. Check that the packed form and
    /// the extracted index agree, and that the -1 sentinel survives.
    #[test]
    fn packed_index_round_trips() {
        // The packed form is `(index << 8) | coefficient`, so it is only
        // lossless for index < 2^55 -- which is exactly the contract
        // `MAX_SIMPLEX_INDEX` states. Testing beyond it would be testing
        // an unsupported input, not the packing.
        for raw in [-1i64, 0, 1, 255, 256, 1_000_003, (1i64 << 55) - 1] {
            let e = EntryT::new(raw, 47);
            assert_eq!(e.get_index(), raw);
        }
    }
}
