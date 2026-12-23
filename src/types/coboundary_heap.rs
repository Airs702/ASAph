use crate::ripser::types::{CoefficientT, DiameterEntryT, EntryT, IndexT, ValueT};
use std::sync::atomic::{AtomicU64, Ordering};

/// A binary max-heap whose `pop` uses the CLASSIC top-down sift-down with an
/// early exit.
///
/// WHY NOT `std::collections::BinaryHeap`. Its `pop` calls
/// `sift_down_to_bottom`: it moves the hole all the way to the BOTTOM of the
/// tree and then sifts the element back up. That is the bottom-up variant --
/// fewer comparisons, but it ALWAYS touches the bottom of the tree, then
/// walks back up. `std::priority_queue::pop` (what ripser++ uses) does the
/// classic top-down sift and stops as soon as the element is in place, so it
/// usually never reaches the cold part of the tree.
///
/// The coboundary heap in the reduction reaches 9.3M (dim 2) and 11.5M (dim 1)
/// entries -- 148 MB and 185 MB -- so the bottom of the tree is a guaranteed
/// cache miss per level, and there are 23 levels. Measured on the ASA matrix
/// (2026-10-20), the reduction's `get_pivot` phase -- which is dominated by
/// pops -- was 1.69x slower than ripser++'s at dim 1 and 1.42x at dim 2, while
/// the push phase was on par. That is the signature of a pop that walks the
/// whole tree.
///
/// The comparison is the same ordering `DiameterEntryT`'s `Ord` implements:
/// smaller diameter is "greater" (so the max-heap yields the smallest
/// diameter first), and on a tie the larger index is "greater".
///
/// BUCKET MODE (2026-12-21). A few columns grow this heap to tens of
/// millions of entries (63.5 million on a 1,600-point Euclidean matrix cut at
/// its 40th percentile), and then every pop walks ~26 levels of a 1 GB array:
/// measured there, popping cost 110-169 ns per pushed entry and was 69-74% of
/// the dim-2 reduction. So once a column's heap reaches `SPILL_AT` entries it
/// is split by diameter:
///
///   * `data` stays an exact binary heap, but only of the entries whose
///     diameter falls in the current bucket (or before it);
///   * every other entry is appended, unordered, to the bucket of its
///     diameter (`Far`), 12 bytes each instead of 16;
///   * when `data` runs empty the next non-empty bucket is moved into it and
///     heapified.
///
/// The pop SEQUENCE is the one the plain heap yields. The bucket number is a
/// non-decreasing function of the diameter, so an entry in a later bucket has
/// a strictly larger diameter than every entry of an earlier one, and the
/// order inside a bucket is kept by the same binary heap as before. Pushes
/// that land before the current bucket (the reduction makes them: the
/// cofacets of an added column are pushed one by one and cancel among
/// themselves) go into `data`, where they surface first, as they did.
///
/// DIAMETER TABLE (2026-12-21). With the buckets in place, three quarters of
/// the entries pushed by a long column still went straight onto the heap:
/// they have exactly the diameter of the entry being cancelled. Every cofacet
/// of that diameter built on a simplex that contains the edge e = (u, v)
/// realising it is {u, v} plus one free vertex (a triangle) or two (a
/// tetrahedron), and among simplices that share {u, v} the order of the
/// simplex index is the order of the free vertex, or of the pair index
/// C(max, 2) + min of the two free vertices (the combinatorial number system
/// compares the largest vertex in which two simplices differ). So those
/// entries are kept in a table addressed by that key (`Table`): a push adds a
/// coefficient to a slot, equal simplices cancel on arrival, and the next
/// entry is the highest non-empty slot. `pop` returns whichever of the heap's
/// top and the table's top comes first, so the pop sequence is still that of
/// one plain heap with equal simplices merged, which is what `pop_pivot`
/// makes of it anyway. Nothing depends on the edge length being unique: an
/// entry of the same diameter that does not contain e simply stays on the
/// heap. `CANNS_RIPSER_DIAMETER_TABLE=0` switches the table off.
///
/// Columns below `SPILL_AT` never leave the plain heap. `CANNS_RIPSER_BUCKET_QUEUE=0`
/// switches the mode off; `CANNS_RIPSER_BUCKET_AT=<entries>` moves the
/// threshold (for experiments).
#[derive(Debug, Clone)]
pub struct CoboundaryHeap {
    data: Vec<DiameterEntryT>,
    /// The buckets. Allocated by the first split, then reused.
    far: Option<Box<Far>>,
    /// True from a column's split until `clear`.
    spilled: bool,
    /// A push looks further than the heap only when `data.len() >= limit`:
    /// the split threshold before a split, 0 after it (every push is then
    /// routed), `usize::MAX` when the column cannot be split.
    limit: usize,
    /// What `clear` resets `limit` to.
    spill_from: usize,
    /// Number of buckets a split uses.
    buckets: usize,
    /// The entries of one diameter, addressed by vertex (see the type's notes).
    table: Table,
}

impl Default for CoboundaryHeap {
    fn default() -> Self {
        Self::with_capacity(0)
    }
}

/// Heap size, in entries, at which a column's heap is split: 2^18 entries are
/// 4 MB, about where the heap stops fitting the per-core cache.
const SPILL_AT: usize = 1 << 18;
/// Buckets per split. 12 bytes of bookkeeping each (98 KB in all).
///
/// Every non-empty bucket ends in a partly filled chunk, so buckets times
/// chunk size is memory that holds nothing: with 32,768 buckets of 772-byte
/// chunks a 1.9-million-entry heap peaked 15 MB ABOVE the plain heap
/// (197 against 182 MB for the process), with 4,096 buckets 5 MB below it.
/// The time is flat from 8,192 to 524,288 buckets (within 2% on three
/// matrices), so the count is set by memory: at most 8,192 * 388 bytes =
/// 3.2 MB can sit in partly filled chunks.
const BUCKETS: usize = 1 << 13;
/// Entries per chunk of bucket storage: 4 + 32 * 12 = 388 bytes.
const CHUNK: usize = 32;
const NONE: u32 = u32::MAX;

/// Splits, refills and refilled entries since `reset_bucket_stats` (one add
/// per split or per refilled bucket, none per push).
static SPILLS: AtomicU64 = AtomicU64::new(0);
static REFILLS: AtomicU64 = AtomicU64::new(0);
static REFILLED: AtomicU64 = AtomicU64::new(0);

pub fn reset_bucket_stats() {
    TABLE_BINDS.store(0, Ordering::Relaxed);
    TABLE_POPS.store(0, Ordering::Relaxed);
    SPILLS.store(0, Ordering::Relaxed);
    REFILLS.store(0, Ordering::Relaxed);
    REFILLED.store(0, Ordering::Relaxed);
}

/// (splits, refilled buckets, entries moved back into the heap).
pub fn bucket_stats() -> (u64, u64, u64) {
    (
        SPILLS.load(Ordering::Relaxed),
        REFILLS.load(Ordering::Relaxed),
        REFILLED.load(Ordering::Relaxed),
    )
}

/// The split threshold in force: `usize::MAX` when switched off.
pub fn spill_threshold() -> usize {
    if crate::ripser::core::reduction::env_forced("CANNS_RIPSER_BUCKET_QUEUE") == Some(false) {
        return usize::MAX;
    }
    std::env::var("CANNS_RIPSER_BUCKET_AT")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .map_or(SPILL_AT, |n| n.max(2))
}

/// Buckets per split: `BUCKETS`, or `CANNS_RIPSER_BUCKETS=<count>` (for
/// experiments).
fn bucket_count() -> usize {
    std::env::var("CANNS_RIPSER_BUCKETS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or(BUCKETS)
}

/// On unless `CANNS_RIPSER_DIAMETER_TABLE=0`.
fn table_requested() -> bool {
    crate::ripser::core::reduction::env_forced("CANNS_RIPSER_DIAMETER_TABLE").unwrap_or(true)
}

/// Largest table, in slots of one byte: C(n, 2) for n = 5,793.
const TABLE_MAX: usize = 1 << 24;
/// Not the bit pattern of any diameter (a NaN).
const NO_BITS: u32 = u32::MAX;

static TABLE_BINDS: AtomicU64 = AtomicU64::new(0);
static TABLE_POPS: AtomicU64 = AtomicU64::new(0);

/// (times the table was bound to a diameter, entries popped from it).
pub fn table_stats() -> (u64, u64) {
    (
        TABLE_BINDS.load(Ordering::Relaxed),
        TABLE_POPS.load(Ordering::Relaxed),
    )
}

#[inline(always)]
fn choose2(x: usize) -> IndexT {
    let x = x as IndexT;
    x * (x - 1) / 2
}

/// Index of the simplex with these vertices, largest first, in the
/// combinatorial number system the engine uses: C(v0, k) + C(v1, k - 1) + ...
/// Written out for triangles and tetrahedra, the only two the table holds.
pub fn simplex_index(vertices: &[usize]) -> IndexT {
    let c3 = |x: usize| {
        let x = x as IndexT;
        x * (x - 1) * (x - 2) / 6
    };
    let c4 = |x: usize| {
        let x = x as IndexT;
        x * (x - 1) * (x - 2) * (x - 3) / 24
    };
    match *vertices {
        [a, b, c] => c3(a) + choose2(b) + c as IndexT,
        [a, b, c, d] => c4(a) + c3(b) + choose2(c) + d as IndexT,
        _ => unreachable!("the table holds triangles and tetrahedra only"),
    }
}

/// What a caller needs to address the table for the cofacets of one simplex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TableKey {
    /// The simplex is the edge itself: the key is the new vertex.
    Vertex,
    /// The simplex is the edge plus this vertex: the key is the pair index of
    /// it and the new vertex.
    PairWith(usize),
}

impl TableKey {
    #[inline(always)]
    pub fn of(self, new_vertex: usize) -> usize {
        match self {
            TableKey::Vertex => new_vertex,
            TableKey::PairWith(a) => {
                if a > new_vertex {
                    choose2(a) as usize + new_vertex
                } else {
                    choose2(new_vertex) as usize + a
                }
            }
        }
    }
}

/// The entries of ONE diameter that contain the edge (u, v), one slot per
/// free vertex or pair of free vertices.
#[derive(Debug, Clone)]
struct Table {
    /// Switched on for this heap.
    on: bool,
    /// Coefficient per key, 0 = no entry.
    coeff: Vec<u8>,
    /// One bit per non-zero slot, and one bit per non-zero word of `bits`.
    bits: Vec<u64>,
    summary: Vec<u64>,
    /// Non-zero slots.
    count: usize,
    /// No key above this one is set.
    hi: usize,
    /// The entry of the highest set key, kept from one `top` to the next
    /// until a push reaches that key or the entry is taken.
    cached: Option<(usize, DiameterEntryT)>,
    /// Bit pattern of the diameter the table is bound to, `NO_BITS` if none.
    diam_bits: u32,
    /// Bit pattern of the diameter of the pivot being cancelled.
    pivot_bits: u32,
    u: usize,
    v: usize,
    /// Keys are pairs (the entries are tetrahedra) or vertices (triangles).
    pair: bool,
    modulus: u32,
}

impl Table {
    fn new(on: bool) -> Self {
        Self {
            on,
            coeff: Vec::new(),
            bits: Vec::new(),
            summary: Vec::new(),
            count: 0,
            hi: 0,
            cached: None,
            diam_bits: NO_BITS,
            pivot_bits: NO_BITS,
            u: 0,
            v: 0,
            pair: false,
            modulus: 2,
        }
    }

    /// Adds `coefficient` (in 1..modulus) to the slot of `key`.
    #[inline(always)]
    fn add(&mut self, key: usize, coefficient: CoefficientT) {
        let old = self.coeff[key] as u32;
        let mut sum = old + coefficient as u32;
        if sum >= self.modulus {
            sum -= self.modulus;
        }
        self.coeff[key] = sum as u8;
        if (old == 0) != (sum == 0) {
            let word = key >> 6;
            let mask = 1u64 << (key & 63);
            if sum != 0 {
                self.bits[word] |= mask;
                self.summary[word >> 6] |= 1u64 << (word & 63);
                self.count += 1;
            } else {
                self.bits[word] &= !mask;
                if self.bits[word] == 0 {
                    self.summary[word >> 6] &= !(1u64 << (word & 63));
                }
                self.count -= 1;
            }
        }
        // `hi` is the cached top's key when there is one: a push at or
        // above it changes the top
        if key >= self.hi {
            self.hi = key;
            self.cached = None;
        }
    }

    /// The highest key that holds an entry, and the entry. Only with
    /// `count > 0`.
    fn top(&mut self) -> (usize, DiameterEntryT) {
        if let Some(top) = self.cached {
            return top;
        }
        let key = self.top_key();
        let top = (key, self.entry(key));
        self.cached = Some(top);
        top
    }

    fn top_key(&mut self) -> usize {
        let mut word = self.hi >> 6;
        let within = self.bits[word] & (u64::MAX >> (63 - (self.hi & 63)));
        let key = if within != 0 {
            word * 64 + 63 - within.leading_zeros() as usize
        } else {
            let mut sw = word >> 6;
            let mut below = self.summary[sw] & ((1u64 << (word & 63)) - 1);
            while below == 0 {
                sw -= 1;
                below = self.summary[sw];
            }
            word = sw * 64 + 63 - below.leading_zeros() as usize;
            word * 64 + 63 - self.bits[word].leading_zeros() as usize
        };
        self.hi = key;
        key
    }

    /// The entry in the slot of `key`, as the heap would hold it.
    fn entry(&self, key: usize) -> DiameterEntryT {
        let index = if self.pair {
            // key = C(p, 2) + q with p > q
            let mut p = ((1.0 + (1.0 + 8.0 * key as f64).sqrt()) / 2.0) as usize;
            while choose2(p) as usize > key {
                p -= 1;
            }
            while choose2(p + 1) as usize <= key {
                p += 1;
            }
            let mut four = [self.u, self.v, p, key - choose2(p) as usize];
            four.sort_unstable_by(|a, b| b.cmp(a));
            simplex_index(&four)
        } else {
            let mut three = [self.u, self.v, key];
            three.sort_unstable_by(|a, b| b.cmp(a));
            simplex_index(&three)
        };
        DiameterEntryT::new(
            f32::from_bits(self.diam_bits),
            index,
            self.coeff[key] as CoefficientT,
        )
    }

    /// Empties the slot of `key`.
    fn take(&mut self, key: usize) {
        self.cached = None;
        let word = key >> 6;
        self.coeff[key] = 0;
        self.bits[word] &= !(1u64 << (key & 63));
        if self.bits[word] == 0 {
            self.summary[word >> 6] &= !(1u64 << (word & 63));
        }
        self.count -= 1;
    }

    /// Empties every slot and unbinds the table.
    fn reset(&mut self) {
        if self.count != 0 {
            for sw in 0..self.summary.len() {
                let mut words = self.summary[sw];
                while words != 0 {
                    let word = sw * 64 + words.trailing_zeros() as usize;
                    let mut slots = self.bits[word];
                    while slots != 0 {
                        self.coeff[word * 64 + slots.trailing_zeros() as usize] = 0;
                        slots &= slots - 1;
                    }
                    self.bits[word] = 0;
                    words &= words - 1;
                }
                self.summary[sw] = 0;
            }
            self.count = 0;
        }
        self.hi = 0;
        self.cached = None;
        self.diam_bits = NO_BITS;
        self.pivot_bits = NO_BITS;
    }
}

/// An entry at rest in a bucket: the 16-byte `DiameterEntryT` without its
/// padding.
#[derive(Clone, Copy)]
#[repr(C, packed(4))]
struct Slot {
    entry: EntryT,
    diameter: ValueT,
}

#[derive(Clone)]
#[repr(C)]
struct Chunk {
    next: u32,
    items: [Slot; CHUNK],
}

#[derive(Clone, Copy)]
struct Bucket {
    head: u32,
    tail: u32,
    /// Entries used in the tail chunk.
    fill: u32,
}

const EMPTY: Bucket = Bucket {
    head: NONE,
    tail: NONE,
    fill: 0,
};

/// The entries of a split heap that lie after the current bucket.
#[derive(Clone)]
struct Far {
    /// bucket(d) = min(buckets - 1, floor((d - lo) * scale)), 0 below `lo`.
    lo: f64,
    scale: f64,
    /// `data` holds every entry whose bucket is <= `cur`.
    cur: usize,
    /// Entries held in buckets.
    len: usize,
    buckets: Vec<Bucket>,
    /// One bit per non-empty bucket.
    occupied: Vec<u64>,
    /// Chunk pool; freed chunks are chained through `next` from `free`.
    chunks: Vec<Chunk>,
    free: u32,
}

impl std::fmt::Debug for Far {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Far")
            .field("cur", &self.cur)
            .field("len", &self.len)
            .field("chunks", &self.chunks.len())
            .finish()
    }
}

impl Far {
    fn new(buckets: usize) -> Self {
        Self {
            lo: 0.0,
            scale: 0.0,
            cur: 0,
            len: 0,
            buckets: vec![EMPTY; buckets],
            occupied: vec![0; buckets.div_ceil(64)],
            chunks: Vec::new(),
            free: NONE,
        }
    }

    /// Non-decreasing in `diameter`: the subtraction, the product with a
    /// positive constant, the truncation and the clamp all are. A negative or
    /// NaN value casts to 0, +inf to the last bucket.
    #[inline(always)]
    fn bucket_of(&self, diameter: ValueT) -> usize {
        (((diameter as f64 - self.lo) * self.scale) as usize).min(self.buckets.len() - 1)
    }

    #[inline(always)]
    fn append(&mut self, b: usize, item: DiameterEntryT) {
        let m = &mut self.buckets[b];
        if m.tail == NONE || m.fill as usize == CHUNK {
            let c = if self.free != NONE {
                let c = self.free;
                self.free = self.chunks[c as usize].next;
                self.chunks[c as usize].next = NONE;
                c
            } else {
                assert!(self.chunks.len() < NONE as usize, "bucket storage full");
                self.chunks.push(Chunk {
                    next: NONE,
                    items: [Slot {
                        entry: item.entry,
                        diameter: item.diameter,
                    }; CHUNK],
                });
                (self.chunks.len() - 1) as u32
            };
            if m.tail == NONE {
                m.head = c;
                self.occupied[b / 64] |= 1u64 << (b % 64);
            } else {
                self.chunks[m.tail as usize].next = c;
            }
            m.tail = c;
            m.fill = 0;
        }
        self.chunks[m.tail as usize].items[m.fill as usize] = Slot {
            entry: item.entry,
            diameter: item.diameter,
        };
        m.fill += 1;
        self.len += 1;
    }

    /// The first non-empty bucket after `cur`.
    fn next_occupied(&self) -> Option<usize> {
        let from = self.cur + 1;
        let mut w = from / 64;
        if w >= self.occupied.len() {
            return None;
        }
        let mut bits = self.occupied[w] & (!0u64 << (from % 64));
        loop {
            if bits != 0 {
                return Some(w * 64 + bits.trailing_zeros() as usize);
            }
            w += 1;
            if w == self.occupied.len() {
                return None;
            }
            bits = self.occupied[w];
        }
    }

    /// Empties every bucket; the chunk pool keeps its capacity.
    fn reset(&mut self) {
        for (w, word) in self.occupied.iter_mut().enumerate() {
            let mut bits = *word;
            while bits != 0 {
                self.buckets[w * 64 + bits.trailing_zeros() as usize] = EMPTY;
                bits &= bits - 1;
            }
            *word = 0;
        }
        self.chunks.clear();
        self.free = NONE;
        self.len = 0;
        self.cur = 0;
    }
}

impl CoboundaryHeap {
    #[inline(always)]
    pub fn with_capacity(n: usize) -> Self {
        Self::with_limits(n, spill_threshold(), bucket_count())
    }

    /// `with_capacity` with the split threshold and the bucket count given.
    pub fn with_limits(n: usize, spill_at: usize, buckets: usize) -> Self {
        Self {
            data: Vec::with_capacity(n),
            far: None,
            spilled: false,
            limit: spill_at,
            spill_from: spill_at,
            buckets: buckets.max(2),
            table: Table::new(table_requested()),
        }
    }

    /// Switches the diameter table on or off for this heap.
    pub fn set_table(&mut self, on: bool) {
        self.table.on = on;
    }

    /// Entries held, in the heap and in the buckets.
    #[inline(always)]
    pub fn len(&self) -> usize {
        self.data.len() + self.far.as_ref().map_or(0, |far| far.len) + self.table.count
    }

    /// Entries the heap and the bucket storage have room for.
    #[inline(always)]
    pub fn capacity(&self) -> usize {
        self.data.capacity() + self.far.as_ref().map_or(0, |f| f.chunks.capacity() * CHUNK)
    }

    #[inline(always)]
    pub fn clear(&mut self) {
        self.data.clear();
        if self.spilled {
            if let Some(far) = self.far.as_mut() {
                far.reset();
            }
            self.table.reset();
            self.spilled = false;
        }
        self.limit = self.spill_from;
    }

    /// Gives the memory back: the heap's, and outside a split the buckets'.
    #[inline(always)]
    pub fn shrink_to_fit(&mut self) {
        self.data.shrink_to_fit();
        if !self.spilled {
            self.far = None;
            self.table = Table::new(self.table.on);
        }
    }

    /// True until the column's heap is split. A plain heap may be driven with
    /// `push_plain` / `pop_plain`, which test nothing, followed by
    /// `after_plain_pushes` once per batch.
    #[inline(always)]
    pub fn is_plain(&self) -> bool {
        !self.spilled
    }

    /// The entries of a heap that `is_plain`, in no particular order.
    pub fn plain_entries(&self) -> &[DiameterEntryT] {
        &self.data
    }

    /// `push` for a heap that `is_plain`.
    #[inline(always)]
    pub fn push_plain(&mut self, item: DiameterEntryT) {
        self.data.push(item);
        self.sift_up(self.data.len() - 1);
    }

    /// Splits the heap if a batch of `push_plain` took it to the threshold.
    #[inline(always)]
    pub fn after_plain_pushes(&mut self) {
        if self.data.len() >= self.limit && !self.spilled {
            self.spill();
        }
    }

    /// Tells the heap the diameter of the pivot the caller is about to
    /// cancel; the table is only ever bound to that diameter.
    #[inline(always)]
    pub fn note_pivot(&mut self, diameter: ValueT) {
        self.table.pivot_bits = diameter.to_bits();
    }

    /// For a simplex whose cofacets are about to be pushed: how to address
    /// the table for those of them that have the simplex's own diameter, or
    /// `None` when they have to go through `push`.
    ///
    /// `vertices` are the simplex's, largest first (an edge or a triangle);
    /// `distance` reads the matrix; `n` is the number of points. Binds the
    /// table when the simplex has the pivot's diameter and the table is
    /// empty.
    #[inline]
    pub fn table_key(
        &mut self,
        diameter: ValueT,
        vertices: &[IndexT],
        distance: impl Fn(usize, usize) -> ValueT,
        n: usize,
        modulus: CoefficientT,
    ) -> Option<TableKey> {
        let bits = diameter.to_bits();
        if !self.spilled || !self.table.on || bits != self.table.pivot_bits {
            return None;
        }
        if self.table.diam_bits != bits && !self.bind_table(bits, vertices, &distance, n, modulus) {
            return None;
        }
        let (u, v) = (self.table.u, self.table.v);
        match *vertices {
            [a, b] if a as usize == u && b as usize == v => Some(TableKey::Vertex),
            [a, b, c] => {
                let (a, b, c) = (a as usize, b as usize, c as usize);
                if a == u && b == v {
                    Some(TableKey::PairWith(c))
                } else if a == u && c == v {
                    Some(TableKey::PairWith(b))
                } else if b == u && c == v {
                    Some(TableKey::PairWith(a))
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// Binds the empty table to the diameter with bit pattern `bits` and to
    /// the edge of the simplex that realises it. False if it cannot be.
    #[cold]
    #[inline(never)]
    fn bind_table(
        &mut self,
        bits: u32,
        vertices: &[IndexT],
        distance: &impl Fn(usize, usize) -> ValueT,
        n: usize,
        modulus: CoefficientT,
    ) -> bool {
        if self.table.count != 0 {
            return false;
        }
        let pair = match vertices.len() {
            2 => false,
            3 => true,
            _ => return false,
        };
        let slots = if pair { n * n.saturating_sub(1) / 2 } else { n };
        if slots == 0 || slots > TABLE_MAX || !(2..=255).contains(&modulus) {
            self.table.on = false;
            return false;
        }
        // the diameter must lie in the current bucket or before it: every
        // entry in a later bucket then comes after every entry of the table
        match self.far.as_ref() {
            Some(far) if far.bucket_of(f32::from_bits(bits)) <= far.cur => {}
            _ => return false,
        }
        // the edge of the simplex that has the simplex's diameter
        let mut edge = None;
        'find: for i in 0..vertices.len() {
            for j in i + 1..vertices.len() {
                let (a, b) = (vertices[i] as usize, vertices[j] as usize);
                if distance(a, b).to_bits() == bits {
                    edge = Some((a, b));
                    break 'find;
                }
            }
        }
        let Some((u, v)) = edge else {
            return false;
        };
        let table = &mut self.table;
        if table.coeff.len() != slots {
            table.coeff = vec![0; slots];
            table.bits = vec![0; slots.div_ceil(64)];
            table.summary = vec![0; slots.div_ceil(64).div_ceil(64)];
        }
        table.diam_bits = bits;
        table.u = u;
        table.v = v;
        table.pair = pair;
        table.modulus = modulus as u32;
        table.hi = 0;
        table.cached = None;
        TABLE_BINDS.fetch_add(1, Ordering::Relaxed);
        true
    }

    /// Adds an entry of the table's diameter under the key `TableKey::of`
    /// gave for it.
    #[inline(always)]
    pub fn table_add(&mut self, key: usize, coefficient: CoefficientT) {
        self.table.add(key, coefficient);
    }

    /// `true` when `a` is GREATER than `b` in `DiameterEntryT`'s `Ord`, i.e.
    /// when `a` belongs nearer the TOP of the heap.
    ///
    /// `DiameterEntryT`'s `Ord` compares `other.diameter` against
    /// `self.diameter` -- the SMALLER diameter is the "greater" one, which is
    /// what makes the max-heap yield the smallest diameter first, and on a tie
    /// the LARGER index is the "greater" one.
    #[inline(always)]
    fn above(a: &DiameterEntryT, b: &DiameterEntryT) -> bool {
        let da = a.diameter.to_bits();
        let db = b.diameter.to_bits();
        if da != db {
            // smaller diameter is "greater". The bit patterns of
            // non-negative floats compare in the same order as the floats.
            da < db
        } else {
            // on a tie the larger index is "greater".
            a.get_index() > b.get_index()
        }
    }

    #[inline(always)]
    pub fn push(&mut self, item: DiameterEntryT) {
        if self.data.len() >= self.limit && self.route(item) {
            return;
        }
        self.data.push(item);
        self.sift_up(self.data.len() - 1);
    }

    /// Reached when the heap is at its split threshold or already split.
    /// Splits it if that is still to do, then appends `item` to its bucket
    /// and returns true, or returns false when `item` belongs on the heap:
    /// the column cannot be split, or the item falls in the current bucket
    /// or before it.
    #[inline(never)]
    fn route(&mut self, item: DiameterEntryT) -> bool {
        if !self.spilled {
            self.spill();
            if !self.spilled {
                return false;
            }
        }
        let Some(far) = self.far.as_mut() else {
            return false;
        };
        let b = far.bucket_of(item.diameter);
        if b <= far.cur {
            return false;
        }
        far.append(b, item);
        true
    }

    /// Splits the heap by diameter: the entries of the first bucket stay,
    /// the rest go to their buckets. Does nothing (for the rest of the
    /// column) when the heap holds a single finite diameter.
    #[cold]
    #[inline(never)]
    fn spill(&mut self) {
        self.limit = usize::MAX;
        let Some(top) = self.data.first() else {
            return;
        };
        let lo = top.diameter;
        let mut hi = lo;
        for e in &self.data {
            if e.diameter > hi && e.diameter.is_finite() {
                hi = e.diameter;
            }
        }
        // `hi` starts at `lo` and only ever moves to a larger finite value
        if !lo.is_finite() || hi <= lo {
            return;
        }
        let buckets = self.buckets;
        let far = self.far.get_or_insert_with(|| Box::new(Far::new(buckets)));
        far.reset();
        far.lo = lo as f64;
        far.scale = buckets as f64 / (hi as f64 - lo as f64);
        let mut keep = 0;
        for i in 0..self.data.len() {
            let e = self.data[i];
            let b = far.bucket_of(e.diameter);
            if b == 0 {
                self.data[keep] = e;
                keep += 1;
            } else {
                far.append(b, e);
            }
        }
        self.data.truncate(keep);
        // the heap part is small from here on; do not keep the old room
        self.data.shrink_to(2 * keep.max(512));
        self.heapify();
        self.spilled = true;
        self.limit = 0;
        SPILLS.fetch_add(1, Ordering::Relaxed);
    }

    /// Bucket mode, heap empty: moves the next non-empty bucket into the
    /// heap. False when no bucket holds anything.
    #[inline(never)]
    fn refill(&mut self) -> bool {
        let Some(far) = self.far.as_mut() else {
            return false;
        };
        let Some(b) = far.next_occupied() else {
            return false;
        };
        far.cur = b;
        let Bucket { head, tail, fill } = far.buckets[b];
        let before = self.data.len();
        let mut c = head;
        while c != NONE {
            let n = if c == tail { fill as usize } else { CHUNK };
            let chunk = &mut far.chunks[c as usize];
            for &slot in &chunk.items[..n] {
                self.data.push(DiameterEntryT {
                    diameter: slot.diameter,
                    entry: slot.entry,
                });
            }
            let next = chunk.next;
            chunk.next = far.free;
            far.free = c;
            c = next;
        }
        let moved = self.data.len() - before;
        far.len -= moved;
        far.buckets[b] = EMPTY;
        far.occupied[b / 64] &= !(1u64 << (b % 64));
        self.heapify();
        REFILLS.fetch_add(1, Ordering::Relaxed);
        REFILLED.fetch_add(moved as u64, Ordering::Relaxed);
        true
    }

    /// Floyd's build-heap over `data`.
    fn heapify(&mut self) {
        let n = self.data.len();
        let mut i = n / 2;
        while i > 0 {
            i -= 1;
            let item = self.data[i];
            let mut pos = i;
            loop {
                let l = 2 * pos + 1;
                if l >= n {
                    break;
                }
                let mut child = l;
                let r = l + 1;
                if r < n && Self::above(&self.data[r], &self.data[l]) {
                    child = r;
                }
                if Self::above(&self.data[child], &item) {
                    self.data[pos] = self.data[child];
                    pos = child;
                } else {
                    break;
                }
            }
            self.data[pos] = item;
        }
    }

    #[inline]
    fn sift_up(&mut self, mut pos: usize) {
        let item = self.data[pos];
        while pos > 0 {
            let parent = (pos - 1) / 2;
            if Self::above(&item, &self.data[parent]) {
                self.data[pos] = self.data[parent];
                pos = parent;
            } else {
                break;
            }
        }
        self.data[pos] = item;
    }

    /// The next entry in reduction order.
    #[inline]
    pub fn pop(&mut self) -> Option<DiameterEntryT> {
        if self.spilled {
            return self.pop_spilled();
        }
        self.pop_plain()
    }

    /// `pop` once the heap is split: the table's top if it comes before the
    /// heap's, else the heap's, refilled from the next bucket when both the
    /// heap and the table are empty.
    #[inline(never)]
    fn pop_spilled(&mut self) -> Option<DiameterEntryT> {
        if self.table.count != 0 {
            let (key, entry) = self.table.top();
            match self.data.first() {
                Some(top) if !Self::above(&entry, top) => {}
                _ => {
                    self.table.take(key);
                    TABLE_POPS.fetch_add(1, Ordering::Relaxed);
                    return Some(entry);
                }
            }
        } else if self.data.is_empty() && !self.refill() {
            return None;
        }
        self.pop_plain()
    }

    /// `pop` for a heap that `is_plain`: the classic sift-down.
    #[inline]
    pub fn pop_plain(&mut self) -> Option<DiameterEntryT> {
        let last = self.data.pop()?;
        if self.data.is_empty() {
            return Some(last);
        }
        // move the hole down, always towards the child nearer the top, and
        // stop as soon as the last element fits
        let item = self.data[0];
        let mut pos = 0usize;
        let n = self.data.len();
        loop {
            let l = 2 * pos + 1;
            if l >= n {
                break;
            }
            // pick the child that is nearer the top
            let mut child = l;
            let r = l + 1;
            if r < n && Self::above(&self.data[r], &self.data[l]) {
                child = r;
            }
            if Self::above(&self.data[child], &last) {
                self.data[pos] = self.data[child];
                pos = child;
            } else {
                break;
            }
        }
        self.data[pos] = last;
        Some(item)
    }
}

/// The calls the reduction makes on `CoboundaryHeap` beyond a heap's own, for
/// the `binary-heap` build, whose working column is `std`'s heap: it is never
/// split and has no table.
#[cfg(feature = "binary-heap")]
pub trait QueueExt {
    fn is_plain(&self) -> bool;
    fn push_plain(&mut self, item: DiameterEntryT);
    fn after_plain_pushes(&mut self);
    fn pop_plain(&mut self) -> Option<DiameterEntryT>;
    fn note_pivot(&mut self, diameter: ValueT);
    fn table_key<F: Fn(usize, usize) -> ValueT>(
        &mut self,
        diameter: ValueT,
        vertices: &[IndexT],
        distance: F,
        n: usize,
        modulus: CoefficientT,
    ) -> Option<TableKey>;
    fn table_add(&mut self, key: usize, coefficient: CoefficientT);
}

#[cfg(feature = "binary-heap")]
impl QueueExt for std::collections::BinaryHeap<DiameterEntryT> {
    fn is_plain(&self) -> bool {
        true
    }
    fn push_plain(&mut self, item: DiameterEntryT) {
        self.push(item);
    }
    fn after_plain_pushes(&mut self) {}
    fn pop_plain(&mut self) -> Option<DiameterEntryT> {
        self.pop()
    }
    fn note_pivot(&mut self, _diameter: ValueT) {}
    fn table_key<F: Fn(usize, usize) -> ValueT>(
        &mut self,
        _diameter: ValueT,
        _vertices: &[IndexT],
        _distance: F,
        _n: usize,
        _modulus: CoefficientT,
    ) -> Option<TableKey> {
        None
    }
    fn table_add(&mut self, _key: usize, _coefficient: CoefficientT) {}
}

// Keep the unused-import linter quiet about the types that only appear in the
// doc comments above.
#[allow(dead_code)]
type _Unused = (CoefficientT, IndexT, ValueT);

#[cfg(test)]
mod tests {
    use super::CoboundaryHeap;
    use crate::ripser::types::{DiameterEntryT, IndexT};
    use std::collections::BinaryHeap;

    /// The hand-rolled heap must yield the SAME pop order as
    /// `std::collections::BinaryHeap` for the same input, or the reduction
    /// would pick different pivots and the barcode would change.
    ///
    /// The comparison is a total order on (diameter, index) with the
    /// coefficient packed into the entry, so the two heaps agree on the
    /// ORDER of the elements even though they disagree on the order of
    /// EQUAL elements -- which is fine, because equal elements are
    /// interchangeable for the reduction.
    #[test]
    fn pop_order_matches_binary_heap() {
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut items = Vec::new();
        for _ in 0..20_000 {
            // Coarse diameters so ties on the diameter are common, and a
            // spread of indices so the tie-break is exercised.
            let d = ((next() % 64) as f32) * 0.125;
            let idx = (next() % 5000) as i64;
            items.push(DiameterEntryT::new(d, idx, ((next() % 47) as i16) + 1));
        }

        let mut mine = CoboundaryHeap::with_capacity(items.len());
        let mut theirs = BinaryHeap::with_capacity(items.len());
        for it in &items {
            mine.push(*it);
            theirs.push(*it);
        }
        assert_eq!(mine.len(), theirs.len());

        // Compare the SEQUENCE OF (diameter, index) pairs, not the raw
        // entries: equal elements may be returned in either order.
        let mut a = Vec::new();
        while let Some(e) = mine.pop() {
            a.push((e.get_diameter().to_bits(), e.get_index()));
        }
        let mut b = Vec::new();
        while let Some(e) = theirs.pop() {
            b.push((e.get_diameter().to_bits(), e.get_index()));
        }
        assert_eq!(a.len(), b.len());
        assert!(a == b, "the two heaps disagree on the pop order");
    }

    /// A heap must pop its elements in non-increasing "greatness" order, i.e.
    /// the smallest diameter first (and, on a tie, the largest index first).
    #[test]
    fn pops_in_reduction_order() {
        let mut h = CoboundaryHeap::with_capacity(8);
        h.push(DiameterEntryT::new(2.0, 10, 1));
        h.push(DiameterEntryT::new(1.0, 20, 1));
        h.push(DiameterEntryT::new(1.0, 5, 1));
        h.push(DiameterEntryT::new(3.0, 1, 1));
        let order: Vec<(f32, i64)> = std::iter::from_fn(|| h.pop())
            .map(|e| (e.get_diameter(), e.get_index()))
            .collect();
        assert_eq!(order, vec![(1.0, 20), (1.0, 5), (2.0, 10), (3.0, 1)]);
    }

    fn rng(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        }
    }

    /// Drives a split heap and `BinaryHeap` with the same pushes and pops,
    /// the way the reduction uses them: bursts of pushes that start at or
    /// after the entry just popped, some that land before it, pops in
    /// between, and `clear` between columns. Every pop and every length must
    /// agree.
    fn drive(spill_at: usize, buckets: usize, columns: usize, seed: u64) -> (u64, u64) {
        let mut next = rng(seed);
        let mut mine = CoboundaryHeap::with_limits(4, spill_at, buckets);
        let mut theirs: BinaryHeap<DiameterEntryT> = BinaryHeap::new();
        let (mut pops, mut splits) = (0u64, 0u64);
        for column in 0..columns {
            mine.clear();
            theirs.clear();
            // Three shapes of diameter: a continuum, a few tied values, one value.
            let shape = column % 3;
            let mut floor = 0.0f32;
            let rounds = 40 + (next() % 200) as usize;
            for round in 0..rounds {
                let burst = 1 + (next() % 60) as usize;
                for _ in 0..burst {
                    let r = (next() % 10_000) as f32 / 10_000.0;
                    let d = match shape {
                        0 => floor + r * 3.0,
                        1 => floor + ((r * 6.0) as u32) as f32 * 0.5,
                        _ => 1.25,
                    };
                    // one push in sixteen lands before the last pop, one in 500 is infinite
                    let d = match next() % 500 {
                        0 => f32::INFINITY,
                        n if n % 16 == 1 => (floor - r).max(0.0),
                        _ => d,
                    };
                    let e =
                        DiameterEntryT::new(d, (next() % 3000) as i64, ((next() % 46) as i16) + 1);
                    mine.push(e);
                    theirs.push(e);
                }
                assert_eq!(mine.len(), theirs.len());
                let take = if round % 7 == 6 { burst * 3 } else { burst / 2 };
                for _ in 0..take {
                    let (a, b) = (mine.pop(), theirs.pop());
                    assert_eq!(
                        a.map(|e| (e.get_diameter().to_bits(), e.get_index())),
                        b.map(|e| (e.get_diameter().to_bits(), e.get_index())),
                        "pop differs in column {column}, round {round}"
                    );
                    match a {
                        Some(e) if e.get_diameter().is_finite() => floor = e.get_diameter(),
                        _ => {}
                    }
                    pops += 1;
                }
                assert_eq!(mine.len(), theirs.len());
            }
            splits += mine.spilled as u64;
            // a clone must drain like the original, and both to the end
            let mut copy = mine.clone();
            loop {
                let (a, b, c) = (mine.pop(), theirs.pop(), copy.pop());
                let key = |e: Option<DiameterEntryT>| {
                    e.map(|e| (e.get_diameter().to_bits(), e.get_index()))
                };
                assert_eq!(key(a), key(b), "drain differs in column {column}");
                assert_eq!(key(a), key(c), "clone differs in column {column}");
                if a.is_none() {
                    break;
                }
                pops += 1;
            }
            assert_eq!(mine.len(), 0);
        }
        (pops, splits)
    }

    #[test]
    fn bucket_mode_pops_like_binary_heap() {
        // tiny thresholds and bucket counts, so that splits, refills, pushes
        // before the current bucket and the overflow bucket all happen often
        for (spill_at, buckets, seed) in [
            (2, 2, 1u64),
            (16, 4, 2),
            (64, 16, 3),
            (200, 1000, 4),
            (1000, 64, 5),
        ] {
            let (pops, splits) = drive(spill_at, buckets, 60, 0x9E37_79B9_7F4A_7C15 ^ seed);
            assert!(pops > 10_000, "too few pops compared: {pops}");
            // few columns reach the largest threshold; every setting must split some
            assert!(
                splits >= 5,
                "only {splits} of 60 columns split at threshold {spill_at}"
            );
        }
    }

    /// A heap of one diameter cannot be split by diameter and stays a plain heap.
    #[test]
    fn one_diameter_never_splits() {
        let mut next = rng(5);
        let mut h = CoboundaryHeap::with_limits(4, 8, 16);
        for _ in 0..1000 {
            h.push(DiameterEntryT::new(0.75, (next() % 100_000) as i64, 1));
        }
        assert!(!h.spilled);
        let mut last = i64::MAX;
        while let Some(e) = h.pop() {
            assert!(e.get_index() <= last);
            last = e.get_index();
        }
    }

    #[test]
    fn bucket_mode_off_never_splits() {
        let (_, splits) = drive(usize::MAX, 16, 30, 7);
        assert_eq!(splits, 0);
    }

    /// The shipped threshold and bucket count, on a heap large enough to split.
    #[test]
    fn default_limits_split_and_pop_in_order() {
        let mut next = rng(11);
        let mut mine = CoboundaryHeap::with_limits(8, super::SPILL_AT, super::BUCKETS);
        let mut theirs = BinaryHeap::new();
        for i in 0..700_000u32 {
            let d = 0.5 + (next() % 500_000) as f32 * 1.0e-6;
            let e = DiameterEntryT::new(d, (next() % 1_000_000) as i64, ((next() % 46) as i16) + 1);
            mine.push(e);
            theirs.push(e);
            if i % 5 == 4 {
                let (a, b) = (mine.pop().unwrap(), theirs.pop().unwrap());
                assert_eq!(
                    (a.get_diameter().to_bits(), a.get_index()),
                    (b.get_diameter().to_bits(), b.get_index())
                );
            }
        }
        assert!(mine.spilled);
        assert_eq!(mine.len(), theirs.len());
        // far fewer entries sit in the exact heap than in the buckets
        assert!(
            mine.data.len() * 50 < mine.len(),
            "heap part {} of {}",
            mine.data.len(),
            mine.len()
        );
        while let Some(b) = theirs.pop() {
            let a = mine.pop().unwrap();
            assert_eq!(
                (a.get_diameter().to_bits(), a.get_index()),
                (b.get_diameter().to_bits(), b.get_index())
            );
        }
        assert!(mine.pop().is_none());
        // the storage is given back after the column
        mine.clear();
        mine.shrink_to_fit();
        assert_eq!(mine.capacity(), 0);
    }

    /// What `pop_pivot` makes of a queue: the next simplex whose coefficients
    /// do not sum to zero, with the entry after it pushed back.
    fn pop_merged(
        pop: &mut dyn FnMut() -> Option<DiameterEntryT>,
        push: &mut dyn FnMut(DiameterEntryT),
        modulus: i32,
    ) -> Option<(u32, i64, i16)> {
        let mut pivot: Option<DiameterEntryT> = None;
        while let Some(entry) = pop() {
            match pivot {
                Some(p) if p.get_coefficient() != 0 && entry.get_index() != p.get_index() => {
                    push(entry);
                    break;
                }
                Some(mut p) if p.get_coefficient() != 0 => {
                    let sum =
                        (p.get_coefficient() as i32 + entry.get_coefficient() as i32) % modulus;
                    p.set_coefficient(sum as i16);
                    pivot = Some(p);
                }
                _ => pivot = Some(entry),
            }
        }
        pivot.filter(|p| p.get_coefficient() != 0).map(|p| {
            (
                p.get_diameter().to_bits(),
                p.get_index(),
                p.get_coefficient(),
            )
        })
    }

    /// A split heap with the diameter table, driven the way the reduction
    /// drives it, against `BinaryHeap` fed the same entries one by one.
    ///
    /// Simplices over 30 points, 40 diameter levels with one edge each. A
    /// round takes the pivot (the next simplex whose coefficients do not
    /// cancel), puts it back, and adds the coboundary of one of its facets:
    /// the entry that cancels the pivot, and other cofacets of the pivot's
    /// diameter or a later one. Cofacets of the pivot's diameter go through
    /// the table when the facet contains the level's edge; everything else
    /// (later diameters, and simplices of the same diameter that do not
    /// contain the edge, as tied lengths give) goes through `push`. Every
    /// pivot must agree with `BinaryHeap`'s.
    #[test]
    fn diameter_table_pops_like_binary_heap() {
        const N: usize = 30;
        const P: i32 = 47;
        let level = |l: usize| 1.0f32 + l as f32 * 0.03125;
        let (mut compared, mut through_table, mut binds) = (0u64, 0u64, 0u64);
        for pair in [false, true] {
            let cofacet_size = if pair { 4 } else { 3 };
            let mut next = rng(if pair { 21 } else { 22 });
            let mut mine = CoboundaryHeap::with_limits(4, 48, 8);
            mine.set_table(true);
            let mut theirs: BinaryHeap<DiameterEntryT> = BinaryHeap::new();
            // vertices of every simplex the test has made, by index
            let mut vertices_of = std::collections::HashMap::new();
            for column in 0..80 {
                mine.clear();
                theirs.clear();
                // one column in two adds many cofacets a round (the table
                // fills), the other few (the reduction moves from level to
                // level and the table is bound again and again)
                let skip = if column % 2 == 0 { 3 } else { 60 };
                let edges: Vec<(usize, usize)> = (0..40)
                    .map(|_| {
                        let u = 1 + (next() as usize % (N - 1));
                        (u, next() as usize % u)
                    })
                    .collect();
                let make = |known: &mut std::collections::HashMap<IndexT, Vec<usize>>,
                            vertices: &[usize],
                            diameter: f32,
                            coefficient: i16| {
                    let mut v = vertices.to_vec();
                    v.sort_unstable_by(|a, b| b.cmp(a));
                    let index = super::simplex_index(&v);
                    known.insert(index, v);
                    DiameterEntryT::new(diameter, index, coefficient)
                };
                // the column's own coboundary: enough entries to split the
                // heap, most of them on their level's edge
                for i in 0..90 {
                    let l = next() as usize % 40;
                    let mut v = if i % 4 == 0 {
                        Vec::new()
                    } else {
                        vec![edges[l].0, edges[l].1]
                    };
                    while v.len() < cofacet_size {
                        let x = next() as usize % N;
                        if !v.contains(&x) {
                            v.push(x);
                        }
                    }
                    let e = make(&mut vertices_of, &v, level(l), (next() % 46) as i16 + 1);
                    mine.push(e);
                    theirs.push(e);
                }
                for _round in 0..600 {
                    let a = {
                        let m = std::cell::RefCell::new(&mut mine);
                        pop_merged(
                            &mut || m.borrow_mut().pop(),
                            &mut |e| m.borrow_mut().push(e),
                            P,
                        )
                    };
                    let b = {
                        let t = std::cell::RefCell::new(&mut theirs);
                        pop_merged(
                            &mut || t.borrow_mut().pop(),
                            &mut |e| t.borrow_mut().push(e),
                            P,
                        )
                    };
                    assert_eq!(a, b, "pivot differs (pair {pair}, column {column})");
                    compared += 1;
                    let Some((bits, index, coefficient)) = a else {
                        break;
                    };
                    let diameter = f32::from_bits(bits);
                    let pivot = DiameterEntryT::new(diameter, index, coefficient);
                    mine.push(pivot);
                    theirs.push(pivot);
                    mine.note_pivot(diameter);
                    let l = ((diameter - 1.0) / 0.03125).round() as usize;
                    let (u, v) = edges[l];
                    // a facet of the pivot: without one of its free vertices
                    // when it is on the edge, without any vertex otherwise
                    let whole: Vec<usize> = vertices_of[&index].clone();
                    let free: Vec<usize> = if whole.contains(&u) && whole.contains(&v) {
                        whole
                            .iter()
                            .copied()
                            .filter(|x| *x != u && *x != v)
                            .collect()
                    } else {
                        whole.clone()
                    };
                    let dropped = free[next() as usize % free.len()];
                    let facet: Vec<usize> =
                        whole.iter().copied().filter(|x| *x != dropped).collect();
                    let as_index: Vec<IndexT> = facet.iter().map(|&x| x as IndexT).collect();
                    let bound_to = mine.table.diam_bits;
                    let key = mine.table_key(
                        diameter,
                        &as_index,
                        |a, b| {
                            if (a.max(b), a.min(b)) == (u, v) {
                                diameter
                            } else {
                                0.5
                            }
                        },
                        N,
                        P as i16,
                    );
                    binds += (mine.table.diam_bits != bound_to) as u64;
                    if key.is_some() {
                        assert!(facet.contains(&u) && facet.contains(&v));
                    }
                    for w in (0..N).rev() {
                        if facet.contains(&w) {
                            continue;
                        }
                        // the vertex that gives the pivot back cancels it
                        let cancels = w == dropped;
                        if !cancels && !next().is_multiple_of(skip) {
                            continue;
                        }
                        let mut all = facet.clone();
                        all.push(w);
                        let later = l + 1 + next() as usize % 3;
                        let same = cancels || !next().is_multiple_of(4) || later >= 40;
                        let c = if cancels {
                            (P - coefficient as i32) as i16
                        } else {
                            (next() % 46) as i16 + 1
                        };
                        let e = make(
                            &mut vertices_of,
                            &all,
                            if same { diameter } else { level(later) },
                            c,
                        );
                        if cancels {
                            assert_eq!(e.get_index(), index);
                        }
                        theirs.push(e);
                        match key {
                            Some(k) if same => {
                                mine.table_add(k.of(w), c);
                                through_table += 1;
                            }
                            _ => mine.push(e),
                        }
                    }
                }
            }
        }
        assert!(compared > 20_000, "pivots compared: {compared}");
        assert!(
            through_table > 50_000,
            "entries through the table: {through_table}"
        );
        assert!(binds > 500, "table bound {binds} times");
    }

    /// The pair key orders tetrahedra on a common edge as their index does,
    /// and the table gives back the index it was not told.
    #[test]
    fn table_keys_order_like_simplex_indices() {
        const N: usize = 23;
        for (u, v) in [(22usize, 0usize), (9, 4), (1, 0), (22, 21), (13, 12)] {
            let mut t = super::Table::new(true);
            t.coeff = vec![0; N * (N - 1) / 2];
            t.bits = vec![0; (N * (N - 1) / 2).div_ceil(64)];
            t.summary = vec![0; 1];
            t.diam_bits = 1.5f32.to_bits();
            (t.u, t.v, t.pair, t.modulus) = (u, v, true, 47);
            let mut expect = Vec::new();
            for a in 0..N {
                for b in 0..a {
                    if [a, b].iter().any(|x| *x == u || *x == v) {
                        continue;
                    }
                    let key = super::TableKey::PairWith(a).of(b);
                    assert_eq!(key, super::TableKey::PairWith(b).of(a));
                    t.add(key, 1 + (key % 46) as i16);
                    let mut four = [u, v, a, b];
                    four.sort_unstable_by(|x, y| y.cmp(x));
                    expect.push((super::simplex_index(&four), 1 + (key % 46) as i16));
                }
            }
            expect.sort_unstable_by(|x, y| y.cmp(x));
            let mut got = Vec::new();
            while t.count != 0 {
                let (key, e) = t.top();
                got.push((e.get_index(), e.get_coefficient()));
                t.take(key);
            }
            assert_eq!(got, expect, "edge ({u}, {v})");
        }
    }

    #[test]
    fn a_bucket_entry_is_twelve_bytes() {
        assert_eq!(std::mem::size_of::<super::Slot>(), 12);
        assert_eq!(std::mem::size_of::<super::Chunk>(), 4 + 12 * super::CHUNK);
    }
}
