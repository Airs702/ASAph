//! H1 in one pass over the edges, every column at once.
//!
//! The edges are walked once, shortest first, and each carries a label: for
//! every column still open, the coefficient of this edge in that column. At an
//! edge `e` = (u, v) the triangles of that diameter are (e, x), and the open
//! columns that meet (e, x) are those with a nonzero entry in
//!
//!   label(v,u) + label(u,x) - label(v,x)
//!
//! The first such triangle is taken by `e` itself, which fixes its label. At
//! any later one the column with the longest birth edge dies, and its multiple
//! is subtracted from the others: one linear map applied to the labels. These
//! are the additions of the column reduction, met in the same order with the
//! same factors, so pivots, bars and cocycles are the same (docs/METHOD.md).
//!
//! Equal labels share one record, so most triangles are settled by comparing
//! two integers, and an edge whose ends carry no label is passed over.
//!
//! Up to dimension 2 the walk is `run_by_links` in `stars`, which uses the
//! labels, the rows and the groups of equal length from here. `run` does
//! dimension 1 alone, when the columns do the dimensions above it: they need
//! every pivot of dimension 1.

use super::reduction::MatrixReducer;
use super::Progress;
use crate::matrix::DistanceMatrix;
use crate::switches::{forced, stats};
use crate::types::{CoefficientT, DiameterIndexT, IndexT, PivotVal, ShortEdge, ValueT};
use crate::utils::{BinomialCoeffTable, UnionFind};
use rustc_hash::FxHashMap;
use std::rc::Rc;
use std::time::Instant;

/// Terms (column, coefficient), latest born column first.
pub(super) type Terms = Rc<[(u32, u8)]>;

/// Multiple of a record: `id << 7 | factor`. 0 is the zero label. docs/adr/0003
/// has the reasons.
pub(super) type Code = u32;
const MAX_IDS: usize = 1 << 25;

/// Groups of up to this many edges of equal length are checked for a shared
/// triangle (docs/adr/0002).
pub(super) const SMALL_CLASS: usize = 32;
/// Most points the pass takes. `one_pass` needs 4 n^2 bytes of address space
/// for its table of labels; only the parts that labelled edges touch are ever
/// backed by memory. `compute_by_links` has no such table and keeps the limit
/// all the same (docs/adr/0003).
const MAX_POINTS: usize = 1 << 15;
/// Most triangles, or tetrahedra, listed at once for edges of one length
/// (docs/adr/0002).
pub(super) const MAX_LISTED: usize = 1 << 25;

#[inline(always)]
fn code(id: u32, factor: u32) -> Code {
    id << 7 | factor
}

/// out = a + k b
fn merge(a: &[(u32, u8)], b: &[(u32, u8)], k: u32, p: u32, out: &mut Vec<(u32, u8)>) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        if j == b.len() || (i < a.len() && a[i].0 > b[j].0) {
            out.push(a[i]);
            i += 1;
        } else if i == a.len() || b[j].0 > a[i].0 {
            out.push((b[j].0, (b[j].1 as u32 * k % p) as u8));
            j += 1;
        } else {
            let c = (a[i].1 as u32 + b[j].1 as u32 * k) % p;
            if c != 0 {
                out.push((a[i].0, c as u8));
            }
            i += 1;
            j += 1;
        }
    }
}

/// The label records and the linear map applied to them. `E` is what carries a
/// label: an edge by its rank, or a triangle.
pub(super) struct Labels<E> {
    pub(super) p: u32,
    pub(super) inv: Vec<u32>,
    /// What a record has become: itself, a multiple of another one, or 0.
    pub(super) now: Vec<Code>,
    /// Its terms, as long as it is itself.
    pub(super) terms: Vec<Terms>,
    none: Terms,
    /// Records by terms scaled to leading coefficient 1.
    by_terms: FxHashMap<Terms, u32>,
    /// Records that have, or had, a term in this column.
    pub(super) holders: Vec<Vec<u32>>,
    /// The carriers of a record with their factors, if they are kept.
    pub(super) edges: Vec<Vec<(E, u8)>>,
    pub(super) keep_edges: bool,
    /// Carriers whose label has become 0, if asked for.
    pub(super) bare: Option<Vec<(E, u8)>>,
    pub(super) buf: Vec<(u32, u8)>,
}

impl<E: Copy> Labels<E> {
    pub(super) fn new(p: u32, inv: Vec<u32>, keep_edges: bool) -> Self {
        Self {
            p,
            inv,
            now: Vec::new(),
            terms: Vec::new(),
            none: Rc::new([]),
            by_terms: FxHashMap::default(),
            holders: Vec::new(),
            edges: Vec::new(),
            keep_edges,
            bare: None,
            buf: Vec::new(),
        }
    }

    #[inline(always)]
    pub(super) fn neg(&self, c: Code) -> Code {
        if c == 0 {
            0
        } else {
            c - (c & 127) + self.p - (c & 127)
        }
    }

    #[inline(always)]
    pub(super) fn find(&mut self, c: Code) -> Code {
        if c == 0 || self.now[(c >> 7) as usize] == code(c >> 7, 1) {
            return c;
        }
        self.find_moved(c)
    }

    #[inline(never)]
    fn find_moved(&mut self, c: Code) -> Code {
        let first = (c >> 7) as usize;
        let (mut id, mut factor) = (first, 1);
        loop {
            let next = self.now[id];
            if next == 0 {
                self.now[first] = 0;
                return 0;
            }
            if (next >> 7) as usize == id {
                break;
            }
            factor = factor * (next & 127) % self.p;
            id = (next >> 7) as usize;
        }
        self.now[first] = code(id as u32, factor);
        code(id as u32, factor * (c & 127) % self.p)
    }

    fn scaled(&self, t: &[(u32, u8)]) -> Terms {
        let k = self.inv[t[0].1 as usize];
        t.iter()
            .map(|&(c, x)| (c, (x as u32 * k % self.p) as u8))
            .collect()
    }

    /// a + k b, both as `find` returns them, left in `buf`.
    pub(super) fn add(&mut self, a: Code, b: Code, k: u32) {
        let mut first = Vec::new();
        let p = self.p;
        if a != 0 {
            merge(&[], &self.terms[(a >> 7) as usize], a & 127, p, &mut first);
        }
        if b == 0 {
            self.buf = first;
        } else {
            let t = &self.terms[(b >> 7) as usize];
            merge(&first, t, (b & 127) * k % p, p, &mut self.buf);
        }
    }

    /// The code of the terms in `buf`; None when the ids have run out.
    pub(super) fn intern(&mut self) -> Option<Code> {
        if self.buf.is_empty() {
            return Some(0);
        }
        let lead = self.buf[0].1 as u32;
        let key = self.scaled(&self.buf);
        if let Some(&id) = self.by_terms.get(&key) {
            let t = self.terms[id as usize][0].1 as usize;
            return Some(code(id, lead * self.inv[t] % self.p));
        }
        let id = self.now.len();
        if id >= MAX_IDS {
            return None;
        }
        for &(c, _) in key.iter() {
            self.holders[c as usize].push(id as u32);
        }
        self.now.push(code(id as u32, 1));
        self.terms.push(key.clone());
        self.by_terms.insert(key, id as u32);
        if self.keep_edges {
            self.edges.push(Vec::new());
        }
        Some(code(id as u32, lead))
    }

    /// b - a for codes as `find` returns them.
    #[inline(always)]
    fn sub(&mut self, b: Code, a: Code) -> Option<Code> {
        if a == b {
            Some(0)
        } else if a == 0 {
            Some(b)
        } else if b == 0 {
            Some(self.neg(a))
        } else {
            self.add(b, a, self.p - 1);
            self.intern()
        }
    }

    pub(super) fn open(&mut self) -> Option<Code> {
        self.buf.clear();
        self.buf.push((self.holders.len() as u32, 1));
        self.holders.push(Vec::new());
        self.intern()
    }

    /// Carriers with a nonzero coefficient in column `c`.
    pub(super) fn support(&self, c: u32) -> Vec<(E, u8)> {
        let mut ids = self.holders[c as usize].clone();
        ids.sort_unstable();
        ids.dedup();
        let mut out = Vec::new();
        for id in ids {
            if self.now[id as usize] != code(id, 1) {
                continue;
            }
            if let Ok(at) = self.terms[id as usize].binary_search_by(|t| c.cmp(&t.0)) {
                let k = self.terms[id as usize][at].1 as u32;
                let e = &self.edges[id as usize];
                out.extend(e.iter().map(|&(r, f)| (r, (f as u32 * k % self.p) as u8)));
            }
        }
        out
    }

    /// Column c = `gone[0].0` dies: with `gone` scaled to coefficient 1 at c,
    /// every label L becomes `L - L[c] * gone`.
    pub(super) fn close(&mut self, gone: &[(u32, u8)]) {
        let p = self.p;
        let gone = self.scaled(gone);
        let c = gone[0].0;
        for id in std::mem::take(&mut self.holders[c as usize]) {
            let i = id as usize;
            if self.now[i] != code(id, 1) {
                continue;
            }
            let old = self.terms[i].clone();
            let Ok(at) = old.binary_search_by(|t| c.cmp(&t.0)) else {
                continue;
            };
            let key = self.scaled(&old);
            self.by_terms.remove(&key);
            let mut new = std::mem::take(&mut self.buf);
            merge(&old, &gone, p - old[at].1 as u32, p, &mut new);
            if new.is_empty() {
                self.now[i] = 0;
                self.terms[i] = self.none.clone();
                if self.keep_edges {
                    let bare = std::mem::take(&mut self.edges[i]);
                    if let Some(all) = &mut self.bare {
                        all.extend(bare);
                    }
                }
                self.buf = new;
                continue;
            }
            let key = self.scaled(&new);
            let (mut stay, mut twin) = (id, None);
            if let Some(&other) = self.by_terms.get(&key) {
                let j = other as usize;
                let mine = new[0].1 as u32 * self.inv[self.terms[j][0].1 as usize] % p;
                // the record with more edges stays, the other points to it
                if self.keep_edges && self.edges[i].len() > self.edges[j].len() {
                    twin = Some((other, self.inv[mine as usize]));
                } else {
                    stay = other;
                    twin = Some((id, mine));
                }
            }
            if stay == id {
                for &(b, _) in &gone[1..] {
                    let has = |t: &[(u32, u8)]| t.binary_search_by(|t| b.cmp(&t.0)).is_ok();
                    if has(&new) && !has(&old) {
                        self.holders[b as usize].push(id);
                    }
                }
                self.terms[i] = new.as_slice().into();
                self.by_terms.insert(key, id);
            }
            if let Some((from, factor)) = twin {
                self.now[from as usize] = code(stay, factor);
                self.terms[from as usize] = self.none.clone();
                if self.keep_edges {
                    let moved = std::mem::take(&mut self.edges[from as usize]);
                    self.edges[stay as usize].extend(
                        moved
                            .iter()
                            .map(|&(r, f)| (r, (f as u32 * factor % p) as u8)),
                    );
                }
            }
            self.buf = new;
        }
    }
}

/// Bit i set where `a[i] != b[i]`, over 64 entries.
#[inline(always)]
fn differ64(a: &[Code], b: &[Code]) -> u64 {
    let (a, b) = (&a[..64], &b[..64]);
    // SAFETY: both slices hold 64 entries, and SSE2 is part of every x86_64.
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::*;
        let mut m = 0u64;
        for i in 0..4 {
            let eq = |k: usize| {
                _mm_cmpeq_epi32(
                    _mm_loadu_si128(a.as_ptr().add(16 * i + 4 * k) as *const _),
                    _mm_loadu_si128(b.as_ptr().add(16 * i + 4 * k) as *const _),
                )
            };
            let e = _mm_packs_epi16(_mm_packs_epi32(eq(0), eq(1)), _mm_packs_epi32(eq(2), eq(3)));
            m |= ((!_mm_movemask_epi8(e) & 0xffff) as u64) << (16 * i);
        }
        m
    }
    // SAFETY: both slices hold 64 entries, and NEON is part of every aarch64.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        use std::arch::aarch64::*;
        const BITS: [u8; 16] = [1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128];
        let bits = vld1q_u8(BITS.as_ptr());
        let mut m = 0u64;
        for i in 0..4 {
            let eq = |k: usize| {
                vceqq_u32(
                    vld1q_u32(a.as_ptr().add(16 * i + 4 * k)),
                    vld1q_u32(b.as_ptr().add(16 * i + 4 * k)),
                )
            };
            // as the packs on x86: the 16 masks of 32-bit lanes become 16 bytes
            let e = vcombine_u8(
                vmovn_u16(vcombine_u16(vmovn_u32(eq(0)), vmovn_u32(eq(1)))),
                vmovn_u16(vcombine_u16(vmovn_u32(eq(2)), vmovn_u32(eq(3)))),
            );
            let ne = vmvnq_u8(e);
            let t = vandq_u8(ne, bits);
            let lo = vaddv_u8(vget_low_u8(t)) as u64;
            let hi = vaddv_u8(vget_high_u8(t)) as u64;
            m |= (lo | (hi << 8)) << (16 * i);
        }
        m
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        (0..64).fold(0, |m, i| m | ((a[i] != b[i]) as u64) << i)
    }
}

/// A hash map from pairs of different points, in either order, to numbers; 0
/// stands for none. Open addressing, at most half full.
pub(super) struct Pairs {
    slots: Vec<(u32, u32)>,
    used: usize,
    shift: u32,
}

impl Pairs {
    pub(super) fn new() -> Self {
        Self {
            slots: vec![(0, 0); 1 << 10],
            used: 0,
            shift: 32 - 10,
        }
    }

    /// Not 0, as the points differ.
    #[inline(always)]
    fn key(a: usize, b: usize) -> u32 {
        (a.min(b) as u32) << 16 | a.max(b) as u32
    }

    #[inline(always)]
    fn home(&self, key: u32) -> usize {
        (key.wrapping_mul(0x9E37_79B1) >> self.shift) as usize
    }

    /// Where the pair is, or where it would go.
    #[inline(always)]
    fn slot(&self, key: u32) -> usize {
        let last = self.slots.len() - 1;
        let mut i = self.home(key);
        while self.slots[i].0 != key && self.slots[i].0 != 0 {
            i = (i + 1) & last;
        }
        i
    }

    #[inline(always)]
    pub(super) fn get(&self, a: usize, b: usize) -> u32 {
        self.slots[self.slot(Self::key(a, b))].1
    }

    pub(super) fn set(&mut self, a: usize, b: usize, x: u32) {
        let key = Self::key(a, b);
        let i = self.slot(key);
        let new = self.slots[i].0 == 0;
        self.slots[i] = (key, x);
        self.used += new as usize;
        if 2 * self.used > self.slots.len() {
            let twice = vec![(0, 0); 2 * self.slots.len()];
            let old = std::mem::replace(&mut self.slots, twice);
            self.shift -= 1;
            for (key, x) in old {
                if key != 0 {
                    let i = self.slot(key);
                    self.slots[i] = (key, x);
                }
            }
        }
    }

    pub(super) fn remove(&mut self, a: usize, b: usize) {
        let last = self.slots.len() - 1;
        let mut hole = self.slot(Self::key(a, b));
        if self.slots[hole].0 == 0 {
            return;
        }
        // what comes after moves up unless it is at home behind the hole
        let mut i = hole;
        loop {
            i = (i + 1) & last;
            let key = self.slots[i].0;
            if key == 0 {
                break;
            }
            if i.wrapping_sub(self.home(key)) & last >= i.wrapping_sub(hole) & last {
                self.slots[hole] = self.slots[i];
                hole = i;
            }
        }
        self.slots[hole] = (0, 0);
        self.used -= 1;
    }
}

/// Which points are joined, and the labels of the joining edges.
pub(super) struct Rows {
    pub(super) words: usize,
    /// Words of `marks` per point.
    top: usize,
    pub(super) near: Vec<u64>,
    /// Joined by an edge whose label was nonzero when last read.
    pub(super) labelled: Vec<u64>,
    /// Nonzero words of `labelled`.
    pub(super) marks: Vec<u64>,
    /// Pairs of the point that have a label.
    counted: Vec<u32>,
    /// Whether that is more than none: a byte a point, read for every edge
    /// (docs/adr/0021).
    pub(super) flag: Vec<u8>,
    /// label(a, b) = -label(b, a); an edge u > v has its coefficient at (v, u).
    /// Empty where the labels are in `few`.
    label: Vec<Code>,
    /// The labels at (v, u), v < u, for a walk that reads few of them.
    few: Pairs,
}

impl Rows {
    /// Rows of `words` words of 64 points each, enough for `n`. `table`: every
    /// pair has a place for its label, so that whole rows can be compared.
    pub(super) fn new(n: usize, words: usize, table: bool) -> Self {
        let top = words.div_ceil(64);
        let mut rows = Self {
            words,
            top,
            near: vec![0; n * words],
            labelled: vec![0; n * words],
            marks: vec![0; n * top],
            counted: vec![0; n],
            flag: vec![0; n],
            label: vec![0; if table { n * words * 64 } else { 0 }],
            few: Pairs::new(),
        };
        // Huge pages behind the rows of bits, not behind the table of labels,
        // most of which is never touched (docs/adr/0014).
        crate::utils::huge_pages(&mut rows.near);
        crate::utils::huge_pages(&mut rows.labelled);
        crate::utils::huge_pages(&mut rows.marks);
        rows
    }

    #[inline(always)]
    fn at(&self, a: usize, b: usize) -> usize {
        a * self.words * 64 + b
    }

    #[inline(always)]
    pub(super) fn join(&mut self, u: usize, v: usize) {
        self.near[u * self.words + (v >> 6)] |= 1 << (v & 63);
        self.near[v * self.words + (u >> 6)] |= 1 << (u & 63);
    }

    pub(super) fn part(&mut self, u: usize, v: usize) {
        self.near[u * self.words + (v >> 6)] &= !(1 << (v & 63));
        self.near[v * self.words + (u >> 6)] &= !(1 << (u & 63));
    }

    #[inline(always)]
    pub(super) fn joined(&self, u: usize, v: usize) -> bool {
        self.near[u * self.words + (v >> 6)] >> (v & 63) & 1 != 0
    }

    #[inline(always)]
    pub(super) fn plain(&self, a: usize) -> bool {
        self.flag[a] == 0
    }

    /// Largest point joined to both.
    #[inline(always)]
    fn apex(&self, u: usize, v: usize) -> Option<usize> {
        let (a, b) = (
            &self.near[u * self.words..][..self.words],
            &self.near[v * self.words..][..self.words],
        );
        (0..self.words).rev().find_map(|w| {
            let m = a[w] & b[w];
            (m != 0).then(|| w * 64 + 63 - m.leading_zeros() as usize)
        })
    }

    fn set(&mut self, u: usize, v: usize, c: Code, minus: Code) {
        if self.label.is_empty() {
            self.few.set(v, u, c);
        }
        for (a, b, c) in [(v, u, c), (u, v, minus)] {
            if !self.label.is_empty() {
                let i = self.at(a, b);
                self.label[i] = c;
            }
            let (w, bit) = (a * self.words + (b >> 6), 1 << (b & 63));
            if self.labelled[w] & bit == 0 {
                self.counted[a] += 1;
                self.flag[a] = 1;
            }
            self.labelled[w] |= bit;
            self.marks[a * self.top + (b >> 12)] |= 1 << (b >> 6 & 63);
        }
    }

    /// The label at (a, b), brought up to date.
    #[inline(always)]
    fn get(&mut self, l: &mut Labels<u32>, a: usize, b: usize) -> Code {
        if self.label.is_empty() {
            return self.get_few(l, a, b);
        }
        let i = self.at(a, b);
        let old = self.label[i];
        let c = l.find(old);
        if c != old {
            self.label[i] = c;
            if c == 0 {
                self.unmark(a, b);
            }
        }
        c
    }

    /// The label of (a, b) has become 0.
    fn drop_label(&mut self, a: usize, b: usize) {
        self.few.remove(a, b);
        self.unmark(a, b);
        self.unmark(b, a);
    }

    fn unmark(&mut self, a: usize, b: usize) {
        let (w, bit) = (a * self.words + (b >> 6), 1 << (b & 63));
        if self.labelled[w] & bit != 0 {
            self.counted[a] -= 1;
            if self.counted[a] == 0 {
                self.flag[a] = 0;
            }
        }
        self.labelled[w] &= !bit;
        if self.labelled[w] == 0 {
            self.marks[a * self.top + (b >> 12)] &= !(1 << (b >> 6 & 63));
        }
    }

    fn get_few(&mut self, l: &mut Labels<u32>, a: usize, b: usize) -> Code {
        if self.labelled[a * self.words + (b >> 6)] >> (b & 63) & 1 == 0 {
            return 0;
        }
        let old = self.few.get(a, b);
        let c = l.find(old);
        if c == 0 {
            self.drop_label(a, b);
        } else if c != old {
            self.few.set(a, b, c);
        }
        if a < b {
            c
        } else {
            l.neg(c)
        }
    }
}

/// An edge of the group at hand. A `class` in this file and in `stars` is a
/// group of edges of equal length, not a class of cohomology.
#[derive(Clone, Copy)]
pub(super) struct ClassEdge {
    pub(super) u: usize,
    pub(super) v: usize,
    pub(super) rank: u32,
    pub(super) pos: Option<usize>,
    pub(super) tree: bool,
}

/// A triangle (e, x) at which the edge e gets its label or a column may die.
/// `separate` takes them in filtration order.
pub(super) struct Event {
    triangle: IndexT,
    edge: usize,
    x: usize,
    fixes_label: bool,
}

struct Bar {
    pos: usize,
    birth: ValueT,
    death: ValueT,
    cocycle: Vec<(u32, u8)>,
}

/// Counters, printed when ASAPH_STATS is set.
#[derive(Default, Debug)]
pub struct Counts {
    /// Edges walked.
    pub walked: u64,
    /// Edges that got a label other than 0.
    pub labelled: u64,
    /// Edges whose triangles `scan` went through.
    pub scanned: u64,
    /// Columns that died.
    pub closed: u64,
    /// Groups of edges of equal length taken by `together`.
    pub classes: u64,
    /// Label records.
    pub ids: usize,
}

pub struct Outcome {
    bars: Vec<Bar>,
    /// Pivot triangle, column and coefficient.
    pub pivots: Vec<(IndexT, PivotVal)>,
    pub counts: Counts,
}

pub(super) struct Walk<'a> {
    pub(super) edges: &'a [ShortEdge],
    columns: &'a [DiameterIndexT],
    binom: &'a BinomialCoeffTable,
    ratio: f32,
    all_pivots: bool,
    cocycles: bool,
    /// How many triangles `together` may still list before the pass gives up
    /// (docs/adr/0002).
    pub(super) budget: usize,
    pub(super) rows: Rows,
    pub(super) labels: Labels<u32>,
    /// For every column its birth edge, by rank, and where its bar goes: its
    /// place in `columns` or, in `run_by_links`, among all edges, longest
    /// first. None if the edge is not in `columns`: it is paired at its own
    /// length, and the column gives no bar.
    opened: Vec<(u32, Option<usize>)>,
    open: usize,
    pub(super) out: Outcome,
    seen: Vec<(Code, Code)>,
    /// The triangles at which a column has died, if asked for.
    pub(super) killers: Option<Vec<[u16; 3]>>,
}

impl Walk<'_> {
    fn triangle(&self, u: usize, v: usize, x: usize) -> IndexT {
        let (hi, lo) = (u.max(x), v.min(x));
        let mid = u + v + x - hi - lo;
        self.binom.get(hi as IndexT, 3) + self.binom.get(mid as IndexT, 2) + lo as IndexT
    }

    /// Coefficient of triangle (u, v, x) in the engine's sign convention.
    fn signed(&self, u: usize, v: usize, x: usize, k: u32) -> CoefficientT {
        let p = self.labels.p;
        (if v < x && x < u { p - k } else { k }) as CoefficientT
    }

    pub(super) fn set_label(&mut self, e: &ClassEdge, c: Code) {
        if c == 0 {
            return;
        }
        self.out.counts.labelled += 1;
        let minus = self.labels.neg(c);
        self.rows.set(e.u, e.v, c, minus);
        if self.labels.keep_edges {
            self.labels.edges[(c >> 7) as usize].push((e.rank, (c & 127) as u8));
        }
    }

    pub(super) fn open_column(&mut self, e: &ClassEdge) -> Option<()> {
        let c = self.labels.open()?;
        self.opened.push((e.rank, e.pos));
        self.open += 1;
        self.set_label(e, c);
        Some(())
    }

    /// The label triangle (e, x) forces on e when e takes it.
    pub(super) fn forced(&mut self, e: &ClassEdge, x: usize) -> Option<Code> {
        let a = self.rows.get(&mut self.labels, e.u, x);
        let b = self.rows.get(&mut self.labels, e.v, x);
        self.labels.sub(b, a)
    }

    /// Adds to `events` the triangles (e, x) at which a column may die once e
    /// has label `own`: those where own + label(u, x) - label(v, x) is not 0.
    /// Of several with the same two labels only the one with the largest x:
    /// what dies there makes the sum 0 at the others.
    fn scan(&mut self, k: usize, e: &ClassEdge, own: Code, events: &mut Vec<Event>) {
        let (u, v, words) = (e.u, e.v, self.rows.words);
        self.out.counts.scanned += 1;
        self.seen.clear();
        let found = |s: &Self, x: usize| Event {
            triangle: s.triangle(u, v, x),
            edge: k,
            x,
            fixes_label: false,
        };
        if own == 0 {
            for t in (0..self.rows.top).rev() {
                let r = &self.rows;
                let mut marked = r.marks[u * r.top + t] | r.marks[v * r.top + t];
                while marked != 0 {
                    let w = t * 64 + 63 - marked.leading_zeros() as usize;
                    marked &= !(1u64 << (w & 63));
                    let r = &self.rows;
                    let (wu, wv) = (u * words + w, v * words + w);
                    let mut m = r.near[wu] & r.near[wv] & (r.labelled[wu] | r.labelled[wv]);
                    if m == 0 {
                        continue;
                    }
                    if !r.label.is_empty() {
                        m &= differ64(&r.label[r.at(u, w * 64)..], &r.label[r.at(v, w * 64)..]);
                    }
                    while m != 0 {
                        let x = w * 64 + 63 - m.leading_zeros() as usize;
                        m &= !(1u64 << (x & 63));
                        let a = self.rows.get(&mut self.labels, u, x);
                        let b = self.rows.get(&mut self.labels, v, x);
                        if a != b && !self.seen.contains(&(a, b)) {
                            self.seen.push((a, b));
                            events.push(found(self, x));
                        }
                    }
                }
            }
            return;
        }
        for w in (0..words).rev() {
            let r = &self.rows;
            let (wu, wv) = (u * words + w, v * words + w);
            let mut m = r.near[wu] & r.near[wv];
            let mut bare = m & !(r.labelled[wu] | r.labelled[wv]);
            while m != 0 {
                let x = w * 64 + 63 - m.leading_zeros() as usize;
                let (a, b) = if bare >> (x & 63) & 1 != 0 {
                    m &= !bare;
                    bare = 0;
                    (0, 0)
                } else {
                    m &= !(1u64 << (x & 63));
                    (
                        self.rows.get(&mut self.labels, u, x),
                        self.rows.get(&mut self.labels, v, x),
                    )
                };
                if self.seen.contains(&(a, b)) {
                    continue;
                }
                self.seen.push((a, b));
                let zero = if a == 0 {
                    b == own
                } else if b == 0 {
                    self.labels.neg(a) == own
                } else {
                    self.sum(own, a, b);
                    self.labels.buf.is_empty()
                };
                if !zero {
                    events.push(found(self, x));
                }
            }
        }
    }

    /// own + a - b, left in `labels.buf`.
    fn sum(&mut self, own: Code, a: Code, b: Code) {
        self.labels.add(own, a, 1);
        if b != 0 {
            let l = &mut self.labels;
            let first = std::mem::take(&mut l.buf);
            let k = l.p - (b & 127);
            merge(&first, &l.terms[(b >> 7) as usize], k, l.p, &mut l.buf);
        }
    }

    /// If any column meets triangle (u, v, x), the latest born one dies there.
    pub(super) fn settle(&mut self, u: usize, v: usize, x: usize, death: ValueT) {
        let own = self.rows.get(&mut self.labels, v, u);
        let a = self.rows.get(&mut self.labels, u, x);
        let b = self.rows.get(&mut self.labels, v, x);
        self.sum(own, a, b);
        let Some(&(c, k)) = self.labels.buf.first() else {
            return;
        };
        let gone = std::mem::take(&mut self.labels.buf);
        if let Some(all) = &mut self.killers {
            let mut t = [u as u16, v as u16, x as u16];
            t.sort_unstable();
            all.push(t);
        }
        let (rank, pos) = self.opened[c as usize];
        if let Some(pos) = pos {
            let birth = self.edges[rank as usize].get_diameter();
            if death > birth * self.ratio {
                let cocycle = if self.cocycles {
                    self.labels.support(c)
                } else {
                    Vec::new()
                };
                self.out.bars.push(Bar {
                    pos,
                    birth,
                    death,
                    cocycle,
                });
            }
            let k = self.signed(u, v, x, k as u32);
            self.out
                .pivots
                .push((self.triangle(u, v, x), PivotVal::new(pos, k)));
        }
        self.labels.close(&gone);
        // edges that lost their label leave the rows
        if let Some(bare) = &mut self.labels.bare {
            for (rank, _) in bare.drain(..) {
                let (u, v) = self.edges[rank as usize].ends();
                self.rows.drop_label(u, v);
            }
        }
        self.open -= 1;
        self.out.counts.closed += 1;
    }

    fn take_apex(&mut self, e: &ClassEdge, w: usize) {
        if let (true, Some(pos)) = (self.all_pivots, e.pos) {
            let k = self.signed(e.u, e.v, w, 1);
            let t = self.triangle(e.u, e.v, w);
            self.out.pivots.push((t, PivotVal::new(pos, k)));
        }
    }

    /// H1 at edges of one length of which no two are in one triangle. An edge
    /// that closes a loop without a triangle opens a column; the first triangle
    /// of any other edge fixes its label, and at the later ones columns may
    /// die. All this in filtration order.
    pub(super) fn separate(&mut self, class: &[ClassEdge], events: &mut Vec<Event>) -> Option<()> {
        let death = self.edges[class[0].rank as usize].get_diameter();
        for e in class {
            if !e.tree && self.rows.apex(e.u, e.v).is_none() {
                self.open_column(e)?;
            }
        }
        events.clear();
        for (k, e) in class.iter().enumerate() {
            if e.tree {
                continue;
            }
            let Some(w) = self.rows.apex(e.u, e.v) else {
                continue;
            };
            let own = self.forced(e, w)?;
            if own == 0 && self.rows.plain(e.u) && self.rows.plain(e.v) {
                self.take_apex(e, w);
                continue;
            }
            events.push(Event {
                triangle: self.triangle(e.u, e.v, w),
                edge: k,
                x: w,
                fixes_label: true,
            });
            self.scan(k, e, own, events);
        }
        if class.len() > 1 {
            events.sort_unstable_by(|a, b| {
                b.triangle
                    .cmp(&a.triangle)
                    .then(b.fixes_label.cmp(&a.fixes_label))
            });
        }
        for ev in events.iter() {
            let e = &class[ev.edge];
            if ev.fixes_label {
                let own = self.forced(e, ev.x)?;
                self.set_label(e, own);
                self.take_apex(e, ev.x);
            } else {
                self.settle(e.u, e.v, ev.x, death);
            }
        }
        Some(())
    }

    /// Edges of one length with triangles in common: every edge that closes a
    /// loop opens a column, and every triangle is looked at.
    pub(super) fn together(&mut self, class: &[ClassEdge]) -> Option<()> {
        let death = self.edges[class[0].rank as usize].get_diameter();
        let mut list: Vec<(IndexT, u16, u16, u16)> = Vec::new();
        for e in class {
            if !e.tree {
                self.open_column(e)?;
            }
            for w in 0..self.rows.words {
                let r = &self.rows;
                let mut m = r.near[e.u * r.words + w] & r.near[e.v * r.words + w];
                while m != 0 {
                    let x = w * 64 + m.trailing_zeros() as usize;
                    m &= m - 1;
                    list.push((self.triangle(e.u, e.v, x), e.u as u16, e.v as u16, x as u16));
                }
            }
            if list.len() > self.budget.min(MAX_LISTED) {
                return None;
            }
        }
        self.budget -= list.len();
        list.sort_unstable_by_key(|t| std::cmp::Reverse(t.0));
        list.dedup_by_key(|t| t.0);
        for (_, u, v, x) in list {
            self.settle(u as usize, v as usize, x as usize, death);
        }
        Some(())
    }

    /// Does some triangle contain two edges of the class?
    pub(super) fn shares(&self, class: &[ClassEdge]) -> bool {
        class.iter().enumerate().any(|(i, a)| {
            class[..i].iter().any(|b| {
                let (x, y) = if a.u == b.u {
                    (a.v, b.v)
                } else if a.u == b.v {
                    (a.v, b.u)
                } else if a.v == b.u {
                    (a.u, b.v)
                } else if a.v == b.v {
                    (a.u, b.u)
                } else {
                    return false;
                };
                self.rows.joined(x, y)
            })
        })
    }

    fn run(&mut self, n: usize, always_together: bool) -> Option<()> {
        let (edges, columns) = (self.edges, self.columns);
        let mut left = columns.len();
        let mut parts = n;
        let mut sets = UnionFind::new(n as IndexT);
        let mut class: Vec<ClassEdge> = Vec::new();
        let mut events = Vec::new();
        let mut i = 0;
        while i < edges.len() {
            if self.open == 0 && parts == 1 && !self.all_pivots {
                // nothing is open and every edge up to the next listed one is
                // paired at its own length
                if left == 0 {
                    break;
                }
                let next = columns[left - 1].get_diameter();
                let to = i + edges[i..].partition_point(|e| e.get_diameter() < next);
                for e in &edges[i..to] {
                    let (u, v) = e.ends();
                    self.rows.join(u, v);
                }
                i = to;
            }
            let length = edges[i].get_diameter();
            class.clear();
            let mut dull = !self.all_pivots;
            while i < edges.len() && edges[i].get_diameter() == length {
                let index = edges[i].get_index();
                let (u, v) = edges[i].ends();
                let tree = parts > 1 && {
                    let (a, b) = (sets.find(u as IndexT), sets.find(v as IndexT));
                    if a != b {
                        sets.link(a, b);
                        parts -= 1;
                    }
                    a != b
                };
                let listed = left > 0 && columns[left - 1].get_index() == index;
                left -= listed as usize;
                dull &= !listed && self.rows.plain(u) && self.rows.plain(v);
                class.push(ClassEdge {
                    u,
                    v,
                    rank: i as u32,
                    pos: listed.then_some(left),
                    tree,
                });
                self.rows.join(u, v);
                i += 1;
            }
            self.out.counts.walked += class.len() as u64;
            if dull {
                continue;
            }
            let shared = always_together
                || class.len() > SMALL_CLASS
                || (class.len() > 1 && self.shares(&class));
            if shared {
                self.out.counts.classes += 1;
                self.together(&class)?;
            } else {
                self.separate(&class, &mut events)?;
            }
        }
        if left > 0 {
            return None;
        }
        self.finish()
    }

    /// The columns still open are the infinite bars.
    pub(super) fn finish(&mut self) -> Option<()> {
        for c in 0..self.opened.len() {
            let (rank, pos) = self.opened[c];
            let alive = self.labels.holders[c].iter().any(|&id| {
                self.labels.now[id as usize] == code(id, 1)
                    && self.labels.terms[id as usize]
                        .binary_search_by(|t| (c as u32).cmp(&t.0))
                        .is_ok()
            });
            if !alive {
                continue;
            }
            self.out.bars.push(Bar {
                pos: pos?,
                birth: self.edges[rank as usize].get_diameter(),
                death: f32::INFINITY,
                cocycle: if self.cocycles {
                    self.labels.support(c as u32)
                } else {
                    Vec::new()
                },
            });
        }
        self.out.counts.ids = self.labels.now.len();
        self.out.bars.sort_unstable_by_key(|b| b.pos);
        Some(())
    }
}

/// Whether one pass can take these edges. If so, the sum over the edges of how
/// many there are of the same length, for `CROWDED`.
///
/// None if there is no edge, if the prime is above 127, if there are fewer than
/// 3 or more than MAX_POINTS points, if a length is infinite or smaller than
/// the one before it, or if groups of more than SMALL_CLASS edges could bring
/// too many triangles, counted as edges times n: one group more than
/// MAX_LISTED, or all of them together more than both 16 * MAX_LISTED and
/// `edges.len() / 16 * n`.
pub(super) fn applies(edges: &[ShortEdge], n: usize, modulus: CoefficientT) -> Option<usize> {
    let threads = if forced("ASAPH_APPLIES_SEQ").unwrap_or(false) {
        1
    } else {
        crate::switches::prep_threads(edges.len())
    };
    applies_on(edges, n, modulus, threads)
}

/// `applies` with the number of threads that look at the edges, in blocks of
/// about the same size. What comes out is the same for any number of them
/// (docs/adr/0017).
fn applies_on(
    edges: &[ShortEdge],
    n: usize,
    modulus: CoefficientT,
    threads: usize,
) -> Option<usize> {
    if !(2..=127).contains(&modulus) || !(3..=MAX_POINTS).contains(&n) || edges.is_empty() {
        return None;
    }
    let most = (16 * MAX_LISTED).max(edges.len() / 16 * n);
    #[cfg(feature = "parallel")]
    let parts: Vec<Groups> = if threads > 1 {
        use rayon::prelude::*;
        edges
            .par_chunks(edges.len().div_ceil(threads))
            .map(|block| groups_of(block, n))
            .collect()
    } else {
        // Not through rayon: one block too would start the threads of its pool.
        vec![groups_of(edges, n)]
    };
    #[cfg(not(feature = "parallel"))]
    let parts: Vec<Groups> = {
        let _ = threads;
        vec![groups_of(edges, n)]
    };
    // The groups that reach from one block into the next are put together
    // here, in the order of the edges.
    let (mut equal, mut listed, mut over) = (0usize, 0usize, false);
    let mut carry = (parts[0].first, parts[0].first_len);
    for (index, part) in parts.iter().enumerate() {
        if !part.ok {
            return None;
        }
        equal += part.equal;
        listed += part.listed;
        over |= part.over;
        if index > 0 {
            if carry.0 == part.first {
                carry.1 += part.first_len;
            } else {
                if carry.0.partial_cmp(&part.first) != Some(std::cmp::Ordering::Less) {
                    return None;
                }
                close_group(carry.1, n, &mut equal, &mut listed, &mut over);
                carry = (part.first, part.first_len);
            }
        }
        if !part.single {
            close_group(carry.1, n, &mut equal, &mut listed, &mut over);
            carry = (part.last, part.last_len);
        }
    }
    close_group(carry.1, n, &mut equal, &mut listed, &mut over);
    if over || listed > most {
        return None;
    }
    let last = edges.last()?.get_diameter();
    last.is_finite().then_some(equal)
}

/// The groups of equal length of a block of edges: the first and the last
/// group, which may go on in the blocks beside it, and what the groups
/// between them give.
struct Groups {
    ok: bool,
    single: bool,
    first: ValueT,
    first_len: usize,
    last: ValueT,
    last_len: usize,
    equal: usize,
    listed: usize,
    over: bool,
}

/// The groups of equal length of a block that is not empty. `ok` is false
/// where a length is not larger than the one before it.
fn groups_of(block: &[ShortEdge], n: usize) -> Groups {
    let (mut ok, mut over, mut closed) = (true, false, 0usize);
    let (mut equal, mut listed) = (0usize, 0usize);
    let (mut first_len, mut from) = (0usize, 0usize);
    for i in 1..block.len() {
        let (a, b) = (block[i - 1].get_diameter(), block[i].get_diameter());
        if a == b {
            continue;
        }
        if a.partial_cmp(&b) != Some(std::cmp::Ordering::Less) {
            ok = false;
            break;
        }
        let group = i - from;
        if closed > 0 {
            if group > SMALL_CLASS {
                listed += group * n;
                if group * n > MAX_LISTED {
                    over = true;
                }
            }
            equal += group * group;
        } else {
            first_len = group;
        }
        closed += 1;
        from = i;
    }
    Groups {
        ok,
        single: closed == 0,
        first: block[0].get_diameter(),
        first_len: if closed == 0 { block.len() } else { first_len },
        last: block[block.len() - 1].get_diameter(),
        last_len: block.len() - from,
        equal,
        listed,
        over,
    }
}

/// What a group of `group` edges that ends here adds to the sums of
/// `applies_on`.
fn close_group(group: usize, n: usize, equal: &mut usize, listed: &mut usize, over: &mut bool) {
    if group > SMALL_CLASS {
        *listed += group * n;
        if group * n > MAX_LISTED {
            *over = true;
        }
    }
    *equal += group * group;
}

impl<M: DistanceMatrix> MatrixReducer<'_, M> {
    /// Reduce dimension 1 in one pass. `columns` is every edge that closes a
    /// loop, longest first; edges paired at their own length may be missing
    /// unless `all_pivots`. None when the input is left to the column
    /// reduction.
    pub fn one_pass(
        &self,
        columns: &[DiameterIndexT],
        all_pivots: bool,
        cocycles: bool,
        always_together: bool,
    ) -> Option<Outcome> {
        let edges = self.sorted_edges.as_deref()?;
        let n = self.n as usize;
        if self.ratio < 1.0 || columns.is_empty() {
            return None;
        }
        self.applies?;
        let mut walk = self.walk(edges, columns, all_pivots, cocycles, n.div_ceil(64), true);
        walk.run(n, always_together)?;
        Some(walk.out)
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn walk<'a>(
        &'a self,
        edges: &'a [ShortEdge],
        columns: &'a [DiameterIndexT],
        all_pivots: bool,
        cocycles: bool,
        words: usize,
        table: bool,
    ) -> Walk<'a> {
        let inv = self
            .multiplicative_inverse
            .iter()
            .map(|&x| x as u32)
            .collect();
        Walk {
            edges,
            columns,
            binom: self.binomial_coeff,
            ratio: self.ratio,
            all_pivots,
            cocycles,
            budget: (edges.len() * 8).max(1 << 20),
            rows: Rows::new(self.n as usize, words, table),
            labels: Labels::new(self.modulus as u32, inv, cocycles),
            opened: Vec::new(),
            open: 0,
            out: Outcome {
                bars: Vec::new(),
                pivots: Vec::new(),
                counts: Counts::default(),
            },
            seen: Vec::new(),
            killers: None,
        }
    }

    /// Append the bars and cocycles, in column order, as the column reduction
    /// writes them.
    pub fn report_one_pass(
        &self,
        outcome: &mut Outcome,
        births_and_deaths: &mut Vec<ValueT>,
        cocycles: &mut Vec<Vec<i32>>,
    ) {
        let edges = self.sorted_edges.as_deref().map_or(&[][..], |e| e);
        for bar in &mut outcome.bars {
            births_and_deaths.push(bar.birth);
            births_and_deaths.push(bar.death);
            if bar.cocycle.is_empty() {
                continue;
            }
            bar.cocycle.sort_unstable();
            let mut flat = Vec::with_capacity(3 * bar.cocycle.len());
            for &(rank, k) in &bar.cocycle {
                let (u, v) = edges[rank as usize].ends();
                flat.extend([u as i32, v as i32, k as i32]);
            }
            cocycles.push(flat);
        }
    }

    /// Dimension 1 by `one_pass`, where the next dimension needs its pivots (up
    /// to dimension 2 `compute_by_links` comes first); false, with nothing
    /// changed, when it is left to the column reduction, as
    /// ASAPH_ONE_PASS_H1=0 asks for.
    #[allow(clippy::too_many_arguments)]
    pub fn compute_pairs_in_one_pass(
        &self,
        columns: &[DiameterIndexT],
        pivots: &mut FxHashMap<IndexT, PivotVal>,
        births_and_deaths: &mut Vec<ValueT>,
        cocycles: &mut Vec<Vec<i32>>,
        do_cocycles: bool,
        all_pivots: bool,
        progress: Option<&Progress>,
    ) -> bool {
        if !forced("ASAPH_ONE_PASS_H1").unwrap_or(true) {
            return false;
        }
        let started = Instant::now();
        let Some(mut done) = self.one_pass(columns, all_pivots, do_cocycles, false) else {
            return false;
        };
        self.report_one_pass(&mut done, births_and_deaths, cocycles);
        pivots.reserve(done.pivots.len());
        pivots.extend(done.pivots.drain(..));
        if stats() {
            eprintln!(
                "PASSSTATS dim=1 s={:.3} columns={} {:?}",
                started.elapsed().as_secs_f64(),
                columns.len(),
                done.counts
            );
        }
        if let Some(tell) = progress.filter(|_| !columns.is_empty()) {
            tell(columns.len(), columns.len(), "Completed H1 computation");
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix::DenseDistanceMatrix;
    use crate::testing::bits;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::sync::Arc;
    use std::time::Duration;

    /// Bars, cocycles and pivots.
    type Flat = (Vec<u32>, Vec<Vec<i32>>, Vec<(IndexT, usize, CoefficientT)>);

    /// Three ways to the same answer: classes of equal length taken edge by
    /// edge where possible, always taken together, and the column reduction.
    /// Random, heavily tied, sparse and circular inputs.
    #[test]
    fn one_pass_agrees_with_the_column_reduction() {
        let mut rng = StdRng::seed_from_u64(11);
        let (mut bars, mut runs) = (0, 0);
        for round in 0..900 {
            let n = rng.gen_range(4..60usize);
            let angle: Vec<f32> = (0..n)
                .map(|_| rng.gen_range(0.0..std::f32::consts::TAU))
                .collect();
            let mut d = Vec::new();
            for u in 1..n {
                for v in 0..u {
                    d.push(match round % 5 {
                        0 => rng.gen_range(0.1f32..2.0),
                        1 => rng.gen_range(1..5) as f32,
                        2 if rng.gen_bool(0.3) => f32::INFINITY,
                        3 => ((angle[u] - angle[v]) / 2.0).sin().abs() + rng.gen_range(0.0..0.2),
                        _ => rng.gen_range(1..150) as f32 / 8.0,
                    });
                }
            }
            let m = DenseDistanceMatrix::from_lower_triangle(d).unwrap();
            let threshold = [0.9f32, 2.0, 9.0, 100.0][round / 5 % 4];
            let p = [2, 3, 47][round % 3] as CoefficientT;
            let edges = m.short_edges_under_threshold(threshold).unwrap();
            let mut sets = UnionFind::new(n as IndexT);
            let mut columns = Vec::new();
            for e in &edges {
                let (u, v) = e.ends();
                let (a, b) = (sets.find(u as IndexT), sets.find(v as IndexT));
                if a == b {
                    columns.push(DiameterIndexT::from(*e));
                } else {
                    sets.link(a, b);
                }
            }
            columns.reverse();
            if columns.is_empty() {
                continue;
            }
            let binom = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
            let applies = applies(&edges, n, p);
            let edges = Some(Arc::new(edges));
            let r = MatrixReducer::new(&m, threshold, 1.0, p, &binom, edges, applies);
            let sorted = |mut pivots: Vec<(IndexT, PivotVal)>| -> Vec<_> {
                pivots.sort_unstable_by_key(|x| x.0);
                pivots
                    .iter()
                    .map(|(t, v)| (*t, v.pos(), v.coeff()))
                    .collect()
            };
            let pass = |together| -> Flat {
                let mut o = r.one_pass(&columns, true, true, together).unwrap();
                let (mut b, mut c) = (Vec::new(), Vec::new());
                r.report_one_pass(&mut o, &mut b, &mut c);
                (bits(&b), c, sorted(o.pivots))
            };
            let one_pass = pass(false);
            assert_eq!(one_pass, pass(true), "{round}");
            // `compute_pairs` reduces column by column
            let mut map = FxHashMap::default();
            let (mut b, mut c) = (Vec::new(), Vec::new());
            r.compute_pairs(
                &columns,
                &mut map,
                1,
                None,
                Duration::from_secs(1),
                &mut b,
                &mut c,
                true,
                false,
            );
            let by_columns = (bits(&b), c, sorted(map.into_iter().collect()));
            assert_eq!(one_pass, by_columns, "{round}");
            bars += b.len() / 2;
            runs += 1;
        }
        assert!(runs > 700 && bars > 5_000, "{runs} {bars}");
    }

    /// `applies` gives the same answer for any number of threads.
    #[test]
    fn applies_does_not_depend_on_the_threads() {
        let mut rng = StdRng::seed_from_u64(5);
        let mut taken = 0;
        for round in 0..300 {
            let points = rng.gen_range(3..60usize);
            // kinds 0 and 3 have few lengths: their groups of equal length are
            // longer than the blocks the threads get
            let lengths: Vec<f32> = (0..points * (points - 1) / 2)
                .map(|_| match round % 4 {
                    0 => rng.gen_range(1..4) as f32,
                    1 => rng.gen_range(1..40) as f32 / 8.0,
                    2 => rng.gen_range(0.1f32..2.0),
                    _ => rng.gen_range(1..3) as f32,
                })
                .collect();
            let m = DenseDistanceMatrix::from_lower_triangle(lengths).unwrap();
            let threshold = [f32::INFINITY, 1.5, 2.5][round % 3];
            let edges = m.short_edges_under_threshold(threshold).unwrap();
            // every third round asks for the most points there are, which makes
            // the groups of equal length too large for the pass
            let n = if round % 3 == 2 { MAX_POINTS } else { points };
            let want = applies_on(&edges, n, 2, 1);
            taken += want.is_some() as usize;
            for threads in [2, 3, 4, 7, 16] {
                assert_eq!(applies_on(&edges, n, 2, threads), want, "{round} {threads}");
            }
        }
        assert!(taken > 150, "{taken}");
    }
}
