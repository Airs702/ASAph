//! H1 and H2 in one pass over the edges, star by star. docs/METHOD.md explains
//! the method, and why bars and cocycles are those of the column reduction;
//! docs/adr/0001 says why they have to be. Here is what the names in this file
//! stand for.
//!
//! A new edge (u, v) brings the triangles (u, v, x), x a point joined to both,
//! and the tetrahedra (u, v, w, x), (w, x) an edge between two such points: its
//! star. The graph of these points and edges is the link L of (u, v), a
//! connected component of it a part. H1 and H2 stand for dimension 1 and 2. A
//! column is a class of cohomology with its cocycle, which is the reduced
//! column of the column reduction; it is open as long as the class lives. A
//! `class` in the code is a group of edges of one length. Every triangle
//! carries a label: for each H2 column still open its coefficient there, as
//! edges do for H1 (`one_pass`). With z(a, b, c) for the labels, alternating in
//! a, b, c, and
//!
//!   f(x) = z(v, u, x),   g(w, x) = z(v, w, x) - z(u, w, x),
//!
//! no open column meets (u, v, w, x) if f(x) = f(w) + g(w, x).
//!
//! That the cocycles are those of the column reduction depends on two things.
//! For the columns already open f is 0 at the highest point of every part of L:
//! its triangle is the first of that part in the filtration. And where a column
//! dies the tetrahedra of the star are taken in filtration order (`in_order`).
//! Without cocycles f may be shifted on each part; the bars stay the same. What
//! is done with edges of equal length stands at `several`.
//!
//! Skipping whole stars and the search for a point joined to all others follow
//! PCPH (Arithro Choudhury, MIT). Labels shared by equal vectors: Boissonnat,
//! Dey & Maria, "The compressed annotation matrix" (2013).

use super::one_pass::{
    ClassEdge, Code, Event, Labels, Outcome, Pairs, Rows, Walk, MAX_LISTED, SMALL_CLASS,
};
use super::reduction::MatrixReducer;
use super::Progress;
use crate::matrix::DistanceMatrix;
use crate::switches;
use crate::types::{IndexT, ShortEdge, ValueT};
use crate::utils::UnionFind;
use std::time::{Duration, Instant};

/// Points of a triangle, smallest first.
type Tri = [u16; 3];

const NONE: u16 = u16::MAX;

/// Where the edges have on average more than this many of their own length,
/// listing the groups is taken to cost more than the column reduction
/// (docs/adr/0002).
const CROWDED: usize = 16;

#[inline(always)]
fn bit(r: &[u64], x: usize) -> bool {
    r[x >> 6] >> (x & 63) & 1 != 0
}

#[inline(always)]
fn highest(r: &[u64]) -> Option<usize> {
    (0..r.len())
        .rev()
        .find(|&j| r[j] != 0)
        .map(|j| j * 64 + 63 - r[j].leading_zeros() as usize)
}

#[inline(always)]
fn count(r: &[u64]) -> usize {
    r.iter().map(|w| w.count_ones() as usize).sum()
}

/// Runs the body for every point of a set, smallest first. A macro, so that the
/// body may use all of `self`, the set included: a word of it is copied before
/// the body runs.
macro_rules! each {
    ($set:expr, $x:ident, $body:block) => {
        for j in 0..$set.len() {
            let mut b = $set[j];
            while b != 0 {
                let $x = j * 64 + b.trailing_zeros() as usize;
                b &= b - 1;
                $body
            }
        }
    };
}

/// The same, largest first.
macro_rules! each_down {
    ($set:expr, $x:ident, $body:block) => {
        for j in (0..$set.len()).rev() {
            let mut b = $set[j];
            while b != 0 {
                let $x = j * 64 + 63 - b.leading_zeros() as usize;
                b &= !(1u64 << ($x & 63));
                $body
            }
        }
    };
}

/// What `look` says of the link of an edge (u, v). A pair (u, w) or (v, w), w
/// in the link, is marked if some triangle over it has a label. A `Bare` or
/// `Marked` link is left open: what happens there is found out later.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Link {
    Empty,
    /// Connected, and no pair is marked.
    Quiet,
    /// No pair is marked, but the link was not seen to be connected.
    Bare,
    /// Some pair is marked. Whether the link is connected was not looked at.
    Marked,
}

struct Scratch {
    link: Vec<u64>,
    have: Vec<u64>,
    left: Vec<u64>,
}

/// A few words of a row of bits in one register: one word, two with NEON or
/// four with AVX2. Written with intrinsics, because the compiler turns short
/// loops of known length into one instruction per word (docs/adr/0008).
///
/// # Safety
/// The processor must have the instructions of the type that implements it.
trait Lane: Copy {
    const WORDS: usize;
    unsafe fn zero() -> Self;
    unsafe fn at(row: &[u64], j: usize) -> Self;
    unsafe fn put(self, row: &mut [u64], j: usize);
    unsafe fn and(self, other: Self) -> Self;
    unsafe fn or(self, other: Self) -> Self;
    /// self and not other
    unsafe fn without(self, other: Self) -> Self;
    unsafe fn is_zero(self) -> bool;
}

impl Lane for u64 {
    const WORDS: usize = 1;
    #[inline(always)]
    unsafe fn zero() -> Self {
        0
    }
    #[inline(always)]
    unsafe fn at(row: &[u64], j: usize) -> Self {
        row[j]
    }
    #[inline(always)]
    unsafe fn put(self, row: &mut [u64], j: usize) {
        row[j] = self;
    }
    #[inline(always)]
    unsafe fn and(self, other: Self) -> Self {
        self & other
    }
    #[inline(always)]
    unsafe fn or(self, other: Self) -> Self {
        self | other
    }
    #[inline(always)]
    unsafe fn without(self, other: Self) -> Self {
        self & !other
    }
    #[inline(always)]
    unsafe fn is_zero(self) -> bool {
        self == 0
    }
}

/// Four words, with AVX2.
#[cfg(target_arch = "x86_64")]
impl Lane for std::arch::x86_64::__m256i {
    const WORDS: usize = 4;
    #[inline(always)]
    unsafe fn zero() -> Self {
        std::arch::x86_64::_mm256_setzero_si256()
    }
    #[inline(always)]
    unsafe fn at(row: &[u64], j: usize) -> Self {
        let four = &row[j..j + 4];
        std::arch::x86_64::_mm256_loadu_si256(four.as_ptr() as *const Self)
    }
    #[inline(always)]
    unsafe fn put(self, row: &mut [u64], j: usize) {
        let four = &mut row[j..j + 4];
        std::arch::x86_64::_mm256_storeu_si256(four.as_mut_ptr() as *mut Self, self)
    }
    #[inline(always)]
    unsafe fn and(self, other: Self) -> Self {
        std::arch::x86_64::_mm256_and_si256(self, other)
    }
    #[inline(always)]
    unsafe fn or(self, other: Self) -> Self {
        std::arch::x86_64::_mm256_or_si256(self, other)
    }
    #[inline(always)]
    unsafe fn without(self, other: Self) -> Self {
        std::arch::x86_64::_mm256_andnot_si256(other, self)
    }
    #[inline(always)]
    unsafe fn is_zero(self) -> bool {
        std::arch::x86_64::_mm256_testz_si256(self, self) == 1
    }
}

/// Two words, with NEON.
#[cfg(target_arch = "aarch64")]
impl Lane for std::arch::aarch64::uint64x2_t {
    const WORDS: usize = 2;
    #[inline(always)]
    unsafe fn zero() -> Self {
        std::arch::aarch64::vdupq_n_u64(0)
    }
    #[inline(always)]
    unsafe fn at(row: &[u64], j: usize) -> Self {
        let two = &row[j..j + 2];
        std::arch::aarch64::vld1q_u64(two.as_ptr())
    }
    #[inline(always)]
    unsafe fn put(self, row: &mut [u64], j: usize) {
        let two = &mut row[j..j + 2];
        std::arch::aarch64::vst1q_u64(two.as_mut_ptr(), self)
    }
    #[inline(always)]
    unsafe fn and(self, other: Self) -> Self {
        std::arch::aarch64::vandq_u64(self, other)
    }
    #[inline(always)]
    unsafe fn or(self, other: Self) -> Self {
        std::arch::aarch64::vorrq_u64(self, other)
    }
    #[inline(always)]
    unsafe fn without(self, other: Self) -> Self {
        std::arch::aarch64::vbicq_u64(self, other)
    }
    #[inline(always)]
    unsafe fn is_zero(self) -> bool {
        // no reduction of 64 bits: that of the four halves is zero exactly
        // when both words are
        std::arch::aarch64::vmaxvq_u32(std::arch::aarch64::vreinterpretq_u32_u64(self)) == 0
    }
}

/// `$body` for every lane of a row; `$j` is its first word.
macro_rules! lanes {
    ($lane:ident, $words:expr, $j:ident, $body:block) => {
        for i in 0..$words / $lane::WORDS {
            let $j = i * $lane::WORDS;
            $body
        }
    };
}

/// Does the test hold for some lane? No closure: one would be compiled without
/// the registers of the function around it.
macro_rules! some_lane {
    ($lane:ident, $words:expr, $j:ident, $test:expr) => {{
        let (mut i, end) = (0, $words / $lane::WORDS);
        while i < end {
            let $j = i * $lane::WORDS;
            if $test {
                break;
            }
            i += 1;
        }
        i < end
    }};
}

/// Puts the link of (u, v) into `s.link` and says of what kind it is. `plane`
/// holds the marked pairs, None if there are none at u and v. A link counts as
/// connected when a search of at most 24 steps has covered it; else it is
/// `Bare`, and searched in full later (docs/adr/0008).
///
/// # Safety
/// The processor must have the instructions of `L`.
#[inline(always)]
unsafe fn look<L: Lane>(
    words: usize,
    near: &[u64],
    plane: Option<&[u64]>,
    u: usize,
    v: usize,
    s: &mut Scratch,
) -> Link {
    let row = |a: usize| &near[a * words..][..words];
    let l = &mut s.link[..words];
    let (a, b) = (row(u), row(v));
    let mut any = L::zero();
    lanes!(L, words, j, {
        let x = L::at(a, j).and(L::at(b, j));
        x.put(l, j);
        any = any.or(x);
    });
    if any.is_zero() {
        return Link::Empty;
    }
    if let Some(plane) = plane {
        let (p, q) = (&plane[u * words..][..words], &plane[v * words..][..words]);
        let mut m = L::zero();
        lanes!(L, words, j, {
            m = m.or(L::at(l, j).and(L::at(p, j).or(L::at(q, j))));
        });
        if !m.is_zero() {
            return Link::Marked;
        }
    }
    let first = |r: &[u64]| {
        let mut j = 0;
        while r[j] == 0 {
            j += 1;
        }
        j * 64 + r[j].trailing_zeros() as usize
    };
    // a point is in its own row, so it leaves `left` with its neighbours
    let (have, left) = (&mut s.have[..words], &mut s.left[..words]);
    let r = row(first(l));
    let mut out = L::zero();
    lanes!(L, words, j, {
        let (x, r) = (L::at(l, j), L::at(r, j));
        let rest = x.without(r);
        x.and(r).put(have, j);
        rest.put(left, j);
        out = out.or(rest);
    });
    for _ in 0..24 {
        if out.is_zero() {
            return Link::Quiet;
        }
        let r = row(first(left));
        if !some_lane!(L, words, j, !L::at(r, j).and(L::at(have, j)).is_zero()) {
            return Link::Bare;
        }
        out = L::zero();
        lanes!(L, words, j, {
            let r = L::at(r, j);
            let rest = L::at(left, j).without(r);
            L::at(have, j).or(L::at(l, j).and(r)).put(have, j);
            rest.put(left, j);
            out = out.or(rest);
        });
    }
    Link::Bare
}

/// The edges still to come, and what an edge is looked up in.
struct Ahead<'a> {
    edges: &'a [ShortEdge],
    /// H1 is all that is asked for.
    first_only: bool,
    near: &'a mut [u64],
    /// H1: the pairs with a label.
    labelled: &'a [u64],
    /// H1: the points with a label at all (docs/adr/0021).
    flag: &'a [u8],
    /// H2: the pairs with a row and how many of them a point is in.
    plane: &'a [u64],
    held: &'a [u32],
}

/// Joins edges as long as nothing happens at them: the link is connected, no
/// pair next to it is marked, and it has a point that forces label 0 on the
/// edge. For H1 alone it is enough that the link has a point and no label next
/// to it. Where that holds for all edges of one length as they come in, nothing
/// happens at any of them, whatever simplices they share. Returns how many
/// edges were passed over, whole lengths only, and the kind of the link of the
/// next one if that has a length of its own.
///
/// # Safety
/// The processor must have the instructions of `L`.
#[inline(always)]
unsafe fn skip<L: Lane>(words: usize, a: &mut Ahead, s: &mut Scratch) -> (usize, Option<Link>) {
    let edges = a.edges;
    // the first edge of the length at hand
    let mut from = 0;
    for (i, e) in edges.iter().enumerate() {
        // the rows of the edge 12 places on are fetched into the cache
        // (docs/adr/0008)
        #[cfg(target_arch = "x86_64")]
        if let Some(e) = edges.get(i + 12) {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
            let (u, v) = e.ends();
            for (x, y) in [(u, v), (v, u)] {
                for w in [0, y >> 6] {
                    let at = a.near.as_ptr().wrapping_add(x * words + w);
                    // a hint: no address can make it fail
                    _mm_prefetch(at as *const i8, _MM_HINT_T0);
                }
            }
        }
        let (u, v) = e.ends();
        let labels = a.flag[u] != 0 || a.flag[v] != 0;
        let (p, q) = (&a.labelled[u * words..], &a.labelled[v * words..]);
        let (p, q) = (&p[..words], &q[..words]);
        // the kind of the link, if this edge cannot be passed over
        let mut kind = None;
        let mut known = false;
        if a.first_only {
            let (r, t) = (&a.near[u * words..], &a.near[v * words..]);
            let (r, t) = (&r[..words], &t[..words]);
            if !some_lane!(L, words, j, !L::at(r, j).and(L::at(t, j)).is_zero()) {
                kind = Some(Link::Empty);
            }
            known = kind.is_some()
                || !labels
                || !some_lane!(L, words, j, {
                    let labelled = L::at(p, j).or(L::at(q, j));
                    let link = L::at(r, j).and(L::at(t, j));
                    !link.and(labelled).is_zero()
                });
        }
        if !known {
            let plane = (a.held[u] | a.held[v] != 0).then_some(a.plane);
            let link = look::<L>(words, a.near, plane, u, v, s);
            let l = &s.link[..words];
            let forced = link != Link::Quiet
                || labels
                    && !some_lane!(L, words, j, {
                        let labelled = L::at(p, j).or(L::at(q, j));
                        !L::at(l, j).without(labelled).is_zero()
                    });
            kind = forced.then_some(link);
        }
        let last = edges.get(i + 1).map(ShortEdge::get_diameter) != Some(e.get_diameter());
        if kind.is_some() {
            if last && from == i {
                return (i, kind);
            }
            for (u, v) in edges[from..i].iter().map(ShortEdge::ends) {
                a.near[u * words + (v >> 6)] &= !(1 << (v & 63));
                a.near[v * words + (u >> 6)] &= !(1 << (u & 63));
            }
            return (from, None);
        }
        a.near[u * words + (v >> 6)] |= 1 << (v & 63);
        a.near[v * words + (u >> 6)] |= 1 << (u & 63);
        if last {
            from = i + 1;
        }
    }
    (edges.len(), None)
}

type Look = unsafe fn(&[u64], Option<&[u64]>, usize, usize, &mut Scratch) -> Link;
type Skip = unsafe fn(&mut Ahead, &mut Scratch) -> (usize, Option<Link>);

/// `look` and `skip` for one width of row and, where the processor has them,
/// wide registers.
#[derive(Clone, Copy)]
struct Kernel {
    look: Look,
    skip: Skip,
}

fn kernel_for(words: usize) -> Kernel {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::__m256i;
        #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
        unsafe fn look_wide<L: Lane, const W: usize>(
            near: &[u64],
            plane: Option<&[u64]>,
            u: usize,
            v: usize,
            s: &mut Scratch,
        ) -> Link {
            let words = if W == 0 { s.link.len() } else { W };
            look::<L>(words, near, plane, u, v, s)
        }
        #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
        unsafe fn skip_wide<L: Lane, const W: usize>(
            a: &mut Ahead,
            s: &mut Scratch,
        ) -> (usize, Option<Link>) {
            skip::<L>(if W == 0 { s.link.len() } else { W }, a, s)
        }
        macro_rules! wide {
            ($($w:literal: $lane:ty),*) => {
                match words {
                    $($w => Kernel {
                        look: look_wide::<$lane, $w>,
                        skip: skip_wide::<$lane, $w>,
                    },)*
                    // `width` gives whole registers
                    _ => Kernel {
                        look: look_wide::<__m256i, 0>,
                        skip: skip_wide::<__m256i, 0>,
                    },
                }
            };
        }
        if is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("bmi2")
            && is_x86_feature_detected!("lzcnt")
            && is_x86_feature_detected!("popcnt")
        {
            debug_assert!(words < 4 || words & 3 == 0);
            return wide!(1: u64, 2: u64, 3: u64, 4: __m256i, 8: __m256i, 12: __m256i,
                16: __m256i, 20: __m256i, 24: __m256i, 28: __m256i, 32: __m256i);
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // NEON is part of every aarch64, so the processor is not asked
        // (docs/adr/0008).
        use std::arch::aarch64::uint64x2_t;
        unsafe fn look_wide<L: Lane, const W: usize>(
            near: &[u64],
            plane: Option<&[u64]>,
            u: usize,
            v: usize,
            s: &mut Scratch,
        ) -> Link {
            let words = if W == 0 { s.link.len() } else { W };
            look::<L>(words, near, plane, u, v, s)
        }
        unsafe fn skip_wide<L: Lane, const W: usize>(
            a: &mut Ahead,
            s: &mut Scratch,
        ) -> (usize, Option<Link>) {
            skip::<L>(if W == 0 { s.link.len() } else { W }, a, s)
        }
        macro_rules! wide {
            ($($w:literal: $lane:ty),*) => {
                match words {
                    $($w => Kernel {
                        look: look_wide::<$lane, $w>,
                        skip: skip_wide::<$lane, $w>,
                    },)*
                    // `width` gives whole registers
                    _ => Kernel {
                        look: look_wide::<uint64x2_t, 0>,
                        skip: skip_wide::<uint64x2_t, 0>,
                    },
                }
            };
        }
        debug_assert!(words < 4 || words & 3 == 0);
        wide!(1: u64, 2: u64, 3: u64, 4: uint64x2_t, 8: uint64x2_t, 12: uint64x2_t,
            16: uint64x2_t, 20: uint64x2_t, 24: uint64x2_t, 28: uint64x2_t, 32: uint64x2_t)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let _ = words;
        unsafe fn look_plain(
            near: &[u64],
            plane: Option<&[u64]>,
            u: usize,
            v: usize,
            s: &mut Scratch,
        ) -> Link {
            look::<u64>(s.link.len(), near, plane, u, v, s)
        }
        unsafe fn skip_plain(a: &mut Ahead, s: &mut Scratch) -> (usize, Option<Link>) {
            skip::<u64>(s.link.len(), a, s)
        }
        Kernel {
            look: look_plain,
            skip: skip_plain,
        }
    }
}

/// Words per row: a multiple of 4 from 5 words on, a multiple of 8 above 32
/// (docs/adr/0008).
fn width(n: usize) -> usize {
    let words = n.div_ceil(64);
    match words {
        0..=4 => words,
        5..=32 => words.next_multiple_of(4),
        _ => words.next_multiple_of(8),
    }
}

#[derive(Clone, Copy)]
struct Cell {
    code: Code,
    x: u16,
}

/// The labelled triangles over one pair of points.
#[derive(Default)]
struct Row {
    cells: Vec<Cell>,
    /// How many of them still have a nonzero label.
    live: u32,
}

/// The labels of all triangles. Row (a, b), a < b, holds z(a, b, x) at x, so a
/// triangle is in three rows.
struct Sheet {
    words: usize,
    labels: Labels<Tri>,
    /// Bit (a, b): the pair has a row.
    plane: Vec<u64>,
    /// Pairs with a row at each point.
    held: Vec<u32>,
    row_of: Pairs,
    rows: Vec<Row>,
    spare: Vec<u32>,
    /// Sums formed before. A record stands for its image under every later
    /// `close`, so they stay true.
    sums: Vec<(Code, Code, Code)>,
    written: u64,
    /// The triangles labelled since `log` was set.
    log: Option<Vec<Tri>>,
}

impl Sheet {
    fn new(n: usize, words: usize, mut labels: Labels<Tri>) -> Self {
        labels.bare = Some(Vec::new());
        Self {
            words,
            labels,
            plane: vec![0; n * words],
            held: vec![0; n],
            row_of: Pairs::new(),
            rows: vec![Row::default()],
            spare: Vec::new(),
            sums: vec![(0, 0, 0); 1024],
            written: 0,
            log: None,
        }
    }

    #[inline(always)]
    fn has(&self, a: usize, b: usize) -> bool {
        bit(&self.plane[a * self.words..], b)
    }

    /// a + b for codes as `find` returns them.
    #[inline(always)]
    fn plus(&mut self, a: Code, b: Code) -> Option<Code> {
        if a == 0 {
            return Some(b);
        }
        if b == 0 {
            return Some(a);
        }
        if a >> 7 == b >> 7 {
            let k = (a & 127) + (b & 127);
            let k = if k >= self.labels.p {
                k - self.labels.p
            } else {
                k
            };
            return Some(if k == 0 { 0 } else { a & !127 | k });
        }
        self.plus_other(a, b)
    }

    fn plus_other(&mut self, a: Code, b: Code) -> Option<Code> {
        let h = a.wrapping_mul(0x9E37_79B1) ^ b.wrapping_mul(0x85EB_CA6B).rotate_left(13);
        let i = (h.wrapping_mul(0x9E37_79B1) >> 22) as usize;
        let (x, y, sum) = self.sums[i];
        if (x, y) == (a, b) {
            return Some(self.labels.find(sum));
        }
        self.labels.add(a, b, 1);
        let sum = self.labels.intern()?;
        self.sums[i] = (a, b, sum);
        Some(sum)
    }

    #[inline(always)]
    fn minus(&mut self, a: Code, b: Code) -> Option<Code> {
        if a == b {
            return Some(0);
        }
        let b = self.labels.neg(b);
        self.plus(a, b)
    }

    #[inline(always)]
    fn push(&mut self, a: usize, b: usize, x: usize, code: Code) {
        let r = if self.has(a, b) {
            self.row_of.get(a, b) as usize
        } else {
            self.new_row(a, b)
        };
        let row = &mut self.rows[r];
        row.live += 1;
        row.cells.push(Cell { code, x: x as u16 });
    }

    #[inline(never)]
    fn new_row(&mut self, a: usize, b: usize) -> usize {
        let r = self.spare.pop().unwrap_or_else(|| {
            self.rows.push(Row::default());
            self.rows.len() as u32 - 1
        });
        self.row_of.set(a, b, r);
        for (a, b) in [(a, b), (b, a)] {
            self.plane[a * self.words + (b >> 6)] |= 1 << (b & 63);
            self.held[a] += 1;
        }
        r as usize
    }

    /// z(v, u, x) = c for a new triangle, v < u.
    #[inline(always)]
    fn put(&mut self, u: usize, v: usize, x: usize, c: Code) {
        let m = self.labels.neg(c);
        self.push(v, u, x, c);
        self.push(v, x, u, if v < x { m } else { c });
        self.push(u, x, v, if u < x { c } else { m });
        let (t, k) = Self::upright(u, v, x, c, m);
        self.labels.edges[(c >> 7) as usize].push((t, (k & 127) as u8));
        self.written += 1;
        if let Some(log) = &mut self.log {
            log.push(t);
        }
    }

    /// Undo the last calls of `put`, the latest first.
    fn take_back(&mut self, log: Vec<Tri>) {
        for t in log.into_iter().rev() {
            let [a, b, c] = t.map(|x| x as usize);
            let code = self.value(a, b, c);
            let last = self.labels.edges[(code >> 7) as usize].pop();
            debug_assert_eq!(last.map(|e| e.0), Some(t));
            self.written -= 1;
            for (p, q, x) in [(a, b, c), (a, c, b), (b, c, a)] {
                let r = self.row_of.get(p, q) as usize;
                let cells = &mut self.rows[r].cells;
                if let Some(at) = cells.iter().rposition(|cell| cell.x as usize == x) {
                    cells.swap_remove(at);
                }
                self.leave(p, q);
            }
        }
    }

    /// One triangle less in row (a, b); an empty row goes.
    fn leave(&mut self, a: usize, b: usize) {
        let r = self.row_of.get(a, b);
        let row = &mut self.rows[r as usize];
        row.live -= 1;
        if row.live > 0 {
            return;
        }
        if row.cells.capacity() > 16 {
            row.cells = Vec::new();
        } else {
            row.cells.clear();
        }
        self.spare.push(r);
        self.row_of.remove(a, b);
        for (a, b) in [(a, b), (b, a)] {
            self.plane[a * self.words + (b >> 6)] &= !(1 << (b & 63));
            self.held[a] -= 1;
        }
    }

    /// The triangle with its points in order, and which of z(v, u, x) = c and
    /// -c is its coefficient.
    #[inline(always)]
    fn upright(u: usize, v: usize, x: usize, c: Code, minus: Code) -> (Tri, Code) {
        let (u, v, w) = (u as u16, v as u16, x as u16);
        if w > u {
            ([v, u, w], c)
        } else if w > v {
            ([v, w, u], minus)
        } else {
            ([w, v, u], c)
        }
    }

    /// Triangles that lost their label leave their rows.
    fn sweep(&mut self) {
        let mut bare = self.labels.bare.take().unwrap_or_default();
        for (t, _) in bare.drain(..) {
            let [a, b, c] = t.map(|x| x as usize);
            self.leave(a, b);
            self.leave(a, c);
            self.leave(b, c);
        }
        self.labels.bare = Some(bare);
    }

    /// g(w, x) for the x in `link`, left in `g`; `met` lists the x touched.
    fn gather(
        &mut self,
        (u, v, w): (usize, usize, usize),
        link: &[u64],
        g: &mut [Code],
        met: &mut Vec<u16>,
    ) -> Option<()> {
        met.clear();
        for (y, minus) in [(v, v > w), (u, u < w)] {
            if !self.has(y, w) {
                continue;
            }
            let r = self.row_of.get(y, w) as usize;
            let mut cells = std::mem::take(&mut self.rows[r].cells);
            let mut i = 0;
            while i < cells.len() {
                let c = self.labels.find(cells[i].code);
                if c == 0 {
                    cells.swap_remove(i);
                    continue;
                }
                cells[i].code = c;
                let x = cells[i].x as usize;
                i += 1;
                if !bit(link, x) {
                    continue;
                }
                let c = if minus { self.labels.neg(c) } else { c };
                if g[x] == 0 {
                    g[x] = c;
                    met.push(x as u16);
                } else {
                    g[x] = self.plus(g[x], c)?;
                }
            }
            self.rows[r].cells = cells;
        }
        Some(())
    }

    /// z(a, b, c) for a < b < c.
    fn value(&mut self, a: usize, b: usize, c: usize) -> Code {
        if !(self.has(a, b) && self.has(a, c) && self.has(b, c)) {
            return 0;
        }
        let mut best = (usize::MAX, 0, 0, false);
        for (p, q, x, minus) in [(a, b, c, false), (a, c, b, true), (b, c, a, false)] {
            let r = self.row_of.get(p, q) as usize;
            let len = self.rows[r].cells.len();
            if len < best.0 {
                best = (len, r, x, minus);
            }
        }
        let (_, r, x, minus) = best;
        let Some(cell) = self.rows[r].cells.iter().find(|t| t.x as usize == x) else {
            return 0;
        };
        let c = self.labels.find(cell.code);
        if minus {
            self.labels.neg(c)
        } else {
            c
        }
    }

    /// The coefficient of column `c` in a label.
    fn term(&mut self, code: Code, c: u32) -> u32 {
        let code = self.labels.find(code);
        if code == 0 {
            return 0;
        }
        let t = &self.labels.terms[(code >> 7) as usize];
        t.binary_search_by(|t| c.cmp(&t.0))
            .map_or(0, |at| t[at].1 as u32 * (code & 127) % self.labels.p)
    }
}

struct Birth {
    length: ValueT,
    triangle: Tri,
    alive: bool,
}

struct Bar {
    birth: ValueT,
    death: ValueT,
    triangle: Tri,
    cocycle: Vec<(Tri, u8)>,
}

/// Counters, printed when ASAPH_STATS is set.
#[derive(Default, Debug)]
pub struct StarCounts {
    /// Edges whose link `look` left open; a group of equal length counts once
    /// at most.
    pub edges: u64,
    /// Links with a marked pair and a point joined to all others.
    pub cones: u64,
    /// Of these, the ones with a label next to that point.
    pub carried: u64,
    /// Times `survey` searched a link in full.
    pub searched: u64,
    /// Stars at which f did not fit, so that columns died.
    pub failed: u64,
    /// Of these, the ones gone through tetrahedron by tetrahedron.
    pub in_order: u64,
    /// Groups of edges of equal length listed by `one_by_one`.
    pub classes: u64,
    /// Tetrahedra listed there.
    pub tetrahedra: u64,
    /// Labels written on triangles.
    pub triangles: u64,
    /// Columns opened.
    pub columns: usize,
    /// Label records.
    pub ids: usize,
}

#[derive(Clone, Copy, Debug)]
enum Shape {
    /// This point is joined to all others.
    Cone(usize),
    /// Connected.
    Whole,
    Parts,
}

/// The H2 side of the pass: the labels of the triangles, the columns opened,
/// the bars, and scratch for the star at hand.
pub(super) struct Stars {
    /// H1 is all that is asked for: no triangle gets a label.
    first_only: bool,
    sheet: Sheet,
    ratio: f32,
    cocycles: bool,
    /// Every star that is not passed over goes through `one_by_one`.
    slow: bool,
    /// Tetrahedra that may be listed before the input is left to the columns.
    most: u64,
    kernel: Kernel,
    s: Scratch,
    born: Vec<Birth>,
    bars: Vec<Bar>,
    hint: Vec<u32>,
    /// The last point the search for an apex looked at.
    tried: u32,
    /// f and g on the link; 0 outside of a step.
    f: Vec<Code>,
    g: Vec<Code>,
    met: Vec<u16>,
    /// Highest point and place in `masks` of each part of the link.
    parts: Vec<(usize, usize)>,
    masks: Vec<u64>,
    /// Points of the part at hand on which others hang.
    heads: Vec<usize>,
    /// Is f nonzero anywhere?
    any: bool,
    /// Scratch of `commonest` and `commonest_met`: values, and how often each
    /// occurs.
    values: Vec<(Code, usize)>,
    /// Labels left over at edges of the link.
    over: Vec<Code>,
    /// For `in_order`: the highest point of the part a point is in so far.
    part: Vec<u16>,
    /// f at a point, relative to that highest point.
    h: Vec<Code>,
    /// The next point of the same part, or NONE; the highest one is the first.
    next: Vec<u16>,
    /// For the highest point of a part: the last one of that list.
    last: Vec<u16>,
    counts: StarCounts,
}

impl Stars {
    #[allow(clippy::too_many_arguments)]
    fn new(
        first_only: bool,
        n: usize,
        words: usize,
        labels: Labels<Tri>,
        ratio: f32,
        cocycles: bool,
        slow: bool,
        most: u64,
    ) -> Self {
        let scratch = || vec![0; words];
        Self {
            first_only,
            sheet: Sheet::new(n, words, labels),
            ratio,
            cocycles,
            slow,
            most,
            kernel: kernel_for(words),
            s: Scratch {
                link: scratch(),
                have: scratch(),
                left: scratch(),
            },
            born: Vec::new(),
            bars: Vec::new(),
            hint: vec![0; n],
            tried: 0,
            f: vec![0; n],
            g: vec![0; n],
            met: Vec::new(),
            parts: Vec::new(),
            masks: Vec::new(),
            heads: Vec::new(),
            any: false,
            values: Vec::new(),
            over: Vec::new(),
            part: vec![0; n],
            h: vec![0; n],
            next: vec![0; n],
            last: vec![0; n],
            counts: StarCounts::default(),
        }
    }

    #[inline(always)]
    fn look(&mut self, near: &[u64], u: usize, v: usize) -> Link {
        let marked = self.sheet.held[u] | self.sheet.held[v] != 0;
        let plane = marked.then_some(&self.sheet.plane[..]);
        // the function was picked for this processor and this width
        unsafe { (self.kernel.look)(near, plane, u, v, &mut self.s) }
    }

    fn skip(&mut self, edges: &[ShortEdge], rows: &mut Rows) -> (usize, Option<Link>) {
        let mut ahead = Ahead {
            edges,
            first_only: self.first_only,
            near: &mut rows.near,
            labelled: &rows.labelled,
            flag: &rows.flag,
            plane: &self.sheet.plane,
            held: &self.sheet.held,
        };
        // as for `look`
        unsafe { (self.kernel.skip)(&mut ahead, &mut self.s) }
    }

    fn open(&mut self, triangle: Tri, length: ValueT) -> Option<Code> {
        let c = self.sheet.labels.open()?;
        self.born.push(Birth {
            length,
            triangle,
            alive: true,
        });
        Some(c)
    }

    /// The latest born column with a term in `label` dies. `star`: the edge
    /// whose triangles have their values in `h`, not on the sheet.
    fn die(&mut self, label: Code, length: ValueT, star: Option<(usize, usize)>) {
        let gone = self.sheet.labels.terms[(label >> 7) as usize].clone();
        let c = gone[0].0;
        let birth = &mut self.born[c as usize];
        birth.alive = false;
        let (from, triangle) = (birth.length, birth.triangle);
        if length > from * self.ratio {
            let mut cocycle = Vec::new();
            if self.cocycles {
                cocycle = self.sheet.labels.support(c);
                if let Some((u, v)) = star {
                    let p = self.sheet.labels.p;
                    each!(self.s.link, x, {
                        let k = self.sheet.term(self.h[x], c);
                        if k != 0 {
                            let (t, k) = Sheet::upright(u, v, x, k, p - k);
                            cocycle.push((t, k as u8));
                        }
                    });
                }
            }
            self.bars.push(Bar {
                birth: from,
                death: length,
                triangle,
                cocycle,
            });
        }
        self.sheet.labels.close(&gone);
        self.sheet.sweep();
    }

    /// A point of the link joined to all others. A candidate that misses x is
    /// out, and so is all that x is not joined to.
    fn apex(&mut self, near: &[u64], u: usize, v: usize) -> Option<usize> {
        let words = self.sheet.words;
        let link = &self.s.link[..words];
        let missed = |a: usize| {
            let r = &near[a * words..][..words];
            (0..words).find_map(|j| {
                let mut m = link[j] & !r[j];
                if j == a >> 6 {
                    m &= !(1 << (a & 63));
                }
                (m != 0).then(|| j * 64 + m.trailing_zeros() as usize)
            })
        };
        for h in [self.hint[u] as usize, self.hint[v] as usize] {
            if bit(link, h) && missed(h).is_none() {
                return Some(h);
            }
        }
        let left = &mut self.s.left[..words];
        left.copy_from_slice(link);
        for j in 0..words {
            while left[j] != 0 {
                let a = j * 64 + left[j].trailing_zeros() as usize;
                self.tried = a as u32;
                let Some(x) = missed(a) else {
                    self.hint[u] = a as u32;
                    self.hint[v] = a as u32;
                    return Some(a);
                };
                let r = &near[x * words..][..words];
                for k in j..words {
                    left[k] &= r[k];
                }
            }
        }
        None
    }

    /// Forget g.
    fn done(&mut self) {
        for &x in &self.met {
            self.g[x as usize] = 0;
        }
        self.met.clear();
    }

    fn gather(&mut self, u: usize, v: usize, w: usize) -> Option<()> {
        let at = (u, v, w);
        self.sheet
            .gather(at, &self.s.link, &mut self.g, &mut self.met)
    }

    /// Labels the triangles of a star whose link is a cone with apex a: f(x) is
    /// g(a, x) plus a constant, which makes f 0 at the highest point or,
    /// without cocycles, at as many points as possible.
    fn carry(&mut self, u: usize, v: usize, a: usize) -> Option<()> {
        self.counts.cones += 1;
        if !self.sheet.has(u, a) && !self.sheet.has(v, a) {
            return Some(());
        }
        self.counts.carried += 1;
        self.gather(u, v, a)?;
        let base = if self.cocycles {
            let top = highest(&self.s.link)?;
            self.sheet.labels.neg(self.g[top])
        } else {
            self.commonest_met()
        };
        if base == 0 {
            for i in 0..self.met.len() {
                let x = self.met[i] as usize;
                if self.g[x] != 0 {
                    self.sheet.put(u, v, x, self.g[x]);
                }
            }
        } else {
            each!(self.s.link, x, {
                let c = self.sheet.plus(base, self.g[x])?;
                if c != 0 {
                    self.sheet.put(u, v, x, c);
                }
            });
        }
        self.done();
        Some(())
    }

    /// Minus the commonest value of g on the link.
    fn commonest_met(&mut self) -> Code {
        let size = count(&self.s.link);
        let zeros = size - self.met.len();
        if 2 * zeros >= size {
            return 0;
        }
        self.values.clear();
        self.values.push((0, zeros));
        for &x in &self.met {
            let c = self.g[x as usize];
            match self.values.iter_mut().find(|t| t.0 == c) {
                Some(t) => t.1 += 1,
                None => self.values.push((c, 1)),
            }
        }
        let most = self.values.iter().rev().max_by_key(|t| t.1);
        most.map_or(0, |t| self.sheet.labels.neg(t.0))
    }

    /// The parts of the link, highest point first, and f on each: along a
    /// spanning tree, then shifted to 0 at the highest point. The labels left
    /// over at edges of the link are noted in `over`.
    ///
    /// g adds up to 0 around the triangles of the link. So where x and y are
    /// both joined to a head s of the tree, what is left over at (x, y) is the
    /// sum of what is left over at (x, s) and (s, y), and only the edges at the
    /// heads and those without such an s are looked at.
    fn spread(&mut self, near: &[u64], u: usize, v: usize, marked: bool) -> Option<()> {
        let words = self.sheet.words;
        self.parts.clear();
        self.masks.clear();
        self.over.clear();
        self.any = false;
        self.s.left.copy_from_slice(&self.s.link);
        while let Some(top) = highest(&self.s.left) {
            let at = self.masks.len();
            self.masks.resize(at + words, 0);
            self.heads.clear();
            let before = std::mem::take(&mut self.any);
            let mut root = top;
            if marked {
                // a point with many neighbours, to have few heads
                let reach = |s: &Self, a: usize| {
                    let r = &near[a * words..][..words];
                    (0..words)
                        .map(|j| (r[j] & s.s.left[j]).count_ones())
                        .sum::<u32>()
                };
                let mut most = reach(self, top);
                for a in [self.hint[u], self.hint[v], self.tried] {
                    let a = a as usize;
                    if a != root && bit(&self.s.left, a) && bit(&near[top * words..], a) {
                        let k = reach(self, a);
                        if k > most {
                            (root, most) = (a, k);
                        }
                    }
                }
            }
            self.masks[at + (root >> 6)] |= 1 << (root & 63);
            self.s.left[root >> 6] &= !(1 << (root & 63));
            // an edge between the part and the points still out is looked for
            // from the side with fewer points; those in `have` have none
            self.s.have.fill(0);
            self.hang(near, (u, v, root), at, marked)?;
            loop {
                let out = count(&self.s.left);
                let fresh = |j: usize| self.masks[at + j] & !self.s.have[j];
                let inside: u32 = (0..words).map(|j| fresh(j).count_ones()).sum();
                if out == 0 || inside == 0 {
                    break;
                }
                if (inside as usize) < out {
                    for j in 0..words {
                        let mut m = self.masks[at + j] & !self.s.have[j];
                        while m != 0 {
                            let s = j * 64 + m.trailing_zeros() as usize;
                            m &= m - 1;
                            self.s.have[j] |= 1 << (s & 63);
                            let r = &near[s * words..][..words];
                            if (0..words).any(|k| r[k] & self.s.left[k] != 0) {
                                self.hang(near, (u, v, s), at, marked)?;
                            }
                        }
                    }
                    continue;
                }
                let mut grown = false;
                for j in (0..words).rev() {
                    let mut b = self.s.left[j];
                    while b != 0 {
                        let x = j * 64 + 63 - b.leading_zeros() as usize;
                        b &= !(1u64 << (x & 63));
                        let r = &near[x * words..][..words];
                        let c = &self.masks[at..][..words];
                        let Some(k) = (0..words).find(|&k| r[k] & c[k] != 0) else {
                            continue;
                        };
                        let s = k * 64 + (r[k] & c[k]).trailing_zeros() as usize;
                        self.hang(near, (u, v, s), at, marked)?;
                        grown = true;
                        b &= self.s.left[j];
                    }
                }
                if !grown {
                    break;
                }
            }
            if marked {
                self.check(near, (u, v), at)?;
            }
            if self.f[top] != 0 {
                let c = self.sheet.labels.neg(self.f[top]);
                for j in 0..words {
                    let mut m = self.masks[at + j];
                    while m != 0 {
                        let x = j * 64 + m.trailing_zeros() as usize;
                        m &= m - 1;
                        self.f[x] = self.sheet.plus(self.f[x], c)?;
                    }
                }
            }
            self.any |= before;
            self.parts.push((top, at));
        }
        Some(())
    }

    /// Joins to the part at hand every neighbour of s that is in no part yet
    /// (`left`), with f(x) = f(s) + g(s, x). For the neighbours already in it,
    /// what is left over of that equation is noted in `over`.
    fn hang(
        &mut self,
        near: &[u64],
        (u, v, s): (usize, usize, usize),
        at: usize,
        marked: bool,
    ) -> Option<()> {
        let words = self.sheet.words;
        let rows = marked && (self.sheet.has(u, s) || self.sheet.has(v, s));
        if rows {
            self.gather(u, v, s)?;
        }
        self.heads.push(s);
        self.s.have[s >> 6] |= 1 << (s & 63);
        let own = self.f[s];
        let compare = rows || self.any;
        for j in 0..words {
            let r = near[s * words + j];
            let mut m = r & self.s.left[j];
            let mut in_already = if compare { r & self.masks[at + j] } else { 0 };
            self.masks[at + j] |= m;
            self.s.left[j] &= !m;
            while in_already != 0 {
                let y = j * 64 + in_already.trailing_zeros() as usize;
                in_already &= in_already - 1;
                self.compare(own, y)?;
            }
            if !rows && own == 0 {
                continue;
            }
            while m != 0 {
                let x = j * 64 + m.trailing_zeros() as usize;
                m &= m - 1;
                self.f[x] = self.sheet.plus(own, self.g[x])?;
                self.any |= self.f[x] != 0;
            }
        }
        if rows {
            self.done();
        }
        Some(())
    }

    /// Note own + g(y) - f(y), g being that of a point with f = own.
    #[inline(always)]
    fn compare(&mut self, own: Code, y: usize) -> Option<()> {
        let (g, f) = (self.g[y], self.f[y]);
        if g != 0 || f != own {
            let c = self.sheet.plus(own, g)?;
            let c = self.sheet.minus(c, f)?;
            self.note(c);
        }
        Some(())
    }

    /// Compares f along the edges of a part that `hang` has not looked at.
    /// Those whose ends are both joined to the same head need no look (`spread`
    /// says why).
    fn check(&mut self, near: &[u64], (u, v): (usize, usize), at: usize) -> Option<()> {
        let words = self.sheet.words;
        if self.heads.len() == 1 {
            return Some(());
        }
        let root = self.heads[0];
        for i in 0..words {
            let mut out = self.masks[at + i] & !near[root * words + i];
            if i == root >> 6 {
                out &= !(1 << (root & 63));
            }
            while out != 0 {
                let x = i * 64 + out.trailing_zeros() as usize;
                out &= out - 1;
                let mut any = 0;
                let left = &mut self.s.have[..words];
                let (r, c) = (&near[x * words..][..words], &self.masks[at..][..words]);
                for j in 0..words {
                    left[j] = r[j] & c[j];
                    any |= left[j];
                }
                for &s in &self.heads {
                    if any == 0 {
                        break;
                    }
                    if s == x || bit(r, s) {
                        let q = &near[s * words..][..words];
                        left[s >> 6] &= !(1 << (s & 63));
                        any = 0;
                        for j in 0..words {
                            left[j] &= !q[j];
                            any |= left[j];
                        }
                    }
                }
                if any == 0 {
                    continue;
                }
                let rows = self.sheet.has(u, x) || self.sheet.has(v, x);
                if rows {
                    self.gather(u, v, x)?;
                }
                let own = self.f[x];
                each!(self.s.have, y, {
                    self.compare(own, y)?;
                });
                if rows {
                    self.done();
                }
            }
        }
        Some(())
    }

    fn note(&mut self, label: Code) {
        if label == 0 {
            return;
        }
        // a multiple says the same; one that is in twice does no harm
        let label = label & !127 | 1;
        let last = self.over.len().saturating_sub(16);
        if !self.over[last..].contains(&label) {
            self.over.push(label);
        }
    }

    /// The tetrahedra of the star in filtration order, until no label in `over`
    /// is left. `part[x]` is the highest point of those joined to x so far, h
    /// the values relative to it: a part of the link is 0 at its first triangle,
    /// and the lower of two parts gives way when an edge joins them.
    fn in_order(&mut self, near: &[u64], u: usize, v: usize, length: ValueT) -> Option<()> {
        self.counts.in_order += 1;
        let words = self.sheet.words;
        each!(self.s.link, x, {
            self.part[x] = x as u16;
            self.last[x] = x as u16;
            self.next[x] = NONE;
            self.h[x] = 0;
        });
        each_down!(self.s.link, y, {
            if self.sheet.has(u, y) || self.sheet.has(v, y) {
                self.gather(u, v, y)?;
            }
            for i in (0..=y >> 6).rev() {
                let mut m = near[y * words + i] & self.s.link[i];
                if i == y >> 6 {
                    m &= (1 << (y & 63)) - 1;
                }
                while m != 0 {
                    let x = i * 64 + 63 - m.leading_zeros() as usize;
                    m &= !(1u64 << (x & 63));
                    let together = self.part[x] == self.part[y];
                    if together && self.g[x] == 0 && self.h[x] == self.h[y] {
                        continue;
                    }
                    let (hy, g) = (self.h[y], self.g[x]);
                    let (hy, g) = (self.sheet.labels.find(hy), self.sheet.labels.find(g));
                    let hx = self.sheet.labels.find(self.h[x]);
                    let want = self.sheet.plus(hy, g)?;
                    if together {
                        let c = self.sheet.minus(want, hx)?;
                        if c == 0 {
                            continue;
                        }
                        self.die(c, length, Some((u, v)));
                        let labels = &mut self.sheet.labels;
                        while self.over.last().is_some_and(|&c| labels.find(c) == 0) {
                            self.over.pop();
                        }
                        if self.over.is_empty() {
                            self.done();
                            return Some(());
                        }
                        continue;
                    }
                    let (from, to, by) = if self.part[x] < self.part[y] {
                        (self.part[x], self.part[y], self.sheet.minus(want, hx)?)
                    } else {
                        (self.part[y], self.part[x], self.sheet.minus(hx, want)?)
                    };
                    let mut t = from;
                    while t != NONE {
                        let i = t as usize;
                        self.part[i] = to;
                        if by != 0 {
                            let c = self.sheet.labels.find(self.h[i]);
                            self.h[i] = self.sheet.plus(c, by)?;
                        }
                        t = self.next[i];
                    }
                    let end = self.last[to as usize] as usize;
                    self.next[end] = from;
                    self.last[to as usize] = self.last[from as usize];
                }
            }
            self.done();
        });
        debug_assert!(false, "a label was left over");
        None
    }

    /// The commonest value of f on a set.
    fn commonest(&mut self, set: &[u64]) -> Code {
        self.values.clear();
        each!(set, x, {
            let c = self.f[x];
            match self.values.iter_mut().find(|t| t.0 == c) {
                Some(t) => t.1 += 1,
                None => self.values.push((c, 1)),
            }
        });
        self.values.iter().max_by_key(|t| t.1).map_or(0, |t| t.0)
    }

    fn shift(&mut self, set: &[u64], by: Code) -> Option<()> {
        if by != 0 {
            each!(set, x, {
                self.f[x] = self.sheet.plus(self.f[x], by)?;
            });
        }
        Some(())
    }

    /// The shape of a link that `look` left open, with f and what is left over
    /// where it is no cone.
    fn survey(&mut self, near: &[u64], u: usize, v: usize, kind: Link) -> Option<Shape> {
        let marked = kind == Link::Marked;
        if marked {
            if let Some(a) = self.apex(near, u, v) {
                return Some(Shape::Cone(a));
            }
        }
        self.counts.searched += 1;
        self.spread(near, u, v, marked)?;
        Some(if self.parts.len() > 1 {
            Shape::Parts
        } else {
            Shape::Whole
        })
    }

    /// After `survey`: forget f.
    fn drop_f(&mut self) {
        if std::mem::take(&mut self.any) {
            each!(self.s.link, x, {
                self.f[x] = 0;
            });
        }
    }

    /// After `survey`: columns die and open, the star gets its labels.
    /// `killers`: triangles that ended a column of H1; only those of this star
    /// are used.
    fn settle(
        &mut self,
        near: &[u64],
        (u, v): (usize, usize),
        shape: Shape,
        length: ValueT,
        killers: &[Tri],
    ) -> Option<()> {
        if let Shape::Cone(a) = shape {
            return self.carry(u, v, a);
        }
        let words = self.sheet.words;
        if !self.over.is_empty() {
            self.counts.failed += 1;
            if self.cocycles {
                self.in_order(near, u, v, length)?;
            } else {
                for i in 0..self.over.len() {
                    let c = self.sheet.labels.find(self.over[i]);
                    if c != 0 {
                        self.die(c, length, None);
                    }
                }
            }
            each!(self.s.link, x, {
                self.f[x] = self.sheet.labels.find(self.f[x]);
            });
        }
        let masks = std::mem::take(&mut self.masks);
        let parts = std::mem::take(&mut self.parts);
        if self.any && !self.cocycles {
            for &(_, at) in &parts {
                let c = self.commonest(&masks[at..][..words]);
                let c = self.sheet.labels.neg(c);
                self.shift(&masks[at..][..words], c)?;
            }
        }
        // the points whose triangle ended a column of H1
        self.s.have.fill(0);
        for t in killers.iter().map(|t| t.map(|x| x as usize)) {
            if t.contains(&u) && t.contains(&v) {
                let x = t.iter().sum::<usize>() - u - v;
                self.s.have[x >> 6] |= 1 << (x & 63);
            }
        }
        for &(top, at) in &parts[1..] {
            let part = &masks[at..][..words];
            if (0..words).any(|j| part[j] & self.s.have[j] != 0) {
                continue;
            }
            let (t, _) = Sheet::upright(u, v, top, 0, 0);
            let c = self.open(t, length)?;
            let minus = self.sheet.labels.neg(c);
            let (_, c) = Sheet::upright(u, v, top, c, minus);
            self.shift(part, c)?;
            self.any = true;
        }
        if self.any {
            if !self.cocycles && parts.len() > 1 {
                let link = std::mem::take(&mut self.s.link);
                let c = self.commonest(&link);
                let c = self.sheet.labels.neg(c);
                self.shift(&link, c)?;
                self.s.link = link;
            }
            self.any = false;
            each!(self.s.link, x, {
                let c = std::mem::take(&mut self.f[x]);
                if c != 0 {
                    self.sheet.put(u, v, x, c);
                }
            });
        }
        self.masks = masks;
        self.parts = parts;
        Some(())
    }

    /// Does a column that may die by a label in `over` have a term at the pairs
    /// next to (u, v)?
    fn touches(&mut self, over: &[Code], near: &[u64], u: usize, v: usize) -> bool {
        let mut columns: Vec<u32> = over
            .iter()
            .flat_map(|c| {
                self.sheet.labels.terms[(c >> 7) as usize]
                    .iter()
                    .map(|t| t.0)
            })
            .collect();
        columns.sort_unstable();
        columns.dedup();
        self.link_of(near, u, v);
        each!(self.s.link, x, {
            for y in [u, v] {
                if !self.sheet.has(y, x) {
                    continue;
                }
                let r = self.sheet.row_of.get(y, x) as usize;
                for i in 0..self.sheet.rows[r].cells.len() {
                    let cell = self.sheet.rows[r].cells[i];
                    let c = self.sheet.labels.find(cell.code);
                    if c != 0 && bit(&self.s.link, cell.x as usize) {
                        let t = &self.sheet.labels.terms[(c >> 7) as usize];
                        if t.iter().any(|t| columns.binary_search(&t.0).is_ok()) {
                            return true;
                        }
                    }
                }
            }
        });
        false
    }

    fn link_of(&mut self, near: &[u64], u: usize, v: usize) {
        let words = self.sheet.words;
        for j in 0..words {
            self.s.link[j] = near[u * words + j] & near[v * words + j];
        }
    }

    /// Edges of one length, whatever simplices they share: every triangle that
    /// ended no column of H1 opens one of H2, and every tetrahedron is looked
    /// at.
    fn one_by_one(
        &mut self,
        near: &[u64],
        class: &[(usize, usize)],
        killers: &[Tri],
        length: ValueT,
    ) -> Option<()> {
        self.counts.classes += 1;
        let words = self.sheet.words;
        let index = |t: &Tri| (t[2] as u64) << 32 | (t[1] as u64) << 16 | t[0] as u64;
        let mut triangles: Vec<Tri> = Vec::new();
        let mut all: Vec<u64> = Vec::new();
        for &(u, v) in class {
            self.link_of(near, u, v);
            each!(self.s.link, x, {
                triangles.push(Sheet::upright(u, v, x, 0, 0).0);
                for j in 0..=x >> 6 {
                    let mut m = near[x * words + j] & self.s.link[j];
                    if j == x >> 6 {
                        m &= (1 << (x & 63)) - 1;
                    }
                    while m != 0 {
                        let y = j * 64 + m.trailing_zeros() as usize;
                        m &= m - 1;
                        let mut t = [u, v, x, y];
                        t.sort_unstable();
                        all.push(t.iter().rev().fold(0, |k, &a| k << 16 | a as u64));
                    }
                }
                let listed = self.counts.tetrahedra + all.len() as u64;
                if all.len() > MAX_LISTED || listed > self.most {
                    return None;
                }
            });
        }
        self.counts.tetrahedra += all.len() as u64;
        triangles.sort_unstable_by_key(|t| std::cmp::Reverse(index(t)));
        triangles.dedup();
        all.sort_unstable_by_key(|&t| std::cmp::Reverse(t));
        all.dedup();
        let mut taken: Vec<u64> = killers.iter().map(index).collect();
        taken.sort_unstable();
        for t in triangles {
            if taken.binary_search(&index(&t)).is_err() {
                let c = self.open(t, length)?;
                let [a, b, x] = t.map(|x| x as usize);
                self.sheet.put(b, a, x, c);
            }
        }
        for t in all {
            let [a, b, c, d] = [0, 16, 32, 48].map(|s| (t >> s & 0xffff) as usize);
            let s = &mut self.sheet;
            let (bcd, acd) = (s.value(b, c, d), s.value(a, c, d));
            let (abd, abc) = (s.value(a, b, d), s.value(a, b, c));
            if bcd | acd | abd | abc == 0 {
                continue;
            }
            let (x, y) = (s.minus(bcd, acd)?, s.minus(abd, abc)?);
            let c = s.plus(x, y)?;
            if c != 0 {
                self.die(c, length, None);
            }
        }
        Some(())
    }

    /// The columns still open are the infinite bars.
    fn finish(&mut self) {
        for (c, b) in self.born.iter().enumerate() {
            if b.alive {
                self.bars.push(Bar {
                    birth: b.length,
                    death: f32::INFINITY,
                    triangle: b.triangle,
                    cocycle: if self.cocycles {
                        self.sheet.labels.support(c as u32)
                    } else {
                        Vec::new()
                    },
                });
            }
        }
        self.counts.columns = self.born.len();
        self.counts.triangles = self.sheet.written;
        self.counts.ids = self.sheet.labels.now.len();
    }

    /// Append the bars, longest birth first, and the cocycles in filtration
    /// order, as the column reduction writes them.
    fn report<M: DistanceMatrix>(
        mut self,
        dist: &M,
        births_and_deaths: &mut Vec<ValueT>,
        cocycles: &mut Vec<Vec<i32>>,
    ) {
        let index = |t: &Tri| {
            let [a, b, c] = t.map(|x| x as u64);
            c * c.wrapping_sub(1) * c.wrapping_sub(2) / 6 + b * b.wrapping_sub(1) / 2 + a
        };
        self.bars.sort_unstable_by(|a, b| {
            b.birth
                .total_cmp(&a.birth)
                .then(index(&a.triangle).cmp(&index(&b.triangle)))
        });
        for bar in &self.bars {
            births_and_deaths.extend([bar.birth, bar.death]);
        }
        let flat = |bar: Bar| {
            let length = |a: u16, b: u16| dist.get(b as usize, a as usize);
            let mut order: Vec<(u32, u64, Tri, u8)> = bar
                .cocycle
                .iter()
                .map(|(t, k)| {
                    let d = length(t[0], t[1])
                        .max(length(t[0], t[2]))
                        .max(length(t[1], t[2]));
                    (d.to_bits(), !index(t), *t, *k)
                })
                .collect();
            drop(bar);
            order.sort_unstable_by_key(|t| (t.0, t.1));
            let mut flat = Vec::with_capacity(4 * order.len());
            for (_, _, t, k) in order {
                flat.extend([t[0] as i32, t[1] as i32, t[2] as i32, k as i32]);
            }
            flat
        };
        let bars = std::mem::take(&mut self.bars);
        drop(self);
        if bars.iter().any(|b| !b.cocycle.is_empty()) {
            #[cfg(feature = "parallel")]
            {
                use rayon::prelude::*;
                cocycles.par_extend(bars.into_par_iter().map(flat));
            }
            #[cfg(not(feature = "parallel"))]
            cocycles.extend(bars.into_iter().map(flat));
        }
    }
}

impl Walk<'_> {
    /// Do two disjoint edges of the class span a tetrahedron?
    fn crosses(&self, class: &[ClassEdge]) -> bool {
        class.iter().enumerate().any(|(i, a)| {
            class[..i].iter().any(|b| {
                let apart = a.u != b.u && a.u != b.v && a.v != b.u && a.v != b.v;
                apart
                    && self.rows.joined(a.u, b.u)
                    && self.rows.joined(a.u, b.v)
                    && self.rows.joined(a.v, b.u)
                    && self.rows.joined(a.v, b.v)
            })
        })
    }

    /// The label of an edge whose link is connected: every triangle (e, x)
    /// forces the same one, and no column of H1 dies.
    #[inline(always)]
    fn extend(&mut self, e: &ClassEdge, link: &[u64]) -> Option<()> {
        if self.rows.plain(e.u) && self.rows.plain(e.v) {
            return Some(());
        }
        self.extend_label(e, link)
    }

    fn extend_label(&mut self, e: &ClassEdge, link: &[u64]) -> Option<()> {
        let words = self.rows.words;
        let (a, b) = (
            &self.rows.labelled[e.u * words..][..words],
            &self.rows.labelled[e.v * words..][..words],
        );
        // a point with no label at either end forces 0
        if (0..words).any(|j| link[j] & !(a[j] | b[j]) != 0) {
            return Some(());
        }
        let x = highest(link)?;
        let own = self.forced(e, x)?;
        self.set_label(e, own);
        Some(())
    }

    /// H1 at an edge with a length of its own. The triangles of one part of the
    /// link all say the same, so the first of each is enough: that of the first
    /// part fixes the label of the edge, at the others a column may die.
    fn by_parts(&mut self, e: &ClassEdge, parts: &[(usize, usize)], length: ValueT) -> Option<()> {
        if self.rows.plain(e.u) && self.rows.plain(e.v) {
            return Some(());
        }
        let own = self.forced(e, parts[0].0)?;
        self.set_label(e, own);
        for &(x, _) in &parts[1..] {
            self.settle(e.u, e.v, x, length);
        }
        Some(())
    }

    /// `run` for H1 and H2 together, or for H1 alone. Nothing is known
    /// beforehand about which edges are columns of H1. `tell` hears how many
    /// edges are done.
    fn run_by_links(
        &mut self,
        n: usize,
        stars: &mut Stars,
        mut tell: Option<&mut dyn FnMut(usize)>,
    ) -> Option<()> {
        let edges = self.edges;
        let mut parts = n;
        let mut sets = UnionFind::new(n as IndexT);
        let mut class: Vec<ClassEdge> = Vec::new();
        let mut kinds: Vec<Link> = Vec::new();
        let mut events = Vec::new();
        self.killers = (!stars.first_only).then(Vec::new);
        for x in 0..n {
            self.rows.join(x, x);
        }
        let mut i = 0;
        loop {
            let (quiet, mut link) = stars.skip(&edges[i..], &mut self.rows);
            self.out.counts.walked += quiet as u64;
            i += quiet;
            if let Some(tell) = &mut tell {
                tell(i);
            }
            if i == edges.len() {
                break;
            }
            let length = edges[i].get_diameter();
            let known_one = link.is_some();
            class.clear();
            kinds.clear();
            while i < edges.len() && edges[i].get_diameter() == length {
                let (u, v) = edges[i].ends();
                let known = link.take();
                let kind = known.unwrap_or_else(|| stars.look(&self.rows.near, u, v));
                let tree = kind == Link::Empty && parts > 1 && {
                    let (a, b) = (sets.find(u as IndexT), sets.find(v as IndexT));
                    if a != b {
                        sets.link(a, b);
                        parts -= 1;
                    }
                    a != b
                };
                class.push(ClassEdge {
                    u,
                    v,
                    rank: i as u32,
                    pos: Some(edges.len() - 1 - i),
                    tree,
                });
                kinds.push(kind);
                i += 1;
                if known.is_none() {
                    self.rows.join(u, v);
                }
            }
            self.out.counts.walked += class.len() as u64;
            if let (true, [e], [kind]) = (known_one, &class[..], &kinds[..]) {
                // joined afterwards, so that the ends are not in the link
                self.single(e, *kind, length, stars)?;
                self.rows.join(e.u, e.v);
                continue;
            }
            // the ends of these edges are joined: they leave their own rows, or
            // they would count as points of the links
            self.own_rows(&class, false);
            self.several(&class, &kinds, length, stars, &mut events)?;
            self.own_rows(&class, true);
        }
        self.finish()?;
        stars.finish();
        Some(())
    }

    /// Sets the bit of every end in its own row (`there`) or clears it. It has
    /// to be clear while the link of an edge that is already joined is read, or
    /// the ends would count as points of it.
    fn own_rows(&mut self, class: &[ClassEdge], there: bool) {
        for x in class.iter().flat_map(|e| [e.u, e.v]) {
            if there {
                self.rows.join(x, x);
            } else {
                self.rows.part(x, x);
            }
        }
    }

    /// An edge with a length of its own; its link is in `stars.s.link`.
    #[inline(always)]
    fn single(
        &mut self,
        e: &ClassEdge,
        kind: Link,
        length: ValueT,
        stars: &mut Stars,
    ) -> Option<()> {
        match kind {
            Link::Empty if e.tree => Some(()),
            Link::Empty => self.open_column(e),
            Link::Quiet => self.extend(e, &stars.s.link),
            Link::Bare if stars.first_only => {
                stars.spread(&self.rows.near, e.u, e.v, false)?;
                self.by_parts(e, &stars.parts, length)
            }
            Link::Bare | Link::Marked => self.star(e, kind, length, stars),
        }
    }

    fn star(&mut self, e: &ClassEdge, kind: Link, length: ValueT, stars: &mut Stars) -> Option<()> {
        stars.counts.edges += 1;
        let mut killers = self.killers.take()?;
        killers.clear();
        if stars.slow {
            self.killers = Some(killers);
            return self.listed(std::slice::from_ref(e), length, stars);
        }
        let shape = stars.survey(&self.rows.near, e.u, e.v, kind)?;
        if matches!(shape, Shape::Parts) {
            self.killers = Some(killers);
            self.by_parts(e, &stars.parts, length)?;
            killers = self.killers.take()?;
        } else {
            self.extend(e, &stars.s.link)?;
        }
        stars.settle(&self.rows.near, (e.u, e.v), shape, length, &killers)?;
        self.killers = Some(killers);
        Some(())
    }

    /// Lists the triangles and tetrahedra at edges of one length: H1 by
    /// `together`, H2 by `one_by_one`.
    fn listed(&mut self, class: &[ClassEdge], length: ValueT, stars: &mut Stars) -> Option<()> {
        self.out.counts.classes += 1;
        self.killers.as_mut()?.clear();
        self.together(class)?;
        let ends: Vec<_> = class.iter().map(|e| (e.u, e.v)).collect();
        let killers = self.killers.take()?;
        stars.one_by_one(&self.rows.near, &ends, &killers, length)?;
        self.killers = Some(killers);
        Some(())
    }

    /// Edges of one length; `kinds`: what `look` said of their links as they
    /// came in. Where their order makes no difference they are taken star by
    /// star, else their triangles and tetrahedra are listed:
    ///
    /// * More than SMALL_CLASS edges, or two in one triangle: listed; the
    ///   triangles alone if H2 is not wanted or no link was left open, and
    ///   nothing if then nothing can happen.
    /// * Else, if no link was left open: edge by edge. If one was and H1 alone is
    ///   wanted: `separate`.
    /// * Else, two in one tetrahedron: `one_after_another`; listed if that gives
    ///   up or if one of the edges opens a column of H1.
    /// * Else star by star, but listed if two of the edges are hard: the link
    ///   falls into parts there or, with cocycles, a column dies. With cocycles
    ///   also if a column that dies at one of them has terms at another.
    fn several(
        &mut self,
        class: &[ClassEdge],
        kinds: &[Link],
        length: ValueT,
        stars: &mut Stars,
        events: &mut Vec<Event>,
    ) -> Option<()> {
        let is_open = |k: &Link| matches!(k, Link::Bare | Link::Marked);
        let open = !stars.first_only && kinds.iter().any(is_open);
        if class.len() > SMALL_CLASS || self.shares(class) {
            if open {
                return self.listed(class, length, stars);
            }
            let quiet = class.iter().zip(kinds).all(|(e, k)| {
                (e.tree || *k != Link::Empty) && self.rows.plain(e.u) && self.rows.plain(e.v)
            });
            if quiet {
                return Some(());
            }
            self.out.counts.classes += 1;
            return self.together(class);
        }
        // no triangle holds two of the edges: H1 sees each edge by itself, but
        // for the order in which columns die
        if stars.first_only && kinds.iter().any(is_open) {
            return self.separate(class, events);
        }
        stars.counts.edges += open as u64;
        if open && (stars.slow || self.crosses(class)) {
            let done = !stars.slow
                && !class
                    .iter()
                    .zip(kinds)
                    .any(|(e, k)| *k == Link::Empty && !e.tree)
                && self.one_after_another(class, length, stars)?;
            if !done {
                return self.listed(class, length, stars);
            }
        } else if open {
            // no simplex holds two of the edges
            let mut hard = None;
            for (k, e) in class.iter().enumerate() {
                if !is_open(&kinds[k]) {
                    continue;
                }
                stars.link_of(&self.rows.near, e.u, e.v);
                let shape = stars.survey(&self.rows.near, e.u, e.v, kinds[k])?;
                let whole = matches!(shape, Shape::Cone(_));
                let fails = !whole && stars.cocycles && !stars.over.is_empty();
                if !whole {
                    stars.drop_f();
                }
                if matches!(shape, Shape::Parts) || fails {
                    if hard.is_some() {
                        // births and deaths at two edges: their order counts
                        return self.listed(class, length, stars);
                    }
                    hard = Some((
                        k,
                        matches!(shape, Shape::Parts),
                        fails.then(|| stars.over.clone()),
                    ));
                }
            }
            let mut apart = false;
            if let Some((h, parts, over)) = hard {
                apart = parts;
                if let Some(over) = over {
                    // a column that dies must not have terms at the other edges
                    for (k, e) in class.iter().enumerate() {
                        if k != h
                            && kinds[k] == Link::Marked
                            && stars.touches(&over, &self.rows.near, e.u, e.v)
                        {
                            return self.listed(class, length, stars);
                        }
                    }
                }
            }
            if apart {
                self.killers.as_mut()?.clear();
                self.separate(class, events)?;
            }
            let killers = self.killers.take()?;
            for (e, &kind) in class.iter().zip(kinds) {
                if is_open(&kind) {
                    stars.link_of(&self.rows.near, e.u, e.v);
                    let shape = stars.survey(&self.rows.near, e.u, e.v, kind)?;
                    stars.settle(&self.rows.near, (e.u, e.v), shape, length, &killers)?;
                }
            }
            self.killers = Some(killers);
            if apart {
                return Some(());
            }
        }
        // the links are connected or empty
        for (e, &kind) in class.iter().zip(kinds) {
            if kind == Link::Empty {
                if !e.tree {
                    self.open_column(e)?;
                }
            } else {
                stars.link_of(&self.rows.near, e.u, e.v);
                self.extend(e, &stars.s.link)?;
            }
        }
        Some(())
    }

    /// H2 at edges of one length two of which span a tetrahedron: one edge after
    /// another. Where every link is connected and nothing dies, the first
    /// triangle of each star is the one paired with its edge, whatever the order
    /// of the edges, and the labels come out the same. Else all is taken back
    /// and the answer is false.
    fn one_after_another(
        &mut self,
        class: &[ClassEdge],
        length: ValueT,
        stars: &mut Stars,
    ) -> Option<bool> {
        for e in class {
            self.rows.part(e.u, e.v);
        }
        self.own_rows(class, true);
        stars.sheet.log = Some(Vec::new());
        let mut good = true;
        for e in class {
            let kind = stars.look(&self.rows.near, e.u, e.v);
            if good && matches!(kind, Link::Bare | Link::Marked) {
                let shape = stars.survey(&self.rows.near, e.u, e.v, kind)?;
                if !matches!(shape, Shape::Cone(_)) {
                    good = matches!(shape, Shape::Whole) && stars.over.is_empty();
                }
                if good {
                    stars.settle(&self.rows.near, (e.u, e.v), shape, length, &[])?;
                } else {
                    stars.drop_f();
                }
            }
            self.rows.join(e.u, e.v);
        }
        self.own_rows(class, false);
        let log = stars.sheet.log.take()?;
        if !good {
            stars.sheet.take_back(log);
        }
        Some(good)
    }
}

impl<M: DistanceMatrix> MatrixReducer<'_, M> {
    /// H1, and H2 unless `first_only`. `crowded_too`: also where many edges
    /// have equal lengths. `slow`: every star that is not passed over is listed.
    fn by_links(
        &self,
        first_only: bool,
        cocycles: bool,
        crowded_too: bool,
        slow: bool,
        mut tell: Option<&mut dyn FnMut(usize)>,
    ) -> Option<(Outcome, Stars)> {
        let edges = self.sorted_edges.as_deref()?;
        let n = self.n as usize;
        let equal = self.applies?;
        let crowded = !first_only && !crowded_too && equal > CROWDED * edges.len();
        if self.ratio < 1.0 || crowded {
            return None;
        }
        // `Stars::most`, in tetrahedra, and the budget of `together`, in
        // triangles: by estimate a third of what the columns would cost, at
        // least half a second; never tuned (docs/adr/0002)
        let most = (edges.len() as u64 * n as u64 / 32).max(1 << 22);
        let most = if crowded_too { u64::MAX } else { most };
        let words = width(n);
        let mut walk = self.walk(edges, &[], false, cocycles, words, false);
        if !first_only {
            walk.budget = most as usize;
        }
        // to know which edges have lost their label
        walk.labels.keep_edges = true;
        walk.labels.bare = Some(Vec::new());
        let inv = self
            .multiplicative_inverse
            .iter()
            .map(|&x| x as u32)
            .collect();
        let labels = Labels::new(self.modulus as u32, inv, true);
        let ratio = self.ratio;
        let mut stars = Stars::new(first_only, n, words, labels, ratio, cocycles, slow, most);
        if let Some(tell) = &mut tell {
            tell(0);
        }
        walk.run_by_links(n, &mut stars, tell)?;
        Some((walk.out, stars))
    }

    /// The barcode up to dimension `top`, 1 or 2, in one pass over the edges;
    /// false, with nothing changed, when it is left to the column reduction.
    /// ASAPH_ONE_PASS_H1=0 asks for that, and ASAPH_ONE_PASS_H2=0
    /// where H2 is wanted; ASAPH_ONE_PASS_H2=1 keeps crowded lengths
    /// here.
    pub fn compute_by_links(
        &self,
        top: IndexT,
        births_and_deaths: &mut [Vec<ValueT>],
        cocycles: &mut [Vec<Vec<i32>>],
        do_cocycles: bool,
        progress: Option<&Progress>,
        progress_interval: Duration,
    ) -> bool {
        let first_only = top == 1;
        let asked = switches::forced("ASAPH_ONE_PASS_H2").filter(|_| !first_only);
        if asked == Some(false) || switches::forced("ASAPH_ONE_PASS_H1") == Some(false) {
            return false;
        }
        let slow = !first_only && switches::forced("ASAPH_STARS_SLOW").unwrap_or(false);
        let what = if first_only { "H1" } else { "H1 and H2" };
        let total = self.sorted_edges.as_ref().map_or(0, |e| e.len());
        let progress = progress.filter(|_| total > 0);
        let report = |done: usize, message: String| {
            if let Some(progress) = progress {
                progress(done, total, &message);
            }
        };
        let started = Instant::now();
        let mut last = started;
        let mut tell = |done: usize| {
            if done == 0 || last.elapsed() >= progress_interval {
                report(done, format!("Computing {what}"));
                last = Instant::now();
            }
        };
        let tell = progress
            .is_some()
            .then_some(&mut tell as &mut dyn FnMut(usize));
        let crowded_too = slow || asked == Some(true);
        let done = self.by_links(first_only, do_cocycles, crowded_too, slow, tell);
        let walked = started.elapsed().as_secs_f64();
        let Some((mut one, two)) = done else {
            if switches::stats() {
                eprintln!("PASSSTATS {what} left to the columns s={walked:.4}");
            }
            return false;
        };
        self.report_one_pass(&mut one, &mut births_and_deaths[1], &mut cocycles[1]);
        let counts = format!("{:?}", two.counts);
        if !first_only {
            two.report(self.dist, &mut births_and_deaths[2], &mut cocycles[2]);
        }
        if switches::stats() {
            let rest = started.elapsed().as_secs_f64() - walked;
            let line = format!("s={walked:.4} report_s={rest:.4} {:?}", one.counts);
            if first_only {
                eprintln!("PASSSTATS dim=1 {line}");
            } else {
                eprintln!("STARSTATS {line} {counts}");
            }
        }
        report(total, format!("Completed {what} computation"));
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::algorithm::Ripser;
    use crate::matrix::DenseDistanceMatrix;
    use crate::testing::bits;
    use crate::types::CoefficientT;
    use crate::utils::BinomialCoeffTable;
    use rand::{rngs::StdRng, Rng, SeedableRng};
    use std::sync::Arc;

    /// Bars and cocycles of every dimension from 1 on.
    type Flat = (Vec<Vec<u32>>, Vec<Vec<Vec<i32>>>);

    /// Bars as bits and cocycles of dimensions 1 to `top`, by columns and in
    /// one pass: star by star, every star listed, and without cocycles. Random,
    /// heavily tied, sparse and spherical inputs, and links in many parts.
    #[test]
    fn one_pass_agrees_with_the_column_reduction() {
        let mut rng = StdRng::seed_from_u64(29);
        let (mut bars, mut runs) = ([0; 3], 0);
        for round in 0..700 {
            let n = rng.gen_range(4..34usize);
            let x: Vec<[f32; 3]> = (0..n)
                .map(|_| {
                    let x = [(); 3].map(|_| rng.gen_range(-1.0f32..1.0));
                    let r = x.iter().map(|a| a * a).sum::<f32>().sqrt();
                    x.map(|a| a / r)
                })
                .collect();
            let far = |u: usize, v: usize| -> f32 {
                (0..3)
                    .map(|i| (x[u][i] - x[v][i]).powi(2))
                    .sum::<f32>()
                    .sqrt()
            };
            let mut d = Vec::new();
            for u in 1..n {
                for v in 0..u {
                    d.push(match round % 7 {
                        0 => rng.gen_range(0.1f32..2.0),
                        1 => rng.gen_range(1..5) as f32,
                        2 if rng.gen_bool(0.3) => f32::INFINITY,
                        3 => far(u, v),
                        4 => (far(u, v) * 9.0).round(),
                        // two poles joined to all others, longest edge last
                        5 if u == 1 => 1.9,
                        5 if v < 2 => 1.0 + (u * 2 + v) as f32 / 256.0,
                        5 if rng.gen_bool(0.7) => 3.0,
                        _ => rng.gen_range(1..150) as f32 / 80.0,
                    });
                }
            }
            let m = DenseDistanceMatrix::from_lower_triangle(d).unwrap();
            let threshold = [0.9f32, 1.95, 9.0, 100.0][round / 7 % 4];
            let p = [2, 3, 47][round % 3] as CoefficientT;
            for top in [1, 2] {
                let mut r = Ripser::new(m.clone(), top, threshold, 1.0, p, true).unwrap();
                r.by_links = false;
                r.compute_barcodes();
                let births =
                    |b: &[Vec<ValueT>]| -> Vec<_> { b[1..].iter().map(|b| bits(b)).collect() };
                let columns: Flat = (
                    births(&r.births_and_deaths_by_dim),
                    r.cocycles_by_dim[1..].to_vec(),
                );
                let binom = BinomialCoeffTable::new(n as IndexT, 5).unwrap();
                let sorted = m.short_edges_under_threshold(threshold);
                let applies = sorted
                    .as_deref()
                    .and_then(|edges| crate::engine::one_pass::applies(edges, n, p));
                let edges = sorted.map(Arc::new);
                let by_edges = MatrixReducer::new(&m, threshold, 1.0, p, &binom, edges, applies);
                let pass = |cocycles: bool, slow: bool| -> Option<Flat> {
                    let first_only = top == 1;
                    let (mut one, two) =
                        by_edges.by_links(first_only, cocycles, true, slow, None)?;
                    let mut b = vec![Vec::new(); top as usize + 1];
                    let mut c = vec![Vec::new(); top as usize + 1];
                    by_edges.report_one_pass(&mut one, &mut b[1], &mut c[1]);
                    if !first_only {
                        two.report(&m, &mut b[2], &mut c[2]);
                    }
                    Some((births(&b), c[1..].to_vec()))
                };
                let Some(fast) = pass(true, false) else {
                    continue;
                };
                assert_eq!(fast, columns, "{round} {top}");
                assert_eq!(pass(true, true).unwrap(), columns, "listed, {round} {top}");
                assert_eq!(
                    pass(false, false).unwrap().0,
                    columns.0,
                    "bars, {round} {top}"
                );
                bars[top as usize] += columns.0[top as usize - 1].len() / 2;
                runs += 1;
            }
        }
        assert!(
            runs > 1000 && bars[1] > 3000 && bars[2] > 1000,
            "{runs} {bars:?}"
        );
    }
}
