//! Edge sweep: reduce one long column without keeping its coboundary.
//!
//! The ordinary reduction keeps every cofacet of every simplex added to the
//! column in a queue. This keeps only the column itself (the cochain `z`) and
//! walks the edges by length. At an edge `e` = (u, v), u > v, of length `r` the
//! simplices of diameter `r` are `e` plus free vertices, and the few terms of
//! the coboundary of `z` that live there are computed on the spot:
//!   H1: triangle (e, x)       -> k + z(u,x) - z(v,x)
//!   H2: tetrahedron (e, x, y) -> g(x,y) + c(x) - c(y)
//! up to sign. `k` is z(v,u), `c(w)` the coefficient of triangle (e, w) with
//! its sign turned if `odd(u, v, w)`, and `g` the terms of older triangles,
//! those of z that are shorter than `r` (`older_term`). Edges of equal length
//! are taken together, with a queue of the simplices of that length. Pivots
//! appear in the same order, with the same owners and factors, as in the queue
//! version, so bars and cocycles agree.

use super::reduction::{MatrixReducer, PivotOwner};
use super::store::ColumnStore;
use crate::matrix::{Cofacets, DistanceMatrix};
use crate::switches::number;
use crate::types::{
    CoboundaryHeap, CoefficientT, DiameterEntryT, DiameterIndexT, IndexT, PivotVal, ShortEdge,
};
use crate::utils::edge_ends;
use rustc_hash::FxHashMap;
use std::collections::BinaryHeap;
use std::sync::Arc;

/// Additions after which a column goes to the sweep. Why 16, and why it is not
/// the best number for every input: docs/adr/0004.
pub fn sweep_at() -> u64 {
    number("ASAPH_SWEEP_AT").map_or(16, |n| n as u64)
}

/// Length as an ordered integer. The readers have already turned -0.0 into 0.0
/// (docs/adr/0009); + 0.0 does it once more.
#[inline(always)]
fn bits_of(e: &ShortEdge) -> u32 {
    (e.get_diameter() + 0.0).to_bits()
}

/// The end of the run of edges of one length that begins at `i`. Found in
/// doubling steps, because one run can hold nearly every edge.
#[inline(always)]
fn class_end(edges: &[ShortEdge], i: usize) -> usize {
    let bits = bits_of(&edges[i]);
    let mut step = 1;
    while i + step < edges.len() && bits_of(&edges[i + step]) == bits {
        step *= 2;
    }
    let to = edges.len().min(i + step);
    i + edges[i..to].partition_point(|e| bits_of(e) == bits)
}

pub struct Sweeper {
    n: usize,
    words: usize,
    p: u32,
    edges: Arc<Vec<ShortEdge>>,
    /// Row x: the points joined to x by one of the first `filled` edges.
    near: Vec<u64>,
    filled: usize,
    /// Per vertex a, the terms of z at it as (x << 16 | y, coefficient). H2:
    /// the triangles {a, x, y} with x > y; H1: the edges {a, x}, with y = x.
    /// Terms of the length at hand are not in it yet: `sweep_column` keeps them
    /// in its list `own`.
    links: Vec<Vec<(u32, u32)>>,
    linked: Vec<u16>,
    /// H1: z as an antisymmetric matrix
    z: Vec<u8>,
    ztouched: Vec<(u16, u16)>,
    c: Vec<u8>,
    cset: Vec<u64>,
    gval: Vec<u8>,
    gset: Vec<u64>,
    /// Columns it has taken over.
    pub columns: u64,
    /// Edges walked for them.
    pub edges_walked: u64,
    /// Runs of edges of equal length whose simplices were found from the edges.
    pub classes_by_edges: u64,
    /// Those whose simplices were found from the terms of the column.
    pub classes_by_column: u64,
}

/// Is point x in the row? It has to be below 64 times the words of the row: the
/// read is not checked.
#[inline(always)]
fn bit(row: &[u64], x: usize) -> bool {
    // SAFETY: the caller's duty, see above.
    unsafe { *row.get_unchecked(x >> 6) >> (x & 63) & 1 != 0 }
}

/// Bit i set where `a[i] + add != b[i]` modulo p, over 64 entries. All values
/// are below p, and p is at most 127, so that the sum of two fits a byte
/// (`Sweeper::new` refuses larger primes).
#[inline(always)]
fn neq64(a: &[u8], add: u8, b: &[u8], p: u8) -> u64 {
    let (a, b) = (&a[..64], &b[..64]);
    // SAFETY: both slices hold 64 entries, and SSE2 is part of every x86_64.
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::*;
        let (k, pp) = (_mm_set1_epi8(add as i8), _mm_set1_epi8(p as i8));
        let mut m = 0u64;
        for i in 0..4 {
            let s = _mm_add_epi8(_mm_loadu_si128(a.as_ptr().add(16 * i) as *const _), k);
            let s = _mm_min_epu8(s, _mm_sub_epi8(s, pp));
            let e = _mm_cmpeq_epi8(s, _mm_loadu_si128(b.as_ptr().add(16 * i) as *const _));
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
        let (k, pp) = (vdupq_n_u8(add), vdupq_n_u8(p));
        let mut m = 0u64;
        for i in 0..4 {
            let x = vld1q_u8(a.as_ptr().add(16 * i));
            let y = vld1q_u8(b.as_ptr().add(16 * i));
            let s = vaddq_u8(x, k);
            let s = vminq_u8(s, vsubq_u8(s, pp));
            // NEON has no movemask: each byte of the comparison is weighted
            // with its bit and the halves are summed (docs/adr/0024).
            let ne = vmvnq_u8(vceqq_u8(s, y));
            let t = vandq_u8(ne, bits);
            let lo = vaddv_u8(vget_low_u8(t)) as u64;
            let hi = vaddv_u8(vget_high_u8(t)) as u64;
            m |= (lo | (hi << 8)) << (16 * i);
        }
        m
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        let mut m = 0u64;
        for i in 0..64 {
            let s = a[i] as u16 + add as u16;
            let s = if s >= p as u16 { s - p as u16 } else { s };
            m |= ((s != b[i] as u16) as u64) << i;
        }
        m
    }
}

impl Sweeper {
    /// None when the input is not one the sweep handles.
    /// `sorted` is every edge, shortest first, when the caller has the list.
    pub fn new(
        rows: &[f32],
        n: usize,
        threshold: f32,
        modulus: CoefficientT,
        sorted: Option<Arc<Vec<ShortEdge>>>,
    ) -> Option<Self> {
        if rows.len() != n * n || !threshold.is_finite() || !(2..=127).contains(&modulus) {
            return None;
        }
        let edges = sorted.unwrap_or_else(|| {
            let mut edges = Vec::new();
            for u in 1..n {
                for v in 0..u {
                    let d = rows[u * n + v];
                    if d <= threshold {
                        edges.push(ShortEdge::new(d, u, v));
                    }
                }
            }
            ShortEdge::sort(&mut edges);
            Arc::new(edges)
        });
        if edges.windows(2).any(|w| bits_of(&w[0]) > bits_of(&w[1])) {
            return None; // negative lengths
        }
        let words = n.div_ceil(64);
        Some(Self {
            n,
            words,
            p: modulus as u32,
            edges,
            near: vec![0; n * words],
            filled: 0,
            links: vec![Vec::new(); n],
            linked: Vec::new(),
            z: Vec::new(),
            ztouched: Vec::new(),
            c: vec![0; words * 64],
            cset: vec![0; words],
            gval: vec![0; words * 64],
            gset: vec![0; words],
            columns: 0,
            edges_walked: 0,
            classes_by_edges: 0,
            classes_by_column: 0,
        })
    }

    #[inline(always)]
    fn flip(&mut self, i: usize) {
        let (u, v) = self.edges[i].ends();
        self.near[u * self.words + (v >> 6)] ^= 1 << (v & 63);
        self.near[v * self.words + (u >> 6)] ^= 1 << (u & 63);
    }

    fn fill_to(&mut self, target: usize) {
        while self.filled < target {
            self.flip(self.filled);
            self.filled += 1;
        }
        while self.filled > target {
            self.filled -= 1;
            self.flip(self.filled);
        }
    }

    /// Whether z has no term, apart from those in `own`, at the ends of edge `i`.
    #[inline(always)]
    fn no_term_at(&self, i: usize) -> bool {
        let (u, v) = self.edges[i].ends();
        self.links[u].is_empty() && self.links[v].is_empty()
    }

    /// A simplex of z: a triangle a > b > d, or an edge a > b (`d` is not read).
    fn add_link(&mut self, dim: IndexT, [a, b, d]: [usize; 3], c: u32) {
        let of_triangle = [(a, b, d), (b, a, d), (d, a, b)];
        let of_edge = [(a, b, b), (b, a, a)];
        let at: &[_] = if dim == 1 { &of_edge } else { &of_triangle };
        for &(w, x, y) in at {
            if self.links[w].is_empty() {
                self.linked.push(w as u16);
            }
            self.links[w].push(((x as u32) << 16 | y as u32, c));
        }
    }

    fn add_z(&mut self, a: usize, b: usize, c: u32) {
        let stride = self.words * 64;
        let (lo, hi) = (a.min(b), a.max(b));
        self.ztouched.push((lo as u16, hi as u16));
        let s = (self.z[lo * stride + hi] as u32 + c) % self.p;
        self.z[lo * stride + hi] = s as u8;
        self.z[hi * stride + lo] = ((self.p - s) % self.p) as u8;
    }

    fn reset_column(&mut self) {
        for &a in &self.linked {
            self.links[a as usize].clear();
        }
        self.linked.clear();
        let stride = self.words * 64;
        for &(a, b) in &self.ztouched {
            self.z[a as usize * stride + b as usize] = 0;
            self.z[b as usize * stride + a as usize] = 0;
        }
        self.ztouched.clear();
    }

    fn reset_edge(&mut self) {
        for w in 0..self.words {
            let mut m = std::mem::take(&mut self.cset[w]);
            while m != 0 {
                self.c[w * 64 + m.trailing_zeros() as usize] = 0;
                m &= m - 1;
            }
        }
    }

    fn reset_row(&mut self) {
        for w in 0..self.words {
            let mut m = std::mem::take(&mut self.gset[w]);
            while m != 0 {
                self.gval[w * 64 + m.trailing_zeros() as usize] = 0;
                m &= m - 1;
            }
        }
    }
}

/// Everything of the surrounding reduction the sweep reads or adds to.
pub struct Column<'a> {
    pub dim: IndexT,
    pub pivots: &'a FxHashMap<IndexT, PivotVal>,
    /// The birth sides of apparent pairs are not among the columns.
    pub apparent: bool,
    pub store: &'a ColumnStore,
    pub columns: &'a [DiameterIndexT],
    pub reduction: &'a mut CoboundaryHeap,
    /// Additions made by the sweep.
    pub rounds: u64,
}

/// Terms of older triangles at the current edge: ((x << 16 | y), value)
type Older = Vec<(u32, u32)>;

fn merge_older(g: &mut Older, p: u32) {
    g.sort_unstable_by_key(|a| std::cmp::Reverse(a.0));
    g.dedup_by(|b, a| {
        if a.0 == b.0 {
            a.1 = (a.1 + b.1) % p;
            true
        } else {
            false
        }
    });
}

/// True if triangle {u, v, w} has the coefficient -1 in the coboundary of the
/// edge (u, v), u > v. That is so if exactly one of u and v lies below w.
#[inline(always)]
fn odd(u: usize, v: usize, w: usize) -> bool {
    (u < w) ^ (v < w)
}

#[inline(always)]
fn neg_if(b: bool, c: u32, p: u32) -> u32 {
    if b && c != 0 {
        p - c
    } else {
        c
    }
}

/// What triangle {a, x, y}, x > y, with coefficient c adds to g(x, y) at the
/// edge {a, w} (see the top of this file): c with its sign in the tetrahedron
/// {a, w, x, y}, turned if exactly one of `odd(u, v, x)` and `odd(u, v, y)`
/// holds, as in c(x) - c(y).
#[inline(always)]
fn older_term(a: usize, w: usize, x: usize, y: usize, c: u32, p: u32) -> u32 {
    let (u, v) = (a.max(w), a.min(w));
    let rank_odd = (a < w) ^ (x < w) ^ (y < w);
    neg_if(rank_odd ^ odd(u, v, x) ^ odd(u, v, y), c, p)
}

#[inline(always)]
fn top(a: &[u64], b: &[u64]) -> usize {
    for w in (0..a.len()).rev() {
        let m = a[w] & b[w];
        if m != 0 {
            return w * 64 + 63 - m.leading_zeros() as usize;
        }
    }
    usize::MAX
}

impl<M: DistanceMatrix> MatrixReducer<'_, M> {
    fn rank(&self, mut v: [usize; 4], k: usize) -> IndexT {
        v[..k].sort_unstable();
        (0..k)
            .map(|i| self.binomial_coeff.get(v[i] as IndexT, i as IndexT + 1))
            .sum()
    }

    fn unrank3(&self, index: IndexT) -> [usize; 3] {
        let mut o = [0; 3];
        self.binomial_coeff.fill_vertices(index, 2, self.n, &mut o);
        o.map(|v| v as usize)
    }

    /// The simplices of the stored column that `pv` names, its own simplex
    /// first, times the factor that cancels a pivot of coefficient `have`.
    fn stored_simplices(&self, c: &Column, pv: PivotVal, have: u32, out: &mut Vec<DiameterEntryT>) {
        let p = self.modulus as u32;
        let inv = self.multiplicative_inverse[pv.coeff() as usize] as u32;
        let f = (p - have * inv % p) % p;
        let j = c.columns[pv.pos()];
        out.clear();
        out.push(DiameterEntryT::new(
            j.get_diameter(),
            j.get_index(),
            f as CoefficientT,
        ));
        let (d, i, k) = c.store.subrange(pv.pos());
        for q in 0..d.len() {
            out.push(DiameterEntryT::new(
                d[q],
                i[q],
                (k[q] as u32 * f % p) as CoefficientT,
            ));
        }
    }

    /// Continue the reduction of a column whose first uncancelled cofacet is
    /// `pivot`. Returns the pivot nobody owns, or index -1.
    pub fn sweep_column(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        pivot: DiameterEntryT,
    ) -> DiameterEntryT {
        s.columns += 1;
        let start = (pivot.get_diameter() + 0.0).to_bits();
        let mut i = s.edges.partition_point(|e| bits_of(e) < start);
        s.reset_column();
        if c.dim == 1 && s.z.is_empty() {
            s.z = vec![0; s.n * s.words * 64];
        }
        // simplices of z with the current diameter; they join `links` when
        // the diameter is done
        let mut own: Vec<([usize; 3], u32)> = Vec::new();
        for e in c.reduction.plain_entries() {
            self.add_term(s, c.dim, *e, start, &mut own);
        }
        let mut g: Older = Vec::new();
        let mut buf = Vec::new();
        while i < s.edges.len() {
            let j = class_end(&s.edges, i);
            let found = if j - i > 1 {
                self.sweep_ties(s, c, i, j, &mut own, &mut buf)
            } else {
                s.edges_walked += 1;
                if own.is_empty() && s.no_term_at(i) {
                    None
                } else if c.dim == 1 {
                    s.fill_to(i);
                    self.sweep_edge_h1(s, c, i, &mut own, &mut buf)
                } else {
                    s.fill_to(i);
                    let r = self.sweep_edge_h2(s, c, i, &mut own, &mut g, &mut buf);
                    s.reset_edge();
                    r
                }
            };
            if let Some(r) = found {
                return r;
            }
            for (t, k) in own.drain(..) {
                s.add_link(c.dim, t, k);
            }
            i = j;
        }
        DiameterEntryT::new(-1.0, -1, 0)
    }

    /// Note one more term of z. One of the length `bits`, the current one,
    /// waits in `own` until that length is done.
    #[inline(always)]
    fn add_term(
        &self,
        s: &mut Sweeper,
        dim: IndexT,
        e: DiameterEntryT,
        bits: u32,
        own: &mut Vec<([usize; 3], u32)>,
    ) {
        let k = e.get_coefficient() as u32;
        let t = if dim == 1 {
            let (a, b) = edge_ends(e.get_index());
            s.add_z(a, b, k);
            [a, b, 0]
        } else {
            self.unrank3(e.get_index())
        };
        if (e.get_diameter() + 0.0).to_bits() == bits {
            own.push((t, k));
        } else {
            s.add_link(dim, t, k);
        }
    }

    #[inline(always)]
    fn sweep_edge_h1(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        i: usize,
        own: &mut Vec<([usize; 3], u32)>,
        buf: &mut Vec<DiameterEntryT>,
    ) -> Option<DiameterEntryT> {
        let (bits, (u, v)) = (bits_of(&s.edges[i]), s.edges[i].ends());
        let (words, stride, p) = (s.words, s.words * 64, s.p);
        let mut w = words;
        let mut below = u64::MAX;
        while w > 0 {
            let l = s.near[u * words + w - 1] & s.near[v * words + w - 1] & below;
            let at = (w - 1) * 64;
            let k = s.z[v * stride + u];
            let m = if l == 0 {
                0
            } else {
                l & neq64(&s.z[u * stride + at..], k, &s.z[v * stride + at..], p as u8)
            };
            if m == 0 {
                w -= 1;
                below = u64::MAX;
                continue;
            }
            let b = 63 - m.leading_zeros() as usize;
            let x = at + b;
            let r = (k as u32 + s.z[u * stride + x] as u32 + p - s.z[v * stride + x] as u32) % p;
            c.rounds += 1;
            if c.apparent && top(&s.near[u * words..][..words], &s.near[v * words..][..words]) == x
            {
                s.add_z(u, v, p - r);
                own.push(([u, v, 0], p - r));
                let idx = self.rank([u, v, 0, 0], 2);
                c.reduction.push(DiameterEntryT::new(
                    f32::from_bits(bits),
                    idx,
                    (p - r) as CoefficientT,
                ));
                below = (1u64 << b) - 1;
                continue;
            }
            let have = neg_if(v < x && x < u, r, p);
            let idx = self.rank([u, v, x, 0], 3);
            match c.pivots.get(&idx).copied() {
                None => {
                    c.rounds -= 1;
                    return Some(DiameterEntryT::new(
                        f32::from_bits(bits),
                        idx,
                        have as CoefficientT,
                    ));
                }
                Some(pv) => {
                    self.stored_simplices(c, pv, have, buf);
                    for e in buf.iter() {
                        c.reduction.push(*e);
                        self.add_term(s, 1, *e, bits, own);
                    }
                }
            }
        }
        None
    }

    #[inline(always)]
    fn sweep_edge_h2(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        i: usize,
        own: &mut Vec<([usize; 3], u32)>,
        g: &mut Older,
        buf: &mut Vec<DiameterEntryT>,
    ) -> Option<DiameterEntryT> {
        let (bits, (u, v)) = (bits_of(&s.edges[i]), s.edges[i].ends());
        let (words, p) = (s.words, s.p);
        g.clear();
        for (a, w) in [(u, v), (v, u)] {
            let nw = &s.near[w * words..][..words];
            for &(key, k) in &s.links[a] {
                let (x, y) = ((key >> 16) as usize, (key & 0xffff) as usize);
                if bit(nw, x) & bit(nw, y) {
                    g.push((key, older_term(a, w, x, y, k, p)));
                }
            }
        }
        if g.is_empty() && own.is_empty() {
            return None;
        }
        self.sweep_edge_h2_active(s, c, bits, u, v, own, g, buf)
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(never)]
    fn sweep_edge_h2_active(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        bits: u32,
        u: usize,
        v: usize,
        own: &mut Vec<([usize; 3], u32)>,
        g: &mut Older,
        buf: &mut Vec<DiameterEntryT>,
    ) -> Option<DiameterEntryT> {
        let (words, p, diam) = (s.words, s.p, f32::from_bits(bits));
        merge_older(g, p);
        let add_c = |s: &mut Sweeper, t: [usize; 3], k: u32| {
            let w = t[0] + t[1] + t[2] - u - v;
            s.c[w] = ((s.c[w] as u32 + neg_if(odd(u, v, w), k, p)) % p) as u8;
            s.cset[w >> 6] |= 1 << (w & 63);
        };
        for &(t, k) in own.iter() {
            add_c(s, t, k);
        }
        let l: Vec<u64> = (0..words)
            .map(|w| s.near[u * words + w] & s.near[v * words + w])
            .collect();
        for xw in (0..words).rev() {
            let mut xs = l[xw];
            while xs != 0 {
                let x = xw * 64 + 63 - xs.leading_zeros() as usize;
                xs &= !(1u64 << (x & 63));
                'row: loop {
                    // older terms of this row
                    let from = g.partition_point(|e| (e.0 >> 16) as usize > x);
                    for &(key, k) in g[from..].iter().take_while(|e| (e.0 >> 16) as usize == x) {
                        let y = (key & 0xffff) as usize;
                        s.gval[y] = k as u8;
                        s.gset[y >> 6] |= 1 << (y & 63);
                    }
                    let cx = s.c[x];
                    for w in (0..=xw).rev() {
                        let mut m = l[w] & s.near[x * words + w];
                        if w == xw {
                            m &= (1u64 << (x & 63)) - 1;
                        }
                        let gs = s.gset[w] & m;
                        let mut plain = m & !gs;
                        if cx == 0 {
                            plain &= s.cset[w];
                        }
                        let mut diff = 0;
                        if plain != 0 {
                            // no older term here, g = 0: something is left over
                            // where c(x) != c(y)
                            let cxs = [cx; 64];
                            diff = plain & neq64(&s.c[w * 64..], 0, &cxs, p as u8);
                        }
                        let mut q = gs;
                        while q != 0 {
                            let y = w * 64 + q.trailing_zeros() as usize;
                            if (s.gval[y] as u32 + cx as u32) % p != s.c[y] as u32 {
                                diff |= q & q.wrapping_neg();
                            }
                            q &= q - 1;
                        }
                        while diff != 0 {
                            let b = 63 - diff.leading_zeros() as usize;
                            diff &= !(1u64 << b);
                            let y = w * 64 + b;
                            let r = (s.gval[y] as u32 + cx as u32 + p - s.c[y] as u32) % p;
                            c.rounds += 1;
                            if c.apparent && top(&l, &s.near[y * words..][..words]) == x {
                                s.c[y] = ((s.c[y] as u32 + r) % p) as u8;
                                s.cset[w] |= 1u64 << b;
                                let k = neg_if(odd(u, v, y), r, p);
                                let mut t = [u, v, y];
                                t.sort_unstable_by(|a, b| b.cmp(a));
                                own.push((t, k));
                                c.reduction.push(DiameterEntryT::new(
                                    diam,
                                    self.rank([u, v, y, 0], 3),
                                    k as CoefficientT,
                                ));
                                continue;
                            }
                            let have = neg_if(odd(u, v, x) ^ odd(u, v, y), r, p);
                            let idx = self.rank([u, v, x, y], 4);
                            let Some(pv) = c.pivots.get(&idx).copied() else {
                                c.rounds -= 1;
                                s.reset_row();
                                return Some(DiameterEntryT::new(diam, idx, have as CoefficientT));
                            };
                            self.stored_simplices(c, pv, have, buf);
                            for e in buf.iter() {
                                c.reduction.push(*e);
                                let t = self.unrank3(e.get_index());
                                let k = e.get_coefficient() as u32;
                                if (e.get_diameter() + 0.0).to_bits() == bits {
                                    own.push((t, k));
                                    add_c(s, t, k);
                                    continue;
                                }
                                s.add_link(2, t, k);
                                for (a, o) in [(u, v), (v, u)] {
                                    let Some(q) = t.iter().position(|&z| z == a) else {
                                        continue;
                                    };
                                    let (x, y) = [(t[1], t[2]), (t[0], t[2]), (t[0], t[1])][q];
                                    let no = &s.near[o * words..][..words];
                                    if bit(no, x) && bit(no, y) {
                                        let key = (x as u32) << 16 | y as u32;
                                        g.push((key, older_term(a, o, x, y, k, p)));
                                    }
                                }
                            }
                            merge_older(g, p);
                            s.reset_row();
                            continue 'row;
                        }
                    }
                    s.reset_row();
                    break;
                }
            }
        }
        None
    }

    /// The cofacets of `simplex` whose diameter is the length `bits`.
    #[inline(always)]
    fn cofacets_of_length(
        &self,
        simplex: DiameterEntryT,
        dim: IndexT,
        bits: u32,
        mut found: impl FnMut(DiameterEntryT),
    ) {
        let diam = f32::from_bits(bits);
        let (dist, binom, p) = (self.dist, self.binomial_coeff, self.modulus);
        Cofacets::new(simplex, dim, dist, binom, p, diam).for_each_under(diam, |f, _| {
            if (f.get_diameter() + 0.0).to_bits() == bits {
                let (index, k) = (f.get_index(), f.get_coefficient());
                found(DiameterEntryT::new(diam, index, k));
            }
            true
        });
    }

    /// Several edges share the length: queues the simplices of that diameter
    /// and reduces them in order. Returns the pivot nobody owns, if there is
    /// one.
    ///
    /// The simplices are found from the edges of the run or from the terms of
    /// the column, whichever looks like less work: a run can hold nearly every
    /// edge.
    #[inline(never)]
    fn sweep_ties(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        i: usize,
        j: usize,
        own: &mut Vec<([usize; 3], u32)>,
        buf: &mut Vec<DiameterEntryT>,
    ) -> Option<DiameterEntryT> {
        let (words, p, n) = (s.words, s.p, s.n);
        let bits = bits_of(&s.edges[i]);
        let diam = f32::from_bits(bits);
        let mut found = Vec::new();
        let terms = c.reduction.plain_entries();
        // An edge of the run is taken to cost as much as testing 8 points for a
        // term (docs/adr/0004). After a split `plain_entries` shows only part
        // of the terms.
        if c.reduction.is_plain() && terms.len() * n < 8 * (j - i) {
            s.classes_by_column += 1;
            for &e in terms {
                self.cofacets_of_length(e, c.dim, bits, |f| found.push(f));
            }
        } else if own.is_empty() && (i..j).all(|e| s.no_term_at(e)) {
            s.edges_walked += (j - i) as u64;
        } else {
            s.fill_to(j);
            s.edges_walked += (j - i) as u64;
            s.classes_by_edges += 1;
            let rows = self.dist.rows();
            let is_r = |a: usize, b: usize| (rows[a * n + b] + 0.0).to_bits() == bits;
            for e in i..j {
                let (u, v) = s.edges[e].ends();
                for (a, w) in [(u, v), (v, u)] {
                    let nw = &s.near[w * words..][..words];
                    for &(key, k) in &s.links[a] {
                        let (x, y) = ((key >> 16) as usize, (key & 0xffff) as usize);
                        // count a term once: from the first of its tied edges
                        if !(bit(nw, x) & bit(nw, y))
                            || (x < a && is_r(x, w))
                            || (y < a && is_r(y, w))
                        {
                            continue;
                        }
                        let (index, odd) = if c.dim == 1 {
                            (self.rank([a, w, x, 0], 3), (a < w) ^ (x < w))
                        } else {
                            (self.rank([a, w, x, y], 4), (a < w) ^ (x < w) ^ (y < w))
                        };
                        let k = neg_if(odd, k, p) as CoefficientT;
                        found.push(DiameterEntryT::new(diam, index, k));
                    }
                }
            }
            for &(t, k) in own.iter() {
                let index = self.rank([t[0], t[1], t[2], 0], c.dim as usize + 1);
                let e = DiameterEntryT::new(diam, index, k as CoefficientT);
                self.cofacets_of_length(e, c.dim, bits, |f| found.push(f));
            }
        }
        let mut q = BinaryHeap::from(found);
        while let Some(mut e) = q.pop() {
            let mut k = e.get_coefficient() as u32;
            while q.peek().is_some_and(|f| f.get_index() == e.get_index()) {
                k = (k + q.pop().unwrap().get_coefficient() as u32) % p;
            }
            if k == 0 {
                continue;
            }
            e.set_coefficient(k as CoefficientT);
            match self.pivot_owner(e, c.dim, c.pivots, c.apparent) {
                PivotOwner::Nobody => return Some(e),
                PivotOwner::Apparent(mut f) => {
                    f.set_coefficient(self.modulus - f.get_coefficient());
                    buf.clear();
                    buf.push(f);
                }
                PivotOwner::Stored(pv) => self.stored_simplices(c, pv, k, buf),
            }
            c.rounds += 1;
            q.push(e);
            for f in buf.iter() {
                c.reduction.push(*f);
                self.cofacets_of_length(*f, c.dim, bits, |g| q.push(g));
                self.add_term(s, c.dim, *f, bits, own);
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_class_ends_where_the_length_changes() {
        for sizes in [vec![1, 1, 2, 3, 1], vec![40, 1, 1000, 2], vec![1], vec![7]] {
            let mut edges = Vec::new();
            for (k, &size) in sizes.iter().enumerate() {
                for _ in 0..size {
                    let zero = if edges.len() % 2 == 0 { 0.0 } else { -0.0 };
                    edges.push(ShortEdge::new(if k == 0 { zero } else { k as f32 }, 2, 1));
                }
            }
            for i in 0..edges.len() {
                let bits = bits_of(&edges[i]);
                let one_by_one = (i..edges.len()).find(|&j| bits_of(&edges[j]) != bits);
                assert_eq!(class_end(&edges, i), one_by_one.unwrap_or(edges.len()));
            }
        }
    }
}
