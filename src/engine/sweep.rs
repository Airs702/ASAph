//! Edge sweep: reduce one long column without keeping its coboundary.
//!
//! The ordinary reduction keeps every cofacet of every simplex added to the
//! column in a queue. This keeps only the column itself (the cochain `z`) and
//! walks the edges by length. At edge `e` of length `r` the simplices of
//! diameter `r` are `e` plus free vertices, and the few terms of the
//! coboundary of `z` that live there are computed on the spot:
//!   H1: triangle (e, x)       -> k + z(u,x) - z(v,x)
//!   H2: tetrahedron (e, x, y) -> g(x,y) + c(x) - c(y)
//! up to sign, `c(w)` being the coefficient of triangle (e, w) and `g` the
//! terms of older triangles. Pivots appear in the same order, with the same
//! owners and factors, as in the queue version, so bars and cocycles agree.

use super::apparent::ApparentOracle;
use super::reduction::{MatrixReducer, PivotLookup, PivotOwner};
use crate::ripser::matrix::traits::*;
use crate::ripser::types::*;
use std::collections::BinaryHeap;
use std::sync::Arc;

/// Additions after which a column goes to the sweep. One addition may bring a
/// whole stored column, each simplex of it with about n cofacets to queue, so
/// a column changes over early.
pub fn sweep_at() -> u64 {
    std::env::var("CANNS_RIPSER_SWEEP_AT")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(16)
}

/// Length as an ordered integer; + 0.0 turns -0.0 into 0.0.
#[inline(always)]
fn bits_of(e: &ShortEdge) -> u32 {
    (e.get_diameter() + 0.0).to_bits()
}

pub struct Sweeper {
    n: usize,
    words: usize,
    p: u32,
    edges: Arc<Vec<ShortEdge>>,
    /// near[x] = points joined to x by one of the first `filled` edges
    near: Vec<u64>,
    filled: usize,
    /// H2: per vertex a, the (x > y, coefficient) of triangles {a, x, y} of z
    links: Vec<Vec<(u32, u32)>>,
    linked: Vec<u16>,
    /// H1: z as an antisymmetric matrix
    z: Vec<u8>,
    ztouched: Vec<(u16, u16)>,
    c: Vec<u8>,
    cset: Vec<u64>,
    gval: Vec<u8>,
    gset: Vec<u64>,
    pub columns: u64,
    pub edges_walked: u64,
    pub edges_active: u64,
    pub link_reads: u64,
}

#[inline(always)]
fn bit(row: &[u64], x: usize) -> bool {
    unsafe { *row.get_unchecked(x >> 6) >> (x & 63) & 1 != 0 }
}

/// Bit i set where a[i] + add (mod p) != b[i], over 64 entries.
#[inline(always)]
fn neq64(a: &[u8], add: u8, b: &[u8], p: u8) -> u64 {
    let (a, b) = (&a[..64], &b[..64]);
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
    #[cfg(not(target_arch = "x86_64"))]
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
            edges_active: 0,
            link_reads: 0,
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

    fn add_link(&mut self, t: [usize; 3], c: u32) {
        let [a, b, d] = t; // a > b > d
        for (w, x, y) in [(a, b, d), (b, a, d), (d, a, b)] {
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
pub struct Column<'a, 'b> {
    pub dim: IndexT,
    pub lookup: &'a PivotLookup<'b>,
    pub before: usize,
    pub apparent: bool,
    pub store: &'a crate::ripser::core::reduction::StoreT,
    pub columns: &'a [DiameterIndexT],
    pub reduction: &'a mut WorkingT,
    pub rounds: u64,
    pub otf_rounds: u64,
}

/// Terms of older triangles at the current edge: ((x << 16 | y), value)
type Older = Vec<(u32, u32)>;

fn merge_older(g: &mut Older, p: u32) {
    g.sort_unstable_by(|a, b| b.0.cmp(&a.0));
    g.dedup_by(|b, a| {
        if a.0 == b.0 {
            a.1 = (a.1 + b.1) % p;
            true
        } else {
            false
        }
    });
}

/// Sign (+1 -> false) of w against the edge u > v: parity of {u, v below w}.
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

/// The term triangle {a, x, y} (x > y) contributes to tetrahedron
/// {a, w, x, y}, in the primed sign convention of edge {a, w}.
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

impl<M> MatrixReducer<M>
where
    M: DistanceMatrix + VertexBirth + EdgeProvider + HasCofacets + Sync,
{
    fn sweep_oracle(&self) -> ApparentOracle<'_, M> {
        ApparentOracle {
            dist: &self.dist,
            n: self.n,
            threshold: self.threshold,
            binomial_coeff: &self.binomial_coeff,
            modulus: self.modulus,
        }
    }

    fn rank(&self, mut v: [usize; 4], k: usize) -> IndexT {
        v[..k].sort_unstable();
        (0..k)
            .map(|i| self.binomial_coeff.get(v[i] as IndexT, i as IndexT + 1))
            .sum()
    }

    fn unrank3(&self, index: IndexT) -> [usize; 3] {
        let mut o = [0; 16];
        self.sweep_oracle().fill_vertices(index, 2, &mut o);
        [o[2] as usize, o[1] as usize, o[0] as usize]
    }

    /// The simplices of stored column `j` times the factor that cancels a
    /// pivot of coefficient `have`, its own simplex first.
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
        s.fill_to(i);
        s.reset_column();
        if c.dim == 1 && s.z.is_empty() {
            s.z = vec![0; s.n * s.words * 64];
        }
        // simplices of z with the current diameter; they join `links` when
        // the diameter is done
        let mut own: Vec<([usize; 3], u32)> = Vec::new();
        for e in c.reduction.plain_entries() {
            let k = e.get_coefficient() as u32;
            if c.dim == 1 {
                let (a, b) = self.get_edge_vertices(e.get_index(), self.n);
                s.add_z(a as usize, b as usize, k);
            } else {
                let t = self.unrank3(e.get_index());
                if (e.get_diameter() + 0.0).to_bits() == start {
                    own.push((t, k));
                } else {
                    s.add_link(t, k);
                }
            }
        }
        let mut g: Older = Vec::new();
        let mut buf = Vec::new();
        while i < s.edges.len() {
            let bits = bits_of(&s.edges[i]);
            let mut j = i + 1;
            while j < s.edges.len() && bits_of(&s.edges[j]) == bits {
                j += 1;
            }
            s.edges_walked += (j - i) as u64;
            let found = if j - i > 1 {
                self.sweep_ties(s, c, i, j, &mut own, &mut buf)
            } else if c.dim == 1 {
                self.sweep_edge_h1(s, c, i, &mut buf)
            } else {
                let r = self.sweep_edge_h2(s, c, i, &mut own, &mut g, &mut buf);
                s.reset_edge();
                r
            };
            if let Some(r) = found {
                return r;
            }
            for (t, k) in own.drain(..) {
                s.add_link(t, k);
            }
            s.fill_to(j);
            i = j;
        }
        DiameterEntryT::new(-1.0, -1, 0)
    }

    #[inline(always)]
    fn sweep_edge_h1(
        &self,
        s: &mut Sweeper,
        c: &mut Column,
        i: usize,
        buf: &mut Vec<DiameterEntryT>,
    ) -> Option<DiameterEntryT> {
        let (bits, (u, v)) = (bits_of(&s.edges[i]), s.edges[i].ends());
        let (words, stride, p) = (s.words, s.words * 64, s.p);
        let mut active = false;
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
            if !active {
                active = true;
                s.edges_active += 1;
            }
            let b = 63 - m.leading_zeros() as usize;
            let x = at + b;
            let r = (k as u32 + s.z[u * stride + x] as u32 + p - s.z[v * stride + x] as u32) % p;
            c.rounds += 1;
            if c.apparent && top(&s.near[u * words..][..words], &s.near[v * words..][..words]) == x
            {
                c.otf_rounds += 1;
                s.add_z(u, v, p - r);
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
            match c.lookup.get(idx, c.before) {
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
                        let (a, b) = self.get_edge_vertices(e.get_index(), self.n);
                        s.add_z(a as usize, b as usize, e.get_coefficient() as u32);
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
        s.link_reads += (s.links[u].len() + s.links[v].len()) as u64;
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
        s.edges_active += 1;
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
                            // c[y] + 0 != cx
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
                                c.otf_rounds += 1;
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
                            let Some(pv) = c.lookup.get(idx, c.before) else {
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
                                s.add_link(t, k);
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

    /// Several edges share the length: queue the simplices of this diameter.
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
        s.fill_to(j);
        let rows = self.dist.rows();
        let is_r = |a: usize, b: usize| (rows[a * n + b] + 0.0).to_bits() == bits;
        let mut q: BinaryHeap<DiameterEntryT> = BinaryHeap::new();
        let spread = |e: DiameterEntryT, q: &mut BinaryHeap<DiameterEntryT>| {
            let mut it = self.dist.cofacet_enumerator(
                e,
                c.dim,
                self.n,
                &self.binomial_coeff,
                self.modulus,
                self.threshold,
            );
            while it.has_next(true) {
                let f = it.next();
                if (f.get_diameter() + 0.0).to_bits() == bits {
                    q.push(DiameterEntryT::new(
                        diam,
                        f.get_index(),
                        f.get_coefficient(),
                    ));
                }
            }
        };
        for e in i..j {
            let (u, v) = s.edges[e].ends();
            if c.dim == 1 {
                let stride = words * 64;
                for w in 0..words {
                    let mut m = s.near[u * words + w] & s.near[v * words + w];
                    while m != 0 {
                        let x = w * 64 + m.trailing_zeros() as usize;
                        m &= m - 1;
                        // count a triangle once: from the first of its tied edges
                        let me = (u, v);
                        if (is_r(u, x) && (u.max(x), u.min(x)) < me)
                            || (is_r(v, x) && (v.max(x), v.min(x)) < me)
                        {
                            continue;
                        }
                        let r = (s.z[v * stride + u] as u32 + s.z[u * stride + x] as u32 + p
                            - s.z[v * stride + x] as u32)
                            % p;
                        if r != 0 {
                            let k = neg_if(v < x && x < u, r, p);
                            q.push(DiameterEntryT::new(
                                diam,
                                self.rank([u, v, x, 0], 3),
                                k as CoefficientT,
                            ));
                        }
                    }
                }
                continue;
            }
            for (a, w) in [(u, v), (v, u)] {
                let nw = &s.near[w * words..][..words];
                s.link_reads += s.links[a].len() as u64;
                for &(key, k) in &s.links[a] {
                    let (x, y) = ((key >> 16) as usize, (key & 0xffff) as usize);
                    if bit(nw, x) & bit(nw, y) && !(x < a && is_r(x, w)) && !(y < a && is_r(y, w)) {
                        let k = neg_if((a < w) ^ (x < w) ^ (y < w), k, p);
                        q.push(DiameterEntryT::new(
                            diam,
                            self.rank([a, w, x, y], 4),
                            k as CoefficientT,
                        ));
                    }
                }
            }
        }
        for &(t, k) in own.iter() {
            spread(
                DiameterEntryT::new(diam, self.rank([t[0], t[1], t[2], 0], 3), k as CoefficientT),
                &mut q,
            );
        }
        while let Some(mut e) = q.pop() {
            let mut k = e.get_coefficient() as u32;
            while q.peek().is_some_and(|f| f.get_index() == e.get_index()) {
                k = (k + q.pop().unwrap().get_coefficient() as u32) % p;
            }
            if k == 0 {
                continue;
            }
            e.set_coefficient(k as CoefficientT);
            match self.pivot_owner(e, c.dim, c.lookup, c.before, c.apparent) {
                PivotOwner::Nobody => return Some(e),
                PivotOwner::Apparent(mut f) => {
                    f.set_coefficient(self.modulus - f.get_coefficient());
                    c.otf_rounds += 1;
                    buf.clear();
                    buf.push(f);
                }
                PivotOwner::Stored(pv) => self.stored_simplices(c, pv, k, buf),
            }
            c.rounds += 1;
            q.push(e);
            for f in buf.iter() {
                c.reduction.push(*f);
                spread(*f, &mut q);
                let k = f.get_coefficient() as u32;
                if c.dim == 1 {
                    let (a, b) = self.get_edge_vertices(f.get_index(), self.n);
                    s.add_z(a as usize, b as usize, k);
                } else {
                    let t = self.unrank3(f.get_index());
                    if (f.get_diameter() + 0.0).to_bits() == bits {
                        own.push((t, k));
                    } else {
                        s.add_link(t, k);
                    }
                }
            }
        }
        None
    }
}
