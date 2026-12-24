// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.
use crate::types::{IndexT, ValueT};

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
            // a u32 counter, as wide as the lengths, so that the loop
            // vectorizes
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

    /// The edges up to the threshold in the order of the filtration, from the
    /// lengths of (1, 0), (2, 0), (2, 1), ...
    ///
    /// A stable radix sort. Largest index first, the edges go into pieces by
    /// the leading bits of their length; every piece is then sorted by the
    /// other bits, up to 11 at a time, or by comparison if it is short. So
    /// equal lengths stay by falling index. Other ways that were tried:
    /// docs/adr/0011.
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
        // The piece of every length of a block; `pieces` for a length above the
        // threshold. A loop of its own, so that it vectorizes.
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
        // One spare place at the end: every length above the threshold is
        // written there, so that the loop below need not test for it.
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
mod tests {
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
