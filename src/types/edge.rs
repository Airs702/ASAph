// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.
use crate::types::{IndexT, ValueT};

/// An edge u > v of a filtration on at most `MAX_POINTS` points, in 8 bytes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShortEdge {
    diameter: ValueT,
    u: u16,
    v: u16,
}

/// What turns a length into the number of its piece.
#[derive(Clone, Copy)]
struct PieceSpec {
    threshold: ValueT,
    low: i32,
    shift: u32,
    pieces: u32,
}

/// From this many threads on, the scatter writes the edges a line of 8 at a
/// time, with stores that do not read the line of the block first; below it
/// they cost more than they save (docs/adr/0020).
#[cfg(target_arch = "x86_64")]
const STREAM_FROM: usize = 4;

/// The block the threads scatter the edges into. The places a thread writes
/// are its own, and the block outlives every thread that holds this.
#[derive(Clone, Copy)]
struct ScatterPtr(*mut ShortEdge);

// SAFETY: the pointer is only used to write to places that belong to one
// thread alone, inside a block that is alive for as long as it is held.
unsafe impl Send for ScatterPtr {}
unsafe impl Sync for ScatterPtr {}

impl ScatterPtr {
    /// Writes an edge at `at`.
    ///
    /// # Safety
    /// `at` lies inside the block, and no other thread writes it meanwhile.
    #[inline(always)]
    unsafe fn write(&self, at: u32, edge: ShortEdge) {
        self.0.add(at as usize).write(edge)
    }

    /// Writes the 8 bytes of an edge at `at`.
    ///
    /// # Safety
    /// As for `write`, and the block starts at a multiple of 8 bytes.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn write_bits(&self, at: u32, bits: u64) {
        self.0.add(at as usize).cast::<u64>().write(bits)
    }

    /// Writes 8 edges at `at` without reading the line of the block first.
    ///
    /// # Safety
    /// As for `write_bits`, and `at` is a place where a line of the block
    /// begins.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn write_line(&self, at: u32, line: &[u64; 8]) {
        use std::arch::x86_64::_mm_stream_si64;
        let to = self.0.add(at as usize).cast::<i64>();
        for (i, bits) in line.iter().enumerate() {
            _mm_stream_si64(to.add(i), *bits as i64);
        }
    }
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
    fn kept(lengths: &[ValueT], threshold: ValueT, threads: usize) -> (usize, i32, i32) {
        let block = |block: &[ValueT]| {
            let (mut count, mut low, mut high) = (0usize, i32::MAX, i32::MIN);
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
            (count, low, high)
        };
        crate::utils::over_blocks(
            lengths,
            4096,
            threads,
            (0, i32::MAX, i32::MIN),
            block,
            |a, b| (a.0 + b.0, a.1.min(b.1), a.2.max(b.2)),
        )
    }

    /// The pieces of a block of lengths; one that is too long gets the number
    /// `pieces`. A loop of its own, so that it vectorizes.
    #[inline(always)]
    fn number(to: &mut [u32], block: &[ValueT], spec: PieceSpec) {
        for (to, &d) in to.iter_mut().zip(block) {
            let piece = Self::rank(d).wrapping_sub(spec.low) as u32 >> spec.shift;
            *to = if d <= spec.threshold {
                piece
            } else {
                spec.pieces
            };
        }
    }

    /// How many edges of every piece the lengths `from..to` hold; the lengths
    /// that are left out are counted in the last place.
    fn count_pieces(
        lengths: &[ValueT],
        from: usize,
        to: usize,
        longest_row: usize,
        spec: PieceSpec,
    ) -> Vec<u32> {
        let mut here = vec![0u32; spec.pieces as usize + 1];
        let mut numbers = vec![0u32; longest_row.max(1024)];
        for block in lengths[from..to].chunks(1024) {
            let numbers = &mut numbers[..block.len()];
            Self::number(numbers, block, spec);
            for &k in &*numbers {
                here[k as usize] += 1;
            }
        }
        here
    }

    /// The edges of the rows `lowest..=highest`, the longest row first, into
    /// the places `own` names. Row `u` is the `u` lengths from
    /// `first + u * (u - 1) / 2` on.
    ///
    /// # Safety
    /// Every place `own` names lies inside the block of `edges`, and no other
    /// thread writes it while this runs.
    unsafe fn scatter_rows(
        lengths: &[ValueT],
        first: usize,
        lowest: usize,
        highest: usize,
        own: &mut [u32],
        edges: ScatterPtr,
        spec: PieceSpec,
    ) {
        let mut numbers = vec![0u32; highest.max(1024)];
        for u in (lowest..=highest).rev() {
            let at = first + u * (u - 1) / 2;
            let row = &lengths[at..at + u];
            let numbers = &mut numbers[..u];
            Self::number(numbers, row, spec);
            for v in (0..u).rev() {
                let place = &mut own[numbers[v] as usize];
                edges.write(*place, Self::new(row[v], u, v));
                *place += (numbers[v] != spec.pieces) as u32;
            }
        }
    }

    /// The edges of the rows `lowest..=highest` into the places `own` names:
    /// a line of 8 edges at a time where `lines` asks for it, one by one
    /// otherwise.
    ///
    /// # Safety
    /// As for `scatter_rows`, and the block of `edges` starts at a multiple of
    /// 8 bytes when `lines` is set.
    #[allow(clippy::too_many_arguments)]
    unsafe fn scatter(
        lengths: &[ValueT],
        first: usize,
        lowest: usize,
        highest: usize,
        own: &mut [u32],
        edges: ScatterPtr,
        spec: PieceSpec,
        lines: bool,
    ) {
        #[cfg(target_arch = "x86_64")]
        if lines {
            return Self::scatter_lines(lengths, first, lowest, highest, own, edges, spec);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = lines;
        Self::scatter_rows(lengths, first, lowest, highest, own, edges, spec)
    }

    /// The edges of the rows `lowest..=highest` into the places `own` names, as
    /// `scatter_rows` does, a line of 8 edges of a piece at a time: the line is
    /// written with stores that do not read the line of the block first. The
    /// first edges of a piece and the last ones, which do not fill a line, go
    /// with ordinary stores.
    ///
    /// # Safety
    /// As for `scatter_rows`, and the block of `edges` starts at a multiple of
    /// 8 bytes.
    #[cfg(target_arch = "x86_64")]
    unsafe fn scatter_lines(
        lengths: &[ValueT],
        first: usize,
        lowest: usize,
        highest: usize,
        own: &mut [u32],
        edges: ScatterPtr,
        spec: PieceSpec,
    ) {
        use std::arch::x86_64::_mm_sfence;
        let pieces = spec.pieces as usize;
        let mut numbers = vec![0u32; highest.max(1024)];
        // a line of 8 edges for every piece, and how many it holds
        let mut lines = vec![[0u64; 8]; pieces];
        let mut fill = vec![0u8; pieces];
        // The first edges of a piece go with ordinary stores, up to the place
        // where a line of the block begins.
        let bias = (edges.0 as usize / 8) % 8;
        let mut head = vec![0u8; pieces];
        for k in 0..pieces {
            head[k] = ((8 - ((bias + own[k] as usize) % 8)) % 8) as u8;
        }
        for u in (lowest..=highest).rev() {
            let at = first + u * (u - 1) / 2;
            let row = &lengths[at..at + u];
            let numbers = &mut numbers[..u];
            Self::number(numbers, row, spec);
            for v in (0..u).rev() {
                let k = numbers[v] as usize;
                if k == pieces {
                    continue;
                }
                // an edge is 8 bytes, and so is a u64
                let bits = std::mem::transmute::<Self, u64>(Self::new(row[v], u, v));
                if head[k] > 0 {
                    head[k] -= 1;
                    edges.write_bits(own[k], bits);
                    own[k] += 1;
                    continue;
                }
                let at = fill[k] as usize;
                lines[k][at] = bits;
                if at == 7 {
                    edges.write_line(own[k], &lines[k]);
                    own[k] += 8;
                    fill[k] = 0;
                } else {
                    fill[k] = (at + 1) as u8;
                }
            }
        }
        for k in 0..pieces {
            for &bits in &lines[k][..fill[k] as usize] {
                edges.write_bits(own[k], bits);
                own[k] += 1;
            }
        }
        // the stores that do not go through the cache are there before the
        // sort reads the edges
        _mm_sfence();
    }

    /// The bits of a length that its piece leaves out, `width` at a time.
    #[inline(always)]
    fn digit(e: &Self, low: i32, width: u32, i: u32) -> usize {
        (Self::rank(e.diameter).wrapping_sub(low) as u32 >> (i * width)) as usize
            & ((1 << width) - 1)
    }

    /// One piece, sorted by the bits of its lengths that the pieces leave out,
    /// up to 11 at a time. `other` and `counts` are scratch; `other` grows to
    /// the length of the piece.
    fn sort_piece(
        piece: &mut [Self],
        other: &mut Vec<Self>,
        counts: &mut [u32],
        low: i32,
        width: u32,
        digits: u32,
    ) {
        if piece.len() < 64 {
            Self::sort(piece);
            return;
        }
        counts.fill(0);
        for e in &*piece {
            for i in 0..digits {
                counts[(i as usize) << width | Self::digit(e, low, width, i)] += 1;
            }
        }
        if other.len() < piece.len() {
            other.resize(piece.len(), Self::new(0.0, 1, 0));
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
                let at = &mut counts[Self::digit(e, low, width, i)];
                b[*at as usize] = *e;
                *at += 1;
            }
            std::mem::swap(&mut a, &mut b);
        }
        if digits % 2 == 1 {
            b.copy_from_slice(a);
        }
    }

    /// A block of `count` edges that are all zero, without writing them: the
    /// pages are asked for huge before the scatter writes every one of them.
    fn zeroed(count: usize) -> Vec<Self> {
        let layout = std::alloc::Layout::array::<Self>(count).expect("the edges fit in memory");
        // SAFETY: the layout is not empty; a zeroed edge is a valid edge, and
        // the block goes to a `Vec` that frees it with the same layout.
        unsafe {
            let block = std::alloc::alloc_zeroed(layout).cast::<Self>();
            if block.is_null() {
                std::alloc::handle_alloc_error(layout);
            }
            let mut edges = Vec::from_raw_parts(block, count, count);
            crate::utils::huge_pages(&mut edges);
            edges
        }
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
        let threads = crate::switches::prep_threads(lengths.len());
        Self::sorted_from_on(lengths, threshold, threads)
    }

    /// `sorted_from` with the number of threads that read the lengths, scatter
    /// the edges and sort the pieces. What comes out is the same for any number
    /// of them.
    pub(crate) fn sorted_from_on(
        lengths: &[ValueT],
        threshold: ValueT,
        threads: usize,
    ) -> Vec<Self> {
        let (count, low, high) = Self::kept(lengths, threshold, threads);
        if count == 0 {
            return Vec::new();
        }
        let span = high.wrapping_sub(low) as u32;
        // some thousand edges to a piece
        let leading = (count >> 10).clamp(2, 1 << 11).ilog2();
        let shift = (32 - span.leading_zeros()).saturating_sub(leading);
        let pieces = (span >> shift) as usize + 1;
        let spec = PieceSpec {
            threshold,
            low,
            shift,
            pieces: pieces as u32,
        };
        let points = (1..)
            .find(|n| n * (n + 1) / 2 >= lengths.len())
            .unwrap_or(0)
            + 1;
        // The rows from `points - 1` down to 1, in ranges of about the same
        // size, the longest rows first: the order the edges of a piece are
        // written in. Row `u` is the `u` lengths from `first + u * (u - 1) / 2`
        // on, `first` being the place of the first row.
        let total = points * (points - 1) / 2;
        let first = lengths.len() - total;
        let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(threads.max(1));
        let per = total.div_ceil(threads.max(1));
        let mut highest = points - 1;
        let mut in_range = 0;
        for u in (1..points).rev() {
            in_range += u;
            if in_range >= per || u == 1 {
                ranges.push((u, highest));
                highest = u - 1;
                in_range = 0;
            }
        }
        // How many edges of every piece a range holds; the lengths that are
        // left out are counted in the last place.
        let counts: Vec<Vec<u32>> = Self::over_ranges(threads, &ranges, |_, (lowest, highest)| {
            Self::count_pieces(
                lengths,
                first + lowest * (lowest - 1) / 2,
                first + highest * (highest - 1) / 2 + highest,
                highest,
                spec,
            )
        });
        // Where the edges of a range go: the pieces in turn, the ranges in turn
        // within a piece, and behind all of them one place for the lengths that
        // the range leaves out. These places are SPARE edges apart, or the
        // threads would write to the same line of the cache all the time.
        const SPARE: usize = 16;
        let nothing = Self::new(0.0, 1, 0);
        let mut edges = Self::zeroed(count + SPARE * (ranges.len() + 1));
        let mut starts: Vec<usize> = Vec::with_capacity(pieces + 1);
        let mut sum = 0;
        for k in 0..pieces {
            starts.push(sum);
            sum += counts.iter().map(|here| here[k] as usize).sum::<usize>();
        }
        starts.push(sum);
        let mut offsets: Vec<Vec<u32>> = Vec::with_capacity(ranges.len());
        let mut running = starts[..pieces].to_vec();
        for (index, here) in counts.iter().enumerate() {
            let mut own: Vec<u32> = running.iter().map(|&at| at as u32).collect();
            own.push((count + SPARE * (index + 1)) as u32);
            offsets.push(own);
            for (at, &n) in running.iter_mut().zip(&here[..pieces]) {
                *at += n as usize;
            }
        }
        // Every range writes its edges, the longest row first. The places of
        // two ranges never meet: within a piece they follow one another.
        let edges_at = ScatterPtr(edges.as_mut_ptr());
        // Lines of 8 edges written without reading the line of the block first
        // pay from STREAM_FROM threads on, and want a block that starts at a
        // multiple of 8 bytes (docs/adr/0020).
        #[cfg(target_arch = "x86_64")]
        let lines = threads >= STREAM_FROM
            && (edges_at.0 as usize).is_multiple_of(8)
            && !crate::switches::forced("ASAPH_SCATTER_PLAIN").unwrap_or(false);
        #[cfg(not(target_arch = "x86_64"))]
        let lines = false;
        Self::over_ranges(threads, &ranges, |index, (lowest, highest)| {
            let mut own = offsets[index].clone();
            // SAFETY: the places of `own` belong to this range alone, and every
            // one of them lies inside the block of `edges`; `lines` is only set
            // when the block starts at a multiple of 8 bytes.
            unsafe {
                Self::scatter(
                    lengths, first, lowest, highest, &mut own, edges_at, spec, lines,
                )
            }
        });
        edges.truncate(count);
        if shift == 0 {
            return edges;
        }

        // Every piece, from its start to the start of the next one.
        let largest = (0..pieces)
            .map(|k| starts[k + 1] - starts[k])
            .max()
            .unwrap_or(0);
        let digits = shift.div_ceil(11);
        let width = shift.div_ceil(digits);
        {
            let mut parts: Vec<&mut [Self]> = Vec::with_capacity(pieces);
            let mut rest = &mut edges[..];
            for k in 0..pieces {
                let (piece, tail) = rest.split_at_mut(starts[k + 1] - starts[k]);
                parts.push(piece);
                rest = tail;
            }
            let counts = || vec![0u32; (digits as usize) << width];
            // One job sorts all pieces, or many jobs sort some of them each.
            // A job of many starts without scratch: if nearly all edges lie in
            // one piece, only the job that sorts it needs much.
            #[cfg(feature = "parallel")]
            let sorted = if threads > 1 {
                use rayon::prelude::*;
                parts.par_iter_mut().for_each_init(
                    || (Vec::new(), counts()),
                    |(other, counts), piece| {
                        Self::sort_piece(piece, other, counts, low, width, digits)
                    },
                );
                true
            } else {
                false
            };
            #[cfg(not(feature = "parallel"))]
            let sorted = false;
            if !sorted {
                let (mut other, mut counts) = (vec![nothing; largest], counts());
                for piece in parts {
                    Self::sort_piece(piece, &mut other, &mut counts, low, width, digits);
                }
            }
        }
        edges
    }

    /// What `work` gives for every range, on `threads` threads of the pool of
    /// the process when there are more than one, on the calling thread
    /// otherwise.
    fn over_ranges<T: Send>(
        threads: usize,
        ranges: &[(usize, usize)],
        work: impl Fn(usize, (usize, usize)) -> T + Send + Sync,
    ) -> Vec<T> {
        #[cfg(feature = "parallel")]
        if threads > 1 {
            use rayon::prelude::*;
            return ranges
                .par_iter()
                .enumerate()
                .map(|(index, &range)| work(index, range))
                .collect();
        }
        #[cfg(not(feature = "parallel"))]
        let _ = threads;
        ranges
            .iter()
            .enumerate()
            .map(|(index, &range)| work(index, range))
            .collect()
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
                    let keys = |e: &[ShortEdge]| e.iter().map(ShortEdge::key).collect::<Vec<_>>();
                    for threads in [1, 3, 4, 8] {
                        let quick = ShortEdge::sorted_from_on(&lengths, threshold, threads);
                        assert_eq!(
                            keys(&plain),
                            keys(&quick),
                            "n {n} kind {kind} {threshold} threads {threads}"
                        );
                    }
                }
            }
        }
    }
}
