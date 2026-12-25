// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! A length for every pair of points.

use super::{cuts_short_at, longest_finite, negative_lengths_are_rounding, DistanceMatrix};
use crate::switches::forced;
use crate::types::{DiameterIndexT, IndexT, ShortEdge, ValueT};

/// Most bytes for the copy by rows, 4 n^2: enough up to n = 16,384. Above that
/// there is none, and so no edge sweep and no block scan (docs/adr/0010).
const ROW_COPY_MAX_BYTES: usize = 1 << 30;

/// The distances of the pairs, as the lower triangle row by row: (1, 0),
/// (2, 0), (2, 1), (3, 0), ... The place of a pair is the index of its edge.
#[derive(Debug, Clone)]
pub struct DenseDistanceMatrix {
    distances: Vec<f32>,
    size: usize,
    /// The whole matrix row by row. Empty until `fill_rows`, and after it too
    /// if the matrix is too large for a copy or the copy is switched off.
    rows: Vec<f32>,
    cuts_short: bool,
}

#[inline(always)]
fn row_start(i: usize) -> usize {
    i * i.saturating_sub(1) / 2
}

/// The number of points that have this many pairs.
fn points_of(pairs: usize) -> Result<usize, String> {
    let size = (1.0 + (1.0 + 8.0 * pairs as f64).sqrt()) / 2.0;
    if size.fract() != 0.0 {
        return Err("Invalid number of distances for a compressed matrix.".to_string());
    }
    Ok(size as usize)
}

fn not_a_number(index: usize) -> String {
    format!("NaN distance found at index {index}")
}

/// One walk over the lengths for the three things to know about them: whether
/// one is NaN, -0.0 turned into 0.0, and whether one is negative. On `threads`
/// threads from `PARALLEL_FROM` lengths on (docs/adr/0019).
fn cleaned(distances: &mut [f32], threads: usize) -> (bool, bool) {
    let walk = |block: &mut [f32]| {
        let (mut nan, mut negative) = (false, false);
        for d in block {
            *d += 0.0; // -0.0 becomes 0.0
            nan |= d.is_nan();
            negative |= *d < 0.0;
        }
        (nan, negative)
    };
    #[cfg(feature = "parallel")]
    if threads > 1 && distances.len() >= crate::utils::PARALLEL_FROM {
        use rayon::prelude::*;
        return distances
            .par_chunks_mut(1 << 16)
            .map(walk)
            .reduce(|| (false, false), |a, b| (a.0 | b.0, a.1 | b.1));
    }
    #[cfg(not(feature = "parallel"))]
    let _ = threads;
    walk(distances)
}

impl DenseDistanceMatrix {
    /// From the lower triangle row by row, the way it is kept.
    pub fn from_lower_triangle(mut distances: Vec<f32>) -> Result<Self, String> {
        // One walk for the three things to know about the lengths: whether one
        // is NaN, -0.0 turned into 0.0, and whether one is negative
        // (docs/adr/0016). A NaN stays a NaN, so where it is matters only when
        // there is one, and then nothing else does. Without a negative length
        // the shortest is the zero the smallest starts as, so the smallest
        // itself is looked for only when there is one.
        let (nan, negative) = cleaned(&mut distances, crate::switches::prep_threads());
        if nan {
            let first = distances
                .iter()
                .position(|d| d.is_nan())
                .unwrap_or_default();
            return Err(not_a_number(first));
        }
        let size = points_of(distances.len())?;
        let shortest = if negative {
            distances.iter().copied().fold(0.0f32, f32::min)
        } else {
            0.0
        };
        Self::checked(distances, size, shortest)
    }

    /// From the upper triangle row by row, as `scipy.spatial.distance.pdist`
    /// gives it.
    pub fn from_condensed(d: &[f32]) -> Result<Self, String> {
        let n = match points_of(d.len()) {
            Ok(n) => n,
            Err(wrong) => {
                let missing = d.iter().position(|x| x.is_nan());
                return Err(missing.map_or(wrong, not_a_number));
            }
        };
        Self::from_upper_triangle(n, |row, col| d[row * (2 * n - row - 1) / 2 + col - row - 1])
    }

    /// From the upper triangle of a square matrix, read as `entry(row, col)`
    /// with row < col.
    pub fn from_upper_triangle(
        size: usize,
        entry: impl Fn(usize, usize) -> f32,
    ) -> Result<Self, String> {
        // The caller's rows are our columns: go by blocks of them.
        const BLOCK: usize = 64;
        let size = size.max(1);
        let mut distances = vec![0.0f32; row_start(size)];
        let (mut missing, mut shortest) = (false, 0.0f32);
        for from in (0..size).step_by(BLOCK) {
            for i in from + 1..size {
                let to = i.min(from + BLOCK);
                let row = &mut distances[row_start(i) + from..row_start(i) + to];
                for (j, d) in (from..to).zip(row) {
                    *d = entry(j, i) + 0.0; // -0.0 becomes 0.0
                    missing |= d.is_nan();
                    shortest = shortest.min(*d);
                }
            }
        }
        if missing {
            let first = Self::pairs(size).position(|(j, i)| distances[row_start(i) + j].is_nan());
            return Err(not_a_number(first.unwrap_or_default()));
        }
        Self::checked(distances, size, shortest)
    }

    /// Every pair (row, column) of the upper triangle, row by row.
    fn pairs(size: usize) -> impl Iterator<Item = (usize, usize)> {
        (0..size).flat_map(move |j| (j + 1..size).map(move |i| (j, i)))
    }

    /// The common end of the constructors: refuses negative distances, or sets
    /// them to zero where they are rounding errors. `shortest` is the smallest
    /// of `distances`, or zero if none is negative.
    fn checked(mut distances: Vec<f32>, size: usize, shortest: f32) -> Result<Self, String> {
        if shortest < 0.0 {
            let longest = longest_finite(distances.iter().copied());
            if negative_lengths_are_rounding(shortest, longest).is_err() {
                let mut pairs = Self::pairs(size);
                let worst = pairs.find(|&(j, i)| distances[row_start(i) + j] == shortest);
                let (j, i) = worst.unwrap_or_default();
                return Err(format!(
                    "Negative distance {shortest} found between points {j} and {i}; \
                     distances must be nonnegative"
                ));
            }
            for d in &mut distances {
                *d = d.max(0.0);
            }
        }
        Ok(Self {
            distances,
            size,
            rows: Vec::new(),
            cuts_short: false,
        })
    }

    /// The lower triangle row by row.
    pub fn distances(&self) -> &[f32] {
        &self.distances
    }

    /// Without points that are copies of a later one: as far from every point as
    /// it is, so at distance zero from it. The bars stay the same, one by one and
    /// in order (docs/METHOD.md, "Copies of a point").
    pub fn without_copies(self) -> Self {
        let n = self.size;
        let mut is_copy = vec![false; n];
        // A budget of comparisons. A copy costs n of them, so all copies at
        // most n^2, and other pairs at distance zero mostly differ early. If it
        // runs out some copies stay, which changes no bar (docs/METHOD.md).
        let mut steps = 2 * n * n;
        for j in 1..n {
            let row = &self.distances[row_start(j)..row_start(j + 1)];
            for i in (0..j).filter(|&i| row[i] == 0.0) {
                if !is_copy[i] && steps > 0 {
                    let equal = |&k: &usize| self.get(i, k) == self.get(j, k);
                    let same = (0..n).take_while(equal).count();
                    is_copy[i] = same == n;
                    steps = steps.saturating_sub(same);
                }
            }
        }
        let kept: Vec<usize> = (0..n).filter(|&i| !is_copy[i]).collect();
        if kept.len() == n {
            return self;
        }
        let mut distances = Vec::with_capacity(row_start(kept.len()));
        for (k, &i) in kept.iter().enumerate() {
            distances.extend(kept[..k].iter().map(|&j| self.get(i, j)));
        }
        Self {
            distances,
            size: kept.len(),
            rows: Vec::new(),
            cuts_short: false,
        }
    }

    /// The distance within which one point has all the others. Past it the
    /// complex is a cone over that point, and nothing is born or dies.
    pub fn enclosing_radius(&self) -> f32 {
        let mut farthest = vec![0.0f32; self.size];
        let mut rest = &self.distances[..];
        for i in 1..self.size {
            let (row, below) = rest.split_at(i);
            let mut own = 0.0f32;
            for (far, &d) in farthest[..i].iter_mut().zip(row) {
                *far = far.max(d);
                own = own.max(d);
            }
            farthest[i] = own;
            rest = below;
        }
        farthest.into_iter().fold(f32::INFINITY, f32::min)
    }
}

impl DistanceMatrix for DenseDistanceMatrix {
    fn size(&self) -> usize {
        self.size
    }

    #[inline(always)]
    fn get(&self, i: usize, j: usize) -> f32 {
        match i.cmp(&j) {
            std::cmp::Ordering::Greater => self.distances[row_start(i) + j],
            std::cmp::Ordering::Less => self.distances[row_start(j) + i],
            std::cmp::Ordering::Equal => 0.0,
        }
    }

    fn edges_under_threshold(&self, threshold: ValueT) -> Vec<DiameterIndexT> {
        let mut edges: Vec<_> = (0..)
            .zip(&self.distances)
            .filter(|&(_, &d)| d <= threshold)
            .map(|(index, &d)| DiameterIndexT::new(d, index))
            .collect();
        edges.sort_unstable_by(|a, b| b.cmp(a));
        edges
    }

    fn short_edges_under_threshold(&self, threshold: ValueT) -> Option<Vec<ShortEdge>> {
        (self.size as IndexT <= ShortEdge::MAX_POINTS)
            .then(|| ShortEdge::sorted_from(&self.distances, threshold))
    }

    fn rows(&self) -> &[f32] {
        &self.rows
    }

    fn fill_rows(&mut self) {
        let n = self.size;
        let wanted = forced("ASAPH_ROW_READS").unwrap_or(true);
        if !wanted
            || !self.rows.is_empty()
            || n * n * std::mem::size_of::<f32>() > ROW_COPY_MAX_BYTES
        {
            return;
        }
        self.rows = vec![0.0f32; n * n];
        let mut lengths = self.distances.iter();
        for i in 1..n {
            for (j, &d) in (0..i).zip(&mut lengths) {
                self.rows[i * n + j] = d;
                self.rows[j * n + i] = d;
            }
        }
    }

    fn set_rejected_share(&mut self, share: f64) {
        self.cuts_short = cuts_short_at(share);
    }

    fn cuts_short(&self) -> bool {
        self.cuts_short
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_pair_is_found_from_both_sides() {
        let single = DenseDistanceMatrix::from_lower_triangle(vec![]).unwrap();
        assert_eq!((single.size(), single.get(0, 0)), (1, 0.0));
        assert_eq!(single.enclosing_radius(), 0.0);

        let lower = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let mut m = DenseDistanceMatrix::from_lower_triangle(lower.clone()).unwrap();
        assert_eq!(m.size(), 4);
        m.fill_rows();
        for i in 0..4 {
            for j in 0..4 {
                let (a, b) = (i.max(j), i.min(j));
                let d = if a == b {
                    0.0
                } else {
                    lower[a * (a - 1) / 2 + b]
                };
                assert_eq!((m.get(i, j), m.rows()[i * 4 + j]), (d, d));
            }
        }
        // farthest from each: 4, 5, 6, 6
        assert_eq!(m.enclosing_radius(), 4.0);

        // the same pairs in the other order
        let condensed = [1.0, 2.0, 4.0, 3.0, 5.0, 6.0];
        let same = DenseDistanceMatrix::from_condensed(&condensed).unwrap();
        assert_eq!(same.distances(), lower);
    }

    #[test]
    fn readers_agree_on_what_is_no_distance() {
        let nan = f32::NAN;
        let lower = DenseDistanceMatrix::from_lower_triangle;
        let condensed = DenseDistanceMatrix::from_condensed;
        assert!(lower(vec![1.0, nan, 2.0]).unwrap_err().contains("index 1"));
        assert!(condensed(&[1.0, nan, 2.0]).unwrap_err().contains("index 1"));
        assert!(condensed(&[1.0, nan]).unwrap_err().contains("index 1"));
        for wrong in [2, 4, 5, 7] {
            let d = vec![1.0; wrong];
            assert!(condensed(&d).unwrap_err().contains("Invalid number"));
            assert!(lower(d).unwrap_err().contains("Invalid number"));
        }
        // (1, 0), (2, 0), (2, 1)
        let message = lower(vec![1.0, 2.0, -0.5]).unwrap_err();
        assert!(
            message.contains("-0.5 found between points 1 and 2"),
            "{message}"
        );
        let rounded = lower(vec![1.0, -0.0, -1e-7]).unwrap();
        assert!(rounded.distances().iter().all(|d| d.is_sign_positive()));
        assert_eq!(rounded.distances(), [1.0, 0.0, 0.0]);
    }

    /// Of points 0 to 5 the groups are {0, 2, 5}, {1, 4} and {3}.
    #[test]
    fn the_last_copy_of_a_point_stays() {
        let group = [0, 1, 0, 2, 1, 0];
        let between = [[0.0, 3.0, 4.0], [3.0, 0.0, 5.0], [4.0, 5.0, 0.0]];
        let matrix = |change: Option<(usize, usize)>| {
            let entry = |j: usize, i: usize| {
                let other = change == Some((j, i));
                between[group[j]][group[i]] + if other { 1.0 } else { 0.0 }
            };
            DenseDistanceMatrix::from_upper_triangle(6, entry).unwrap()
        };
        // 3, 4, 5 stay: (4, 3), (5, 3), (5, 4)
        let few = matrix(None).without_copies();
        assert_eq!((few.size(), few.distances()), (3, &[5.0, 4.0, 3.0][..]));
        // now 0 is no copy of 5 and 1 is none of 4; only 2 goes, a copy of 5
        let few = matrix(Some((0, 1))).without_copies();
        assert_eq!(few.size(), 5);
        assert_eq!(few.distances()[0], 4.0);
        let single = DenseDistanceMatrix::from_lower_triangle(vec![]).unwrap();
        assert_eq!(single.without_copies().size(), 1);
    }

    /// `edges_under_threshold` and `short_edges_under_threshold` give the same
    /// edges in the same order.
    #[test]
    fn edges_come_in_filtration_order() {
        let lengths = vec![3.0, 1.0, 2.0, 1.0, f32::INFINITY, 2.0];
        let m = DenseDistanceMatrix::from_lower_triangle(lengths).unwrap();
        for threshold in [0.5, 2.0, 3.0, f32::INFINITY] {
            let long = m.edges_under_threshold(threshold);
            let short = m.short_edges_under_threshold(threshold).unwrap();
            let short: Vec<DiameterIndexT> = short.into_iter().map(Into::into).collect();
            assert_eq!(long, short);
            assert!(long.windows(2).all(|w| w[1] < w[0]));
        }
        let indices = m.edges_under_threshold(2.0);
        let indices: Vec<IndexT> = indices.iter().map(|e| e.get_index()).collect();
        assert_eq!(indices, [3, 1, 5, 2]);
    }
}
