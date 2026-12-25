// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.
use crate::types::IndexT;

/// Simplex indices leave 8 bits of a 64-bit word free for a coefficient. Must
/// equal the constant of the same name in types/primitives.rs. This is what
/// limits the points: to 30,495 where dimension 2 is wanted (docs/adr/0011).
const NUM_COEFFICIENT_BITS: usize = 8;
const MAX_SIMPLEX_INDEX: IndexT =
    (1i64 << (8 * std::mem::size_of::<IndexT>() - 1 - NUM_COEFFICIENT_BITS)) - 1;

/// The binomial coefficients that number simplices: the simplex with the
/// vertices v0 < v1 < ... < vd has the index C(v0, 1) + C(v1, 2) + ... +
/// C(vd, d + 1). Kept with all of one k next to each other, the way they are
/// read.
#[derive(Debug, Clone)]
pub struct BinomialCoeffTable {
    b: Vec<IndexT>,
    n_max: usize,
    k_max: usize,
}

impl BinomialCoeffTable {
    /// Every C(i, j) with i <= n and j <= k; an error when one of them is too
    /// large for the index of a simplex.
    pub fn new(n: IndexT, k: IndexT) -> Result<Self, String> {
        let n_max = (n + 1) as usize;
        let k_max = (k + 1) as usize;
        let mut b: Vec<IndexT> = vec![0; n_max * k_max];

        for i in 0..n_max {
            b[i] = 1; // C(i, 0)
            if i < k_max {
                b[i * n_max + i] = 1; // C(i, i)
            }
            for j in 1..i.min(k_max) {
                b[j * n_max + i] = b[(j - 1) * n_max + i - 1] + b[j * n_max + i - 1];
            }
            // the largest of the row, before the next row adds to it
            if b[(i >> 1).min(k_max - 1) * n_max + i] > MAX_SIMPLEX_INDEX {
                return Err("Binomial coefficient overflow".to_string());
            }
        }

        Ok(Self { b, n_max, k_max })
    }

    /// C(n, k). Neither may be negative or larger than what `new` was given:
    /// only debug builds check it.
    #[inline(always)]
    pub fn get(&self, n: IndexT, k: IndexT) -> IndexT {
        debug_assert!(n >= 0 && k >= 0);
        debug_assert!((n as usize) < self.n_max);
        debug_assert!((k as usize) < self.k_max);
        // SAFETY: the caller's duty, see above.
        unsafe {
            *self
                .b
                .get_unchecked((k as usize) * self.n_max + (n as usize))
        }
    }

    /// The vertices of a simplex of dimension `dim` on `n` points, largest
    /// first, into the front of `out`. Returns how many there are.
    #[inline]
    pub fn fill_vertices(
        &self,
        index: IndexT,
        dim: IndexT,
        n: IndexT,
        out: &mut [IndexT],
    ) -> usize {
        let count = (dim + 1) as usize;
        let (mut rest, mut below) = (index, n);
        for (slot, k) in out[..count].iter_mut().zip((1..=dim + 1).rev()) {
            // the largest v with C(v, k) <= rest
            let v = match k {
                1 => rest,
                2 => edge_ends(rest).0 as IndexT,
                _ => {
                    let (mut low, mut high) = (k - 1, below);
                    while low + 1 < high {
                        let middle = low + ((high - low) >> 1);
                        if self.get(middle, k) <= rest {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    low
                }
            };
            *slot = v;
            rest -= self.get(v, k);
            below = v;
        }
        count
    }
}

/// The ends (larger, smaller) of the edge number `u (u - 1) / 2 + v`.
#[inline]
pub fn edge_ends(index: IndexT) -> (usize, usize) {
    // the root is off by one at most, for a number too long for an f64
    let mut u = ((1.0 + (1.0 + 8.0 * index as f64).sqrt()) / 2.0) as IndexT;
    if u * (u - 1) / 2 > index {
        u -= 1;
    } else if u * (u + 1) / 2 <= index {
        u += 1;
    }
    (u as usize, (index - u * (u - 1) / 2) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_holds_the_binomial_coefficients() {
        for (n, k) in [(0, 2), (1, 2), (5, 7), (9, 3), (40, 6)] {
            let table = BinomialCoeffTable::new(n, k).unwrap();
            for i in 0..=n {
                for j in 0..=k {
                    // C(i, j) = C(i, j - 1) (i - j + 1) / j
                    let expected = (1..=j).fold(1i64, |c, j| c * (i - j + 1).max(0) / j);
                    assert_eq!(table.get(i, j), expected, "C({i}, {j})");
                }
            }
        }
        assert!(BinomialCoeffTable::new(100_000, 4).is_err());
    }

    #[test]
    fn simplex_numbers_give_their_vertices_back() {
        let n = 12;
        let table = BinomialCoeffTable::new(n, 7).unwrap();
        for dim in 0..=5 {
            let mut last = Vec::new();
            for index in 0..table.get(n, dim + 1) {
                let mut out = [-1; 8];
                let count = table.fill_vertices(index, dim, n, &mut out);
                let vertices = out[..count].to_vec();
                assert_eq!(count as IndexT, dim + 1);
                assert!(vertices.windows(2).all(|w| w[0] > w[1]) && vertices[0] < n);
                assert!(vertices > last, "in the order of the numbers");
                let ranks = vertices.iter().zip((1..=dim + 1).rev());
                assert_eq!(ranks.map(|(&v, k)| table.get(v, k)).sum::<IndexT>(), index);
                last = vertices;
            }
        }
    }

    #[test]
    fn edge_numbers_give_their_ends_back() {
        let number = |u: IndexT, v: IndexT| u * (u - 1) / 2 + v;
        for u in 1..300 {
            for v in 0..u {
                assert_eq!(edge_ends(number(u, v)), (u as usize, v as usize));
            }
        }
        // around the powers of two up to 2^27 points; for dimension 0 alone the
        // table takes up to 2^28
        for bits in 9..28 {
            for u in [(1 << bits) - 1, 1 << bits, (1 << bits) + 1] {
                for v in [0, 1, u / 2, u - 1] {
                    assert_eq!(edge_ends(number(u, v)), (u as usize, v as usize));
                }
            }
        }
    }
}
