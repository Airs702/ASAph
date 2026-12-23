// Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He, Apache-2.0), changed.

//! The reduced columns that later ones will need.

use crate::types::{CoefficientT, IndexT};

/// Diameters, indices and coefficients of the entries, column after column.
///
/// Most columns store nothing, so the bounds are kept for the others only: the
/// number of the column and the place where its entries end. Columns are filled
/// in increasing order, and a range is found by binary search.
#[derive(Debug)]
pub struct ColumnStore {
    bounds: Vec<ColumnBound>,
    diameters: Vec<f32>,
    indices: Vec<IndexT>,
    coefficients: Vec<CoefficientT>,
    /// The column being filled.
    current: u32,
}

/// Where the entries of one column end.
#[derive(Debug, Clone, Copy)]
struct ColumnBound {
    column: u32,
    end: u32,
}

/// Larger than the number of any column.
const NO_COLUMN: u32 = u32::MAX;

impl ColumnStore {
    pub fn with_capacity(entries: usize) -> Self {
        Self {
            bounds: Vec::new(),
            diameters: Vec::with_capacity(entries),
            indices: Vec::with_capacity(entries),
            coefficients: Vec::with_capacity(entries),
            current: NO_COLUMN,
        }
    }

    /// Every entry pushed until the next call belongs to `column`.
    pub fn begin_column(&mut self, column: usize) {
        // Checked once per column, before any later column can read this one.
        assert!(
            column < NO_COLUMN as usize && self.diameters.len() < u32::MAX as usize,
            "the reduction needs more than 2^32 columns or stored entries"
        );
        self.current = column as u32;
    }

    #[inline(always)]
    pub fn push_back(&mut self, diameter: f32, index: IndexT, coefficient: CoefficientT) {
        self.diameters.push(diameter);
        self.indices.push(index);
        self.coefficients.push(coefficient);
        let end = self.diameters.len() as u32;
        match self.bounds.last_mut() {
            Some(last) if last.column == self.current => last.end = end,
            _ => self.bounds.push(ColumnBound {
                column: self.current,
                end,
            }),
        }
    }

    /// What was pushed while `column` was being filled: nothing for a column
    /// that has no bound.
    #[inline(always)]
    pub fn subrange(&self, column: usize) -> (&[f32], &[IndexT], &[CoefficientT]) {
        let c = column as u32;
        let at = self.bounds.partition_point(|b| b.column < c);
        let end = match self.bounds.get(at) {
            Some(b) if b.column == c => b.end as usize,
            _ => return (&[], &[], &[]),
        };
        let start = if at == 0 {
            0
        } else {
            self.bounds[at - 1].end as usize
        };
        (
            &self.diameters[start..end],
            &self.indices[start..end],
            &self.coefficients[start..end],
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_column_gives_its_own_entries_back() {
        // most columns are empty, as after apparent pairs
        let entries = |column: usize| -> usize {
            match column * 7919 % 10 {
                0..=6 => 0,
                k => 1 + column / 10 % (k - 5),
            }
        };
        let entry = |column: usize, k: usize| {
            let coefficient = (k % 5 + 1) as CoefficientT;
            (
                0.5 + (column * 8 + k) as f32,
                (column * 31 + k) as IndexT,
                coefficient,
            )
        };
        let mut store = ColumnStore::with_capacity(10);
        for column in 0..500 {
            store.begin_column(column);
            for k in 0..entries(column) {
                let (d, i, c) = entry(column, k);
                store.push_back(d, i, c);
            }
        }
        let mut stored = 0;
        for column in 0..510 {
            let (d, i, c) = store.subrange(column);
            let wanted = if column < 500 { entries(column) } else { 0 };
            assert_eq!((d.len(), i.len(), c.len()), (wanted, wanted, wanted));
            for k in 0..wanted {
                assert_eq!((d[k], i[k], c[k]), entry(column, k), "column {column}");
            }
            stored += (wanted > 0) as usize;
        }
        assert!(stored > 100 && stored < 200, "{stored}");
        assert_eq!(store.bounds.len(), stored);
    }
}
