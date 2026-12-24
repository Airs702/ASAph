# 0010. The columns read a copy of the matrix by rows, 64 candidates at a time

Decided 2026-12-20 (copy), 2026-12-22 (scan and limit), and in canns-lib 2026-10
(stopping early, lists of neighbours).

## Decision

- For the column reduction the matrix is copied into full rows, up to
  16,384 points (`ROW_COPY_MAX_BYTES`, 1 GiB). The pass over the edges needs no
  copy.
- With the copy, the reduction and the sweep compare 64 points at a time with
  the threshold (`accept_mask`). An entry is made only for those that pass.
- One point is looked at after the other without the copy, and always where
  simplices are listed (`append_cofacets`) and where apparent pairs are tested
  (`zero_pivot_cofacet`). There, if the threshold rejects at least 70 % of all
  pairs (`CUT_SHORT_FROM`), the length is compared after every read, else once
  at the end.
- A full matrix is turned into lists of neighbours only if pairs are really
  missing and the threshold is below the longest finite length
  (`use_sparse_representation`).

## Why

- **The copy**: 8 to 11 % less time in dimension 2 on one thread, for 5.5 MB at
  1,200 points (two matrices). Together with `next` inlined by force it was 12
  to 14 %, on five matrices (2026-12-20).
- **64 at a time**: on one matrix with long columns 2,000 million candidates
  were looked at, 16 % of them passed, and that took about 16 of 41 s (16
  threads). With the scan, dimension 2 on one thread took 0.76 of the time on
  1,200 points, and 0.74 and 0.71 on two matrices of 1,600 (2026-12-22).
- **The limit** was 64 MB at first, which is 4,096 points. The edge sweep needs
  the copy too (0004), so 6,000 points took 77 s in dimension 1, and 11 s with a
  higher limit (2026-12-22). The copy is about as large as the list of the edges
  of a full matrix, whatever the size. Why the limit is just 1 GiB was not
  written down.
- **Stopping early** depends on the data (canns-lib, 2026-10, all 16 cores, one
  matrix of 1,200 points):

  | Threshold | Compared at the end, s | After every read, s |
  |---|---|---|
  | longest length | 12.6 | 14.7 |
  | a half of it | 7.9 | 10.5 |
  | a quarter | 1.15 | 1.04 |
  | a tenth | 0.65 | 0.27 |

  On this matrix, which fits the cache, the two are equal somewhere between 40
  and 80 % of the pairs rejected. On a large one stopping early pays sooner:
  with 4,096 points and 98.7 % rejected it was 1.9 times as fast.
- **Lists of neighbours** were slower: 51 against 12 s for a full matrix with
  one large number in place of the missing pairs (canns-lib with its GPU step,
  2026-10, 16 threads). We found no measurement where they win.

## What else was tried

- **A maximum without a branch** (1,200 points), **rows fetched early** and
  **the start of a row read only once** (both without the copy, 300 to
  500 points): nothing beyond the noise. **Two comparisons for each read**: 7 %
  slower on one matrix, 2 % on another.
- **Wide registers for the scan** were not tried. Every x86-64 processor has
  SSE2; for AVX2 the program has to ask the processor first, which it does only
  since 0008. And the scan was no longer the large part.

## Cost

Above 16,384 points and for sparse matrices the columns do without the scan and
without the sweep. What copy, scan and early stop are worth on the inputs that
still go by columns was not measured.

## Where

`src/matrix/cofacets.rs`; `fill_rows`, `ROW_COPY_MAX_BYTES` in
`src/matrix/dense.rs`; `CUT_SHORT_FROM` in `src/matrix/mod.rs`;
`use_sparse_representation` in `src/engine/algorithm.rs`; switches
`ASAPH_ROW_READS`, `ASAPH_BLOCK_SCAN`, `ASAPH_COFACET_EARLY_EXIT`.
