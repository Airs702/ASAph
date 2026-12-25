# 0006. Apparent pairs are left out in the last dimension

Decided 2026-12-19, by rows of bits for dimension 2 on 2026-12-20 and for
dimension 1 on 2026-12-22.

## Decision

In the last dimension, the birth side of an apparent pair of length zero gets no
column ([METHOD.md](../METHOD.md), "When the columns are used", explains the
words). If the reduction meets such a pair, it finds it again from the death
side (`PivotOwner::Apparent`). The earlier dimensions keep all columns.

If dimension 1 or 2 is the last one, the columns that stay are found edge by
edge with rows of bits. Above dimension 2 the simplices are tested one by one.

## Why

- On a matrix of 1,200 points 92,764 of 99 million triangles remain. Before, all
  of them became columns and went into a hash map. The peak of memory for
  dimension 2 went from 5.4–6.3 to 0.2–0.9 GB (five matrices, 2026-12-19).
- By rows of bits a triangle takes 3 ns, one by one 82 ns (a test program,
  2026-12-19). For dimension 1 the edges took 0.013 s instead of 0.23 to 0.34
  (2026-12-22).
- Only the last dimension: after any other one, the map of pivots tells the
  assembly which simplices of the next dimension get no column, and pairs that
  are left out are not in that map.

## Limits

- One set of rows of bits may take 64 MB (`EDGE_FILTER_MAX_BITSET_BYTES`),
  enough for 23,168 points. In dimension 2 every thread at work has a set of its
  own. Why 64 MB was not written down.
- Where columns are not left out, all threads look for apparent pairs ahead of
  the reduction, 2^16 columns at a time, if there are at least 2^18
  (`LOOK_AHEAD_FROM`) and no cocycles are wanted. In 112 small cases (canns-lib,
  2026-10, several threads) runs with fewer than 2^17 columns gained 1 to 5 % in
  the median, and the worst lost 8 %. From 2^18 on all 26 were faster,
  1.18 times up to 2^19 columns and 2.08 times from a million on. Those were
  cases with many columns in the last dimension, where today nothing is looked
  for ahead.

## What else was tried

- **A Bloom filter** of 256 MB before the pivot map (canns-lib): 70.4 s instead
  of 68.2.
- **Reading the lengths of the edges once for all facets** (canns-lib): 38.2 s
  instead of 33.1.
- **Listing the columns on a GPU** (canns-lib): see [0007](0007-left-out.md).
  These columns are no longer made.

The first two are older than this decision. What leaving out these pairs is
worth on the inputs that the columns get today (0002) was not measured.

## Cost

Both sides must follow the same rule, or a pair is lost; `apparent.rs` holds
them together. Every pivot that the map does not know is tested.

The method is Ripser's. Finding the pairs before the reduction comes from Ripser++
(Zhang, Xiao and Wang, 2020). Ripser took it from there in version 1.2, and
giotto-ph has it too; the source of giotto-ph was not used.

## Where

`src/engine/apparent.rs`; `triangles_by_longest_edge`,
`edges_without_apparent_cofacet` in `src/engine/assembly.rs`; `pivot_owner`,
`LOOK_AHEAD` in `src/engine/reduction.rs`; [METHOD.md](../METHOD.md), "When the
columns are used"; switches `ASAPH_FILTER_APPARENT`, `ASAPH_EDGE_FILTER`,
`ASAPH_APPARENT`.
