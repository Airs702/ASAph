# 0005. The queue of a column is our own heap, split when it is long

Decided 2026-10-21 (own heap, canns-lib) and 2026-12-21 (split and table).

## Decision

The coboundary of a column waits in a binary heap with a `pop` of our own
(`CoboundaryHeap`). From 2^18 entries on (`SPILL_AT`) the heap is split: entries
beyond the current range of diameters lie unsorted in 8,192 buckets (`BUCKETS`),
and entries of the pivot's diameter are added up in a table with one byte for
each simplex (`Table`). It has at most 2^24 slots (`TABLE_MAX`), enough for
5,793 points in dimension 2; with more points all entries go to the heap. Why
2^24 was not written down.

## Why

- The heap of the standard library moves the hole to the bottom and back at
  every pop. With our own a run took 10.8 s instead of 11.7 (changelog of
  canns-lib 0.12.0; one matrix of 1,200 points, dimension 2, all threads and a
  GPU).
- A long column outgrows the cache. On two matrices of 1,600 points the heap
  held up to 24.6 and 63.5 million entries, and popping was 69 to 74 % of the
  reduction in dimension 2. 2^18 entries are 4 MB. The number matters little:
  2^16 and 2^20 gave the same times within about 2 % (three matrices, one run
  each).
- The buckets brought these two from 33.9 to 20.1 s and from 100 to 59 s, the
  table from there to 15.9 and 40.9 s (2026-12-21, 16 threads). Three quarters
  of what such a column pushes has the diameter of the pivot.
- 8,192 was the fastest of four numbers of buckets on two matrices of three, and
  2 % slower than 32,768 on the third (one run each). It also takes less memory,
  because every bucket that is in use ends in a partly filled chunk.

## Is the split still needed?

It was built before the edge sweep (0004), and nobody has measured what it is
worth beside it. What is known, from matrices sent by columns:

- 42 matrices of at most 1,200 points never split a queue in dimension 2, and
  the longest had 64,442 entries (2026-12-23).
- On three matrices with longer columns, of 1,600 and 2,400 points, the queue of
  the column's own terms was split once or twice while the sweep worked on it.
  The queue of cofacets stayed below 23,000 entries (2026-12-23).
- In dimension 1 with 8,000 points queues were split, but all popping took
  0.02 s of 13.7 s (2026-12-22).

So the split can still matter in two places: for the column's own terms, which
stay in such a queue during the sweep, and where the sweep does not work: primes
above 127, more than 16,384 points, sparse matrices, an infinite threshold,
dimensions above 2. If it is worth little in both, buckets and table could go,
more than half of `coboundary_heap.rs`. They also stand in the way: a column
whose own terms were split before cannot go to the sweep any more.

## What else was tried

- **32,768 buckets with chunks twice as long**: 55 instead of 59 s on the matrix
  with the longest column (16 threads), but 15 MB more than the plain heap on a
  small one.
- **Testing the size at every push**: in dimension 1 three small matrices, whose
  queues never split, became 2 to 4 % slower. Now it is tested once for each
  simplex that is added; about 2 % stayed on one of them.

## Where

`src/types/coboundary_heap.rs`; `add_simplex_coboundary` in
`src/engine/reduction.rs`; switches `ASAPH_BUCKET_QUEUE`, `ASAPH_BUCKET_AT`,
`ASAPH_BUCKETS`, `ASAPH_DIAMETER_TABLE`.
