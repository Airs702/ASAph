# 0011. Packed words, 8-byte edges with their own sort, unchecked reads

Decided 2026-07-03 (packed entries, canns-lib 0.9.0), 2026-12-22 (edges) and
2026-12-23 (sort).

## Decision

- The number of a simplex and its coefficient share one word of 64 bits, the
  coefficient in the low 8 (`EntryT`). This is Ripser's way.
- An edge is a length and two points of 16 bits, 8 bytes in all, up to
  65,536 points (`ShortEdge`).
- The edges of a full matrix are sorted by a sort of our own
  (`ShortEdge::sorted_from`).
- From 2^22 lengths on, reading the lengths and sorting the edges run on as
  many threads as `RAYON_NUM_THREADS` asks for above one (0013).
- The innermost loops of the column reduction read without the test of the
  bounds (`src/matrix/cofacets.rs`, `bit` in `src/engine/sweep.rs`, `get` in
  `src/utils/binomial.rs`). Each such place has a SAFETY comment. The loops of
  the pass over the edges use checked reads.

## Limits that follow

- Primes up to 251.
- Numbers of simplices below 2^55. The table of binomials is made for one
  dimension more than wanted, before anything else. So with `maxdim=2` the
  engine refuses more than **30,495 points**, with `maxdim=3` more than 5,337,
  whichever way it would have gone. With `maxdim=1` the limit is 600,160; a full
  matrix runs out of memory long before.
- Fewer than 2^32 columns and fewer than 2^32 stored entries in one dimension
  (`ColumnStore`); beyond that the run stops with a message.

## Why

- Packed, an entry of the queue takes 16 bytes instead of 24. The changelog of
  canns-lib says that of its small changes only this one made dimension 1
  measurably faster.
- An edge takes 8 bytes instead of 16, at 8,000 points about 0.17 GB less
  (counted). With fewer copies of the matrix and one list less, which saved
  more, dimension 1 at 12,000 points went from 5.3 to 2.1 GB, the input included
  (2026-12-22).
- Picking the edges out of the matrix and sorting them (`sorted_from`) is 17 %
  of a run in dimension 2, on 41 recordings, and 36 % in dimension 1, on samples
  of 1,200 to 12,000 points from one recording (2026-12-24, samples of the
  profiler). On eight threads it is about a fifth of a run in dimension 1 at
  12,000 points (2026-12-25, stage timers of the instrumented build on
  a6000-1: 278 of 1,641 ms). 500,528 edges, medians of 15 or 21 repeats, over
  several settings and starts of the test programs (2026-12-23):

  | Sort | ms |
  |---|---|
  | pieces of about 16 edges by the first bits, then the library's sort (our first version) | 17.5 |
  | radix, from the last digit | 9.7 to 16.3 |
  | pieces by the first bits, then radix | 9.7 to 14.1 |
  | the same, places computed for a block first | 6.2 to 7.9 |

  The last one is in the engine. Its loops are split so that the compiler can
  use wide registers. Since 2026-12-25 the edges are scattered by ranges of
  rows and the pieces sorted on several threads (0013), and from four threads
  on the scatter writes lines of edges (0020). The library's sort of
  the whole list was timed only inside runs of dimension 0; it was about 3 ms
  slower than the first row (25.5 against 22.6 ms, one run each).
- What the tests of the bounds would cost was not measured.

## What else was tried

- **Keeping for every column where it ends in the store** took 1.15 GB on one
  matrix, although most columns store nothing there. Keeping it only for those
  that store something took 2.4 MB (canns-lib, 2026-10).
- **Adding a stored column without its own simplex**: the run did not end. That
  simplex is not in the store and has to be added by itself.
- **Several threads for reading and sorting** were not tried for a full matrix
  before 2026-12-25; they pay from 2^22 lengths on (0013). The edges of a sparse
  matrix were sorted with several threads before.

## Where

`src/types/primitives.rs`; `src/types/edge.rs`; `src/utils/binomial.rs`;
`src/engine/store.rs`; `MAX_MODULUS` in `src/utils/field.rs`.
