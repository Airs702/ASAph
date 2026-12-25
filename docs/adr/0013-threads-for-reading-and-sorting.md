# 0013. The lengths are read and the edges sorted on several threads

Decided 2026-12-25.

## Decision

- From 2^22 lengths on (`PARALLEL_FROM` in `src/utils/mod.rs`), `scan_lengths`
  and `ShortEdge::sorted_from` work on as many threads as `prep_threads` gives
  above one; below it they stay on the calling thread. The number of lengths is
  that of the whole matrix, whatever the threshold keeps.
- The threads are those of the pool of the process, which `RAYON_NUM_THREADS`
  sizes (`over_blocks`, `ShortEdge::over_ranges`).
- The lengths are read in blocks of 4,096, and what the blocks give is combined.
- The rows of the matrix are cut into ranges of about the same size, the
  longest rows first. Every range counts the edges of every piece and writes
  its edges into places of its own; the pieces are then sorted one by one on
  the threads. The places of two ranges never meet and the sort is stable, so
  what comes out is the same for any number of threads.
- A job that sorts pieces starts without a scratch, and its scratch grows with
  the longest piece that it meets.

## Why

The preparation of the edges (counting them, scattering them into pieces and
sorting the pieces), in milliseconds, from the stage timers of an instrumented
build (2026-12-25, Intel Xeon W-2255, one run each, not the formal protocol,
other programs not recorded):

| Matrix | Points | Lengths | 1 thread, cpu 2 | 8 threads, cpus 0-7 |
|---|---|---|---|---|
| cloud | 12,000 | 71,994,000 | 732.2 | 283.4 |
| sphere | 8,000 | 31,996,000 | 373.6 | 94.0 |
| torus | 8,000 | 31,996,000 | 379.5 | 100.0 |
| cloud | 8,000 | 31,996,000 | 325.1 | 122.3 |
| circle | 3,000 | 4,498,500 | 50.0 | 27.5 |
| g12000 | 12,000 | 71,994,000 | 702.0 | 278.4 |
| g8000 | 8,000 | 31,996,000 | 303.2 | 111.5 |
| g6000 | 6,000 | 17,997,000 | 170.6 | 74.1 |
| g4000 | 4,000 | 7,998,000 | 77.7 | 31.4 |

The first five rows are from a6000-2, the last four from a6000-1.

Whole runs of `asaph-hp` on one thread against eight, 5 rounds, on all 20
logical processors of a6000-1 (2026-12-25, not the formal protocol): in
dimension 1 the time on eight threads was 0.790 of the time on one at 4,000
points, 0.782 at 8,000 and 0.792 at 12,000 (cloud), 0.737 on sphere 8000,
0.910 on torus 8000 and 0.901 on circle 3000. Below the threshold the threads
cost: cloud 1200 in dimension 2 took 1.189, torus 1200 in dimension 1 1.188
and sphere 800 in dimension 1 1.092.

## What else was tried

- **A lower threshold, 2^19 lengths** (1,024 points). On eight threads every
  one of eight rows was slower, 1.004 to 1.148; on one thread there was no
  difference, 0.978 to 1.033, which is the noise of these runs (a6000-2, 5
  repetitions after a warm-up, modulus 47, the neural sets of
  benchmarks/formal.py timed from start to exit by `runone`, other cores in
  use at most 0.5).
- **A line of edges for every piece in the scatter**: a range gathered 8 edges
  (64 bytes) for a piece and wrote them in one go with `copy_nonoverlapping`.
  The bytes were the same. The scatter went from 109.5 to 178.6 ms on one
  thread (cloud 8000) and from 237.0 to 401.7 ms (cloud 12000), and from 71.2
  to 120.5 ms and from 203.0 to 295.6 ms on eight; the sort of the pieces from
  175 to 184 ms and from 402 to 421 ms on one thread (a6000-1, 2026-12-25,
  instrumented builds, medians of 3 runs).
- **Fewer pieces**, 2^10, 2^9 and 2^8 instead of 2^11 (`leading` in
  `ShortEdge::sorted_from_on`). The scatter is a little faster and the sort of
  the pieces much slower, and the preparation as a whole is slower every time.
  For cloud 12000 the preparation took 732, 748, 775 and 778 ms on one thread
  and 289, 305, 345 and 377 ms on eight; for cloud 8000 324, 333, 342 and 348
  ms on one thread and 123, 125, 142 and 158 ms on eight (a6000-2, 2026-12-25,
  instrumented builds, medians of 3 runs). More than 2^11 pieces were not tried.
- **A scratch as long as the longest piece for every job.** Bad where one piece
  holds nearly all edges: with 8,000 points, one length 0 and all others between
  1 and 1.06, a run in dimension 0 on eight threads took 21.1 s and 2.0 GB, now
  0.9 s and 0.63 GB; one thread for all, as before this record, 1.1 s and 0.63 GB
  (the machine of [benchmarks/README.md](../../benchmarks/README.md),
  2026-12-25, medians of 3 runs, informal, other programs running).
- **A pool of its own for every call** and **sorting the pieces in groups fixed
  per thread** were not measured apart.

## What was not measured

- Nothing between 1,200 and 3,000 points: 2^22 lengths are 2,897 points, and
  whether a threshold in between pays is not known.
- More than eight threads, and machines with fewer cores.

## Where

`PARALLEL_FROM`, `over_blocks` in `src/utils/mod.rs`; `scan_lengths` in
`src/engine/algorithm.rs`; `ShortEdge::sorted_from`, `sorted_from_on`,
`over_ranges` in `src/types/edge.rs`; `prep_threads` in `src/switches.rs`.
