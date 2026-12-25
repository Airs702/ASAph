# 0020. The scatter writes lines of edges without reading them first

Decided 2026-12-25.

## Decision

- From `STREAM_FROM` (4) threads on, and on x86_64, the scatter of the edges
  writes a line of 8 edges of a piece at a time with non-temporal stores
  (`_mm_stream_si64`), which do not read the line of the block first. The
  first edges of a piece, up to the place where a line of the block begins,
  and the last ones, which do not fill a line, go with ordinary stores.
  `ASAPH_SCATTER_PLAIN=1` keeps to ordinary stores, and so does a block that
  does not start at a multiple of 8 bytes.
- The places of a piece are filled in the same order as by `scatter_rows`, so
  what comes out is the same.
- `ASAPH_SCATTER_PLAIN=1` lets the two routes be compared in one build (0012);
  the whole runs below were taken with it.

## Why

The stage `scatter` of instrumented builds, in milliseconds: the scatter of
this repository with ordinary stores, and a copy of it with the lines
(2026-12-25, a6000-1, Intel Xeon W-2255, one or two runs each, not the formal
protocol, other programs not recorded):

| Matrix | Stores | 1 thread | 2 | 4 | 8 | 10 |
|---|---|---|---|---|---|---|
| g12000 | ordinary | 235.6 | 120.9 | 190.7 | 213.2 | 189.8 |
| g12000 | lines | 394.6 to 396.1 | 204.0 to 204.9 | 104.5 to 104.7 | 58.1 to 80.4 | 49.5 to 49.6 |
| cloud 12000 | ordinary | 241.4 | 207.9 | 207.4 | 187.7 | 162.3 |
| cloud 12000 | lines | 363.3 to 370.9 | 191.3 | 98.4 | 55.2 | 47.7 to 47.8 |

Ordinary stores do not get faster with more threads. The lines are slower than
they are on one and on two threads, and faster from four on: that is why
`STREAM_FROM` is 4.

Two things differ in this table. With ordinary stores a length above the
threshold is written too, to a spare place of its range, and the spare places of
all ranges lay in one or two cache lines, which the threads took from one another;
the lines skip such lengths. The spare places now lie 16 edges apart. Whole runs
after that, on another machine (the one of
[benchmarks/README.md](../../benchmarks/README.md), an Intel Xeon Gold 6348,
2026-12-25, dimension 1, medians of 5 runs in turns, informal, other programs
running), in milliseconds:

| Matrix | Stores | 1 thread | 2 | 4 | 8 |
|---|---|---|---|---|---|
| g4000 | ordinary, spare places side by side | 432 | 384 | 355 | 362 |
| g4000 | ordinary, spare places apart | 424 | 377 | 349 | 349 |
| g4000 | lines from 4 threads on | 431 | 368 | 350 | 358 |
| g12000 | ordinary, spare places side by side | 3,032 | 2,282 | 2,275 | 2,274 |
| g12000 | ordinary, spare places apart | 2,977 | 2,358 | 2,173 | 2,140 |
| g12000 | lines from 4 threads on | 2,990 | 2,382 | 2,130 | 2,168 |

There the lines gain nothing over ordinary stores that lie apart, within the
noise of these runs: on one and on two threads all rows do the same, and differ
by up to 4 %. The first table was not taken again on its machine, so whether the
lines still pay there is open.

Whole runs of the build of this repository, ten threads against ten threads
with `ASAPH_SCATTER_PLAIN=1`, three runs each (2026-12-25, a6000-1, not the
formal protocol, other programs not recorded): g12000 1,150.2 to 1,183.2 ms
against 1,291.7 to 1,307.6 ms; cloud 12000 1,226.9 to 1,238.9 against 1,332.3
to 1,350.7; g4000 235.5 to 243.0 against 248.0 to 252.5.

## What else was tried

- **A line of edges for every piece written with ordinary stores** (0013):
  slower than one edge at a time.
- **A head that brought a piece to the start of a line only where the block
  started at the first or the fifth eighth of a line** (`(8 + bias - own % 8)
  % 8` instead of `(8 - ((bias + own) % 8)) % 8`): the same bytes, and slower
  at every number of threads: 497.8, 253.2, 128.7, 70.7 and 59.9 ms on g12000
  and 527.1, 264.6, 133.2, 73.8 and 64.3 ms on cloud 12000, for 1, 2, 4, 8 and
  10 threads.

## What was not measured

- Other processors than the Intel Xeon W-2255.
- A block that does not start at a multiple of 8 bytes: it never happened, so
  the fall back to ordinary stores was never taken.
- More than ten threads.

## Where

`scatter`, `scatter_lines`, `scatter_rows`, `ScatterPtr::write_bits`,
`ScatterPtr::write_line` and `STREAM_FROM` in `src/types/edge.rs`.
