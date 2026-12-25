# 0017. The groups of equal length are looked at on several threads

Decided 2026-12-25.

## Decision

- From 2^22 edges on (`PARALLEL_FROM` in `src/utils/mod.rs`), `applies` in
  `src/engine/one_pass.rs` looks at the edges in blocks of about the same size
  on as many threads as `prep_threads` gives above one; below it, and with
  `ASAPH_APPLIES_SEQ=1`, it stays on the calling thread. The number that
  decides is that of the edges: the work is one look at every edge.
- A block gives the first and the last group of equal length it holds, which
  may go on in the blocks beside it, and what the groups between them add up
  to. The blocks are then put together in the order of the edges, where the
  groups that reach from one block into the next are closed.
- What comes out is the same for any number of threads: with one thread the
  whole list is one block. That block does not go through rayon, which would
  start the pool of the process for it, a thread for every processor. Tried by
  mistake, it took 3.8 ms more in every run (4.85 against 1.05 ms from start to
  exit, 50 points, medians of 150 runs on the machine of
  [benchmarks/README.md](../../benchmarks/README.md), informal), and the program
  stopped where the system allowed no more threads.
- `ASAPH_APPLIES_SEQ=1` lets the two routes be compared in one build (0012);
  the whole runs below were taken with it.

## Why

The stage `applies` of an instrumented build, in milliseconds (2026-12-25,
a6000-1, Intel Xeon W-2255, one or two runs each, not the formal protocol,
other programs not recorded):

| Matrix | Points | 1 thread | 2 | 4 | 8 | 10 |
|---|---|---|---|---|---|---|
| g12000, 49,644,693 edges | 12,000 | 188.4 to 188.8 | 104.5 to 110.4 | 55.1 to 55.3 | 28.6 | 23.2 to 23.4 |
| cloud 12000, no threshold | 12,000 | 157.8 to 160.3 | 102.2 to 102.5 | 56.6 to 56.8 | 30.4 | 25.1 |
| g4000, with its threshold | 4,000 | 13.9 | 8.1 | 4.2 | 2.2 | 1.8 |

Whole runs of the build of this repository, ten threads against ten threads
with `ASAPH_APPLIES_SEQ=1`, three runs each (2026-12-25, a6000-1, not the
formal protocol, other programs not recorded): g12000 1,150.2 to 1,183.2 ms
against 1,336.3 to 1,345.4 ms; cloud 12000 1,226.9 to 1,238.9 against 1,363.4
to 1,377.0; g4000 235.5 to 243.0 against 247.9 to 258.9.

## What else was tried

Nothing: the look at the groups was on one thread before.

## What was not measured

- Fewer than 2^22 edges, where the threads are not used.
- More than ten threads.

## Where

`applies`, `applies_on`, `groups_of`, `close_group` in
`src/engine/one_pass.rs`; `prep_threads` in `src/switches.rs`;
`PARALLEL_FROM` in `src/utils/mod.rs`.
