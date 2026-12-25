# 0014. The program asks for huge pages itself

Decided 2026-12-25.

## Decision

`huge_pages` in `src/utils/mod.rs` asks for huge pages behind a block of 2 MiB
or more (`madvise(MADV_HUGEPAGE)` on Linux, nothing elsewhere). The blocks
that ask are

- the block of edges of a full matrix, before the scatter writes them
  (`ShortEdge::zeroed` in `src/types/edge.rs`), which is why that block is
  allocated without writing it;
- the three blocks with the rows of bits of the pass over the edges (`Rows::new`
  in `src/engine/one_pass.rs`);
- the block of lengths that `read` in `src/main.rs` makes for the file, before
  the file is read into it. `huge_pages` is public for this, the program not
  being a part of the library.

Nothing changes but which pages back the block. The table of labels of the
older walk, 4 n^2 bytes, does not ask: it counts on staying mostly untouched
(comment at `MAX_POINTS` in `src/engine/one_pass.rs`), and a large page would back
2 MiB for one label in it. That it would take more memory is by reading, not
measured: where it was tried, with 5,000 points in dimension 3, the memory was the
same (199 and 200 MB).

## Why

Two builds that differ only in the advice, `asaph-par` without it and `asaph-hp`
with it, on a6000-1 (Intel Xeon W-2255, 2026-12-25, not the formal protocol,
other programs not recorded). Time of the build with the advice over time of
the build without it, dimension 1:

| Matrix | Points | 1 thread, cpu 0, 3 rounds | 8 threads, all 20 logical processors, 5 rounds |
|---|---|---|---|
| cloud | 12,000 | 0.925 | 0.900 |
| sphere | 8,000 | 0.928 | 0.899 |
| cloud | 8,000 | 0.938 | 0.913 |
| torus | 8,000 | 0.936 | 0.934 |
| cloud | 4,000 | 0.950 | 0.921 |
| circle | 3,000 | 0.963 | 0.981 |
| cloud | 1,200 | 0.968 | 0.843 |
| torus | 1,200 | 0.976 | 0.879 |
| sphere | 800 | 0.962 | 1.024 |

In dimension 2, on 1,200 and 800 points, the two builds are within 2 % of each
other: 0.980 to 1.003 on one thread, 0.958 to 1.014 on eight.

The block of lengths was added on the same day. The read walks it once, here on
one thread whatever the number of threads (0018 came later): 288 MB at 12,000
points, which are 70,307 pages of 4 KiB or 138 pages of 2 MiB. Two builds that
differ only in the advice for the lengths, `asaph-hp7-prof` without it and
`asaph-hp8-prof` with it (a6000-1, Intel Xeon W-2255, 2026-12-25, stage timers
of instrumented builds, dimension 1, modulus 47, median of 3 runs, not the
formal protocol, other programs not recorded). The stage `read` of the main
program, in milliseconds:

| Matrix | Points | 1 thread, cpu 2 | with the advice | 8 threads, cpus 0-7 | with the advice |
|---|---|---|---|---|---|
| g4000 | 4,000 | 12.6 | 7.1 | 13.3 | 7.7 |
| g8000 | 8,000 | 48.5 | 28.0 | 52.5 | 29.9 |
| g12000 | 12,000 | 108.0 | 63.8 | 109.9 | 64.0 |
| cloud | 8,000 | 48.8 | 27.1 | 50.3 | 28.6 |
| cloud | 12,000 | 107.8 | 61.0 | 112.5 | 65.9 |

The sum of the stage timers on one thread went from 329 to 320 ms (g4000),
from 874 to 836 ms (g8000), from 2,082 to 2,021 ms (g12000), from 878 to 843
ms (cloud 8000) and from 2,042 to 1,973 ms (cloud 12000); on eight threads
from 1,640 to 1,579 ms (g12000) and from 1,527 to 1,500 ms (cloud 12000, where
the pass itself took 920 ms in one build and 950 ms in the other). The bars
are the same bytes with and without the advice.

The 106 ms that [0015](0015-read-into-the-final-place.md) gives for the read
of 12,000 points are 63.8 ms with the advice.

## What else was tried

The advice for the address of the block alone does nothing, the system
refusing an address that is not the start of a page; so the pages around the
block are advised, from the page boundary below its start to its end.

## What was not measured

- Which of the blocks the time comes from: the edges and the rows of bits were
  switched on together. The lengths were measured apart, in the second table.
- The lengths of a matrix that comes from Python: they are not read from a
  file, and nobody asks for huge pages behind them.
- A whole run timed from start to exit for the second table: its sums are
  those of the stage timers of an instrumented build.
- A machine where transparent huge pages are off: the machine of
  [benchmarks/README.md](../../benchmarks/README.md) has large pages off, and
  nothing was timed there.
- The edges of a sparse matrix, which are not made in a block of their own.

## Where

`huge_pages` in `src/utils/mod.rs`; `ShortEdge::zeroed` in `src/types/edge.rs`;
`Rows::new` in `src/engine/one_pass.rs`; `read` in `src/main.rs`.
