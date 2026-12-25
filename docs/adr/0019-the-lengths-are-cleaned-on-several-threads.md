# 0019. The lengths are cleaned on several threads

Decided 2026-12-25.

## Decision

`cleaned` in `src/matrix/dense.rs` walks the lengths in blocks of 2^16 on as
many threads as `prep_threads` gives above one, from `PARALLEL_FROM` lengths
on; below it on the calling thread. What the blocks give, whether a length is
NaN and whether one is negative, is combined. The walk itself is the one of
0016.

## Why

The stage `clean` of a copy of this repository with a timer around the walk, in
milliseconds (2026-12-25, a6000-1, Intel Xeon W-2255, three runs each, not the
formal protocol, other programs not recorded):

| Matrix | Lengths | 1 thread | 10 threads |
|---|---|---|---|
| g12000 | 71,994,000 | 24.7 to 24.8 | 8.9 to 9.1 |
| cloud 12000 | 71,994,000 | 24.4 to 24.8 | 8.6 to 9.2 |
| g4000 | 7,998,000 | 2.4 to 2.5 | 0.8 to 1.0 |

## What else was tried

The three forms of the walk of 0016, on one thread.

## What was not measured

- Between two and ten threads.
- A matrix with negative lengths, where a second walk follows (0016).

## Where

`cleaned`, `from_lower_triangle` in `src/matrix/dense.rs`; `prep_threads` in
`src/switches.rs`; `PARALLEL_FROM` in `src/utils/mod.rs`.
