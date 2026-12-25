# 0009. Lengths are ordered by their bits and cleaned when they are read

Decided 2026-07-03 (order, canns-lib 0.9.0) and 2026-12-22 (cleaning).

## Decision

The queue of a column and the edge sweep compare lengths as whole numbers
(`f32::to_bits`). That is the right order for numbers from 0 to infinity, and
only for these. (Other tests for equal lengths use `==`; for cleaned lengths the
answer is the same.) So everything that comes in is cleaned first:

- -0.0 becomes 0.0;
- a negative length of at most a millionth of the longest one (`ROUNDING`)
  becomes 0;
- any other negative length is an error, and so is NaN.

Two things are left alone. The births of points, on the diagonal of a sparse
matrix, may be negative, because only dimension 0 uses them. And if nothing but
dimension 0 is wanted, the lengths in a sparse matrix may be negative too.

## Why

- Comparing two whole numbers is one instruction, and it happens at every step
  of the queue. How much time it saves was not written down; by the changelog of
  canns-lib 0.9.0, only the packed words (0011) among its small changes could be
  measured in dimension 1. The sorts of columns still use `total_cmp`.
- Without the cleaning the bars can be wrong. As a whole number -0.0 comes after
  infinity, and it does occur: `-log(1)` is -0.0, and 3 of 783 stored matrices
  had it (their bars came out the same). With many equal lengths it gave bars
  that do not exist, for example one in dimension 1 on 90 points. Negative
  lengths ran until the memory was full.
- Small negative lengths come from rounding, as in `1 - correlation` or
  `-log(1 + 1e-7)`. Why a millionth is the limit was not written down.
- Cleaning costs nothing that could be measured, 0.98 to 1.05 of the time in
  four rounds (2026-12-22).

## What to watch

Every new way into the engine must clean too, thresholds included. The threshold
was forgotten at first: -0.0 gave wrong bars or a run without an end until
2026-12-24.

A zero becomes positive by `+ 0.0`, and that has to come after `f32::min` and
`f32::max`, not before. They may return a zero of either sign, so the compiler
(Rust 1.100) leaves out a `+ 0.0` whose result only goes into one of them. On x86
the right zero came out all the same. On ARM a threshold of -0.0 with a sparse
matrix gave wrong bars until 2026-12-25; the first run of the tests on a Mac
found it.

## Where

`ROUNDING` in `src/matrix/mod.rs` and the readers in `src/matrix/`;
`DiameterEntryT` in `src/types/primitives.rs`; `run` in
`src/engine/algorithm.rs` for the threshold.
