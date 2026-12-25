# 0016. The lengths are cleaned in one walk

Decided 2026-12-25.

## Decision

`DenseDistanceMatrix::from_lower_triangle` makes one walk over the lengths: it
turns -0.0 into 0.0 and notes whether any length is NaN and whether any is
negative. The shortest length is looked for in a second walk only if one is
negative; without a negative length the shortest is 0. Where a NaN is, is
searched for only when there is one, for the message of the error. What the
cleaning is for: docs/adr/0009.

## Why

Three forms of the function were built. The stage `triangle` of the main
program, in milliseconds (a6000-2, Intel Xeon W-2255, 2026-12-25, one thread on
cpu 2, instrumented builds, median of the last three of four runs; not the
formal protocol, other programs not recorded):

| Matrix | Points | NaN search, then a walk with the smallest | One walk with the smallest in it | One walk, the smallest only if a length is negative |
|---|---|---|---|---|
| g1200 | 1,200 | 1.6 | 1.3 | 0.1 |
| Q_M1 | 1,600 | 2.7 | 2.2 | 0.3 |
| Rday1_M2 | 1,600 | 2.8 | 2.2 | 0.3 |
| g2400 | 2,400 | 6.3 | 5.0 | 0.8 |
| circle | 3,000 | 9.9 | 7.7 | 1.3 |
| cloud | 8,000 | 70.7 | 55.2 | 11.1 |

The third form is the one of this repository. The smallest taken in the walk
is what keeps the second form from being done in wide registers; the generated
code was not looked at, the times are what was measured.

Whole runs: the third form against the second took 0.944 to 0.986 of the time
on the eight rows of the neural sets, and the second against the first, which
changes the reading as well (0015), 0.966 to 1.004 (a6000-2, 5 repetitions
after a warm-up, modulus 47, timed from start to exit by `runone`, other cores
in use at most 0.5).

## What was not measured

The second walk, on a matrix with negative lengths: none of these matrices has
one, so the walk for the shortest was never timed.

## Where

`from_lower_triangle` in `src/matrix/dense.rs`; `not_a_number`;
`negative_lengths_are_rounding` and `ROUNDING` in `src/matrix/mod.rs`.
