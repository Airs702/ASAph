# 0004. A column goes to the edge sweep after 16 additions

Decided 2026-12-22, the rule for equal lengths 2026-12-24.

## Decision

A column of dimension 1 or 2 that is not finished after 16 additions
(`sweep_at`) goes to the edge sweep. That keeps the column but not its
coboundary, and finds the next pivot by walking the edges. Where a run of edges
has one length, the simplices of that length are found from the column if

    terms of the column × points < 8 × edges of the run

and from these edges otherwise.

## Why

- The coboundary of a long column can be tens of millions of entries (0005). The
  sweep does without them. On two matrices of 1,600 points dimension 2 went from
  17.7 to 5.0 s and from 45.5 to 11.1 s, the memory of the second from 0.95 to
  0.23 GB (2026-12-22, 16 threads, the sweep then after 256 additions; the times
  before it are higher than in 0005 because the machine was slower that day).
- The number was 256 at first and was then lowered to 16, for dimension 2 last,
  after a test on 63 matrices: 16 was never more than 2 % slower there, up to
  21 % faster, and 2 % faster in the median. On random distances nearly every
  second addition brings a whole stored column; there 16 took 12.4 s and 256
  took 31.1.
- A run of equal lengths can hold nearly every edge. Testing every triangle on
  it for every column took 26 minutes in dimension 1, on a matrix of
  1,200 points in which 651,848 of 719,400 edges have length 0. Looking only at
  the terms of the column next to these edges brought that to 3.7 s, the rule to
  1.3 s (2026-12-24). The factor 8 was measured; from 4 to 32 it hardly matters.

## 16 is not the best number

The day after, sweeping from the first addition on (`ASAPH_SWEEP_AT=0`) took
1.19 s on 42 matrices, against 1.55 s after 1 addition, 1.73 after 4, 1.76 after
16 and 2.08 without the sweep (dimension 2, bars only, modulo 2, 2026-12-23).
The number stayed because these matrices went to the pass over the edges on the
same day (0002). What the columns still get was not measured this way: dimension
2 whenever a dimension above 2 is wanted, many equal lengths, primes above 127
(which the sweep does not take) and inputs that the pass gives up. Whoever works
on the columns again can begin here.

## What else was tried

Three trials of 2026-12-24. The first two gave the same bytes. Neither was taken
in, because no further work on speed was wanted.

- **After a long walk that finds nothing, looking for the next length from the
  terms**: three inputs built to make the sweep lose went from 6.5 to 1.3 s, 15
  to 1.7 s and 0.65 to 0.10 s, an ordinary one from 0.55 to 0.70 s.
- **Sorting a long list once instead of keeping a queue**: three ordinary inputs
  on which the sweep loses went from 16 to 10 s, 7.0 to 4.4 s and 23 to 19 s,
  two others became 11 and 16 % slower.
- **Starting the sweep later** was slower on rounded distances: 7.0 or 12.0 s
  instead of 5.2, and over 15 instead of 8.5 (one run each).

## Cost

- The sweep can lose. Inputs built for that took up to 12 times as long as with
  the sweep off, and the worst of about 320 ordinary ones 1.7 times.
- It needs a dense matrix of at most 16,384 points (0010), a finite threshold,
  and a prime up to 127, so that the sum of two values fits in one byte.
  Elsewhere the queue has to stay (0005).

The sweep is not new. It was written here independently, but holos had it before
for dimension 1, and ripser-forest came out with it on the same day, modulo 2.

## Where

`sweep_at`, `Sweeper`, `sweep_column`, `sweep_ties` in `src/engine/sweep.rs`;
`compute_pairs` in `src/engine/reduction.rs`; switch `ASAPH_SWEEP_AT`.
