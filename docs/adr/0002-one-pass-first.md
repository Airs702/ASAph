# 0002. One pass over the edges first, columns for the rest

Decided 2026-12-23.

## Decision

Dimensions 1 and 2 are done in one walk over the edges that carries a cocycle of
every open class. The column reduction stays in the engine as a whole, for the
inputs the pass does not take ([METHOD.md](../METHOD.md), "When the columns are
used"). If the pass gives up on the way, its work is lost and the columns start
from the beginning. The pass runs on one thread.

## Why

- At nearly every edge nothing happens, and a program that settles an edge as a
  whole was far ahead of those that reduce columns. In dimension 2, on 42
  matrices from recordings, PCPH was 11 times as fast as our columns of that
  time and ripser-forest, which reduces columns, 5 times (medians, 2026-12-23).
- With the pass, dimension 2 went from 1.73 to 0.043 s, and dimension 1, which
  had had a simpler pass since the day before (see below), from 0.037 to 0.016 s
  (formal, medians of 60 and 440 matrices, from Python, one thread).
- The columns are needed for dimensions above 2, for primes above 127 and where
  many edges share a length, and the pass is tested against them (0001).

## Many edges of one length

Their triangles and tetrahedra have to be listed, and that can cost more than
the columns. 1,200 points near a torus, distances rounded to fewer and fewer
values, dimension 2 with cocycles, one run each (2026-12-23):

| Edges of one length, median | Pass, s | Columns, s |
|---|---|---|
| 6 | 0.25 | 4.2 |
| 12 | 0.72 | 4.2 |
| 22 | 2.7 | 4.2 |
| 194 | 13.6 | 4.4 |
| 1,833 | 25 | 5.1 |

`CROWDED` = 16 comes from a first test on the morning of that day. There the two
took equally long at about 10 edges of one length with 400 points, at 15 with
800 and at 23 with 1,200. The rule takes the mean over the edges, which in the
table is about twice the median over the lengths, so only the first row stays
below 16. The table was made with the pass forced; without that the other rows
go to the columns, although the pass was faster on two of them. Since then the
pass has become faster, and on 2026-12-24 so have the columns on such inputs
(0004). Where the best line lies now was not looked for. On 44 real matrices the
mean was 1.01 at most, so they never come near the line.

`MAX_LISTED`, `Stars::most` and `Walk::budget` keep memory and lost work in
bounds. `Stars::most` was added after the last two matrices of the table had
cost three times as much as the columns alone, because the pass gave up on them
so late. It is edges × points / 32, at least 2^22, meant as a third of what the
columns would cost, or half a second; we found no measurement behind it.
`SMALL_CLASS` is another kind of limit: up to 32 edges of one length are
compared pair by pair, to see whether the listing can be avoided. None of the
four was tuned.

## What else was tried

- **Faster columns.** With two ideas of ripser-forest, listing the triangles by
  words of bits and no queue, the same 42 matrices took 0.60 s instead of 1.76
  (2026-12-23). But two matrices of 1,600 points gained 20 % at most, and PCPH
  stayed 4 times as fast. Not taken in.
- **A pass for dimension 1 alone** (2026-12-22). It halved the time there and
  left dimension 2 as slow as before. It is still in the engine (`Walk::run`),
  for dimension 1 where dimension 2 goes by columns.
- **Several threads in the pass** were not tried. Every edge needs what the one
  before it left, and the order fixes the bytes. For many matrices the threads
  do more outside: eight at a time with one thread each took 0.25 s per matrix,
  one with eight threads 1.27 s (columns, 2026-12-22).

## Cost

- Two engines have to be kept and give the same bytes.
- When the pass gives up, time is lost: 0.5 s against 0.1 s in the worst case
  met. On the 44 real matrices it never gave up.
- It loses to other programs on random distances, on a public matrix with many
  equal lengths (`fractal_r_512`, dimension 2: 0.11 s against 0.077 for PCPH and
  0.067 for ripser-forest), and in dimension 1 with many points to PCPH; see
  [benchmarks/README.md](../../benchmarks/README.md).

## Where

`compute_by_links`, `by_links`, `CROWDED` in `src/engine/stars.rs`; `applies` in
`src/engine/one_pass.rs`; `compute_barcodes` in `src/engine/algorithm.rs`.
