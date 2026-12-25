# Why it is fast

The points are joined pair by pair, the closest first. A bar says at which
length a component (dimension 0), a loop (1) or a cavity (2) appears and at which
it ends.

A typical matrix of the benchmark has 1,200 points. Half a million edges join
them, and these bring in 100 million triangles and 13 billion tetrahedra. ASAph
finds all bars up to dimension 2 in about 44 ms. That is less than half a
nanosecond for each triangle, so it cannot look at the triangles one by one.
This page says what it does instead, what each part of that is worth, and where
it fails.

In short, with medians over 60 matrices for dimension 2, the 57 of the
[benchmark](../benchmarks/README.md#matrices) and three more:

1. **At 99.5 % of the edges no components join, no loop or cavity opens and no
   loop ends.** The points joined to both ends of the edge show it.
2. **ASAph asks this first**, for the whole edge at once and by operations on
   rows of bits. 96 % of the edges are finished with it, at 51 ns each.
3. **The other edges are settled from the common neighbours too**, for all open
   classes together and in general without going through all their tetrahedra.
   That is still done at some edges of equal length and, if cocycles are wanted,
   where a cavity ends.

In dimension 2 this is why ASAph is 27 to 1,650 times faster, in the medians of
the formal timing, than the older programs that reduce the coboundary matrix
column by column, and 6 times faster than ripser-forest, the newest of that
kind. It is not why it is about three times faster than PCPH, which had the
shortcut of point 2 before. There the reason is what a single edge costs
([below](#against-pcph)).

The times on this page are informal, see [the end](#how-this-was-measured). The
formal ones are in [benchmarks/README.md](../benchmarks/README.md).

## At nearly every edge nothing happens

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="links-dark.svg">
  <img alt="Three kinds of new edges: no common neighbour, 0.34 % of the edges; common neighbours in one piece, 99.53 %; in two or more pieces, 0.12 %" src="links-light.svg">
</picture>

The edges are added from the shortest to the longest. The *link* of a new edge
is the graph of the points that are already joined to both of its ends. With the
edge comes a triangle for every point of the link and a tetrahedron for every
edge of it. What they can change is decided by the link alone:

- **It is empty.** The edge joins two components or opens a loop.
- **It is in one piece.** No loop and no cavity opens, and no loop ends. An open
  cavity can end, but only one that the two ends of the edge and a closed ring of
  these points enclose.
- **It is in several pieces.** Every piece after the first ends a loop or opens
  a cavity. An open cavity can end here too, under the same condition.

This is exact. The shares in the figure are medians over the 60 matrices for
dimension 2, counted by a separate program that shares no code with the engine
(`benchmarks/why/atlas.c`). The share of links in one piece runs from 98.8 to
99.6 %.

So components join, a loop opens or ends, or a cavity opens at about 2,400 of
500,000 edges: two for each point, and half of them only join components. The
edges at which a cavity ends come on top, at most one for each cavity, 96 in the
median.

On known shapes such as the torus the 2,400 follow the points, not the edges. In
a recording they grow a little faster than the points, for random distances much
faster:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="growth-dark.svg">
  <img alt="All edges, and the edges with an empty link or one in several pieces, against the points: on a flat torus, in one recording, and for random distances" src="growth-light.svg">
</picture>

Both axes are logarithmic. On the flat torus the edges grow 263 times from 300
to 4,800 points, and those with an empty link or one in several pieces 16 times,
like the points. There are 1.8 of them for each point; on a sphere 1.5 to 1.6,
in a ball 1.9 to 2.2. In the recording it is 1.6 for each point at 1,200 points
and 2.2 at 4,000, for random distances 8 at 60 points and 19 at 175.

**Why so few?** This is known geometry. Take two points at distance r among
points that lie densely. All their common neighbours lie within 0.87 r of the
middle between them. A point less than 0.13 r away from that middle is therefore
joined to each of them and holds the link together, and then the edge changes
nothing in any dimension ([Bobrowski and Skraba](https://arxiv.org/abs/2406.05553),
Lemma C.1). Where points fill the space around the edge and the edge is much
longer than the gaps between them, there nearly always is such a point: for
random points in the plane in 76 % of the cases if the edge is 10 times as long as
the mean distance to the nearest neighbour, in 96 % if it is 15 times as long. For
random points with a density in Euclidean space the same paper proves that the
number of changes in each dimension grows like the number of points, at a rate
that does not depend on the density: over all lengths if they fill a convex
region, for many other densities up to a length that shrinks as the points become
more.
[Koyama, Mémoli, Robins and Turner](https://arxiv.org/abs/2307.16333) use a
larger region of this kind in a program for dimension 1. The edges with an empty
link form the relative neighbourhood graph of the points. In the plane 1.28 for
each point are expected (Devroye 1988); on the flat torus we count 1.27 to 1.28.

What we add are the counts. The ball above is a case of the theorem. The torus and
the sphere are surfaces; there the argument holds only for edges that are short
against their size, but we use nearly all pairs, up to the length at which one
point is joined to all others. And the 60 matrices hold distances of a fuzzy
neighbour graph. That few edges matter there too is what we see, not what we can
prove. The lemma does not cover all of it either: in the 60 matrices 69 % of the
edges have a point joined to all others, in the median, and most of the other
links are in one piece all the same.

**Random distances are the opposite.** Two points close to a third need not be
close to each other. With 175 points 15 % of the links are in several pieces
instead of 0.1 %, and thousands of classes are open at the same time. ASAph is
slow there.

## What the engine does with an edge

In this order. [METHOD.md](METHOD.md) has the details, and says where each idea
comes from.

1. **Pass over it.** Every point has a row of bits, one for each point it is
   joined to; the AND of two rows is the link. Every open cavity is kept as
   numbers on some of the triangles, its *values*; on all others it is 0. A second
   set of rows marks the sides of such triangles. If the link is in one piece and
   no mark is next to it, the edge is finished in dimension 2. In dimension 1 an
   open loop has values on edges, and some point of the link must show that the
   new edge gets the value 0. All of this works on 64 or 256 points at a time.
   The marks stop it more often where a large cavity stays open: 69 to 86 % of the
   edges are passed over on the flat torus and the sphere, 96 to 99 % in the ball,
   which has none.
2. **One point of the link is joined to all others.** Then nothing opens or
   ends, and the values on the new triangles are copied from the triangles at
   that point.
3. **Anything else.** The values are carried along a tree through each piece of
   the link. An edge of the link that contradicts them ends a cavity.

All open classes go through this together, so the edges are walked once. A
reduction by columns follows one class after the other and goes for each through
the triangles or tetrahedra next to its column, so it meets the same ones many
times. Here a triangle keeps one number, which stands for its values in all open
classes, and triangles with equal values share it.

## What each part is worth

Every line is the engine with one thing switched off, in two lines two, and the
rest left as it is. The parts stand in for each other: an edge that may not be
passed over can still have a point joined to all others. So the factors must not
be multiplied. All variants gave the same bars on all matrices that they
finished. A dash means not measured.

| Switched off | 60 matrices, median (range) | Q_M1, Euclidean, 1,600 points | One recording, 4,000 points | Random distances, 175 points |
|---|---|---|---|---|
| nothing | 0.044 s | 0.177 s | 1.28 s | 3.92 s |
| Passing over edges | 14 × (1.2 to 164) | 1.5 × | 56 × | 1.0 × |
| The search for one point joined to all others | 1.2 × (1.0 to 2.6) | 2.1 × | 2.0 × | 1.0 × |
| Both of these | 44 × (3.8 to 153) | – | – | – |
| The tree; tetrahedra are listed instead | 2.5 × (1.2 to 50) | 27 × | 5.2 × | 1.05 × |
| The tree and the search for one point | 49 × (2.1 to 153) | 28 × | – | 1.1 × |
| Equal values shared | 1.07 × (1.0 to 2.3) | 1.6 × | 1.4 × | 2.3 × |
| Registers of 256 bits | 1.2 × (1.1 to 1.3) | 1.06 × | 1.2 × | 1.04 × |
| Rows fetched ahead of time | 1.0 × (0.96 to 1.07) | 0.97 × | 1.0 × | 1.03 × |

- **With passing over, the search for one point and the tree off at once, the
  speed is gone.** Then every triangle and every tetrahedron is listed. On the
  grid module Q_M1 with 1,200 points this takes 59 s instead of 0.056 s. Ripser,
  run beside it on the same matrix, takes 61 s. So walking the edges only once is
  not what makes the engine fast; not listing the simplices is.
- **On typical matrices passing over edges is the largest single part.** Without
  it the run takes 14 times as long. It does not do the work alone: with it, but
  without the tree and the search for one point, the run takes 49 times as long.
- **On the two Euclidean matrices it is the tree.** Large cavities stay open for
  long there, and only 61 % of the edges of Q_M1 and 53 % of those of Rday1_M2
  can be passed over. Without the tree the tetrahedra must be listed wherever no
  point of the link is joined to all others. That is so at 1.2 and 2.4 % of all
  edges, yet the runs then take 27 and 42 times as long.
- **Shared values** matter where very many triangles carry a value or a value has
  many terms: a factor of 1.6 to 1.9 on the Euclidean matrices, 1.6 to 2.3 on the
  torus and the sphere from 1,200 points on, 2.3 on random distances. On 57 of the
  60 matrices it is at most 1.35.
- **The wide registers of the processor** give a factor of 1.2. Reading rows ahead
  of time gave nothing that we could measure on the 60 matrices. For dimension 1
  alone, from 4,000 points on, a run takes 5 to 18 % longer without it.
- **Registers of 512 bits (AVX-512) gave nothing, so the engine stays with AVX2.**
  In a trial build the speed relative to AVX2, in the median, was 0.96 for H2 on
  the 60 matrices and 1.00 for H1 on 40; with memory aligned to 64 bytes 0.98 and
  1.00; with the newer instructions on 256 bits 1.00 and 1.00. On one public
  matrix of 4,096 points it was 1.01 to 1.04, within the noise. Bars and cocycles
  were the same in every run. This was not a formal timing: 2026-12-24, Xeon Gold
  6348, one thread, five runs of each variant in turns (three on the public
  matrix), other jobs on the machine (load about 15 on 16 cores). It shows that
  there is no large gain, not differences of one or two percent.

## Against PCPH

PCPH passes over edges by the same rule, and this step of ASAph follows its
source closely. Both pass over 96 % of the edges in the median of the 60
matrices. On the Euclidean Q_M1 it is 74 % in PCPH and 61 % here; the rest are
edges at which ASAph first writes a value of dimension 1, which PCPH does within
the passing. So the idea is not the difference. In the median PCPH takes 137 ms
and ASAph 45 ms, both with a clock inside, and this is where the time goes:

| | PCPH | ASAph |
|---|---|---|
| Edges passed over | 88 ms, 181 ns each | 25 ms, 51 ns each |
| Other edges | 15 ms | 7 ms |
| Reading, sorting the edges, start and end | 31 ms | 13 ms |

Each number is a median of its own over the 60 matrices, so the columns do not
add up exactly.

- **On typical matrices it is the price of passing over one edge.** This makes
  up 63 of the 92 ms, and more than half of the difference on 52 of the 60
  matrices. As a test, three supposed causes were removed from a copy of PCPH:
  it now keeps the two ends of each edge instead of computing them with a square
  root, reads the marks only where there are any, and follows the link in one
  plain loop that the compiler can put into wide registers. The copy takes 98 ms
  instead of 137, with the same bars. So 39 of the 63 ms are explained, most of
  them by the last change. What is left shows under a sampling clock, here on the
  41 recordings of the 60 matrices without Q_M1, in ms for one matrix:

  | At the edges passed over | PCPH | the changed copy | ASAph |
  |---|---|---|---|
  | Is the link in one piece? | 61 | 26 | |
  | The AND of the rows, its size, the marks | 21 | 19 | |
  | One triangle for dimension 1 | 7 | 6 | |
  | The two ends of the edge | 8 | 2 | |
  | Together | 96 | 54 | 25 |

  These are means, taken with the clock running, so they differ a little from
  the medians above. ASAph does all of it in a few loops over the same rows. It
  does not count how many points the link has. For dimension 1 it only checks,
  where an open loop has a value near, that some point of the link gives the edge
  the value 0.
- **On the Euclidean matrices it is the other edges**, with 88 and 94 % of the
  difference. Where one point is joined to all others, ASAph needs 0.45 µs on
  Q_M1 and 0.64 on Rday1_M2, PCPH 2.8 and 4.9, the search for the point included.
  At the remaining edges ASAph needs about 5 µs. PCPH goes through the triangles
  one by one there and needs 38 and 58. The tree avoids that.

## Where it is slow

- **Random distances.** With 175 points and random distances 99 % of the time
  goes into the 2,600 edges at which a cavity opens or ends. Up to 2,356
  cavities are open at once. At an edge where cavities end, usually several, every
  value that involves them has to be rewritten, and such an edge takes 4 ms.
  ripser-forest, which takes the classes one after the other, needs a third of the
  time.
- **Equal lengths.** Edges of the same length are settled in the order of
  Ripser, because the order decides which class ends. If classes open or end
  among them, their triangles and tetrahedra are listed after all. On
  `fractal_r_512` every fifth edge is of this kind, and they take 85 of 102 ms.
  PCPH and ripser-forest are faster there. If equal lengths are the rule, as
  with rounded distances, ASAph falls back to columns.
- **One large cavity that stays open.** On a sphere of 2,400 points with a little
  noise a run takes 10.6 s and 1.2 GB. As many points in a ball, which has no large
  cavity, take 0.16 s; on the flat torus, which has one too, it is 0.6 s and 115 MB.
  The cavity has values all over the sphere, so 31 % of the edges cannot be passed
  over. PCPH takes 81 s and 2.8 GB there.
- **Dimension 1 alone, with many points.** Both programs then ask only whether
  the two ends have a common neighbour and whether an open loop has a value near.
  From 2,400 points on PCPH takes 9 to 14 % less time in these runs. Under the
  sampling clock the pass over the edges takes 417 ms against 372, in the mean of six
  samples. Another 73 ms go into a check before it: ASAph goes once through the
  sorted list to look for equal lengths, and PCPH does nothing like it. All the
  rest, reading, listing and sorting, takes no longer than in PCPH, 439 against
  464 ms. Since then several threads can share those 73 ms
  ([0017](adr/0017-threads-for-the-groups-of-equal-length.md)); on one thread
  nothing has been tried. The wide registers and the fetching ahead are not to
  blame: without them ASAph is no faster.

## How this was measured

On 2026-12-24, on the machine of the formal timing, but not by its rules. Up to
four processes ran at the same time, each on a core of its own, and the programs
took turns on every matrix. The times are medians of three runs; the slow
variants, the known shapes and, in dimension 2, the larger samples ran once.
Everything is modulo 2 and on one thread, so that PCPH and ripser-forest can
take part. The bars of the first run of every program on every matrix were
compared with those of the unchanged engine, 2,206 runs, and there was no
difference. The repetitions were not compared, nor were 22 runs that were stopped
before their end.

- `benchmarks/why/variants.py` makes the copy of the engine in which one part at
  a time can be switched off, and the one with the clock.
- `benchmarks/why/pcph_variants.py` makes the changed copies of PCPH.
- `benchmarks/why/atlas.c` counts what every edge brings, `series.py` makes the
  known shapes, `turns.py` runs the programs.
- `benchmarks/why/prof.c` is the sampling clock, `sample.py` runs a program under
  it.
- `benchmarks/why/counts.csv` and `times.csv` hold the counts and the times in
  dimension 2 for each matrix, but for three of the 60: two from recordings and one
  from an artificial network, whose data are not published. The formal timing leaves
  them out too. `condense.py` made the two files, `links.py` and `growth.py` draw the
  figures. The factors in the table above compare runs of the same
  round; `times.csv` has medians over all rounds, so they differ a little. The
  shares passed over, the split of the time, the memory and the runs in dimension
  1 are not in these files.

This virtual machine cannot read the counters of the processor. So the page can
say which change makes a program faster, but not why the processor likes it.
