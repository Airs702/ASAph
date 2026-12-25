# How it works

## What is computed

Points, and a length for some or all pairs of them. The edges are added from
the shortest to the longest; a triangle or a tetrahedron is there as soon as
all its edges are. The engine reports when classes of cohomology in dimension
0, 1 and 2 appear and disappear, with coefficients modulo a prime, and on
request a cocycle for each class: a value on every edge (dimension 1) or
triangle (dimension 2) that represents it as long as it lives.

Ripser and most programs after it do this by columns, one after the other, one
for every class, and go each time through the cofacets of the simplices in the
column (a cofacet is the simplex with one more point). Here the edges are walked
once, and all classes that are alive are carried along (`src/engine/stars.rs`,
`src/engine/one_pass.rs`).

## What is kept

One cocycle for every class that is alive. In dimension 1 it is a value on
edges, in dimension 2 a value on triangles. Almost all of these values are
zero, and many edges or triangles have the same values in all classes. So an
edge or triangle carries a *label*, a number that stands for a short list of
(class, value), scaled so that its first value is 1; what has the same list has
the same label. A class that ends changes the lists, not the edges and
triangles that point to them. Pairs of points next to which there is any
labelled triangle are marked in a table of bits.

## One edge

Let (u, v) be the next edge. Its *link* is the graph of the points joined to
both u and v, with the earlier edges among them. Every point w of the link
gives a triangle (u, v, w), every edge (w, x) of it a tetrahedron. These are
all the triangles and tetrahedra that come in with this edge, its *star*.

1. **The link is empty.** The edge joins two components, or it opens a class
   in dimension 1.
2. **The link is connected and no triangle (u, w, x) or (v, w, x) next to it
   has a label.** Nothing happens in dimension 2: the new triangles get the
   value 0. In dimension 1 the edge gets the value that any one point of the
   link forces, z(u, v) = z(u, w) + z(w, v). On most data this is the case for
   almost every edge ([WHY_FAST.md](WHY_FAST.md) has the numbers), and a few
   passes over rows of bits find it out. They look at the marked pairs (u, w)
   and (v, w), so an edge can also be stopped by a labelled triangle that ends
   outside the link. That costs time and changes nothing.
3. **One point a of the link is joined to all others.** No class of dimension 2
   appears or disappears; the values are carried over from the triangles at a.
4. **Anything else.** For the coboundary to vanish on (u, v, w, x), the values
   f(w) = z(v, u, w) on the new triangles must differ along every edge (w, x)
   of the link by what the old triangles say. f is carried along a spanning
   tree of each component of the link. Where another edge of the link
   contradicts it, a class ends: the youngest of those that contradict. An edge
   (w, x) need not be looked at if w and x are both joined to one point s on
   which others hang: all edges at s are looked at, and what does not fit at
   (w, x) is the sum of what does not fit at (w, s) and at (s, x). Every further
   component of the link ends the youngest class of dimension 1 that differs
   there, or, if none does, opens a class of dimension 2.

If only dimension 1 is wanted, an edge is passed over as soon as its link has a
point and no edge next to it has a label.

## The same cocycles as the column reduction

A class has many cocycles. In step 4 f can be shifted by a constant on every
component of the link. The engine takes f = 0 at the first triangle of the
component in the order of the filtration. This is the triangle that the column
reduction pairs with the edge or with a class, and with this choice the cocycle
of every open class is, at every edge, the reduced column as far as the
reduction has come. So the bars and the cocycles are the same bit for bit, not
only equivalent. If no cocycles are wanted, f is shifted to keep the labels
few, which does not change the bars.

## Edges of equal length

The order among equal lengths is that of Ripser, and it decides which class
ends. If every edge of one length is as in step 2 when it comes in, and gets the
value 0 in dimension 1, they are all passed over, however many they are. If not,
they are still taken star by star where their order makes no difference. For
that there have to be at most 32 of them, no triangle may hold two of them, and
one of these must be true:

- No tetrahedron holds two of them, and at one of them at most the link falls
  into several components or, if cocycles are wanted, a class of dimension 2
  ends. Such a class must not have a value next to another of them.
- No link falls into several components, and no class appears or ends.

Otherwise their triangles and tetrahedra are listed, sorted and taken one by one;
the triangles alone if every link is empty or as in step 2. For dimension 1 alone
it is enough that there are at most 32 of them and that no triangle holds two.

## Copies of a point

Points can lie on one another: as far from every point as the other, and at
distance zero. From dimension 1 on, if no cocycles are wanted, only the last
point of such a group in a dense matrix is taken
(`DenseDistanceMatrix::without_copies`). The bars stay the same, one by one and
in order, for every threshold from zero up. (Below zero no points are joined, and
nothing is left out.)

Let r send every point to the last one of its group. A simplex s and its image
r(s) have the same diameter, and r(s) comes no later than s: its index is not
lower, and of equal lengths the higher index is first. If two points of s fall on
one, r(s) counts as zero. So r takes the chains of every step of the filtration
to chains of the same step, cycles to cycles and boundaries to boundaries, with
last points only. If a simplex s of last points is the latest one in a chain c,
it is also the latest one in r(c). So the step at which s opens a class and the
step at which that class ends are the same with and without the copies. All other
bars have length zero: s and r(s) lie together in a simplex of the same diameter,
so both complexes have the same homology at every length. Bars are listed by the
simplex that opens them, and leaving points out does not change the order of the
others.

This does not hold for cocycles. They have values on the copies too, and which
one the column reduction gives depends on them. So with cocycles all points
stay. Copies are looked for only if more than n pairs are at distance zero: in a
fuzzy neighbour graph every point has one such neighbour, which is no copy. The
search ends after 2 n^2 comparisons. Then some copies may stay, and the bars are
the same again: those of the last points, by the same argument.

## When the columns are used

The input goes to the column reduction (`src/engine/reduction.rs`, with
`apparent.rs`, `sweep.rs` and `store.rs`) if

- a dimension above 2 is wanted (dimension 1 is then still done in one pass),
- the prime is above 127,
- there are fewer than 3 points, or dimension 1 alone is wanted for more than
  32,768 (with dimension 2 more than 30,495 are refused, README.md, "Limits"),
- a pair at distance infinity is in the filtration, because the threshold is
  infinite too,
- dimension 2 is wanted and equal lengths are the rule: on average an edge
  shares its length with more than 15 others (dimension 1 is then still done in
  one pass if possible),
- the triangles and tetrahedra to be listed for equal lengths become too many,
  or more than 2^25 different lists of values come up. Then the work done so far
  is lost; the worst case met in the tests was a small one, 0.5 s against 0.1 s
  for the columns alone.

The column reduction is that of Ripser: the coboundary matrix, longest simplex
first. The *pivot* of a column is the first simplex, in the order of the
filtration, of what the additions have left of its coboundary. Two kinds of
simplices get no column: the pivots of the dimension below (*clearing*) and, in
the last dimension, the birth sides of apparent pairs. An *apparent pair* is
here a simplex s and a cofacet t of the same diameter, where t is the first
cofacet of s and s the last facet of t. The reduction would pair the two without
any addition: s, the *birth side*, opens a class that t, the *death side*, ends
at once.

If dimension 2 is the last one, all lengths are finite and there are at most
23,168 points ([0006](adr/0006-apparent-pairs.md)), its columns are found edge by
edge, with one row of bits for every point that shows the points joined to it so
far (`triangles_by_longest_edge` in `assembly.rs`). A triangle is its longest
edge e = (u, v) and a point w that is joined to u and to v; the set L of these
points is one AND of two rows. If no other edge has the length of e, the cofacets
of (e, w) of that length are the (e, w, x) with x in L and joined to w. The one
of highest index has the largest such x, and its facets of that length are (e, w)
and (e, x). So (e, w) is the birth side of an apparent pair if and only if some
x > w lies in L and in the row of w, and is then never written down. If other
edges have the length of e, every triangle at e is tested by itself, and one with
several longest edges is taken at the one of lowest index.

After 16 additions a column of dimension 1 or 2 is finished by the *edge sweep*,
which keeps the column but not its coboundary and finds the next pivot by
walking the edges. Where many edges share a length, it finds the simplices of
that length from these edges or from the column, whichever looks like less work.
The sweep needs a dense matrix of at most 16,384 points, a finite threshold and
a prime up to 127; elsewhere the queue of the coboundary stays.

## What it costs

With n points, m edges and W = n / 64 words in a row of bits: for dimension 2
every edge costs at least W operations for its link, and more for the test
whether the link is connected, which mostly ends after a few points. For
dimension 1 alone the first point of the link ends the test.

The labels cost what the open classes make them cost. That is little where no
large cavity stays open. It is much where one does, because many triangles then
carry a value: 2,400 points take 0.16 s in a ball and 10.6 s on a sphere
(informal times). And it is much where thousands of classes are open at the same
time, as for random distances. Those are slower here than in ripser-forest. PCPH
computes modulo 2 only; compared with it they are faster here modulo 2 and
slower modulo 47.

One thread sweeps the edges. With the `parallel` feature, the final step can use
several threads to write out the cocycles of dimension 2.

## Where the ideas come from

The combination was written for this project. Its parts are known:

- One cocycle for every class alive, the youngest ends: de Silva and
  Vejdemo-Johansson, [Persistent cohomology and circular
  coordinates](https://arxiv.org/abs/0905.4887) (2009); de Silva, Morozov and
  Vejdemo-Johansson, [Dualities in persistent
  (co)homology](https://arxiv.org/abs/1107.5665) (2011).
- Equal lists of values stored once: Boissonnat, Dey and Maria, [The compressed
  annotation matrix](https://arxiv.org/abs/1304.6813) (2013); annotations: Dey, Fan
  and Wang, [Computing topological persistence for simplicial
  maps](https://arxiv.org/abs/1208.5018) (2014).
- What one edge can change is read off its link: known, see Adamaszek, [Splittings
  of independence complexes and the powers of
  cycles](https://arxiv.org/abs/1106.6250) (2012), and Pritam, [Homological trimming
  and regularity of filtrations via local obstruction
  modules](https://arxiv.org/abs/2609.28160) (2026).
- To skip or to write down the whole star of an edge (steps 2 and 3), and the
  search for the point a: [PCPH](https://github.com/Avraaaa/PCPH) by Arithro
  Choudhury (MIT). These two steps follow its source closely, and its
  `docs/math.md` proves them modulo 2. Before it
  [Perseus](https://github.com/viditnanda/Perseus) 6 by Vidit Nanda (MIT) already
  left out the star of an edge if one point is joined to all others, modulo any
  prime.
- Links that are cones change nothing: Boissonnat and Pritam, [Edge collapse and
  persistence of flag complexes](https://doi.org/10.4230/LIPIcs.SoCG.2020.19) (2020).
  Why nearly every link is one where the points fill a region of Euclidean space and
  the edge is much longer than the gaps between them: Bobrowski and Skraba,
  [Universality in random persistent homology and scale-invariant
  functionals](https://arxiv.org/abs/2406.05553) (2024). Triangles counted by the
  components of a link, and edges skipped by that geometry in dimension 1: Koyama,
  Mémoli, Robins and Turner, [Computation of degree-1 persistent homology on larger
  point-clouds using the reduced Vietoris-Rips
  filtration](https://arxiv.org/abs/2307.16333) (2023).
- A cocycle of dimension 2 kept as rows of bits and solved along a connected link:
  [holos](https://github.com/t0rsion/holos) by Tor Kringeland and contributors (MIT
  or Apache 2.0). Bits for the pairs next to which a column has entries: also
  [ripser-forest](https://github.com/Ripser/ripser-forest) by Ulrich Bauer (MIT). The
  column reduction without its coboundary (the edge sweep): holos had it before for
  dimension 1; ripser-forest, modulo 2, came out on the day it was written here.
- The column reduction: [Ripser](https://github.com/Ripser/ripser) by Ulrich Bauer
  (MIT). Finding apparent pairs before the reduction:
  [Ripser++](https://github.com/simonzhang00/ripser-plusplus) by Zhang, Xiao and Wang
  (2020), from which Ripser took it in version 1.2; giotto-ph has it too. The source
  of giotto-ph was not used.
