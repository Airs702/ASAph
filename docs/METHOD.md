# How it works

## What is computed

Points, and a length for some or all pairs of them. The edges are added from
the shortest to the longest; a triangle or a tetrahedron is there as soon as
all its edges are. The engine reports when classes of cohomology in dimension
0, 1 and 2 appear and disappear, with coefficients modulo a prime, and on
request a cocycle for each class: a value on every edge (dimension 1) or
triangle (dimension 2) that represents it as long as it lives.

Ripser and most programs after it do this by columns: they walk the filtration
once for every class, building the coboundary of its column as they go. Here
the edges are walked once, and all classes that are alive are carried along
(`src/engine/stars.rs`, `src/engine/one_pass.rs`).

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
all the triangles and tetrahedra that come in with this edge.

1. **The link is empty.** The edge joins two components, or it opens a class
   in dimension 1.
2. **The link is connected and no triangle (u, w, x) or (v, w, x) next to it
   has a label.** Nothing happens in dimension 2: the new triangles get the
   value 0. In dimension 1 the edge gets the value that any one point of the
   link forces, z(u, v) = z(u, w) + z(w, v). This is the case for almost every
   edge, and it is found out with a few operations on words of bits.
3. **One point a of the link is joined to all others.** No class of dimension 2
   appears or disappears; the values are carried over from the triangles at a.
4. **Anything else.** For the coboundary to vanish on (u, v, w, x), the values
   f(w) = z(u, v, w) on the new triangles must differ along every edge (w, x)
   of the link by what the old triangles say. f is carried along a spanning
   tree of each component of the link. Where another edge of the link
   contradicts it, a class ends: the youngest of those that contradict. Every
   further component of the link ends the youngest class of dimension 1 that
   differs there, or, if none does, opens a class of dimension 2.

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
ends. The edges of one length are still taken one after the other if no
triangle or tetrahedron holds two of them and classes appear or disappear at
one of them at most, or if all links are connected and nothing ends. Otherwise
their triangles and tetrahedra are listed, sorted and taken one by one.

## When the columns are used

The input goes to the column reduction (`src/engine/reduction.rs`, with
`apparent.rs`, `sweep.rs` and `store.rs`) if

- a dimension above 2 is wanted (dimension 1 is then still done in one pass),
- the prime is above 127,
- there are fewer than 3 or more than 32,768 points,
- a pair at distance infinity is in the filtration, because the threshold is
  infinite too,
- dimension 2 is wanted and equal lengths are the rule: on average more than 16
  edges have the length of an edge,
- or the triangles and tetrahedra to be listed for equal lengths become too
  many. Then the work done so far is lost; in the worst case met in the tests
  the run took twice the time of the columns alone.

The column reduction is that of Ripser: the coboundary matrix, longest simplex
first, with clearing and with apparent pairs left out. After 16 additions a
column of dimension 1 or 2 is finished by the *edge sweep*, which keeps the
column but not its coboundary and finds the next pivot by walking the edges.
That needs a dense matrix of at most 16,384 points, a finite threshold and a
prime up to 127; elsewhere the queue of the coboundary stays.

## What it costs

With n points, m edges and W = n / 64 words in a row of bits: every edge costs
at least W operations for its link, and more for the test whether the link is
connected, which mostly ends after a few points. The labels cost what the open
classes make them cost: little on point clouds with a few long bars, much where
thousands of classes are open at the same time, as for random distances. Such
matrices are slower here than in ripser-forest.

The pass runs on one thread.

## Where the ideas come from

The combination was written for this project. Its parts are known:

- One cocycle for every class alive, the youngest ends: de Silva and
  Vejdemo-Johansson (2009), de Silva, Morozov and Vejdemo-Johansson (2011).
- Equal lists of values stored once: Boissonnat, Dey and Maria, *The compressed
  annotation matrix* (2013); annotations: Dey, Fan and Wang (2014).
- To skip or to write down the whole star of an edge (steps 2 and 3), and the
  search for the point a: PCPH by Arithro Choudhury (MIT). These two steps
  follow its source closely.
- Links that are cones change nothing: Boissonnat and Pritam (2020). Triangles
  counted by the components of a link: Koyama, Memoli, Robins and Turner
  (2023).
- A cocycle of dimension 2 kept as rows of bits and solved along a connected
  link: holos by Tor Kringeland and contributors (MIT or Apache 2.0). Bits for
  the pairs next to which a column has entries, and the column reduction
  without its coboundary: also ripser-forest by Ulrich Bauer (MIT).
- The column reduction: Ripser by Ulrich Bauer (MIT). Finding apparent pairs
  before the reduction: Ripser 1.2 and giotto-ph, whose source was not used.
