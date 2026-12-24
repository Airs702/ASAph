# 0001. Every route gives the bytes of the column reduction

Decided 2026-12-19, when the work on the speed of canns-lib began.

## Decision

Bars, cocycles and their order are those of the column reduction of canns-lib
0.12.0, byte for byte. This holds for every route, every prime and any number of
threads, and for every switch but one: `ASAPH_NO_AUTO_SPARSE` can change the
cocycles (README.md, "Switches"). A shortcut that gives another cocycle of the
same class is not enough.

There is one exception. Where 0.12.0 is wrong or fails, the engine is right
instead; [CHANGELOG.md](../../CHANGELOG.md) lists these cases.

## Why

- The analysis this engine was made for decodes positions from the cocycles of
  dimension 1. Another cocycle of the same class is as right, but the decoded
  numbers would no longer be those of earlier runs, and nobody could tell a
  harmless difference from an error.
- With equal bytes a test needs no tolerance and no judgement: any difference is
  a bug. So random inputs can be compared by the ten thousand, and the two
  routes check each other.

## What else was tried

- **The prototype of the pass** (2026-12-23) carried another cocycle of each
  class and gave bars only. For equal bytes the pass now puts f, the values on
  the new triangles ([METHOD.md](../METHOD.md), "One edge", step 4), to 0 at the
  first triangle of every component of a link. If no cocycles are wanted it is
  still free to choose, and shifts f so that the labels stay few.
- **Reduction by many threads without locks.** Which cocycle comes out then
  depends on which thread is first. The version canns-lib had gave no cocycles
  at all and was slow; see [0007](0007-left-out.md).

## Cost

What the equal bytes cost by themselves was not measured. They are paid for in
two places. Where many edges have one length, the simplices of that length may
have to be listed in Ripser's order. And with cocycles, where a class of
dimension 2 ends, the star of that edge is gone through tetrahedron by
tetrahedron.

Cocycles as a whole make a run 1.17 times as long in dimension 2, at most
2.6 times, and 1.05 times in dimension 1 (medians of 60 and 440 matrices,
formal, 2026-12-23). Points that lie on one another cost much more: with
cocycles none of them may be left out, and 1,200 points, only 373 of them
different, took 19 minutes instead of 2.5 s
([0012](0012-copies-and-switches.md)).

## Where

`Stars::in_order`, `Stars::settle` and `Walk::several` in `src/engine/stars.rs`;
`tests/test_routes.py`; [METHOD.md](../METHOD.md), "The same cocycles as the
column reduction".
