# 0012. Copies of a point are left out for bars; switches are for tests

Decided 2026-12-24 (copies) and 2026-12-23 (switches).

## Copies of a point

Points that lie on one another add no bar. If only bars are wanted, only the
last of each group in a full matrix is taken (`without_copies`); a sparse matrix
keeps its copies. The proof is in [METHOD.md](../METHOD.md), "Copies of a
point".

- **Why**: samples in which no neuron was active are such points. Then many
  edges have one length, and the input goes to the columns (0002). One such
  matrix with 1,200 points, 207 of them different, had stopped a long run:
  dimension 1 alone took about 26 minutes. With cocycles it takes 1.3 s since
  the changes of 2026-12-24 (0004); for the bars alone, without the copies,
  0.06 s.
- **Only without cocycles.** The values of a cocycle on the copies depend on the
  copies, and the result has to stay the same byte for byte (0001). So a call
  with cocycles up to dimension 2 can still be very slow on such a matrix: 19
  minutes and 15 GB for 1,200 points, only 373 of them different, against 2.5 s
  for the bars. The way round is two calls, one for bars up to dimension 2 and
  one with cocycles for dimension 1.
- The search for copies begins only if there are more pairs at distance 0 than
  points, and takes 2 n² comparisons at most. A graph of neighbours often has
  about n pairs at distance 0 that are no copies.
- It has no switch. A call with cocycles goes without it, and the tests use
  that.

## Switches

The variables `ASAPH_...` are for tests and measurements, not for users. They
let two ways to the same answer be compared in one build and in one batch. That
matters on a machine that others use too: when canns-lib was measured, the load
moved the times by 14 % from one batch to the next. They are read at every call;
only `ASAPH_BLOCK_SCAN` is read once for each process.

- None of them changes a bar. `ASAPH_NO_AUTO_SPARSE` can change the cocycles and
  `num_edges`, the others change neither.
- A value that is not understood keeps the default, so a typing error does not
  silently switch something off. Only `ASAPH_STATS` is on with any value, 0 too.
- A new one needs a reason, a line in README.md and a case in
  `tests/test_routes.py`. Shortcuts without a switch are measured with copies of
  the source in which one is left out, `benchmarks/why/variants.py`.

## Kept without a reason we know

Ripser's `ratio`, by which short bars can be left out, is still a parameter
inside the engine. Every caller passes 1.0, so it does nothing. It could be
offered to users or removed.

## Where

`without_copies` in `src/matrix/dense.rs`; `rips_dense` in
`src/engine/algorithm.rs`; `src/switches.rs`.
