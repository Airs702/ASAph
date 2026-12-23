# Changelog

## 0.1.0, not released

The persistent cohomology engine of canns-lib 0.12.0 as a project of its own.
Where 0.12.0 is right, bars and cocycles are the same bit for bit.

New since 0.12.0:

- Dimensions 1 and 2 in one pass over the edges, with cocycles, modulo primes
  up to 127 (`one_pass.rs`, `stars.rs`).
- In the column reduction: long columns are finished without a queue of their
  cofacets (`sweep.rs`), columns that are paired at once are not stored
  (`apparent.rs`), and the queue is split by length.
- Coefficients modulo the primes from 191 to 251 no longer overflow; larger
  moduli are refused.
- Negative lengths and pairs with two lengths are refused; -0.0 and rounding
  errors of zero count as zero.
- With more than 16 points `maxdim` is at most 15. 0.12.0 went on until it met a
  simplex of more than 16 points, and failed there.
- `thresh=-inf` leaves out every edge. 0.12.0 took it for no threshold if many
  pairs were at distance infinity.
- A command line program.

Left out: the lock-free and sharded reductions, the GPU pass, the allocators
(README.md says how to have large pages without them), the switches for
ablations, and all that canns-lib does besides persistent cohomology.

Different for callers of the compiled module: it is `edgewise._core`, its
functions are `ripser_square`, `ripser_condensed` and `ripser_sparse`, they
return the keys `dgms`, `cocycles` and `num_edges`, and the environment
variables begin with `EDGEWISE_`.
