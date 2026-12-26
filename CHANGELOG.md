# Changelog

## 1.1.0, 2026-12-26

Compute several point clouds or distance matrices in one call. Results come
back in input order, with the same bars and cocycles as separate calls.

- Python adds `ripser_batch`. Set `workers` to limit how many matrices run at
  once and `per_matrix` to override options for individual inputs.
- The command line accepts multiple files. Use `--jobs N` to run up to N files
  at once. Each file's output starts with its name in a batch.
- Rust adds `batch`, `prepare_dense`, `prepare_sparse` and `run_prepared`.
  The existing single-matrix APIs and progress callback remain compatible.
- If workers cannot start or build their local thread pools, the calling
  thread takes the remaining work. This also handles limited thread quotas
  in forked Python processes.
- Dimension 0 skips the scan for groups of edges of equal length.

Batch processing prepares all inputs before computing the first result.
Split large inputs into smaller batches to limit peak memory use.

Thanks to [Sichao He](https://github.com/sichaohe) for
[PR #1](https://github.com/Airs702/ASAph/pull/1).

## 1.0.0, 2026-12-25

The first release: the persistent cohomology engine of canns-lib 0.12.0 as a
project of its own.
Where 0.12.0 is right, bars and cocycles are the same bit for bit.

New since 0.12.0:

- Dimensions 1 and 2 in one pass over the edges, with cocycles, modulo primes
  up to 127 (`one_pass.rs`, `stars.rs`).
- Many points of a dense matrix that lie on one another are taken once if no
  cocycles are wanted.
- In the column reduction: long columns are finished without a queue of all
  their cofacets (`sweep.rs`), columns that are paired at once are not stored
  (`apparent.rs`), and the queue is split by length.
- Reading, cleaning and sorting the lengths takes fewer walks over the memory.
  From 2,897 points on it is shared among threads if `RAYON_NUM_THREADS` asks for
  more than one. On Linux the engine asks for large pages. In dimension 1 the
  pass asks one byte a point whether it has a label. By Sichao He; docs/adr/0013
  to 0021.
- Coefficients modulo the primes from 191 to 251 no longer overflow; larger
  moduli are refused.
- Negative lengths and pairs with two lengths are refused; -0.0 and rounding
  errors of zero count as zero, and so does a threshold of -0.0.
- With more than 16 points (copies left out do not count) `maxdim` is at most 15.
  0.12.0 went on until it met a simplex of more than 16 points, and failed there.
- `thresh=-inf` leaves out every edge. 0.12.0 took it for no threshold if many
  pairs were at distance infinity.
- A square array given as points brings a warning, as in ripser.py: it may be a
  distance matrix without `distance_matrix=True`.
- A command line program.

Left out: the lock-free and sharded reductions, the GPU pass, the allocators
(README.md says how to have large pages without them), the switches for
ablations, and all that canns-lib does besides persistent cohomology.
docs/adr/0007 has the reasons.

Different for callers of the compiled module: it is `asaph._core`, its
functions are `ripser_square`, `ripser_condensed` and `ripser_sparse`, they
return the keys `dgms`, `cocycles` and `num_edges`, and the environment
variables begin with `ASAPH_`.
