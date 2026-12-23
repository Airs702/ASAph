# edgewise

Persistent cohomology of Vietoris-Rips filtrations: bars and representative
cocycles from points or from a distance matrix, dense or sparse, modulo any
prime up to 251. Up to dimension 2 everything comes from one pass over the
edges; what that pass does not take goes through a column reduction. Both give
the same bars and cocycles, bit for bit. [docs/METHOD.md](docs/METHOD.md)
explains how.

The engine was taken out of canns-lib and developed further. The name is a
working name, and nothing has been published.

## Build

Rust and [maturin](https://www.maturin.rs) are needed.

```bash
pip install maturin
maturin develop --release          # the Python package, into the active environment
cargo build --release              # the program target/release/edgewise
```

## Python

```python
import numpy as np
from edgewise import ripser

angles = np.random.default_rng(0).uniform(0, 2 * np.pi, 200)
points = np.c_[np.cos(angles), np.sin(angles)]

result = ripser(points, maxdim=2, coeff=47, do_cocycles=True)
result["dgms"][1]        # rows (birth, death) in dimension 1
result["cocycles"][1]    # one array per bar: vertices, then the coefficient
```

`ripser` takes the arguments of the function of that name in ripser.py and
returns a dictionary of the same form. What is different:

- `n_perm` is not implemented.
- Lengths are compared as float32. NaN and a pair with two lengths are refused,
  and so is a negative distance, unless it is a rounding error of zero or a
  sparse matrix is taken with `maxdim=0`.
- Of a distance matrix only the entries above the diagonal are read, and of a
  sparse one the diagonal too: the births of the points.
- From dimension 2 on a cocycle lists the vertices of a simplex smallest first;
  ripser.py lists them largest first.
- A progress bar can report how far the run is.

## Rust and the command line

`rips_dense` and `rips_sparse` are the two entry points of the library; the
documentation of the crate has an example. The program reads the lower triangle
of a distance matrix as little-endian float32 and prints one line per bar:

```bash
edgewise --dim 2 --modulus 47 matrix.bin
```

## Tests

```bash
cargo test                         # units, without Python
pip install '.[test]' && pytest    # against a textbook reduction and ripser.py
cargo clippy --all-targets --features python -- -D warnings
```

`tests/test_routes.py` runs every way through the engine and compares bytes. A
change that alters a bar or a cocycle, or their order, is a bug.

## Switches

Environment variables for tests and measurements, read at every call. None of
them changes a bar. `EDGEWISE_NO_AUTO_SPARSE` can change `num_edges` and the
cocycles, the others change neither.

| Variable | Effect |
|---|---|
| `EDGEWISE_STATS=1` | say on stderr which way was taken, with counts |
| `EDGEWISE_ONE_PASS_H1=0` | everything by columns |
| `EDGEWISE_ONE_PASS_H2=0` | dimension 2 by columns |
| `EDGEWISE_ONE_PASS_H2=1` | dimension 2 in one pass also with many equal lengths |
| `EDGEWISE_STARS_SLOW=1` | list every star that is not passed over |
| `EDGEWISE_NO_AUTO_SPARSE=1` | keep pairs at distance infinity in the matrix |

For the column reduction: `EDGEWISE_SWEEP_AT` (16), `EDGEWISE_BUCKET_QUEUE`
(1), `EDGEWISE_BUCKET_AT` (262144), `EDGEWISE_BUCKETS` (8192),
`EDGEWISE_DIAMETER_TABLE` (1), `EDGEWISE_FILTER_APPARENT` (1),
`EDGEWISE_EDGE_FILTER` (1), `EDGEWISE_COFACET_EARLY_EXIT` and
`EDGEWISE_APPARENT` (both decided from the input), `EDGEWISE_APPARENT_CHUNK`
(65536), `EDGEWISE_APPARENT_PAR` (1), `EDGEWISE_ROW_READS` (1) and
`EDGEWISE_BLOCK_SCAN` (1, read once per process).

The pass over the edges is one thread. The column reduction uses as many as
`RAYON_NUM_THREADS` allows.

On Linux with glibc 2.35 or newer, `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`, set
before the program or Python starts, puts large arrays on large pages. In one
informal look that took 4 to 16 % off the time, most on large inputs.

## Limits

- Above dimension 2, above the prime 127 and beyond 32,768 points the column
  reduction does the work, and it is much slower.
- If many edges have the same length, as with rounded or integer distances,
  dimension 2 goes by columns too, and with very many of them dimension 1.
- Purely random distance matrices are slow: thousands of classes are open at
  the same time.
- The highest prime is 251. With more than 16 points the highest dimension is
  15.

## Where things are

| Path | What |
|---|---|
| `src/engine/stars.rs`, `one_pass.rs` | the pass over the edges |
| `src/engine/reduction.rs`, `assembly.rs`, `apparent.rs`, `sweep.rs`, `store.rs` | the column reduction |
| `src/engine/algorithm.rs` | dimension 0 and the choice between the two |
| `src/matrix`, `src/types`, `src/utils` | matrices and cofacets; words of the engine; arithmetic |
| `src/python.rs`, `python/edgewise` | the Python package |
| `src/main.rs` | the program |
| `benchmarks` | timings and the scripts that made them |

## Licence

Apache 2.0. [NOTICE](NOTICE) lists the programs this one derives from or
follows, and `licenses/` their licences.
