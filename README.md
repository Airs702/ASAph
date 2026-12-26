# ASAph

[![Checks](https://github.com/Airs702/ASAph/actions/workflows/ci.yml/badge.svg)](https://github.com/Airs702/ASAph/actions/workflows/ci.yml)

Persistent cohomology of Vietoris-Rips filtrations: bars and representative
cocycles from points or from a distance matrix, dense or sparse, modulo any
prime up to 251. Up to dimension 2 everything comes from one pass over the
edges; what that pass does not take goes through a column reduction. Both give
the same bars and cocycles, bit for bit. A bar says at which length a component,
a loop or a cavity appears and at which it ends.
[docs/METHOD.md](docs/METHOD.md) explains how it works.

ASAph began as the `ripser` module of
[canns-lib](https://github.com/sichaohe/canns-lib), the compiled code behind
[canns](https://github.com/sichaohe/canns), a Python library for continuous
attractor neural networks. Persistent cohomology is of use far beyond that library,
and the engine has become much faster than the module it began as. So we made it a
tool of its own, which needs nothing else of canns-lib. The pass over the edges was
written for ASAph, two of its steps after [PCPH](https://github.com/Avraaaa/PCPH);
the column reduction and the Python interface go back to canns-lib.
[NOTICE](NOTICE) names the authors and the other sources,
[CHANGELOG.md](CHANGELOG.md) what has changed.

The name stands for **A**iersi, **S**ichao, **A**ttractor-specific **P**ersistent
**H**omology. The tool was made for the study of attractors in neural activity,
but nothing in it is tied to them: any points and any distance matrix will do.

中文说明：[说明.md](说明.md)

## Install

```bash
pip install asaph
```

This brings a compiled package for Python 3.11 to 3.14: on macOS 11 or newer and on
Linux with glibc 2.28 or newer for 64-bit Intel, AMD and ARM processors, on Windows
for Intel and AMD. Elsewhere, as on Alpine Linux, pip compiles the source, which
needs Rust; see [Build](#build). Python 3.15 is not supported yet.

## What it can do

| | Supported | Fast, in one pass over the edges |
|---|---|---|
| Input | points, with any metric of scikit-learn or a function; distance matrices, dense or sparse | all of these |
| Dimensions | 0 to 15 | 1 and 2, together or 1 alone |
| Coefficients | modulo any prime up to 251 | primes up to 127 |
| Results | bars; a representative cocycle for every bar from dimension 1 on | both |
| Points | dimension 1 alone: up to 600,160, if memory and time allow; with dimension 2 up to 30,495, with dimension 3 up to 5,337, then fewer | 3 to 32,768, with dimension 2 up to 30,495 |
| Equal lengths | any number | few in dimension 2, more in dimension 1 |
| Threshold | any length; a pair that a sparse matrix does not list is never joined; for infinite distances see [Limits](#limits) | yes |
| Threads | as many as wanted to sort a large matrix and to look for the columns, up to eight to read a file, one to reduce the columns | one for the edge sweep, several possible for H2 cocycle output |
| Use from | Python, with the arguments of ripser.py; Rust; the command line, for bars | all three |

What the last column does not cover goes through the column reduction. The result
is as exact, but takes longer; see [Limits](#limits). Not there: a GPU, `n_perm`,
and other filtrations than Vietoris-Rips.

### Beside other programs

What other programs for Vietoris-Rips filtrations offer of this: ✅ yes, 🟡 in
part, ❌ no. The last two rows say how many times as long as ASAph each takes.

| | **ASAph** | PCPH | ripser-<br>forest | holos | RedZeD | ripser<br>.py | giotto<br>-ph | GUDHI |
|---|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| Cocycles of the bars | ✅ | ❌ | ❌ | 🟡<sup>1</sup> | ❌ | ✅ | ❌ | ❌ |
| Cycles of the bars | ❌ | 🟡<sup>1</sup> | ❌ | 🟡<sup>1</sup> | ❌ | ❌ | ❌ | 🟡<sup>2</sup> |
| Modulo a prime p > 2 | ✅<br>≤&nbsp;251 | ❌<br>only&nbsp;2 | ❌<br>only&nbsp;2 | ✅<br>≤&nbsp;32,749 | ❌<br>only&nbsp;2 | ✅<br>≤&nbsp;251 | ✅<br>≤&nbsp;127 | ✅<br>≤&nbsp;65,521 |
| Dimension 3 and up | ✅<br>≤&nbsp;15 | ✅ | ✅<br>≤&nbsp;6 | ✅ | ✅ | ✅ | ✅ | ✅ |
| Points, any metric | ✅ | 🟡<sup>3</sup> | 🟡<sup>3</sup> | ✅ | 🟡<sup>3</sup> | ✅ | ✅ | 🟡<sup>2</sup> |
| Sparse matrices | ✅ | ✅ | ✅ | ✅ | ❌ | ✅ | ✅ | ✅ |
| Time, dimension&nbsp;2 | **1** | 2.9 | 6.3 | ≈&nbsp;20 | 395 | 1,370 | 145 | 961 |
| Time, dimension&nbsp;1 | **1** | 1.2 | 1.3 | ≈&nbsp;4 | 4.4 | 37 | 44 | 31 |

<sup>1</sup> in dimension 1 only; <sup>2</sup> in C++, not in Python; <sup>3</sup> Euclidean only; other metrics through a matrix of distances.

Of these, PCPH and ripser-forest come nearest in time; they give bars modulo 2 and
no cocycles. ripser.py gives a cocycle for every bar and takes larger primes; in
dimension 2 it needs over a thousand times as long. ASAph was written to have
both. The prime matters for cocycles: modulo 2 a step forwards along a loop and a
step backwards are the same, so coordinates on the loop are taken from a cocycle
modulo a larger prime, such as 47.

What ASAph does not have: representative cycles, the simplices at which a bar
begins and ends, other filtrations, a reduction on several threads, an
approximation for many points, and like the seven beside it, a GPU. The general
library among them is GUDHI.

The versions are those of 25 December 2026. Perseus 6 appears in
[the history of the method](docs/METHOD.md#where-the-ideas-come-from). We tried it
informally and left it out of the table and the formal timing.
[docs/OTHER_PROGRAMS.md](docs/OTHER_PROGRAMS.md) says for every mark where it was
seen. It has more rows, on interfaces, packages, threads and other filtrations, has
Ripser and Ripser++ too (the second runs on a GPU), and names what these programs
do that no row asks for. The times are medians of the ratios on the matrices of
[the timing](#how-fast-it-is), giotto-ph with 16 threads, the others with one;
those of holos are informal.

## How fast it is

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/scaling-dark.svg">
  <img alt="Seconds against points for ASAph, PCPH and ripser-forest, up to dimension 2 and up to dimension 1" src="docs/scaling-light.svg">
</picture>

Medians over 57 matrices for dimension 2 and 436 for dimension 1, most of them
from neural recordings, up to 1,200 points each. ASAph, PCPH and ripser-forest were
timed on 2026-12-23, the others by the same rules between 2026-12-17 and 12-23,
ripser.py once for each matrix instead of three times. One thread where nothing else
is said.

| | Dimension 2, s | MB | Dimension 1, s | MB |
|---|---|---|---|---|
| *Programs, from start to exit* | | | | |
| **ASAph** | **0.048** | 11 | **0.024** | 10 |
| PCPH | 0.141 | 15 | 0.028 | 12 |
| ripser-forest | 0.325 | 72 | 0.031 | 18 |
| ripser-forest, 16 threads | 0.123 | 77 | 0.034 | 23 |
| *From Python, the call alone* | | | | |
| **ASAph** | **0.042** | 67 | **0.016** | 66 |
| **ASAph, with cocycles** | 0.050 | 69 | 0.016 | 67 |
| canns-lib of 12-22, 16 threads | 1.29 | 105 | 0.037 | – |
| giotto-ph, 16 threads | 6.19 | 359 | 0.601 | – |
| RedZeD, a program with its own clock | 16.8 | 135 | 0.068 | 13 |
| GUDHI | 41.0 | 290 | 0.438 | – |
| ripser.py 0.7.1 | 58.2 | 345 | 0.546 | – |

PCPH, ripser-forest and RedZeD compute modulo 2 and give no cocycles, though PCPH
can write a representative cycle for each bar of dimension 1. ASAph and the
others ran modulo 47. "canns-lib of 12-22" is the state of canns-lib on 22 December
2026, after 0.12.0; it has not been released. The megabytes from Python include
Python itself, about 45 MB; a dash means that the memory of a single matrix was not
measured.

In dimension 2 ASAph is the fastest of the engines measured on each of the 57
matrices. It is not the fastest everywhere. In dimension 1 the three newest
engines are close together, and with many points PCPH needs less time than ASAph:
11 to 16 % less on samples of 2,400 to 12,000 points from one recording. On
purely random distances ripser-forest is far ahead in both dimensions.
[benchmarks/README.md](benchmarks/README.md) has all tables, the losses and how
it was measured, `benchmarks/results.csv` every matrix.

## Why it is fast

Edges are added from the shortest to the longest. In the median of the
matrices for dimension 2, no components join, no loop or cavity opens and no loop
ends at 99.5 % of them, and the points joined to both ends of the edge show it.
ASAph asks this first, for the whole edge at once, by operations on rows of bits.
96 % of half a million edges are finished with it, at 51 ns each (an informal
time). The others are settled from the common neighbours too, for all open classes
together. So only a small part of the 100 million triangles and 13 billion
tetrahedra of such a matrix is ever looked at one by one.

PCPH had this shortcut before, and Perseus a narrower form of it. In dimension 2
ASAph is about three times faster than PCPH because each edge costs less, whether
it is passed over or not, and because reading and sorting take less.

[docs/WHY_FAST.md](docs/WHY_FAST.md) has the measurements,
[docs/METHOD.md](docs/METHOD.md) the method.

## Are the results right?

Nothing in this engine is approximate. It was compared with other programs, bar by
bar and, where the other gives them, cocycle by cocycle. With these there was no
difference; [benchmarks/README.md](benchmarks/README.md) says where giotto-ph, Ripser
and Ripser++ leave out bars:

| Compared with | Inputs |
|---|---|
| canns-lib 0.12.0, bars and cocycles bit for bit | 159 runs on matrices from recordings, simulations and synthetic examples |
| its own column reduction, bit for bit | 122,805 random inputs, 448 at the limits of the method, 44 real matrices in dimension 2 |
| a reduction written from the textbook | 163,015 small inputs |
| GUDHI | 1,393 inputs |
| PCPH and ripser-forest, modulo 2 | 539 comparisons on 525 matrices |

Most of these checks used the first build timed on 2026-12-23.
For PCPH and ripser-forest we compared all 539 cases bar by bar with an earlier
trial build and repeated 508 of them with the first build. The remaining 31
covered larger matrices and public datasets.

We checked each later change against the preceding build. The results agreed
byte for byte in each check.

- The renaming of the project: 13,780 random inputs with the switches below in 13
  settings, and 2,000 calls on 500 matrices, most of them those of the timing.
- The edge sweep no longer walks all edges of one length for every column, and it
  passes over edges that no term of the column touches. Compared with canns-lib
  0.12.0 too, on 11,880 random inputs, two thirds of them with many equal lengths,
  in 6 settings of the switches; and on the 500 matrices, by columns and by the
  normal way.
- Points that lie on one another are taken once if no cocycles are wanted. The
  bars were compared with canns-lib 0.12.0, and with those of a call with
  cocycles, on 19,217 random inputs, 8,731 of them with points left out.
  [docs/METHOD.md](docs/METHOD.md) has the proof.
- Reading, cleaning and sorting the lengths takes fewer walks over the memory,
  large matrices share it among threads if more than one is asked for, and the
  pass looks at one byte to see whether a point has a label. Compared with the
  build before it: the program on the 436 matrices of the timing in dimension 1
  and, in dimension 2, on its 57 and three that are not published, in 27 settings
  on matrices of 3,000 to 12,000 points and in 682 on small, strange and broken
  files and pipes; calls from Python on 30,147 random inputs and on the matrices of
  the timing, with cocycles; on 1 to 16 threads.

The sweep and the points left out leave the time of ordinary matrices as it was,
1.00 times in the median over the 500. The last change takes 7 to 12 % off in
dimension 1 and 4 to 6 % in dimension 2 on one thread, and with eight threads a
third to a half in dimension 1 at 12,000 points (informal: the medians of three
trials, the last one of this build, the builds in turns, other programs
running). `cargo test` and `pytest` pass.

On an Apple processor the tests pass too, on a machine of GitHub, for every push
that changes more than documents. The first run there found a fault that Intel
processors do not show: with a threshold of exactly -0.0 a sparse matrix gave wrong
bars (repaired on 2026-12-25, docs/adr/0009). The path that the engine takes on these
processors was also compared on the timing machine, on 47,397 random inputs and in
126 runs on 63 other matrices, without a difference. Not checked: how fast the engine
is there.

## Build

To compile it yourself, a 64-bit system, Rust 1.87 or newer, Python 3.11 to 3.14 and
[maturin](https://www.maturin.rs) are needed.

```bash
git clone https://github.com/Airs702/ASAph && cd ASAph
python3 -m venv .venv && source .venv/bin/activate   # maturin wants a virtual environment
pip install maturin
maturin develop --release          # the Python package, into that environment
cargo build --release              # the program target/release/asaph, which pip does not bring
```

## Python

```python
import numpy as np
from asaph import ripser

angles = np.random.default_rng(0).uniform(0, 2 * np.pi, 200)
points = np.c_[np.cos(angles), np.sin(angles)]

result = ripser(points, maxdim=2, coeff=47, do_cocycles=True)
result["dgms"][1]        # rows (birth, death) in dimension 1
result["cocycles"][1]    # one array per bar: vertices, then the coefficient
```

`ripser` takes the arguments of the function of that name in ripser.py and
returns a dictionary of the same form. What is different:

- `n_perm` is not implemented: it is ignored with a warning, and all points are taken.
- NaN and a pair with two lengths are refused, and so is a negative distance,
  unless it is a rounding error of zero or a sparse matrix is taken with
  `maxdim=0`. Lengths are float32, as there.
- Of a distance matrix only the entries above the diagonal are read, and of a
  sparse one the diagonal too: the births of the points.
- From dimension 2 on a cocycle lists the vertices of a simplex smallest first;
  ripser.py lists them largest first.
- `progress_bar=True` shows how far the run is, if tqdm is installed
  (`pip install "asaph[progress]"`).

`ripser_batch(Xs, ...)` gives what `ripser` gives for every matrix of a list, in
the order of the list. Every matrix is read, cleaned and sorted first, on all
the cores; the passes over the edges follow, one matrix on one thread each.
`workers` says how many matrices are computed at the same time, `per_matrix`
gives a matrix arguments of its own: `maxdim`, `thresh`, `coeff`, `do_cocycles`
or `verbose`.

For example, compute through dimension 2 on the full circle above and
dimension 1 on every other point. Both calls use the same prime.

```python
from asaph import ripser_batch

full, subsample = ripser_batch(
    [points, points[::2]], workers=2, coeff=47,
    per_matrix=[{"maxdim": 2}, {"maxdim": 1}],
)
```

All inputs are prepared before the first result is computed. If memory is
tight, split the list into smaller batches.

## Rust and the command line

`rips_dense` and `rips_sparse` are the two entry points of the library, `prepare_dense`,
`prepare_sparse` and `run_prepared` their two stages, and `batch` takes many matrices
through both; the head of [src/lib.rs](src/lib.rs) has an example. The crate is not on
crates.io: `cargo add asaph --git https://github.com/Airs702/ASAph`.

The program reads the lower triangle of a distance matrix, without its diagonal, as
little-endian float32, row by row: (1, 0), (2, 0), (2, 1), (3, 0) and so on. With the
diagonal in it, the file would be taken for a matrix with one more point. From a square
numpy array `d` it is written like this:

```python
d[np.tril_indices(len(d), -1)].astype("<f4").tofile("matrix.bin")
```

It prints one line per bar, with its dimension, birth and death. Cocycles come from
Python and Rust only.

```bash
target/release/asaph --dim 2 --modulus 47 matrix.bin
```

With several files, `asaph [options] FILE...`, the bars of a file follow a line `# FILE`.
The files are read and prepared on all the cores, and then computed one file on one
thread each; `--jobs N` computes N files at the same time.

## Versions

From 1.0.0 on, what `ripser`, `rips_dense` and `rips_sparse` take and return, and the
options and the standard output of the program, change in a way that breaks callers
only with a new first number. For the same distances, a change of a bar, of a cocycle
or of their order is a bug in any version. Not promised: the module `asaph._core`, the
switches below, and the oldest Python and Rust that work.

## Tests

```bash
cargo test                         # units, without Python
pip install '.[test]' && pytest    # against a textbook reduction and ripser.py
cargo clippy --all-targets --features python -- -D warnings
```

`tests/test_routes.py` runs every way through the engine and compares bytes. A
change that alters a bar or a cocycle, or their order, is a bug.

Every push that changes more than documents runs the tests on GitHub
(`.github/workflows/ci.yml`): on Linux with Python 3.11 and 3.14, on an ARM processor,
on macOS (Apple processor) and on Windows; `cargo test` with the oldest Rust too, and
the lint once, on Linux.

A release is made by `.github/workflows/release.yml`. Set the version in
`Cargo.toml`, `Cargo.lock` (`cargo check` does it), `CHANGELOG.md` and
`CITATION.cff`, in the last two with the date, and push the tag `v` with that
version: wheels for Linux, macOS and Windows are built and tested and put into the
draft of a release, which a person publishes. If the variable `PUBLISH_TO_PYPI` of the
repository is `yes`, the same files go to PyPI after the draft is made and a
maintainer has approved it on GitHub. A file on PyPI cannot be replaced: a mistake
needs a new version.

## Switches

Environment variables for tests and measurements, read at every call. None of
them changes a bar. `ASAPH_NO_AUTO_SPARSE` can change `num_edges` and the
cocycles, the others change neither.

| Variable | Effect |
|---|---|
| `ASAPH_STATS=1` | say on stderr which way was taken, with counts |
| `ASAPH_ONE_PASS_H1=0` | everything by columns |
| `ASAPH_ONE_PASS_H2=0` | dimension 2 by columns |
| `ASAPH_ONE_PASS_H2=1` | dimension 2 in one pass also with many equal lengths |
| `ASAPH_STARS_SLOW=1` | list every star that is not passed over |
| `ASAPH_NO_AUTO_SPARSE=1` | keep pairs at distance infinity in the matrix |
| `ASAPH_APPLIES_SEQ=1` | the groups of equal length are looked at on one thread |
| `ASAPH_SCATTER_PLAIN=1` | the edges are scattered one by one, with ordinary stores |

For the column reduction: `ASAPH_SWEEP_AT` (16), `ASAPH_BUCKET_QUEUE`
(1), `ASAPH_BUCKET_AT` (262144), `ASAPH_BUCKETS` (8192),
`ASAPH_DIAMETER_TABLE` (1), `ASAPH_FILTER_APPARENT` (1),
`ASAPH_EDGE_FILTER` (1), `ASAPH_COFACET_EARLY_EXIT` and
`ASAPH_APPARENT` (both decided from the input), `ASAPH_APPARENT_CHUNK`
(65536), `ASAPH_APPARENT_PAR` (1), `ASAPH_ROW_READS` (1) and
`ASAPH_BLOCK_SCAN` (1, read once per process).

One thread sweeps the edges. At the end, the engine can use several threads to
write out the cocycles of dimension 2. It can also use them to sort the edges of a
sparse matrix and to find columns. One thread reduces the columns. Set
`RAYON_NUM_THREADS` to limit the pool, which defaults to the number of logical
processors.

For a dense matrix, parallel preparation requires at least 2,897 points and an
explicit setting of `RAYON_NUM_THREADS` greater than one. All those threads count
and sort the edges, and up to eight read the file. One thread copies a matrix
from Python. The result is the same either way. A batch takes no notice of
`RAYON_NUM_THREADS`: it prepares on all the cores and computes every matrix on one
thread.

On Linux with glibc 2.35 or newer, `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`, set
before the program or Python starts, puts large arrays on large pages. In one
informal look that took 4 to 16 % off the time, most on large inputs. For its edges and
its rows of bits the engine asks for large pages itself, and so does the program for the
lengths that it reads, where the system gives them to those who ask.

## Limits

- Above dimension 2, above the prime 127 and, for dimension 1 alone, beyond
  32,768 points the column reduction does the work, and it is much slower.
- A simplex is numbered with 55 bits, so the highest dimension limits the points:
  600,160 for dimension 1 alone, 30,495 with dimension 2, 5,337 with dimension 3,
  1,723 with dimension 4, and so on down to 75 with dimension 15. More are refused
  (`Binomial coefficient overflow`).
- Infinite distances in a full matrix: from Python such pairs are left out if they are
  5 % of all or more. If there are fewer, and always from Rust and the command line,
  they come in as the last edges when every point has one and no threshold is given.
  The bars are the same, but then everything goes by columns, which is much slower. A
  finite threshold, such as the longest finite distance, avoids it (`thresh`,
  `--threshold`).
- If many edges have the same length, as with rounded or integer distances,
  dimension 2 goes by columns too. Dimension 1 does if more than 2^25 / n edges
  share one length: among 4,000 points about 130 in one spot are enough, if
  cocycles are wanted.
- Many points in one spot make that worse. If more than n pairs of a dense matrix
  are at distance zero and no cocycles are wanted, such points are taken once,
  which changes no bar. With cocycles, or in a sparse matrix, all of them are
  taken, and dimension 2 can need very long and much memory: 1,200 points, 373 of
  them different, took 19 minutes and 15 GB, and 2.5 s without cocycles (informal
  times, one thread, other jobs on the machine). Where the cocycles of dimension 1
  are enough, two calls do: `maxdim=2` without cocycles and `maxdim=1` with them.
- The edge sweep can lose against plain columns. Inputs built for that took up to
  12 times as long as with the sweep off (`ASAPH_SWEEP_AT=1000000000`); among
  about 320 ordinary ones the worst took 1.7 times as long (informal times).
- Purely random distance matrices are slow: thousands of classes are open at
  the same time.
- Many points around one large cavity are slow too: 2,400 points on a sphere take
  10.6 s, as many in a ball 0.16 s (informal times).
- A batch holds every matrix that is prepared, with its edges sorted, until its
  pass over the edges is done: two to three times the size of the matrix for
  each. Eight matrices of 12,000 points took 5.8 GB.
- The highest prime is 251. With more than 16 points (copies left out do not
  count) the highest dimension is 15, and with more than 75 it is lower, because of
  the 55 bits.

## Where things are

| Path | What |
|---|---|
| `src/engine/stars.rs`, `one_pass.rs` | the pass over the edges |
| `src/engine/reduction.rs`, `assembly.rs`, `apparent.rs`, `sweep.rs`, `store.rs` | the column reduction |
| `src/engine/algorithm.rs` | dimension 0 and the choice between the two |
| `src/matrix`, `src/types`, `src/utils` | matrices and cofacets; words of the engine; arithmetic |
| `src/python.rs`, `python/asaph` | the Python package |
| `src/main.rs` | the program |
| `docs/METHOD.md`, `docs/WHY_FAST.md` | how it works; what makes it fast, measured |
| `docs/OTHER_PROGRAMS.md` | what other programs offer, and where that was seen |
| `docs/adr` | why it is built this way: one record for each decision |
| `benchmarks` | timings and the scripts that made them |
| `.github/workflows` | the checks of every push that changes more than documents, and the wheels for a release |

## Licence

Apache 2.0. [NOTICE](NOTICE) lists the programs this one derives from or
follows, and `licenses/` their licences. [CITATION.cff](CITATION.cff) says how to
cite it.
