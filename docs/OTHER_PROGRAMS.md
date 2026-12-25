# Other programs

What the comparison in the [README](../README.md#beside-other-programs) rests on,
mark by mark. ✅ yes, 🟡 in part, ❌ the program does not offer it, which does not
mean that its method could not.

Every program was looked up in its newest version of 25 December 2026. Its source
and its documentation were read, and where nothing else is said it was run on
small inputs: a noisy circle, a sphere, the corners of cross-polytopes, a square
without its diagonals. Two AI assistants did this one after the other, the second
with the task to refute the first. If a mark is wrong or out of date, please say
so.

We tried [Perseus](https://github.com/viditnanda/Perseus) 6.1 informally.
[The method](METHOD.md#where-the-ideas-come-from) describes its shortcut. It falls
outside this feature comparison and the formal timing.

The front page shows eight of the ten programs, the first six rows and the times.
Each row covers one feature.

- *cocycles*, *cycles*: one for every bar, handed to the user. ASAph gives
  cocycles from dimension 1 on.
- *coefficients*: the largest prime that worked.
- *points*: coordinates, and in which metric. Every program here takes a matrix
  of distances too, so any metric can be used with each of them.
- *births*: a value for the point itself. It matters for bars of dimension 0; in
  higher dimensions a matrix in which every edge is raised to the later birth of
  its ends gives the right bars in any of these programs. ASAph reads births from
  the diagonal of a sparse matrix.
- *threads*: several for one matrix, to find and to reduce the columns. ASAph has
  threads that read, sort and look for columns; one reduces them, and one does the
  pass over the edges. Several can write out the cocycles of dimension 2 at the end.
  🟡 also for several matrices side by side.
- *other filtrations*: an option or a function for another filtration than that of
  plain distances. The flag complex of any weighted graph can be given to each of
  these programs as a matrix, so it does not count here.

The time under the name of a program is the median of the ratios to ASAph over 57
matrices in dimension 2 and 436 in dimension 1, of at most 1,200 points.
[benchmarks/README.md](../benchmarks/README.md) says how it was measured, and where
ASAph is not the fastest. giotto-ph ran with 16 threads, Ripser++ on a GPU, the
others on one thread; PCPH, ripser-forest, RedZeD and Ripser++ modulo 2, the others
modulo 47. Edge collapse, which giotto-ph and GUDHI offer, was off, because on such
matrices it made both slower (informal). The numbers of holos are informal too: 42
matrices in dimension 2 and 40 in dimension 1, one thread, reading text included.

## PCPH

[Avraaaa/PCPH](https://github.com/Avraaaa/PCPH), 0.1.0, commit 3105d50 of 2026-12-22, MIT.
Time: 2.9 times as long as ASAph in dimension 2, 1.2 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | Bars only. `--cocycles` is refused, and the library returns dimension, birth and death (`include/pcph/pcph.hpp`). |
| cycles | 🟡 dimension 1 | `--cycles` writes the edges of a cycle for every bar of dimension 1 longer than 1e-6. None in dimension 2, none from the library (`src/engine.hpp:9829`). |
| coefficients | ❌ only 2 | README, section Scope; columns are added by symmetric difference. |
| dimension 3 and higher | ✅ | `--maxdim N`, as long as the number of a simplex fits into 64 bits. Tried up to dimension 13. |
| points | 🟡 Euclidean | README, section Scope. Other metrics through a distance matrix or a list of edges. |
| sparse matrices | ✅ | `--format edges`, `fromEdges`. A square without its diagonals gives a loop that never ends. |
| births | ✅ as weights | `--weights FILE`, for points and full matrices, from the command line (`src/engine.hpp:2008`). A point of weight w is born at 2w, an edge at the largest of d + w(u) + w(v), 2w(u) and 2w(v). |
| Python | ❌ | No bindings in the repository. |
| command line | ✅ | `ph_cli FILE` reads points, a distance matrix or edges. |
| PyPI | ❌ | No package of this name on PyPI; the release on GitHub is the source. |
| library | ✅ C++ | `pcph/pcph.hpp`, C++20, bars only. Its author calls the interface experimental. |
| threads | ❌ by design | README, section Scope. No thread was seen in a run. |
| GPU | ❌ | Nothing for a GPU in the sources or the build. |
| other filtrations | 🟡 weighted Rips | `--weights`. README, section Scope, rules out alpha, Čech, cubical and witness complexes. |

Not in the table: For bars of dimension 1 of many points it can work within a memory target, `--memory`. Lengths of points in double precision.

## ripser-forest

[Ripser/ripser-forest](https://github.com/Ripser/ripser-forest), commit 21833d1 of 2026-12-22, MIT; three programs.
Time: 6.3 times as long as ASAph in dimension 2, 1.3 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | Bars only, in all three programs. No option and no build switch prints a column. |
| cycles | ❌ | The same. |
| coefficients | ❌ only 2 | README, first sentence, and the head of the three sources. |
| dimension 3 and higher | ✅ to 6 | `--dim K`; the limit is `MAXV = 8` in the sources. Tried up to dimension 6. |
| points | 🟡 Euclidean | `ripser-forest-sparse --format point-cloud`. The other two programs read distance matrices. |
| sparse matrices | ✅ | `ripser-forest-sparse --format sparse`, on one thread. |
| births | ❌ | A line `i i length` is skipped (`ripser-forest-sparse.cpp:3616`). |
| Python | ❌ | No bindings. The programs read a matrix from standard input. |
| command line | ✅ | Three programs that print bars like Ripser. |
| PyPI | ❌ | No package on PyPI, no release. |
| library | ❌ | Three programs, each with its own `main`; no header. |
| threads | ✅ | `ripser-forest-parallel --threads N`, up to 256, for full distance matrices. It searches and reduces the columns on all of them. |
| GPU | ❌ | Nothing for a GPU in the sources or the Makefile. |
| other filtrations | ❌ | README, first sentence. |

## holos

[t0rsion/holos](https://github.com/t0rsion/holos), 0.10.0 of 2026-12-16, MIT or Apache 2.0.
Time: about 20 times as long as ASAph in dimension 2, about 4 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | 🟡 dimension 1 | `--representatives FILE`; in Python `rips_points_classes` and its siblings, or `do_cocycles=True` in `ripser()`, which then takes `maxdim` at most 1. In dimension 2 not for the bars: `holos cohomology --at T --homology-dim 2` lists a basis at one length. |
| cycles | 🟡 dimension 1 | `--cycles FILE`, `rips_cycles`, `do_cycles=True`. |
| coefficients | ✅ primes to 32,749 | `--modulus`, `coeff`. Tried with 2, 3, 47 and 32,749. |
| dimension 3 and higher | ✅ | `--dim D`, no fixed limit. Tried up to dimension 6. |
| points | ✅ | `ripser()` in Python takes the metrics of SciPy or a function; the program and the crate are Euclidean. |
| sparse matrices | ✅ | `--format sparse`, `rips_sparse`, a sparse matrix of SciPy in Python. |
| births | 🟡 if listed | Not for distances: the diagonal must be zero. Complexes listed simplex by simplex (`holos explicit`) give every vertex its own value. |
| Python | ✅ | `holos_tda.ripser` has the arguments of ripser.py, and more functions stand beside it. Read, not run. |
| command line | ✅ | `holos FILE --dim 2` reads points, lower distance matrices or sparse ones. |
| PyPI | ✅ | `holos-tda` 0.10.0, for Linux, macOS and Windows; the crate has the same name. |
| library | ✅ Rust | Crate `holos-tda` on crates.io. |
| threads | ✅ | `--threads N`, `n_jobs`. With cocycles or cycles dimension 1 is reduced on one. |
| GPU | ❌ | README, line 74. |
| other filtrations | ✅ | Any filtration listed simplex by simplex, and degree-Rips in dimension 1. No alpha, Čech or cubical complexes. |

Not in the table: Circular coordinates, files with a proof of the result that a second program checks, gradients for PyTorch, degree-Rips with two parameters.

## RedZeD

[nkershaw01/RedZeD](https://github.com/nkershaw01/RedZeD), 0.1.1 of 2026-08-29, MIT.
Time: 395 times as long as ASAph in dimension 2, 4.4 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | Bars, and with `--simplex-pairs` the two simplices at which each begins and ends. |
| cycles | ❌ | The same. |
| coefficients | ❌ only 2 | No option; columns are sets of simplices, added by symmetric difference (`redzed.cpp:160`). |
| dimension 3 and higher | ✅ | No fixed limit. Tried in dimension 3. |
| points | 🟡 Euclidean | Only a helper in the Python package, `pairwise_distances`. The program reads distance matrices. |
| sparse matrices | ❌ | README, section Input: a full matrix, square or its lower triangle. Very large entries and `--threshold` give the same bars. |
| births | ❌ | The diagonal is not read; all bars of dimension 0 begin at 0. |
| Python | ✅ | `redzed_tda.rips(distances, maxdim, threshold, simplex_pairs)`. Read, not run. |
| command line | ✅ | `redzed matrix.bin DIM --barcode`. |
| PyPI | ✅ | `redzed-tda` 0.1.1, for Linux, macOS and Windows. The package `redzed` is another program. |
| library | ✅ C++, Julia | `redzed.cpp` with `REDZED_NO_MAIN` can be included; `redzed.jl` is a second version in Julia. |
| threads | ❌ | No thread code in the sources. |
| GPU | ❌ | Nothing for a GPU in the sources. |
| other filtrations | ❌ | It takes a distance matrix and nothing else. A second repository of its author, in Julia, is for discrete homology. |

Not in the table: A complete second version in Julia.

## ripser.py

[scikit-tda/ripser.py](https://github.com/scikit-tda/ripser.py), 0.7.1 of 2026-12-17, MIT.
Time: 1,370 times as long as ASAph in dimension 2, 37 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ✅ | `do_cocycles=True`, for every bar from dimension 1 on. |
| cycles | ❌ | The result has cocycles only. |
| coefficients | ✅ primes to 251 | `coeff`. |
| dimension 3 and higher | ✅ | `maxdim`, no fixed limit. Tried up to dimension 5. |
| points | ✅ | `metric`: any name of scikit-learn, or a function. |
| sparse matrices | ✅ | A sparse matrix of SciPy with `distance_matrix=True`. |
| births | ✅ | The diagonal of the matrix, dense or sparse. |
| Python | ✅ | The arguments and the result that ASAph and holos follow. |
| command line | ❌ | `UPSTREAM.md`: the command line of Ripser was left out. |
| PyPI | ✅ | `ripser` 0.7.1, for Linux, macOS and Windows. |
| library | ✅ C++ | `ripser.h` for C and `rips_dm`, `rips_dm_sparse` for C++, from the source on GitHub. The packages on PyPI have no header. |
| threads | ❌ | One call takes one thread. |
| GPU | ❌ | Its README points to Ripser++. |
| other filtrations | 🟡 images, dimension 0 | `lower_star_img`. |

Not in the table: A subsample of the points with a bound on the error, `n_perm`; a class for scikit-learn; plots through persim.

## Ripser

[Ripser/ripser](https://github.com/Ripser/ripser), `master`, commit 01add51 of 2023-06-19, MIT.
Time: 1,398 times as long as ASAph in dimension 2, 38 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | 🟡 in a branch | Not in `master`. The branch `representative-cocycles` (2019) prints one with every bar, in every dimension. Read, not run. |
| cycles | 🟡 in a branch | Not in `master`. The branches `representative-cycles` (2020) and `tight-representative-cycles` (2021) print them, but not for bars of dimension 1 and up that never end. Read, not run. |
| coefficients | ✅ primes to 251 | `--modulus`, in a second build, `make ripser-coeff`. |
| dimension 3 and higher | ✅ | `--dim`, no fixed limit. Tried up to dimension 5. |
| points | 🟡 Euclidean | `--format point-cloud`. |
| sparse matrices | ✅ | `--format sparse`. |
| births | ❌ | The diagonal is passed over (`ripser.cpp:1039`). |
| Python | ❌ | No Python in the repository. |
| command line | ✅ | Seven formats, from a file or standard input. |
| PyPI | ❌ | The package `ripser` is ripser.py. |
| library | 🟡 by including it | No header. Its author advises to remove `main` and include the source (issue 39). |
| threads | ❌ | A version with threads is an open pull request, number 31. |
| GPU | ❌ | Ripser++ is the version for a GPU. |
| other filtrations | 🟡 in a branch | Not in `master`. The branch `filtration` (2021) has a program for any filtration listed simplex by simplex. Read, not run. |

Not in the table: It runs in the browser at live.ripser.org. ripser.py, giotto-ph and Ripser++ derive from it, and the column reduction of ASAph too.

## giotto-ph

[giotto-ai/giotto-ph](https://github.com/giotto-ai/giotto-ph), 0.2.4 of 2024-05-30, AGPL 3.
Time: 145 times as long as ASAph in dimension 2, 44 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | `do_cocycles` and the like are refused. Pull request 23, open since 2021, would add them. |
| cycles | ❌ | `return_generators=True` gives the edges at which a bar begins and ends. |
| coefficients | ✅ primes to 127 | `coeff`. The bars of GUDHI for each of the 31 primes up to 127, on five inputs. Larger primes up to 251 are accepted; we could not confirm the bars there. |
| dimension 3 and higher | ✅ | `maxdim`, no fixed limit. Tried up to dimension 10. |
| points | ✅ | `metric`: any name of scikit-learn, which has nearly all of SciPy, or a function. |
| sparse matrices | ✅ | A sparse matrix of SciPy with `metric="precomputed"`. |
| births | ✅ | The diagonal of the matrix, dense or sparse, or `weights`. |
| Python | ✅ | `ripser_parallel`, much like ripser.py. |
| command line | ❌ | No program and no entry point. |
| PyPI | ✅ to Python 3.12 | `giotto-ph` 0.2.4, for Python 3.8 to 3.12; no source package. |
| library | 🟡 undocumented | The core is a C++ header, `ripser.h`, with four more beside it; it needs the library Junction. A small program of ours could call it. The package does not contain it. |
| threads | ✅ | `n_threads`, for the columns from dimension 1 on. |
| GPU | ❌ | README: a version for the processor. |
| other filtrations | 🟡 weighted Rips | `weights`, with the distance to a measure among them. |

Not in the table: Edge collapse before the reduction, `collapse_edges=True`; negative lengths.

## Ripser++

[simonzhang00/ripser-plusplus](https://github.com/simonzhang00/ripser-plusplus), `master`, commit 30243c0 of 2023-03-16, MIT, with files under Apache 2.0, BSD and LGPL 3.
Time: 265 times as long as ASAph in dimension 2, 32 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | Births and deaths only; no option for more (`ripser++.cu:159`). Read, not run, like all of this column. |
| cycles | ❌ | The same. |
| coefficients | ❌ only 2 | No option and no build switch. |
| dimension 3 and higher | ✅ | `--dim`; its README has runs in dimension 3. |
| points | 🟡 Euclidean | `--format point-cloud`. |
| sparse matrices | ✅ | `--format sparse`; in Python a `coo_matrix`. |
| births | ❌ | Python refuses a diagonal that is not zero; in files it is passed over. |
| Python | ✅ | `run("--format distance --dim 2", array)`. Bars that never end are left out. |
| command line | ✅ | `ripser++`, built from the source. It prints the bars that never end too. |
| PyPI | 🟡 from 2021 | `ripserplusplus` 1.1.2, ready for Python 3.6 on Linux and 3.7 on Windows; else it is compiled and needs CUDA. Not tried. |
| library | 🟡 two C functions | `run_main` and `run_main_filename` in the shared library, without a header. |
| threads | 🟡 not the reduction | Threads copy between the steps on the GPU; what the GPU leaves is reduced on one. |
| GPU | ✅ NVIDIA | It needs CUDA. |
| other filtrations | ❌ | Distances, Euclidean points or a sparse list. |

Not in the table: Its strength is large full matrices, where most columns are apparent pairs that the GPU finds side by side.

## GUDHI

[GUDHI/gudhi-devel](https://github.com/GUDHI/gudhi-devel), 3.13.0 of 2026-07-02, MIT, some modules GPL 3 through CGAL.
Time: 961 times as long as ASAph in dimension 2, 31 times in dimension 1.

| | | Where it was seen |
|---|---|---|
| cocycles | ❌ | Neither Python nor C++ hands them out, though the computation uses them inside. |
| cycles | 🟡 in C++ | The module Persistence_matrix, in every dimension; its manual calls it beta. Python has the simplices at which a bar begins and ends; an open pull request, number 1297, would bring the cycles. Read, not run. |
| coefficients | ✅ primes to 65,521 | `homology_coeff_field`; with a `SimplexTree` up to 46,337. |
| dimension 3 and higher | ✅ | No fixed limit. Tried up to dimension 12. |
| points | 🟡 Euclidean in Python | In C++ any function for the distance. |
| sparse matrices | ✅ | A `coo_matrix`, for `RipsPersistence` and `SimplexTree`. |
| births | ✅ | Values of the vertices in a `SimplexTree`, `WeightedRipsComplex`, `DTMRipsComplex`. `RipsPersistence` passes over the diagonal. |
| Python | ✅ | `RipsPersistence().fit_transform([X])`, or `RipsComplex` and `SimplexTree`. |
| command line | ✅ | `rips_persistence` and others, built from the source or from conda; not in the package on PyPI. Read, not run. |
| PyPI | ✅ | `gudhi` 3.13.0, for Python 3.10 to 3.14; no source package. |
| library | ✅ C++ | Headers, from the source or from conda. |
| threads | 🟡 several matrices | One matrix is computed on one thread; `n_jobs` computes several matrices side by side. |
| GPU | ❌ | The computation runs on the processor. A GPU can help around it: with nearest neighbours, and in the layers for TensorFlow. |
| other filtrations | ✅ | Alpha, Delaunay-Čech, cubical, witness and any other that a user lists simplex by simplex; in C++ the Čech complex and zigzag too. |

Not in the table: It is a general library: extended and zigzag persistence, distances between diagrams, vectors and kernels of them, Mapper, layers for TensorFlow, a Rips filtration with fewer edges that approximates the full one, and much more. A table about Vietoris-Rips hides most of it.
