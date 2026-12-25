# Timings

Formal timing of 2026-12-23. ASAph is the first build of this repository, of that day,
on one thread, coefficients modulo 47; the
[front page](../README.md#are-the-results-right) says what has changed since. The two
newest engines beside it, PCPH and ripser-forest, know modulo 2 only and give no
cocycles. We tried Perseus 6 separately, outside this formal timing.

**Dimension 2.** On all 57 matrices, 56 of 1,200 points and one of 499, ASAph is
the fastest of the engines measured: 0.048 s in the median, PCPH 0.141 s,
ripser-forest 0.325 s (0.123 s with 16 threads). At 4,000 points it is 1.26,
6.48 and 11.1 s.

**Dimension 1.** Close together. In the median of 436 matrices 0.024 s against
0.028 and 0.031 s; ASAph is faster than PCPH on 354 of them and the fastest of
the engines measured on 318.

**Where it is not the fastest.**

- Dimension 1 with many points. On samples of 2,400 to 12,000 points from one
  recording PCPH takes 11 to 16 % less time, and from 6,000 points on
  ripser-forest with 16 threads is the fastest.
- Purely random distances: 175 points in dimension 2 take 6.9 s (3.7 s modulo
  2), PCPH 4.9 s, ripser-forest 1.3 s and with 16 threads 0.12 s. It is the same
  in dimension 1.
- The fractal graph `fractal_r_512` in dimension 2: 0.11 s against 0.077 s for
  PCPH and 0.067 s for ripser-forest.
- Six of the ten public matrices in dimension 1: the random distances and all
  five with 3,800 points or more. On one thread PCPH takes 17 to 25 % less time
  than ASAph on four of these five. See the last table.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../docs/scaling-dark.svg">
  <img alt="Seconds against points for ASAph, PCPH and ripser-forest, up to dimension 2 and up to dimension 1" src="../docs/scaling-light.svg">
</picture>

Six samples of 1,200 to 12,000 points from one recording, one thread each. Both
axes are logarithmic. The numbers are in the tables "more points".

## How it was measured

- The same matrices for every program, one process at a time on an otherwise
  quiet machine, the programs taking turns, in dimension 1 every 25 matrices. A
  turn is measured again if other processes used more than one core meanwhile, at
  most three times. That happened to four turns, two of them in dimension 1.
- Every program gets the same highest distance: the largest finite one of the
  matrix, for `Q_M1` and `Rday1_M2` the one below which 40 % of the pairs lie,
  for the public matrices the enclosing radius, and for `o3` in dimension 2 the
  number in the name.
- Three repetitions. In dimension 2 from 6,000 points on ASAph ran three times
  and the others once. ripser.py 0.7.1 ran once on every matrix. At most 600 s
  for one matrix: ripser.py 0.7.0 was stopped on one of the 57, each time, and
  giotto-ph on another in one of three runs.
- Programs are timed from their start to their exit, so reading the matrix and
  printing the bars count.
- The tables "The call alone" time the call from Python, modulo 47, with the
  matrix in memory. In dimension 1 the first matrix of a process is run once
  before the clock starts. Two of the engines there are programs: RedZeD computes
  modulo 2 and reports its own time, without reading the file; Ripser is timed
  from its start to its exit. These times and those of the programs above them
  are not comparable.
- Memory is the peak of the whole process, on the GPU rows without the memory of
  the card. For the calls from Python it includes Python and its packages, about
  45 MB, and the matrix; RedZeD's is its program alone. That of ASAph was measured
  apart from the times, every matrix in a process of its own; in dimension 1 it is
  66 MB in the median. The older engines ran up to 25 matrices of dimension 1 in
  one process, so the megabytes are left out there.
- There were two runs on the same evening. The first timed a trial build of
  this engine and all the programs, the second the first build of this repository,
  PCPH and ripser-forest on one thread, without repeating what does not depend
  on it. So ripser-forest with 16 threads, and the other programs in the tables
  "more points" and "public data", come from the first. Where both runs have a
  number, the medians over the 57 and over the 436 matrices differ by 5.5 % at
  most. Single matrices differ more, above all the small ones: in dimension 1
  `sphere_3_192` took ASAph 0.0090 s in the first run, more than ripser-forest, and
  0.0058 s in the second.
- The other engines in the tables "The call alone" were timed on the same machine
  by the same rules between 2026-12-17 and 12-23, not in these runs. To see
  whether the machine was as fast as then, canns-lib of 12-22 ran once more on
  every matrix in the first run: 1.27 s against 1.29 s in dimension 2, 0.037 s
  both times in dimension 1.
- Numbers in brackets behind a time are megabytes. "Slower by" is the median of
  the ratios of the single matrices, with the lowest and the highest.
- Machine: a virtual machine with 16 cores of an Intel Xeon Gold 6348, 105 GB,
  Ubuntu 22.04, glibc 2.35; large pages off. Rust 1.100.1, g++ 11.4. The GPU is
  an NVIDIA A100 with 80 GB.

Modulo 2, the bars of the trial build agreed with PCPH and ripser-forest in
all 539 comparisons. We repeated 508 of these comparisons bar by bar with the
first build and found the same agreement. The other 31 came from the sets
`size1`, `size2`, `big2`, `pub1` and `pub2`.

We also compared the bars modulo 47 with those modulo 2. The trial build
gave different answers in 9 of 536 cases and the first build in the same 9
of 539 cases. The choice of field matters here. We checked five of the nine
cases with ripser.py, which gave the same two answers. Of the older engines Ripser
has one bar less on one of the 436 matrices, and giotto-ph, in two of three runs, on
one of the seven that no table lists (see [Matrices](#matrices)). Ripser++ leaves out
the bars that never end.

## Programs

- [PCPH](https://github.com/Avraaaa/PCPH) 0.1.0 (commit 3105d50), built with the
  flags of its author, which include `-march=native`. One type cast was added,
  because `std::bit_width` of g++ 11.4 returns another type than that of newer
  ones; it changes nothing in what is computed. PCPH gives no cocycles, but it can
  write a representative cycle for each bar of dimension 1. This was not timed.
- ripser-forest (commit 21833d1), built with the flags of its author:
  `ripser-forest-sparse` on one thread, `ripser-forest-parallel` on 16.
- giotto-ph 0.2.4, GUDHI 3.13, Ripser++ 1.1.3, ripser.py and canns-lib through
  their Python packages, RedZeD (commit 22ef1bf) and Ripser as programs. Ripser++
  and RedZeD know modulo 2 only.
- "canns-lib of 12-22" is a state of canns-lib after 0.12.0 that has not been
  released.

The g++ of that system is an old one. As a check, PCPH and ripser-forest were
built once more with GCC 16.2 and took turns with the builds above and with
ASAph (informal, three runs, one core). On the 60 matrices of dimension 2 PCPH
needed 2 % less time and ripser-forest 5 % less, and ASAph stayed the fastest on
all 60. Of the 440 matrices of dimension 1 every fourth was run: PCPH needed 5 %
more time there and ripser-forest 8 % less.

## Matrices

- 436 for dimension 1 and 57 for dimension 2: 433 and 40 of them from neural
  recordings that others have published ([below](#where-the-recordings-come-from)), the
  others synthetic or from artificial networks. The larger ones, `g1200` to `g12000`,
  are drawn from one recording of grid cells, a module of Gardner et al. 2022. None of
  them is part of this repository.
- Seven more, four for dimension 1 and three for dimension 2, were run with them:
  three from recordings and four from artificial networks. Their data are not
  published, and no table lists them. Where this page, the front page and
  [docs](../docs) speak of 440, 60, 42 or 500 matrices, and in the counts of
  comparisons, they are among them.
- `Q_M1` and `Rday1_M2` are two modules of grid cells (Gardner et al. 2022),
  prepared in two ways. With `gardner_` in front: 1,200 points with the distances
  of a fuzzy neighbour graph, where a third of the pairs has none. Without it:
  1,600 points with Euclidean distances, of which the shortest 40 % are used.
- The public ones are made by `prep_public.py`: the families of section 5 of the
  RedZeD paper (arXiv 2606.06310). Five of them are downloads from
  ripser-benchmark and PH-roadmap on GitHub, the others are drawn with seed 0.

### Where the recordings come from

We thank the groups that have published these data. The first column is the beginning of
a name in `results.csv`; `_neg`, `__positive` and `__MASK` are labels of our own files
and do not matter here.

| Name | Recordings | Matrices | Study | Data |
|---|---|---|---|---|
| | *Dimension 2* | 40 | | |
| `rat_vollan`, `sleep` | rat, medial entorhinal cortex (MEC), awake and asleep | 13 | Vollan et al., Nature 2025 | [10.25493/r5fr-edg](https://doi.org/10.25493/r5fr-edg) |
| `mouse_campbell` | mouse, MEC, virtual track | 12 | Campbell et al., Cell Reports 2021 | [10.25452/figshare.plus.15041316](https://doi.org/10.25452/figshare.plus.15041316) |
| `xmaze` | mouse, MEC, X-maze | 9 | Aery Jones et al., Nature Neuroscience 2026 | [DANDI 001701](https://dandiarchive.org/dandiset/001701) |
| `titmouse` | titmouse, hippocampus | 3 | Applegate et al., Current Biology 2023 | [10.5061/dryad.w9ghx3fv1](https://doi.org/10.5061/dryad.w9ghx3fv1) |
| `rat_gardner` | rat, MEC | 1 | Gardner et al., Nature 2022 | [10.6084/m9.figshare.16764508](https://doi.org/10.6084/m9.figshare.16764508) |
| `wen` | mouse, MEC, open field | 1 | Wen et al., Nature 2024 | [10.17632/2n4t9bw3xz.1](https://doi.org/10.17632/2n4t9bw3xz.1) |
| `pigeon_reynaert` | pigeon, optic tectum | 1 | Reynaert et al., Current Biology 2023 | [10.17632/z9d9mpm2sk.2](https://doi.org/10.17632/z9d9mpm2sk.2) |
| | *Dimension 1* | 433 | | |
| `fish_tanaka` | zebrafish, hindbrain | 181 | Tanaka and Portugues, Nature 2026 | [10.5281/zenodo.17233579](https://doi.org/10.5281/zenodo.17233579) |
| `macaque_images`, `macaque_time` | macaque, visual and inferotemporal cortex | 105 | Li et al., Nature Neuroscience 2026 | [10.57760/sciencedb.33556](https://doi.org/10.57760/sciencedb.33556) |
| `mouse_ultraslow` | mouse, MEC, parasubiculum and visual cortex | 71 | Gonzalo Cogno et al., Nature 2024 | [10.25493/skkx-4w3](https://doi.org/10.25493/skkx-4w3) |
| `fish_petrucco` | zebrafish larva, hindbrain | 35 | Petrucco et al., Nature Neuroscience 2023 | [10.5281/zenodo.7715850](https://doi.org/10.5281/zenodo.7715850) |
| `low` | mouse, MEC, virtual track | 27 | Low et al., Neuron 2021 | [10.17632/hntn6m2pgk.1](https://doi.org/10.17632/hntn6m2pgk.1) |
| `rat_hd` | rat, head-direction cells | 3 | Vollan et al., Nature 2025 and Science 2026 | [10.25493/r5fr-edg](https://doi.org/10.25493/r5fr-edg), [10.25493/916j-db7](https://doi.org/10.25493/916j-db7) |
| `fly` | fruit fly, ellipsoid body | 3 | Basnak et al., Nature Neuroscience 2025 | [DANDI 000289](https://dandiarchive.org/dandiset/000289) |
| `mouse_v1` | mouse, visual cortex | 2 | Tilbury et al., bioRxiv 2025 | [10.6084/m9.figshare.30657425](https://doi.org/10.6084/m9.figshare.30657425) |
| `worm` | *C. elegans*, whole brain | 2 | Kato et al., Cell 2015; Atanas et al., Cell 2023 | the collection of Simeon et al. 2024, [arXiv 2411.12091](https://arxiv.org/abs/2411.12091) |
| `rat_ca1` | rat, hippocampus | 1 | Grosmark and Buzsáki, Science 2016 | [DANDI 000044](https://dandiarchive.org/dandiset/000044) |
| `macaque_m1` | macaque, motor cortex | 1 | Churchland et al., Neuron 2010; Pei et al. 2021 | [DANDI 000138](https://dandiarchive.org/dandiset/000138) |
| `mouse_adn` | mouse, anterodorsal thalamus | 1 | Ajabi et al., Nature 2023 | [10.6084/m9.figshare.21792689](https://doi.org/10.6084/m9.figshare.21792689) |
| `mouse_posub` | mouse, postsubiculum | 1 | Duszkiewicz et al., Nature Neuroscience 2024 | [DANDI 000939](https://dandiarchive.org/dandiset/000939) |

## Files

- `results.csv`: seconds and megabytes of every matrix, medians over the
  repetitions, for the programs of the two runs.
- `formal.py`: one set of matrices, all programs, as it ran. With it go
  `child_py.py`, the process in which the engines for Python are timed,
  `guard.py`, which waits for a quiet machine, and `runone.c`, which runs a
  program once and reports its wall time and peak memory. The folders in these
  scripts are those of that machine.
- `memory_python.py`: the memory of ASAph called from Python.
- `prep_public.py`: the public matrices.
- `tables.py`, `per_matrix.py`, `figure.py`: the tables below, `results.csv` and
  the figure from the rows that `formal.py` wrote.
- `why/`: the measurements behind [WHY_FAST.md](../docs/WHY_FAST.md), which are
  informal.

## Tables

"o3_4096" in dimension 1 takes ASAph 0.50 s modulo 2, about as long as PCPH.

### Dimension 2, 57 matrices of 499 to 1,200 points

| Program | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.048 | 11 |  |  |
| PCPH | 0.141 | 15 | 2.9 (1.8 to 11.2) | 57 of 57 |
| ripser-forest | 0.325 | 72 | 6.3 (2.5 to 9.9) | 57 of 57 |
| ripser-forest, 16 threads | 0.123 | 77 | 2.6 (1.7 to 4.8) | 57 of 57 |

ASAph is the fastest of these on 57 of 57 matrices. Modulo 2 it takes 0.049 s.

| The call alone | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.042 | 67 |  |  |
| **ASAph, with cocycles** | 0.050 | 69 |  |  |
| canns-lib of 12-22, 16 threads | 1.29 | 105 | 27.4 (13.2 to 135) | 57 of 57 |
| canns-lib of 12-22 | 1.72 | 104 | 38.8 (17.7 to 147) | 57 of 57 |
| giotto-ph, 16 threads | 6.19 | 359 | 145 (112 to 1,233) | 57 of 57 |
| canns-lib 0.12.0, GPU and 16 threads | 6.88 | 5,840 | 168 (128 to 1,068) | 57 of 57 |
| Ripser++, GPU, modulo 2 | 11.1 | 6,755 | 265 (180 to 1,019) | 57 of 57 |
| canns-lib 0.12.0, 16 threads | 11.5 | 5,673 | 274 (152 to 1,069) | 57 of 57 |
| RedZeD (a program, modulo 2) | 16.8 | 135 | 395 (90.4 to 523) | 57 of 57 |
| GUDHI | 41.0 | 290 | 961 (300 to 3,801) | 57 of 57 |
| ripser.py 0.7.1 | 58.2 | 345 | 1,368 (426 to 4,549) | 57 of 57 |
| Ripser (a program) | 59.4 | 259 | 1,398 (430 to 4,488) | 57 of 57 |
| ripser.py 0.7.0 | 71.4 | 344 | 1,648 (593 to 8,666) | 56 of 56 |

With cocycles a matrix takes 1.17 times as long, at most 2.6 times. With 16 threads: 0.042 s.

### Dimension 1, 436 matrices of 97 to 1,200 points

| Program | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.024 | 10 |  |  |
| PCPH | 0.028 | 12 | 1.2 (0.7 to 5.7) | 354 of 436 |
| ripser-forest | 0.031 | 18 | 1.3 (0.8 to 4.7) | 394 of 436 |
| ripser-forest, 16 threads | 0.034 | 23 | 1.4 (0.8 to 6.3) | 418 of 436 |

ASAph is the fastest of these on 318 of 436 matrices. Modulo 2 it takes 0.024 s.

| The call alone | Seconds | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- |
| **ASAph** | 0.016 |  |  |
| **ASAph, with cocycles** | 0.016 |  |  |
| canns-lib of 12-22, 16 threads | 0.037 | 2.3 (1.3 to 3.1) | 436 of 436 |
| canns-lib of 12-22 | 0.037 | 2.3 (1.2 to 3.1) | 436 of 436 |
| RedZeD (a program, modulo 2) | 0.068 | 4.4 (3.5 to 8.5) | 436 of 436 |
| canns-lib 0.12.0, GPU and 16 threads | 0.326 | 29.9 (6.9 to 247) | 436 of 436 |
| canns-lib 0.12.0, 16 threads | 0.336 | 30.2 (7.0 to 249) | 436 of 436 |
| GUDHI | 0.438 | 31.0 (4.4 to 252) | 436 of 436 |
| Ripser++, GPU, modulo 2 | 0.439 | 32.1 (18.5 to 269) | 436 of 436 |
| ripser.py 0.7.1 | 0.546 | 37.4 (5.2 to 298) | 436 of 436 |
| Ripser (a program) | 0.554 | 38.3 (11.4 to 289) | 436 of 436 |
| giotto-ph, 16 threads | 0.601 | 43.8 (20.6 to 289) | 436 of 436 |
| ripser.py 0.7.0 | 0.896 | 61.9 (8.0 to 411) | 436 of 436 |

With cocycles a matrix takes 1.05 times as long, at most 1.2 times. With 16 threads: 0.016 s.

### Dimension 2, more points

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| g1200 | 1,200 | **0.064 (14)** | 0.204 (21) | 0.346 (75) | 0.181 (83) |
| g2400 | 2,400 | **0.366 (56)** | 1.89 (111) | 2.95 (371) | 1.60 (361) |
| g4000 | 4,000 | **1.26 (143)** | 6.48 (255) | 11.1 (924) | 5.58 (1,035) |
| g6000 | 6,000 | **4.46 (435)** | 32.3 (882) | 48.9 (2,453) | 29.4 (3,096) |
| g8000 | 8,000 | **7.16 (361)** | 29.8 (476) | 66.9 (3,629) | 21.6 (4,896) |
| g12000 | 12,000 | **23.6 (757)** | 100 (1,065) | 211 (8,051) | 70.3 (10,715) |

### Dimension 1, more points

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| g1200 | 1,200 | 0.031 (11) | **0.031 (12)** | 0.035 (20) | 0.068 (25) |
| g2400 | 2,400 | 0.132 (36) | **0.111 (34)** | 0.130 (65) | 0.164 (93) |
| g4000 | 4,000 | 0.409 (90) | **0.346 (86)** | 0.431 (177) | 0.448 (247) |
| g6000 | 6,000 | 0.700 (185) | 0.619 (189) | 0.663 (307) | **0.571 (438)** |
| g8000 | 8,000 | 1.17 (321) | 1.04 (277) | 0.947 (520) | **0.937 (773)** |
| g12000 | 12,000 | 2.83 (714) | 2.41 (444) | 2.56 (1,155) | **2.18 (1,708)** |

### Dimension 2, two ways to prepare a recording

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| gardner_Q_M1_pure__positive | 1,200 | **0.056 (14)** | 0.302 (27) | 0.395 (77) | 0.193 (88) |
| Q_M1 | 1,600 | **0.176 (30)** | 0.794 (55) | 0.684 (87) | 0.467 (124) |
| gardner_Rday1_M2_pure__positive | 1,200 | **0.058 (14)** | 0.261 (23) | 0.317 (74) | 0.172 (75) |
| Rday1_M2 | 1,600 | **0.249 (44)** | 1.71 (95) | 1.24 (124) | 0.893 (179) |

### Dimension 1, two ways to prepare a recording

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| gardner_Q_M1_pure__positive | 1,200 | **0.032 (11)** | 0.035 (13) | 0.035 (20) | 0.068 (26) |
| Q_M1 | 1,600 | **0.059 (17)** | 0.061 (15) | 0.095 (44) | 0.169 (57) |
| gardner_Rday1_M2_pure__positive | 1,200 | 0.030 (10) | **0.026 (12)** | 0.036 (19) | 0.054 (25) |
| Rday1_M2 | 1,600 | **0.061 (17)** | 0.066 (15) | 0.096 (45) | 0.152 (59) |

### Dimension 2, public data

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| sphere_3_192 | 192 | **0.012 (4)** | 0.021 (7) | 0.019 (7) | 0.024 (7) |
| fractal_r_512 | 512 | 0.112 (11) | 0.077 (8) | 0.067 (16) | **0.033 (23)** |
| random_distance_175 | 175 | 6.92 (82) | 4.87 (36) | 1.31 (47) | **0.121 (58)** |
| o3_1024_t1.8 | 1,024 | **0.023 (6)** | 0.030 (7) | 0.045 (8) | 0.033 (23) |
| noisy_sphere2_900 | 900 | **0.182 (53)** | 1.51 (138) | 1.19 (184) | 1.15 (170) |
| grid_spheres2_1680 | 1,680 | **0.099 (18)** | 0.249 (24) | 0.287 (79) | 0.148 (155) |
| random_euclid10_1800 | 1,800 | **0.214 (24)** | 0.721 (30) | 0.943 (158) | 0.251 (237) |
| o3_4096_t1.4 | 4,096 | **0.168 (45)** | 0.314 (41) | 0.605 (63) | 0.252 (306) |
| dragon_2000 | 2,000 | **0.106 (24)** | 0.377 (34) | 0.439 (117) | 0.183 (188) |

### Dimension 1, public data

| Matrix | Points | ASAph | PCPH | ripser-forest | ripser-forest, 16 threads |
| --- | --- | --- | --- | --- | --- |
| sphere_3_192 | 192 | **0.0058 (3)** | 0.0097 (5) | 0.0072 (4) | 0.011 (4) |
| fractal_r_512 | 512 | **0.0078 (4)** | 0.015 (6) | 0.022 (10) | 0.023 (11) |
| dragon_2000 | 2,000 | **0.053 (23)** | 0.068 (24) | 0.070 (43) | 0.070 (59) |
| o3_1024 | 1,024 | **0.026 (9)** | 0.035 (14) | 0.030 (16) | 0.032 (19) |
| random_distance_450 | 450 | 6.20 (50) | 5.13 (28) | 0.343 (27) | **0.057 (47)** |
| grid_spheres1_5000 | 5,000 | 0.641 (131) | 0.497 (141) | 1.95 (213) | **0.304 (313)** |
| noisy_sphere1_3800 | 3,800 | 0.556 (112) | **0.417 (83)** | 1.01 (375) | 0.981 (432) |
| random_euclid10_6000 | 6,000 | 0.684 (199) | 0.542 (196) | 0.637 (305) | **0.488 (448)** |
| o3_4096 | 4,096 | 0.377 (110) | 0.510 (160) | 0.372 (169) | **0.269 (239)** |
| random_euclid2_12000 | 12,000 | 2.80 (743) | 2.32 (412) | 3.49 (1,167) | **2.05 (1,726)** |
