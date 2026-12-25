# Timings

Formal timing of 2026-12-23. ASAph is the program of this repository on one
thread, coefficients modulo 47. The two newest engines beside it, PCPH and
ripser-forest, know modulo 2 only and give no cocycles.

**Dimension 2.** On all 60 matrices, 59 of 1,200 points and one of 499, ASAph is
the fastest of the engines measured: 0.048 s in the median, PCPH 0.141 s,
ripser-forest 0.318 s (0.122 s with 16 threads). At 4,000 points it is 1.26,
6.48 and 11.1 s.

**Dimension 1.** Close together. In the median of 440 matrices 0.024 s against
0.028 and 0.031 s; ASAph is faster than PCPH on 357 of them and the fastest of
the engines measured on 321.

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
  for one matrix: ripser.py 0.7.0 was stopped on one of the 60, each time.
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
  this engine and all the programs, the second the build of this repository,
  PCPH and ripser-forest on one thread, without repeating what does not depend
  on it. So ripser-forest with 16 threads, and the other programs in the tables
  "more points" and "public data", come from the first. Where both runs have a
  number, the medians differ by 5.4 % at most.
- The other engines in the tables "The call alone" were timed on the same machine
  by the same rules between 2026-12-17 and 12-23, not in these runs. To see
  whether the machine was as fast as then, canns-lib of 12-22 ran once more on
  every matrix in the first run: 1.28 s against 1.30 s in dimension 2, 0.037 s
  both times in dimension 1.
- Numbers in brackets behind a time are megabytes. "Slower by" is the median of
  the ratios of the single matrices, with the lowest and the highest.
- Machine: a virtual machine with 16 cores of an Intel Xeon Gold 6348, 105 GB,
  Ubuntu 22.04, glibc 2.35; large pages off. Rust 1.100.1, g++ 11.4. The GPU is
  an NVIDIA A100 with 80 GB.

The bars of ASAph, PCPH and ripser-forest were compared: modulo 2 they are equal
in all 539 comparisons. Modulo 47 and modulo 2 differ in 9 of the 536 that were
run with both. This is a property of the data, not an error; on the five that
ripser.py was tried on, it gives the same two answers. Of the older engines giotto-ph, in two of three
runs, and Ripser have one bar less on one matrix each, and Ripser++ leaves out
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

- 440 for dimension 1 and 60 for dimension 2: 434 and 42 of them from neural
  recordings, the others synthetic or from artificial networks. The larger ones,
  `g1200` to `g12000`, are drawn from one recording of grid cells. None of them
  is part of this repository.
- `Q_M1` and `Rday1_M2` are two modules of grid cells (Gardner et al. 2022),
  prepared in two ways. With `gardner_` in front: 1,200 points with the distances
  of a fuzzy neighbour graph, where a third of the pairs has none. Without it:
  1,600 points with Euclidean distances, of which the shortest 40 % are used.
- The public ones are made by `prep_public.py`: the families of section 5 of the
  RedZeD paper (arXiv 2606.06310). Five of them are downloads from
  ripser-benchmark and PH-roadmap on GitHub, the others are drawn with seed 0.

## Files

- `results.csv`: seconds and megabytes of every matrix, medians over the
  repetitions, for the programs of the two runs. Recordings that are not
  published have a number instead of a name.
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

### Dimension 2, 60 matrices of 499 to 1,200 points

| Program | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.048 | 11 |  |  |
| PCPH | 0.141 | 15 | 2.9 (1.8 to 11.2) | 60 of 60 |
| ripser-forest | 0.318 | 72 | 6.2 (2.5 to 9.9) | 60 of 60 |
| ripser-forest, 16 threads | 0.122 | 78 | 2.6 (1.7 to 4.8) | 60 of 60 |

ASAph is the fastest of these on 60 of 60 matrices. Modulo 2 it takes 0.049 s.

| The call alone | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.043 | 67 |  |  |
| **ASAph, with cocycles** | 0.050 | 69 |  |  |
| canns-lib of 12-22, 16 threads | 1.30 | 105 | 27.3 (13.2 to 135) | 60 of 60 |
| canns-lib of 12-22 | 1.73 | 105 | 38.6 (17.7 to 147) | 60 of 60 |
| giotto-ph, 16 threads | 6.25 | 366 | 146 (112 to 1,233) | 60 of 60 |
| canns-lib 0.12.0, GPU and 16 threads | 7.13 | 5,858 | 168 (128 to 1,068) | 60 of 60 |
| Ripser++, GPU, modulo 2 | 11.2 | 6,775 | 266 (180 to 1,019) | 60 of 60 |
| canns-lib 0.12.0, 16 threads | 11.6 | 5,695 | 274 (152 to 1,069) | 60 of 60 |
| RedZeD (a program, modulo 2) | 16.8 | 135 | 395 (90.4 to 523) | 60 of 60 |
| GUDHI | 41.0 | 307 | 961 (300 to 3,801) | 60 of 60 |
| ripser.py 0.7.1 | 58.4 | 349 | 1,370 (426 to 4,549) | 60 of 60 |
| Ripser (a program) | 59.8 | 259 | 1,398 (430 to 4,488) | 60 of 60 |
| ripser.py 0.7.0 | 71.8 | 348 | 1,648 (593 to 8,666) | 59 of 59 |

With cocycles a matrix takes 1.17 times as long, at most 2.6 times. With 16 threads: 0.043 s.

### Dimension 1, 440 matrices of 97 to 1,200 points

| Program | Seconds | MB | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- | --- |
| **ASAph** | 0.024 | 10 |  |  |
| PCPH | 0.028 | 12 | 1.2 (0.7 to 5.7) | 357 of 440 |
| ripser-forest | 0.031 | 18 | 1.3 (0.8 to 4.7) | 398 of 440 |
| ripser-forest, 16 threads | 0.034 | 23 | 1.4 (0.8 to 6.3) | 422 of 440 |

ASAph is the fastest of these on 321 of 440 matrices. Modulo 2 it takes 0.024 s.

| The call alone | Seconds | Slower than ASAph by | ASAph is faster on |
| --- | --- | --- | --- |
| **ASAph** | 0.016 |  |  |
| **ASAph, with cocycles** | 0.016 |  |  |
| canns-lib of 12-22, 16 threads | 0.037 | 2.3 (1.2 to 3.1) | 440 of 440 |
| canns-lib of 12-22 | 0.037 | 2.3 (1.2 to 3.1) | 440 of 440 |
| RedZeD (a program, modulo 2) | 0.068 | 4.4 (1.8 to 8.5) | 440 of 440 |
| canns-lib 0.12.0, GPU and 16 threads | 0.326 | 29.9 (6.9 to 247) | 440 of 440 |
| canns-lib 0.12.0, 16 threads | 0.337 | 30.2 (7.0 to 249) | 440 of 440 |
| GUDHI | 0.438 | 30.9 (4.4 to 252) | 440 of 440 |
| Ripser++, GPU, modulo 2 | 0.439 | 32.1 (18.5 to 269) | 440 of 440 |
| ripser.py 0.7.1 | 0.546 | 37.4 (5.2 to 298) | 440 of 440 |
| Ripser (a program) | 0.554 | 38.2 (10.9 to 289) | 440 of 440 |
| giotto-ph, 16 threads | 0.601 | 43.8 (6.7 to 289) | 440 of 440 |
| ripser.py 0.7.0 | 0.894 | 61.8 (8.0 to 411) | 440 of 440 |

With cocycles a matrix takes 1.05 times as long, at most 1.3 times. With 16 threads: 0.016 s.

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
