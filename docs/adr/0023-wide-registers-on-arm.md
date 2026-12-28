# 0023. The loops over rows of bits use NEON on aarch64

Decided 2026-12-28.

## Decision

`kernel_for` has a branch for aarch64 beside the one for AVX2 (0008): the lane
is `uint64x2_t`, two words at a time, with the same widths fixed when the
loops are compiled. NEON is part of every aarch64, so the processor is not
asked, and the word-by-word kernels are not built there.

## Why

- Until now every aarch64 processor, those of Apple among them, ran `look` and
  `skip` one word at a time, with the length of the row not known when the
  loops were compiled. It was the only family left out of 0008.
- `lanes!` and `some_lane!` ask nothing of a lane but `Lane`, and a row is a
  multiple of four words from five words on (`width`), so two words fit the
  rows as they are.
- `Lane::is_zero` takes the largest of the four 32-bit halves: the standard
  library has no reduction of 64 bits.

## Numbers

Not the protocol of benchmarks/README.md: 2026-12-28, an Apple M4, macOS
26.7.1, rustc 1.100.0, one program at a time while other programs used the
machine (load average about 7.5). The two programs are this branch and its
parent, both built with the release profile; five rounds, the two taking
turns; seconds of the whole program from start to exit, the smallest of the
five. The matrices are synthetic (Gaussian points in 10 dimensions, a Clifford
torus, a sphere), not the recordings of the formal timing, and the threshold
is a percentile of the distances of each matrix. The modulus is 47 where
nothing else is said.

| Matrix | Dimension | Threshold | Words a row | 64 bits | 128 bits | Speed-up |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian, 4,000 points | 2 | 2.8115 | 64 | 0.275 | 0.274 | 1.00 |
| Gaussian, 4,000 points | 2 | 4.0801 | 64 | 0.747 | 0.749 | 1.00 |
| Torus, 4,000 points | 2 | 1.0339 | 64 | 0.837 | 0.800 | 1.05 |
| Torus, 4,000 points | 2 | 1.3365 | 64 | 3.803 | 3.823 | 0.99 |
| Gaussian, 8,000 points | 2 | 2.8000 | 128 | 1.916 | 1.930 | 0.99 |
| Torus, 8,000 points | 2 | 0.7600 | 128 | 2.571 | 2.539 | 1.01 |
| Sphere, 1,200 points | 2 | 2.0000 | 20 | 0.786 | 0.780 | 1.01 |
| Torus, 1,200 points | 2 | 2.0000 | 20 | 0.077 | 0.071 | 1.08 |
| Gaussian, 4,000 points | 1 | 4.0801 | 64 | 0.116 | 0.109 | 1.06 |
| Torus, 4,000 points | 1 | 1.3365 | 64 | 0.580 | 0.456 | 1.27 |
| Gaussian, 8,000 points | 1 | 3.5000 | 128 | 0.478 | 0.431 | 1.11 |
| Torus, 8,000 points | 1 | 1.0300 | 128 | 4.024 | 3.352 | 1.20 |
| Torus, 4,000 points, modulo 2 | 2 | 1.0339 | 64 | 0.832 | 0.801 | 1.04 |
| Torus, 4,000 points, modulo 251 | 2 | 1.0339 | 64 | 95.880 | 95.449 | 1.00 |

The geometric mean of the fourteen ratios is 1.06, and 1.06 with the medians
of the five runs. The four cases of dimension 1 gain 1.06 to 1.27. The ten of
dimension 2 lie between 0.99 and 1.08, which this machine does not tell apart
from no change.

The two programs print the same bytes of bars in all fourteen cases, and the
same number of cocycle entries in three of them (20,016,403; 11,929,403 and
1,583,630).

**On four Jetson Orin.** 2026-12-28, each with a Cortex-A78AE, six cores,
7.6 GB, Ubuntu 22.04.5, glibc 2.35, rustc 1.100.0, idle, five rounds with the
two programs taking turns, whole programs from start to exit. Thirteen
matrices of dimension 1 or 2 modulo 47 give 0.995 to 1.000, and the three
cases of dimension 3 or modulo 251 of 0024 give 0.996 to 1.005: on these
synthetic matrices the machines do not tell the lane apart from no change.
The gain of 1.06 above is that of the Apple M4.

**On the 60 matrices of the formal timing.** 2026-12-28, the same four
machines, idle, five rounds with four programs taking turns (0024), whole
programs from start to exit, modulus 2 with `--cocycles` and the threshold
of each matrix in the benchmark data. The ratio of base over the lane, the
smallest of the five, a geometric mean over the 60 matrices:

| Highest dimension | j1 | j2 | j3 | j4 |
|---|---:|---:|---:|---:|
| 2 | 1.109 | 1.112 | 1.108 | 1.105 |
| 1 | 1.026 | 1.029 | 1.023 | 1.027 |

With the medians of the five the geometric means are 1.108 to 1.114 in
dimension 2 and 1.022 to 1.030 in dimension 1. Here the machines do tell the
lane apart from no change, in the same one pass over the edges as the
thirteen matrices above. What makes the two sets differ was not measured:
the share of a run that `look` and `skip` take is not known for either. With
a modulus of 251, which leaves the pass over the edges, the lane is 1.000 to
1.001 in dimension 2 and 0.998 to 1.006 in dimension 1 on four of the 60
matrices (0024).

## What was not measured

- The protocol of benchmarks/README.md on its machine: the 60 matrices were
  timed on four Jetson Orin, not there.
- The lane without the fixed widths and the fixed widths without the lane: the
  parent commit has neither on aarch64.
- An Apple M4 is the only aarch64 processor whose numbers are in full above;
  four Jetson Orin are in the second table.
- The three loops that use SSE2 on x86_64 (`neq64` in `sweep.rs`, `differ64` in
  `one_pass.rs`, `accept_mask` in `cofacets.rs`). aarch64 ran their portable
  code then; they have NEON now (0024).
- The rows fetched ahead: they are x86_64 only, as before.

## Cost

- The word-by-word kernels are not built on aarch64, so `OFF_WIDE=1` of
  `benchmarks/why/variants.py` has nothing to switch off there, and its scratch
  copy does not build on aarch64 at all: the clock in `src/off.rs` reads
  `core::arch::x86_64::_rdtsc` (2026-12-28). The tests were run on the parent
  commit instead, which is that build.
- A row of one to three words still goes word by word, as with AVX2.

## Where

`Lane for uint64x2_t` and `kernel_for` in `src/engine/stars.rs`.
