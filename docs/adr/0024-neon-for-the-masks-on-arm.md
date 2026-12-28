# 0024. The three loops that build a mask use NEON on aarch64

Decided 2026-12-28.

## Decision

`neq64` in `src/engine/sweep.rs`, `differ64` in `src/engine/one_pass.rs` and
`accept_mask` in `src/matrix/cofacets.rs` have a branch for aarch64 beside the
one for SSE2. NEON is part of every aarch64, so the processor is not asked.
The portable forms stay for every other processor.

## Why

- x86_64 has SSE2 forms of the three, aarch64 had none (0023, what was not
  measured). Each of them builds a mask of 64 bits out of 64 comparisons.
- The portable code is already vector code on aarch64: in its object code
  `neq64` has 8 `cmeq` and 8 `umin`, `differ64` 16 `cmeq`, and `accept_mask`
  34 `fminnm` and 17 `fmaxnm` (2026-12-28, a Cortex-A78AE, rustc 1.100.0).
  What it does not have is the mask: aarch64 has no `movemask`, so the
  comparison is turned into bits by hand. Weighting each byte of the
  comparison with its bit and summing the halves is shorter.
- `accept_mask` takes `vmaxnmq_f32`, not `vmaxq_f32`: the second returns a NaN
  where the first returns `max`, which is what `_mm_max_ps(d, max)` on x86_64
  and `f32::max` in the portable form do.

## Numbers

Not the protocol of benchmarks/README.md: 2026-12-28, four Jetson Orin, each
with a Cortex-A78AE, six cores, 7.6 GB, Ubuntu 22.04.5, glibc 2.35, rustc
1.100.0, one program at a time on otherwise idle machines.

**The three functions alone.** One of the machines, each function compiled on
its own with the input kept from being folded away, 20 million calls, the
smallest of seven rounds, the two forms taking turns:

| Function | Portable | NEON | Speed-up |
|---|---:|---:|---:|
| `neq64` | 59.910 ns | 16.219 ns | 3.69 |
| `differ64` | 34.758 ns | 18.351 ns | 1.89 |
| `accept_mask`, 64 entries over two rows | 57.294 ns | 28.799 ns | 1.99 |

**A whole run.** Four programs, all built with the release profile: the parent
of 0023 (base), that commit alone (lane), the parent with the three loops
(masks), and the branch with both (both). Five rounds, the programs taking
turns; seconds of the whole program from start to exit. The ratio base over
each, the smallest of the five, one column for each machine:

| Matrix | Program | j1 | j2 | j3 | j4 |
|---|---|---:|---:|---:|---:|
| Gaussian in 10 dimensions, 1,200 points, dimension 3, threshold 2.5 | lane | 1.020 | 1.003 | 0.992 | 0.997 |
| | masks | 1.140 | 1.134 | 1.104 | 1.134 |
| | both | 1.129 | 1.126 | 1.127 | 1.129 |
| the same, modulo 2 | lane | 0.983 | 1.012 | 1.010 | 1.009 |
| | masks | 1.136 | 1.138 | 1.117 | 1.133 |
| | both | 1.126 | 1.124 | 1.127 | 1.120 |
| Torus, 1,200 points, dimension 2, threshold 2.0, modulo 251 | lane | 0.988 | 0.999 | 0.987 | 1.010 |
| | masks | 0.986 | 0.986 | 0.984 | 0.999 |
| | both | 0.984 | 0.974 | 0.995 | 0.996 |

The geometric mean of the three ratios is 0.996 to 1.005 for the lane alone
and 1.067 to 1.087 for the three loops alone: the gain is the three loops,
and the lane of 0023 adds nothing that these machines can tell apart. With
the median of the five the geometric means are 1.078 to 1.084 for the three
loops alone. All four programs print the same bytes of bars in all three
cases.

**How often the three are called.** Counted with a build of its own on one of
the machines: 2,138 calls of `neq64`, 3,896 of `differ64` and 687,081 of
`accept_mask` in the first case (345.7 ms); 11,776,291 calls of `accept_mask`
and none of the other two in the third (38.4 s).

## The measurement that was wrong at first

A first timing of thirteen cases, all of dimension 1 or 2 modulo 47, gave a
geometric mean of 0.994 to 1.000, and the three loops were taken out again.
They are not called at all in those cases: dimension 1 and 2 modulo 47 are
taken by the one pass over the edges, which does not build a `Sweeper` and
does not scan cofacets in blocks. The count above is 0 for every one of those
cases. The loops are reached with dimension 3, or with a large prime.

## What was not measured

- The 60 matrices of the formal timing, and its protocol on the machine of
  benchmarks/README.md.
- An Apple M4, and other aarch64 processors.
- Dimension 3 with more than 1,200 points: one run of 4,000 points takes
  223 s on a Jetson, four programs and five rounds more than an hour.
- Dimension 3 and a large prime together.

## Cost

The portable forms are not built on aarch64; `accept_mask_portable` is still
what `accept_masks_agree` compares against there, with NaN and infinite
distances in the rows.

## Where

`neq64` in `src/engine/sweep.rs`, `differ64` in `src/engine/one_pass.rs`,
`accept_mask` and `accept_mask_portable` in `src/matrix/cofacets.rs`.
