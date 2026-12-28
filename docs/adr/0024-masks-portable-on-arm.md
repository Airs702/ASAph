# 0024. The three loops that build a mask stay portable on aarch64

Decided 2026-12-28.

## Decision

`neq64` in `src/engine/sweep.rs`, `differ64` in `src/engine/one_pass.rs` and
`accept_mask` in `src/matrix/cofacets.rs` keep their portable code on aarch64.
NEON was written for all three, measured, and is not in the repository.

## Why

- x86_64 has SSE2 forms of the three, aarch64 had none (0023, what was not
  measured). Each of them builds a mask of 64 bits out of 64 comparisons.
- The portable code is already vector code on aarch64: NEON is part of every
  aarch64, and the compiler uses it. In the object code of the portable forms
  `neq64` has 8 `cmeq` and 8 `umin`, `differ64` 16 `cmeq`, and
  `accept_mask` 34 `fminnm` and 17 `fmaxnm` (2026-12-28, a Cortex-A78AE,
  rustc 1.100.0).
- What NEON adds is a cheaper way to turn the comparison into a mask, because
  aarch64 has no `movemask`: each byte of the comparison is weighted with its
  bit and the halves are summed. That is worth a factor of 1.9 to 3.7 in the
  three functions alone, and nothing in a whole run.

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

**A whole run.** The two programs are the parent of 0023 and this branch with
the three loops in NEON, both built with the release profile; 13 synthetic
matrices (Gaussian points in 10 dimensions, a Clifford torus, a sphere, the
threshold a percentile of the distances), five rounds, the two taking turns;
seconds of the whole program from start to exit. The geometric mean of the
ratios, one column for each machine:

| | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| smallest of the five | 0.997 | 0.998 | 1.000 | 0.999 |
| median of the five | 1.001 | 0.998 | 0.999 | 0.994 |

The lane of 0023 alone was 0.997, 0.995, 1.000 and 0.998 on the same four
machines the same day, so the three loops add nothing that the machines can
tell apart. The largest single case is a torus of 1,200 points in dimension 2
at 1.05 to 1.06, the smallest a torus of 8,000 points in dimension 1 at 0.97
to 0.98.

The two programs print the same bytes of bars in all 13 cases.

## What was not measured

- The 60 matrices of the formal timing, and its protocol on the machine of
  benchmarks/README.md.
- Other aarch64 processors, an Apple M4 among them.
- The case modulo 251: one run takes 214.5 s on a Jetson, and it was left out.
- The three loops in NEON without the lane of 0023: not built.

## Cost

None in the code: the three loops are as they were, and aarch64 keeps the
portable forms.

## Where

`neq64` in `src/engine/sweep.rs`, `differ64` in `src/engine/one_pass.rs`,
`accept_mask` and `accept_mask_portable` in `src/matrix/cofacets.rs`.
