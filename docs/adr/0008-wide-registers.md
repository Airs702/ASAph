# 0008. The loops over rows of bits are written for wide registers

Decided 2026-12-23.

## Decision

The pass over the edges works on rows of bits, one bit for each point. The two
loops that pass over edges, `look` and `skip`, are written with a trait of our
own (`Lane`): 256 bits at a time where the processor has AVX2 and a row has at
least four words, 128 on aarch64 (0023), else 64. `kernel_for` asks the
processor when the program runs, so one build fits all. For the usual widths
of a row the length is fixed when the loops are compiled. The loops for the
other edges go word by word.

## Why

- The compiler does not do it by itself. It had made one instruction of 64 bits
  for every word out of the short loops.
- **No wide operation inside a closure.** `look` and `skip` get the target
  features only by being inlined into `look_wide` and `skip_wide`. A closure in
  them is compiled without these features, and then every wide operation in it
  becomes a call. With `any(...)` the pass took 61 ms on one matrix, with plain
  loops 40 (2026-12-23). That is what the macro `some_lane!` is for.
- Wide registers, the newer bit instructions and the fixed widths together are
  worth a factor of 1.2 in dimension 2: 1.1 to 1.3 on the 60 matrices of the
  benchmark, but only 1.06 on 1,600 Euclidean points and 1.04 on random
  distances ([WHY_FAST.md](../WHY_FAST.md)).

## Numbers nobody has varied

- `look` walks through at most 24 rows and then leaves the edge to the full
  search. In the prototype no link needed more than 9 (three matrices, the first
  300,000 links of each, 2026-12-23).
- The rows of the edge 12 places ahead are fetched early. In dimension 2 this
  gives nothing, at 1,200 points or at 4,000. Dimension 1 alone takes 5 to 18 %
  longer without it from 4,000 points on (2026-12-24).
- Rows of more than 32 words are rounded up to a multiple of 8. The reason was
  not written down.

## What else was tried

- **512 bits (AVX-512)**: the speed was 0.96 of that with AVX2 in dimension 2
  and 1.00 in dimension 1 (2026-12-24). Only on one processor, a Xeon Gold 6348.
- **Telling the compiler to use AVX2 or AVX-512 everywhere** did nothing for the
  column reduction: 2.21 s without, 2.20 with AVX2, 2.19 with AVX-512 (one
  matrix, dimension 2, 2026-12-22).

## Cost

Processors without AVX2 take another path through the same loops; those of
Apple have had 128 bits since 0023. It was tried with a build of its own on
47,397 random inputs and in 126 runs on 63 other matrices, most of them from
recordings, without a difference. No test of the repository takes it on a
processor that has AVX2. After a change of these loops run the tests with such
a build too: `OFF_WIDE=1` on the copy that `benchmarks/why/variants.py` makes;
on aarch64, where that copy does not build, the commit before the change is
that build.

## Where

`Lane`, `some_lane!`, `skip`, `look`, `kernel_for`, `width` in
`src/engine/stars.rs`.
