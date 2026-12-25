# 0021. A byte a point says whether it has a label

Decided 2026-12-25.

## Decision

- `Rows` keeps for every point how many of its pairs have a label (`counted`)
  and whether that is more than none (`flag`, one byte a point). `Rows::set`
  and `Rows::unmark` bring both up to date with the bits of `labelled`.
- `Rows::plain` and the `labels` of the kernel `skip` read `flag`; `skip` does
  not get `marks` any more.
- `marks` stays: `scan` reads it to pass over the rows of an edge whose label
  is 0 at the words where neither end has a label.

## Why

For every edge the kernel `skip` passes over it asks whether either end has a
label at all. It read the answer from `marks`, `words.div_ceil(64)` words a
point: 3 at 12,000 points, 288 KB in all, more than the 32 KB of the first
cache of a core. `flag` is 12 KB. In one run over g12000 `skip` passed over
49,539,722 edges (the counters of an instrumented build, 2026-12-25, a6000-1).

Whole runs of this repository with and without the change, from start to exit,
in seconds (2026-12-25, a6000-1, Intel Xeon W-2255, cpus 0 to 9 with ten
threads, `ASAPH_PRETOUCH=0`, dimension 1, modulus 47, the threshold of the
matrix for g12000 and g4000 and `--cocycles` for cloud 12000, three runs each,
not the formal protocol, load below 0.5, other programs not recorded):

| Matrix | Points | Without | With `flag` |
|---|---|---|---|
| g12000 | 12,000 | 1.177, 1.179, 1.167 | 1.075, 1.040, 1.028 |
| cloud 12000 | 12,000 | 1.241, 1.260, 1.247 | 1.150, 1.157, 1.157 |
| g4000 | 4,000 | 0.243, 0.241, 0.242 | 0.232, 0.236, 0.238 |

The medians are 1.177 against 1.040, 1.247 against 1.157 and 0.242 against
0.236: 11.6 %, 7.2 % and 2.5 % less. The bars and the cocycles are the same
bytes: on each of the three matrices the md5 of the output is the same with
and without the change.

The stage `run` alone, of instrumented builds whose counters make both sides
slower, in milliseconds (the same day, machine and settings, load 0.00 to
0.24; the build with `flag` is one whose `plain` still read `marks`; these
builds were made before the threads of 0017 to 0020 came into the stages
before `run`, the pass over the edges being the same code):

| Matrix | Without | With `flag` |
|---|---|---|
| g12000 | 1,052.6, 1,023.9, 1,027.2 | 846.1, 818.5, 845.4 |
| cloud 12000 | 965.8, 976.6, 958.0 | 769.9, 812.4, 785.8 |
| g4000 | 237.3, 236.6, 232.6 | 224.9, 217.7, 214.1 |

## What else was tried

On g12000, in one batch whose base took 1,065.9 and 1,066.9 ms (two runs each,
the same conditions):

- **A copy of words 0 to 3 of every row of `near`** (384 KB), in which the
  kernel looks for the link of an edge first, the rows themselves only where
  the copy has nothing: 1,290.1 and 1,306.2 ms with the two words of the join
  fetched ahead, 1,215.2 and 1,218.8 ms with the copy fetched ahead as well,
  1,720.2 and 1,693.8 ms with nothing fetched ahead. With `flag` on top of the
  copy: 971.0 and 977.4 ms.
- **The joins of words 4 and up written in batches**, before the rows they are
  in are read (the first step of a path that writes on several threads):
  1,472.2 and 1,474.4 ms, 253.0 and 253.8 ms of them in the batches.

## What was not measured

- `plain` on `flag` by itself: the stage table was taken with `plain` on
  `marks`, the whole runs are the code as it is now.
- Dimension 2, and matrices of other sizes.
- Other processors, and the formal protocol.
- `scan` without `marks`: nothing was timed that goes through the rows of
  `labelled` and `near` with `flag` alone.

## Where

`Rows`, `Rows::new`, `Rows::plain`, `Rows::set`, `Rows::unmark`, `counted` and
`flag` in `src/engine/one_pass.rs`; `Ahead` and `skip` in `src/engine/stars.rs`.
