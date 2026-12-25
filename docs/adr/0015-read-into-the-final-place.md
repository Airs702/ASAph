# 0015. The program reads the matrix into its final place

Decided 2026-12-25.

## Decision

`read` in `src/main.rs` takes the length of the file, makes a `Vec<f32>` of
that many zeros and reads the bytes of the file into it with `read_exact`, or
on several threads ([0018](0018-the-file-is-read-on-several-threads.md)). The
vector is the one the matrix keeps. If the length is not known (a pipe, a
device, a file of `/proc`, which says 0), the file is read in pieces of 1 MiB,
as every file was before, so that the matrix is not held twice. On macOS and the
BSDs `/dev/stdin` can stand in the middle of its file; the reading then goes on
from there, on one thread.

## Why

The stage `read` of the main program, in milliseconds, for the build that read
the file in pieces of 1 MiB and for the build of this repository (a6000-2,
Intel Xeon W-2255, 2026-12-25, one thread on cpu 2, instrumented builds,
median of the last three of four runs; not the formal protocol, other programs
not recorded):

| Matrix | Points | In pieces | Into the vector |
|---|---|---|---|
| g1200 | 1,200 | 1.5 | 0.9 |
| Q_M1 | 1,600 | 2.1 | 1.7 |
| Rday1_M2 | 1,600 | 2.2 | 1.7 |
| g2400 | 2,400 | 4.9 | 4.2 |
| circle | 3,000 | 7.1 | 6.3 |
| cloud | 8,000 | 49.8 | 46.8 |

The two builds differ in `from_lower_triangle` as well (0016); the stages are
timed apart, so the table shows the reading alone. Whole runs of the two
builds, which carry both changes, took 0.966 to 1.004 of the time on the eight
rows of the neural sets (a6000-2, 5 repetitions after a warm-up, modulus 47,
timed from start to exit by `runone`, other cores in use at most 0.3).

## What else was tried

Reading in pieces of 1 MiB and extending the vector, which is the first column
of the table. It held one piece beside the vector, so the memory was the same;
what it cost was the conversion of every piece and its copy into the vector.

## What was not measured

- The largest matrices with the old way: at 12,000 points only the build of
  this repository was timed (106 ms for 288 MB on a6000-1, one thread).
- `mmap` was not tried.

## Where

`read` in `src/main.rs`; `DenseDistanceMatrix::from_lower_triangle` in
`src/matrix/dense.rs`.
