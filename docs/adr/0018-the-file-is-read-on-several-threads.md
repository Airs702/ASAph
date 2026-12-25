# 0018. The file of lengths is read on several threads

Decided 2026-12-25.

## Decision

- `read` in `src/main.rs` reads the bytes of the file with `pread` on as many
  threads as `read_threads` gives, each thread reading a part of its own:
  from 2^22 lengths on what `prep_threads` gives, at most `READ_THREADS_MAX`
  (8); below it one. One thread reads with `read_exact`, and so does every
  system that has no `pread`.
- A read that ends before its part is full is an error, as it is for
  `read_exact`.

## Why

The stage `read` of a copy of this repository with a timer around the file, in
milliseconds (2026-12-25, a6000-1, Intel Xeon W-2255, three runs each, the
other stages on ten threads, not the formal protocol, other programs not
recorded):

| Matrix | MB | 1 thread | 2 | 4 | 8 | 10 | 16 |
|---|---|---|---|---|---|---|---|
| g12000 | 288 | 62.6 to 63.7 | 35.5 to 36.9 | 20.1 to 23.0 | 16.9 to 18.0 | 17.6 to 20.4 | 19.8 to 20.2 |

Eight is the most that was faster than fewer: with ten and with sixteen the
stage was slower than with eight. cloud 12000 (288 MB) took 63.2 to 65.1 ms on
one thread and 17.1 to 21.4 ms on eight; g4000 (32 MB) 7.2 to 7.4 ms and 4.4
to 5.7 ms.

## What else was tried

Reading in pieces of 1 MiB and extending the vector (0015).

## What was not measured

- A file that is not in the page cache, and a file system over the network.
- More than sixteen threads.

## Where

`read`, `read_into` in `src/main.rs`; `read_threads`, `READ_THREADS_MAX` in
`src/switches.rs`.
