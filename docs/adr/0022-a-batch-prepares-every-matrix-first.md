# 0022. A batch prepares every matrix, then runs one matrix on one thread

Decided 2026-12-25.

## Decision

- A batch has two stages, all of the first before any of the second (`batch`
  in `src/batch.rs`). `prepare` runs for every item on a rayon pool of all the
  cores: the items share its threads, and an item splits its work into as many
  pieces as there are cores. `run` then runs on one thread for every worker,
  each with a rayon pool of one thread, and a worker takes the next prepared
  item from one queue.
- `prepare_dense`, `prepare_sparse` and `run_prepared` in
  `src/engine/algorithm.rs` are the two stages; `rips_dense` and `rips_sparse`
  are both in one call. Prepare is everything that does not depend on what a
  pass finds: the threshold, `scan_lengths`, `without_copies`,
  `SparseDistanceMatrix::from_dense`, the table of binomial coefficients, the
  edges in the order of the filtration, `set_rejected_share` and
  `one_pass::applies`. Run is dimension 0, the passes over the edges and the
  column reduction.
- `MatrixReducer` takes `applies` from its caller. `Ripser::prepare` looks at
  it once, where before `one_pass` and `by_links` each asked for it.
- In a batch the number of threads is not read from the environment.
  `switches::ask` sets `Threads { prep, read }` on the thread of the item, and
  every number is read there and passed down from there. The command line
  reads its files in `prepare`, on `cores / items` threads each.
- `Progress` stays the `Box` of 1.0.0 and `Options` is not `Clone`:
  `prepare_dense` and `prepare_sparse` take `Options` by value, and every item
  of a batch has its own options and its own report.
- A worker is started with `std::thread::Builder::spawn_scoped`. A worker that
  starts takes items from the queue while it has a pool of one thread; where
  the system starts no worker, or a worker cannot build its pool, the calling
  thread takes what is left. Where the pool of the preparation cannot be
  built, an item asks for one thread to prepare and one to read a file.
- A panic in an item is the error of that item (`batch::guarded`).
- Python: `ripser_batch`, which copies its matrices while it holds the
  interpreter lock, as one call does. Command line: several files, `--jobs N`;
  one file takes the way it took before.

## Why

One matrix on one thread leaves the cores idle, and what can be done on many
threads is not the pass over the edges. Measured with separate processes
before this was built (2026-12-25, a6000-1, Intel Xeon W-2255, 10 cores and 20
threads, load 0.00 to 0.15, two to three runs, not the formal protocol): 8
matrices g1200 took 393 ms one after the other and 53 to 60 ms as 8 processes
at once; 8 matrices cloud_4000 took 1,700 ms and 241 ms.

The owner asked for the two stages (2026-12-25): everything that can be done
on many threads is done first, for all matrices, and every pass over the edges
then has a thread of its own and shares nothing. The rule then holds for every
size: no pass waits for the preparation of another matrix, and none shares its
threads. What that costs is below.

Two things were changed after the review of the pull request (atrbuteagency,
2026-12-25). `Progress` had been made an `Arc` and `Options` `Clone`, and a
caller written against 1.0.0, which gives a `Box` to `Options.progress`, did
not compile any more. And `scope.spawn` panicked in a child that may not start
a thread (`RLIMIT_NPROC` of 0), where a single call is computed all the
same.

A third thing was changed after the second review (atrbuteagency, 2026-12-26).
In a child that may start one more thread (`RLIMIT_NPROC` one above the tasks
of the real UID) the worker took the last thread, its pool could not be built,
and the item ran on that thread all the same. A forked child is given a pool
of its own on the calling thread (`without_gil`); a thread that is in no pool
asks the global pool, which a forked child inherits without its threads, and
the columns of the item waited for ever. A worker without a pool takes no item
now, and the calling thread computes what is left.

## What it costs

- **Memory.** Every prepared matrix is held, with its edges sorted, until its
  pass is done: two to three times the size of the matrix for each. 8 matrices
  g12000 in one batch took 5.76 GB at most (5,759,996 kB, `/usr/bin/time -v`,
  2026-12-25, a6000-1, 1.0.0 with this change).
- **The barrier.** No pass starts before the last matrix is prepared. On small
  matrices that is a fifth to two fifths more time: 8 matrices g1200 take 64 to
  77 ms as a batch and 52 to 54 ms as 8 processes at once. On g4000 the two are
  the same within 5 %, and on g12000 the batch is 4 to 5 % faster.

## What else was tried

- Threads inside an item as well, 8 processes with 8 threads each on
  cloud_4000: 283 to 311 ms against 241 ms with one thread each (2026-12-25,
  a6000-1, the conditions above). A batch gives every run one thread for that
  reason.
- `RAYON_NUM_THREADS` as the size of a batch: it is not read in a batch,
  because it sizes the pool of the process, which a batch does not use.

## What was measured

Whole runs of the command line, from start to exit, in milliseconds
(2026-12-25, a6000-1, Intel Xeon W-2255, 10 cores and 20 threads, the matrices
in /dev/shm, 8 files of one matrix per run, one warm-up run before each matrix,
no other program of mine, the load was 0.07 before and that of the runs after,
not the formal protocol). "8 processes" is 8 single-file runs at once, each on
a core with `taskset` and `RAYON_NUM_THREADS=1`. The thresholds are those of
the matrices. The build is 1.0.0 with this change.

| Matrix, 8 files | One after the other | Batch, `--jobs 1` | Batch, `--jobs 4` | Batch, `--jobs 8` | 8 processes |
|---|---|---|---|---|---|
| g1200, dimension 2 (3 runs) | 378, 371, 371 | 302, 299, 299 | 106, 103, 111 | 77, 69, 64 | 54, 52, 53 |
| g4000, dimension 2 (3 runs) | 8740, 8842, 8786 | 7821, 7792, 7775 | 2634, 2641, 2630 | 1639, 1651, 1666 | 1601, 1597, 1596 |
| g12000, dimension 1, modulus 47 (2 runs) | 15259, 15293 | 9341, 8260 | 4199, 4114 | 3436, 3435 | 3625, 3586 |

The bytes are the same: the bars of 8 single-file runs and those of the batch
without its `# FILE` lines have the same md5 on g1200 (dimension 2, with and
without cocycles), g2400 and g4000 (dimension 2), g12000 and Q_M1 (dimension 1,
modulus 47), and so do the single-file runs of this build and of 1.0.0 without
the change.

## What was not measured

- `ripser_batch` in Python beyond what `pytest` checks, the bytes against
  `ripser`.
- More than 8 items in a batch, and items of very different sizes in one
  batch.
- Files on a disk: the matrices were in /dev/shm.
- Other machines, and the formal protocol.

## Where

`batch`, `Batch`, `prepare_all`, `run_all`, `guarded` in `src/batch.rs`;
`Threads`, `Asked`, `ask`, `prep_threads`, `read_threads` in
`src/switches.rs`; `prepare_dense`, `prepare_sparse`, `run_prepared`,
`Prepared`, `PreparedMatrix`, `Sorted`, `Ripser::prepare`, `Ripser::compute`
in `src/engine/algorithm.rs`; `MatrixReducer::applies` in
`src/engine/reduction.rs`; `Progress` in `src/engine/mod.rs`; `ripser_batch`
in `src/python.rs` and `python/asaph/__init__.py`; `run_many` in
`src/main.rs`.