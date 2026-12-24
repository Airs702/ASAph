# 0007. What was left out of canns-lib

Decided 2026-12-23, when the engine became a project of its own.

## Decision

The engine began as a copy of canns-lib 0.12.0 in which our changes of December
2026 (0002, 0004 to 0006) were already made. These parts are not here:

| Part | What it was worth there | Why it is gone |
|---|---|---|
| The GPU looks for apparent pairs | 290 million columns in 0.19 s on an NVIDIA A100 instead of 12 to 15.5 on 16 threads; 0.245 s to start the device | These columns are no longer made (0006), and a run on 1,200 points now usually takes less than the start |
| The GPU lists the columns | 287 million in 0.10 s instead of about 12.3 | The same columns |
| Table of pivots in many parts, filled by all threads | a run of 51 s took 39 | It was for the pivots of the same columns |
| Allocator for large pages | a run of 119 s took 96 | It was for the 13 GB table of pivots. README.md says how to get large pages without it |
| mimalloc | "small", no number | It crashed on a new macOS (kernel 25.5), so canns-lib had it off already |
| Reduction by threads without locks | dimension 1, modulo 2, no cocycles; 30 times slower than one thread (another comment says 123) | It was slow and off by default. With cocycles the result would depend on the order of the threads (0001) |
| Sorted list instead of the hash map of pivots | a run of 59 s took 85 | Used by nothing |
| Modules for simulated movement in space, for shuffles and for the analysis of recordings | – | Not cohomology |
| Switches and features of cargo for measurements | – | They went with the code they switched |

The numbers are from canns-lib, mostly from one matrix of 1,200 points, on up to
16 threads and in part with a GPU, and informal. The reasons were not written
down at the time. The table gives what the notes from before and after say.

## What this leaves open

Dimensions above 2, and whatever else the pass does not take (0002), are reduced
on one thread. Before the last dimension all columns are still made, and their
pivots go into one hash map, one after the other. The table in many parts was
not used there either, because the assembly of the next dimension reads the map.
None of this was measured since. Whoever wants dimension 3 to be fast can begin
here.

## Do not try again without a new idea

- **Table of pivots built on the GPU**: did not end within 12 minutes.
- **A Bloom filter, a narrower entry, key and value side by side** for the table
  of pivots: 3 % slower, no effect, 13 % slower.
- **Threads without locks for the columns**: in a small simulation 35 of 2,224
  bars of random distances came with a cocycle of another class (2026-12-19).

## Where

The old code: `git show 617545c` (the first commit) for what came along at
first, and the repository of canns-lib. [CHANGELOG.md](../../CHANGELOG.md),
"Left out".
