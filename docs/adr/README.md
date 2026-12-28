# Decision records

Why the engine is built the way it is: one short file for each decision, with
the reasons, what else was tried, what it costs and where it is in the code. The
code says what a thing does and what one must know to change it. A comment that
needs a reason names the record, `docs/adr/0004`.

| | Decision |
|---|---|
| [0001](0001-same-bytes.md) | Every route gives the bytes of the column reduction |
| [0002](0002-one-pass-first.md) | One pass over the edges first, columns for the rest |
| [0003](0003-labels-in-32-bits.md) | Labels of 32 bits, found by pairs of points |
| [0004](0004-edge-sweep.md) | A column goes to the edge sweep after 16 additions |
| [0005](0005-queue-of-a-column.md) | The queue of a column is our own heap, split when it is long |
| [0006](0006-apparent-pairs.md) | Apparent pairs are left out in the last dimension |
| [0007](0007-left-out.md) | What was left out of canns-lib |
| [0008](0008-wide-registers.md) | The loops over rows of bits are written for wide registers |
| [0009](0009-order-of-lengths.md) | Lengths are ordered by their bits and cleaned when they are read |
| [0010](0010-reading-the-matrix.md) | The columns read a copy of the matrix by rows, 64 candidates at a time |
| [0011](0011-packed-words.md) | Packed words, 8-byte edges with their own sort, unchecked reads |
| [0012](0012-copies-and-switches.md) | Copies of a point are left out for bars; switches are for tests |
| [0013](0013-threads-for-reading-and-sorting.md) | The lengths are read and the edges sorted on several threads |
| [0014](0014-the-program-asks-for-huge-pages.md) | The program asks for huge pages itself |
| [0015](0015-read-into-the-final-place.md) | The program reads the matrix into its final place |
| [0016](0016-cleaned-in-one-walk.md) | The lengths are cleaned in one walk |
| [0017](0017-threads-for-the-groups-of-equal-length.md) | The groups of equal length are looked at on several threads |
| [0018](0018-the-file-is-read-on-several-threads.md) | The file of lengths is read on several threads |
| [0019](0019-the-lengths-are-cleaned-on-several-threads.md) | The lengths are cleaned on several threads |
| [0020](0020-the-scatter-writes-lines-of-edges.md) | The scatter writes lines of edges without reading them first |
| [0021](0021-a-byte-a-point-for-the-labels.md) | A byte a point says whether it has a label |
| [0022](0022-a-batch-prepares-every-matrix-first.md) | A batch prepares every matrix, then runs one matrix on one thread |
| [0023](0023-wide-registers-on-arm.md) | The loops over rows of bits use NEON on aarch64 |
| [0024](0024-masks-portable-on-arm.md) | The three loops that build a mask stay portable on aarch64 |

## How to read the numbers

- If nothing else is said, a time is informal: taken on the machine of
  [benchmarks/README.md](../../benchmarks/README.md), on one thread, in one to
  five runs, often beside other programs. "Formal" means by the rules of that
  file. For numbers taken over from canns-lib, machine and threads were mostly
  not written down.
- Many numbers were measured on older engines, in which the column reduction did
  nearly everything. They say why a thing was built, not what it is worth now:
  today the columns do only what the pass over the edges does not take.
- `a6000-1` and `a6000-2` are two other machines, each with an Intel Xeon W-2255
  (10 cores, 20 threads).
- The matrices and the other programs are described in that file too. The 60
  matrices for dimension 2, 42 of them from recordings, and the 440 for dimension 1
  are its 57 and 436 and seven whose data are not published; the two of 1,600 points
  are `Q_M1` and `Rday1_M2`. holos is named at the end of [METHOD.md](../METHOD.md).
- The formal times are in benchmarks/README.md, some others in
  [WHY_FAST.md](../WHY_FAST.md) and in the comments of the first commit
  (`git show 617545c:src/...`). The rest come from the notes of the
  measurements, which are not part of this repository.
- Where nothing was measured, the record says so.

## How to add one

- Write a record if the choice could have gone another way and neither the code
  nor [METHOD.md](../METHOD.md) shows the reason. How the method works, and why
  the results are the same, belongs in METHOD.md.
- Take the next free number. Numbers are not used again. A decision that is
  given up keeps its file, with "Replaced by NNNN" under the title.
- Name files, functions and constants, not lines.
- Give every number its date and machine, and say what was not measured.
