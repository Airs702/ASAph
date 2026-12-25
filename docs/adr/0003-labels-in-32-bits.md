# 0003. Labels of 32 bits, found by pairs of points

Decided 2026-12-22 for dimension 1 and 2026-12-23 for dimension 2.

## Decision

An edge or a triangle does not hold its values in the open classes. It holds a
label (`Code`): 25 bits name a record, a list of (class, value), and 7 bits hold
a factor. Equal lists share one record, and so do lists that differ by a factor.
The labels of edges and the rows of triangle labels are found through a hash map
of our own from pairs of points (`Pairs`).

This sets two limits: primes up to 127, and 2^25 records for each dimension
(`MAX_IDS`).

## Why

- The prototype of the pass had one bit for every class and triangle. That is
  enough modulo 2 only. A label holds a value modulo any prime up to 127. On
  usual data a larger prime costs no time: 0.048 s modulo 47 and 0.049 s modulo
  2 (formal, 60 matrices).
- When a class ends, some records change and the edges and triangles that point
  to them do not.
- Sharing pays where a large class stays open. A sphere of 2,400 points took
  10.6 s and 1.2 GB, without sharing 21.4 s and 3.2 GB (2026-12-24, one run). In
  the median of the 60 matrices it is worth a factor of 1.07
  ([WHY_FAST.md](../WHY_FAST.md)).
- Before the hash maps there were two tables of n × n that held nearly nothing.
  Without them one matrix of 1,200 points took 13.1 MB instead of 23.6, and
  85 ms instead of 92 (2026-12-23).

## What else was tried

- **One bit instead of a label** (the prototype, modulo 2). Compared with it the
  pass, run modulo 47, takes 24 % less time on the 42 matrices from recordings,
  but 13 and 18 % more on two matrices of 1,600 points, 26 % more at
  4,000 points, and 2 to 4 times as long on three public ones (2026-12-23, bars
  only). The two programs differ in more than the labels.
- **Another hash map** than `Pairs` was not tried.

## Cost

- With thousands of open classes the lists are long, and when a class ends every
  list that holds it is written anew: random distances between 175 points take
  6.9 s modulo 47 and 3.7 s modulo 2 (formal).
- The limit of 32,768 points (`MAX_POINTS`) comes from the older walk for
  dimension 1, `Walk::run`, which has a table of n × n labels: 4 GiB of address
  space there. `run_by_links` has no such table and shares the limit. If
  dimension 2 is wanted, the engine stops above 30,495 points anyway (0011).
- Not written down: why 7 bits and not 8, which would cover the primes of the
  columns and leave 2^24 records. The most records in the runs saved for
  WHY_FAST.md were 131,607. With many equal lengths and the pass forced,
  800 points came to 3.5 million (2026-12-23).

## Where

`Code`, `Labels`, `Pairs`, `MAX_IDS`, `MAX_POINTS` in `src/engine/one_pass.rs`;
`Sheet` in `src/engine/stars.rs`.
