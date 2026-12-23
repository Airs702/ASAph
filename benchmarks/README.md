# Timings

The formal timing of this engine is still to come. What is here is its protocol
and its scripts.

## Protocol

- The same matrices for every program, one process at a time on an otherwise
  quiet machine, the programs taking turns. A cell is measured again if other
  processes used more than one core meanwhile, at most three times.
- Three repetitions; the tables show medians. At most 600 s for one matrix.
- Libraries for Python are timed around the call, with coefficients modulo 47.
  In dimension 1 the first matrix of a process is run once before the clock
  starts.
- Programs are timed from their start to their exit, so reading the matrix and
  printing the bars count. RedZeD reports its own time, without reading.
- The bars of all programs are compared.

## Matrices

- 440 for dimension 1 and 60 for dimension 2 from neural recordings, about
  1,200 points each, and larger ones with up to 12,000 points from one of the
  recordings. They are not part of this repository.
- Public ones, made by `prep_public.py`: the families of section 5 of the
  RedZeD paper (arXiv 2606.06310). Five of them are downloads from
  ripser-benchmark and PH-roadmap on GitHub, the others are drawn with seed 0.

## Scripts

- `formal.py`: one set of matrices, all programs. Its paths are those of the
  machine it ran on.
- `runone.c`: runs a program once and reports its wall time and peak memory.
- `prep_public.py`: the public matrices.
