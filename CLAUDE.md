# Working on ASAph

Persistent cohomology of Vietoris-Rips filtrations, taken out of canns-lib.
README.md says how to build and test, docs/METHOD.md how it works.

- **Results never change.** Bars, cocycles, their order and their bytes stay
  what the column reduction gives (`ASAPH_ONE_PASS_H1=0`), and that is what
  canns-lib 0.12.0 gives. tests/test_routes.py checks the first; before a
  change of the engine lands, compare with 0.12.0 on real matrices too.
- **Building, testing and timing run on the server**, not on the laptop.
  Use a folder of your own there and leave other processes alone.
- **Nothing is published or made public** without the owner's word. The remote is
  a private repository, and it stays private.
- **Do not take code from giotto-ph**: it is AGPL. When a step follows another
  program, name it in docs/METHOD.md and, if its licence asks for it, in NOTICE.
- Before a commit: `cargo fmt`, `cargo test`, `pytest`, and
  `cargo clippy --all-targets --features python -- -D warnings`.
- A change removes what it makes unused. A new switch needs a reason, a line in
  README.md and a case in tests/test_routes.py.
- Say of every timing on which machine, how many runs, whether other programs
  were running, and whether it is the formal protocol of benchmarks/README.md.
