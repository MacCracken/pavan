# Security Policy

## Supported Versions
| Version | Supported |
|---------|-----------|
| 2.1.x   | Yes       |
| 2.0.x   | Yes       |
| 1.1.x (the Rust crate) | No |
| < 1.1   | No        |

## Scope
Pavan is a computation library with no network access and no file I/O. With `PAVAN_LOGGING` it reads the
environment variable `PAVAN_LOG`. Cyrius has no borrow checker, so memory errors count: reads or writes
outside a buffer, use after free, crashes, leaks, and hangs or allocations that the sizes asked for do not
explain, reachable from public functions or from JSON, and silently wrong results.

### Sizes from outside
Memory and time grow with the counts that a caller or a document passes, and the library does not know how much
a program can spare:

- A simulation takes some 80 bytes for each cell of its grid and 460 for each of the solver's own, of which there are
  some 5,700 at the least. 200 × 100 takes 8 MB, 1000 × 500 116 MB, 2000 × 200 290 MB and 3000 × 20 550 MB: the solver's
  cells go with the square of `grid_nx`, almost whatever `grid_ny` is: 0.12 to 0.18 of that square from 1000 columns on
  for a section 12 % thick, and 0.19 at 1000 × 500 for one of 24 %. A stream steeper than some 20° or slower than Re 8
  takes more of them, up to 2.3 times as many at 200 × 100 and 1.07 times at 5800 columns. The most is 3.3 GB.
  `pavan_airfoil_cfd_new` refuses more than 2^24 cells, more than 2^22 of the solver's, and more than 100,000
  `surface_points` or `pressure_iterations`.
- The time of a step goes with the solver's cells: on an idle core some 0.035 s for 200 × 100 and 6 s for 3000 × 20. It
  goes with `dt` too: a long one is divided into up to 256 of the solver's steps, where the automatic one is two at the
  most, and `pavan_airfoil_cfd_new` refuses a longer one.
- `pavan_vlm_generate_panels` takes 216 bytes for each panel, also for more than the solver accepts.
- The solvers refuse more than `PAVAN_MAX_PANELS` and `PAVAN_MAX_VLM_PANELS` panels. Up to there their time
  grows with the third power of the number of panels, to some 10 s, and their memory with the second, to 680 and 101 MB.
- A force on a rigid body, `dist/pavan-physics.cyr`, takes some 9 µs a surface for the numbers of a flight.
  Where they cancel it is worked out in whole numbers of as many digits as it takes: some 30 µs in a flight, and up to
  some 15 ms for numbers from both ends of the f64s side by side.
- A JSON document is read into memory of up to 40 times its own length. For that the reader asks the system for up to
  100 times the length, and 4 KB at the least. A deeply nested one needs up to 130 KB of stack.

A program that takes such numbers from outside compares them with limits of its own first: the length of a
document, `grid_nx` by itself, `grid_nx` times `grid_ny`, `dt`, the number of steps, and
`pavan_wing_total_panels` with `PAVAN_MAX_VLM_PANELS`.

### Fuzzing
`cyrius fuzz --poison=ab --bounds` runs `tests/pavan.fcyr`. It calls every public function except
`pavan_log_init`, which only a build with `PAVAN_LOGGING` has. The functions get numbers of every kind, and counts
that are negative, zero, small or far too great. Those that fill a list, a record or a text, that write or read JSON,
or that say why they refuse also get memory that runs out at any of their allocations. Every JSON reader gets damaged
documents. `scripts/gates.sh` fails when a public function is not called.

It finds crashes, indexes outside an array, writes outside a block or after its free, blocks that are never freed, a
refusal that is not named or that changes what it should leave, results that differ between two calls, and results
that depend on bytes of a block or of the stack that nobody wrote.

It does not find a wrong value: the accuracy gate and the suites hold those. Nor does it find a read past the end
of a list that stays inside allocated memory, or a fault that needs more than its small cases: up to 22 panels of a
section, 12 of a wing with both its halves, 30 by 16 cells, and documents of under 2,000 bytes.

## Reporting
Report vulnerabilities privately through the repository's GitHub security advisories
("Report a vulnerability"), not in public issues.
