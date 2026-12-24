# Contributing to Pavan

## Workflow
1. Fork and clone. Install the Cyrius version that `cyrius.cyml` names.
2. Create a feature branch.
3. `cyrius deps --features cfd,physics`, then write the change with its tests, and a bench for a new function.
4. A new public function gets an entry in `scripts/oracle/exact.py`, with its formula, its source and its inputs, and a
   number in `tests/truth_code.cyr`; or, where no exact value exists, a line in `NO_SPEC` with the reason. A suite runs it, and
   the fuzz harness calls it: its arguments go into `KINDS` of `tests/pavan.fcyr`. The gate names one that lacks any of these.
5. Run `bash scripts/gates.sh`. It needs `qemu-aarch64`, `wine`, Python 3 and MPFR, and takes five to fifteen minutes on
   16 cores that other programs use too.
6. Submit the PR.

`cyrius test tests/flow.tcyr` runs one suite. `bash scripts/gates.sh truth` runs the accuracy gate alone, `test-flow` one
suite on the three targets, and `fuzz` the harness: a step's name, or its beginning, with the builds that it needs.

## Rules
- Results are held to the exact value within K = 16 ([ADR 002](docs/adr/002-accuracy-and-the-error-limit.md)). The limit is never raised.
- Results are the same bits on every target, but for the sign and payload of a NaN: no `f64v_dot`, `f64v_fmadd` or `f64v_axpy`.
- A public function is `#must_use`, unless it cannot refuse and returns 0, or is `pavan_error_set` or `pavan_log_init`. The gate's step
  `results` looks at that.
- Physics has tests against published engineering values.
- `cyrius fmt` and `cyrius lint` are clean. No library function ends the process.
- `src/constants_data.cyr` is written by `scripts/oracle/gen.py --write`, and `dist/` by `cyrius distlib --all`. Commit both when they change.
  `distlib --all` ends with an error about `pavan-cfd.cyr` and `pavan-physics.cyr`, which cannot stand alone; `cyrius distlib
  --check` has to call every bundle `current`. `scripts/version-bump.sh X.Y.Z` does both and sets the version everywhere.
