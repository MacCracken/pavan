# Contributing to Pavan

## Workflow
1. Fork and clone. Install the Cyrius version that `cyrius.cyml` names.
2. Create a feature branch.
3. `cyrius deps --features cfd`, then write the change with its tests, and a bench for a new function.
4. A new function of numbers gets an entry in `scripts/oracle/exact.py`: its formula, its source and its inputs.
5. Run `bash scripts/gates.sh`. It needs `qemu-aarch64`, `wine`, Python 3 and MPFR, and takes two to three minutes on 16 cores.
6. Submit the PR.

`cyrius test tests/flow.tcyr` runs one suite, and `bash scripts/gates.sh build truth` the accuracy gate alone.

## Rules
- Results are held to the exact value within K = 16 ([ADR 002](docs/adr/002-accuracy-and-the-error-limit.md)). The limit is never raised.
- Results are the same bits on every target: no `f64v_dot`, `f64v_fmadd` or `f64v_axpy`.
- Physics has tests against published engineering values.
- `cyrius fmt` and `cyrius lint` are clean. No library function ends the process.
- `src/constants_data.cyr` is written by `scripts/oracle/gen.py --write`, and `dist/` by `cyrius distlib --all`. Commit both when they change.
