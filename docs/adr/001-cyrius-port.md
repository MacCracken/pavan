# 001 — pavan is a Cyrius library

## Status: Accepted (2026-12-22), amended on 2026-12-23

The amendments, for 2.0.1: what a refusal leaves, what a success promises, `#must_use`, records that own lists, the sign of a NaN, how the linear systems are
solved, and what pravash is for. The decision is as it was.

## Context

pavan 1.1.1 is a Rust crate of 8971 lines, and AGNOS's libraries are moving to Cyrius. The port's purpose is accuracy: the crate says which features there
are, and where its results differ from the accurate ones, the accurate ones win ([ADR 002](002-accuracy-and-the-error-limit.md)).

## Decision

**Every feature of 1.1.1 is carried over**: 16 modules, the `soorat-compat` and `logging` features, the `cfd` feature, and the tests, benches and example. The
Rust tree stays in `rust-old/`, unchanged, until the maintainer removes it.

**Shape**
- Names are the crate's with a prefix: `atmosphere::standard_density` is `pavan_standard_density`, `NacaProfile` is `PavanNacaProfile`.
- A function of numbers returns its number. One that can refuse returns a code, `PAVAN_ERR_NONE` or one of the crate's errors, writes its result through a
  pointer, and gives the reason in a `*PavanError`, or nothing for 0. One that can only run out of memory, and a `_to_json`, has the code alone.
- A refusal leaves the result as it was. The exceptions are a section's points, a lattice and a flow field, which are left empty, and the functions that make or
  run a simulation. The comment of each says so.
- A success is not a promise of finite numbers. A function refuses a result past the f64s where its comment has `PAVAN_ERR_COMPUTATION` for it; every other
  returns its formula's own infinity or NaN.
- The code of a function that can refuse is `#must_use`: one that is dropped is a compiler warning, as Rust's `Result` is.
- A `Vec` is a `PavanBuf`, which the caller frees. Memory that is refused is `PAVAN_ERR_OUT_OF_MEMORY`; Rust aborts the process. A record that owns lists has no
  copy, where Rust has `Clone`.
- JSON is written byte for byte as serde_json writes it. A number is read as the nearest f64, which serde_json's was not always.
- `soorat-compat` is always built. `logging` is `-D PAVAN_LOGGING`. `cfd` is a bundle of its own, `dist/pavan-cfd.cyr`, which needs pravash 2.0.1 for the grid
  that a flow is shown in; the core needs the stdlib only.

**Models that 1.1.1 documents as simplified are ported as they are.** The [roadmap](../development/roadmap.md#better-models) lists better ones. The CFD is the
exception: the grid that it stood on could not be made accurate, and it has a solver of pavan's own ([ADR 003](003-a-laminar-solver-for-the-cfd.md)).

**The bits are the same on x86-64, aarch64 and Windows**, but for the sign and payload of a NaN, which are the processor's. Only operations that round once and
the correctly rounded functions of the stdlib are used. The vector `f64v_dot`, `f64v_fmadd` and `f64v_axpy` round differently on aarch64 and are not.

## Consequences

- Results differ from 1.1.1's wherever 1.1.1 was not accurate. [Each kind of difference is listed](../development/conflicts.md) with both values, and each
  function with how far either was off at worst.
- It is slower than Rust: a typical function takes 9 times as long, the panel method 6 to 9 times, the vortex lattice 4 to 8 times and a CFD step, which is of
  another model, 4 times ([benchmarks](../benchmarks.md)). Correctly rounded functions, sums that carry their error and numbers of any size cost time.
- hisab is no longer a dependency. The panel and lattice systems are factored row by row in `src/linsolve.cyr`, to the bits of the stdlib's `ganita`, and
  refined with residuals summed in pairs of f64s. The matrices and solutions of both methods are such pairs themselves.
