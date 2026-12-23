# 001 — pavan is a Cyrius library

## Status: Accepted (2026-12-22)

## Context

pavan 1.1.1 is a Rust crate of 8971 lines, and AGNOS's libraries are moving to Cyrius. The port's purpose is accuracy: the crate says which features there
are, and where its results differ from the accurate ones, the accurate ones win ([ADR 002](002-accuracy-and-the-error-limit.md)).

## Decision

**Every feature of 1.1.1 is carried over**: 16 modules, the `soorat-compat` and `logging` features, the `cfd` feature on pravash, and the tests, benches and
example. The Rust tree stays in `rust-old/`, unchanged, until the maintainer removes it.

**Shape**
- Names are the crate's with a prefix: `atmosphere::standard_density` is `pavan_standard_density`, `NacaProfile` is `PavanNacaProfile`.
- A function of numbers returns its number. One that can refuse returns a code, `PAVAN_ERR_NONE` or one of the crate's errors, writes its result through a
  pointer, and gives the reason in a `*PavanError`, or nothing for 0. A refusal leaves the result as it was.
- A `Vec` is a `PavanBuf`, which the caller frees. Memory that is refused is `PAVAN_ERR_OUT_OF_MEMORY`; Rust aborts the process.
- JSON is byte for byte serde_json's.
- `soorat-compat` is always built. `logging` is `-D PAVAN_LOGGING`. `cfd` is a bundle of its own, `dist/pavan-cfd.cyr`, which needs pravash 2.0.1; the
  core needs the stdlib only.

**Models that 1.1.1 documents as simplified are ported as they are.** The [roadmap](../development/roadmap.md#better-models) lists better ones.

**The bits are the same on x86-64, aarch64 and Windows.** Only operations that round once and the correctly rounded functions of the stdlib are used. The
vector `f64v_dot`, `f64v_fmadd` and `f64v_axpy` round differently on aarch64 and are not.

## Consequences

- Results differ from 1.1.1's wherever 1.1.1 was not accurate. [Each difference is listed](../development/conflicts.md) with both values.
- It is slower: a typical function takes 10 times as long as in Rust, the panel method 5 to 8, the vortex lattice 9 to 15 and a CFD step 1.7
  ([benchmarks](../benchmarks.md)). Correctly rounded functions and sums that carry their error cost time.
- hisab is no longer a dependency. The panel and lattice systems are factored by the stdlib's `ganita` and refined with residuals summed in pairs of f64s
  (`src/linsolve.cyr`).
