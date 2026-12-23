# 002 — Accuracy is measured against exact values, with one limit

## Status: Accepted (2026-12-22)

## Context

A test against another implementation's output shows agreement, not accuracy: both may be wrong. And a limit chosen for each function drifts to whatever the
function happens to reach.

## Decision

**The truth is exact mathematics and cited sources.** `scripts/oracle/exact.py` holds each function's formula and evaluates it with MPFR at 400 bits;
`scripts/oracle/sources.py` holds each constant with its source, mostly the U.S. Standard Atmosphere, 1976. No implementation's output is a reference, neither
Rust's nor pavan's.

**One figure for every function**

    figure = |got − exact| / (one ulp of the exact value + spread)

The spread is how far the exact value moves when each input moves by half an ulp, summed over the inputs. An input is itself a rounded number, so no function
can know its result better than that.

**One limit, K = 16, never raised.** A function over it is made more accurate. The worst today is the vortex lattice at 11.0; 73 of the 83 are below 3.

**What each kind of result is measured against**
- A function of numbers: its formula.
- A constant that a model derives, such as Blasius's 4.90999 and 0.66411: the solution of the equation it comes from, not a rounded figure in a textbook.
- The panel method and the vortex lattice: the exact solution of their discrete equations. How well those equations describe a wing is the model's matter.
- The CFD: there is no exact solution to compare with. It is held to what it must satisfy (mass flow, symmetry, no flow in the body), to 1.1.1's
  results, and to the same bits on every target.

**The gate** (`scripts/oracle/truth.py`, run by `scripts/gates.sh`) draws about 31,000 values from fixed seeds: ordinary inputs, extreme ones and the places
where a formula cancels. The program's output has to be the same bytes from the three targets, and within K.

## Consequences

- Rows whose exact result is above 2^1000 or below 2^-960 are not judged: intermediate results overflow there, and nothing in aerodynamics is that large.
- A new function needs an entry in `exact.py` before it is done.
- The gate needs Python 3 and MPFR, and takes about a minute on 16 cores.
