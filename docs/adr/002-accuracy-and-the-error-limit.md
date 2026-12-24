# 002 — Accuracy is measured against exact values, with one limit

## Status: Accepted (2026-12-22), amended on 2026-12-23

The amendments, for 2.0.1: every row is judged, to the ends of the f64s, over every magnitude that a function takes; every public function has an exact value or
a reason for having none; and the CFD is held to published solutions. The decision, the figure and the limit are as they were.

## Context

A test against another implementation's output shows agreement, not accuracy: both may be wrong. And a limit chosen for each function drifts to whatever the
function happens to reach.

## Decision

**The truth is exact mathematics and cited sources.** `scripts/oracle/exact.py` holds each function's formula and evaluates it with MPFR at 400 bits;
`scripts/oracle/sources.py` holds each constant with its source, mostly the U.S. Standard Atmosphere, 1976. No implementation's output is a reference, neither
Rust's nor pavan's.
- Where a standard prints a rounded value of something that its primary constants fix, the exact quotient is the truth: R = p₀/(ρ₀T₀) = 287.052874247…, not the
  printed 287.05287.
- Where 400 bits do not hold a formula, because it cancels at an extreme input, `exact.py` uses an identity, or more bits, and says which.

**One figure for every function**

    figure = |got − exact| / (one ulp of the exact value + spread)

The spread is how far the exact value moves when each input moves by half an ulp, summed over the inputs. An input is itself a rounded number, so no function
can know its result better than that. A result that is defined by other results the program returned, such as the moment a trim leaves over, is measured in ulps
alone: those are its inputs, exactly.

**One limit, K = 16, never raised.** A function over it is made more accurate. The worst today is `compute_thrust_propeller` at 3.81; 107 of
the 115 tables of rows, which cover 113 functions, are below 3.

**What each kind of result is measured against**
- A function of numbers: its formula.
- A constant that a model derives, such as Blasius's 4.90999 and 0.66411: the solution of the equation it comes from, not a rounded figure in a textbook.
- The panel method and the vortex lattice: the exact solution of their discrete equations, which for the panel method include the closed trailing edge. How well
  those equations describe a wing is the model's matter. That they tend to the right flow as panels are added is not, and `tests/solvers.tcyr` holds them to it
  apart: against a circle, two mapped sections with their exact lift and moment, the limits of another panel method, Hough's rectangular wing and DeYoung's
  slender V-shaped one.
- The CFD: there is no exact solution to compare with. It is held to published solutions of the same flow ([ADR 003](003-a-laminar-solver-for-the-cfd.md)), to
  what it must satisfy (mass, momentum, symmetry, a stream that stays), to its terms worked out by hand, and to the same bits on every target.

**The gate** (`scripts/oracle/truth.py`, run by `scripts/gates.sh`) draws about 132,000 values from fixed seeds: ordinary
inputs, extreme ones and the places where a formula cancels. The program's output has to be the same bytes from the three targets, and within K.
- The force on a rigid body takes 24 numbers. Its rows have each of them at a magnitude of its own too, in a body turned any way and spinning. What it adds up
  is a polynomial in those numbers, so `exact.py` takes as many bits as the longest product has: with 400 it was itself wrong for such a row.
- Rows cover every magnitude that a function accepts, with zeros and subnormals. A share of them is chosen so that the result, or a product on the way to it,
  lies next to an end of the f64s: the result has to be right there all the same. γ goes from 1 to the greatest f64.
- Half an ulp of an input may take a result through ∞, as it does for `pavan_oblique_shock_mach` at a large angle with β − θ next to a multiple of π. The
  spread, from the two ends alone, does not show that, and is small. The result has to be right there all the same, and rows are drawn there.
- An infinity stands for the least number past the f64s. It is right for a result past them, and an error for any other. Below 2^−1022 one ulp is 2^−1074.
- A figure that is not a number fails, and so does an exact value that is not one, unless the entry says that a NaN is the answer.
- Of a NaN only that it is one is promised. The sign bit of one that the processor makes, of ∞ · 0, ∞ − ∞ or 0/0, is set on x86-64 and Windows and clear on
  aarch64, and where a caller gives two, one of them signalling, the payload may come from either. No other result differs, no text that pavan writes shows
  it, and no row of the gate ends in such a NaN.
- At an edge of a function's domain the spread is taken from the side that has a value.
- An exact value that is the root of an equation counts when the equation, worked out with twice the bits, changes sign within 2^−200 of it.

## Consequences

- A new function needs an entry before it is done: its exact value in `exact.py`, or a line in `NO_SPEC` there with the reason why it has none. `truth.py`
  compares both with `src/` and `tests/truth_code.cyr` before it judges anything.
- A gas has a γ of at least 1. Below it the inverse functions refuse, the others check nothing, and the gate draws no values. The inverses need more than 1.
- The rows that are most of the table are far from what an aircraft meets. A count of values past the limit says how far a function can be trusted, and not how
  often it is wrong in use.
- The gate needs Python 3 and MPFR. Its accuracy step takes about five minutes on 16 cores that the other steps use too.
