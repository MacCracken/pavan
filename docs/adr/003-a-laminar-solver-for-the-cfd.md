# 003 — A laminar solver for the CFD

## Status: Accepted (2026-12-23)

## Context

1.1.1's CFD, and 2.0.0's with it, stepped pravash's grid and then corrected the flow for the airfoil. Its lift was about half of the inviscid one, which the
documents put down to an effective Reynolds number of about 100, and nobody had compared it with a published flow. For NACA 0012 at Reynolds numbers where
laminar solutions are published, the lift at an angle is 18 to 42 % too high, and the drag from 17 % too low to 60 % too high. The causes, measured one by one:

- The body was made of whole cells of the caller's grid, 20 to the chord: a staircase that the air slips along, with nothing at the true surface to stop it.
- Semi-Lagrangian advection on that grid acts as a viscosity of about V·dx.
- The projection after it left 70 % of the divergence that it was to remove, and the forces depended on what was left.
- The drag was a balance on a box half a chord from the section, and 26 % more on a larger box. The domain was periodic, and a low grid was a channel.
- The section had its middle on a row, which an even number of rows does not have: lift at 0°, and other forces at −5° than at 5°.

[ADR 002](002-accuracy-and-the-error-limit.md) says that accuracy decides. The features, the functions and the settings had to stay.

## Decision

**pavan solves the flow itself, in `src/cfd.cyr`.** pravash's `PvFluidGrid` is what the result is shown in, and its solver does not run.

- **The equations**: laminar and incompressible, at the Reynolds number of the stream and the chord. There is no turbulence model.
- **The grid**: finite volumes, with the pressure at the middle of a cell and each velocity on a face. The section cuts the cells: areas, volumes and distances
  to the wall are those of its outline. The cells are a quarter of the caller's beside it and a fifth wider each one outward.
- **The room**: the air goes on for 5 chords ahead of the section, over and under it and 8 behind it, or as far as the caller's grid shows where that is more.
  Two streams have more: one steeper than some 20° (a cosine below 0.94) or from behind has 40 chords on every side, and one slower than Re 8 has 40/Re of
  them, up to 1000.
- **The step**: the second-order backward formula. Upwind and viscous terms are implicit. The rest of Koren's limited third-order scheme is taken from the
  present velocities, and once more from those that come out. The stream crosses two cells at the most in one step, and viscosity spreads over four squares of a
  cell's width at the most.
- **The caller's timestep** is made of up to 256 of those, which is 128 of the caller's cells. A longer one is refused, and the message says how long it may be.
- **The pressure**: one symmetric Poisson problem, by conjugate gradients with a multigrid V-cycle smoothed line by line, to 1e-6 of the stream's flow through a
  cell's side.
- **The far field**: the rim has the stream, what the vorticity in the flow adds to it there, and the displacement of the wake. The outlet's pressure is
  Bernoulli's.
- **The forces** are the pressure and the friction on the surface. What the section is pushed with is what the stream loses.

**It is held to published solutions.** NACA 0012 on the default grid, 20 cells to the chord, settled:

| Re | α | C_l 2.0.0 | C_l now | C_l published | C_d 2.0.0 | C_d now | C_d published |
|---:|---:|---:|---:|---|---:|---:|---|
| 100 | 0° | −0.001 | 0.000 | 0 | 0.343 | 0.415 | 0.412 to 0.416 [1, 2] |
| 100 | 5° | 0.374 | 0.268 | 0.265 to 0.272 [1, 2] | 0.366 | 0.425 | 0.422 to 0.423 [1, 2] |
| 500 | 0° | −0.001 | 0.000 | 0 | 0.174 | 0.172 | 0.170 to 0.178 [1, 2, 3, 7] |
| 500 | 5° | 0.365 | 0.268 | 0.256 to 0.268 [1, 2] | 0.209 | 0.181 | 0.178 [1, 2] |
| 500 | 10° | 0.570 | 0.420 | 0.408 to 0.431 [1, 2] | 0.294 | 0.207 | 0.200 to 0.203 [1, 2] |
| 1000 | 0° | −0.001 | 0.000 | 0 | 0.142 | 0.119 | 0.119 to 0.120 [4, 5] |
| 1000 | 5° | 0.352 | 0.245 | 0.231 to 0.248 [4, 5] | 0.179 | 0.127 | 0.128 [4, 5] |
| 1000 | 10°, mean | 0.497 | 0.409 | 0.397 to 0.421 [4, 8, 9] | 0.268 | 0.169 | 0.165 to 0.167 [4, 8, 9] |

A flat plate has C_d 0.3564, 0.1604, 0.1278 and 0.0963 at Re 100, 400, 600 and 1000, beside McLachlan's 0.3553, 0.1607, 0.1281 and 0.0967 [6].
`tests/cfd.tcyr` holds a grid of half as many cells to 3 % of the published range at Re 100, 500 and 1000.

A flat plate in a steep and slow stream, on the default grid, settled:

| Re | α | C_l 2.0.0 | C_l now | C_l published [1] | C_d 2.0.0 | C_d now | C_d published [1] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 30° | 1.752 | 1.182 | 1.172 | 1.419 | 1.337 | 1.335 |
| 20 | 60° | 1.557 | 0.826 | 0.817 | 2.877 | 1.904 | 1.891 |
| 5 | 60° | 2.744 | 1.101 | 1.078 | 4.812 | 3.530 | 3.492 |

Along a stream of Re 0.1 the plate's C_d is 45.5, and Oseen's equations have 45.7 [10]. Square to a stream of Re 100 its C_d settles at
2.30 after some 120 chords, with half as many cells to the chord too. A calculation of the audit's own by another method, vorticity on a conformal map without
edges, has 2.32; others have 2.42 to 2.65 [11]. `tests/cfd_parts.tcyr` holds the plate at Re 20 and 60°, on half as many cells and after 24 chords, to 3 % of
the published values.

What the settings do to the result at 5°, from the default grid's:

| | Re 100 | Re 500 | Re 1000 |
|---|---|---|---|
| Half as many cells to the chord | C_l −0.5 %, C_d −0.2 % | −1.8 %, −0.2 % | −7.8 %, +1.0 % |
| Twice as many | +0.3 %, +0.1 % | +0.1 %, +0.1 % | +1.3 %, +0.0 % |
| 40 chords of air around it | −0.7 %, −0.2 % | −0.4 %, −0.1 % | −0.3 %, −0.1 % |
| The far field's part left out | +2.8 %, +2.6 % | +1.4 %, +1.3 % | +1.1 %, +1.1 % |

How much air a steep or slow stream needs: C_l and C_d with 10 cells to the chord. At Re 100 and 1000 they are means of the second half of 120 to 160 chords; at
Re 20 the flow is steady, after 40 to 60.

| Section | Re | α | 5 chords, 8 behind | 40 on every side | 100 |
|---|---:|---:|---|---|---|
| NACA 0012 | 1000 | 20° | 0.916, 0.448 | 0.919, 0.449 | 0.919, 0.450 |
| | 1000 | 25° | 1.034, 0.607 | 1.034, 0.605 | 1.035, 0.606 |
| | 1000 | 30° | 1.068, 0.751 | 1.174, 0.802 | 1.178, 0.805 |
| | 1000 | 45° | 1.741, 1.883 | 1.577, 1.724 | 1.607, 1.748 |
| | 1000 | 60° | 1.614, 2.864 | 1.232, 2.223 | 1.253, 2.240 |
| | 1000 | 90° | 0.154, 4.277 | 0.072, 2.511 | 0.076, 2.542 |
| | 100 | 60° | 0.993, 1.848 | 0.919, 1.723 | 0.922, 1.727 |
| | 100 | 90° | 0.154, 2.781 | 0.099, 2.190 | 0.097, 2.172 |
| Flat plate | 100 | 90° | 0.009, 3.161 | 0.002, 2.377 | 0.000, 2.348 |
| | 20 | 60° | 0.908, 2.060 | 0.820, 1.893 | 0.823, 1.901 |

The right edge alone lets the air out. The others set its speed, and a wake that reaches one is held back there. A slow stream feels the section as far as some
chords over Re: with 5 chords the C_d of a plate at Re 0.1 is 79 % too high.

How long a step of the solver's may be, at 5° for a flow that settles: C_l after 40 chords, 60 on the coarser grid, and its range where it goes on changing.
Two cells is the longest that settles with a margin on both grids.

| Cells crossed in a step | 1 | 2, as it is | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|
| Default grid, Re 100 | 0.268 | 0.268 | 0.268 | 0.268 | 0.269 | 0.269 |
| Re 500 | 0.268 | 0.268 | 0.268 | 0.268 | 0.268 | 0.268 |
| Re 1000 | 0.245 | 0.245 | 0.245 | 0.245 | 0.245 to 0.251 | 0.253 to 0.288 |
| Half as many cells to the chord, Re 1000 | 0.226 | 0.226 | 0.225 to 0.226 | 0.230 to 0.254 | 0.236 to 0.284 | |

What the third-order part is taken from decides the order in time. The first column is C_l at Re 500 and 5° half a chord after the start, in 10, 20, 40 and 80
steps on half as many cells to the chord; the second, how much less each halving changes it than the one before.

| | After the start | Change of a halving over the next | Mean C_l at Re 1000 and 10°, and with half the solver's step | 20 m/s and 5°, settled |
|---|---|---|---|---|
| The present velocities | 0.2955, 0.3013, 0.3033, 0.3040 | 2.9, 2.9: first order | 0.418, 0.407 | 0.504 |
| Those expected, on the line through the last two | 0.2951, 0.3022, 0.3038, 0.3043 | 4.3, 3.7 | 0.411, 0.403 | wavers from 0.469 to 0.492 |
| The present ones, then those found, as it is | 0.2935, 0.3021, 0.3038, 0.3042 | 4.9, 4.0: second order | 0.409, 0.402 | 0.504 |

**What was tried or weighed, and not taken**

- *Repair the flow on pravash's grid*: friction at the true wall, conservative third-order advection, a balanced projection. Built and measured: C_l 0.297,
  0.273 and 0.219 and C_d 0.433, 0.185 and 0.136 at 5° and Re 100, 500 and 1000. Better than 2.0.0, and still 2 to 9 % outside the published range, because the
  caller's square cells are too coarse at the nose.
- *A grid fitted to the chord*, half of all columns along it. Built and measured by itself, it agrees with the one chosen to 1 %: C_l 0.269, 0.266 and 0.244,
  C_d 0.424, 0.180 and 0.126. A step takes six times as long, or more. Two methods on two grids that agree are the best evidence there is for both.
- *MacCormack or BFECC advection in pravash*, as the roadmap had it: it raised the lift further from the published values, since the wall was the larger error.
- *Longer steps of the solver's for a long timestep*: at Re 500 and 5° a timestep of 30 chords gave a C_l of 0.33 to 0.42 and one of 50 chords 10^16, as a
  success. *More steps than 256* would be right at any length, but one call could then take minutes on the default grid and hours on a large one.
- *Say what it is and leave it*: a coefficient that is a third too high is worse than none.

## Consequences

- Every number of a simulation differs from 1.1.1's and 2.0.0's ([both values](../development/conflicts.md#cfd)).
- **At a Reynolds number of flight it gives a picture and no design numbers.** The boundary layer is thinner than a cell and does not turn turbulent. At 20 m/s,
  Re 1.4 million, and 5° C_l settles at 0.50 and C_d at 0.011, and on a grid twice as fine at 0.54 and 0.0065. At 10° the flow separates, and C_l swings between
  0.7 and 1.9. [The roadmap](../development/roadmap.md#better-models) has what it would take.
- A settled flow does not depend on the timestep. One that changes has an error of the second order in the solver's own step: at Re 1000 and 10°, where
  vortices are shed, the mean C_l is 0.409, 0.402 with half that step and about 0.400 with none; at Re 5000 and 5° it is 0.186, and 0.173 with half. The
  automatic timestep is two of the solver's there, so half a step of the solver's is a quarter of the automatic one, and `dt` of half of it changes nothing.
- A section without camber has a C_l of 0 at 0°, within 2e-5. Mirror images have mirrored forces, to the last bit.
- A timestep in which the stream crosses more than 128 cells, or longer than 64 dx²/ν, is refused; 1.1.1 and 2.0.0 took it.
- A grid has at most 2^24 cells, and fewer where the solver would need more than 2^22 of its own: from some 5700 columns on for a section 12 % thick, and
  from some 5200 for one of 24 %. `pressure_iterations` is at most 100,000.
- `pressure_iterations` is no longer what the result depends on: the solve ends at its tolerance. `init_from_panel` only shows a pressure, until the next step.
- A settled step with the default settings takes 31 ms, where 2.0.0's took 47. The first step of a small grid without multigrid takes 33 ms and not 11, and
  making that simulation 3.6 ms and not 0.4.
- A step costs what the solver's grid costs, however small the caller's is. In a steep stream it costs 1.6 to 1.8 times as much on grids of up to
  200 × 100.
- pravash is needed for one record, its grid.

## References

[1] Zhdanko and Kolomenskiy, arXiv 2605.19468, figure 5. [2] Srinath and Mittal, Int. J. Numer. Methods Fluids 61 (2009) 355, as plotted in [1]; its lift starts
from 0.01 to 0.015 at 0° there, which is taken off here. [3] Lockard, Luo and Singer, NASA/CR-2000-210550, table 5.1. [4] Di Ilio et al., arXiv 2006.10487,
table 1 and figures 10 and 11, with the points of others. [5] Kurtulus, Int. J. Micro Air Vehicles 7 (2015) 301. [6] McLachlan, Phys. Fluids A 3 (1991) 341,
table I. [7] Cui et al., arXiv 1901.08766, section 3.5. [8] Kurtulus, J. Appl. Fluid Mech. 15 (2022) 723, table 1. [9] Sudarsana, Singh and Sareen, arXiv
2507.23564, table 3, for what it quotes. [10] Miyagi, J. Phys. Soc. Japan 19 (1964) 1063, as in [1]. [11] Göktepeli, Firat Univ. J. Exp. Comput. Eng. 4
(2025) 545: 2.42; Charnyi et al., arXiv 1605.09763, table 2: 2.65, between walls 20 chords apart, and Saha's 2.43 and 2.60, which it quotes. For NACA 0012,
solutions between walls are left out.
