# Pavan Architecture

## Module map

`src/`, in the order of the bundle `dist/pavan.cyr`; no file includes another.

```
constants_data.cyr — every constant, written by scripts/oracle/gen.py from its source
mathx.cyr          — differences and functions that keep their digits: ln(1+x), e^x − 1, t − atan t, sums in pairs; products of any size as m·2^e
numtext.cyr        — numbers as Rust and serde_json write them
owned.cyr          — PavanBuf, the lists and texts that the caller drops, and the functions that fill a list of one's own
error.cyr          — PavanError and its codes
logging.cyr        — PAVAN_LOG and the warnings (-D PAVAN_LOGGING)
json.cyr           — reading and writing records as serde_json does
atmosphere.cyr     — 7-layer ISA / US76 to 84.852 km, pressure and density altitude, q, Mach, speed of sound
coefficients.cyr   — Cl (thin airfoil), Cd (parasitic + induced), L/D optimization
forces.cyr         — lift, drag, Reynolds, air's viscosity, conductivity and Prandtl number, body to wind axes
airfoil.cyr        — NACA 4-digit profiles, cosine-spaced surface coordinates, camber line
boundary.cyr       — Blasius/turbulent boundary-layer thickness, transition, skin friction, a plate's recovery temperature and heat transfer
wind.cyr           — wind fields, log/power law profiles, wind chill
vehicle.cyr        — body presets, forces at an altitude or in air of a density (finite-wing CL_α)
compressible.cyr   — isentropic flow, normal/oblique shocks, Prandtl-Meyer, Fanno, Rayleigh
propulsion.cyr     — jet thrust and piston power lapse, TSFC, propeller efficiency, momentum-theory thrust, Froude efficiency
stability.cyr      — neutral point, static margin, Cm_α, flap/elevator, trim
bridge.cyr         — primitive-value bridges for badal, pravash, goonj, ushma
linsolve.cyr       — the solvers' linear systems: LU by rows, then refinement, in f64s or in pairs of them
panel.cyr          — 2D Hess-Smith panel method (Cp, Cl, Cd, Cm), unit-chord convention, open trailing edges closed
vlm.cyr            — 3D vortex lattice method (span loading, CDi, Cm, Oswald e)
loads.cyr          — the shear force and the bending moment at a station of a solved wing
soorat.cyr         — data for a renderer such as soorat: meshes, sections, flow fields, boundary layers, vortices
cfd.cyr            — laminar flow past an airfoil, cut-cell finite volumes; BL mesh params: dist/pavan-cfd.cyr
physics.cyr        — the air's forces on impetus's rigid bodies, and a step of its world: dist/pavan-physics.cyr
```

`src/main.cyr` is what `cyrius build` needs for an entry; it only says that pavan is there. `rust-old/` holds the crate as it was, and
`scripts/oracle/` the exact values: `exact.py` the formula of each function, and in `NO_SPEC` the functions that have none, each with the reason;
`sources.py` the constants; `truth.py` judges ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)).

## Data Flow

```
altitude ──> atmosphere ──> ρ, T, P, a ──> forces / vehicle / propulsion / stability
NACA digits ──> airfoil ──> surface points ──> panel ──> Cp, Cl, Cm ──> soorat / cfd's first picture
wing planform ──> vlm ──> CL, CDi, Cm, e ──> coefficients (drag polar)
                      └─> loads ──> shear force, bending moment
surfaces, wind, a body's state ──> physics ──> force, torque ──> impetus's step
Mach, θ, γ ──> compressible
```

## Numerical Methods

- **Atmosphere** — piecewise-linear temperature per layer; hydrostatic pressure from
  precomputed layer-base pressures (gradient layers: power law; isothermal: exponential).
  R = p₀/(ρ₀T₀) = 287.052874… J/(kg·K), printed as 287.05287, and g₀ = 9.80665 m/s². The layers are ICAO Doc 7488/3's
  to 80 km and US76's to 84.852 km. From −5 km up the values are the standards' own; the same gradient goes on below, and
  the top is isothermal above, both pavan's extension. Altitudes are geopotential; convert with
  h = r₀·z/(r₀ + z), r₀ = 6 356 766 m (`pavan_geopotential_altitude` / `pavan_geometric_altitude`).
- **Panel** — constant-strength sources plus one uniform vortex sheet, Kutta condition on
  the caller's two trailing-edge panels. An open trailing edge is closed inside the solve.
  Between last sides within 1.11 of each other, a gap of 2.25 times the shorter one or more gets
  ⌈π/2 √(gap/side)⌉ cosine-spaced panels, three or more. Any other gap is taken off the
  thickness, each point by half the gap times (1 − 2s/S)^16, s its way along the body and S the
  whole; where the surfaces then cross, by the power 64, 256 or 1024. C_l is the circulation's
  (Kutta-Joukowski), C_m that of the sources and vortices (Blasius), C_d the pressures' sum; `cp`
  has the caller's panels only. The influences, the matrix, the solution and the stream's
  direction are pairs of f64s, which thin sections need. The matrix is factored once for many
  angles, and each solution is refined. At most `PAVAN_MAX_PANELS` = 2048 panels, and a perimeter
  from 2^−400 to 2^400. Panels run counter-clockwise (upper TE → LE → lower TE). Clockwise loops,
  loops without area, panels that cross or run back over the one before, those that touch
  another at its middle, and a gap that runs back over half or more of a last panel are refused.
- **VLM** — horseshoe vortices (bound at ¼ panel chord, control point at ¾), exact
  semi-infinite trailing legs along +x, lattice inset ¼ strip from the tips (Hough, NASA SP-405,
  p. 328). Vortices and control points lie on the sheet without twist; the twist is in the
  panels' normals alone. Kutta-Joukowski forces; C_m is the moment of the lift about the root's
  leading edge; Trefftz-plane induced drag along the wake's y–z trace (non-planar with dihedral,
  which rises over the projected span). The wing mirrors in y = 0, so half the circulations are
  solved for. Distances come from the lattice's whole numbers, in units of b/(2N + 1), and
  influences and unknowns are pairs of f64s, so results do not depend on size: spans and chords
  may be of any, a chord up to some 2^240 spans and a span up to some 2^500 chords. The lattice has
  no vortex core; `pavan_biot_savart_segment` has a relative one. The panels have to be the wing's
  own. At most `PAVAN_MAX_VLM_PANELS` = 4096.
- **Linear systems** — `linsolve.cyr` factors a matrix with partial pivoting, row by row, into ganita's LU to the bit, and
  refines each solution until the last bit is settled.
- **Finite-wing lift slope** — Helmbold's equation CL_α = a₀A / (a₀/π + √(A² + (a₀/π)²)):
  a₀ at infinite span, the slender-wing πA/2 at small span; used by `PavanAeroBody`.
- **Propeller thrust** — the smaller of η·P/V and the actuator-disc thrust for the shaft power,
  from the cubic u³ − V·u² = P/(2ρA) for the disc velocity u (Cardano, one real root). At rest
  the two are 0.12·η_max·P/D, the limit of η·P/V at 2500 rpm, and (2ρA·P²)^⅓. In cruise a bound
  by the Froude efficiency shows that η·P/V is the smaller, and the cubic is not solved. Shaft
  power lapses as a naturally aspirated piston engine (Gagg-Farrar, P/P₀ = σ − (1 − σ)/7.55;
  NACA TM 895, p. 6).
- **Inverses** — the Mach number of an area ratio or a Prandtl-Meyer angle, and the angle of an oblique shock, by Newton's method in variables where
  nothing cancels. The shocks' solvers are held to a bracket. The others start from the side from which the function's convexity makes them converge, and
  refuse if they do not. β_max is closed-form (NACA 1135, eq. 168).
- **Oblique shock, downstream** — M₂ needs sin(β − θ) to its last digits, beside its zeros too. Below 2 rad it is the sine of the difference. From there on
  both angles are divided by π in whole numbers, with 222 bits after the point (Payne and Hanek's way), and it is the sine of π times what the difference of
  the quotients is off a whole number (`_pavan_sin_diff`, mathx.cyr). For two f64s that is never less than some 2^−125.
- **Range** — a product or quotient of several factors is the plain expression where each step is finite and normal. Where one is not, it is taken again on
  mantissas with the powers of 2 apart (`_pavan_product`, mathx.cyr), so an ordinary answer does not depend on the size of what leads up to it. A true zero
  or infinity stays one.
- **Span loads** — a strip whose circulations add up to Γ lifts ρVΓ per metre of the span. The sums over the strips outboard of the station are in pairs of
  f64s, in units of a power of 2 that the greatest circulation gives, for the circulations of a twisted wing cancel.
- **Forces on a rigid body** — the stream at a surface is the wind less v + ω × r. What is a sum or a product of the numbers given, the turned normal and
  arm, the stream, their dot and cross products, is worked out in pairs of f64s with a power of 2 apart and a bound on the error of each. Where one is not known
  to 2^−60 of itself, all are worked out again exactly, as whole numbers times a power of 2 with as many digits as it takes. Roots, π and quotients follow in
  such pairs ([ADR 004](../adr/004-bridges.md)). The force and the torque are rounded once.
- **CFD** — the laminar, incompressible Navier-Stokes equations at the stream's Reynolds number, on a grid of the solver's own that the section cuts
  ([ADR 003](../adr/003-a-laminar-solver-for-the-cfd.md)):
  - Its cells are a quarter of the caller's beside the section and grow by a fifth each outward. Velocities are at the middle of the open part of each face.
  - They go on for 5 chords ahead of the section, over and under it and 8 behind it, or as far as the caller's grid shows: 156 × 88 cells for the default
    200 × 100. A stream steeper than some 20° or from behind has 40 chords on every side, 176 × 110, and one slower than Re 8 has 40/Re, up to 1000.
  - A step is the second-order backward formula, over two cells at the most. The upwind and viscous terms are implicit; the rest of Koren's limited
    third-order scheme is taken from the present velocities and then from those found.
  - A pressure then makes the velocities free of divergence, by conjugate gradients on a multigrid V-cycle smoothed line by line, to 1e-6.
  - The rim has the stream plus what the vorticity in the flow and the wake's displacement add there.
  - Lift, drag and moment are the pressure and the friction on the surface.
  - The result is put into a pravash `PvFluidGrid`, which is the picture. A cell of it is solid when its middle is in the section,
    and in each column of the chord one is, however thin the section.

## Consumers

Intended consumers: kiran and joshua (flight simulation, wind, drag on projectiles for a coefficient they give) and impetus (forces on bodies). kiran uses
the Rust crate 1.1; none uses the Cyrius library yet. badal supplies the air.

## Dependency stack
- **The Cyrius stdlib**, 6.7.24 — correctly rounded functions (`math`, `ganita`), solves with a factored matrix (`ganita`), JSON (`bayan`), the freelist,
  `sakshi` for logging
- **pravash** 2.0.1 (the CFD bundle) — the grid that the CFD's flow is shown in
- **impetus** 2.0.0 (the physics bundle) — the rigid bodies, their state and their step
