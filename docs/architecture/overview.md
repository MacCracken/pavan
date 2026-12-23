# Pavan Architecture

## Module map

`src/`, in the order of the bundle `dist/pavan.cyr`; no file includes another.

```
constants_data.cyr — every constant, written by scripts/oracle/gen.py from its source
mathx.cyr          — differences and functions that keep their digits: ln(1+x), e^x − 1, t − atan t, sums in pairs
numtext.cyr        — numbers as Rust and serde_json write them
owned.cyr          — PavanBuf, the lists and texts that the caller drops
error.cyr          — PavanError and its codes
logging.cyr        — PAVAN_LOG and the warnings (-D PAVAN_LOGGING)
json.cyr           — reading and writing records as serde_json does
atmosphere.cyr     — 7-layer ISA / US76 to 84.852 km, pressure altitude, q, Mach, speed of sound
coefficients.cyr   — Cl (thin airfoil), Cd (parasitic + induced), L/D optimization
forces.cyr         — lift, drag, Reynolds, Sutherland viscosity, body to wind axes
airfoil.cyr        — NACA 4-digit profiles, cosine-spaced surface coordinates, camber line
boundary.cyr       — Blasius/turbulent boundary-layer thickness, transition, skin friction
wind.cyr           — wind fields, log/power law profiles, wind chill
vehicle.cyr        — body presets, altitude-dependent forces (finite-wing CL_α)
compressible.cyr   — isentropic flow, normal/oblique shocks, Prandtl-Meyer, Fanno, Rayleigh
propulsion.cyr     — jet thrust and piston power lapse, TSFC, propeller efficiency, momentum-theory thrust, Froude efficiency
stability.cyr      — neutral point, static margin, Cm_α, flap/elevator, trim
bridge.cyr         — primitive-value bridges for badal, pravash, goonj, ushma
linsolve.cyr       — the solvers' linear systems: LU, then refinement
panel.cyr          — 2D Hess-Smith panel method (Cp, Cl, Cd, Cm), unit-chord convention
vlm.cyr            — 3D vortex lattice method (span loading, CDi, Cm, Oswald e)
soorat.cyr         — visualization data
cfd.cyr            — pravash N-S airfoil flow, cut-cell body projection, BL mesh params: dist/pavan-cfd.cyr
```

`src/main.cyr` is what `cyrius build` needs for an entry; it only says that pavan is there. `scripts/oracle/` holds the exact values
([ADR 002](../adr/002-accuracy-and-the-error-limit.md)), and `rust-old/` the crate as it was.

## Data Flow

```
altitude ──> atmosphere ──> ρ, T, P, a ──> forces / vehicle / propulsion / stability
NACA digits ──> airfoil ──> surface points ──> panel ──> Cp, Cl, Cm ──> soorat / cfd warm start
wing planform ──> vlm ──> CL, CDi, Cm, e ──> coefficients (drag polar)
Mach, θ, γ ──> compressible
```

## Numerical Methods

- **Atmosphere** — piecewise-linear temperature per layer; hydrostatic pressure from
  precomputed layer-base pressures (gradient layers: power law; isothermal: exponential).
  R = 287.05287 J/(kg·K), g₀ = 9.80665 m/s². Altitudes are geopotential; convert with
  h = r₀·z/(r₀ + z), r₀ = 6 356 766 m (`geopotential_altitude` / `geometric_altitude`).
- **Panel** — constant-strength sources plus one uniform vortex sheet, Kutta condition on
  the two trailing-edge panels, LU via ganita (factored once for many angles) and refinement
  until the last bit is settled, at most `PAVAN_MAX_PANELS` = 2048 panels.
  Panels run counter-clockwise (upper TE → LE → lower TE); clockwise or zero-area loops
  are rejected.
- **VLM** — horseshoe vortices (bound at ¼ panel chord, control point at ¾), exact
  semi-infinite trailing legs along +x, lattice inset ¼ strip from the tips (Hough),
  Kutta-Joukowski forces, Trefftz-plane induced drag along the wake's y–z trace (non-planar
  with dihedral, which rises over the projected span). The Biot-Savart core cutoff is
  relative, so results do not depend on physical scale. At most `PAVAN_MAX_VLM_PANELS` = 4096.
- **Finite-wing lift slope** — Helmbold's equation CL_α = a₀A / (a₀/π + √(A² + (a₀/π)²)):
  a₀ at infinite span, the slender-wing πA/2 at small span; used by `AeroBody`.
- **Propeller thrust** — η·P/V capped by the actuator-disc thrust for the shaft power,
  from the cubic u³ − V·u² = P/(2ρA) for the disc velocity u (Cardano, one real root);
  (2ρA·P²)^⅓ at rest. Shaft power lapses as a naturally aspirated piston engine
  (Gagg-Ferrar, P/P₀ = σ − (1 − σ)/7.55).
- **Inverses** — the Mach number of an area ratio or a Prandtl-Meyer angle, and the angle of an oblique shock, by Newton's method held to a
  bracket, in variables where nothing cancels; β_max is closed-form (NACA 1135, eq. 168).
- **CFD** — pravash `PvFluidGrid` step (semi-Lagrangian advection, diffusion, body-blind
  projection) on a periodic domain, then pavan: fringe/sponge relaxation to the freestream,
  no-slip in solid cells, and a cut-cell pressure projection (face open fractions from the
  true surface, Neumann at the body, p∞ on the outer ring, Jacobi-PCG). Lift/moment from
  surface pressure in the adjacent fluid cells, drag from a control-volume momentum balance.

## Consumers
- **kiran/joshua** — flight sim, projectile physics, wind effects on NPCs
- **impetus** — aerodynamic forces on rigid bodies
- **badal** — atmospheric state feeds aerodynamics

## Dependency stack
- **The Cyrius stdlib**, 6.7.24 — correctly rounded functions (`math`), LU (`ganita`), JSON (`bayan`), the freelist, `sakshi` for logging
- **pravash** 2.0.1 (the CFD bundle) — grid Navier-Stokes
