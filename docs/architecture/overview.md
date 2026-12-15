# Pavan Architecture

## Module Map

```
pavan
├── error.rs          — PavanError (5 variants), Result
├── atmosphere.rs     — 7-layer ISA / US76 to 84.852 km, pressure altitude, q, Mach, speed of sound
├── airfoil.rs        — NACA 4-digit profiles, cosine-spaced surface coordinates, camber line
├── coefficients.rs   — Cl (thin airfoil), Cd (parasitic + induced), L/D optimization
├── forces.rs         — lift, drag, Reynolds, Sutherland viscosity, AeroForce, body_to_wind
├── boundary.rs       — Blasius/turbulent BL thickness, transition, skin friction
├── wind.rs           — WindField, log/power law profiles, wind chill
├── vehicle.rs        — AeroBody presets, altitude-dependent forces (finite-wing CL_α)
├── panel.rs          — 2D Hess-Smith panel method (Cp, Cl, Cd, Cm), unit-chord convention
├── vlm.rs            — 3D Vortex Lattice Method (span loading, CDi, Cm, Oswald e)
├── compressible.rs   — isentropic flow, normal/oblique shocks, Prandtl-Meyer, Fanno, Rayleigh
├── stability.rs      — neutral point, static margin, Cm_α, flap/elevator, trim
├── propulsion.rs     — jet thrust and piston power lapse, TSFC, propeller efficiency, momentum-theory thrust, Froude efficiency
├── bridge.rs         — primitive-value bridges for badal, pravash, goonj, ushma
├── integration/
│   └── soorat.rs     — visualization data (feature: soorat-compat)
├── cfd.rs            — pravash N-S airfoil flow, cut-cell body projection, BL mesh params (feature: cfd)
└── logging.rs        — tracing init (feature: logging)
```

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
  the two trailing-edge panels, LU solve via hisab (factored once in `solve_multi`),
  at most `MAX_PANELS` = 2048 panels.
  Panels run counter-clockwise (upper TE → LE → lower TE); clockwise or zero-area loops
  are rejected.
- **VLM** — horseshoe vortices (bound at ¼ panel chord, control point at ¾), exact
  semi-infinite trailing legs along +x, lattice inset ¼ strip from the tips (Hough),
  Kutta-Joukowski forces, Trefftz-plane induced drag along the wake's y–z trace (non-planar
  with dihedral, which rises over the projected span). The Biot-Savart core cutoff is
  relative, so results do not depend on physical scale. At most `MAX_VLM_PANELS` = 4096.
- **Finite-wing lift slope** — Helmbold's equation CL_α = a₀A / (a₀/π + √(A² + (a₀/π)²)):
  a₀ at infinite span, the slender-wing πA/2 at small span; used by `AeroBody`.
- **Propeller thrust** — η·P/V capped by the actuator-disc thrust for the shaft power,
  from the cubic u³ − V·u² = P/(2ρA) for the disc velocity u (Cardano, one real root);
  (2ρA·P²)^⅓ at rest. Shaft power lapses as a naturally aspirated piston engine
  (Gagg-Ferrar, P/P₀ = σ − (1 − σ)/7.55).
- **Oblique shocks** — bisection on the θ-β-M relation, bracketed by the closed-form β_max.
- **CFD** — pravash `FluidGrid` step (semi-Lagrangian advection, diffusion, body-blind
  projection) on a periodic domain, then pavan: fringe/sponge relaxation to the freestream,
  no-slip in solid cells, and a cut-cell pressure projection (face open fractions from the
  true surface, Neumann at the body, p∞ on the outer ring, Jacobi-PCG). Lift/moment from
  surface pressure in the adjacent fluid cells, drag from a control-volume momentum balance.

## Consumers
- **kiran/joshua** — flight sim, projectile physics, wind effects on NPCs
- **impetus** — aerodynamic forces on rigid bodies
- **badal** — atmospheric state feeds aerodynamics

## Dependency Stack
- **hisab** — LU decomposition, bisection, DVec3
- **pravash** (optional) — grid Navier-Stokes for `cfd`
- **serde / thiserror / tracing** — serialization, errors, diagnostics
