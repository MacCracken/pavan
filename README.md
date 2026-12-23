# Pavan

**Pavan** (पवन — Sanskrit for "wind, breeze") — aerodynamics engine for the [AGNOS](https://github.com/MacCracken/agnosticos) ecosystem, in
[Cyrius](https://github.com/MacCracken/cyrius).

Every function is within one fixed limit of its exact value ([ADR 002](docs/adr/002-accuracy-and-the-error-limit.md)), and results are the same to the bit
on x86-64, aarch64 and Windows. The CFD has no exact value to compare with: it is checked by what its flow must satisfy.

## Features

- **ISA atmosphere** — seven-layer ISA / US Standard Atmosphere 1976 to 84.852 km (geopotential): temperature, pressure, density, pressure altitude, geometric ↔ geopotential altitude, speed of sound, Mach number
- **NACA airfoils** — 4-digit profiles with camber and thickness, cosine-spaced surface coordinates
- **Coefficients** — thin airfoil lift (Cl = 2π·sin α), finite-wing lift slope (Helmbold), drag polar with induced drag, L/D optimization
- **Forces** — lift, drag, Reynolds number, Sutherland viscosity, body → wind frame
- **Boundary layer** — Blasius laminar, turbulent, transition, skin friction
- **Wind** — uniform fields, logarithmic and power-law profiles, wind chill
- **Vehicle** — body presets (light aircraft, glider), altitude-dependent forces with the finite-wing lift slope
- **Panel method** — 2D Hess-Smith source + vortex panels: Cp, Cl, Cd, Cm, many angles at once
- **Vortex lattice** — 3D, for tapered, swept, twisted and dihedral wings: CL, CDi (non-planar Trefftz plane), Cm, span loading, Oswald e
- **Compressible flow** — isentropic relations, normal and oblique (weak/strong) shocks, Prandtl-Meyer, Fanno, Rayleigh
- **Stability** — neutral point, static margin, Cm_α, flap/elevator effectiveness, trim
- **Propulsion** — jet thrust lapse and TSFC, piston power lapse (Gagg-Ferrar), propeller efficiency, momentum-theory static and low-speed thrust, Froude efficiency
- **Bridges** — primitive-value conversions for badal, pravash, goonj and ushma; visualization data for soorat
- **CFD** — a bundle of its own on pravash: Navier-Stokes airfoil flow with a body-aware cut-cell projection (laminar, effective Re ~ 10²)

## Quick start

In `cyrius.cyml`:

```toml
[deps.pavan]
git = "https://github.com/MacCracken/pavan.git"
tag = "2.0.0"
modules = ["dist/pavan.cyr"]
```

```cyrius
include "lib/pavan.cyr"

alloc_init();
var rho: f64 = pavan_standard_density(0.0);                       # 1.225 kg/m³ at sea level
var q: f64 = pavan_dynamic_pressure(rho, 100.0);                  # 6125 Pa at 100 m/s
var alpha: f64 = 0.08726646259971647;                             # 5°
var cl: f64 = pavan_lift_coefficient_thin_airfoil(alpha);         # 0.548
var lift: f64 = pavan_lift(q, 16.0, cl);                          # N, on 16 m²
```

[docs/examples](docs/examples) has a flight at 3000 m and a CFD run, and [the guide](docs/guides/getting-started.md) the panel method, errors, memory and logging.

## Documentation

- [Getting started](docs/guides/getting-started.md), and coming from the Rust crate
- [Where pavan differs from the Rust crate](docs/development/conflicts.md), with both values
- [Architecture](docs/architecture/overview.md), [decisions](docs/adr/README.md), [benchmarks](docs/benchmarks.md), [roadmap](docs/development/roadmap.md)

## Dependencies

The Cyrius stdlib (6.7.24). The CFD bundle needs [pravash](https://github.com/MacCracken/pravash) 2.0.1.

## Consumers

kiran/joshua (flight sim, projectiles, wind effects), impetus (aero forces on bodies), badal (atmospheric feed).

## License

GPL-3.0-only
