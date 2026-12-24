# Pavan

**Pavan** (पवन — Sanskrit for "wind, breeze") — aerodynamics engine for the [AGNOS](https://github.com/MacCracken/agnosticos) ecosystem, in
[Cyrius](https://github.com/MacCracken/cyrius).

Every function is within one fixed limit of its exact value ([ADR 002](docs/adr/002-accuracy-and-the-error-limit.md)), and results are the same to the bit
on x86-64, aarch64 and Windows, but for the sign and payload of a NaN, which are the processor's. The CFD has no exact value to compare with: it is held
to published solutions, and to what its flow must satisfy.

## Features

- **ISA atmosphere** — seven-layer ISA / US Standard Atmosphere 1976 to 84.852 km (geopotential): temperature, pressure, density,
  pressure altitude, geometric ↔ geopotential altitude, speed of sound, Mach number
- **NACA airfoils** — 4-digit profiles with camber and thickness, cosine-spaced surface coordinates
- **Coefficients** — thin airfoil lift (Cl = 2π·sin α), finite-wing lift slope (Helmbold), drag polar with induced drag, L/D optimization
- **Forces** — lift, drag, Reynolds number, Sutherland viscosity, body → wind frame
- **Boundary layer** — Blasius laminar, turbulent, transition, skin friction
- **Wind** — uniform fields, logarithmic and power-law profiles, wind chill
- **Vehicle** — body presets (light aircraft, glider), altitude-dependent forces with the finite-wing lift slope
- **Panel method** — 2D Hess-Smith source + vortex panels, an open trailing edge closed: Cp, Cl, Cd, Cm, many angles at once
- **Vortex lattice** — 3D, for tapered, swept, twisted and dihedral wings: CL, CDi (non-planar Trefftz plane), Cm, span loading, Oswald e
- **Compressible flow** — isentropic relations, normal and oblique (weak/strong) shocks, Prandtl-Meyer, Fanno, Rayleigh
- **Stability** — neutral point, static margin, Cm_α, flap/elevator effectiveness, trim
- **Propulsion** — jet thrust lapse and TSFC, piston power lapse (Gagg-Farrar), propeller efficiency, momentum-theory static and low-speed thrust,
  Froude efficiency
- **Span loads** — the shear force and the bending moment at any station of a solved wing
- **Heating** — air's conductivity and Prandtl number, the recovery temperature, the heat transfer coefficient of a flat plate
- **Bridges** — [beside the other libraries](docs/guides/bridges.md): an aircraft's forces, trim and engine in badal's air, what heats a wall of ushma's, what
  bends a spar of dravya's; conversions for pravash and goonj; visualization data for soorat
- **Rigid bodies** — a bundle of its own on impetus: the air's force and torque on each surface of a body, turned and spinning as it may be, and a step of the
  world with them
- **CFD** — a bundle of its own on pravash: laminar flow past an airfoil on cut cells, with published lift and drag at Reynolds numbers from 100 to 1000;
  at those of flight a picture, not design numbers

## Quick start

In `cyrius.cyml`:

```toml
[deps.pavan]
git = "https://github.com/MacCracken/pavan.git"
tag = "2.1.1"
modules = ["dist/pavan.cyr"]
```

```cyrius
include "lib/pavan.cyr"

alloc_init();
var rho: f64 = pavan_standard_density(0.0);                       # 1.225 kg/m³ at sea level
var q: f64 = pavan_dynamic_pressure(rho, 100.0);                  # 6125 Pa at 100 m/s
var alpha: f64 = 0.08726646259971647;                             # 5°
var cl: f64 = pavan_lift_coefficient_thin_airfoil(alpha);         # 0.548
var lift: f64 = pavan_lift(q, 16.0, cl);                          # 53,666 N on 16 m²
sys_exit_group(0);
```

[docs/examples](docs/examples) has a flight at 3000 m, a hot day, a heated wall, a wing's loads, a glider let go and a CFD run, and [the
guide](docs/guides/getting-started.md) the panel method, wings, units and axes, what each model covers, limits, errors, memory and logging. `cyrius doc
lib/pavan.cyr` prints every function.

## Documentation

- [Getting started](docs/guides/getting-started.md), and coming from the Rust crate
- [Beside the other libraries](docs/guides/bridges.md): impetus, badal, ushma, dravya
- [Where pavan differs from the Rust crate](docs/development/conflicts.md), with both values
- [Architecture](docs/architecture/overview.md), [decisions](docs/adr/README.md), [benchmarks](docs/benchmarks.md), [roadmap](docs/development/roadmap.md)

## Dependencies

The Cyrius stdlib (6.7.24). The CFD bundle needs [pravash](https://github.com/MacCracken/pravash) 2.0.1, and the
physics bundle [impetus](https://github.com/MacCracken/impetus) 2.0.0. The core needs neither.

## Consumers

Intended consumers: kiran and joshua (flight simulation, wind, drag on projectiles for a coefficient they give) and impetus (forces on bodies). kiran uses
the Rust crate 1.1; none uses the Cyrius library yet. badal supplies the air.

## License

GPL-3.0-only
