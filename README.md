# Pavan

**Pavan** (पवन — Sanskrit for "wind, breeze") — aerodynamics engine for the [AGNOS](https://github.com/MacCracken/agnosticos) ecosystem.

## Features

- **ISA Atmosphere** — seven-layer ISA / US Standard Atmosphere 1976 to 84.852 km (geopotential): temperature, pressure, density, pressure altitude, geometric ↔ geopotential altitude, speed of sound, Mach number
- **NACA Airfoils** — 4-digit profiles with camber and thickness, cosine-spaced surface coordinates
- **Coefficients** — thin airfoil lift (Cl = 2π·sin α), finite-wing lift slope (Helmbold), drag polar with induced drag, L/D optimization
- **Forces** — lift, drag, Reynolds number, Sutherland viscosity, body → wind frame
- **Boundary Layer** — Blasius laminar, turbulent (1/7th power), transition, skin friction
- **Wind** — uniform fields, logarithmic and power-law profiles, wind chill
- **Vehicle** — AeroBody presets (light aircraft, glider), altitude-dependent forces with the finite-wing lift slope
- **Panel Method** — 2D Hess-Smith source + vortex panels: Cp, Cl, Cd, Cm, multi-α solve
- **Vortex Lattice** — 3D VLM for tapered/swept/twisted/dihedral wings: CL, CDi (non-planar Trefftz plane), Cm, span loading, Oswald e
- **Compressible Flow** — isentropic relations, normal and oblique (weak/strong) shocks, Prandtl-Meyer, Fanno, Rayleigh
- **Stability** — neutral point, static margin, Cm_α, flap/elevator effectiveness, trim
- **Propulsion** — jet thrust lapse and TSFC, piston power lapse (Gagg-Ferrar), propeller efficiency, momentum-theory static and low-speed thrust, Froude efficiency
- **Bridges** — primitive-value conversions for badal, pravash, goonj and ushma
- **Optional** — `cfd` (pravash Navier-Stokes airfoil flow with a body-aware cut-cell projection; laminar, effective Re ~ 10²), `soorat-compat` (visualization data), `logging`

## Quick Start

```rust
use pavan::{airfoil::NacaProfile, atmosphere, coefficients, forces, panel};

let rho = atmosphere::standard_density(0.0);  // sea level: 1.225 kg/m³
let q = atmosphere::dynamic_pressure(rho, 100.0);  // 6125 Pa at 100 m/s

let alpha = 5.0_f64.to_radians();
let cl = coefficients::lift_coefficient_thin_airfoil(alpha);  // ~0.548
let l = forces::lift(q, 16.0, cl);  // lift on 16 m² wing

// Inviscid NACA 0012 at 5° with the panel method: Cl ≈ 0.60
let (upper, lower) = NacaProfile::naca0012().surface_coordinates(100);
let panels = panel::panels_from_surface(&upper, &lower);
let sol = panel::solve(&panels, alpha).expect("valid geometry");
```

## Dependency Stack

- [hisab](https://crates.io/crates/hisab) — linear algebra, root finding, vectors
- [pravash](https://crates.io/crates/pravash) — grid Navier-Stokes (feature `cfd`)
- serde, thiserror, tracing

MSRV: Rust 1.100 (edition 2024).

## Consumers

kiran/joshua (flight sim, projectiles, wind effects), impetus (aero forces on bodies), badal (atmospheric feed).

## License

GPL-3.0-only
