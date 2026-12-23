# Pavan Roadmap

## v1.0.0 — Released 2026-03-25

All criteria met:
- API frozen ✓
- Zero unwrap/panic in library code ✓
- 94.27% test coverage (276 tests) ✓
- ISA values verified against standard tables ✓
- 45 benchmarks baselined ✓
- 3 downstream consumers defined (kiran/joshua, impetus, badal)

## v1.1.0 — Completed

- [x] **`bridge.rs` module** — primitive-value conversions for cross-crate aerodynamics
- [x] **badal bridge**: altitude (m) → ISA atmosphere (density, pressure, temperature)
- [x] **pravash bridge**: surface pressure coefficient → lift per span; Reynolds number
- [x] **goonj bridge**: flow velocity, turbulent intensity → aeroacoustic source power; Mach → shock noise
- [x] **ushma bridge**: stagnation temperature → heating rate; skin friction → surface heat flux
- [x] **`integration/soorat.rs`** (feature `soorat-compat`) — panel mesh with Cp, flow field,
  airfoil profile, boundary layer profile, vortex filaments

## v1.1.1 — P(-1) hardening (2026-12-14)

- [x] MSRV 1.100, pravash 1.3, dependency refresh
- [x] Seven-layer ISA / US76 atmosphere to 84.852 km, exact pressure-altitude inverse
- [x] Strong/weak oblique-shock solver, NaN/γ validation in compressible inverses
- [x] VLM: correct Cm arm, exact trailing legs, Hough tip inset, scale-free core, input checks
- [x] Panel: cosine-spaced NACA coordinates, full Cm, orientation/degeneracy checks
- [x] Neutral point reference, Froude efficiency density, CFD force sign and warm start
- [x] CFD throughflow and body: periodic domain with fringe/sponge far field, body-aware
  cut-cell projection, coverage rasterization, control-volume drag (NACA 0012 at 5°:
  mass flux 99% of U∞·H, Cl 0.31–0.35, positive drag, symmetric in α)
- [x] AeroBody finite-wing lift slope: Helmbold's equation replaces the 2D slope 2π
  (AR 7.5: CL_α 4.83/rad; lift and induced drag were 30% and 69% high)
- [x] Propeller static thrust and power lapse: thrust capped by momentum theory,
  (2ρA·P²)^⅓ at rest (was 0 N); Gagg-Ferrar piston power lapse (was full power at any
  altitude)
- [x] VLM dihedral in the Trefftz plane (matches near-field drag to 1e-15), dihedral
  geometry over the projected span
- [x] Panel/VLM size limits (`MAX_PANELS` 2048, `MAX_VLM_PANELS` 4096)
- [x] Stability constructors (`LongitudinalStability::new`, `ControlSurface::new`)
- [x] Geometric ↔ geopotential altitude helpers

---

## v2.0.0 — the Cyrius port (2026-12-22)

- [x] Every module, feature, test, bench and example of 1.1.1, on Cyrius 6.7.24
- [x] Every function within one error limit of its exact value ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)); [differences from Rust](conflicts.md) listed
- [x] The same bits on x86-64, aarch64 and Windows
- [ ] `rust-old/` removed, once nobody needs it (the maintainer's to decide)

---

## Better models

pavan computes these models as 1.1.1 did, exactly, but the models are simplified and say so. What would be better, by impact; each changes results:

| Now | Better |
|---|---|
| CFD: semi-Lagrangian advection acts as a viscosity ~V·dx, so Re ~ 10² and C_l is about half the inviscid value | MacCormack or BFECC advection with an inflow/outflow boundary, in pravash or here; then checks against published low-Re NACA 0012 data |
| Static thrust: the momentum theory's ideal, an upper bound (fixed-pitch propellers reach ≈ 0.63 of it) | A figure of merit, a new field of the propeller |
| Every piston engine is naturally aspirated (Gagg-Ferrar) | A critical altitude for charged engines |
| Propeller efficiency η_max(1 − e^(−5J)) | A propeller's measured C_T(J) and C_P(J), or blade elements |
| Jet thrust σ^0.7, whatever the Mach number; a fixed TSFC; efficiency 1 | A lapse with Mach number, θ₀ and δ₀ (Mattingly's), and TSFC with √θ |
| `trim` measures α from the zero-lift line and leaves out the elevator's lift | C_L0 and C_Lδe |
| The panel method and the lattice: no viscosity, no compressibility | A boundary layer on the panels' C_p; Prandtl-Glauert or Kármán-Tsien |
| Panels of constant strength; flat lattice panels, evenly spaced along the chord | Linear strengths; cosine spacing and camber in the lattice |
| Finite-wing lift slope (Helmbold): unswept, incompressible | Diederich's or Polhamus's, with sweep and Mach number |
| Turbulent layers: 0.37/Re^(1/5), 0.027/Re^(1/7), a transition at Re = 500,000 | Prandtl-Schlichting or Kármán-Schoenherr; a transition by pressure gradient (Michel's) |
| Above 84.852 km: isothermal, and still air of one composition | US76's upper atmosphere to 1000 km |
| Aeroacoustic power: Lighthill's scaling, a level relative to 1e-12 W; shock noise by a ramp | A spectrum for the source |
| Heating: a given coefficient, or Reynolds' analogy | Fay-Riddell at a stagnation point; Pr^(−2/3) in the analogy |

## Future (demand-gated)

- NACA 5-digit and custom coordinate import

## v2.0 criteria

Written for 1.1.1, before the port was to be 2.0.0:

- [ ] CFD coefficients validated against panel/VLM and published data. **Not met by 2.0.0**: the CFD is the model of 1.1.1, whose C_l is about half the
  panel method's, and no published data has been compared. It waits for the better advection above
- [x] Finite-wing vehicle model consistent with the VLM: its lift slope is within 2 to 6 % of the lattice's
