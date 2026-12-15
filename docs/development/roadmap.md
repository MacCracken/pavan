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
- [x] Propeller static thrust: thrust capped by momentum theory, (2ρA·P²)^⅓ at rest
  (was 0 N), never above the actuator-disc bound; cruise unchanged

---

## Backlog (found in the 1.1.1 review, not yet done)

Ordered by impact. Items marked **behavior** change results and need a minor version.

- [ ] **cfd: higher effective Reynolds number** — semi-Lagrangian interpolation acts as a
  viscosity ~V·dx, so the grid flow is laminar at Re ~ 10² and Cl is about half the
  inviscid value; above ~25 cells per chord the leading-edge flow turns unsteady. Needs
  less diffusive advection: MacCormack/BFECC exist in pravash only for wall boundaries, so
  this wants an inflow/outflow boundary in pravash (or advection in pavan), then
  validation against published low-Re NACA 0012 data. **behavior**
- [ ] **propulsion: power lapse** — the propeller gets full shaft power at any altitude.
  Piston engines lose power roughly with density (Gagg-Ferrar P/P₀ = σ − (1 − σ)/7.55).
  **behavior**
- [ ] **propulsion: figure of merit** — static thrust is the ideal momentum-theory value,
  an upper bound (fixed-pitch propellers reach ≈ 0.63 of it). A figure of merit needs a
  new `PropulsionType::Propeller` field, which breaks construction: minor version.
  **behavior**
- [ ] **stability: constructors** — `ControlSurface` and `LongitudinalStability` are
  `#[non_exhaustive]` with no constructor, so downstream crates can only build them via serde.
- [ ] **stability: trim with CL₀ and CL_δe** — `trim` measures α from the zero-lift line and
  ignores elevator lift.
- [ ] **vlm: dihedral in the Trefftz plane** — induced drag uses spanwise distances only.
- [ ] **atmosphere: geometric ↔ geopotential helper** (documented formula today).
- [ ] **panel/vlm: size limits** — n² influence matrices are allocated without a bound.

## Future (demand-gated)

- Cosine/arbitrary chordwise spacing and cambered lattices in the VLM
- Viscous–inviscid coupling (boundary layer on panel Cp)
- NACA 5-digit and custom coordinate import

## v2.0 criteria

- CFD coefficients validated against panel/VLM and published data
- Finite-wing vehicle model consistent with the VLM
