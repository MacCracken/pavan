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

## Backlog (deferred to after the Cyrius port)

1.1.1 is the last Rust release. These items change the public API or depend on pravash,
so they will be designed in the Cyrius port once it reproduces 1.1.1's results. Ordered
by impact; **behavior** marks items that change results.

- [ ] **cfd: higher effective Reynolds number** — semi-Lagrangian interpolation acts as a
  viscosity ~V·dx, so the grid flow is laminar at Re ~ 10² and Cl is about half the
  inviscid value; above ~25 cells per chord the leading-edge flow turns unsteady. Needs
  less diffusive advection: MacCormack/BFECC exist in pravash only for wall boundaries, so
  this wants an inflow/outflow boundary in pravash (or advection in pavan), then
  validation against published low-Re NACA 0012 data. **behavior**
- [ ] **propulsion: figure of merit and charged engines** — static thrust is the ideal
  momentum-theory value, an upper bound (fixed-pitch propellers reach ≈ 0.63 of it), and
  every propeller engine lapses as naturally aspirated. A figure of merit or a critical
  altitude needs a new `PropulsionType::Propeller` field, which breaks construction:
  minor version. **behavior**
- [ ] **stability: trim with CL₀ and CL_δe** — `trim` measures α from the zero-lift line and
  ignores elevator lift.

## Future (demand-gated)

- Cosine/arbitrary chordwise spacing and cambered lattices in the VLM
- Viscous–inviscid coupling (boundary layer on panel Cp)
- NACA 5-digit and custom coordinate import

## v2.0 criteria

- CFD coefficients validated against panel/VLM and published data
- Finite-wing vehicle model consistent with the VLM
