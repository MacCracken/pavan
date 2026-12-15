# Changelog

## [Unreleased]

## [1.1.1] - 2026-12-14

P(-1) hardening pass: toolchain and dependency refresh, a review of every
module against reference data, and a fix for each confirmed finding. Several
fixes change numerical results — read **Behavior changes** before upgrading.
No public item was removed and no signature changed.

### Behavior changes (migration)
- **airfoil**: `NacaProfile::surface_coordinates` now uses full-cosine x
  spacing, x = ½(1 − cos(πi/(n−1))), instead of uniform spacing. Same count,
  same LE/TE endpoints; points cluster at the edges. Code that assumed
  x = i/(n−1) must read x from the points. Through the panel method, NACA 0012
  at 5° (100 points) goes from Cl 0.549 / Cm +0.007 (wrong sign) to
  Cl 0.596 / Cm −0.006, matching inviscid references (NACA 2412 at 0°:
  Cl 0.254, Cm −0.054).
- **atmosphere**: the full seven-layer ISA / US Standard Atmosphere 1976 to
  84.852 km (geopotential), held isothermal above. Above 20 km the old model
  stayed at 216.65 K: −4.9% pressure at 32 km, −30% at 47 km, −21% density at
  50 km, and 2.7% Mach error at 32 km. `GAS_CONSTANT_AIR` is now the ICAO value
  287.05287 (was 287.058), so the computed sea-level density equals
  `SEA_LEVEL_DENSITY` and layer pressures match the US76 tables within 1e-5.
  A NaN altitude now gives NaN (was 216.65 K).
- **atmosphere**: `pressure_altitude` is the exact inverse over every layer
  (was troposphere-only: 231 m low at 15 km, 1113 m low at 20 km).
- **vlm**: lattice inset a quarter strip from each tip (Hough), trailing legs
  are exact semi-infinite vortices (were truncated at 50 root chords), and the
  vortex core cutoff is relative instead of 1e-8 m⁴. CL and span efficiency
  now converge with few strips (AR 6 rectangular: CL_α 4.171 at 10 strips per
  semi-span vs 4.176 converged; was 4.311), and e no longer exceeds 1
  (was ≈ 1.03 for the default AR 6 test wing). Small wings (e.g. 0.2 m span,
  0.05 m chord) lost their bound-vortex self-influence before and now match
  full-scale results exactly.
- **vlm**: `VlmSolution::cm` puts each panel's lift at its bound vortex (it
  used the leading panel's ¾-chord control point: Cm/CL = −0.75 instead of
  −0.25 with one chordwise panel) and is referenced to the mean aerodynamic
  chord (was the mean geometric chord; equal for rectangular wings).
- **panel**: Cm includes the moment of the axial pressure force,
  −∮Cp·[(x − 0.25)dx + y·dy] (the y·dy term was missing: −0.0033 → −0.0059
  for NACA 0012 at 5°).
- **propulsion**: `froude_efficiency` now uses ISA sea-level density in the
  thrust coefficient (it divided by ½V² without ρ: 0.881 → 0.899 for
  2400 N, 50 m/s, π m²).
- **compressible**: `max_deflection_angle` uses the closed-form β_max (was a
  1000-point scan).
- **vehicle**: `AeroBody::compute_forces` uses the finite-wing lift slope
  instead of the 2D thin-airfoil slope 2π: CL = CL_α·sin α, with CL_α from
  Helmbold's equation. The 2D slope overstated lift by 30% for the
  light-aircraft preset (AR 7.5: CL_α 6.28 → 4.83/rad) and, through the drag
  polar, induced drag by 69%; for the glider (AR 23) by 9% and 19%. Light
  aircraft at 60 m/s, sea level, 5°: lift 19 561 → 15 029 N. A non-positive
  aspect ratio keeps the 2D slope, as it already dropped the induced drag.
  Helmbold's equation was chosen over Prandtl's lifting line
  a₀ / (1 + a₀/(π·e·AR)) because it holds at low aspect ratio (lifting line
  is 25% high at AR 2) and does not borrow the drag polar's Oswald factor.
- **propulsion**: the propeller in `compute_thrust` has static thrust and
  loses power with altitude.
  - Static thrust: it returned 0 N at rest, and just above rest η·P/V tended
    to η_max·5·P/(nD): 7 644 N for 150 kW on a 2 m disc, more than momentum
    theory allows (5 574 N). Thrust is now the smaller of η·P/V and the ideal
    actuator-disc thrust at the ISA density (`ideal_propeller_thrust`). For
    that propeller at sea level: 0 → 5 574 N at rest, 5 749 → 4 888 N at
    10 m/s, 4 453 → 4 228 N at 20 m/s, and unchanged from 26.6 m/s up. The
    static value is the ideal one, an upper bound: real propellers reach
    FM^⅔ of it (about 0.63 for a fixed-pitch propeller, FM ≈ 0.5). A negative
    airspeed counts as rest.
  - Power lapse: `power` is now the sea-level shaft power of a naturally
    aspirated piston engine, lapsed with density by Gagg-Ferrar,
    P/P₀ = σ − (1 − σ)/7.55 (`piston_power_at_altitude`); it used to be full
    power at any altitude. That is 70.4% at 3048 m (10 000 ft), 24.9% at
    10 km and nothing above 16.9 km. Thrust and fuel flow follow: at 50 m/s,
    2 423 N at every altitude → 1 715 N at 3 km and 603 N at 10 km; at rest,
    4 009 N at 3 km. Supercharged and turbocharged engines are not modelled.
  - `ThrustResult::efficiency` is T·V/P: η where the cap does not bind, the
    Froude efficiency where it does, 0 at rest and above the engine's ceiling.
- **cfd**: real throughflow, an airfoil the flow cannot pass through, and
  coefficients that mean something. Under 1.1.0 every domain edge was a
  pravash free-slip wall, so the freestream the inlet column was set to never
  got through, and pravash's projection let flow pass straight through the
  airfoil. NACA 0012 at 5°, 120×60 grid, V∞ = 20 m/s, before → after:
  mid-domain mass flux 22% → 99% of U∞·H, peak speed 18.7·V∞ → 1.1·V∞,
  Cl −0.81 → 0.31 (inviscid 0.60), Cd −1.13 → 0.20. The new results are
  those of a laminar flow at an effective Reynolds number of order 10² (see
  the module docs).
  - The domain is periodic, with a fringe (last 15% of the width) and
    sponges (top and bottom 10%) that relax the flow to the freestream.
  - After each pravash step, pavan runs a body-aware cut-cell pressure
    projection, solved by Jacobi-preconditioned CG: face open fractions come
    from the true surface, and nothing flows through the body.
  - The airfoil is rasterized by coverage. Floor/ceil rounding used to turn a
    12% section into a 25%-thick slab, and a one-cell staircase step near the
    leading edge separated the flow on the default grid (Cl 0.10 → 0.33).
  - Integrated pressure forces had the wrong sign (+∮p·n), used dx instead of
    the slope-corrected arc length, dropped the x-force moment arm, and read
    pressure inside the solid. Lift and moment now use −∮p·n ds in the fluid
    cells outside the surface.
  - `CfdSnapshot::cd` is now the **total** drag from a control-volume
    momentum balance. It was surface pressure only, and negative at 0°.
  - The automatic timestep is a freestream Courant number of 1 (was
    0.3·dx/v_max), where semi-Lagrangian advection is least diffusive.
  - `pressure_field()` returns the total pressure: pravash's plus the body
    projection's.
  - `use_multigrid = false` now selects pravash's CG rather than the DST
    solve, because DST is not available on a periodic grid.
- **cfd**: `init_from_panel` writes each panel's pressure into the first fluid
  cell outside the surface, in pravash solver units (dt·Cp·½V²). It used to
  hit solid cells (1 of 198 panels seeded) and wrote Pa.

### Added
- **propulsion** — `froude_efficiency_at_density` for altitudes other than
  sea level.
- **coefficients** — `finite_wing_lift_slope(section_lift_slope,
  aspect_ratio)`: Helmbold's equation, a₀·A / (a₀/π + √(A² + (a₀/π)²)). Tends
  to a₀ at infinite span and to the slender-wing πA/2 at small span. With
  a₀ = 2π it is 2.5–4% above lifting-surface theory for elliptic wings of
  AR 2–7.5 and 5–7% above it for rectangular wings (checked against an
  independent converged vortex lattice).
- **vehicle** — `AeroBody::lift_curve_slope()`, the wing CL_α the force model
  uses.
- **propulsion** — `ideal_propeller_thrust(power, velocity, disc_area,
  density)`: actuator-disc thrust from momentum theory, in closed form
  (Cardano, written so no term cancels). (2ρA·P²)^⅓ at rest, P/V when fast;
  its T·V/P equals `froude_efficiency_at_density` to 1e-12.
- **propulsion** — `piston_power_at_altitude(power_sl, altitude)`: the
  Gagg-Ferrar piston-engine power lapse, alongside `jet_thrust_at_altitude`.
- 66 net new tests (309 → 375 unit, all features) with reference values:
  US76 layer table, NACA 1135 shock and Fanno values, inviscid NACA 0012/2412
  panel results, VLM convergence and scale invariance, CG-independent neutral
  point, CFD mass flux / lift fraction / symmetry / positive drag, finite-wing
  lift slope (Helmbold values, both limits, agreement with pavan's VLM within
  4%), propeller static thrust (momentum theory, the hover-power inverse,
  Froude consistency, continuity at rest, thrust falling with speed),
  Gagg-Ferrar power lapse (70.4% at 10 000 ft, zero above 16.9 km). Several
  loose range checks were tightened to reference values. Plus a crate-level
  doctest.
- 9 benchmarks: `atmosphere/standard_density_15km`, `…_35km`,
  `atmosphere/pressure_altitude_stratosphere`,
  `compressible/oblique_shock_angle_strong`,
  `compressible/max_deflection_angle_m2`,
  `coefficients/finite_wing_lift_slope`,
  `propulsion/compute_thrust_propeller`, `propulsion/ideal_propeller_thrust`,
  `propulsion/piston_power_at_altitude`.

### Changed
- **toolchain**: MSRV 1.89 → 1.100 (edition 2024, latest stable); CI MSRV job
  and CLAUDE.md updated.
- **deps**: pravash 1.2.0 → 1.3.0 (its grid projection is now dx-correct;
  pavan's `cfd` relied on nothing it changed), hisab floor 1.4, serde
  1.0.230, thiserror 2.0.21, tracing 0.1.45, tracing-subscriber 0.3.24,
  criterion 0.8.2, serde_json 1.0.157.
- **manifest**: SPDX license `GPL-3.0` (deprecated id) → `GPL-3.0-only`;
  redundant `homepage` removed; docs.rs builds with all features.
- **deny**: checks all features; dropped unused BSD-2/BSD-3/ISC/Zlib/
  Unicode-DFS allowances.
- **scripts**: `bench-history.sh` stamps each run with date, commit and an
  optional label, and records only result lines.
- **stability**: `neutral_point`'s third parameter is the moment reference
  `x_ref` (was documented as the wing AC). Pairing it with the CG-referenced
  Cm_α from `cm_alpha` gave an NP that moved with the CG and was off by
  x_cg − x_ac (0.5024 vs 0.5524 at x_cg = 0.30). Pass the CG.
- **bridge**: `wind_to_effective_airspeed`'s first parameter is the ground
  speed (it was named a true airspeed, which already includes the wind).

### Fixed
- **compressible**: `oblique_shock_angle` with `strong = true` failed for
  almost every input — its bracket [μ+0.01, π/2] held no root above θ ≈ 0.5°
  (M=2, θ=10° → `Err`, correct 83.70°). Weak and strong roots are now
  bracketed by the closed-form β_max; θ = 0 returns μ / 90°; θ > θ_max is a
  clear `InvalidAngle` ("shock detaches"); weak shocks below θ ≈ 0.09° work.
- **compressible**: `mach_from_area_ratio` and `mach_from_prandtl_meyer`
  returned `Ok` for NaN inputs and γ ≤ 1 (e.g. NaN → `Ok(1.0)`); they now
  error. `mach_from_prandtl_meyer` widens its bracket, so ν between ν(50) and
  ν_max no longer fails.
- **vlm**: `solve`/`solve_multi` indexed out of bounds (panic) when the panels
  came from a different wing; they now check the panel count, span, chords,
  angles and velocity. `generate_panels` no longer overflows on huge lattices.
- **panel**: clockwise (swapped upper/lower) panels returned Cl ≈ 0 and a
  zero-thickness body returned Ok(≈0); both are now `InvalidGeometry`.
  Non-finite α is `InvalidAngle` in panel and VLM solves.
- **airfoil**: `from_digits` overflowed `u8` (panic in debug) when
  d3·10 + d4 > 255; camber with p ≥ 1 divided by zero; `surface_coordinates` panicked
  on unallocatable counts (now returns empty).
- **stability**: `trim`/`trim_at_speed` returned `Ok(NaN…)` for non-finite
  inputs.
- **propulsion**: `compute_thrust` accepted a zero propeller diameter (fuel
  burned, no thrust), η_max > 1 and negative TSFC, and returned `Ok(NaN)` for
  a NaN altitude or a non-finite propeller airspeed (now `InvalidAltitude` /
  `InvalidVelocity`).
- **cfd**: `AirfoilCfd::new` now rejects non-finite velocity, angle, altitude
  and dt, zero `pressure_iterations` (previously failed later in `step`),
  `surface_points` outside 3..=100 000 (`usize::MAX` panicked), and overflowing
  grids; interior solid cells start at rest; a domain height that disagrees
  with square cells is warned about.
- **soorat**: the camber line used the upper-surface x (8% high at the
  NACA 4415 nose); `FlowField2D::uniform` and `BoundaryLayerProfile::flat_plate`
  panicked on oversized requests; an empty Cp list reported
  (f64::MAX, f64::MIN) as its range.
- **logging**: `init()` panicked when a global subscriber was already set;
  it is now a no-op.
- **coefficients**: `max_lift_to_drag_ratio` / `cl_at_max_ld` returned NaN for
  negative AR or e; they now return 0 like `drag_coefficient`.
- **docs**: flap effectiveness formula (arccos(2cf/c − 1), was printed
  inverted); panel `gamma` (sheet strength, not total circulation); unit-chord
  convention; propeller and jet model assumptions; heat-flux recovery
  temperature; aeroacoustic level is relative only.

### Performance
Pinned A/B (`taskset -c 15`, HEAD 1.1.0 and 1.1.1 interleaved, 2–3 rounds,
3 s measurement each). The full-suite runs in `bench-history.csv` ran on a
loaded shared host (load ≈ 8 on 16 cores, plus the review harnesses during the
baseline) and moved −50% on unchanged code, so they are not used as evidence.
- vlm/rect_20x2_solve: 80.9 / 79.1 → 66.4 / 60.3 µs (−21%) — exact
  semi-infinite trailing legs replace two long finite segments
- compressible/oblique_shock_angle: 3.19 / 3.16 → 1.72 / 1.74 µs (−45%) —
  closed-form β_max replaces a nested bisection
- airfoil/naca2412_surface_100pts: 2.16 / 2.24 / 2.15 → 1.22 / 1.22 / 1.23 µs
  (−44%) — sin/cos of the camber angle algebraically (no atan/sin/cos) and a
  rotation recurrence for the cosine stations
- atmosphere/standard_density: 13 / 14 / 14 → 13 / 13 / 13 ns (parity);
  standard_pressure 12 / 13 / 13 → 12 / 12 / 12 ns (parity) — layer constants
  are precomputed at compile time
- atmosphere/pressure_altitude: 12 / 12 / 12 → 13 / 13 / 13 ns (+1 ns) — the
  price of the layer search; it now inverts all eight layers
- panel/naca0012_solve_100panels: 1.126 / 1.113 → 1.143 / 1.116 ms (parity;
  the new geometry validation is O(n))
- vehicle/light_aircraft_forces: 22 / 22 / 22 → 22 / 22 / 20 ns (parity; the
  lift slope adds one square root); coefficients/finite_wing_lift_slope 5 ns
- propulsion/compute_thrust_propeller (bench added to both trees for the
  A/B): 11 / 11 / 11 → 38 / 38 / 38 ns (+27 ns) — the propeller now reads the
  ISA density for its power lapse and momentum cap. A cheap Froude bound
  skips the cap's cube root in cruise; ideal_propeller_thrust itself is
  25 ns with one cube root (Cardano's second root is (V/3)²/∛t₁; two roots
  took 40 ns); piston_power_at_altitude 17 ns.
  compute_thrust_jet: 39 / 41 / 39 → 39 / 37 / 38 ns (parity)
- cfd/step_100x50 (feature `cfd`): 15.56 / 15.46 / 15.75 / 15.63 →
  5.88 / 7.03 / 5.92 / 5.89 ms (−60%) — pravash's periodic path (no
  MacCormack, CG instead of DST), even with pavan's body projection added
- cfd/airfoil_new_100x50: 75 / 78 / 80 / 80 → 485 / 493 µs — one-time setup
  of the cut-cell geometry and the body solver's stencil and buffers (less
  than one step)

## [1.1.0]

### Added
- **bridge** — cross-crate primitive-value bridges for badal (ISA flight conditions, effective airspeed), pravash (Cp to lift, Reynolds number), goonj (aeroacoustic power level, shock noise), ushma (stagnation temperature, heat flux, skin friction to heat)
- **integration/soorat** — feature-gated `soorat-compat` module with visualization data structures: `PanelMeshVisualization` (pressure-colored panels from solution), `AirfoilProfile` (upper/lower/camber from NACA), `FlowField2D` (velocity + scalar grid), `BoundaryLayerProfile` (thickness/transition along surface), `VortexVisualization` (filament segments with circulation)

### Updated
- hisab 1.1.0 -> 1.3.0, pravash 1.0.0 -> 1.2.0, zerocopy 0.8.47 -> 0.8.48

## [1.0.0] - 2026-03-25

API frozen. 15 modules, 276 tests (94.27% coverage), 45 benchmarks.

### Added
- **panel** — 2D Hess-Smith panel method (Cp distribution, Cl, Cd, Cm, solve/solve_multi)
- **vlm** — 3D Vortex Lattice Method (horseshoe vortices, Biot-Savart, span loading, induced drag, Oswald efficiency)
- **compressible** — isentropic flow relations, normal/oblique shock, Prandtl-Meyer expansion, Fanno/Rayleigh duct flow
- **stability** — longitudinal static stability (neutral point, static margin), flap/elevator effectiveness, trim solver
- **propulsion** — jet thrust lapse with altitude, TSFC, propeller efficiency (advance ratio model), Froude efficiency
- **cfd** — pravash Navier-Stokes integration (feature-gated `cfd`), airfoil rasterization, pressure/velocity field access, panel warm-start, boundary layer mesh parameters
- `body_to_wind()` utility in forces.rs for body→wind frame rotation

### Changed
- Dependencies updated: criterion 0.5 → 0.8, pravash 0.24 → 1.0
- `#[non_exhaustive]` added to all public structs (AeroForce, NacaProfile, AeroBody, WindField, Panel, PanelSolution, VlmSolution, WingGeometry, etc.)
- `#[inline]` added to all hot-path functions
- Magic numbers extracted to named constants (NACA coefficients, Sutherland's law, wind chill, vortex core cutoff)
- `SurfacePoints` type alias for airfoil coordinate output
- `TROPOPAUSE_TEMPERATURE` constant added to atmosphere
- ISA atmosphere docs updated for stratosphere support
- Panel/VLM post-processing extracted into shared helpers (reduced duplication)
- Re-exports expanded in lib.rs
- Degenerate geometry now logs tracing warnings instead of silent fallback

### Fixed
- Unused `PI` import in atmosphere.rs
- Unused `forces` import in examples/basic.rs
- Panel method Cm sign in solve_multi (was `+=`, corrected to `-=`)

## [0.1.0] - 2026-03-25

Initial scaffold with real aerodynamics implementations.

### Modules
- **atmosphere** — ISA standard model (troposphere + stratosphere), dynamic pressure, Mach, speed of sound
- **airfoil** — NACA 4-digit profile generation (camber + thickness), surface coordinates, presets
- **coefficients** — thin airfoil Cl, total Cd (parasitic + induced), L/D ratio, max L/D
- **forces** — lift, drag, Reynolds number, Sutherland viscosity, full force computation
- **boundary** — Blasius laminar, turbulent 1/7th power, transition detection, skin friction
- **wind** — WindField, logarithmic and power law profiles, wind chill
- **vehicle** — AeroBody (light aircraft, glider presets), altitude-dependent forces
