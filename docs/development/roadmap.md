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
  (2ρA·P²)^⅓ at rest (was 0 N); Gagg-Farrar piston power lapse (was full power at any
  altitude)
- [x] VLM dihedral in the Trefftz plane (matches near-field drag to 1e-15), dihedral
  geometry over the projected span
- [x] Panel/VLM size limits (`MAX_PANELS` 2048, `MAX_VLM_PANELS` 4096)
- [x] Stability constructors (`LongitudinalStability::new`, `ControlSurface::new`)
- [x] Geometric ↔ geopotential altitude helpers

---

## v2.0.0 — the Cyrius port (2026-12-22)

- [x] Every module, feature, test, bench and example of 1.1.1, on Cyrius 6.7.24
- [x] Every function within one error limit of its exact value ([ADR 002](../adr/002-accuracy-and-the-error-limit.md));
  [differences from Rust](conflicts.md) listed
- [x] The same bits on x86-64, aarch64 and Windows, but for the sign and payload of a NaN
- [ ] `rust-old/` removed, once nobody needs it (the maintainer's to decide)

## v2.0.1 — repairs and hardening (2026-12-23)

- [x] CFD: a laminar solver of pavan's own on cut cells, held to published solutions ([ADR 003](../adr/003-a-laminar-solver-for-the-cfd.md))
- [x] The panel method converges: an open trailing edge is closed inside the solve (NACA 0012 at 5° with 800 panels: C_l 0.5870 → 0.6043, limit 0.6038)
- [x] Thin and strongly cambered sections: C_l from the circulation, C_m from the strengths (NACA 4401 at 5° with 40 panels: C_l 0.7645 → 1.0220,
  limit 1.0110)
- [x] The panel method within the error limit for thin sections, at every angle and for perimeters from 2^−400 to 2^400
- [x] The lattice: twisted wings converge, C_m is the lift's moment, no vortex core, half the wing solved, panels checked against their wing, wings and
  segments of any size
- [x] Every function of numbers within the error limit for inputs of any size; γ from 1 up, and every Mach number, ∞ too
- [x] Atmosphere: R from the standard's p₀, ρ₀ and T₀, so that ρ at sea level is 1.225 kg/m³ exactly (was 1.225000018)
- [x] A propeller's thrust without a jump between rest and motion: the smaller of ηP/V's limit and the momentum theory's ideal (20 kW, 2 m: 1455 N → 960 N
  at rest)
- [x] A code or a number that is not looked at is a compiler warning (`#must_use`)
- [x] The accuracy gate accounts for every public function, with exact values or the reason why there are none; the fuzz harness calls every one
  but `pavan_log_init`, and every function of the library is run by a suite

For later:

- [ ] The fuzz harness on aarch64 and Windows in the gate too, and its number compared

## v2.1.0 — bridges

- [x] impetus: the air's force and torque on a rigid body by its surfaces, and a step of the world, as a bundle of its own ([ADR 004](../adr/004-bridges.md))
- [x] badal: `pavan_density_altitude`, and an aircraft's forces and trim in air of a given density
- [x] ushma: air's conductivity and Prandtl number, the recovery temperature and a flat plate's heat transfer coefficient
- [x] dravya: the shear force and the bending moment at a station of the span
- [x] The license's whole text, and a release workflow whose right to write is in its last job only

For later:

- [ ] A faster force on a rigid body: 100 bits with a bound on their error, and the exact way only where that is not enough. Written and measured for 2.1.0:
  some 35 µs a step for an aircraft of three surfaces, not 80, for 180 more lines

---

## Better models

pavan computes these models as 1.1.1 did, exactly, but the models are simplified and say so. What would be better, by impact; each changes results:

| Now | Better |
|---|---|
| CFD: laminar, so what comes out at a Reynolds number of flight is bounded and not accurate (C_l 0.50 and C_d 0.011 at 20 m/s and 5°); from about 10° there the flow separates and swings | A turbulence model with a wall function, or a boundary layer on the panels' C_p. Until then the panels and the lattice give design numbers |
| CFD: 80 of the solver's cells to the chord with the default grid. C_l at Re 1000 and 5° is 1.3 % less than with twice as many, and 8.5 % more than with half as many | Cells that are finer along the surface than away from it, fitted to the section |
| CFD: the stream crosses two of the solver's cells in one of its steps. A settled flow does not depend on that, but one that sheds vortices does: the mean C_l at Re 1000 and 10° is 0.409, and 0.402 with half that step; at Re 5000 and 5° it is 0.186, and 0.173 | A step chosen by the flow's own rate of change, or a scheme of the third order in time |
| CFD: only the right edge lets the air out. A steep stream's wake leaves through an edge that sets its speed, 40 chords away, and a step takes up to 1.8 times as long | Edges that let the air out wherever it leaves |
| Static thrust: ηP/V's limit at 2500 rpm or the momentum theory's ideal, whichever is less; the ideal is an upper bound (fixed-pitch propellers reach ≈ 0.63 of it) | A figure of merit, a new field of the propeller, and its speed of rotation |
| Every piston engine is naturally aspirated (Gagg-Farrar) | A critical altitude for charged engines |
| Propeller efficiency η_max(1 − e^(−5J)) | A propeller's measured C_T(J) and C_P(J), or blade elements |
| Jet thrust σ^0.7, whatever the Mach number; a fixed TSFC; efficiency 1 | A lapse with Mach number, θ₀ and δ₀ (Mattingly's), and TSFC with √θ |
| `pavan_trim` measures α from the zero-lift line and leaves out the elevator's lift | C_L0 and C_Lδe |
| The whole aircraft does not stall: C_L = C_Lα sin α at every angle | A greatest C_L, and Viterna and Corrigan's relations after it (NTRS 19830010962) |
| The whole aircraft has no pitching moment | C_m0 + C_mα α, with pitch damping and the elevator |
| The panel method and the lattice: no viscosity, no compressibility | A boundary layer on the panels' C_p; Prandtl-Glauert or Kármán-Tsien |
| Panels of constant strength, of first order: with 200 panels C_l of NACA 0012 at 5° is 0.4 % off, and with 40 panels the pressures of a section 1 % thick are no use. At some points the error is larger than 2.0.0's ([the list](conflicts.md)) | A vorticity that is linear along each side, with the Kutta condition γ(first) + γ(last) = 0: NACA 0012's lift to 0.01 % with 200 sides |
| Last sides of unlike length: the Kutta condition compares speeds at unlike distances from the edge. With 80 points above and 40 below, NACA 0012 has a C_l of 0.0074 at 0°. On 4,800 outlines of NACA sections at four angles, unlike or not, the error of C_l has a root mean square of 0.049 (2.0.0: 0.119), and that of C_m 0.014 | The longer last side divided inside the solve, in steps down to the length of the shorter: 0.017 and 0.007. It was written and measured for 2.0.1, and is not tested yet |
| A thick base, 3 % of the way round the body or more, between last sides of unlike length is taken off the thickness: C_l is 0.125 off with a base of 5 % of the chord and 0.49 with 20 % | A base of panels, with the longer side divided: 0.083 and 0.215 |
| A side that the caller draws across the trailing edge takes the Kutta condition: NACA 0012 has a C_l of −0.22 at 0° | Leave it out in `pavan_panels_from_surface`, by a rule that tells it from a real last side |
| Flat lattice panels, evenly spaced along the chord; strips of one width. Ten a side, with one or two panels a chord, have the span efficiency 1.5 % high at 45° of sweep and an aspect ratio of 10, 5 % at 20, and 14 % at 75° of dihedral and one of 6 | Cosine spacing along the span and the chord, and camber in the lattice |
| The lattice's C_m is the lift's alone: the induced drag's part, nothing for a flat wing, was 1 to 4 % with 5 to 30° of dihedral | The moment of the whole force on the bound vortices |
| Finite-wing lift slope (Helmbold): unswept, incompressible | Diederich's or Polhamus's, with sweep and Mach number |
| Turbulent layers: 0.37 x/Re^(1/5), 0.027/Re^(1/7), a transition at Re = 500,000 | Prandtl-Schlichting or Kármán-Schoenherr; a transition by pressure gradient (Michel's) |
| Turbulent thickness 0.37 x/Re^(1/5) beside the friction 0.027/Re^(1/7): two different fits | The friction's own partner, 0.16 x/Re^(1/7) (White): 8.5 % less at Re = 5e5, 4.8 % less at 1e6, 8.6 % more at 1e7, 23.9 % more at 1e8 |
| Above 84.852 km: isothermal, and still air of one composition | US76's upper atmosphere to 1000 km |
| Aeroacoustic power: Lighthill's scaling, a level relative to 1e-12 W; shock noise by a ramp | A spectrum for the source |
| Heating: a smooth flat plate from a sharp edge, laminar or turbulent; `pavan_skin_friction_to_heat_flux` by Reynolds' analogy without the Prandtl number | Fay-Riddell at a stagnation point; Pr^(−2/3) in that analogy; a stretch of transition |
| Hot air: c_p is 7/2 R at every temperature, 5 % low at 600 K and 14 % at 1000 K, and the Prandtl number with it | c_p(T) by NACA Report 1135, eq. 178 |
| A rigid body's surfaces do not stall, and none knows of another's wake: a tailplane has the wind and not the wing's downwash | A greatest C_L with Viterna and Corrigan's relations after it, and a downwash from the wing's lift |

## Future (demand-gated)

- NACA 5-digit and custom coordinate import

## v2.0 criteria

Written for 1.1.1, before the port was to be 2.0.0:

- [x] CFD coefficients validated against panel/VLM and published data: met by 2.0.1. NACA 0012 at Reynolds numbers from 100 to 1000 and 0° to 10° has a C_l
  inside the range of published solutions and a C_d within 2.1 % of them; a flat plate has McLachlan's drag within 0.5 %, and at 30° and 60° to a stream of
  Re 5 or 20 the published C_l and C_d within 2.2 % ([ADR 003](../adr/003-a-laminar-solver-for-the-cfd.md)). The panel method's lift, 0.61 at 5°, is no
  measure there: friction takes half of it. Reynolds numbers of flight are not covered: at 20 m/s and 5° the CFD has 0.50, and 0.54 on a finer grid
- [x] Finite-wing vehicle model consistent with the VLM: for aspect ratios of 2 to 23 its lift slope is above the converged lattice's by 4.4 to 7.6 % for
  rectangular wings and by 1.7 to 5.7 % for wings of taper 0.4 to 0.5
