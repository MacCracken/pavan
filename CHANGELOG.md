# Changelog

## [Unreleased]

## [2.1.1] - 2026-12-24

The force on a rigid body in 61 % less time. No public name, argument, JSON document or result changes: the force and the torque are those of 2.1.0 to
the bit in all of 469,800 values that were compared, 453,600 of them from rows that the accuracy gate does not send. Move the tag.

### Added
- **physics** — tests of the bounds: 40,000 numbers of 2,000 bodies against the exact way, whatever cancels in them, and sums and products of numbers with
  errors that are known. 14 faults put into the source on purpose are all found. A bench of a force that needs the exact way, `physics/force_exactly`.

### Changed
- **physics** — `pavan_physics_force`, `_apply` and `_step` work a force out with 100 bits and a bound on the error of each number. Only where one is not
  known to 2^−60 of itself are all worked out exactly, as 2.1.0 did for every force ([ADR 004](docs/adr/004-bridges.md)).
- **physics** — a force takes memory only where the exact way is needed, so that `PAVAN_ERR_OUT_OF_MEMORY` comes for fewer calls.
- **roadmap** — [the roadmap](docs/development/roadmap.md) has only what is left to do, by release from 2.2.x on. What was done is here, and how the lift
  slope of the whole aircraft compares with the lattice's is in [the guide](docs/guides/getting-started.md#what-each-model-covers).

### Performance
- 2.1.0 and 2.1.1 in turns, the least of ten runs of each, on a 16-core x86-64 machine that other programs kept busy (load 22):
  - `physics/step_one_aircraft`, an aircraft of three surfaces in flight: 94.1 → 36.3 µs (−61 %), of which impetus's own step is 4.8. On a quiet machine 2.1.0's
    is 76.6 µs, and by the same ratio 2.1.1's is some 30.
  - `physics/force` and `physics/apply_three_surfaces`, for round numbers, whose exact products are short: 10.3 → 10.9 µs (+6 %) and 25.8 → 26.7 µs (+4 %).
  - `physics/force_exactly`, a force that needs the exact way, after the 100 bits were tried: 24.7 → 34.1 µs (+38 %).
- `bench-history.csv` has a block for 2.1.1 from the same busy machine, on which the benches that did not change took 1.36 times as long as in 2.1.0's block.
  The two blocks are not to be compared.

## [2.1.0] - 2026-12-24

What pavan answers beside impetus, badal, ushma and dravya ([ADR 004](docs/adr/004-bridges.md), [the guide](docs/guides/bridges.md)). No public name, no
argument and no JSON document of 2.0.1 changes, and no result: the 55,371 rows that the accuracy gate sends for 2.0.1's functions give the same 1,771,872 bytes.
Move the tag; a program that uses no bridge vendors nothing new.

### Added
- **physics**, `dist/pavan-physics.cyr` — the air's forces on impetus 2.0.0's rigid bodies: a bundle of its own on its 3D profile, behind the feature
  `physics`. The core needs neither.
  - `PavanSurface`, `pavan_surface_new`: a wing, a tailplane, a fin or a ball. It is a `PavanAeroBody`, the way its upper side faces (or nowhere: drag only) and
    the point where its force acts, in the body's axes.
  - `PavanPhysicsAir`, `pavan_physics_air_uniform`, `pavan_physics_air_standard`: a wind, and one density or the standard atmosphere's at the body's height.
  - `pavan_physics_force`: the force and the torque on a surface, from the wind less v + ω × r. The lift is C_Lα sin α cos α across the stream: that of
    `pavan_aero_body_compute_forces` times cos α, 1.5 % less at 10° and none broadside. All sums and products in it are exact, so that nothing is lost to what
    cancels in a turned or a spinning body.
  - `pavan_physics_apply`: the forces on all of a body's surfaces, handed to impetus, or none of them where one is refused. In still air a body that is as good
    as at rest is given none, or impetus would never let it sleep.
  - `pavan_physics_step`, `PavanCraft`: the forces on every craft, then one step of the world.
  - JSON for `PavanSurface` and `PavanPhysicsAir`.
- **atmosphere** — `pavan_density_altitude`: the geopotential altitude where the standard atmosphere has a density, the inverse of `pavan_standard_density` in
  every layer. 35 °C at sea level's pressure is 693.5 m. In other air than the standard's it is what an engine takes.
- **vehicle**, **stability** — `pavan_aero_body_compute_forces_in_air` and `pavan_trim_at_speed_in_air`: an aircraft's lift, drag and trim in air of a density,
  as `badal_atmospheric_state_density` has it. At the density of an altitude they give the bits of their namesakes there.
- **forces** — `pavan_air_thermal_conductivity`, by eq. 53 of the U.S. Standard Atmosphere, 1976, and `pavan_air_prandtl_number`: 0.025326 W/(m·K) and 0.710 at
  15 °C. The standard contradicts itself by 0.14 % there: its equation and its table 10 have 0.025326, and its table III 0.025362. pavan has the equation's.
- **boundary** — `pavan_recovery_temperature` and `pavan_plate_heat_transfer_coefficient`, the T_fluid and the h of ushma's `us_boundary_convective`, for a
  laminar and a turbulent layer.
- **loads** — `pavan_vlm_span_load` and the record `PavanSpanLoad`, with its JSON: the shear force and the bending moment of the air at a station of a solved
  wing, for `dravya_shear_stress_beam` and `dravya_bending_stress`. The shears at the root's two sides add up to q S C_L.
- **fuzz** — the harness calls the new functions too. The force on a body is held to leaving its result when there is no memory for it.
- **examples** — `physics.cyr`, a model glider let go in a crosswind; `weather.cyr`, a hot day at a high airfield; `heating.cyr`, a plate at Mach 2 in the
  stratosphere; `loads.cyr`, a wing's loads and the stress in its spar.
- **accuracy** — 113 functions (were 101) and 131,571 values (were 101,432), all within the limit of 16. The worst of the new ones: thermal conductivity 2.67,
  density altitude 2.56, Prandtl number 2.06, the force on a surface 1.55, span load 1.55, forces in air 1.08, heat transfer coefficient 0.98, recovery
  temperature 0.79, trim in air 0.69. `exact.py` takes as many bits for the force on a body as its products need: with 400 it was itself wrong for one of
  them.

### Changed
- **LICENSE** holds the whole text of the GNU General Public License, version 3. It only named the license and pointed to it. The terms are the same:
  GPL-3.0-only.
- **vehicle**, **stability**, **propulsion**, **bridge** — the comments of the functions that take an altitude name `pavan_density_altitude` and the functions
  in air of a density. They asked for a density altitude, which pavan could not give.
- **gates**, **release** — `lock` resolves both partners (`cyrius deps --features cfd,physics`); `bundles` wants every bundle of `cyrius.cyml`; `version` and
  `scripts/version-bump.sh` hold `docs/guides/bridges.md` to the tags too; the release's text names impetus beside pravash.

### Fixed
- **CLAUDE.md** named a `make check` that does not exist: it is `bash scripts/gates.sh`. It promised the same bits on every target without the exception that
  [ADR 002](docs/adr/002-accuracy-and-the-error-limit.md) makes: the sign and payload of a NaN are the processor's.

### Security
- **The release workflow** has the right to write to the repository in its last job only. That job checks no source out and runs no toolchain: it takes the
  files that the job before it built, checks their SHA-256 sums and publishes them. The whole workflow had that right.
- **SECURITY.md** says how long a force on a rigid body may take for numbers from outside: some 15 ms, where a flight's take 25 µs.

### Performance
- The benches of 2.0.1's functions take as long as they did: 0.96 times at the median, 1.05 at the most.
- New, least of five runs on a 16-core x86-64 machine with a load of 4.6 ([all of them](docs/benchmarks.md)): `atmosphere/density_altitude` 115 ns,
  `vehicle/light_aircraft_forces_in_air` 162 ns, `stability/trim_at_speed_in_air` 187 ns, `boundary/plate_heat_transfer_turbulent` 237 ns,
  `loads/span_load_20x2_root` 1.1 µs, and `physics/step_one_aircraft`, an aircraft of three surfaces in flight, 76.6 µs, of which impetus's own step is 3.9 µs.

## [2.0.1] - 2026-12-23

Repairs and hardening, and no new features. Results that differed from the accurate ones have changed: [each, with both
values](docs/development/conflicts.md). [The audit](docs/audit/2026-12-23-audit.md) says what was looked at, and what is open.

### Breaking
No public function's name or arguments change, and no JSON document. What a program written for 2.0.0 can meet:
- **Ordinary results change.** Stored 2.0.0 results have to be made again. The first three were the conflicts that 2.0.0 left open:
  - **atmosphere**: the density at sea level is exactly 1.225 kg/m³ (was 1.225000018). `PAVAN_GAS_CONSTANT_AIR` is p₀/(ρ₀T₀) = 287.052874247… J/(kg·K),
    where it was the rounded 287.05287. From −5 to 84.852 km pressures change by up to 1.9e-7 of themselves, densities by 1.7e-7, the speed of sound by 7.4e-9.
  - **cfd**: the flow comes from a laminar solver of pavan's own ([ADR 003](docs/adr/003-a-laminar-solver-for-the-cfd.md)), held to published solutions. NACA
    0012 on the default grid, settled, 2.0.0 → 2.0.1:

    | Re | α | C_l | published | C_d | published |
    |---:|---:|---|---|---|---|
    | 100 | 0° | −0.001 → 0.000 | 0 | 0.343 → 0.415 | 0.412 to 0.416 |
    | 100 | 5° | 0.374 → 0.268 | 0.265 to 0.272 | 0.366 → 0.425 | 0.422 to 0.423 |
    | 500 | 0° | −0.001 → 0.000 | 0 | 0.174 → 0.172 | 0.170 to 0.178 |
    | 500 | 5° | 0.365 → 0.268 | 0.256 to 0.268 | 0.209 → 0.181 | 0.178 |
    | 500 | 10° | 0.570 → 0.420 | 0.408 to 0.431 | 0.294 → 0.207 | 0.200 to 0.203 |
    | 1000 | 0° | −0.001 → 0.000 | 0 | 0.142 → 0.119 | 0.119 to 0.120 |
    | 1000 | 5° | 0.352 → 0.245 | 0.231 to 0.248 | 0.179 → 0.127 | 0.128 |
    | 1000 | 10°, mean | 0.497 → 0.409 | 0.397 to 0.421 | 0.268 → 0.169 | 0.165 to 0.167 |

    At 20 m/s and 5°, Re 1.4 million, C_l settles at 0.50 (was 0.32) and C_d at 0.011 (was 0.14). There is no turbulence model: these are no design numbers.
    A flat plate at Re 20 and 60°: C_l 1.557 → 0.826 (published 0.817) and C_d 2.877 → 1.904 (1.891).
  - **citations**: each was looked up, and the wrong ones are corrected (Documentation, below). No result changes for it.
  - **panel**: C_l and C_m of every section. NACA 0012 at 5° with 100 panels: C_l 0.6004 → 0.6087, C_m −0.0074 → −0.0063.
  - **vlm**: C_m of every wing, and C_L and C_Di of a twisted one; other wings' change in the last bits.
  - **propulsion**: the thrust of a weak engine's propeller at rest. 30 kW, η_max 0.8, on 1.9 m: 1842.193 N → 1515.789 N.
- **cfd**: these settings are refused, and the message has the limit. Take a shorter timestep, a smaller grid or another section:
  - a timestep in which the stream crosses more than 128 cells, or longer than 64 dx²/ν (`PAVAN_ERR_COMPUTATION`);
  - `pressure_iterations` over 100,000 (`PAVAN_ERR_COMPUTATION`);
  - a grid of more than 2^24 cells, or one for which the solver needs more than 2^22 of its own, as 6000 × 100 (`PAVAN_ERR_INVALID_GEOMETRY`);
  - a section with a NaN or an infinity, or one that goes more than 10 chords from its chord line (`PAVAN_ERR_INVALID_GEOMETRY`);
  - an altitude where the standard atmosphere has no air left (`PAVAN_ERR_INVALID_ALTITUDE`).
- **cfd**: the fields of `PavanAirfoilCfd` are others. `s.config.dt` is `s.dt`, and `s.grid.pressure` is never written. Read a simulation through
  `pavan_airfoil_cfd_snapshot` and the field functions, `pavan_airfoil_cfd_pressure_field` for the pressure. A snapshot is the state after the last step; 2.0.0
  worked C_l, C_d and C_m out of the fields when it was asked. The first column of the picture is no longer exactly the stream.
- **vlm**: panels have to be what `pavan_vlm_generate_panels` makes of the same wing, number for number (`PAVAN_ERR_INVALID_GEOMETRY`). Generate those that
  2.0.0 made again. Also refused: a twist of 90° or more, and with `PAVAN_ERR_COMPUTATION` a span of more than some 2^500 chords, and a wing so slender for its
  panels that a circulation is lost in the rounding, such as an aspect ratio below about 1e-4 with 256 panels a chord.
- **vlm**, **linsolve**: in the solvers' inner records `PavanWingCut.sin_twist` is `twist` now, the angle itself, and `PavanSystem` has two more fields.
- **panel**: panels that cross, also once the trailing edge is closed, that run back over the one before or have no length, or a middle on another panel's end
  (`PAVAN_ERR_INVALID_GEOMETRY`). 2.0.0 gave such a body numbers. Correct the outline: the message names the panels. A perimeter below 2^-400 or above 2^400
  is refused too; scale the chord to 1.
  So is a point too many behind the trailing edge, where the gap then runs back over half or more of a last panel: end each surface at its own last point.
- **stability**: `pavan_trim_at_speed` refuses an infinite wing area, and a density or dynamic pressure below 2^-1022, from about 3900 km up
  (`PAVAN_ERR_COMPUTATION`).
- **Codes that change**, for a program that compares them:
  - a panel with a number that is not finite is `PAVAN_ERR_INVALID_GEOMETRY`; it was `PAVAN_ERR_COMPUTATION` in a middle, normal or tangent;
  - memory that is refused in the CFD is `PAVAN_ERR_OUT_OF_MEMORY` everywhere; it was `PAVAN_ERR_COMPUTATION` inside pravash.
- **Messages** of the solvers, the thrust, the trims and the JSON readers change where they were not true for the input. Compare codes, not texts.
- **Compiler warnings**: 67 more functions are `#must_use`, the solvers, the simulation's `_new`, `_step` and `_run`, and every `_to_json` and `_from_json`
  among them. A call that drops the code warns: test it, or keep it in a variable.
- **logging**: `pavan_log_init` sets the level of pavan's own events only. It set sakshi's, the whole process's: call `sakshi_set_level` for that.

### Added
- **owned**: `pavan_buf_add_point(b, x, y)` and `pavan_buf_add_f64(b, x)`, to fill a list such as measured points for `pavan_panels_from_surface`.
- **Accuracy gate**: 101 functions (were 83) and 101,432 values (were 30,941), of any size, solvers included. The worst is at 3.81 of 16 (was 11.0). A public
  function without an exact value fails, unless a reason is written down.
- **tests**: `memory`, `drawing`, `solver_parts` and `cfd_parts` are new. The suites have 4,894 checks.
- **gates**: the steps `modules` (every source file is in a bundle), `version` (the documents name this one), `results` (a public function whose result says
  something is `#must_use`) and `fuzz-reach` (the harness calls every function).

### Changed
- **cfd**: the caller's timestep is split into up to 256 steps of the solver's. The automatic timestep has no floor of 1e-12 s any more.
- **cfd**: `pressure_iterations` is the least limit on a solve that ends at its tolerance, and `use_multigrid` 0 is slower and gives the same flow.
- **cfd**: the air goes on for 5 chords ahead of, over and under the section and 8 behind it, whatever the grid shows; for 40 on every side where the stream is
  steeper than some 20° or comes from behind; and for 40/Re, up to 1000, below Re 8. pravash's grid only holds the picture.
- **cfd**: a cell of the picture is solid when its middle is in the section. It was when the section covers all of it.
- **cfd**: `pavan_airfoil_cfd_init_from_panel` shows the panels' pressure until the next step, and no longer changes the flow.
- **panel**: C_l comes from the circulation and C_m from the strengths, not from the pressures at the panels' middles. C_d stays the pressures' sum. An open
  trailing edge is closed inside the solve. `cp` still has one value for each panel given.
- **vlm**: half the wing is solved, so each circulation is its mirror's to the bit. The largest lattice's matrices take 101 MB (were 270).
- **json**: a refusal says what is wrong with the document. For a count of −1, 2.5 or 2^63: `expected a whole number from 0 to 2^63 - 1, in digits alone`.
- **gates**: coverage has to be 100 % (was 80 %). A program without an end is stopped after `GATES_LIMIT` seconds, 1200 unless it is set.
- **bench-history.sh** writes the least of five runs (was of one), and the machine's load.

### Fixed
- **Numbers of any size.** A product or quotient that leaves the f64s on the way to an ordinary answer no longer spoils it, in **coefficients**, **forces**,
  **boundary**, **wind**, **vehicle**, **propulsion**, **stability**, **bridge**, **compressible**, **airfoil**, **panel** and **vlm**.
  `pavan_lift(1e200, 1e200, 1e-300)` was ∞ and is 1e100.
- **atmosphere**: a layer's boundary belongs to the layer above. The temperature at 11 km is 216.65 K (was 216.64999999999998).
- **compressible**: a large γ no longer costs digits or an answer. ν(2, γ = 1e6) 6.141848316339e-7 → 6.141848316374e-7; past 2.8e5 area ratios were refused.
- **compressible**: M = ∞ and γ = 1 have their limits where they gave a NaN. `pavan_oblique_shock_angle` answers above Mach 1.3e154 (was refused).
- **compressible**: next to Mach 1, A/A* is never below 1 and Rayleigh's T₀/T₀* never above it. Both missed by an ulp or two.
- **compressible**: `pavan_oblique_shock_mach` was wrong where β − θ is next to a multiple of π: with M = 9.407816352551285, β = 3.1407020669259706, θ =
  1.386868872078896e-6 and γ = 1.4 it gave 9.393188783767911, and gives 9.393188783769068. Beside a multiple far from 0 it had nothing right (M = 2, β =
  8029622703.971658, θ = −3.909921011839251e-7: 2 → −5.844446960843606e26). It was 0 where M₁ sin β is below the f64s (M = β = 1e-200, θ = 0: now 1e-200) and
  a NaN where β − θ is past them, and it dropped a part of angles of very different sizes (M = 2, β = 0.7, θ = 1e20: 1.2273 → 0.8034). The shocks of a real
  flow were within the limit.
- **propulsion**: a propeller's thrust no longer jumps as it moves off: at rest too it is the smaller of the ideal and ηP/V, here its limit.
- **propulsion**: a jet has its thrust above about 3900 km. 50 kN at 5000 km: 0 → 9.22e-273 N. An engine without thrust gives 0 everywhere.
- **stability**: the moment `pavan_trim` leaves over is exact (one ordinary trim in 10,000 was past the limit). `pavan_flap_effectiveness` is never above 1.
- **bridge**: `pavan_flow_to_aeroacoustic_power_db` was 3 dB off in one case (404.76 for 401.76), and −∞ at an infinite sound speed, now 0.
- **bridge**: `pavan_mach_to_shock_noise_db` at Mach 0.8001: 0.0028571428571425423 → 0.0028571428571438112. No lift is 0, not −0, in
  `pavan_cp_to_lift_per_span`.
- **forces**, **wind**: infinite inputs that have an answer give it, not a NaN: an infinite wind has a chill of −∞.
- **airfoil**: a station on the camber's position is on the right one of the two parabolas. It was the rounding that chose.
- **panel**: more panels no longer make the lift worse; the flow went through the gap at the trailing edge. NACA 0012 at 5°, 800 panels: C_l 0.5870 → 0.6043
  (limit 0.6038). Over 1,350 NACA sections with as many points above as below, at five angles, the error's root mean square goes from 0.240 to 0.051 in C_l and
  from 0.091 to 0.017 in C_m. C_l is worse at 744 of the 6,750 points.
  With 80 points above and 40 below, NACA 0012's C_l at 0° goes from 0.0113 to 0.0074, and with 400 and 200 from 0.0044 to 0.0013; it should be 0.
- **panel**: a tail that is thin beside its trailing edge no longer spoils the lift. With a neck an eighth as high as the edge, C_l at 0.1 rad was 3.148 and is
  0.702 (limit 0.694).
- **panel**: thin sections and small angles are within the error limit (figures were up to 5 million of 16). NACA 4401 at 5°, 100 panels: C_l 0.8704 → 1.0135
  (limit 1.0110).
- **panel**: two points at the trailing edge that differ by rounding alone change nothing. A C_l of 0.567 became 0.358 or 0.777.
- **panel**: `pavan_panels_from_surface` may write over one of its own surfaces (it gave no panels and no error), and keeps its list when memory is refused.
- **vlm**: a twisted wing's result converges; its trailing legs left the sheet. 8 × 1 m, 5° of washout, at 1°, 160 strips a side: C_Di 0.0019860 → 0.0011889.
  The twist is the angle given (was the arctangent of its sine).
- **vlm**: C_m is the moment of the lift, its height and the angle's cosine included. Aspect ratio 6: −0.08858 → −0.08824; 8 with 30° of dihedral: −0.09176 →
  −0.12425.
- **vlm**: no vortex core takes influences away on slender or strongly swept wings: at an aspect ratio of 0.001 the lift was 3,334 times too large. Every
  lattice is within the error limit (ordinary ones had figures up to 192 of 16), and a coefficient past the f64s is `PAVAN_ERR_COMPUTATION`, not a success.
- **vlm**: a wing so small that a panel's area is 0 as an f64, such as one of 2^-560 m, is solved, and its panels are no "degenerate" ones. It was refused as
  singular, and with dihedral its panels had no lean.
- **cfd**: mirror images have exactly mirrored forces. On 100 × 50 cells, after 100 steps, 2.0.0 gave C_l 0.3164 and −0.3186 at ±5°, and −0.0013 at 0°.
- **cfd**: lift grows evenly with camber and thickness; the body grew a cell at a time. NACA 2412 at 0° and 20 m/s, after 600 steps: C_l −0.044 → 0.256.
- **cfd**: air is conserved (70 % of the divergence was left), and the drag is the force on the surface (it depended on the box it was summed on).
- **cfd**: a success has finite numbers, and after a step that failed every later one is refused.
- **cfd**: a dropped simulation is refused by `pavan_airfoil_cfd_init_from_panel` and has a snapshot of zeros. Both ended the process.
- **cfd**: `pavan_bl_mesh_params` gives the same at −50 m/s as at 50 (gave no layer), and NaN for a NaN altitude (gave sea level's).
- **soorat**: the camber line comes from its own equation. NACA 2412, 1000 points, point 998: 1.6482241222250463e-7 → 1.6482241222258883e-7.
- **soorat**: `cp_min` and `cp_max` pass over a NaN wherever it is, and `pavan_flow_field_uniform` gives an empty field whichever allocation is refused.
- **json**: `pavan_flow_field_to_json` and `pavan_airfoil_profile_to_json` into the record's own name never ended. They do now.
- **logging**: a boundary layer without memory warns, as in 1.1.1.
- **gates**: a lint warning, a build's first warning, a NaN figure, a step that was killed and an unknown step's name fail. They passed.

### Security
- **soorat**, **error**: `pavan_vortex_set_add` of one of the set's own filaments, and `pavan_error_display` into the error's own message, read freed memory.
- **cfd**: a settings document of 200 bytes could keep a step busy for years or ask for any amount of memory. The limits above end that.
- **fuzz**: the harness missed 39 of 199 public functions and never solved a section. It calls all but `pavan_log_init`, refuses memory at every allocation,
  and sees leaks and memory that nobody wrote.
- **CI**, **release**: the Cyrius installer is fetched at the pinned version's tag (was `main`), and checkouts keep no credentials.

### Performance
x86-64, 2.0.0 → 2.0.1, the least of five runs. [All benches](docs/benchmarks.md).
- Faster, for half of the wing is solved: `vlm/rect_10x2_solve`, `rect_20x2_solve`, `rect_40x2_solve`, `tapered_20x2_solve`, `solve_multi_5_alphas_20x2`:
  123 → 89.4 µs (−27 %), 500 → 306 µs (−39 %), 2.13 → 1.13 ms (−47 %), 501 → 306 µs (−39 %), 777 → 477 µs (−39 %).
- Faster: `airfoil/naca2412_surface_100pts`, `coefficients/finite_wing_lift_slope`, `wind/wind_chill`, `boundary/skin_friction_turbulent`,
  `propulsion/jet_thrust_at_altitude`, `propulsion/compute_thrust_jet`, `compressible/mach_from_area_ratio`: 28.3 → 17.2 µs (−39 %), 121 → 57 ns (−53 %), 372
  → 283 ns (−24 %), 217 → 159 ns (−27 %), 227 → 128 ns (−44 %), 248 → 154 ns (−38 %), 1.5 → 1.3 µs (−9 %).
- Faster, a settled step with the default settings: `cfd/step_default_200x100` 46.6 → 30.7 ms (−34 %).
- Slower, for pairs of f64s and the search for panels that cross: `panel/naca0012_solve_50panels`, `_100panels`, `_200panels`, `solve_multi_5_alphas_100p`:
  1.15 → 2.02 ms (+76 %), 5.33 → 8.68 ms (+63 %), 25.4 → 35.7 ms (+40 %), 8.41 → 10.9 ms (+30 %).
- Slower, for numbers of any size: `forces/lift`, `forces/reynolds_number`, `coefficients/max_ld_ratio`, `stability/trim`, `stability/trim_at_speed`: 7 → 21
  ns (+200 %), 9 → 22 ns (+144 %), 12 → 39 ns (+225 %), 86 → 134 ns (+56 %), 160 → 238 ns (+49 %). One segment of a vortex, `vlm/biot_savart_segment`: 164 →
  363 ns (+121 %).
- Slower at angles that no shock has: `pavan_oblique_shock_mach`, which has no bench, with β and θ 2 rad or more apart, 199 → 580 ns. An ordinary shock takes
  201 → 217 ns, the least of 15 windows on a busy machine.
- Slower, for a solve that reaches its tolerance, and the cut cells: `cfd/step_100x50`, `cfd/airfoil_new_100x50`:
  10.7 → 33.0 ms (+209 %), 354 µs → 3.58 ms (+911 %).
- Slower on small grids: a step costs what the solver's own grid does, however few cells the caller's has. CPU time a step, 2.0.0 → 2.0.1, on a nearly idle
  machine: 20 × 10 cells 0.19 → 13.0 ms, 60 × 30 2.7 → 13.2 ms, 100 × 50 10.1 → 13.4 ms, and 200 × 100 52 → 35 ms. Without multigrid 60 × 30 2.3 → 36.5 ms and
  100 × 50 9.1 → 35.7 ms. On grids of up to 200 × 100 a stream steeper than some
  20° takes 1.6 to 1.8 times as long as a level one.

### Documentation
- Citations corrected: Blasius's constants are Majdalani and Xuan's (2020), not Boyd's; Fanno and Rayleigh flow are Çengel and Cimbala's tables A-15 and A-16,
  not NACA Report 1135's; ν is its eq. 171c, not 171a; the power lapse is Gagg and Farrar's, not Ferrar's; the open sea's roughness length is 0.0002 m, not
  0.001; the link for 0.027/Re^(1/7) was dead.
- Comments say what a function assumes: the standard atmosphere's air, no stall, the axes, the way a wind blows, γ of at least 1, and which buffers a call may
  read as it fills them.
- **SECURITY.md** says what is fuzzed, what fuzzing does not find, and how memory and time grow with the counts passed. A deeply nested JSON document takes up
  to 130 KB of stack to read, on Windows (116 KB was given, which is x86-64's on Linux).
- The same bits on every target are promised but for the sign and payload of a NaN: the sign of one that the processor makes, as of ∞ · 0, is set on x86-64
  and Windows and clear on aarch64. So it was in 2.0.0, and no text shows it.
- The tests' values of NACA 0012 and 2412 were pavan's own with 100 to 200 panels. They are the converged ones now, from another method.

## [2.0.0] - 2026-12-22

pavan is now a Cyrius library ([ADR 001](docs/adr/001-cyrius-port.md)), for Cyrius 6.7.24. Every feature of 1.1.1 is carried over, and its results are
now held to exact values ([ADR 002](docs/adr/002-accuracy-and-the-error-limit.md)).

### Breaking
- **The Rust crate ends with 1.1.1.** Names keep their words: `atmosphere::standard_density` is `pavan_standard_density`, `NacaProfile` is `PavanNacaProfile`.
  Functions that can refuse return a code and write through a pointer; lists are `PavanBuf`s that the caller drops.
  [The guide](docs/guides/getting-started.md#coming-from-the-rust-crate) has a table. JSON is unchanged, to the byte.
- **Results differ where 1.1.1's were not accurate**: [each one, with both values](docs/development/conflicts.md). The largest at ordinary inputs:
  - **boundary**: the laminar thickness is 1.8 % less (Blasius's 4.90999 for 5.0), and its skin friction 0.017 % more (0.66411 for 0.664).
  - **forces**: viscosity follows US76, 1.7894e-5 Pa·s at 15 °C; it was 0.005 % low.
  - **propulsion**: 2500 rpm is 41.6667 rev/s (was 41.7), 0.013 % more cruise thrust in the example case. At sea level an engine gives exactly its rated thrust.
  - **compressible**: Mach numbers from an area ratio or a Prandtl-Meyer angle, and oblique shock angles, are solved to the last bits (were within 1e-10 to 1e-12);
    γ = 1 is its limit, not 1.
  - **coefficients**, **stability** and others: only a true zero is zero. Anything below 2.2e-16 was, whatever its unit.
  - **cfd**: the surface's slope in the first and last 1 % of the chord was half of what it is. C_l of NACA 0012 at 5° is 0.07 % more.
- **soorat**: the visualisation types are always built. **logging** is `-D PAVAN_LOGGING`, and **cfd** a bundle of its own, `dist/pavan-cfd.cyr`, on pravash 2.0.1.

### Added
- **Accuracy gate** — `scripts/oracle`: every function against its exact value at 400 bits, about 31,000 values, with one error limit for all. The worst
  result is at 11.0 of 16.
- **One result on every target** — x86-64, aarch64 and Windows give the same bits, which `scripts/gates.sh` checks for the functions, the solvers and the CFD.
- **error** — `PAVAN_ERR_OUT_OF_MEMORY` and `PAVAN_ERR_DESERIALIZE`. Memory that is refused no longer aborts the process.
- **tests** — seven suites, a fuzz harness, and twins of the criterion benches.

### Changed
- **panel**, **vlm**: hisab is no longer a dependency. Solutions are refined until their last bit is settled.
- **boundary**: the turbulent friction 0.027/Re^(1/7) is attributed to White (was Schlichting). The value is the same.

### Performance
- Accuracy costs time: the median bench takes 10 times as long as in Rust ([all 62](docs/benchmarks.md)). `atmosphere/standard_density` 13 ns → 138 ns,
  `panel/naca0012_solve_100panels` 1.04 ms → 6.61 ms, `vlm/rect_20x2_solve` 56.6 µs → 642 µs, `cfd/step_100x50` 8.26 ms → 13.7 ms.
- `compressible/oblique_shock_angle` 1.5 µs → 0.69 µs.

### Removed
- The Rust crate's build files. Its source is in `rust-old/`, unchanged.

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
- **vlm**: wings with dihedral. The Trefftz-plane induced drag treated the
  wake as flat (spanwise distances only), and the panels were raised by
  |y|·sin Γ over the projected span, so a 30° wing was built at 26.6°. The
  wake trace now uses full y–z distances and each strip's own normal, and
  panels rise by |y|·tan Γ. CDi now equals a near-field Kutta–Joukowski
  integration to 1e-15 at any dihedral. AR 8 rectangular, α = 5°, 30°
  dihedral: CL 0.3738 → 0.3670, CDi 0.005702 → 0.005241 (was 8.8% high),
  e 0.975 → 1.023; at 10°: CDi 0.006342 → 0.006308. Span efficiency is
  referenced to the projected span, so a non-planar wing can exceed 1. Flat
  wings are unchanged.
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
- **atmosphere** — `geopotential_altitude` and `geometric_altitude` convert
  between geometric and geopotential metres with the US76 radius
  `EARTH_RADIUS` = 6 356 766 m (geometric 86 km = 84 852 m geopotential).
- **stability** — `LongitudinalStability::new(cl_alpha, cm_alpha, x_cg)`
  derives the neutral point and static margin from the slopes, and
  `ControlSurface::new` checks its chord fraction, span range and maximum
  deflection. Both types are `#[non_exhaustive]`, so other crates could
  only build them through serde.
- **panel / vlm** — `MAX_PANELS` (2048) and `MAX_VLM_PANELS` (4096), the
  largest systems the solvers accept.
- 76 net new tests (309 → 385 unit, all features) with reference values:
  US76 layer table, NACA 1135 shock and Fanno values, inviscid NACA 0012/2412
  panel results, VLM convergence and scale invariance, CG-independent neutral
  point, CFD mass flux / lift fraction / symmetry / positive drag, finite-wing
  lift slope (Helmbold values, both limits, agreement with pavan's VLM within
  4%), propeller static thrust (momentum theory, the hover-power inverse,
  Froude consistency, continuity at rest, thrust falling with speed),
  Gagg-Ferrar power lapse (70.4% at 10 000 ft, zero above 16.9 km), dihedral
  VLM drag against a near-field integration, US76 geometric/geopotential
  pairs, the panel-count limits and the stability constructors. Several
  loose range checks were tightened to reference values. Plus a crate-level
  doctest.
- 10 benchmarks: `atmosphere/standard_density_15km`, `…_35km`,
  `atmosphere/pressure_altitude_stratosphere`,
  `atmosphere/geopotential_altitude`,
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
  Sweep or dihedral of ±90° or more is `InvalidGeometry`.
- **panel / vlm**: the dense influence matrices were allocated with no
  bound, so a large request aborted the process on allocation failure
  (2 × 100 × 50 VLM panels asked for 1.6 GB). `solve`/`solve_multi` now
  return `InvalidGeometry` above `MAX_PANELS` (2048; ≈ 135 MB) and
  `MAX_VLM_PANELS` (4096; ≈ 270 MB) before allocating.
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
- Non-planar Trefftz drag, size limits and dihedral geometry, A/B against the
  preceding 1.1.1 tree: vlm/rect_20x2_solve 62.5 / 60.0 / 61.0 →
  60.6 / 57.6 / 60.1 µs, vlm/solve_multi_5_alphas_20x2 71.8 / 70.7 / 70.6 →
  72.7 / 68.2 / 68.1 µs, vlm/generate_panels_40x4 4.34 / 4.31 / 4.34 →
  4.31 / 4.34 / 4.38 µs, panel/naca0012_solve_100panels 1.120 / 1.126 /
  1.106 → 1.126 / 1.125 / 1.054 ms (all parity);
  atmosphere/geopotential_altitude 1 ns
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
