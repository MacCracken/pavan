# Benchmarks: Rust 1.1.1 and pavan

Each of 1.1.1's criterion benches has a twin with the same name and inputs, in `tests/pavan.bcyr` and `tests/cfd.bcyr`. The port puts accuracy before speed
([ADR 001](adr/001-cyrius-port.md)): the median ratio below is about 8.

Measured on 2026-12-23 on a 16-core x86-64 Linux machine, load 4.6 and falling. A busy machine makes every time longer, so the least of several runs is given:
four of Rust's, one of them recorded on 2026-12-15 (`rust-old/bench-history.csv`; the CFD's are from 2026-12-22 only), and five of Cyrius 6.7.24's. The
harness's own 7 ns a call are taken off. No ratio is given where Rust takes less than 5 ns.

The two CFD benches have Rust's inputs and not its model: `cfd/step_100x50` solves the laminar flow on 95 × 60 cells of the solver's own
([ADR 003](adr/003-a-laminar-solver-for-the-cfd.md)). It is the first step of a simulation without multigrid, as those inputs have it. With multigrid, which is
the default, a step of the same grid takes less than half as long. A smaller grid does not make a step shorter: 95 × 60 cells are the least that the solver
has for this section.

| Bench | Rust | Cyrius | Ratio |
|---|---:|---:|---:|
| `cfd/airfoil_new_100x50` | 152.0 µs | 3.58 ms | 23.6 |
| `cfd/step_100x50` | 8.26 ms | 33.0 ms | 4.0 |
| `cfd/bl_mesh_params` | 181 ns | 620 ns | 3.4 |
| `atmosphere/standard_density` | 13 ns | 118 ns | 9.1 |
| `atmosphere/dynamic_pressure` | < 1 ns | 1 ns |  |
| `atmosphere/speed_of_sound` | 2 ns | 2 ns |  |
| `atmosphere/standard_pressure` | 11 ns | 115 ns | 10.5 |
| `atmosphere/pressure_altitude` | 12 ns | 119 ns | 9.9 |
| `atmosphere/mach_number` | 3 ns | 6 ns |  |
| `atmosphere/standard_density_35km` | 14 ns | 120 ns | 8.6 |
| `atmosphere/standard_density_15km` | 5 ns | 53 ns | 10.6 |
| `atmosphere/pressure_altitude_stratosphere` | 12 ns | 112 ns | 9.3 |
| `atmosphere/geopotential_altitude` | 1 ns | 2 ns |  |
| `coefficients/lift_thin_airfoil` | 6 ns | 69 ns | 11.5 |
| `coefficients/drag_coefficient` | 1 ns | 18 ns |  |
| `coefficients/finite_wing_lift_slope` | 4 ns | 50 ns |  |
| `coefficients/max_ld_ratio` | 3 ns | 32 ns |  |
| `coefficients/cl_at_max_ld` | 2 ns | 32 ns |  |
| `forces/lift` | < 1 ns | 14 ns |  |
| `forces/drag` | < 1 ns | 14 ns |  |
| `forces/reynolds_number` | 1 ns | 15 ns |  |
| `forces/air_dynamic_viscosity` | 13 ns | 3 ns | 0.2 |
| `forces/compute_aero_force` | 2 ns | 16 ns |  |
| `boundary/blasius_thickness` | 3 ns | 15 ns |  |
| `boundary/turbulent_thickness` | 11 ns | 159 ns | 14.5 |
| `boundary/skin_friction_laminar` | 3 ns | 3 ns |  |
| `boundary/skin_friction_turbulent` | 10 ns | 152 ns | 15.2 |
| `wind/log_profile` | 9 ns | 108 ns | 12.0 |
| `wind/power_law_profile` | 12 ns | 102 ns | 8.5 |
| `wind/wind_chill` | 11 ns | 276 ns | 25.1 |
| `vehicle/light_aircraft_forces` | 30 ns | 281 ns | 9.4 |
| `airfoil/naca2412_surface_100pts` | 1.1 µs | 17.2 µs | 15.6 |
| `panel/naca0012_solve_50panels` | 219.2 µs | 2.02 ms | 9.2 |
| `panel/naca0012_solve_100panels` | 1.04 ms | 8.67 ms | 8.3 |
| `panel/solve_multi_5_alphas_100p` | 1.29 ms | 10.9 ms | 8.5 |
| `panel/naca0012_solve_200panels` | 5.98 ms | 35.7 ms | 6.0 |
| `panel/naca2412_solve_100panels` | 1.04 ms | 8.70 ms | 8.4 |
| `vlm/rect_10x2_solve` | 12.9 µs | 89.4 µs | 6.9 |
| `vlm/rect_20x2_solve` | 56.6 µs | 306 µs | 5.4 |
| `vlm/solve_multi_5_alphas_20x2` | 66.9 µs | 477 µs | 7.1 |
| `vlm/rect_40x2_solve` | 302.6 µs | 1.13 ms | 3.7 |
| `vlm/tapered_20x2_solve` | 57.0 µs | 306 µs | 5.4 |
| `vlm/generate_panels_40x4` | 4.4 µs | 36.9 µs | 8.4 |
| `compressible/isentropic_m2` | 23 ns | 252 ns | 11.0 |
| `compressible/normal_shock_m2` | 28 ns | 223 ns | 8.0 |
| `compressible/oblique_shock_angle` | 1.5 µs | 503 ns | 0.3 |
| `compressible/oblique_shock_angle_strong` | 1.7 µs | 546 ns | 0.3 |
| `compressible/max_deflection_angle_m2` | 56 ns | 130 ns | 2.3 |
| `compressible/prandtl_meyer_m2` | 16 ns | 171 ns | 10.7 |
| `compressible/fanno_parameter_m05` | 6 ns | 62 ns | 10.3 |
| `compressible/mach_from_area_ratio` | 1.1 µs | 1.3 µs | 1.2 |
| `compressible/mach_from_prandtl_meyer` | 1.3 µs | 1.3 µs | 1.0 |
| `stability/neutral_point` | 1 ns | 3 ns |  |
| `stability/flap_effectiveness` | 14 ns | 90 ns | 6.4 |
| `stability/trim` | 9 ns | 127 ns | 14.1 |
| `stability/trim_at_speed` | 27 ns | 231 ns | 8.6 |
| `propulsion/jet_thrust_at_altitude` | 31 ns | 121 ns | 3.9 |
| `propulsion/propeller_efficiency` | 4 ns | 48 ns |  |
| `propulsion/compute_thrust_jet` | 37 ns | 147 ns | 4.0 |
| `propulsion/compute_thrust_propeller` | 39 ns | 280 ns | 7.2 |
| `propulsion/ideal_propeller_thrust` | 26 ns | 123 ns | 4.7 |
| `propulsion/piston_power_at_altitude` | 17 ns | 139 ns | 8.2 |

These have no twin in Rust. Those of 2.1.0's functions, from `atmosphere/density_altitude` on, are from 2026-12-24, with a load of 4.6 on the same machine:

| Bench | Cyrius | What it is |
|---|---:|---|
| `cfd/step_default_200x100` | 30.7 ms | A step of `dt = 0` on the default grid, past the start |
| `panel/naca0012_solve_198panels_0deg` | 24.8 ms | A solve at 0° |
| `vlm/generate_panels_40x4_swept` | 57.8 µs | The panels of a swept wing |
| `vlm/biot_savart_segment` | 356 ns | The velocity that one segment induces |
| `atmosphere/density_altitude` | 115 ns | |
| `atmosphere/density_altitude_stratosphere` | 69 ns | |
| `forces/air_thermal_conductivity` | 45 ns | |
| `forces/air_prandtl_number` | 44 ns | |
| `boundary/recovery_temperature_laminar` | 5 ns | |
| `boundary/recovery_temperature` | 79 ns | Of a turbulent layer |
| `boundary/plate_heat_transfer_laminar` | 95 ns | |
| `boundary/plate_heat_transfer_turbulent` | 237 ns | |
| `vehicle/light_aircraft_forces_in_air` | 162 ns | |
| `stability/trim_at_speed_in_air` | 187 ns | |
| `loads/span_load_20x2_root` | 1.1 µs | The loads at the root of a wing of 20 × 2 panels a side |
| `loads/span_load_20x2_tip` | 222 ns | Those in the strip at its tip |

The force on a rigid body, in 2.1.0 and 2.1.1: the least of ten runs of each, in turns, while other programs kept the machine busy (load 22). With a load of 4.6
2.1.0's step took 76.6 µs and impetus's 3.9, so that 2.1.1's takes some 30.

| Bench | 2.1.0 | 2.1.1 | What it is |
|---|---:|---:|---|
| `physics/step_one_aircraft` | 94.1 µs | 36.3 µs | A step of a world with an aircraft of three surfaces in flight |
| `physics/impetus_step_alone` | 4.8 µs | 4.8 µs | impetus's own part of that step |
| `physics/force` | 10.3 µs | 10.9 µs | The force on one surface, for numbers of few digits, whose exact products are short |
| `physics/apply_three_surfaces` | 25.8 µs | 26.7 µs | The same for three, handed to impetus |
| `physics/force_exactly` | 24.7 µs | 34.1 µs | A force that needs the exact way: its place lies along the stream, but for the rounding of the numbers |

    cyrius bench                    # all of them, once
    bash scripts/bench-history.sh   # the least of five runs, appended to bench-history.csv
