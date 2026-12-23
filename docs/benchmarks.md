# Benchmarks: Rust 1.1.1 and pavan

Each of 1.1.1's criterion benches has a twin with the same name and inputs, in `tests/pavan.bcyr` and `tests/cfd.bcyr`. The port puts accuracy before speed
([ADR 001](adr/001-cyrius-port.md)): the median ratio below is about 10.

Measured on 2026-12-22 on a 16-core x86-64 Linux machine **that other jobs were using**, so the best of several runs is given: four of Rust's, one of them
recorded on 2026-12-15 (`rust-old/bench-history.csv`; the CFD's are from 2026-12-22 only), and six of Cyrius 6.7.24's. The harness's own 8 ns a call are
taken off. No ratio is given where Rust takes less than 5 ns.

| Bench | Rust | Cyrius | Ratio |
|---|---:|---:|---:|
| `cfd/airfoil_new_100x50` | 152.0 µs | 440.1 µs | 2.9 |
| `cfd/step_100x50` | 8.26 ms | 13.70 ms | 1.7 |
| `cfd/bl_mesh_params` | 181 ns | 746 ns | 4.1 |
| `atmosphere/standard_density` | 13 ns | 138 ns | 10.6 |
| `atmosphere/dynamic_pressure` | < 1 ns | 1 ns |  |
| `atmosphere/speed_of_sound` | 2 ns | 3 ns |  |
| `atmosphere/standard_pressure` | 11 ns | 140 ns | 12.7 |
| `atmosphere/pressure_altitude` | 12 ns | 142 ns | 11.8 |
| `atmosphere/mach_number` | 3 ns | 9 ns |  |
| `atmosphere/standard_density_35km` | 14 ns | 146 ns | 10.4 |
| `atmosphere/standard_density_15km` | 5 ns | 55 ns | 11.0 |
| `atmosphere/pressure_altitude_stratosphere` | 12 ns | 132 ns | 11.0 |
| `atmosphere/geopotential_altitude` | 1 ns | 3 ns |  |
| `coefficients/lift_thin_airfoil` | 6 ns | 85 ns | 14.2 |
| `coefficients/drag_coefficient` | 1 ns | 4 ns |  |
| `coefficients/finite_wing_lift_slope` | 4 ns | 142 ns |  |
| `coefficients/max_ld_ratio` | 3 ns | 7 ns |  |
| `coefficients/cl_at_max_ld` | 2 ns | 4 ns |  |
| `forces/lift` | < 1 ns | 1 ns |  |
| `forces/drag` | < 1 ns | 1 ns |  |
| `forces/reynolds_number` | 1 ns | 3 ns |  |
| `forces/air_dynamic_viscosity` | 13 ns | 5 ns | 0.4 |
| `forces/compute_aero_force` | 2 ns | 11 ns |  |
| `boundary/blasius_thickness` | 3 ns | 4 ns |  |
| `boundary/turbulent_thickness` | 11 ns | 241 ns | 21.9 |
| `boundary/skin_friction_laminar` | 3 ns | 4 ns |  |
| `boundary/skin_friction_turbulent` | 10 ns | 262 ns | 26.2 |
| `wind/log_profile` | 9 ns | 133 ns | 14.8 |
| `wind/power_law_profile` | 12 ns | 126 ns | 10.5 |
| `wind/wind_chill` | 11 ns | 460 ns | 41.8 |
| `vehicle/light_aircraft_forces` | 30 ns | 383 ns | 12.8 |
| `airfoil/naca2412_surface_100pts` | 1.1 µs | 35.0 µs | 30.8 |
| `panel/naca0012_solve_50panels` | 219.2 µs | 1.44 ms | 6.6 |
| `panel/naca0012_solve_100panels` | 1.04 ms | 6.61 ms | 6.3 |
| `panel/solve_multi_5_alphas_100p` | 1.29 ms | 10.60 ms | 8.2 |
| `panel/naca0012_solve_200panels` | 5.98 ms | 32.13 ms | 5.4 |
| `panel/naca2412_solve_100panels` | 1.04 ms | 6.69 ms | 6.4 |
| `vlm/rect_10x2_solve` | 12.9 µs | 158.5 µs | 12.3 |
| `vlm/rect_20x2_solve` | 56.6 µs | 641.8 µs | 11.3 |
| `vlm/solve_multi_5_alphas_20x2` | 66.9 µs | 991.2 µs | 14.8 |
| `vlm/rect_40x2_solve` | 302.6 µs | 2.73 ms | 9.0 |
| `vlm/tapered_20x2_solve` | 57.0 µs | 635.1 µs | 11.1 |
| `vlm/generate_panels_40x4` | 4.4 µs | 47.3 µs | 10.6 |
| `compressible/isentropic_m2` | 23 ns | 298 ns | 13.0 |
| `compressible/normal_shock_m2` | 28 ns | 252 ns | 9.0 |
| `compressible/oblique_shock_angle` | 1.5 µs | 693 ns | 0.4 |
| `compressible/oblique_shock_angle_strong` | 1.7 µs | 736 ns | 0.4 |
| `compressible/max_deflection_angle_m2` | 56 ns | 159 ns | 2.8 |
| `compressible/prandtl_meyer_m2` | 16 ns | 208 ns | 13.0 |
| `compressible/fanno_parameter_m05` | 6 ns | 76 ns | 12.7 |
| `compressible/mach_from_area_ratio` | 1.1 µs | 1.8 µs | 1.8 |
| `compressible/mach_from_prandtl_meyer` | 1.3 µs | 1.6 µs | 1.2 |
| `stability/neutral_point` | 1 ns | 3 ns |  |
| `stability/flap_effectiveness` | 14 ns | 114 ns | 8.1 |
| `stability/trim` | 9 ns | 100 ns | 11.1 |
| `stability/trim_at_speed` | 27 ns | 193 ns | 7.1 |
| `propulsion/jet_thrust_at_altitude` | 31 ns | 275 ns | 8.9 |
| `propulsion/propeller_efficiency` | 4 ns | 52 ns |  |
| `propulsion/compute_thrust_jet` | 37 ns | 303 ns | 8.2 |
| `propulsion/compute_thrust_propeller` | 39 ns | 381 ns | 9.8 |
| `propulsion/ideal_propeller_thrust` | 26 ns | 153 ns | 5.9 |
| `propulsion/piston_power_at_altitude` | 17 ns | 159 ns | 9.4 |

A CFD step on the default 200 × 100 grid takes 113 ms, and 86 ms in Rust.

    cyrius bench                    # all of them
    bash scripts/bench-history.sh   # and append them to bench-history.csv
