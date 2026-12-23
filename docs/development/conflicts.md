# Where pavan differs from the Rust crate 1.1.1

Accuracy decided each of these ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)). "Accurate" is the exact value, rounded; pavan's Cyrius version returns it to
the digits shown. Both programs were measured on 2026-12-22 on the same inputs.

## Constants

| What | Input | Rust 1.1.1 | Accurate | Why |
|---|---|---|---|---|
| Viscosity of air (Pa·s) | 288.15 K | 1.7892976e-5 | 1.7893803e-5 | Rust scales a rounded μ₀ = 1.716e-5; US76 eq. 51 is βT^1.5/(T + S), and its table 10 prints 1.7894e-5. 46 parts in a million, at every temperature |
| Laminar thickness δ (m) | x = 1 m, Re = 500,000 | 0.00707107 | 0.00694377 | Blasius's equation gives 4.90999, not 5.0, where u is 99 % of the stream: 1.8 % |
| Laminar skin friction | Re = 500,000 | 0.000939038 | 0.000939200 | Blasius's equation gives 0.664115, not 0.664 |
| Thrust at V = 50 m/s (N) | 150 kW, η_max 0.85, 2 m, sea level | 2422.738 | 2423.043 | 2500 rpm is 41.6667 rev/s, not 41.7 |
| Jet thrust at sea level (N) | 50,000 N | 50000.000518 | 50000 | Rust divides the computed density by the rounded 1.225. The same for piston power and `compute_thrust` |
| Piston power at 3048 m (W) | 150 kW | 105576.0868 | 105576.0849 | The same |
| First cell for y⁺ = 1 (µm) | 1 m, 50 m/s, sea level | 7.364684 | 7.365000 | The viscosity |

## Solutions that stopped early

| Function | Input | Rust 1.1.1 | Accurate |
|---|---|---|---|
| `mach_from_prandtl_meyer` | ν = 0.4604, γ = 1.4 | 1.99997156243802 | 1.99997156243746 |
| | ν = 1e-11 | 1 | 1.0000000545136 |
| `mach_from_area_ratio`, supersonic | 1.6875 | 1.99999999996726 | 2 |
| subsonic | 1.6875 | 0.372244486222532 | 0.372244486202750 |
| supersonic | 1 + 5e-11 | 1 | 1.0000077459837 |
| `oblique_shock_angle`, weak | M = 2, θ = 0.1745 | 0.686121699010454 | 0.686121699011178 |
| strong | M = 2, θ = 0.1745 | 1.46086490486097 | 1.46086490486161 |

## Small differences of large numbers

| Function | Input | Rust 1.1.1 | Accurate |
|---|---|---|---|
| `fanno_parameter` | M = 1.0001 | 1.19025135851e-8 | 1.19025135416e-8 |
| | M = 1.000001 | 1.19054e-12 | 1.19047e-12 |
| `prandtl_meyer_angle` | M = 1.000001 | 7.856736908e-10 | 7.856736905e-10 |
| `propeller_efficiency` | J = 1e-6 | 4.249989375027e-6 | 4.249989375018e-6 |
| `flap_effectiveness` | c_f/c = 1e-13 | 4.02585e-7 | 4.02634e-7 |
| `normal_shock_total_pressure_ratio` | M = 1.0000001 | 1.0000000000000002 | 1 |
| `finite_wing_lift_slope` | a₀ = −2, A = 0.5 | −5.784465462682793 | −5.784465462682791 |
| `LongitudinalStability::new`, static margin | C_Lα 5, C_mα −0.5, x_cg 0.25 | 0.09999999999999998 | 0.1 |
| `surface_coordinates`, first point above | 0012, 100 points: y | 0.00280731873435275 | 0.00280731873435260 |
| `trim`: the moment left over | (0.5, 0.05, −1, −1.5, 5) and others | rounding noise, ~1e-18 | the exact remainder |
| `biot_savart_segment` | points nearly in line with the segment | up to 5e-13 off | within K |
| `vlm::solve` | some wings, such as one with a pointed tip | up to 7e-14 off | within K |

## Zeros and infinities that were not the answer

Rust compares with a fixed 2.2e-16 and calls anything smaller zero, whatever its unit. pavan gives the value, and zero or a refusal only for a true zero.

| Function | Input | Rust 1.1.1 | Accurate |
|---|---|---|---|
| `lift_to_drag_ratio` | 1e-15 / 1e-16 | 0 | 10 |
| `isentropic_area_ratio` | M = 1e-16 | ∞ | 5.787e15 |
| `isentropic_pressure_ratio`, density too | M = 0.5, γ = 1 | 1 | 0.882496902584595, e^(−M²/2) |
| `wind_speed` | (1e200, 0, 1e200) | ∞ | 1.414e200 |
| `flow_to_aeroacoustic_power_db` | a product past the f64s | ∞, or 0 | its decibels |
| `standard_temperature` | altitude +∞ | NaN | 186.946 K, the top layer's |
| `geopotential_altitude` | +∞ | NaN | 6,356,766 m |

The same rule had been in `fanno_*`, `advance_ratio`, `neutral_point`, `trim`, `flap_effectiveness`, `oswald_efficiency`,
`is_symmetric`, the camber line, the Rayleigh relations, oblique shocks, and the panels' lengths and influences.

## CFD

There is no exact flow to compare with; these are choices of the discretisation. NACA 0012 at 5°, 20 m/s, the default 200 × 100 grid, step 200:

| | Rust 1.1.1 | pavan | Why |
|---|---|---|---|
| C_l | 0.3242095 | 0.3244397 | Rust halves the surface's slope in the first and last 1 % of the chord: it divides a rise taken over 1 % by 2 % |
| C_d | 0.142418955 | 0.142418956 | The pressure solve stops elsewhere within the same tolerance |
| C_m | −0.0191469690 | −0.0191469691 | The same |
| Greatest speed (m/s) | 23.0452775640 | 23.0452775628 | The same |
| Time after 200 steps (s) | 0.5000000000000003 | 0.5 | Steps times dt, not a running sum |

## Behaviour

- **Memory that cannot be had** is the error `PAVAN_ERR_OUT_OF_MEMORY`. Rust aborts the process, or returned an empty list with a warning.
- **The turbulent 0.027/Re^(1/7)** was attributed to Schlichting. It is White's. The value is unchanged.

## Not changed

- **Sea-level density** is computed as 1.225000018 kg/m³, from ICAO's R = 287.05287, as in 1.1.1. The table prints 1.2250.
- **Models that 1.1.1 documents as simplified** are as they were; [the roadmap](roadmap.md#better-models) has better ones.

## Every function, measured

The figure is the error in units of what the function could know at best ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)); the limit is 16. "Over" counts Rust's values past
it: 5,939 of 30,941, in 28 of 83 functions. pavan has none.

| Function | Values | Rust's worst | Over | pavan's worst |
|---|---:|---:|---:|---:|
| `standard_temperature` | 419 | 1.2 |  | 1.2 |
| `standard_pressure` | 419 | 9.1 |  | 1.6 |
| `standard_density` | 419 | 11.1 |  | 1.3 |
| `dynamic_pressure` | 200 | 0.4 |  | 0.4 |
| `speed_of_sound` | 202 | 0.7 |  | 0.7 |
| `mach_number` | 200 | 0.8 |  | 0.8 |
| `pressure_altitude` | 409 | 14.6 |  | 2.8 |
| `geopotential_altitude` | 283 | 1.0 |  | 1.0 |
| `geometric_altitude` | 302 | 1.1 |  | 1.1 |
| `lift_coefficient_thin_airfoil` | 300 | 0.9 |  | 0.9 |
| `finite_wing_lift_slope` | 300 | no value | 9 | 1.4 |
| `drag_coefficient` | 300 | 0.6 |  | 0.6 |
| `lift_to_drag_ratio` | 100 | 4.3 × 10^15 | 37 | 0.3 |
| `max_lift_to_drag_ratio` | 200 | 0.6 |  | 0.6 |
| `cl_at_max_ld` | 200 | 0.6 |  | 0.6 |
| `lift` | 100 | 0.4 |  | 0.4 |
| `drag` | 100 | 0.4 |  | 0.4 |
| `reynolds_number` | 200 | 0.4 |  | 0.4 |
| `air_dynamic_viscosity` | 303 | 3.2 × 10^11 | 303 | 1.6 |
| `compute_aero_force` | 600 | 0.5 |  | 0.5 |
| `body_to_wind` | 800 | 0.8 |  | 0.7 |
| `blasius_thickness` | 200 | 8.9 × 10^13 | 200 | 0.7 |
| `turbulent_thickness` | 200 | 7.8 |  | 0.9 |
| `skin_friction_laminar` | 200 | 1.2 × 10^12 | 200 | 1.2 |
| `skin_friction_turbulent` | 200 | 9.2 |  | 1.1 |
| `bl_mesh_params` | 1200 | 5.6 × 10^14 | 621 | 2.0 |
| `wind_from_speed_direction` | 400 | 0.5 |  | 0.5 |
| `wind_speed` | 203 | no value | 2 | 0.4 |
| `log_wind_profile` | 402 | 1.2 |  | 1.2 |
| `power_law_wind_profile` | 400 | 0.7 |  | 1.6 |
| `wind_chill` | 804 | 4.9 |  | 0.5 |
| `aero_body_compute_forces` | 802 | 7.9 |  | 0.8 |
| `isentropic_temperature_ratio` | 303 | 1.3 |  | 1.3 |
| `isentropic_pressure_ratio` | 404 | 8.0 × 10^14 | 31 | 3.0 |
| `isentropic_density_ratio` | 404 | 8.6 × 10^14 | 48 | 0.7 |
| `isentropic_area_ratio` | 496 | no value | 52 | 2.6 |
| `mach_from_area_ratio` | 263 | no value | 263 | 4.9 |
| `normal_shock_mach` | 303 | 0.9 |  | 0.7 |
| `normal_shock_pressure_ratio` | 303 | 0.7 |  | 0.8 |
| `normal_shock_temperature_ratio` | 303 | 1.5 |  | 0.9 |
| `normal_shock_density_ratio` | 303 | 1.0 |  | 0.8 |
| `normal_shock_total_pressure_ratio` | 504 | 17,315 | 44 | 1.8 |
| `max_deflection_angle` | 404 | 1.8 |  | 1.4 |
| `oblique_shock_angle` | 258 | 4.4 × 10^10 | 251 | 0.9 |
| `oblique_shock_mach` | 300 | 1.0 |  | 1.0 |
| `prandtl_meyer_angle` | 505 | 14.4 |  | 4.4 |
| `mach_from_prandtl_meyer` | 263 | 1.1 × 10^9 | 244 | 2.7 |
| `fanno_parameter` | 605 | 1.2 × 10^15 | 185 | 2.8 |
| `fanno_temperature_ratio` | 303 | 2.4 |  | 2.4 |
| `fanno_pressure_ratio` | 303 | 1.2 |  | 0.9 |
| `rayleigh_temperature_ratio` | 303 | 5.7 |  | 5.7 |
| `rayleigh_pressure_ratio` | 303 | 1.1 |  | 1.1 |
| `rayleigh_total_temperature_ratio` | 404 | 3.9 |  | 3.1 |
| `jet_thrust_at_altitude` | 300 | 9.2 × 10^7 | 300 | 1.2 |
| `jet_fuel_flow` | 100 | 0.3 |  | 0.3 |
| `jet_specific_range` | 100 | 0.4 |  | 0.4 |
| `piston_power_at_altitude` | 402 | 9.9 × 10^7 | 325 | 2.1 |
| `advance_ratio` | 100 | 0.4 |  | 0.4 |
| `propeller_efficiency` | 300 | 1.0 × 10^13 | 104 | 0.6 |
| `propeller_thrust` | 100 | 0.3 |  | 0.3 |
| `ideal_propeller_thrust` | 263 | 1.0 |  | 1.0 |
| `froude_efficiency_at_density` | 300 | 1.9 |  | 1.9 |
| `froude_efficiency` | 200 | 1.9 |  | 1.9 |
| `compute_thrust_jet` | 600 | 6.2 × 10^7 | 400 | 1.1 |
| `compute_thrust_propeller` | 909 | 2.4 × 10^12 | 811 | 1.9 |
| `neutral_point` | 200 | 0.6 |  | 0.6 |
| `longitudinal_stability` | 400 | 3.8 × 10^9 | 68 | 0.4 |
| `cm_alpha` | 401 | 0.7 |  | 0.7 |
| `flap_effectiveness` | 403 | 6.4 × 10^15 | 140 | 1.6 |
| `elevator_effectiveness` | 200 | 2.3 |  | 0.7 |
| `trim` | 903 | 6.7 × 10^16 | 301 | 8.0 |
| `trim_at_speed` | 602 | 7.3 |  | 0.7 |
| `cp_to_lift_per_span` | 400 | 0.6 |  | 0.7 |
| `flow_to_reynolds` | 100 | 0.5 |  | 0.5 |
| `flow_to_aeroacoustic_power_db` | 402 | no value | 92 | 2.4 |
| `mach_to_shock_noise_db` | 203 | 0.9 |  | 0.9 |
| `stagnation_to_heat_flux` | 200 | 0.5 |  | 0.5 |
| `mach_to_stagnation_temperature` | 200 | 0.7 |  | 0.7 |
| `skin_friction_to_heat_flux` | 200 | 0.6 |  | 0.6 |
| `naca_surface` | 1732 | 4.6 × 10^8 | 863 | 3.5 |
| `panel_solve` | 437 | 16.2 | 1 | 9.6 |
| `biot_savart_segment` | 906 | 1,272 | 32 | 3.8 |
| `vlm_solve` | 474 | 198 | 12 | 11.0 |

"No value": Rust gave NaN, infinity or a refusal where there is an answer. The rows without an "Over" count passed in Rust too.

## Sources

- [U.S. Standard Atmosphere, 1976](https://ntrs.nasa.gov/archive/nasa/casi.ntrs.nasa.gov/19770009539.pdf): eq. 51 and table 10 for viscosity.
- NACA Report 1135, *Equations, Tables, and Charts for Compressible Flow*: the shock, expansion and duct relations.
- [Turbulent boundary layers](https://user.engineering.uiowa.edu/~fluids/posting/Schedule/Turbulent_BL_12-02-2015.pdf), University of Iowa: 0.027/Re^(1/7).
- Blasius's constants are solved for in `scripts/oracle/sources.py`, at two precisions that agree.
