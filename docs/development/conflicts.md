# Where pavan differs from the Rust crate 1.1.1

Accuracy decided each of these ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)). "Accurate" is the exact value, rounded; pavan 2.0.1 returns it to the
digits shown. The programs were run on the same inputs, on 2026-12-22 and 2026-12-23. Alike cases are one row, with the clearest example.

The column "2.0.0" is for readers of the first Cyrius release. "accurate" there means that 2.0.0 had the accurate value already, and "as Rust" that it had
Rust's.

## Changed since 2.0.0

- **The gas constant** follows from ICAO's primary constants, so the density at sea level is 1.225 kg/m³ and no longer 1.225000018. From −5 km to 84.852 km
  pressures move by up to 1.9e-7 of themselves and densities by up to 1.7e-7, and all that is computed from them ([Constants](#constants)).
- **The CFD** has a solver of its own, and every number of a simulation is another ([CFD](#cfd)).
- **The panel method** closes the trailing edge and takes C_l and C_m from the circulation and the strengths ([The panel method](#the-panel-method)).
- **The vortex lattice** has another C_m, and another result for every twisted, slender or strongly swept wing ([The vortex lattice](#the-vortex-lattice)).
- **A propeller at rest** no longer pulls more than one that has just moved off ([Propellers at rest](#propellers-at-rest)).
- **Numbers of any size** have their results ([Extreme numbers](#extreme-numbers)). Ordinary results of these functions keep their bits.
- **More is refused**, and some messages have other words ([Behaviour](#behaviour)). Two codes changed: a panel with a middle, normal or tangent that is not
  finite is `PAVAN_ERR_INVALID_GEOMETRY`, and memory that pravash is refused is `PAVAN_ERR_OUT_OF_MEMORY`; both were `PAVAN_ERR_COMPUTATION`.
- **A code that is dropped** is a compiler warning, as Rust's `Result` is, for every function that can refuse.

## Constants

| What | Input | Rust 1.1.1 | 2.0.0 | Accurate | Why |
|---|---|---|---|---|---|
| Gas constant of air R (J/(kg·K)) | | 287.05287 | as Rust | 287.052874247… | It follows from ICAO's primary constants, R = p₀/(ρ₀T₀); the standards print it rounded |
| Density at sea level (kg/m³) | 0 m | 1.225000018 | as Rust | 1.225 | ICAO's ρ₀ is a primary constant, and Rust's comes from the rounded R |
| Pressure at 11 km (Pa) | 11,000 m | 22632.040095 | as Rust | 22632.040597 | The same |
| Pressure at 80 km (Pa) | 80,000 m | 0.88627223858 | as Rust | 0.88627239130 | The same: 1.7e-7 |
| Pressure far below sea level (Pa) | −1e10 m | 1.38675726e33 | as Rust | 1.38675593e33 | The same: 9.6e-7 |
| Altitude of a huge pressure (m) | 1e200 Pa | −5.58370688e41 | as Rust | −5.58371394e41 | The same |
| Speed of sound (m/s) | 288.15 K | 340.293988026 | as Rust | 340.293990543 | The same: 7.4e-9 |
| Temperature at 11 km (K) | 11,000 m | 216.64999999999998 | as Rust | 216.65 | A boundary belongs to the layer above it |
| Viscosity of air (Pa·s) | 288.15 K | 1.7892976e-5 | accurate | 1.7893803e-5 | Rust scales a rounded μ₀ = 1.716e-5; US76 eq. 51 is βT^1.5/(T + S), and its table 10 prints 1.7894e-5. 46 parts in a million, at every temperature |
| Laminar thickness δ (m) | x = 1 m, Re = 500,000 | 0.00707107 | accurate | 0.00694377 | Blasius's equation gives 4.90999, not 5.0, where u is 99 % of the stream: 1.8 % |
| Laminar skin friction | Re = 500,000 | 0.000939038 | accurate | 0.000939200 | Blasius's equation gives 0.664115, not 0.664 |
| Thrust at V = 50 m/s (N) | 150 kW, η_max 0.85, 2 m, sea level | 2422.738 | accurate | 2423.043 | 2500 rpm is 41.6667 rev/s, not 41.7 |
| Jet thrust at sea level (N) | 50,000 N | 50000.000518 | accurate | 50000 | Rust divides a density made with the rounded R, 1.225000018 at sea level, by 1.225. The same for piston power and `compute_thrust` |
| Piston power at 3048 m (W) | 150 kW | 105576.0868 | 105576.0849 | 105576.0856 | The same |
| First cell for y⁺ = 1 (µm) | 1 m, 50 m/s, sea level | 7.364684 | 7.3650003 | 7.3650004 | The viscosity |

## Solutions that stopped early

| Function | Input | Rust 1.1.1 | 2.0.0 | Accurate |
|---|---|---|---|---|
| `mach_from_prandtl_meyer` | ν = 0.4604, γ = 1.4 | 1.99997156243802 | accurate | 1.99997156243746 |
| | ν = 1e-11 | 1 | accurate | 1.0000000545136 |
| | ν = 1e-7, γ = 1e6 | 1.16719132661819 | 1.16719061155758 | 1.16719061153475 |
| `mach_from_area_ratio`, supersonic | 1.6875 | 1.99999999996726 | accurate | 2 |
| subsonic | 1.6875 | 0.372244486222532 | accurate | 0.372244486202750 |
| supersonic | 1 + 5e-11 | 1 | accurate | 1.0000077459837 |
| `oblique_shock_angle`, weak | M = 2, θ = 0.1745 | 0.686121699010454 | accurate | 0.686121699011178 |
| strong | M = 2, θ = 0.1745 | 1.46086490486097 | accurate | 1.46086490486161 |

Solutions that Rust refused, for "f(a) and f(b) must have opposite signs" or a greatest deflection of 0°:

| Function | Input | Rust 1.1.1 | 2.0.0 | Accurate |
|---|---|---|---|---|
| `mach_from_area_ratio`, supersonic, past Mach 30 | 1e6 (from 114,386 on at γ = 1.4) | refused | accurate | 46.3751840663149 |
| subsonic | 1e7 | refused | accurate | 5.78703703703705e-8 |
| supersonic, large γ | 1.39962, γ = 209 | refused | 2.53071023566004e15 | 2.5307102356608e15 |
| `oblique_shock_angle`, weak | M = 1e100, θ = 0.1 | refused | accurate | 0.120112941128007 |

## Small differences of large numbers

| Function | Input | Rust 1.1.1 | 2.0.0 | Accurate |
|---|---|---|---|---|
| `fanno_parameter` | M = 1.0001 | 1.19025135851e-8 | accurate | 1.19025135416e-8 |
| | M = 1.000001 | 1.19054e-12 | accurate | 1.19047e-12 |
| `prandtl_meyer_angle` | M = 1.000001 | 7.856736908e-10 | accurate | 7.856736905e-10 |
| | M = 2, γ = 1e6 | 6.1418483166e-7 | 6.1418483163391e-7 | 6.1418483163737e-7 |
| `oblique_shock_mach`, β − θ next to π | M = 9.407816352551285, β = 3.1407020669259706, θ = 1.386868872078896e-6, γ = 1.4 | 9.393188783767911 | as Rust | 9.39318878376907 |
| beside a multiple of π far from 0 | M = 2, β = 8029622703.971658, θ = −3.909921011839251e-7, γ = 1.4 | 2 | as Rust | −5.84444696084360e26 |
| with a θ far larger than β | M = 2, β = 0.7, θ = 1e20, γ = 1.4 | 1.22726603490117 | as Rust | 0.803400768828145 |
| `propeller_efficiency` | J = 1e-6 | 4.249989375027e-6 | accurate | 4.249989375018e-6 |
| `flap_effectiveness` | c_f/c = 1e-13 | 4.02585e-7 | accurate | 4.02634e-7 |
| `normal_shock_total_pressure_ratio` | M = 1.0000001 | 1.0000000000000002 | accurate | 1 |
| `finite_wing_lift_slope` | a₀ = −2, A = 0.5 | −5.784465462682793 | accurate | −5.784465462682791 |
| `LongitudinalStability::new`, static margin | C_Lα 5, C_mα −0.5, x_cg 0.25 | 0.09999999999999998 | accurate | 0.1 |
| `trim`: the moment left over | (0.5, 0.05, −1, −1.5, 5) and others | rounding noise, ~1e-18 | accurate, but for one trim in 10,000 | the exact remainder |
| `mach_to_shock_noise_db` | M = 0.8001 | 0.0028571428571425423 | as Rust | 0.0028571428571438112 |
| `cp_to_lift_per_span` | C_p = 1e16, 1, −1e16, unit panels | 0 | accurate | −1 |
| `surface_coordinates` | 0012, 100 points: y of the first above | 0.00280731873435275 | accurate | 0.00280731873435260 |
| at a station on the camber's position | m 0.866691776, p 0.004104993088376945, t 0.194668591, 50 points: x of point 2 above | 0.0041049930883769745 | 0.004104993088375338 | 0.0041049930883769455 |
| | m −0.041716986, p 0.006670332222754001, t 0.32296733, 1000 points: x of point 52 above | 0.00667033222286382 | 0.00667033222275412 | 0.00667033222275400 |
| with the camber's position next to the trailing edge | m 3.5806035e-7, p 0.99999920943, t 0.15, 5000 points: y of point 4997 above | 0.00143482710198 | 0.0014348271359533 | 0.0014348271359291 |
| `AirfoilProfile::from_naca`, camber line | 2412, 1000 points, point 998: y | 1.648224104606761e-7 | 1.6482241222250463e-7 | 1.6482241222258885e-7 |
| `biot_savart_segment` | points nearly in line with the segment | up to 5e-13 off | within K | within K |
| `vlm::solve`, a pointed tip | b 30, c 3 to 0, Λ 0.6, 4 × 4 a side, α 0.0872, 50 m/s: the circulation of panel 2 | 0.974247481168515 | accurate | 0.974247481168545 |

## Zeros and infinities that were not the answer

pavan gives the value, and zero only for a true zero; what it refuses is listed under [Behaviour](#behaviour).

**A fixed 2.2e-16.** Rust compares with it and calls anything smaller zero, whatever its unit. 2.0.0 had every one of these right.

| Function | Input | Rust 1.1.1 | Accurate |
|---|---|---|---|
| `lift_to_drag_ratio` | 1e-15 / 1e-16 | 0 | 10 |
| `isentropic_area_ratio` | M = 1e-16 | ∞ | 5.787e15 |
| `isentropic_pressure_ratio`, density too | M = 0.5, γ = 1 | 1 | 0.882496902584595, e^(−M²/2) |
| `isentropic_area_ratio` | M = 2, γ = 1 | 0.5 | 2.24084453516903, e^((M² − 1)/2)/M |
| `normal_shock_total_pressure_ratio` | M = 2, γ = 1 | 4 | 0.613419867379714, M² e^((1/M² − M²)/2) |
| `prandtl_meyer_angle` | M = 2, γ = 1 | NaN | 0.684853256372280, √3 − π/3 |

The same rule had been in `fanno_*`, `advance_ratio`, `neutral_point`, `trim`, `flap_effectiveness`, `oswald_efficiency`, `is_symmetric`, the camber line, the
Rayleigh relations, oblique shocks, and the panels' influences. The panels' lengths have a rule of their own: Rust leaves out a side shorter than 2.2e-16,
whatever the unit, and refuses a section with a chord of 2^−60, "need at least 4 panels, got 0". pavan solves it, and leaves out a side of 2^−52 of the chord or
less, which is only the rounding of its ends.

**Limits.** What a function tends to at infinity, at γ = 1 and at zero.

| Function | Input | Rust 1.1.1 | 2.0.0 | Accurate |
|---|---|---|---|---|
| `standard_temperature` | altitude +∞ | NaN | accurate | 186.946 K, the top layer's |
| `standard_density` | −∞ | NaN | accurate | ∞ |
| `geopotential_altitude` | +∞ | NaN | accurate | 6,356,766 m |
| `geometric_altitude` | −∞; −1e308 | NaN; −∞ | accurate | −6,356,766 m |
| `air_dynamic_viscosity` | T = ∞ | NaN | accurate | ∞ |
| `wind_speed` | (NaN, ∞, 0) | NaN | accurate | ∞, as C99's hypot |
| `power_law_wind_profile` | z = ∞, α = 0 | V_ref | NaN | V_ref |
| `wind_chill` | 0 or 5 °C, V = ∞ | NaN | as Rust | −∞ |
| | −10 °C, V = ∞ | −∞ | NaN | −∞ |
| Normal shock M₂, T₂/T₁, ρ₂/ρ₁, p₀₂/p₀₁ | M = ∞, γ = 1.4 | NaN | accurate | 0.377964473, ∞, 6, 0 |
| `max_deflection_angle` | M = ∞, or 1e200, γ = 1.4 | NaN | accurate | 0.795602953484535 |
| | M = 1e10, γ = 1 | 1.57063301440282 | 0 | 1.57079632659490 |
| `fanno_parameter`, `rayleigh_total_temperature_ratio` | M = ∞, γ = 1.4 | NaN | accurate | 0.821508116, 0.489795918 |
| `isentropic_area_ratio`, `rayleigh_temperature_ratio` | M = ∞, γ = 1.4 | NaN | as Rust | ∞, 0 |
| T/T₀, the normal shock's T₂/T₁, Fanno's T/T* and p/p* | M = ∞, γ = 1 | NaN | as Rust | 1, 1, 1 and 0 |
| `jet_thrust_at_altitude` | 1 N, 5000 km, n = 0 | 0 | as Rust | 1 N |
| | 0 N, −∞ m, n = 0.7 | NaN | as Rust | 0 |
| `propeller_efficiency` | J = 10, η_max = 0, k = −100 | NaN | as Rust | 0 |
| `froude_efficiency_at_density` | no thrust, 1e-170 m/s, 1 m², 1 kg/m³ | NaN | as Rust | 1 |
| `flow_to_aeroacoustic_power_db` | V = 0 or I = 0 beside a NaN | NaN | accurate | 0 |
| `mach_to_shock_noise_db` | a NaN Mach number | 20 | accurate | NaN |

At an altitude of +∞ both give no thrust, whatever n is, for there is no air.

## Extreme numbers

A product or a quotient on the way leaves the f64s, and the result does not. Nothing in aerodynamics is this large or small.

| Function | Input | Rust 1.1.1 | 2.0.0 | Accurate |
|---|---|---|---|---|
| `lift`, `drag` | (1e200, 1e200, 1e-300) | ∞ | as Rust | 1e100 |
| `compute_aero_force` | ρ 1.225, V 1e160, S 1e-300, C_L 0.5, C_D 0.03, C_m −0.05, chord 1 | ∞, ∞, −∞ | as Rust | 3.0625e19, 1.8375e18, −3.0625e18 |
| `aero_body_compute_forces` | 1e160 m/s, 5000 km, α 0.05, the light aircraft | 0, 0 | as Rust | 1.10820660464e-75, 1.38205785422e-76 |
| `reynolds_number`, `flow_to_reynolds` | ρ 1.225, V 1e200, L 1e200, μ 1e150 | ∞ | as Rust | 1.225e250 |
| `finite_wing_lift_slope` | a₀ = 1e200, A = 1e-150 | 0 | as Rust | 1.5707963267949e-150 |
| `drag_coefficient` | (0.02, 1e160, 8, 1e300) | ∞ | as Rust | 3.97887357729738e18 |
| `max_lift_to_drag_ratio` | (1e-200, 1e200, 0.8) | ∞ | as Rust | 7.92665459521202e199 |
| `cl_at_max_ld` | (1e-300, 1e200, 1e200) | ∞ | as Rust | 1.77245385090552e50 |
| `blasius_thickness` | x = 1e308 m, Re = 1e20 | ∞ | as Rust | 4.90998951329533e298 |
| `wind_speed` | (1e200, 0, 1e200) | ∞ | accurate | 1.414e200 |
| `FlowField2D::uniform`, scalar and `max_speed` | u = v = 1e200; 1e-200 | ∞; 0 | accurate | 1.414e200; 1.414e-200 |
| `log_wind_profile` | 10 m/s, z = 20, z_ref = 10, z₀ = 1e-307 | ∞ | accurate | 10.0097737 |
| `power_law_wind_profile` | 1e-300 m/s, z/z_ref = 10, α = 400 | ∞ | as Rust | 1e100 |
| | 10 m/s, z = 1e160, z_ref = 3e-162, α = 0.01 | ∞ | accurate | 16414.5426781098 |
| | 10 m/s, z = 3e-162, z_ref = 1e160, α = 0.01 | 0.00609243837 | as Rust | 0.00609215876 |
| `speed_of_sound` | 1e306 K | ∞ | as Rust | 2.00467958524e154 |
| `mach_number` | 1e155 m/s, 1e306 K | 0 | as Rust | 4.98832834616 |
| `isentropic_area_ratio`, `isentropic_density_ratio` | M = 1e155, γ = 10 | ∞, 0 | as Rust | 2.46142157922380e34, 3.04071969689678e-35 |
| T/T₀; Fanno's T/T* and p/p*; Rayleigh's T/T* | M = 1e155, γ = 1.4 | 0 | as Rust | 5e-310; 6e-310, 2.44949e-310; 2.93878e-310 |
| `isentropic_pressure_ratio` | M = 1e145, γ = 1e20 | 0 | as Rust | 2e-310 |
| `oblique_shock_angle`, weak | M = 1e100, θ = 1e-300 | 1.5707963267949 | 8.4e-13 | 1e-100 |
| `oblique_shock_mach` | M = β = 1e-200, θ = 0, γ = 1.4 | 0 | as Rust | 1e-200 |
| | M = 2, β = 1.7e308, θ = −1.7e308, γ = 1.4 | NaN | as Rust | 1.24449922616862 |
| `fanno_parameter` | M = 1.1e-154 | ∞ | 0 | 5.90318772136954e307 |
| `rayleigh_total_temperature_ratio` | M = 1e150, γ = 1.4 | 0 | accurate | 0.489795918 |
| `compute_thrust`, jet | 50 kN at 5000 km | 0 | as Rust | 9.22e-273 N |
| | 1e-100 N, −1e80 m | ∞ | NaN | 3.06331749001864e124 N |
| `compute_thrust`, propeller | 7.9e-323 W, 0.8, 1e-66 m, 1e-64 m/s, 10 km: thrust and efficiency | 0, 0 | 5.654e-260 N, 0.25 | 5.639e-260 N, 0.286411800024712 |
| `piston_power_at_altitude` | 1e-100 W, −1e80 m | ∞ | as Rust | 5.604505961e220 W |
| `ideal_propeller_thrust` | 1e200 W at rest, 1 m² | 0 | accurate | 2.9044e133 N |
| | 150 kW, π m², 1.5e103 m/s | 0 | as Rust | 1e-98 N |
| | 1e-200 W at rest, 1e150 m² | NaN | as Rust | 6.257e-84 N |
| `froude_efficiency_at_density` | (1, 1e-170, 1, 1) | 0 | as Rust | 1.414e-170 |
| | (1e308, 1e155, 1, 1) | 1 | as Rust | 0.995049 |
| `jet_specific_range`, `advance_ratio` | (1e-100, 1e-200, 1e-200) | 0 | as Rust | 1e300 |
| `cm_alpha` | a_w 5, no arm, V_H 1e200, a_t 1e-300, η_t 1e200, downwash 0.4 | −∞ | NaN | −6e99 |
| `elevator_effectiveness` | a_t 1e-300, c_f/c 0.25, V_H 1e200, η_t 1e200 | −∞ | as Rust | −6.08997781044229e99 |
| `neutral_point` | (−0.7, 1.7e308, −1.7e308) | ∞ | as Rust | 7.28571428571429e307 |
| `trim`: the elevator | (1e-200, 0, 1e200, −1, 1e150) | 0 | as Rust | 1e-150 |
| `trim`: the elevator and the moment left over | (1.2e308, −1.7e308, 1.6, 1, 1) | −∞, NaN | accurate, NaN | −2.2e307, −8.179e290 |
| `cp_to_lift_per_span` | one panel, C_p 1e200, ℓ 1e200, n_y 1e-300, q 1 | −∞ | NaN | −1e100 |
| `flow_to_aeroacoustic_power_db` | V = 1e40, ρ = 1, c = 340, I = 0.1, L = 1 | ∞ | accurate | 3173.426 |
| | V = 1e-10, ρ = 3e-296, c = 100, I = 0.5, L = 1e195 | NaN | 158.750614351 | 158.750612633917 |
| `mach_to_stagnation_temperature` | M = 1e160, T = 1e-300 K | ∞ | as Rust | 2e19 |
| `stagnation_to_heat_flux` | (1.7e308, −1.7e308, 1e-10) | ∞ | as Rust | 3.4e298 |
| `skin_friction_to_heat_flux` | (1e-200, 1e-200, 1e100, 1e300, 1) | 0 | as Rust | 1e-200 |
| `WingGeometry::aspect_ratio` | b = 2^−800 m, c = 2^−803 m | 0 | as Rust | 8 |
| `vlm::oswald_efficiency` | C_L = 2^600, C_Di = 2^1000, A = 8 | ∞ | as Rust | 6.39e58 |
| `vlm::generate_panels`: x of the normal of panel 1 | b 10 m, c 1 m, Λ 0.3, Γ 0.1, twist 1e-290, 6 × 2 | 0 | accurate | 8.76e-291 |
| `surface_coordinates` | a camber of 2^1023: x at the trailing edge, above | NaN | as Rust | 1.00126 |

## Propellers at rest

`compute_thrust` takes the smaller of ηP/V and the momentum theory's ideal. ηP/V has a limit at rest, 0.12 η_max P/D, because the model turns every propeller at
2500 rpm. Rust and 2.0.0 gave the ideal there even where the limit is less, so that the thrust fell as soon as the propeller moved.

| Propeller at sea level: P, η_max, D | Rust 1.1.1, at rest | Rust 1.1.1, at 1e-6 m/s | 2.0.0, at rest | Accurate, at both |
|---|---:|---:|---:|---:|
| 30 kW, 0.8, 1.9 m | 1842.193 N | 1514.578 N | 1842.193 N | 1515.789 N |
| 48.5 kW, 0.75, 1.83 m | 2474.840 N | 2383.339 N | 2474.840 N | 2385.246 N |
| 250 W, 0.8, 3.4 m | 111.609 N | 7.053 N | 111.609 N | 7.059 N |
| 150 kW, 0.85, 2 m | 5573.990 N | 5573.990 N | 5573.990 N | 5573.990 N |

The third shows where the model is weak: a very weak engine on a large disc is held back by the 2500 rpm. At 2.5e-323 m/s the fourth had no thrust in Rust and
in 2.0.0.

## The panel method

The panels of a section are the same in both. What they are asked for is not. 2.0.0 gave Rust's values.

- **The trailing edge.** NACA's sections end in a base 0.25 % of the chord high. Rust leaves it open: the flow finds its way through, and the finer the panels,
  the more of the lift is lost. pavan closes it inside the solve.
  Between last sides that differ by at most 11 %, a gap of 2.25 times the shorter one or more gets panels across it. Any other gap is taken off the thickness,
  by a power of the way from the edge: 16, or 64, 256 or 1024 where the surfaces would cross. Where one more point a surface leads from the one to the other,
  C_l at 5° steps up or down by at most 0.01 on sections of up to 4 % camber.
- **The coefficients.** Rust sums C_l and C_m from the pressures at the panels' middles, which say little where a panel is long beside the thickness. pavan
  takes C_l from the circulation and C_m from the strengths. C_d is the pressures' in both; without viscosity it should be 0.

The limits are those of another method, a vorticity that varies along each side, on the same sections.

| Section | Panels | | Rust 1.1.1 | pavan | Limit |
|---|---:|---|---:|---:|---:|
| NACA 0012 at 5° | 16 | C_l | 0.56689 | 0.62065 | 0.60377 |
| | 40 | | 0.56960 | 0.61251 | |
| | 100 | | 0.60037 | 0.60874 | |
| | 200 | | 0.59602 | 0.60635 | |
| | 400 | | 0.59159 | 0.60490 | |
| | 800 | | 0.58697 | 0.60427 | |
| | 100 | C_m | −0.00739 | −0.00630 | −0.00708 |
| | 800 | | −0.00341 | −0.00694 | |
| | 100 | C_d | 0.00078 | −0.00006 | 0 |
| NACA 2412 at 0° | 198 | C_l | 0.25403 | 0.26085 | 0.26072 |
| | | C_m | −0.05432 | −0.05587 | −0.05582 |
| NACA 2412 at 5° | 200 | C_l | 0.84916 | 0.86622 | 0.86354 |
| NACA 4412 at 5° | 200 | C_l | 1.10132 | 1.12512 | 1.12237 |
| NACA 4415 at 5° | 200 | C_l | 1.12800 | 1.15604 | 1.15358 |
| NACA 0024 at 5° | 100 | C_l | 0.64560 | 0.66375 | 0.66061 |
| NACA 0001 at 5° | 100 | C_l | 0.52391 | 0.55693 | 0.55232 |
| | | C_m | 0.01124 | 0.00061 | −0.00043 |
| NACA 4401 at 5° | 40 | C_l | 0.76451 | 1.02195 | 1.01095 |
| | | C_m | −0.02467 | −0.10316 | −0.10786 |
| | 100 | C_l | 0.87040 | 1.01352 | 1.01095 |
| | | C_m | −0.06572 | −0.10629 | −0.10786 |

With more points above than below an error is left in both:

| Section | Points above, below | | Rust 1.1.1 | pavan | Limit |
|---|---:|---|---:|---:|---:|
| NACA 0012 at 0° | 80, 40 | C_l | 0.01129 | 0.00742 | 0 |
| | 400, 200 | | 0.00445 | 0.00130 | |
| NACA 0012 at 5° | 200, 100 | C_l | 0.60016 | 0.60758 | 0.60377 |
| NACA 2412 at 0° | 100, 50 | C_l | 0.26266 | 0.26560 | 0.26072 |

At the last two Rust is the nearer one: its error changes its sign there as points are added.

Over 1,350 NACA sections (0.1 % to 24 % thick, symmetric and cambered, from 20 points a side, as many above as below) at −10°, 0°, 5°, 10° and 15° the error
has these sizes:

| | Root mean square, Rust 1.1.1 | pavan | Greatest, Rust 1.1.1 | pavan |
|---|---:|---:|---:|---:|
| C_l | 0.2402 | 0.0506 | 1.553 | 0.526 |
| C_m | 0.0913 | 0.0165 | | |

**It is not smaller at every point.** Rust's error in C_l changes its sign as panels are added, so for some number of panels it is nearly 0, and there pavan's
is the greater: at 744 of the 6,750 points, by more than 0.01 at 269. NACA 0012 at 5° with 100 panels is one: Rust is 0.0034 below the limit, pavan 0.0050
above it. On this section pavan's error keeps its sign and goes down with every doubling.

Bodies that pavan refuses with `PAVAN_ERR_INVALID_GEOMETRY`, and Rust answers, at 0.1 rad unless stated:

| Body | Rust 1.1.1 |
|---|---|
| The middle of a panel on an end of another: (2,0) (2,1) (1,0) (0,1) (0,0) | C_l 1.4626, C_d −1.2776 |
| One point too many, 2^−22 above the trailing edge, so that the gap runs back over the last side | C_l −0.4521 |
| An outline that runs back over one of its own sides | C_l 0.4974 |
| Two points too many, 2^−14 of the chord from the trailing edge | C_l 2.138 |
| Surfaces that change sides: (1,0) (0.875,−0.03125) (0.75,−0.0625) (0.25,0.125) (0,0) (0.25,−0.125) (0.75,0.0625) (1,0) | C_l −9.110, C_d −11.20 |
| A tail that hooks round, and crosses itself however it is closed: above (0,0) (0.25,0.125) (0.75,0.0625) (0.95,−0.055) (1,0.0625), below (0,0) (0.25,−0.125) (0.9375,−0.0625) (1,−0.0625) | C_l 13.913 |
| A chord of 2^513, at 5°: a perimeter below 2^−400 or above 2^400 | NaN, as a success |
| A NaN in the middle or the normal of a panel, which its solver used and pavan's does not | NaN, as a success |

A tail that is only thin is solved. With 1/64 of the chord before a trailing edge of 1/8, (1,±0.0625) (0.9375,±0.0078125) (0.75,±0.0625) (0.25,±0.125) (0,0),
at 0.1 rad: Rust C_l 3.148, pavan 0.702; the limit is 0.694.

A side that the caller draws across the trailing edge is one of the body's in both, and takes the Kutta condition. NACA 0012 at 0° with such a side has a C_l of
−0.245 in Rust and −0.226 in pavan with 39 panels, and −0.223 and −0.218 with 119, where it should be 0. End each surface at its own last point.

Two results at the ends of what a solver can take:

| Body | Rust 1.1.1 | 2.0.0 | pavan |
|---|---|---|---|
| A chord of 2^−60 | refused, "need at least 4 panels, got 0" | solved | solved |
| A system so near a singular one that refining does not settle | answered | answered | `PAVAN_ERR_COMPUTATION` |

## The vortex lattice

Lattices are strips per half span × panels per chord. The speed is 50 m/s, which the coefficients do not depend on.

- **Twist.** Rust's bound vortices follow the twisted sheet, and their trailing legs leave it. The result does not converge. In pavan all vortices lie on the
  sheet without twist, and the twist is in the panels' normals.
- **C_m.** The lift is normal to the stream. Its arm is x cos α + z sin α, and Rust takes x.
- **The core.** Rust's vortex core has a fixed size beside the distance to a vortex, and takes away legs far ahead: a slender or a strongly swept wing loses
  real influences. pavan's lattice has no core.

| What | Wing | Rust 1.1.1 | 2.0.0 | pavan | Why |
|---|---|---:|---:|---:|---|
| C_Di | 8 × 1 m, washout 5°, α 1°, 20 × 1 | 0.00124904 | as Rust | 0.00118455 | Twist |
| | 40 × 1 | 0.00133985 | as Rust | 0.00118786 | |
| | 160 × 1 | 0.00198598 | as Rust | 0.00118890 | |
| C_L, C_Di | the same, 20 × 4 | −0.1020653, 0.00133214 | as Rust | −0.0994332, 0.00121879 | Twist |
| C_L, C_Di | the same, washout 10°, α 5°, 10 × 2 | 0.0391215, 0.00266342 | as Rust | 0.0412613, 0.00250770 | Twist, and Rust applies atan(sin θ) for one of θ |
| C_m | 6 × 1 m, α 5°, 10 × 2 | −0.0885766 | as Rust | −0.0882396 | C_m |
| C_m | 30 m, chord 3 m to 0, Λ 0.6, α 5°, 4 × 4 | −0.8875455 | as Rust | −0.8841681 | C_m |
| C_m | 8 × 1 m, dihedral 5°, α 5°, 20 × 1 | −0.0991075 | as Rust | −0.1041387 | C_m, with the lift's height |
| C_m | the same, dihedral 30° | −0.0917598 | as Rust | −0.1242520 | C_m |
| C_L, e | 0.001 × 1 m, α 0.001, 32 × 4 | 0.00523637, 0.00030561 | as Rust | 1.570702e-6, 0.999940 | The core. A slender wing's πAα/2 is 1.5708e-6 |
| C_L | 5 m, chord 1 m to 0, Λ 80°, twist 29°, α 5°, 1 × 28 | 0.561523 | 0.118022 | 0.164437 | The core, on a tip swept far back, and twist |
| C_L | 7 m, chord 1 m to 0, Λ 85°, twist 14.3°, α 5°, 1 × 28 | 3.08223 | 1.61255 | 0.0632890 | The same |
| C_L | 5 m, chord 1 m to 0, Λ 85°, twist 14°, α 5°, 1 × 24 | −0.140042 | −0.176145 | 0.0628377 | The same |
| C_L | 6e60 × 1e60 m, α 0.1, 5 × 2 | refused as singular | 0.503674 | 0.4175039 | Products past the f64s |
| C_L | 6e307 × 1e307 m, α 0.1, 5 × 2 | NaN, as a success | refused | 0.4175039 | The same |
| C_L | 6 × 1 m, α 0.1, 5 × 2, at 1e-300 or 1e160 m/s | NaN, as a success | 0.4175039 | 0.4175039 | The same |
| C_L | 1e-6 × 1 m, α 0.1, 4 × 2 | refused as singular | refused | 1.56275e-7 | Next to no span; πAα/2 is 1.5708e-7 |
| C_L | 1 × 1e-90 m, Λ 0.3, Γ 0.1, twist 1e-290, 2 × 2, α 0 | refused as singular | refused | 2.36e-290 | Products past the f64s |
| `biot_savart_segment`: v_z s | (0,0,0) to (s,0,0) at (0.5 s, 0.1 s, 0), s = 1e80 or 1e-200 | 0 | as Rust | 1.560643 | The same. 2.0.0 gave 0 from 1e52 and ∞ at 1e-60, where Rust is right |

What pavan refuses, and Rust answers:

| What | Rust 1.1.1 | 2.0.0 | pavan |
|---|---|---|---|
| Panels that are not what `pavan_vlm_generate_panels` makes of the wing, number for number: those of a 6 × 1 m wing with a 60 × 3 m one, 10 × 2 each, α 0.1 | C_L 0.0140, for their count agrees | as Rust | `PAVAN_ERR_INVALID_GEOMETRY` |
| A twist of 90° or more either way: 90° on 8 × 1 m, α 5°, 10 × 2 | C_L 3.768 | as Rust | `PAVAN_ERR_INVALID_GEOMETRY` |
| A coefficient past the f64s | success | success | `PAVAN_ERR_COMPUTATION` |
| A span of 2^502 chords, α 0.1, 5 × 1 | refused as singular | C_L 4.1e150 | `PAVAN_ERR_COMPUTATION`: the two are too far apart |

pavan refuses a flat wing of next to no span as well where a circulation is below 2^−40 of the greatest, and its last bits cannot be told: with aspect ratios
below about 1e-6 for 2 panels a chord, and 1e-4 for 256. Rust and 2.0.0 refused such wings as singular below about 6e-5 with 2 panels a chord, and below 1e-6
with 256. From 2.4e-4 down to there their C_L was 1.5 to 160 times πAα/2, in part with the other sign.

## CFD

Rust's flow is that of pravash's grid with a body of whole cells in it. pavan solves the laminar equations on a grid that the section cuts ([ADR
003](../adr/003-a-laminar-solver-for-the-cfd.md)), so every number of a simulation differs. NACA 0012 on the default 200 × 100 grid, settled; the published
values are for the same flow in free air, and their numbers are [ADR 003's references](../adr/003-a-laminar-solver-for-the-cfd.md#references):

| Re | α | C_l Rust 1.1.1 | C_l pavan | Published | C_d Rust 1.1.1 | C_d pavan | Published |
|---:|---:|---:|---:|---|---:|---:|---|
| 100 | 0° | −0.0012 | 0.0000 | 0 | 0.3432 | 0.4154 | 0.412 to 0.416 [1, 2] |
| 100 | 5° | 0.3748 | 0.2684 | 0.265 to 0.272 [1, 2] | 0.3662 | 0.4249 | 0.422 to 0.423 [1, 2] |
| 500 | 0° | −0.0007 | 0.0000 | 0 | 0.1740 | 0.1721 | 0.170 to 0.178 [1, 2, 3, 7] |
| 500 | 5° | 0.3649 | 0.2675 | 0.256 to 0.268 [1, 2] | 0.2092 | 0.1807 | 0.178 [1, 2] |
| 500 | 10° | 0.5691 | 0.4195 | 0.408 to 0.431 [1, 2] | 0.2941 | 0.2073 | 0.200 to 0.203 [1, 2] |
| 1000 | 0° | −0.0005 | 0.0000 | 0 | 0.1418 | 0.1188 | 0.119 to 0.120 [4, 5] |
| 1000 | 5° | 0.3520 | 0.2446 | 0.231 to 0.248 [4, 5] | 0.1789 | 0.1272 | 0.128 [4, 5] |
| 1000 | 10°, mean | 0.4971 | 0.409 | 0.397 to 0.421 [4, 8, 9] | 0.2677 | 0.169 | 0.165 to 0.167 [4, 8, 9] |

2.0.0's C_l is within 0.0007 of Rust's in this table, and its C_d within 0.0001.

A stream that is steep or slow is felt further from the section, and pavan's air goes on for up to 40 chords, or 40/Re, on every side of it. A flat plate,
NACA 0000, on the default grid, settled, beside figure 5 of [1]. 2.0.0 had Rust's values:

| Re | α | C_l Rust 1.1.1 | C_l pavan | Published | C_d Rust 1.1.1 | C_d pavan | Published |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 30° | 1.7517 | 1.182 | 1.172 | 1.4195 | 1.337 | 1.335 |
| 20 | 60° | 1.5572 | 0.826 | 0.817 | 2.8772 | 1.904 | 1.891 |
| 5 | 60° | 2.7438 | 1.101 | 1.078 | 4.8122 | 3.530 | 3.492 |

pavan's flow settles slowly there: after 40 chords of travel the second row is still at 0.829 and 1.911. Along a stream of Re 0.1 the plate's C_d is 45.5 in
pavan, and Oseen's equations have 45.7.

NACA 0012 at Re 1000 sheds vortices there, and has no published value here. The means over the second half of 80 chords, 2.0.0 → pavan: at 30° C_l 1.141 →
1.142 and C_d 0.784 → 0.779, and at 60° 1.465 → 1.213 and 2.479 → 2.168.

At 20 m/s, a Reynolds number of 1.4 million, where neither is a design number:

| | Rust 1.1.1 | 2.0.0 | pavan |
|---|---|---|---|
| NACA 0012, 5°, step 200: C_l | 0.3242095 | 0.3244397 | 0.4889429 |
| C_d | 0.142418955 | 0.142418956 | 0.0122628 |
| C_m | −0.0191469690 | −0.0191469691 | 0.0073254 |
| Greatest speed (m/s) | 23.0452775640 | 23.0452775628 | 28.0376906 |
| Time (s) | 0.5000000000000003 | 0.5 | 0.5 |
| NACA 2412, 0°, step 600: C_l | −0.0441 | −0.0441 | 0.2555 |
| NACA 0012 on 100 × 50 cells, step 400: C_l at 5° and at −5° | 0.3135, −0.3157 | 0.3157, −0.3179 | 0.4669, −0.4669 |

What a simulation accepts and does. 2.0.0 did as Rust, unless stated.

| What | Rust 1.1.1 | pavan |
|---|---|---|
| A section more than 10 chords from its chord line | cut off at the edge of the grid | `PAVAN_ERR_INVALID_GEOMETRY`, "the section must be finite, and within 10 chords" |
| A section that is not finite, such as one with a NaN thickness | refused as invalid geometry, "airfoil rasterization produced no surface cells…"; 2.0.0 took it, with a C_l of NaN | `PAVAN_ERR_INVALID_GEOMETRY`, the words above |
| A section that is taller than the grid | cut off | simulated whole, and its picture cut off |
| A cell of the picture that the section covers in part | air, with a flow in it | solid, without flow, where its middle is in the section, and on the mean line in each column of the chord |
| A coefficient, a speed or the energy that is not finite | success: C_d is a NaN at 1e104 m/s | `PAVAN_ERR_COMPUTATION`, "the flow is not finite" |
| A step after one that failed | goes on | `PAVAN_ERR_COMPUTATION`, "an earlier step failed" |
| An altitude where the density is 0 or infinite, such as 5000 km | made, and its first step refused: "viscosity out of range: inf" | `PAVAN_ERR_INVALID_ALTITUDE`, "the standard atmosphere has no air at this altitude" |
| A timestep in which the stream crosses more than 128 cells, or longer than 64 dx²/ν | accepted | `PAVAN_ERR_COMPUTATION`, with the longest in the message: the flow does not settle with longer steps |
| A timestep so short that a rate is past the f64s, 3.6e-321 s | success, with a C_l of NaN | `PAVAN_ERR_COMPUTATION`, "timestep too short, or a Reynolds number of 0" |
| An automatic timestep under 1e-12 s | 1e-12 s | as it comes |
| `pressure_iterations` over 100,000; over 2^24 cells, or 2^22 of the solver's | accepted | refused |
| `pressure_iterations` | how many pravash's multigrid makes | the least limit on a solve that ends at its tolerance: the result does not depend on it |
| `init_from_panel` | seeds pravash's pressure, and so changes the flow | shows the panels' pressure until the next step |
| A step of a simulation that was dropped, or could not be made | cannot be written | `PAVAN_ERR_COMPUTATION`, "the simulation holds nothing" |

`bl_mesh_params`, 1 m at sea level with a ratio of 1.2 unless stated: first cell, cells, layer.

| Input | Rust 1.1.1 | 2.0.0 | pavan | Why |
|---|---|---|---|---|
| −50 m/s, y⁺ = 1 | 10 µm, 10, 0 | as Rust | 7.365 µm, 35, 18.25 mm | A plate does not mind which way the stream goes |
| 50 m/s, y⁺ = 1, at an altitude of NaN | 14.6 µm, 31, 18.25 mm | 7.362 µm | NaN, 10, NaN | Both made up a viscosity |
| 50 m/s, y⁺ = 1, at 5000 km | 14.6 µm, 31, 18.25 mm | 7.362 µm, 35, 18.25 mm | 5.3e291 m, 5, 1.0e195 m | The same; this is what the formulas give in the isothermal layer's air there |
| 0.1 m, 0.5 m/s, y⁺ = 30 | 11.63 mm, 10, 8.55 mm | 11.63 mm, 10, 8.39 mm | 11.63 mm, 5, 8.39 mm | The 5 cells of any layer thinner than its first cell; Blasius's 4.91 |
| 50 m/s, y⁺ = 1e-310 | 2^64 − 1 cells | 2^63 − 1 cells | 3950 cells | The quotient overflowed; its logarithm does not |

## Behaviour

**Results that are refused.** The output is left as it was.

| What | Rust 1.1.1 | 2.0.0 | pavan |
|---|---|---|---|
| `compute_thrust` where the thrust, the power or the fuel flow is not finite: a jet or a propeller at −∞ m; 1e200 N with 1e200 kg/(N·s) | Ok, with NaNs; an infinite fuel flow | refused | `PAVAN_ERR_COMPUTATION` |
| `trim`, `trim_at_speed` where the moment or an angle is not finite: (1e300, 0, 0, −1, 1e-10) | Ok, α = ∞ and a NaN elevator | refused | `PAVAN_ERR_COMPUTATION` |
| `trim_at_speed` with an infinite wing area | Ok, C_L = 0 and the elevator at 0.0333 | as Rust | `PAVAN_ERR_COMPUTATION` |
| `trim_at_speed` with a density or a dynamic pressure below 2^−1022: the density is from about 3900 km up | Ok, with lost digits | as Rust | `PAVAN_ERR_COMPUTATION` |
| Memory that cannot be had | ends the process, or an empty list with a warning | refused | `PAVAN_ERR_OUT_OF_MEMORY` |

The solvers' and the simulation's refusals are in their sections above. Both refuse a γ of 1 or less in the inverse functions, and neither checks or promises
anything for a γ below 1 in the others: that is no gas.

**Messages.** The words are Rust's but for these and those of the new limits above. The codes are Rust's.

| Where | Rust 1.1.1, and 2.0.0 unless stated | pavan |
|---|---|---|
| `compute_thrust`, also for +∞ | "sea-level thrust must be positive", and so for "shaft power" and "propeller diameter" | "… must be positive and finite" |
| `trim_at_speed` | "weight, velocity and altitude must be finite" | "weight, velocity, altitude and wing area must be finite" |
| a dynamic pressure of 0, past the f64s or too small | "zero dynamic pressure" | "the dynamic pressure is too small or past the finite numbers" |
| a C_L past the f64s | "trim inputs must be finite" | "the lift coefficient W/(q S) is past the finite numbers" |
| `panel::solve`, a NaN in a panel | "panel geometry contains non-finite coordinates" | "panel 3 has a number that is not finite" |
| panels that run clockwise | "panels run clockwise (normals point inward); build them with panels_from_surface(upper, lower)", in 2.0.0 with the prefix `pavan_` | "panels run clockwise, normals inward; build them with pavan_panels_from_surface(&panels, &upper, &lower)" |
| `vlm::solve`, a wrong count | "panel count 40 does not match wing lattice 2 × 9 × 2 = 36; …" | the same without the product |
| a chord of more than some 2^240 spans, or a span of more than some 2^500 chords | "VLM LU decomposition failed: singular matrix — pivot is zero"; 2.0.0 "the influence system of the wing is singular", for the chord | "the wing's span and its chord are too far apart" |
| `vlm::solve`, an angle of ±90° or past it | "sweep and dihedral must be within ±90° (…)" | "sweep, dihedral and twist must be within ±90° (…)" |
| `panel::solve`, a system without an answer | "LU decomposition failed: …" | "the influence system of the panels is singular or too near it" |
| `pressure_iterations` of 0 | "pressure_iterations must be at least 1" | "pressure_iterations must be in 1..=100000, got 0" |
| a grid of too many cells | "grid cell count overflows" | "grid must have at most 16777216 cells, got 5000×5000" |
| a JSON document that is refused | serde_json's words | pavan's, with the field's name first: "velocity: expected an array" |

**JSON**
- **Numbers read** are the nearest f64. 1.1.1's serde_json was often 1 ulp off, and up to 2: it read `-1984.5926649180853` as −1984.5926649180851, and
  `0.012345678901234567890123` as 0.012345678901234567, where the nearest is 0.012345678901234568. It refused `1.7976931348623158e308`, which is read as
  1.7976931348623157e308.
- **Refused documents**: one nested more than 128 levels deep, the record included, and a lone surrogate or a byte that is not UTF-8, also inside a field that
  is passed over. 1.1.1 skipped over all three.
- **A count** is at most 2^63 − 1, and refused above it; 1.1.1 read up to 2^64 − 1.

**Records that own lists** have no copy, where Rust has `Clone`, and the drawing records no comparison, where it has `PartialEq`. One copied with `memcpy`
shares its lists, and only one of the two may be filled or dropped.

**Logging.** `pavan_log_init` sets the level of pavan's own events. 1.1.1 installed a subscriber for the whole process when there was none, and 2.0.0 set the
level of the whole process. pavan's events are warnings only, so `PAVAN_LOG=debug` shows no more than `warn`: 1.1.1's trace and debug events, of the CFD's body
projection and of its start from the panels, are of steps that there are not any more. Its warning of a control point on another panel's end is a refusal.
A wing so small that a panel's area is 0 as an f64 has its normals, and no warning of a degenerate panel.

**The turbulent 0.027/Re^(1/7)** was attributed to Schlichting. It is White's. The value is unchanged.

## Not changed

- **Models that 1.1.1 documents as simplified** are as they were, but for the CFD's; [the roadmap](roadmap.md#better-models) has better ones.

## Every function, measured

The figure is the error in units of what the function could know at best ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)); the limit is 16. "Over"
counts Rust's values past it: 30,214 of 99,071, in 79 of the 100 entries that both have. (Where Rust refuses a trim, the moment that is left over is not
counted: 220 values.) pavan has none. The rows are drawn at every magnitude, most of them far from what an aircraft meets, and 2.0.0's table was made on
fewer: its counts are not to be compared with these.

| Function | Values | Rust's worst | Over | pavan's worst |
|---|---:|---:|---:|---:|
| `standard_temperature` | 419 | 1.2 |  | 1.2 |
| `standard_pressure` | 522 | 2.0 × 10^10 | 508 | 3.1 |
| `standard_density` | 522 | 2.1 × 10^10 | 522 | 2.2 |
| `dynamic_pressure` | 300 | 2.0 |  | 2.0 |
| `speed_of_sound` | 205 | 5.1 × 10^169 | 205 | 0.8 |
| `mach_number` | 201 | 3.6 × 10^15 | 201 | 0.8 |
| `pressure_altitude` | 509 | 1.4 × 10^10 | 427 | 2.4 |
| `geopotential_altitude` | 302 | 1.0 |  | 1.0 |
| `geometric_altitude` | 304 | 1.1 |  | 1.1 |
| `lift_coefficient_thin_airfoil` | 300 | 0.9 |  | 0.9 |
| `finite_wing_lift_slope` | 505 | no value | 90 | 1.4 |
| `drag_coefficient` | 504 | no value | 49 | 0.6 |
| `lift_to_drag_ratio` | 100 | 4.3 × 10^15 | 37 | 0.3 |
| `max_lift_to_drag_ratio` | 404 | no value | 87 | 0.6 |
| `cl_at_max_ld` | 400 | 1.3 × 10^302 | 85 | 0.6 |
| `lift` | 302 | no value | 26 | 0.5 |
| `drag` | 302 | no value | 33 | 0.5 |
| `reynolds_number` | 400 | no value | 57 | 0.5 |
| `air_dynamic_viscosity` | 303 | 3.2 × 10^11 | 303 | 1.6 |
| `compute_aero_force` | 1,209 | no value | 162 | 2.0 |
| `body_to_wind` | 1,000 | 0.8 |  | 0.7 |
| `blasius_thickness` | 301 | 8.1 × 10^23 | 292 | 0.7 |
| `turbulent_thickness` | 401 | 37.1 | 121 | 0.8 |
| `skin_friction_laminar` | 300 | 1.2 × 10^12 | 300 | 1.1 |
| `skin_friction_turbulent` | 300 | 41.9 | 79 | 1.2 |
| `bl_mesh_params` | 2,832 | no value | 1,877 | 1.8 |
| `wind_from_speed_direction` | 400 | 0.5 |  | 0.5 |
| `wind_speed` | 303 | 2.5 × 10^168 | 61 | 0.4 |
| `log_wind_profile` | 402 | 1.2 |  | 1.2 |
| `power_law_wind_profile` | 608 | no value | 55 | 2.4 |
| `wind_chill` | 907 | 15.6 |  | 1.3 |
| `wind_chill_outside` | 9 | 0 |  | 0 |
| `aero_body_compute_forces` | 1,216 | no value | 1,044 | 1.6 |
| `isentropic_temperature_ratio` | 606 | 9.7 × 10^13 | 5 | 1.3 |
| `isentropic_pressure_ratio` | 707 | no value | 73 | 1.8 |
| `isentropic_density_ratio` | 706 | no value | 83 | 1.2 |
| `isentropic_area_ratio` | 811 | no value | 218 | 2.4 |
| `mach_from_area_ratio` | 343 | no value | 301 | 1.7 |
| `normal_shock_mach` | 505 | no value | 91 | 0.9 |
| `normal_shock_pressure_ratio` | 504 | 1.0 |  | 1.0 |
| `normal_shock_temperature_ratio` | 506 | no value | 98 | 0.9 |
| `normal_shock_density_ratio` | 504 | no value | 98 | 0.9 |
| `normal_shock_total_pressure_ratio` | 708 | no value | 154 | 1.8 |
| `max_deflection_angle` | 607 | no value | 158 | 1.6 |
| `oblique_shock_angle` | 345 | no value | 326 | 1.8 |
| `oblique_shock_mach` | 1,313 | no value | 150 | 1.4 |
| `prandtl_meyer_angle` | 712 | no value | 159 | 1.3 |
| `mach_from_prandtl_meyer` | 336 | no value | 282 | 2.5 |
| `fanno_parameter` | 910 | no value | 389 | 2.8 |
| `fanno_temperature_ratio` | 606 | 3.7 × 10^15 | 13 | 1.6 |
| `fanno_pressure_ratio` | 607 | 3.3 × 10^275 | 125 | 1.0 |
| `rayleigh_temperature_ratio` | 506 | no value | 17 | 3.0 |
| `rayleigh_pressure_ratio` | 505 | 3.7 × 10^15 | 14 | 1.1 |
| `rayleigh_total_temperature_ratio` | 606 | no value | 105 | 1.1 |
| `jet_thrust_at_altitude` | 588 | no value | 543 | 3.5 |
| `jet_fuel_flow` | 100 | 0.3 |  | 0.3 |
| `jet_specific_range` | 300 | 4.6 × 10^15 | 35 | 0.5 |
| `piston_power_at_altitude` | 503 | no value | 414 | 2.5 |
| `advance_ratio` | 302 | 4.4 × 10^15 | 101 | 0.5 |
| `propeller_efficiency` | 504 | no value | 227 | 0.6 |
| `propeller_thrust` | 300 | 1.9 × 10^220 | 24 | 0.4 |
| `ideal_propeller_thrust` | 369 | no value | 35 | 1.7 |
| `froude_efficiency_at_density` | 407 | no value | 25 | 1.9 |
| `froude_efficiency` | 202 | no value | 2 | 1.9 |
| `compute_thrust_jet` | 753 | no value | 496 | 3.2 |
| `compute_thrust_propeller` | 1,899 | no value | 1,535 | 3.8 |
| `neutral_point` | 301 | 8.2 × 10^15 | 36 | 0.6 |
| `longitudinal_stability` | 800 | 6.0 × 10^15 | 468 | 0.4 |
| `cm_alpha` | 604 | 3.6 × 10^149 | 15 | 0.7 |
| `flap_effectiveness` | 503 | 6.6 × 10^15 | 245 | 1.4 |
| `elevator_effectiveness` | 400 | no value | 186 | 0.8 |
| `trim` | 1,512 | no value | 606 | 0.5 |
| `trim_at_speed` | 1,347 | no value | 1,174 | 0.6 |
| `cp_to_lift_per_span` | 604 | no value | 67 | 0.7 |
| `flow_to_reynolds` | 300 | no value | 51 | 0.5 |
| `flow_to_aeroacoustic_power_db` | 663 | no value | 464 | 1.6 |
| `mach_to_shock_noise_db` | 208 | 0.9 |  | 0.9 |
| `stagnation_to_heat_flux` | 301 | 2.0 × 10^25 | 1 | 0.5 |
| `mach_to_stagnation_temperature` | 302 | no value | 7 | 0.7 |
| `skin_friction_to_heat_flux` | 403 | no value | 77 | 0.6 |
| `naca_surface` | 3,740 | no value | 2,059 | 3.5 |
| `panel_solve` | 2,141 | – |  | 0.4 |
| `biot_savart_segment` | 10,791 | no value | 3,016 | 3.3 |
| `vlm_solve` | 1,728 | no value | 1,181 | 3.5 |
| `altitude_to_flight_conditions` | 657 | 2.0 × 10^8 | 421 | 1.3 |
| `wind_to_effective_airspeed` | 204 | 0.4 |  | 0.4 |
| `static_margin` | 202 | 0.4 |  | 0.4 |
| `aero_body_lift_curve_slope` | 304 | 1.8 |  | 1.9 |
| `is_turbulent` | 105 | 0 |  | 0 |
| `wing_planform` | 1,824 | no value | 126 | 0.5 |
| `vlm_oswald_efficiency` | 605 | no value | 195 | 0.7 |
| `vlm_generate_panels` | 20,682 | no value | 3,813 | 1.5 |
| `panels_from_surface` | 4,488 | no value | 841 | 1.2 |
| `naca_from_digits` | 609 | 0.5 |  | 0.5 |
| `naca_presets` | 9 | 0.4 |  | 0.4 |
| `airfoil_profile` | 3,096 | no value | 1,095 | 2.5 |
| `boundary_layer_flat_plate` | 2,876 | 8.7 × 10^13 | 947 | 1.2 |
| `flow_field_uniform` | 1,683 | 0.5 |  | 0.3 |
| `panel_mesh_from_solution` | 796 | 0 |  | 0 |
| `trim_at_speed_coefficients` | 400 | 1.3 × 10^8 | 200 | 0.7 |
| `refusals` | 72 | no value | 6 | 0 |

"No value": Rust gave NaN, infinity or a refusal where there is an answer. The rows without an "Over" count passed in Rust too.

- `panel_solve` has no figure for Rust. It solves another problem, with the trailing edge open and C_l from the pressures, so its distance from the exact
  solution of pavan's equations is the model's; the table in [The panel method](#the-panel-method) shows it.
- `vlm_solve`: the equations differ as well, for C_m and for every wing with twist, and that is part of Rust's count.
- `vlm_generate_panels`: part of Rust's count comes from the twist, for its vortices are on another sheet.
- `naca_surface`, `biot_savart_segment` and others: the rows go to the ends of the f64s, where Rust's products overflow, and that is most of the count.
- `boundary_layer_flat_plate`, `blasius_thickness`, `skin_friction_laminar` and `bl_mesh_params`: Blasius's constants. Those with an altitude: the gas constant.
- `wing_planform` is the area, the aspect ratio and the number of panels; a count past every i64 is 2^63 − 1 in pavan and a larger one in Rust, which is another
  type and no error.
- `wind_chill_outside` is `wind_chill` where the formula does not apply, and `refusals` are arguments that have to be refused.
- The functions without a row have no exact value, or no number; `NO_SPEC` in `scripts/oracle/exact.py` names each with the reason.

## Sources

- [U.S. Standard Atmosphere, 1976](https://ntrs.nasa.gov/citations/19770009539): the layers, and eq. 51 and table 10 for viscosity. Its errata sheet corrects S
  in table 2 to 110.4 K.
- ICAO Doc 7488/3, *Manual of the ICAO Standard Atmosphere*, 3rd ed., 1993: the primary constants and table 1. Read in
  [a third party's copy](http://philcrowther.com/Aviation/documents/ICAO7488.3_1994.pdf). ISO 2533:1975 has the same constants.
- [NACA Report 1135](https://ntrs.nasa.gov/citations/19930091059), *Equations, Tables, and Charts for Compressible Flow*: the isentropic, shock and expansion
  relations.
- Çengel and Cimbala, *Fluid Mechanics*, [tables A-15 and
  A-16](https://www.me.psu.edu/cimbala/me420/Links/Compressible_flow_tables_Cengel_Cimbala-appendix.pdf): Rayleigh and Fanno flow.
- Majdalani and Xuan, Physics of Fluids 32 (2020) 123605, [arXiv:2009.04097](https://arxiv.org/abs/2009.04097), table 5: Blasius's constants. They are solved
  for in `scripts/oracle/sources.py` as well, at two precisions that agree.
- [Turbulent boundary layers](https://stern.lab.uiowa.edu/sites/stern.lab.uiowa.edu/files/2025-01/Chapter%207.5%20Turbulent%20Boundary%20Layer.pdf), University
  of Iowa, p. 7: White's 0.027/Re^(1/7), whose own thickness is 0.16 x/Re^(1/7).
- [NACA TM 1218](https://ntrs.nasa.gov/citations/20050040758), eq. 17.9: the thickness 0.37 x/Re^(1/5).
- Gagg and Farrar (1934), as printed in [NACA TM 895](https://ntrs.nasa.gov/citations/19930094521), p. 6, eq. (D): the power of a piston engine with altitude.
- [NACA TN 3324](https://ntrs.nasa.gov/citations/19930084097), p. 14: Helmbold's lift slope.
- US National Weather Service, [wind chill](https://www.weather.gov/safety/cold-wind-chill-chart). WMO,
  [roughness lengths](https://codes.wmo.int/wmdr/SurfaceRoughnessDavenport).
- [NASA CR-189717](https://ntrs.nasa.gov/citations/19930002833), section 2.1: Lighthill's scaling. The factor I² is the library's own.
- [NACA Report 460](https://ntrs.nasa.gov/citations/19930091108), pp. 4 and 5: the four-digit sections, with their open base.
- G. R. Hough, [NASA SP-405](https://ntrs.nasa.gov/citations/19760021075), p. 328: the slope 2.474 of a rectangular wing of aspect ratio 2.
- The CFD's published values: [ADR 003's references](../adr/003-a-laminar-solver-for-the-cfd.md#references).
