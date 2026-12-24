# Beside the other libraries

What pavan answers for a program that uses it with another library of AGNOS, and what each side's numbers mean ([ADR 004](../adr/004-bridges.md)). Only
impetus needs a bundle of its own. The others take plain numbers, from the functions of `dist/pavan.cyr`, and pavan needs none of them.

| Beside | pavan gives | Where |
|---|---|---|
| [impetus](#impetus) | The air's force and torque on a rigid body, and a step of the world with them | `dist/pavan-physics.cyr` |
| [badal](#badal) | An aircraft's forces, trim and engine in the day's air | the core |
| [ushma](#ushma) | The temperature and the coefficient by which a stream heats a wall | the core |
| [dravya](#dravya) | The shear force and the bending moment along a wing | the core |
| [pravash, goonj and more of badal and ushma](#the-older-conversions) | Single conversions, since 1.1 | the core |
| [soorat](getting-started.md) | Meshes and lines to draw | the core |

## impetus

impetus moves rigid bodies, and knows no air. This bridge gives each body the air's force on its surfaces before every step. It is a bundle of its own, so the
program names impetus too, and names it first:

```toml
[deps.impetus]
git = "https://github.com/MacCracken/impetus.git"
tag = "2.0.0"
modules = ["dist/impetus-3d.cyr"]

[deps.pavan]
git = "https://github.com/MacCracken/pavan.git"
tag = "2.1.1"
modules = ["dist/pavan.cyr", "dist/pavan-physics.cyr"]
```

A ball that falls until its drag is its weight:

```cyrius
include "lib/impetus-3d.cyr"
include "lib/pavan.cyr"
include "lib/pavan-physics.cyr"

fn main(): i64 {
    alloc_init();
    var ball: PavanSurface;
    var body: PavanAeroBody;
    var zero: PavanVec3;                       # it faces nowhere, and its force acts at the centre
    memset(&zero, 0, sizeof(PavanVec3));
    pavan_aero_body_new(&body, 0.00421, 0.47, 0.0, 0.0, 0.0);
    var e = pavan_surface_new(&ball, &body, &zero, &zero, 0);
    var air: PavanPhysicsAir;
    e = e | pavan_physics_air_uniform(&air, &zero, 1.225, 0);

    var world: ImPhysicsWorld = ImPhysicsWorld_new(ImWorldConfig_default());
    var handle = world.add_body(ImBodyDesc_default());
    var shape: ImColliderDesc = ImColliderDesc_new(ImColliderShape_ball(0.0366));
    shape.has_mass = 1;
    shape.mass = 0.145;
    var t, collider = world.add_collider(handle, shape);
    if (e != PAVAN_ERR_NONE || is_ok(t) == 0) { return 1; }

    var craft: PavanCraft;
    craft.body = handle;
    craft.surfaces = &ball;
    craft.count = 1;
    var step = 0;
    while (step < 1200) {                      # 20 s, in place of world.step()
        if (pavan_physics_step(&world, &craft, 1, &air, 0) != PAVAN_ERR_NONE) { return 1; }
        step = step + 1;
    }
    var state: ImBodyState;
    var t2, missing = world.get_body_state(handle, &state);          # state.linear_velocity.y is −34.3 m/s
    world.free();
    return is_ok(t2) == 0;
}

var r = main();
sys_exit_group(r);
```

An aircraft is a list of `PavanSurface` one after the other: a wing in two halves, a tailplane, a fin. [physics.cyr](../examples/physics.cyr) flies one.

- **Axes.** A surface's normal and point are in the axes of its body, and turn with it. The wind, the forces and the torques are in the axes of impetus's
  world, of which its default gravity takes y for up. `PavanWindField` has z up: a wind made with `pavan_wind_from_speed_direction` has to be turned before it
  goes into a `PavanPhysicsAir`.
- **Places are from the centre of mass**, which is the body's origin for impetus, whatever its colliders' offsets are. A wing's force acts at its aerodynamic
  centre, a quarter of the chord behind its leading edge. An aircraft is stable with the centre of mass ahead of its neutral point, `pavan_neutral_point`.
- **A wing that rolls needs two halves**, each with its own point: one surface at the centre meets no other air when the body rolls, and nothing damps it.
- **`pavan_physics_air_standard`** takes the altitude of the world's origin and adds the body's height, against the world's gravity, or along y without one.
- **max_velocity**: impetus cuts every body's speed to its config's `max_velocity`, 100 m/s unless set. Set it for anything faster: `config.max_velocity =
  400.0;` before the world is made.
- **The step is of the first order**, as impetus's own. The force is worked out at its start and held through all its sub-steps, so that `sub_steps` does not
  make the air's part finer: a shorter `timestep` does. A light body with a large surface needs one well under m/(ρ V S C_D), and one with a fin well under
  the time in which it swings.
- **Sleep.** In still air a body slower than 1 cm/s and 0.01 rad/s, of whose surfaces none moves faster than 1 cm/s either, is given no force, so that it can
  fall asleep and goes on sleeping. In a wind it is awake.
- **A refusal** gives no force to any body, and the world does not move. Only what is not finite, a density below 0, a quaternion of zeros and a handle that
  is not live are refused, and a call for which there is no memory.
- **Time and memory.** A force is right whatever cancels in it. An aircraft of three surfaces takes some 30 µs a step in flight, and no memory. Where a
  sum cancels nearly all of its digits, as the stream across the fin does in a flight without any sideslip, the force on that surface is worked out in whole
  numbers of as many digits as it takes. That is three times as long, in memory of the freelist that is given back before the call returns.

`pavan_physics_apply` gives the forces of one body and leaves the step to the program, for one that has forces of its own to add. `pavan_physics_force`
answers for one surface and a state, and moves nothing.

It leaves out: stall (the lift goes on growing as sin α cos α, to 45°), the wake of one surface on another, compressibility, a moment about the surface's own
point (C_m), and added mass. A static or kinematic body gets no force.

## badal

The air as it is. A function of pavan that takes an altitude has the standard atmosphere's air. badal knows the day's: `badal_atmospheric_state_density` gives
the density of its state (kg/m³), and `badal_wind_at_height` or a program's own wind field the wind (m/s). Three functions take the density:

| Function | What it answers |
|---|---|
| `pavan_density_altitude` | The geopotential altitude (m) where the standard atmosphere has that density |
| `pavan_aero_body_compute_forces_in_air` | An aircraft's lift and drag |
| `pavan_trim_at_speed_in_air` | The angle of attack and the elevator's deflection that carry its weight |

```cyrius
var state: BadalAtmosphericState;
badal_atmospheric_state_new(&state, 308.15, 82960.0, 20.0, 1655.0, 0);          # 35 °C and 829.6 hPa at 1655 m
var density: f64 = badal_atmospheric_state_density(&state);                     # 0.938 kg/m³
var headwind: f64 = badal_wind_at_height(5.0, 10.0, 30.0, 0.03);                # 5 m/s at 10 m, here at 30 m
var airspeed: f64 = pavan_wind_to_effective_airspeed(45.0, headwind);           # 45 m/s over the ground

var body: PavanAeroBody;
var force: PavanAeroForce;
var trim: PavanTrimSolution;
pavan_aero_body_light_aircraft(&body);
pavan_aero_body_compute_forces_in_air(&force, &body, airspeed, density, 0.1);
var slope: f64 = pavan_aero_body_lift_curve_slope(&body);
var e = pavan_trim_at_speed_in_air(&trim, 10000.0, airspeed, density, body.reference_area, 0.05, -1.0, -1.5, slope, 0);

var high: f64 = pavan_density_altitude(density);                                # 2697 m
var power: f64 = pavan_piston_power_at_altitude(120000.0, high);                # 88.1 kW
```

- **An engine takes the density altitude.** `pavan_jet_thrust_at_altitude`, `pavan_piston_power_at_altitude` and `pavan_compute_thrust` know the air by its
  density alone, so at `pavan_density_altitude(density)` they have the day's. The pressure altitude is another number: 1655 m on that day, against 2697 m.
- **The speed is the one through the air**: the size of the aircraft's velocity over the ground less the wind's. `pavan_wind_to_effective_airspeed` has it for
  a wind along the flight.
- `badal_density_altitude(pressure, temperature)` is the same altitude from a pressure and a temperature. The two are 0.1 mm apart here, for badal's gas
  constant is the standard's printed 287.05287 J/(kg·K) and pavan's the exact quotient behind it. `pavan_density_altitude` needs only the density.
- At `pavan_standard_density(h)` the two `_in_air` functions give what their namesakes give at h, to the bit, up to some 3900 km, where that density is no
  longer a normal f64.
- **Ask first that the density is positive.** `pavan_density_altitude` gives 0 for one that is not, which is sea level, and an engine has all its power there.
- **What it leaves out.** A density altitude stands for the density and nothing else: the temperature, the pressure, the speed of sound and the viscosity at
  that altitude are not the day's. So it is no altitude for `pavan_bl_mesh_params`, `pavan_altitude_to_flight_conditions` or the CFD, which take those from it
  too: on this day the Reynolds number would be 11 % too high. Take a Mach number from `pavan_speed_of_sound` of the day's temperature, and a Reynolds number
  from `pavan_air_dynamic_viscosity` of it. A real engine's lapse depends on the temperature too, and `pavan_jet_thrust_at_altitude` leaves that out in any
  air. badal's density is that of dry air; saturated air at 35 °C and sea level is 2 % lighter. Gusts and shear over the aircraft are not modelled.

`docs/examples/weather.cyr` is a whole program, with a barometer and a thermometer in the place of badal.

## ushma

ushma conducts heat through a wall whose surface is heated by a convective condition, −k dT/dx = h (T − T_fluid): `us_boundary_convective(out, h, t_fluid,
k)`. Beside a stream of air pavan gives two of the three numbers:

- `t_fluid` is the **recovery temperature**, `pavan_recovery_temperature`, and not the stream's own nor its stagnation temperature. At low speed all three are
  one. At Mach 2 in the stratosphere they are 371 K, 217 K and 390 K: air of 217 K heats a wall of 300 K.
- `h` is `pavan_plate_heat_transfer_coefficient`, at a distance from the leading edge.
- `k` is the **wall's** conductivity, which pavan does not know. `pavan_air_thermal_conductivity` is the air's: it goes into h, never here.

At high speed the air beside the wall is far hotter than the stream, and its properties change across the layer. The formulas hold with all of them taken at
Eckert's reference temperature, T* = T + 0.50 (T_w − T) + 0.22 (T_r − T), at the stream's pressure and speed ([NASA
CR-420](https://ntrs.nasa.gov/citations/19660012405), eq. 1, on Eckert, Trans. ASME 78, 1956):

```cyrius
# (h (W/(m²·K)), T_fluid (K)) at x metres from the leading edge of a plate at `wall` K, in air of a temperature (K) and
# a pressure (Pa) at a speed (m/s).
fn plate(x: f64, wall: f64, temperature: f64, pressure: f64, speed: f64): (f64, f64) {
    var mach: f64 = pavan_mach_number(speed, temperature);
    var rho: f64 = pressure / (PAVAN_GAS_CONSTANT_AIR * temperature);
    var re: f64 = pavan_reynolds_number(rho, speed, x, pavan_air_dynamic_viscosity(temperature));
    var turbulent = pavan_is_turbulent(re);
    var recovery: f64 = pavan_recovery_temperature(temperature, mach, pavan_air_prandtl_number(temperature), turbulent);

    # The air's properties at Eckert's reference temperature.
    var star: f64 = temperature + 0.5 * (wall - temperature) + 0.22 * (recovery - temperature);
    var pr: f64 = pavan_air_prandtl_number(star);
    recovery = pavan_recovery_temperature(temperature, mach, pr, turbulent);
    rho = pressure / (PAVAN_GAS_CONSTANT_AIR * star);
    re = pavan_reynolds_number(rho, speed, x, pavan_air_dynamic_viscosity(star));
    var h: f64 = pavan_plate_heat_transfer_coefficient(x, re, pr, pavan_air_thermal_conductivity(star), turbulent);
    return (h, recovery);
}
```

With ushma, inside a function: 2 mm of aluminium at 1 m, Mach 2 and 15 km.

```cyrius
var h, fluid = plate(1.0, 300.0, 216.65, 12044.6, 590.0);         # 160.9 W/(m²·K) and 371.1 K
var outside: UsBoundaryCondition;
us_boundary_convective(&outside, h, fluid, 167.0);                # 167 W/(m·K) is the aluminium's
```

An insulated wall of ushma's (`us_grid1d_new` with 11 nodes and a diffusivity of 6.9e-5 m²/s) that starts at 300 K is at 361.4 K after a minute.
`pavan_stagnation_to_heat_flux(fluid, wall, h)` is the heat into a wall without ushma, as in [the example](../examples/heating.cyr).
`us_velocity_to_convection_coefficient` of ushma is for the inside of a pipe, and not for a plate.

What it leaves out:

- **A nose.** The plate starts at a sharp edge, in a stream of one pressure. At the stagnation point of a blunt nose neither h nor its law is a plate's.
- **The state at the edge of the layer.** Behind a shock, or on a surface that is inclined to the stream, T, p, M and the speed are those beside the wall, and
  not the free stream's: `pavan_oblique_shock_angle` and the relations beside it give them.
- **The transition.** `pavan_is_turbulent` changes over at Re_x = 500 000, all at once. A real layer takes a stretch for it, and where it begins depends on
  the stream and the surface. Behind it the turbulent law counts from the leading edge, as if the whole layer were turbulent.
- **Hot air.** c_p is 7/2 R throughout. By NACA Report 1135, eq. 178, the air's is 5 % more at 600 K and 14 % more at 1000 K, and so is its Prandtl number.
  Above that, Eckert takes enthalpies in place of temperatures.
- **Radiation**, a temperature that changes along the wall, roughness, and free convection at rest.

The laminar law is within 2 % of the exact solution for a Prandtl number of 0.6 or more, and gives too much below: 10 % at 0.1. The recovery factor, √Pr =
0.845 or ∛Pr = 0.89, has been measured as 0.881 and as 0.884 to 0.897 at Mach 2.4 ([NACA TN 2077](https://ntrs.nasa.gov/citations/19930082751)). The turbulent
law is 3 % under the usual 0.0296 Re_x^(4/5) ∛Pr ([table 7.1](https://www.et.byu.edu/~vps/ME340/TABLES/7.1.pdf) of a course at Brigham Young University, for
Prandtl numbers from 0.6 to 60) at Re_x = 5e5, and 15 % over it at 1e7.

## dravya

The lattice knows the lift along the span; `pavan_vlm_span_load` sums it from a station outwards. It answers two numbers: the shear force there (N), and the
bending moment about it (N m), positive for a lift up, which bends the tip up. dravya's beams make stresses of them.

```cyrius
include "lib/pavan.cyr"
include "lib/dravya.cyr"

# The bending stress (Pa) at the root of a solid spar, `width` by `depth` (m), of a wing solved at `speed` m/s; 0 when it is refused.
fn root_stress(flow: *PavanVlmSolution, wing: *PavanWingGeometry, density: f64, speed: f64, width: f64, depth: f64): f64 {
    var load: PavanSpanLoad;
    if (pavan_vlm_span_load(&load, flow, wing, density, speed, 0.0, 0) != PAVAN_ERR_NONE) { return 0.0; }
    var i: f64 = width * depth * depth * depth / 12.0;
    return dravya_bending_stress(load.bending_moment, depth / 2.0, i);
}
```

[docs/examples/loads.cyr](../examples/loads.cyr) solves a wing and prints both numbers along it, and the root's stresses, with the beam's formulas written
out.

- The speed is the one that the solution was solved for: its circulations are in m²/s. The density is the caller's, so the same solution serves any air.
- The station y is measured along the span as projected on y, from the root to the right. A y below 0 is on the left half, and y = 0 is the root of the right
  one. A lattice's own solution is the same on both sides; for a load made by hand the left root is a y just below 0, such as −1e-300.
- The lift is even along each strip, so the loads are exact for the lattice's solution, and between its strips' edges the moment is a parabola. The lattice
  ends a quarter of a strip's width inside each tip: more strips bring that nearer. For many stations call it for each.
- With a dihedral δ the numbers are the lift's. The force on the wing is normal to it, and at a small angle of attack α the spar itself carries shear/cos δ
  and bending_moment/cos² δ. That is off by some 1 − cos α, 1.5 % at 10°, and by more where the wing is swept as well.

What it leaves out, and a program has to see to:

- **The wing's weight, and its fuel's.** These loads are the air's alone. What hangs outboard of the station relieves both, times the load factor: take its
  weight off the shear, and its weight times its distance from the station off the moment.
- **Torsion.** Neither number says how the lift twists the wing. On a swept wing the moment is about an axis along the stream, not across the spar.
- **The drag**, which bends the spar backwards, and a wing that bends under its load and so changes it.

## The older conversions

Those of 1.1, each a line of its own:

| Beside | Function | What it answers |
|---|---|---|
| badal | `pavan_altitude_to_flight_conditions` | The standard's density, pressure and temperature at an altitude |
| badal | `pavan_wind_to_effective_airspeed` | The speed through the air, from the one over the ground and the headwind |
| pravash | `pavan_cp_to_lift_per_span` | A section's lift from its pressure coefficients |
| pravash | `pavan_flow_to_reynolds` | A Reynolds number |
| goonj | `pavan_flow_to_aeroacoustic_power_db` | The level of a stream's sound power, by Lighthill's scaling |
| goonj | `pavan_mach_to_shock_noise_db` | What a shock adds to it |
| ushma | `pavan_mach_to_stagnation_temperature` | The temperature of air brought to rest |
| ushma | `pavan_stagnation_to_heat_flux` | The heat into a wall from a temperature and a coefficient |
| ushma | `pavan_skin_friction_to_heat_flux` | The heat into a wall from its friction, by Reynolds' analogy |

[Getting started](getting-started.md#beside-badal-pravash-and-goonj) says where the constants of badal, pravash and goonj differ from pavan's.
