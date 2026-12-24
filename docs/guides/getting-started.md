# Getting started

`cyrius doc lib/pavan.cyr` prints every function with its arguments, units, range and refusals. The records and the units of their fields stand beside
each `struct` in the source.

## A number

A function of numbers returns its number.

```cyrius
include "lib/pavan.cyr"

alloc_init();
var t: f64 = pavan_standard_temperature(3000.0);                  # 268.65 K
var mach: f64 = pavan_mach_number(80.0, t);                       # 0.243
sys_exit_group(0);
```

Units are SI and angles radians, but for `pavan_wind_chill`, in degrees Celsius and km/h, and the two noise levels, in dB. Altitudes are geopotential;
`pavan_geopotential_altitude` converts a geometric one.

Where a function takes an altitude, its air is the standard atmosphere's. In other air an engine, `pavan_compute_thrust`, takes the density altitude, which
`pavan_density_altitude` gives and which is not the pressure altitude. An aircraft's forces and its trim take the density itself, by
`pavan_aero_body_compute_forces_in_air` and `pavan_trim_at_speed_in_air`. That altitude stands for the density alone: what also takes the temperature or the
viscosity from an altitude, such as `pavan_bl_mesh_params` and the CFD's flight conditions, has no altitude for a hotter day.

## A function that can refuse

It returns a code, writes its result through a pointer, and leaves the result as it was when it refuses. The last argument says why, or is 0. (A record
without values, as `err` here, is a local: this is the inside of a function.)

```cyrius
var err: PavanError;
var why: PavanBuf;
pavan_error_init(&err, 0);
pavan_buf_init(&why, 0);
var m: f64 = 0.0;
if (pavan_mach_from_area_ratio(&m, 0.5, 1.4, 1, &err) != PAVAN_ERR_NONE) {
    println(pavan_error_name(err.code));                          # InvalidGeometry
    if (pavan_error_display(&err, &why) == PAVAN_ERR_NONE) {
        print(why.ptr, why.len);                                  # invalid geometry: area ratio must be finite and >= 1.0, got 0.5
    }
}
pavan_buf_drop(&why);
pavan_error_drop(&err);
```

- `pavan_naca_surface_coordinates`, `pavan_vlm_generate_panels` and `pavan_flow_field_uniform` leave what they fill empty when memory is refused.
  The functions that make or run a simulation say in their comment what is left.
- A function that can only run out of memory, because it fills a list or adds to one, takes no `err`, and neither does a `_to_json`: the code says it all.
- The compiler warns when a function's code or number is not used, but not for the functions that cannot refuse and return 0, nor for `pavan_error_set`, which
  returns the code it was given, and `pavan_log_init`, which returns the level.

## A section and its flow

Lists are `PavanBuf`s. Initialise each, and drop it when done.

```cyrius
var profile: PavanNacaProfile;
var upper: PavanBuf;
var lower: PavanBuf;
var panels: PavanBuf;
var flow: PavanPanelSolution;
pavan_naca2412(&profile);
pavan_buf_init(&upper, 0);
pavan_buf_init(&lower, 0);
pavan_buf_init(&panels, 0);
pavan_panel_solution_init(&flow);
var e = pavan_naca_surface_coordinates(&profile, 100, &upper, &lower);
if (e == PAVAN_ERR_NONE) { e = pavan_panels_from_surface(&panels, &upper, &lower); }
if (e == PAVAN_ERR_NONE) { e = pavan_panel_solve(&flow, &panels, 0.0, 0); }
if (e == PAVAN_ERR_NONE) {
    var cl: f64 = flow.cl;                                        # 0.261, and flow.cm is −0.056
    var cp: f64 = load64(flow.cp.ptr + 8 * 50);                   # −0.405, the pressure coefficient of panel 50 of flow.cp.len
}
pavan_panel_solution_drop(&flow);
pavan_buf_drop(&panels);
pavan_buf_drop(&lower);
pavan_buf_drop(&upper);
```

The second argument of `pavan_buf_init` is the allocator, 0 for the freelist. A record in a list has a function that finds it, as `pavan_panel_at`.

- `upper` and `lower` are two buffers. `panels` may be one of them, which is then lost.
- An open trailing edge needs nothing from you: the solver closes it. End each surface at its own last point, and do not draw the side across the edge: with
  one, NACA 0012 has a C_l of −0.22 at 0° instead of 0.
- One point too many behind the edge is refused where the gap runs straight back over half or more of the last side, and may put C_l far off where it does not.
- Give both surfaces as many points where you can: with 80 above and 40 below, NACA 0012's C_l is 0.007 off at 0°.
- Twice as many panels about halve the error. On a thin section trust C_l and C_m, not C_p and C_d: with 78 panels NACA 0001 at 5° has C_l to 0.01, and a
  C_d of 0.02 that should be 0.

A section of one's own takes the place of the first call. Give each surface from the leading edge to the trailing edge, both from the same first point:

```cyrius
var e = pavan_buf_add_point(&upper, 0.0, 0.0) | pavan_buf_add_point(&upper, 0.5, 0.1) | pavan_buf_add_point(&upper, 1.0, 0.0)
  | pavan_buf_add_point(&lower, 0.0, 0.0) | pavan_buf_add_point(&lower, 0.5, -0.1) | pavan_buf_add_point(&lower, 1.0, 0.0);
```

That is 4 panels, with a C_l of 0.349 at 0.05 rad. `pavan_buf_add_f64` does the same for a list of numbers, such as the angles of
`pavan_panel_solve_multi`, which takes their address and count: `angles.ptr` and `angles.len`.

## A wing

```cyrius
var wing: PavanWingGeometry;
var lattice: PavanBuf;
var lift: PavanVlmSolution;
pavan_wing_tapered(&wing, 10.0, 1.5, 0.5, 20, 4);                 # 10 m, chords of 1.5 and 0.5 m, 20 strips a side of 4 panels
wing.twist_tip_rad = -0.05;                                       # before the panels are made
pavan_buf_init(&lattice, 0);
pavan_vlm_solution_init(&lift);
var e = pavan_vlm_generate_panels(&lattice, &wing);
if (e == PAVAN_ERR_NONE) { e = pavan_vlm_solve(&lift, &lattice, &wing, 0.1, 50.0, 0); }
if (e == PAVAN_ERR_NONE) {
    var cl: f64 = lift.cl;                                        # 0.394, and lift.cdi is 0.00534
}
pavan_vlm_solution_drop(&lift);
pavan_buf_drop(&lattice);
```

Generate the panels again whenever the wing changes: the solver compares them with the wing and refuses others with `PAVAN_ERR_INVALID_GEOMETRY`. Ten
strips per half span give C_L to about 1 %. Much sweep, or twist that takes lift away, needs more, up to 80. With more than 60° of dihedral double the strips
until the result stands still.

## CFD

It is a bundle of its own, so the program names pravash too, and names it first: cyrius reads the bundles in the manifest's order, whatever the
program's includes say.

```toml
[deps.pravash]
git = "https://github.com/MacCracken/pravash.git"
tag = "2.0.1"
modules = ["dist/pravash.cyr"]

[deps.pavan]
git = "https://github.com/MacCracken/pavan.git"
tag = "2.1.1"
modules = ["dist/pavan.cyr", "dist/pavan-cfd.cyr"]
```

```cyrius
include "lib/thread.cyr"
include "lib/pravash.cyr"
include "lib/pavan.cyr"
include "lib/pavan-cfd.cyr"
```

[airfoil_cfd.cyr](../examples/airfoil_cfd.cyr) is a whole program.

The flow is laminar. NACA 0012 at Reynolds numbers from 100 to 1000 and 0° to 10°, with the default 200 × 100 cells, has a C_l inside the range of published
solutions and a C_d within 2.1 % of them. Choose the chord c and the speed V for the Reynolds number V·c/ν, with ν = 1.46e-5 m²/s at sea level.

**At the speed of an aircraft it gives a picture, and not design numbers**: the boundary layer is thinner than a cell and never turns turbulent. Take those
from the panel method and the vortex lattice.

- The chord is a tenth of the columns, and at least 10 cells: `domain_width / 10` with the default grid. With 10 cells to the chord, not 20, C_l is 2 %
  less at Re 500 and 8 % less at Re 1000.
- A small grid does not make a step cheap: the solver's own has some 5,700 cells at the least. 20 × 10, 60 × 30 and 100 × 50 take the same time, and 200 × 100
  some 2.5 times that.
- `dt = 0` lets the stream cross one cell in a step, or less in slow air. A longer one is divided as needed, up to 128 cells, or 64 dx²/ν in very slow air;
  `pavan_airfoil_cfd_new` refuses more and says how long it may be.
- The first steps have the forces of a sudden start. Let the stream go over some 15 chords, 300 steps of `dt = 0`, before you read a coefficient. A steep
  stream at a Reynolds number of 20 or less takes 40 and more.
- A flow that sheds vortices never settles: take the mean of some 25 chords. A timestep of half the automatic one does not change that mean, since the solver
  takes the same steps. With a quarter of it C_l is 2 % less at Re 1000 and 10°, and 7 % less at Re 5000 and 5°.
- Any angle will do. For a stream steeper than some 20°, or from behind, the solver takes 40 chords of air on every side, and for one slower than Re 8 as many
  as 40/Re: its own grid then has up to some three times the cells. A flat plate at Re 5 and 20 has the published C_l and C_d within 2.2 % up to 60°. At Re 1000
  steep angles were compared with no published value.
- `pavan_airfoil_cfd_init_from_panel` shows a panel solution's pressure in the grid until the next step. It does not change the flow.

## Axes and signs

| | x | y | z |
|---|---|---|---|
| Wind | horizontal | horizontal | up |
| Sections and the CFD | downstream | up | |
| Wings | downstream | to the right tip | up |

- A wind's direction is the way it blows to, from +x towards +y. For an engine with y up, (x, y, z) becomes (x, z, −y).
- Lift is perpendicular to the relative wind and drag along it. Moments are positive nose up: a section's about its quarter chord, a wing's about the
  root's leading edge.
- A section's chord runs from x = 0 to x = 1. Scale another one to that first.

## What each model covers

Every function is within the error limit of its own formula. How well the formula fits the world is another matter:

| Model | Holds for | Elsewhere |
|---|---|---|
| Atmosphere | −5 to 84.852 km: the standards' own values | Below, the same gradient; above, isothermal at 186.946 K |
| Thin airfoil, `PavanAeroBody` | Angles below the stall. The lift slope is above the converged lattice's: by 4.4 to 7.6 % for rectangular wings with aspect ratios from 2 to 23, and by 1.7 to 5.7 % for a taper of 0.4 to 0.5 | No stall: C_L goes on as sin α, to 4.83 at 90° for the light aircraft |
| `PavanAeroBody` | Wings. An aspect ratio of 0 means no finite-span correction, 2π sin α | A body without a wing: `pavan_drag` |
| Panel method, vortex lattice | Attached flow without viscosity, far below the speed of sound | No stall and no friction |
| Boundary layer | A flat plate. `pavan_is_turbulent` changes over at Re = 500,000 | |
| A plate's heat transfer | A Prandtl number of 0.6 or more, one temperature along the plate, no pressure gradient | Laminar, 10 % too much at Pr = 0.1 |
| Air's Prandtl number | Up to some 400 K, where it is 0.8 % low | 5 % low at 600 K, 14 % at 1000 K |
| `pavan_vlm_span_load` | The air's load alone | The wing's weight is the caller's to take off |
| `dist/pavan-physics.cyr` | Surfaces that do not stall: the lift goes as sin α cos α | No wake of one surface on another |
| `pavan_wind_chill` | Up to 10 °C, from 4.8 km/h at 10 m above the ground | The temperature itself: a step |
| Wind profiles | Above the roughness length; above the ground | 0 |
| Piston engine | Naturally aspirated | No power from 16.9 km up |
| Jet | σ^0.7 at any speed, a fixed TSFC | |
| Propeller | 2500 rpm, η_max(1 − e^(−5J)) | |
| `pavan_trim` | C_L = C_Lα α. `pavan_aero_body_compute_forces` has sin α, and the same C_L at arcsin(C_L/C_Lα) | |
| Gas dynamics | A perfect gas with γ ≥ 1, and γ > 1 for the inverses | The inverses refuse a γ of 1 or less; elsewhere nothing is checked below 1, and nothing is promised |
| `pavan_mach_to_stagnation_temperature` | Air, γ = 1.4 | |
| CFD | Laminar flow at Re 5 to 1000 | A picture |

## Limits

| What | From | To | Memory |
|---|---:|---:|---|
| Panels of a section | 4 | `PAVAN_MAX_PANELS` = 2048 | 180 MB at 2048 for a NACA section, 680 MB at most |
| Perimeter of a section | 2^−400 | 2^400 | |
| Panels of a lattice, 2 · n_span · n_chord | 2 | `PAVAN_MAX_VLM_PANELS` = 4096 | 101 MB at 4096 |
| Sweep, dihedral and twist | | under 90° either way | |
| Cells of a simulation | 20 × 10 | 2^24, and 2^22 of the solver's own: some 5700 columns for a section 12 % thick | 80 bytes each, and 460 for each of the solver's: 8 MB by default, 3.3 GB at the most |
| `pressure_iterations` | 1 | 100,000 | |
| `surface_points` of each surface | 3 | 100,000 | |
| JSON, one value inside another | | 128 | 130 KB of stack |

What lies outside is refused. [SECURITY.md](../../SECURITY.md#sizes-from-outside) says what to check when the numbers come from outside.

## NaN, infinity and zero

- **A success is not a promise of finite numbers.** Unless a function's comment has `PAVAN_ERR_COMPUTATION`, the formula's own infinity or NaN comes back
  with `PAVAN_ERR_NONE`. `pavan_compute_thrust`, `pavan_trim`, `pavan_trim_at_speed`, the panel method and the CFD do refuse a result that is not finite; the
  lattice refuses such a coefficient, but not a circulation.
- A NaN given to a function of numbers comes back as a NaN, where the answer depends on it. An infinity gives the limit where there is one: the density at +∞
  is 0.
- The constructors, such as `pavan_naca_new`, store what they are given. The solvers refuse it. `pavan_control_surface_new` alone
  refuses it itself.
- Many functions answer 0 where their formula has nothing to say: the speed of sound at 0 K, the Mach number then, a Reynolds number for a viscosity of 0, a
  layer's thickness and friction for a Reynolds number of 0, a lift-to-drag ratio without drag. A viscosity at 0 K or below is the one at 273.15 K.
- Results are the same to the bit on every target, but for the sign and payload of a NaN, which are the processor's.

## Buffers

- A buffer holds one kind of element at a time. Drop it with `pavan_buf_drop` before another use, and a list of solutions with
  `pavan_panel_solutions_drop` or `pavan_vlm_solutions_drop`.
- Never fill or drop a buffer whose `ptr` you pointed at memory of your own.
- A record that owns lists cannot be copied: `memcpy` shares them, and only one of the two may be filled or dropped.

What a call reads and what it fills are different memory, but for these, which make their result first:

| Call | What it fills may hold |
|---|---|
| `pavan_panel_solve_multi`, `pavan_vlm_solve_multi` | the angles, in the solutions that are replaced |
| `pavan_panels_from_surface` | one of the surfaces |
| `pavan_biot_savart_segment` | the point or an end of the segment |
| `pavan_compute_thrust`, `pavan_aero_body_compute_forces` | the engine; the body |
| a `_from_json` | the document, in the record that is read or in the message of its `err` |
| `pavan_error_display` | the error's own message |
| `pavan_error_set` | part of the error's own message |
| `pavan_vortex_set_add` | one of the set's own filaments, as the one to add |
| a `_to_json` | a text of its own record, such as a section's name, but never one of its lists of numbers or records |

## JSON

A `_to_json` appends to a buffer of text what serde_json writes for the Rust crate's type, byte for byte. A `_from_json` takes the document's address and
length, and a record that is initialised if it owns lists.

```cyrius
var section: PavanNacaProfile;
var text: PavanBuf;
pavan_naca2412(&section);
pavan_buf_init(&text, 0);
var e = pavan_naca_to_json(&section, &text);                      # {"max_camber":0.02,"camber_position":0.4,"max_thickness":0.12}
if (e == PAVAN_ERR_NONE) { e = pavan_naca_from_json(&section, text.ptr, text.len, 0); }
pavan_buf_drop(&text);
```

A number that is not finite is written as `null`, which is not read back. A record that was read has what its document says: a flow field's `nx` and `ny`
may not be the size of its lists, and lists that go together may not be as long as each other. Loop by each list's `len`.

## What a build says

| Warning or note | Why | What to do |
|---|---|---|
| `#must_use result of 'pavan_…' is discarded` | A number or a code was not looked at | Look at it |
| `assigning non-pointer to typed pointer` | `var cp: *f64 = flow.cp.ptr;` | `load64(flow.cp.ptr + 8 * i)` |
| `large static data (… bytes)` | Tables that the program does not use, in one with the CFD | `dce = true` under `[build]` |
| `… unreachable fns` | What the program does not call, some 0.8 MB of pavan and the stdlib | The same |

## Logging

pavan warns when it cannot allocate a section's points, a lattice, a flow field or a boundary layer's stations, of a lattice panel without area, and of a
CFD domain of another shape than its grid. Every refusal, with or without a warning, is in the code that is returned.

Build with `-D PAVAN_LOGGING`, add `sakshi` to the stdlib leaves and call `pavan_log_init()`. `PAVAN_LOG` sets the level of pavan's own events, as
`PAVAN_LOG=error` or `PAVAN_LOG=pavan=off`; it is `warn` by default. sakshi's level is the application's: a warning needs that at warn or above too.

## Threads

Without logging pavan has no state, and any number of threads may call it. With it, call `pavan_log_init` before starting them. One record or buffer belongs
to one thread at a time.

## Beside badal, pravash and goonj

[Beside the other libraries](bridges.md) has what pavan answers for a program that uses it with impetus, badal, ushma or dravya. The same quantity can have
another order or direction there:

| There | pavan |
|---|---|
| `badal_altitude_to_isa` gives density, temperature, pressure | `pavan_altitude_to_flight_conditions` gives density, pressure, temperature |
| `badal_log_wind_profile` takes z_ref before z | `pavan_log_wind_profile` takes z before z_ref |
| `badal_wind_vector`'s direction is where the wind comes from, in degrees | `pavan_wind_from_speed_direction`'s is where it blows to, in radians |
| pravash's `freestream_dynamic_pressure` takes velocity, density | `pavan_dynamic_pressure` takes density, velocity |
| goonj's speed of sound at 15 °C is 340.390 m/s | 340.294 m/s, ICAO's |

## Coming from the Rust crate

| Rust 1.1.1 | Cyrius |
|---|---|
| `atmosphere::standard_density(h)` | `pavan_standard_density(h)` |
| `NacaProfile::from_digits(2, 4, 1, 2)` | `pavan_naca_from_digits(&profile, 2, 4, 1, 2)` |
| `profile.surface_coordinates(100)` | `pavan_naca_surface_coordinates(&profile, 100, &upper, &lower)` |
| `panel::solve(&panels, alpha)?` | `pavan_panel_solve(&flow, &panels, alpha, &err)` |
| `vlm::WingGeometry::tapered(b, r, t, n, m)` | `pavan_wing_tapered(&wing, b, r, t, n, m)` |
| `vlm::generate_panels(&wing)` | `pavan_vlm_generate_panels(&panels, &wing)`; `pavan_vlm_solve` takes no others |
| `vlm::solve(&panels, &wing, alpha, v)?` | `pavan_vlm_solve(&lift, &panels, &wing, alpha, v, &err)` |
| `PropulsionType::Jet { thrust_sl, tsfc }` | `pavan_propulsion_jet(&engine, thrust_sl, tsfc)` |
| `serde_json::to_string(&profile)` | `pavan_naca_to_json(&profile, &text)`, the same bytes |
| `PavanError::InvalidGeometry(text)` | `PAVAN_ERR_INVALID_GEOMETRY`, and the text in a `PavanError` |
| `Vec<Panel>`, `panels[i]` | `PavanBuf`, `pavan_panel_at(&panels, i)` |
| `Vec<(f64, f64)>`, `points.push((x, y))` | `PavanBuf`, `pavan_buf_add_point(&points, x, y)` |
| `solution.clone()` | none: records that own lists have no copy |
| features `soorat-compat`, `logging`, `cfd` | always there; `-D PAVAN_LOGGING`; `dist/pavan-cfd.cyr` |

Results differ where 1.1.1's were not accurate: [the list, with both values](../development/conflicts.md).
