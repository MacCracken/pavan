# Getting started

## A number

A function of numbers returns its number. Units are SI and angles radians.

```cyrius
include "lib/pavan.cyr"

alloc_init();
var t: f64 = pavan_standard_temperature(3000.0);                  # 268.65 K
var mach: f64 = pavan_mach_number(80.0, t);                       # 0.243
```

Altitudes are geopotential; `pavan_geopotential_altitude` converts a geometric one.

## A function that can refuse

It returns a code, writes its result through a pointer, and leaves the result as it was when it refuses. The last argument says why, or is 0. (A record
without values, as `err` here, is a local: this is the inside of a function.)

```cyrius
var err: PavanError;
pavan_error_init(&err, 0);
var m: f64 = 0.0;
if (pavan_mach_from_area_ratio(&m, 0.5, 1.4, 1, &err) != PAVAN_ERR_NONE) {
    println(pavan_error_name(err.code));                          # InvalidGeometry
}
pavan_error_drop(&err);
```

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
pavan_naca_surface_coordinates(&profile, 100, &upper, &lower);
pavan_panels_from_surface(&panels, &upper, &lower);
pavan_panel_solve(&flow, &panels, 0.0, 0);                        # flow.cl is 0.254, flow.cm −0.054
pavan_panel_solution_drop(&flow);
```

The second argument of `pavan_buf_init` is the allocator, 0 for the freelist. Wings go the same way through `pavan_wing_tapered`,
`pavan_vlm_generate_panels` and `pavan_vlm_solve`.

## CFD

It is a bundle of its own, so the program names pravash too:

```toml
[deps.pravash]
git = "https://github.com/MacCracken/pravash.git"
tag = "2.0.1"
modules = ["dist/pravash.cyr"]

[deps.pavan]
git = "https://github.com/MacCracken/pavan.git"
tag = "2.0.0"
modules = ["dist/pavan.cyr", "dist/pavan-cfd.cyr"]
```

```cyrius
include "lib/thread.cyr"
include "lib/pravash.cyr"
include "lib/pavan.cyr"
include "lib/pavan-cfd.cyr"
```

[airfoil_cfd.cyr](../examples/airfoil_cfd.cyr) is a whole program.

## Logging

pavan warns of a refused allocation, a degenerate panel and a CFD domain of another shape than its grid. Build with `-D PAVAN_LOGGING`, add `sakshi`
to the stdlib leaves and call `pavan_log_init()`. `PAVAN_LOG` sets the level, as `PAVAN_LOG=debug` or `PAVAN_LOG=pavan=off`; it is `warn` by default.

## Threads

Without logging pavan has no state, and any number of threads may call it. One record or buffer belongs to one thread at a time. The CFD uses pravash,
whose rules apply.

## Coming from the Rust crate

| Rust 1.1.1 | Cyrius |
|---|---|
| `atmosphere::standard_density(h)` | `pavan_standard_density(h)` |
| `NacaProfile::from_digits(2, 4, 1, 2)` | `pavan_naca_from_digits(&profile, 2, 4, 1, 2)` |
| `profile.surface_coordinates(100)` | `pavan_naca_surface_coordinates(&profile, 100, &upper, &lower)` |
| `panel::solve(&panels, alpha)?` | `pavan_panel_solve(&flow, &panels, alpha, &err)` |
| `vlm::WingGeometry::tapered(b, r, t, n, m)` | `pavan_wing_tapered(&wing, b, r, t, n, m)` |
| `vlm::solve(&panels, &wing, alpha, v)?` | `pavan_vlm_solve(&lift, &panels, &wing, alpha, v, &err)` |
| `PropulsionType::Jet { thrust_sl, tsfc }` | `pavan_propulsion_jet(&engine, thrust_sl, tsfc)` |
| `serde_json::to_string(&profile)` | `pavan_naca_to_json(&profile, &text)`, the same bytes |
| `PavanError::InvalidGeometry(text)` | `PAVAN_ERR_INVALID_GEOMETRY`, and the text in a `PavanError` |
| `Vec<Panel>`, `panels[i]` | `PavanBuf`, `pavan_panel_at(&panels, i)` |
| features `soorat-compat`, `logging`, `cfd` | always there; `-D PAVAN_LOGGING`; `dist/pavan-cfd.cyr` |

Results differ where 1.1.1's were not accurate: [the list, with both values](../development/conflicts.md).
