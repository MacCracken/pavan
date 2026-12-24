# Pavan roadmap

What is done is in the [changelog](../../CHANGELOG.md), and what the last audit found in [its report](../audit/2026-12-23-audit.md). This page has only what is
left to do.

- **A minor release has one theme.** The numbers are an order and not a promise: whoever needs a later one first can have it first.
- **The models of today are simplified and say so**, and pavan computes them exactly: what limits a result is the model. A better one changes results, or is a
  choice beside the old one. Which, is decided when it is taken up, and the changelog gives both values.
- **Within 2.x** no public name, argument or JSON document stops working. A record that gets a new field still reads the old documents, and with the field at 0
  it is what it was.
- **Every item keeps the one error limit**, K = 16 ([ADR 002](../adr/002-accuracy-and-the-error-limit.md)), and starts with its source and its exact values.

| Release | Theme |
|---|---|
| [2.2.x](#22x--the-aircraft-in-flight) | the aircraft in flight: stall, pitching moment, trim, downwash |
| [2.3.x](#23x--airfoils) | airfoils: the panel method |
| [2.4.x](#24x--wings) | wings: the lattice, the lift slope, compressibility |
| [2.5.x](#25x--engines-and-propellers) | engines and propellers |
| [2.6.x](#26x--boundary-layers-and-heat) | boundary layers and heat |
| [2.7.x](#27x--the-cfd) | the CFD |
| [2.8.x](#28x--the-upper-air-and-sound) | the upper air, and sound |
| [2.x.x](#2xx--with-any-release) | with any release: upkeep |

## 2.2.x — The aircraft in flight

What kiran and joshua fly with. Stall comes first: the surfaces of a rigid body take theirs from the same relations.

| Today | Better |
|---|---|
| The whole aircraft does not stall: C_L = C_Lα sin α at every angle | A greatest C_L, and Viterna and Corrigan's relations after it (NTRS 19830010962) |
| A rigid body's surfaces do not stall: the lift goes as sin α cos α | The same relations for a `PavanSurface` |
| No surface of a rigid body knows of another's wake: a tailplane has the wind and not the wing's downwash | A downwash from the wing's lift |
| The whole aircraft has no pitching moment | C_m0 + C_mα α, with pitch damping and the elevator |
| `pavan_trim` measures α from the zero-lift line and leaves out the elevator's lift | C_L0 and C_Lδe |

## 2.3.x — Airfoils

The first is written and measured, and not tested yet. The linear vorticity is a new method with a Kutta condition of its own: if it comes first, the two items
about last sides are measured again before they are built.

| Today | Better |
|---|---|
| Last sides of unlike length: the Kutta condition compares speeds at unlike distances from the edge. With 80 points above and 40 below, NACA 0012 has a C_l of 0.0074 at 0°. On 4,800 outlines of NACA sections at four angles, unlike or not, the error of C_l has a root mean square of 0.049 (2.0.0: 0.119), and that of C_m 0.014 | The longer last side divided inside the solve, in steps down to the length of the shorter: 0.017 and 0.007 |
| A thick base, 3 % of the way round the body or more, between last sides of unlike length is taken off the thickness: C_l is 0.125 off with a base of 5 % of the chord and 0.49 with 20 % | A base of panels, with the longer side divided: 0.083 and 0.215 |
| A side that the caller draws across the trailing edge takes the Kutta condition: NACA 0012 has a C_l of −0.22 at 0° | Leave it out in `pavan_panels_from_surface`, by a rule that tells it from a real last side |
| Panels of constant strength, of first order: with 200 panels C_l of NACA 0012 at 5° is 0.4 % off, and with 40 panels the pressures of a section 1 % thick are no use. At some points the error is larger than 2.0.0's ([the list](conflicts.md)) | A vorticity that is linear along each side, with the Kutta condition γ(first) + γ(last) = 0: NACA 0012's lift to 0.01 % with 200 sides |
| The panel method knows no compressibility | Kármán-Tsien's correction of the pressures |
| NACA sections of four digits | Those of five, and the import of custom coordinates, once somebody asks for them |

## 2.4.x — Wings

| Today | Better |
|---|---|
| Flat lattice panels, evenly spaced along the chord; strips of one width. Ten a side, with one or two panels a chord, have the span efficiency 1.5 % high at 45° of sweep and an aspect ratio of 10, 5 % at 20, and 14 % at 75° of dihedral and one of 6 | Cosine spacing along the span and the chord, and camber in the lattice |
| The lattice's C_m is the lift's alone: the induced drag's part, nothing for a flat wing, was 1 to 4 % with 5 to 30° of dihedral | The moment of the whole force on the bound vortices |
| The lattice knows no compressibility | Prandtl-Glauert's transformation |
| Finite-wing lift slope (Helmbold): unswept, incompressible | Diederich's or Polhamus's, with sweep and Mach number |

## 2.5.x — Engines and propellers

| Today | Better |
|---|---|
| Static thrust: ηP/V's limit at 2500 rpm or the momentum theory's ideal, whichever is less; the ideal is an upper bound (fixed-pitch propellers reach ≈ 0.63 of it) | A figure of merit, a new field of the propeller, and its speed of rotation |
| Propeller efficiency η_max(1 − e^(−5J)) | A propeller's measured C_T(J) and C_P(J), or blade elements |
| Every piston engine is naturally aspirated (Gagg-Farrar) | A critical altitude for charged engines |
| Jet thrust σ^0.7, whatever the Mach number; a fixed TSFC; efficiency 1 | A lapse with Mach number, θ₀ and δ₀ (Mattingly's), and TSFC with √θ |

## 2.6.x — Boundary layers and heat

The layer on the panels' pressures comes last: it needs the laws and the transition before it.

| Today | Better |
|---|---|
| Turbulent layers: 0.37 x/Re^(1/5), 0.027/Re^(1/7), a transition at Re = 500,000 | Prandtl-Schlichting or Kármán-Schoenherr; a transition by pressure gradient (Michel's) |
| Turbulent thickness 0.37 x/Re^(1/5) beside the friction 0.027/Re^(1/7): two different fits | The friction's own partner, 0.16 x/Re^(1/7) (White): 8.5 % less at Re = 5e5, 4.8 % less at 1e6, 8.6 % more at 1e7, 23.9 % more at 1e8 |
| Heating: a smooth flat plate from a sharp edge, laminar or turbulent; `pavan_skin_friction_to_heat_flux` by Reynolds' analogy without the Prandtl number | Fay-Riddell at a stagnation point; Pr^(−2/3) in that analogy; a stretch of transition |
| Hot air: c_p is 7/2 R at every temperature, 5 % low at 600 K and 14 % at 1000 K, and the Prandtl number with it | c_p(T) by NACA Report 1135, eq. 178 |
| The panel method and the lattice have no viscosity | A boundary layer on the panels' C_p |

## 2.7.x — The CFD

| Today | Better |
|---|---|
| Laminar, so what comes out at a Reynolds number of flight is bounded and not accurate (C_l 0.50 and C_d 0.011 at 20 m/s and 5°); from about 10° there the flow separates and swings | A turbulence model with a wall function, or a boundary layer on the panels' C_p (2.6.x). Until then the panels and the lattice give design numbers |
| 80 of the solver's cells to the chord with the default grid. C_l at Re 1000 and 5° is 1.3 % less than with twice as many, and 8.5 % more than with half as many | Cells that are finer along the surface than away from it, fitted to the section |
| The stream crosses two of the solver's cells in one of its steps. A settled flow does not depend on that, but one that sheds vortices does: the mean C_l at Re 1000 and 10° is 0.409, and 0.402 with half that step; at Re 5000 and 5° it is 0.186, and 0.173 | A step chosen by the flow's own rate of change, or a scheme of the third order in time |
| Only the right edge lets the air out. A steep stream's wake leaves through an edge that sets its speed, 40 chords away, and a step takes up to 1.8 times as long | Edges that let the air out wherever it leaves |

## 2.8.x — The upper air, and sound

| Today | Better |
|---|---|
| Above 84.852 km: isothermal, and still air of one composition | US76's upper atmosphere to 1000 km |
| Aeroacoustic power: Lighthill's scaling, a level relative to 1e-12 W; shock noise by a ramp | A spectrum for the source |

## 2.x.x — With any release

- **The fuzz harness on aarch64 and Windows** in the gate too, and its number compared. It runs on x86-64 only.
- **`rust-old/` removed**, once nobody needs it. That is the maintainer's to decide.
