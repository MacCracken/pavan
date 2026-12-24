# 004 — Bridges: plain numbers in the core, a bundle where another library's types are needed

## Status: Accepted

2026-12-23. The maintainer chose the four bridges of 2.1.0.

## Context

1.1.0 had a module of plain-number conversions, `src/bridge.cyr`, for badal, pravash, goonj and ushma. Four things that a program does with pavan beside
another library of AGNOS were still left to the program:

- **impetus** moves rigid bodies. Nothing puts the air's forces on them, though impetus is one of the consumers that pavan is written for.
- **badal** knows the air as it is. The functions of pavan that take an altitude know only the standard atmosphere.
- **ushma** heats a wall by a coefficient and a temperature. pavan had neither: its heat flux wants both from the caller.
- **dravya** bends a beam by a moment. The lattice knows the lift along the span, and nothing summed it.

The siblings have settled how such bridges are built (falak's ADR 012, brahmanda's 008, vanaspati's 004) and who owns one (dravya's 004).

## Decision

- **Plain numbers first.** What a bridge can say in numbers is a function of the core, and needs no other library. Its comment says what the other side's
  number means where that is easily mistaken, and [the guide](../guides/bridges.md) has the recipe.
- **A bundle where the other's types are needed.** The library that needs them owns the bridge, and what others build on never names them back. Only impetus
  asks for that: `src/physics.cyr`, `dist/pavan-physics.cyr`, the feature `physics`, on impetus 2.0.0's 3D bundle, optional and at a tag.
- **A bridge answers what neither library answers alone.** It calls public names only of the other library, and keeps no memory when it returns.
- **One error limit** ([ADR 002](002-accuracy-and-the-error-limit.md)) holds for them as for the core, from the numbers in the other's record to the answer.
- **The core's results do not change**: what 2.0.1 computes, 2.1.0 does to the bit.

| Bridge | Where | What |
|---|---|---|
| impetus | `dist/pavan-physics.cyr` | The air's force and torque on a rigid body, by surfaces, and a step of the world with them |
| badal | core | `pavan_density_altitude`; an aircraft's forces and its trim in air of a given density |
| ushma | core | The recovery temperature, the heat transfer coefficient along a plate, and air's conductivity and Prandtl number |
| dravya | core | The shear force and the bending moment at a station of the span |

### The physics bridge

A body has one or more **surfaces**: a `PavanAeroBody`, the direction its upper side faces, and the point where its force acts, both in the body's axes. An
aircraft is a wing, a tailplane and a fin; a ball is one surface that faces nowhere, and has drag only.

- The air meets a surface with the wind less the velocity of its point, v + ω × r. So a tail behind the centre of mass turns the nose into the wind, and a
  body that spins is damped, without a coefficient for either.
- With û the direction of that stream and n the way the surface faces, sin α = û · n. The drag is along û. The lift is q S C_Lα (û · n)(n − (û · n) û), of the
  size q S C_Lα sin α cos α. Nothing asks which way is forward, and a stream from the side or behind needs no case of its own.
- That is cos α times the lift of `pavan_aero_body_compute_forces`: 1.5 % less at 10°, and none broadside, where the core's law is at its greatest and its
  direction turns over from one side to the other. A body that tumbles goes through there. The induced drag is that of this lift.
- The force is worked out where the step begins, and impetus holds it through the step, as it does every force. The step is of the first order, as impetus's
  own is.
- The density is one number for the whole world, or the standard atmosphere's at the body's height.
- **The force is worked out exactly**, all of it that is sums and products, in whole numbers of as many digits as it takes; only the roots, π and the quotients
  are rounded, to some 100 bits. In a turned or a spinning body terms cancel that no fixed number of digits holds: with 100 bits throughout, 37 of 18,900 values
  were past the error limit, all for components many powers of 10 apart. The answer to that is a better sum and not a wider limit.
- impetus wakes a sleeping body with any force. So a body that is as good as at rest in still air, all of its surfaces slower than 1 cm/s, is given none.
- All the forces of a step are found before impetus is given the first. What can be refused, memory too, is refused before that, and nothing has changed.

## Consequences

- A program that uses no bridge changes only its tag, and vendors nothing new. `lib/` here grows by impetus's bundle.
- `cyrius distlib --all` ends with status 1, as it did for the CFD: it compiles each bundle alone, and a bridge's needs the core's.
- A partner's new release reaches pavan when its tag is moved here.
- A surface has the model of `PavanAeroBody`: it does not stall, and one surface knows nothing of another's wake.
- Exact arithmetic takes time and memory: some 80 µs a step for an aircraft of three surfaces in flight, where 100 bits throughout took 21 µs.

## Alternatives considered

- **100 bits with a bound on their error, and the exact way only where that is not enough.** It gives the same answers in some 35 µs a step. It was written and
  measured, and left out: 180 more lines, and a second way to the same number, for a time that is small beside a frame's 16 ms.
- **An allowance in the accuracy gate** for the terms that cancel. That is a wider limit by another name.
- **Bundles for badal, ushma and dravya too.** Everything they exchange with pavan is a number. A bundle would tie each release to a tag of theirs for the
  sake of one line in a program.
- **A bridge owned by impetus.** It would then name what is built on it.
- **Coefficients of moment and of damping for a whole aircraft**, instead of surfaces. They are right for the one aircraft whose tables one has, and at small
  angles. Surfaces need nothing but their places, and hold for a tumbling body as far as their own model does.
