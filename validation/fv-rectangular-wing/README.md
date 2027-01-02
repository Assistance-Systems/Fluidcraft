# Lift and drag of a rectangular wing with a span of 6 chords (`fv-rectangular-wing`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
A whole wing in the [wind tunnel template](../../docs/tutorials/01-car-drag-per-part.md), with the automated mesh at the sizes it
picks by itself. A wing is long and thin, so its cells have to go by its thickness and not by its span. Its lift falls off towards
the tips, and the two vortices behind them make most of its drag. The case checks that somebody who puts a wing in the tunnel gets
its lift and its drag.

## Reference
* E. N. Jacobs (1931), Tests of Six Symmetrical Airfoils in the Variable Density Wind Tunnel, [NACA TN
  385](https://ntrs.nasa.gov/citations/19930081229), Table IV: a rectangular wing of 5 by 30 inches with the section NACA 0012, at
  a Reynolds number of 3.23 million. The table gives the angle and the drag of the section alone. The report says what to add for
  the downwash of the tips when the span is 6 chords: 3.58° times the lift coefficient to the angle, and 0.0559 times its square
  to the drag. `reference_wing.csv` has the table with that added.

Kind: experiment, in a wind tunnel under pressure. The report says that the largest lift may be up to 5 % off. It does not say
where the air along the polished wing turned turbulent.

A second yardstick is Prandtl's lifting line for this wing, with the section as Ladson measured it in 1988
([fv-naca0012-lift](../fv-naca0012-lift/README.md)): a lift of 0.319, 0.643 and 0.959 at 4.11°, 8.28° and 12.36°, and a drag of
0.0139, 0.0318 and 0.0623. That is 3 to 5 % more lift than the wing of 1931 had, with the same drag within 7 %.

## Set-up
* The wing has a chord of 1 m, a span of 6 m, the section NACA 0012 with its tail closed, and square tips.
  `api/tests/bodies/mod.rs` makes the STL file, with the nose turned up by the angle. The wind stays along the tunnel.
* The wind tunnel template with that file at 47.2 m/s, a Reynolds number of 3.23 million on the chord, and the turbulence model
  set to k-ω SST. All else is as the template makes it: 2 spans of room before, beside, over and under the wing, 6 behind it, and
  1 % turbulence.
* The automated mesh untouched: *Base size* 1.2 m, cells of 37.5 mm on the wing and down to 9.4 mm where it curves, 0.3 m in the
  wake, and 12 wall layers, 16.9 mm in all, with wall functions (median y⁺ 18).
* Steady, second order. A run ends when the drag has moved no more than 0.0005 and the lift no more than 0.004 over 100
  iterations. The values are the mean over the last quarter of the iterations, on the wing's area of 6 m².

## Results
The code of the version after 0.14.0, run on 1 January 2027 on GitHub's machines, three to five minutes a run on four cores.

| Angle | Cells | Iterations | Lift | Measured | Difference | Drag | Measured | Difference |
|---|---|---|---|---|---|---|---|---|
| 4.11° | 357 218 | 150 | 0.309 | 0.310 | −0.2 % | 0.0201 | 0.0150 | +34 % |
| 8.28° | 363 756 | 175 | 0.610 | 0.610 | −0.1 % | 0.0366 | 0.0319 | +15 % |
| 12.36° | 363 408 | 232 | 0.898 | 0.912 | −1.6 % | 0.0647 | 0.0606 | +6.8 % |

![Lift and drag, computed and measured](../../results/bodies-in-the-wind/wing.png)

The same wing with other cells, and at no angle, where it should have no lift:

| Angle | Cells along the wing | Cells | Lift | Difference | Drag | Difference |
|---|---|---|---|---|---|---|
| 0° | 37.5 mm (Standard) | 354 434 | 0.001 | | 0.0143 | |
| 8.28° | 75 mm (Draft) | 154 908 | 0.558 | −8.5 % | 0.0557 | +75 % |

**The lift is right**, within 2 % at all three angles. Version 0.14.0 and the code of 26 December had 5 to 10 % too much. Against
the lifting line with Ladson's section it is 3 to 6 % under.

**The drag is too high by the same 0.004 to 0.005 at all three angles**, 34 % at 4.11° and 7 % at 12.36°, where the downwash of the
tips makes most of it. The excess is there at no angle already: 0.0143, where the same section has 0.0086 on [a mesh made for
it](../fv-naca0012-lift/README.md). Most of it is pressure, which makes 0.0057 of the 0.0143 and 0.0018 of the 0.0086. The nose has a
radius of 16 mm and cells of 9.4 mm, so the suction on it, which should draw the wing forward, comes out too weak. The rest is
friction, 0.0086 against 0.0069.

## Tolerances
In `api/tests/bodies_in_the_wind.rs`, against the measured wing. At 4.11° the lift within 0.05 and the drag within 0.008, at 8.28°
within 0.08 and 0.008, and at 12.36° within 0.08 and 0.015. The last one is wide enough for the flow to let go at the tail, as it
did at 12.2° with the code of 26 December. The limits catch a mesh that loses the flow or the tips. They do not say that the drag of a
wing is right.

## Known limitations
* One wing, one Reynolds number and one turbulence model, with the boundary layer turbulent from the nose on. The wing of 1931 was
  polished, and the report does not say where the air along it turned turbulent.
* The computed flow is close to letting go at the tail from about 12° on: with the code of 26 December it left the last two fifths of
  the chord at 12.2° and stayed on at 12.36°. The measured wing kept its lift up to 20°. Do not take the angle at which a wing
  stalls from this mesh.
* The pressures along the span have not been compared, nor the vortices behind the tips.
* The wind tunnel of the measurement was corrected for its own size by the report. The computed wing has 2 spans of room on every
  side and is not corrected.

## How to run
`cargo xtask validate fv-rectangular-wing` checks the shape, `--tier standard` runs 8.28° and `--tier full` 4.11° and 12.36°, five
to ten minutes each on four cores.

## Sources (clean-room)
The reports above.
