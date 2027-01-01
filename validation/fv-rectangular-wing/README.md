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
The code of the version after 0.14.0, run on 26 December 2026, on four cores, six minutes a run.

| Angle | Lift | Measured | Difference | Drag | Measured | Difference |
|---|---|---|---|---|---|---|
| 4.11° | 0.342 | 0.310 | +10 % | 0.0196 | 0.0150 | +31 % |
| 8.28° | 0.661 | 0.610 | +8.4 % | 0.0361 | 0.0319 | +13 % |
| 12.36° | 0.954 | 0.912 | +4.6 % | 0.0682 | 0.0606 | +13 % |

![Lift and drag, computed and measured](../../results/bodies-in-the-wind/wing.png)

The same wing with other cells, and at no angle, where it should have no lift:

| Angle | Cells along the wing | Cells | Lift | Difference | Drag | Difference |
|---|---|---|---|---|---|---|
| 0° | 37.5 mm (Standard) | 354 434 | 0.025 | +0.025 | 0.0134 | |
| 0° | 18.8 mm | 1 012 068 | −0.001 | −0.001 | 0.0104 | |
| 4.11° | 37.5 mm, and 9.4 mm along the tail | 507 769 | 0.337 | +8.7 % | 0.0184 | +22 % |
| 4.11° | 18.8 mm | 1 000 047 | 0.312 | +0.7 % | 0.0149 | −0.5 % |
| 8.28° | 75 mm (Draft) | 154 908 | 0.666 | +9.2 % | 0.0489 | +53 % |
| 8.28° | 18.8 mm | 1 037 743 | 0.634 | +3.9 % | 0.0336 | +5.3 % |

**With cells half the size the wing is close to the measurement.** The level *Final* has such cells. The lift is then +0.7 % off
at 4.11° and +3.9 % at 8.28°, and the drag −0.5 % and +5.3 %, on 1.0 million cells. What follows is about the Standard mesh.

**The lift is too high**, most at the small angles. Against the lifting line with Ladson's section it is 7 % over at 4.11°, 3 %
over at 8.28° and right on it at 12.36°. A part of the error is the mesh. The wing is the same above and below, and its mesh is
not, behind the middle of the chord. So at no angle it gets a lift of 0.025, where it should have none. With cells half the size
it gets −0.001, and the lift at 4.11° and 8.28° is 0.030 and 0.027 lower.

**The drag is too high**, by 31 % at 4.11° and less at the larger angles, where the downwash of the tips makes most of it. At
8.28° the downwash takes 0.0244 of the computed drag and 0.0208 of the measured one, and 0.0117 and 0.0111 are left for the
section. What is wrong with the section's part shows at no angle, against a 2D run of the section on the mesh of `mesh.airfoil` at
the same Reynolds number. The middle of the wing has a drag of 0.0130 there and the section 0.0093. The difference is made of:

* 0.0015 at the tail. The last faces of the wall are 28 to 37 mm long there, up to 4 % of the chord, and have a suction (pressure
  coefficients of −0.16 above and −0.25 below) where the air should press on the wall (+0.15). Cells of 9.4 mm along the tail put
  that right. In the table they come from a *Refinement zone*, a cylinder along the tail with a radius of 15 mm. The mesh has such
  cells at the nose by itself, but not at the tail.
* 0.0014 of friction, about 15 % more than the section has along most of the chord, with the first cells at y⁺ 17 to 23.
* 0.0008 of pressure on the rest of the wing.

With cells half the size the friction is 0.0006 over the section's and the drag from the pressure 0.0011 under it. The middle of
the wing then has 0.0088, and the whole wing 0.0104 instead of 0.0134.

**Near 12° the flow is about to let go at the tail**, and small things move the answer. At 12.36° it stays on. Another mesh with
the same settings and 72 cells more gave a lift of 0.942 and a drag of 0.0650 there. At 12.2° it leaves the last two fifths of the
upper side, and the lift is 0.864 and the drag 0.0731, where the measured wing had 0.900 and 0.0594. That wing kept its lift up to
20°.

## Tolerances
In `api/tests/bodies_in_the_wind.rs`, against the measured wing. At 4.11° the lift within 0.05 and the drag within 0.008, at 8.28°
within 0.08 and 0.008, and at 12.36° within 0.08 and 0.015. The last one is wide enough for the flow to let go at the tail, as it
does at 12.2°. The limits catch a mesh that loses the flow or the tips. They do not say that the drag of a wing is right.

## Known limitations
* One wing, one Reynolds number and one turbulence model, with the boundary layer turbulent from the nose on. The wing of 1931 was
  polished, and the report does not say where the air along it turned turbulent.
* The computed flow is close to letting go at the tail from about 12° on, and the measured wing kept its lift up to 20°. Do not
  take the angle at which a wing stalls from this mesh.
* The pressures along the span have not been compared, nor the vortices behind the tips.
* The wind tunnel of the measurement was corrected for its own size by the report. The computed wing has 2 spans of room on every
  side and is not corrected.

## How to run
`cargo xtask validate fv-rectangular-wing` checks the shape, `--tier standard` runs 8.28° and `--tier full` 4.11° and 12.36°, five
to ten minutes each on four cores.

## Sources (clean-room)
The reports above.
