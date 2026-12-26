# Drag of a disc, half balls and cubes (`fv-simple-bodies`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Every handbook has the drag of a few simple shapes, and a new user often tries one of them first. This case runs them in the
[wind tunnel template](../../docs/tutorials/01-car-drag-per-part.md) with the automated mesh at the sizes it picks by itself.
It also shows what the size of the tunnel does to the answer.

## Reference
* S. F. Hoerner (1965), *Fluid-Dynamic Drag*, chapter 3, the figure with the drag of simple shapes. It is reprinted with its
  numbers in the notes of MIT's course 16.01
  ([Fluids, lecture 10](https://ocw.mit.edu/courses/16-01-unified-engineering-i-ii-iii-iv-fall-2005-spring-2006/82ead7bc6972d5853b81a6686156f474_f10drag_sp.pdf)),
  from which they were read.

Kind: experiment, a collection from several wind tunnels at Reynolds numbers between 10⁴ and 10⁶. Hoerner gives no
uncertainty; other collections differ from his by up to 5 % for the same shape. The two cubes were measured standing on the
tunnel's floor.

## Set-up
* Each body is 1 m across. The disc is 50 mm thick, half a ball has its round or its flat side to the wind, and the cubes have
  sides of 1 m. `api/tests/bodies/mod.rs` makes the STL files.
* The wind tunnel template with that file at 30 m/s (a Reynolds number of 2.1 million on 1 m) and the turbulence model set
  to k-ω SST. The cubes have *Stands on the ground* on.
* The domain has 5 lengths of the body before, beside and over it, and 6 behind. The template gives 2 before, beside and
  over, where these bodies fill 3 to 7 % of the tunnel's section.
* The automated mesh untouched: cells of 16 mm on the body and 62 mm in the wake, wall layers with wall functions.
* Steady, second order. The coefficient is the mean over the last quarter of the iterations, on the frontal area.

## Results
FluidCraft 0.13.0, 2000 iterations on the graphics card of a Windows computer (disc and cube) or on a processor until the drag
stood still (the others, 400 to 600 iterations).

| Body | Cells | Drag, 5 lengths of room | Measured | Difference | Drag, 2 lengths of room |
|---|---|---|---|---|---|
| Disc | 249 748 | 1.198 | 1.17 | +2.4 % | 1.341 |
| Half a ball, flat side to the wind | 207 410 | 1.204 | 1.17 | +2.9 % | 1.347 |
| Half a ball, round side to the wind | 207 158 | 0.324 | 0.42 | −23 % | 0.338 |
| Cube on the floor | 324 980 | 1.126 | 1.05 | +7.3 % | 1.443 |
| Cube on edge on the floor | 174 804 | 0.839 | 0.80 | +4.9 % | 0.939 |

![Drag, computed and measured](../../results/bodies-in-the-wind/simple_bodies.png)

Where a sharp edge decides where the flow leaves the body, the drag is 2 to 7 % too high, and a part of that is still the tunnel's
(below). Half a ball with its round side first is 23 % under the measurement, and this case does not say why. In the run the layer of
air along the wall is turbulent from the nose on, at a Reynolds number above those of the measurements.

With the room the template gives by itself, the body stops up 3 to 7 % of the tunnel. The air has to go faster past it, and the
drag of the bodies with sharp edges is 12 to 28 % higher than with 5 lengths of room (half a ball with its round side first: 4 %). A wind tunnel has the same trouble, and Maskell's correction for blunt
bodies, C_D / (1 + 2.5 C_D S/A) with the area S of the body and A of the tunnel
([AGARD-AG-336, chapter 6](https://www.sto.nato.int/publications/AGARD/AGARD-AG-336/08chap06.pdf)), takes most of it away: the disc
goes from 1.341 to 1.213 with 2 lengths and from 1.198 to 1.176 with 5, the cube from 1.443 to 1.163 and from 1.126 to 1.080.

The code this case went in with gives the same within 0.6 % (26 December 2026, 5 lengths of room): 1.130 for the cube, 0.835 for the
cube on edge, 1.202 and 0.326 for half a ball with its flat and its round side to the wind.

The program says so when a body fills more than 3 % of the tunnel. For blunt bodies that is late: the disc fills 3.1 % of it with 2
lengths of room, and has 15 % too much drag. Aim for 1 % or less.

## Tolerances
In `api/tests/bodies_in_the_wind.rs`: the drag of the disc and the cubes within 0.1 of the measured, half a ball within 0.1 with its
round side and 0.2 with its flat side to the wind. They hold with 5 lengths of room. With 2 lengths the disc and the cubes miss them.

## Known limitations
* Steady runs. The wakes of these bodies swing in the wind, and a steady run has one wake that stands still.
* The tunnel's floor has no friction, as the template makes it. The two cubes were measured on a floor with a thin boundary layer.
* Hoerner's values come from several tunnels, at Reynolds numbers of 10⁴ to 10⁶. This case has 2.1 million.
* A cone of 60° with its point to the wind was to be the sixth body. With 5 lengths of room its flow is lost after some forty
  iterations, and the lower *Momentum under-relaxation* that the program then asks for does not help. The wall layers have no room at
  the cone's sharp edge and are squeezed to a small part of their height. Without wall layers it runs, with a drag of 0.61 where 0.50
  was measured, and with 2 lengths of room it runs too, to a drag of 0.64. The test is there (`a_cone_with_its_point_to_the_wind`) and goes into
  the case when the layers at the edge are corrected.
* The flat side of half a ball and the roof of the cube on edge get cells of 33 mm where 16 mm is asked for
  ([known limits](../../docs/known-limits.md)).

## How to run
`cargo xtask validate fv-simple-bodies` checks the shapes, `--tier standard` runs the disc and `--tier full` the other four.

## Sources (clean-room)
The notes above.
