# Drag of a disc, a cone, half balls and cubes (`fv-simple-bodies`)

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
* Each body is 1 m across. The disc is 50 mm thick, the cone has an angle of 60° and points into the wind, and the cubes have
  sides of 1 m. `api/tests/bodies/mod.rs` makes the STL files.
* The wind tunnel template with that file at 30 m/s (a Reynolds number of 2.1 million on 1 m) and the turbulence model set
  to k-ω SST. The cubes have *Stands on the ground* on.
* The domain has 5 lengths of the body before, beside and over it, and 6 behind. The template gives 2 before, beside and
  over, where these bodies fill 3 to 7 % of the tunnel's section.
* The automated mesh untouched: cells of 16 mm on the body and 62 mm in the wake, wall layers with wall functions.
* Steady, second order. The coefficient is the mean over the last quarter of the iterations, on the frontal area.

## Results
TABLE

## Tolerances
TOL

## Known limitations
LIMITS

## How to run
`cargo xtask validate fv-simple-bodies` checks the shapes, `--tier standard` runs the disc and `--tier full` the other five.

## Sources (clean-room)
The notes above.
