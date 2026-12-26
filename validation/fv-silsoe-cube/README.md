# Wind pressures on the 6 m cube at Silsoe (`fv-silsoe-cube`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Wind on a building, against a real building in real wind: a cube of 6 m on a field at Silsoe in England, with pressure taps
over its middle. The case checks the wind profile, the ground's roughness, and the suction over the roof and behind the
building, which a designer needs most and a steady model finds hardest.

## Reference
* P. J. Richards, R. P. Hoxey, L. J. Short (2001), Wind pressures on a 6 m cube. *Journal of Wind Engineering and Industrial
  Aerodynamics* 89, 1553–1564. Mean pressures with the wind square on to a side, over the dynamic pressure of the wind at
  the height of the cube. The values were read off Figure 7 of
  H. Gough, M.-F. King, P. Nathan, C. S. B. Grimmond, A. Robins, C. J. Noakes, Z. Luo, J. F. Barlow (2019),
  [paper](https://eprints.whiterose.ac.uk/id/eprint/144133/1/Gough-JWEIA-2019.pdf), which draws them beside later
  measurements.

Kind: experiment in full scale. Reading the figure is good to about 0.02. Other measurements of the same cube spread more:
the same figure has wind tunnels with −0.22 to −0.36 on the back, and later full-scale campaigns with −0.03 to −0.12 there.

## Set-up
* A cube of 6 m on the ground, with one side square to the wind. `api/tests/bodies/mod.rs` makes the STL file.
* The wind tunnel template with that file, 10 m/s, *Stands on the ground*, and the turbulence model set to k-ω SST. The
  domain has 5 heights of the cube before, beside and over it and 15 behind, the room COST Action 732 asks for.
* The ground is a wall with a roughness length of 10 mm. The inlet has the wind profile of that ground, 10 m/s at a height
  of 10 m, which is 9.26 m/s at the height of the cube.
* The automated mesh untouched: cells of 94 mm on the cube and 0.38 m in the wake, wall layers with wall functions. The
  coarse run has *Base size* four times as large.
* Steady, second order. Pressures are over ½ρU² with the undisturbed wind at 6 m, along the line up the middle of the front
  (0 to 1), over the roof (1 to 2) and down the back (2 to 3).

## Results
FluidCraft 0.13.0 with k-ω SST. The coarse run has 31 165 cells (0.38 m on the cube) and comes to rest after 331 iterations, 40
seconds on four cores. The Standard run has 424 436 cells (94 mm), comes to rest after 625 and takes half an hour on eight.

| Mean pressure coefficient | Measured | Coarse cells | Difference | Standard | Difference |
|---|---|---|---|---|---|
| Front | 0.705 | 0.767 | +0.062 | 0.758 | +0.053 |
| Roof | −0.797 | −0.491 | +0.306 | −0.465 | +0.332 |
| Back | −0.374 | −0.268 | +0.106 | −0.248 | +0.126 |

![Pressures, computed and measured](../../results/bodies-in-the-wind/silsoe.png)

The front comes out 7 % too high. The suction is too weak over the roof (by 42 %) and behind the building (by 34 %), and
finer cells do not mend it. In the wind the suction is strongest just behind the front edge of the roof, −1.2, and falls to
−0.36 at the back edge. Here it is about −0.5 over most of the roof, probably because the flow that lets go of the front edge
comes back to the roof too late; the case does not check that.

The turbulence model matters more over the roof than anywhere else on the building:

| Model | Cells | Front | Roof | Back |
|---|---|---|---|---|
| k-ω SST | coarse | 0.767 | −0.491 | −0.268 |
| | Standard | 0.758 | −0.465 | −0.248 |
| RNG k-ε | coarse | 0.749 | −0.648 | −0.240 |
| | Standard | 0.750 | −0.508 | −0.215 |
| Realizable k-ε | coarse | 0.768 | −0.682 | −0.225 |
| Measured | | 0.705 | −0.797 | −0.374 |

Both k-ε models bring the roof nearer to the field and the back a little further off. A part of that comes from the coarse
cells: on the Standard mesh RNG k-ε keeps only a quarter of its lead over the roof. Richards, Quinn and Parker
([2002](https://koreascience.or.kr/article/JAKO200221349897956.pub)) found with another program that RNG k-ε came nearest on
this cube.

## Tolerances
±0.1 on the front, ±0.4 over the roof and ±0.2 on the back, on both meshes. That is what the model gives, with room for a
small change, and not what a designer needs. The case is *partial* because the roof misses by 42 %. On the back the computed
−0.25 is off the field's −0.374 but inside the wind tunnels' range, −0.22 to −0.36.

## Known limitations
* Do not take the suction on a roof from this set-up for a design load: it is 42 % too weak with k-ω SST and 36 % with
  RNG k-ε.
* The means only. The peaks of the pressure in gusts, which size the cladding, need a run in time.
* One direction of the wind, square on to a side.
* The wind's turbulence at the inlet is the profile's own. The field had longer and slower gusts, which a steady run does not
  have.

## How to run
`cargo xtask validate fv-silsoe-cube` checks the shape, `--tier standard` runs the coarse mesh and `--tier full` the
Standard one.

## Sources (clean-room)
The papers above.
