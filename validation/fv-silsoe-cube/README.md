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
seconds on four cores. The Standard run has @@CELLS cells (94 mm) and takes @@TIME there.

| Mean pressure coefficient | Measured | Coarse cells | Difference | Standard | Difference |
|---|---|---|---|---|---|
| Front | 0.705 | 0.767 | +0.062 | @@F | @@DF |
| Roof | −0.797 | −0.491 | +0.306 | @@R | @@DR |
| Back | −0.374 | −0.268 | +0.106 | @@B | @@DB |

![Pressures, computed and measured](../../results/bodies-in-the-wind/silsoe.png)

@@SAY

The turbulence model matters more over the roof than anywhere else on the building. The same coarse mesh with two others:

| Model | Front | Roof | Back |
|---|---|---|---|
| k-ω SST | 0.767 | −0.491 | −0.268 |
| RNG k-ε | 0.749 | −0.648 | −0.240 |
| Realizable k-ε | 0.768 | −0.682 | −0.225 |
| Measured | 0.705 | −0.797 | −0.374 |

Both k-ε models bring the roof nearer to the field and the back a little further off. Richards, Quinn and Parker
([2002](https://koreascience.or.kr/article/JAKO200221349897956.pub)) found with another program that RNG k-ε came nearest on
this cube.

## Tolerances
TOL

## Known limitations
LIMITS

## How to run
`cargo xtask validate fv-silsoe-cube` checks the shape, `--tier standard` runs the coarse mesh and `--tier full` the
Standard one.

## Sources (clean-room)
The papers above.
