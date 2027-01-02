# Wind pressures on the 6 m cube at Silsoe (`fv-silsoe-cube`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Wind on a building, against a real building in real wind: a cube of 6 m on a field at Silsoe in England, with pressure taps over
its middle. The case checks the wind profile, the ground's roughness, and the suction over the roof and behind the building, which
a designer needs most and a steady model finds hardest.

## Reference
* P. J. Richards, R. P. Hoxey, L. J. Short (2001), Wind pressures on a 6 m cube. *Journal of Wind Engineering and Industrial
  Aerodynamics* 89, 1553–1564. Mean pressures with the wind square on to a side, over the dynamic pressure of the wind at the
  height of the cube. The values were read off Figure 7 of H. Gough, M.-F. King, P. Nathan, C. S. B. Grimmond, A. Robins, C. J.
  Noakes, Z. Luo, J. F. Barlow (2019), [paper](https://eprints.whiterose.ac.uk/id/eprint/144133/1/Gough-JWEIA-2019.pdf), which
  draws them beside later measurements.

Kind: experiment in full scale. Reading the figure is good to about 0.02. Other measurements of the same cube spread more: the
same figure has wind tunnels with −0.22 to −0.36 on the back, and later full-scale campaigns with −0.03 to −0.12 there.

## Set-up
* A cube of 6 m on the ground, with one side square to the wind. `api/tests/bodies/mod.rs` makes the STL file.
* The wind tunnel template with that file, 10 m/s, *Stands on the ground*, and the turbulence model set to k-ω SST. The domain has
  5 heights of the cube before, beside and over it and 15 behind, the room COST Action 732 asks for.
* The ground is a wall with a roughness length of 10 mm. The inlet has the wind profile of that ground, 10 m/s at a height of
  10 m, which is 9.26 m/s at the height of the cube.
* The automated mesh untouched: *Base size* 1.2 m, cells of 75 mm on the cube and 0.3 m in the wake, 10 wall layers with wall
  functions. The coarse run has *Base size* four times as large.
* Steady, second order. Pressures are over ½ρU² with the undisturbed wind at 6 m, along the line up the middle of the front (0 to
  1), over the roof (1 to 2) and down the back (2 to 3).
* The template *Wind on a building* makes nearly the same case: the same cells, with 8 heights of room before the cube. Its open
  country has a roughness length of 30 mm.

## Results
The code of the version after 0.14.0, run on 1 January 2027 with k-ω SST, on four cores. The coarse run has 44 084 cells (0.3 m
on the cube) and comes to rest after 293 iterations, in under a minute. The Standard run has 637 871 cells (75 mm), comes to
rest after 470 and takes 20 minutes.

| Mean pressure coefficient | Measured | Coarse cells | Difference | Standard | Difference |
|---|---|---|---|---|---|
| Front | 0.705 | 0.759 | +0.054 | 0.780 | +0.075 |
| Roof | −0.797 | −0.515 | +0.282 | −0.502 | +0.295 |
| Back | −0.374 | −0.243 | +0.131 | −0.236 | +0.138 |

![Pressures, computed and measured](../../results/bodies-in-the-wind/silsoe.png)

| Model | Cells | Front | Roof | Back |
|---|---|---|---|---|
| k-ω SST | coarse | 0.759 | −0.515 | −0.243 |
| | Standard | 0.780 | −0.502 | −0.236 |
| RNG k-ε | coarse | 0.764 | −0.463 | −0.223 |
| | Standard | 0.752 | −0.520 | −0.211 |
| Realizable k-ε | coarse | 0.774 | −0.400 | −0.209 |
| | Standard | 0.740 | −0.401 | −0.185 |
| Measured | | 0.705 | −0.797 | −0.374 |

The front comes out 11 % too high. The suction is too weak over the roof and behind the building, by 37 % both, and finer
cells do not mend it. In the wind the suction is strongest just behind the front edge of the roof, −1.2, and falls to −0.36 at the
back edge. Here it goes from −0.63 to −0.36, probably because the flow that lets go of the front edge comes back to the roof too
late; the case does not check that.

The rows of RNG and realizable k-ε are of 26 December 2026, before the corrections at sharp edges, which gave k-ω SST 6 % more
suction on the roof. None of the three turbulence models gets the roof right. RNG k-ε has the shape of the measured curve, −0.79 near the front edge
and −0.28 at the back, but the suction over the whole roof is still 35 % too weak on the Standard mesh and 42 % on the coarse one.
Realizable k-ε is 50 % too weak on both. Behind the building both are further off than k-ω SST.

## Tolerances
±0.1 on the front, ±0.4 over the roof and ±0.2 on the back, on both meshes. That is what the model gives, with room for a small
change, and not what a designer needs. The case is *partial* because the roof misses by 37 %. On the back the computed −0.24 is
off the field's −0.374 but inside the wind tunnels' range, −0.22 to −0.36.

## Known limitations
* Do not take the suction on a roof from this set-up for a design load: it is 37 % too weak with k-ω SST, and about as much with RNG k-ε.
* The means only. The peaks of the pressure in gusts, which size the cladding, need a run in time.
* One direction of the wind, square on to a side.
* The wind's turbulence at the inlet is the profile's own. The field had longer and slower gusts, which a steady run does not
  have.

## How to run
`cargo xtask validate fv-silsoe-cube` checks the shape, `--tier standard` runs the coarse mesh and `--tier full` the Standard one.

## Sources (clean-room)
The papers above.
