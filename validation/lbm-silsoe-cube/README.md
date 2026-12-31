# Wind pressures on the 6 m cube at Silsoe, on a lattice (`lbm-silsoe-cube`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The same real building in the same real wind as [`fv-silsoe-cube`](../fv-silsoe-cube/README.md), computed in time instead of as a
steady flow: a cube of 6 m on a field at Silsoe in England, with pressure taps over its middle. A steady run gives one pressure at
each tap; a lattice run follows every gust, so it has a mean pressure and how far the pressure swings about it, and the taps can be
held against both. The case checks the mean fields of a lattice run against something measured, and the suction over the roof and
behind the building, which a designer needs most and a steady model finds hardest.

## Reference
* P. J. Richards, R. P. Hoxey, L. J. Short (2001), Wind pressures on a 6 m cube. *Journal of Wind Engineering and Industrial
  Aerodynamics* 89, 1553–1564. Mean pressures with the wind square on to a side, over the dynamic pressure of the wind at the
  height of the cube. The values were read off Figure 7 of H. Gough et al. (2019),
  [paper](https://eprints.whiterose.ac.uk/id/eprint/144133/1/Gough-JWEIA-2019.pdf), which draws them beside later measurements.
  The same taps as `fv-silsoe-cube`, from the same file (`../fv-silsoe-cube/reference_taps.csv`).

Kind: experiment in full scale. Reading the figure is good to about 0.02. Other measurements of the same cube spread more: the
same figure has wind tunnels with −0.22 to −0.36 on the back, and later full-scale campaigns with −0.03 to −0.12 there.

## Set-up
* A cube of 6 m on the ground, one side square to the wind, made as a box part.
* The lattice Boltzmann solver with the cumulant collision, on the processor (and on a graphics card at the full tier).
* A domain with 5 heights of the cube before it, beside it and over it, and 10 behind, as COST Action 732 asks.
* The wind comes in with the profile of ground with a roughness length of 10 mm, 10 m/s at the height of the cube, and gusts of
  20 % along the wind at that height, as was measured at Silsoe. The ground is a wall with the same roughness length and takes the
  law of the wall.
* Cells of H/16 (0.375 m) on the cube in a box that reaches half a height to each side and a height into the wake, and twice that
  outside it.
* The wind passes through the domain twenty times. The mean and the swings are taken over the last ten (`statistics_start`), which
  is the mean field of the solver itself, not a sample of the pictures.
* Pressures are over ½ρU² with the wind at the height of the cube, read in the middle of the cells beside the wall, along the line
  up the middle of the front (0 to 1), over the roof (1 to 2) and down the back (2 to 3). The two sides of the line are mirrors of
  one another, and both count.

## Results
The code after 0.14.0, run on 31 December 2026 on four cores: 16 cells along the cube, one box of finer cells and twenty passes of
the wind, which is 52 000 steps and 2 h 32 min. The mean and the swings are the solver's own mean fields over the last ten passes.
Everything is over the dynamic pressure of the wind at the height of the cube.

| Mean pressure coefficient | Measured | On a lattice | Difference | Steady (`fv-silsoe-cube`) | Difference |
|---|---|---|---|---|---|
| Front | 0.705 | 0.741 | +0.036 | 0.761 | +0.056 |
| Roof | −0.797 | −0.512 | +0.285 | −0.472 | +0.325 |
| Back | −0.374 | −0.286 | +0.088 | −0.247 | +0.127 |

The coarse run, 8 cells along the cube and 26 400 steps in 11 minutes, gives +0.433 on the front, −0.397 over the roof and −0.302
behind. The pressure is read in the middle of the cell beside the wall, which is half a cell from it, and on the front that is
0.375 m out in the stagnation, where the pressure has not risen to what the wall sees: two fifths of the front is lost that way.
Over the roof and behind the building, where the pressure hardly changes across the cells, the coarse run is within a fifth of the
fine one. So the coarse run is a watch for breakage, not a measure of the flow.

Along the line, with how far the pressure swings about its mean in the run:

| Along the line | 0.11 | 0.25 | 0.44 | 0.57 | 0.72 | 0.92 | 1.24 | 1.41 | 1.59 | 1.75 | 1.92 | 2.09 | 2.25 | 2.42 | 2.59 | 2.76 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Measured | +0.70 | +0.62 | +0.69 | +0.81 | +0.85 | +0.56 | −1.19 | −1.06 | −0.81 | −0.56 | −0.36 | −0.35 | −0.38 | −0.42 | −0.38 | −0.35 |
| Computed | +0.74 | +0.56 | +0.77 | +0.90 | +0.90 | +0.58 | −0.53 | −0.57 | −0.56 | −0.50 | −0.41 | −0.28 | −0.31 | −0.30 | −0.28 | −0.27 |
| Its swings | 0.28 | 0.24 | 0.32 | 0.35 | 0.35 | 0.28 | 0.17 | 0.18 | 0.19 | 0.19 | 0.17 | 0.11 | 0.09 | 0.08 | 0.08 | 0.09 |

The front is right to 5 %, point by point as well. The suction is too weak over the roof (36 %) and behind the building (24 %),
where the steady run on the finite volumes is 41 % and 34 % too weak. In the wind the suction is strongest just inside the front
edge of the roof, −1.19, and falls to −0.36 at the back edge; here it is nearly flat, −0.53 to −0.41, because the bubble where the
flow lets go of that edge has two or three cells to stand in. The same happens on the steady run (−0.56 to −0.38), so cells of
H/16 are the limit, not the model.

**What the mean fields add to a steady run:** how far the pressure swings. It is a third of the dynamic pressure on the front,
where the gusts come in, a fifth over the roof and a tenth behind the building. For a façade the strongest suction in a cell is
about the mean less three and a half times the swings. Away from the cube the mean pressure is within 0.04 of the undisturbed
pressure, which says the domain is wide enough and the damping at the sides does not reach the building.

## Tolerances
On 16 cells along the cube: the front within 15 % of the measured mean, the roof within 45 %, the back within 40 %, and the mean
pressure away from the cube within 0.05 of the dynamic pressure. That is what cells of this size give, with room for the luck of a
mean over ten passes of the wind, and less than a study should ask for: the suction over the roof is what a designer needs most,
and the case does not have it. On 8 cells, where the reading point costs the front two fifths, the three faces are held within 50,
60 and 45 % — enough to catch a change that breaks the means, not to judge the flow. The test asserts its own tolerances
(`api/tests/lattice_means.rs`). How far the pressures swing is told and not judged.

## Known limitations
* **The suction over the roof is a third too weak**, and nearly flat where the measurement has a sharp peak just inside the front
  edge. A roof held to this would be under-designed; for the mean suction on a roof neither solver is good enough on cells of this
  size. The lattice is a little closer than the steady run on all three faces.
* One direction of the wind on one simple building.
* The taps lie on the wall, and the pressure is read in the middle of the cell beside it, which is half a cell out. Where the
  pressure changes quickly across that distance, as in the stagnation on the front, a coarse grid reads it low: 8 cells along the
  cube lose two fifths of the front, 16 cells read it right. A surface report, which takes the wall's own value, does not have
  this; the case reads the field because that is what it is checking.
* How long the gusts are was not measured; they are as long as over such land.
* A run on refined lattices cannot be continued from a restart file yet, so this case runs in one go.

## How to run
`cargo xtask validate lbm-silsoe-cube --tier standard`, and `--tier full --gpu` for the graphics card.

## Sources (clean-room)
* Richards, Hoxey & Short (2001), above.
* Gough et al. (2019), above.
* COST Action 732, *Best practice guideline for the CFD simulation of flows in the urban environment* (2007), for the room round
  the building.
