# Elliptic cylinders that turn in a stream (`fv-ellipse-turning`)

Full write-up: [VALIDATION.md, elliptic cylinders that turn in a stream](../../VALIDATION.md#rotating-parts-elliptic-cylinders-that-turn-in-a-stream).

## Purpose
The wall of a round cylinder that turns only slides along itself (`fv-cylinder-spinning`). One that is not round pushes the fluid aside as it goes round, as the blades of a stirrer
or of a turbine with an upright shaft do: its drag and its lift swing twice a turn, by more than their means, and vortices leave its tips. The case exercises a **sliding mesh** in time and the pressure on
walls that move, in a laminar flow, where nothing hangs on a turbulence model.

## Reference
Two published calculations in two dimensions, for a Reynolds number of 200 on the longer axis:

* K. B. Lua, H. Lu and T. T. Lim, "Rotating elliptic cylinders in a uniform cross flow", J. Fluids Struct. 78 (2018) 36–51.
* P. Gupta, S. Panda, A. K. Sahu and D. Kumar, "Effect of confinement on flow around a rotating elliptic cylinder in laminar flow regime", arXiv:2208.08669 (2022): finite volumes on a
  sliding mesh. Its table IV has the numbers of both, which are 0.5 to 3.4 % apart.

reference.csv has the numbers.

## Set-up
`fv/tests/turning_ellipse.rs`: an ellipse with the axes 2a and 0.125, 0.2 or 0.6 of it, in a stream of the speed U from the left, turning anticlockwise with tips that go at 0.5, 2 and 1.5 U. The grid
is made in the test: lines that leave the ellipse square to it and end square to a circle of radius 2a, which turns with it, and rings of cells that are as long as they are wide from there out to
40a (20 of the longer axes). One layer of cells in the third direction, laminar, a sliding mesh from an even stream.

**How far away the room ends counts.** A body that lifts bends the stream, and the edge of the room straightens it again: in a room that ends at R that costs a drag of about C_L² 2a/(4πR) more. The
second calculation's inlet stands 15 longer axes ahead and its outlet 25 behind (how wide its room is for these three is not said), so this one ends at 20. In a room of 100 longer axes the same grids
give 2 to 4 % less drag (1.161, 0.671 and 0.915) and lifts that differ by up to 0.6 %.

**How long to average.** The vortices behind the thinnest ellipse leave in time with its turns: four turns are enough. Those behind the other two have a round of their own, 4.7 turns behind the ellipse with the
axes 1 : 0.2 and 3.5 turns behind the thickest, so the means go over four and six of those rounds, 19 and 21 turns.

## Results
C_D = D / (½ρU²2a) and C_L = L / (½ρU²2a) for a metre of cylinder, means over the last 2 (120 steps a turn), 4 (360 steps), 19 and 21 turns.

| Shorter axis over longer | Tips over stream | Cells | Steps a turn | C_D | Lua and others | Gupta and others | C_L | Lua and others | Gupta and others |
|---|---|---|---|---|---|---|---|---|---|
| 0.125 | 0.5 | 3 328 | 120 | 1.186 | 1.197 (−0.9 %) | 1.165 (+1.8 %) | −1.251 | −1.263 (−0.9 %) | −1.221 (+2.5 %) |
| 0.125 | 0.5 | 7 488 | 360 | 1.180 | 1.197 (−1.4 %) | 1.165 (+1.3 %) | −1.242 | −1.263 (−1.7 %) | −1.221 (+1.7 %) |
| 0.2 | 2 | 7 488 | 180 | 0.701 | 0.700 (+0.2 %) | 0.705 (−0.5 %) | −2.678 | −2.684 (−0.2 %) | −2.664 (+0.5 %) |
| 0.6 | 1.5 | 7 488 | 180 | 0.950 | 0.954 (−0.4 %) | 0.936 (+1.5 %) | −2.942 | −2.868 (+2.6 %) | −2.889 (+1.8 %) |

The drag and the lift of all three lie within 2.6 % of both calculations, which are up to 3.4 % apart themselves.

**Steps.** The fastest ellipse asks for short ones: its tips go twice as fast as the stream, and with steps of 6 degrees all the way it sheds no vortices at all. With 2 degrees it does.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Two dimensions and laminar.
* The papers give means only, so the swings during a turn are not held against anything.

## How to run
`cargo xtask validate fv-ellipse-turning` runs the thinnest ellipse on the coarser rings (a minute on one core), `--tier full` all three on the finer ones as well (about three quarters of an hour on one core).

## Sources (clean-room)
<https://arxiv.org/pdf/2208.08669>, for its numbers and those of the other paper (<https://ir.lib.nycu.edu.tw/handle/11536/144672>). docs/models/rotating-frames.md.
