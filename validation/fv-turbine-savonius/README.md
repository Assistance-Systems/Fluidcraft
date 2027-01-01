# Savonius wind turbine (`fv-turbine-savonius`)

Full write-up: [VALIDATION.md, a Savonius wind turbine](../../VALIDATION.md#rotating-parts-a-savonius-wind-turbine).

## Purpose
Two half-circle buckets on an upright shaft, which the wind turns because it takes hold of the hollow side better than of the round one. Seen from
the rotor the wind goes round it, so the flow never settles: twice a turn the torque goes from next to nothing to twice its mean and back. The case
exercises a **sliding mesh** in time, the torque of friction and pressure on turning walls, and turbulent flow that leaves a curved wall and meets the
next one. The wind turbine of `fv-turbine-ntnu-t1`, with its axis along the wind, is steady seen from its blades.

## Reference
Measured in a wind tunnel: B. F. Blackwell, R. E. Sheldahl and L. V. Feltz, "Wind Tunnel Performance Data for Two- and Three-Bucket Savonius
Rotors", SAND76-0131, Sandia Laboratories, 1977. This is its configuration 13 in a wind of 7 m/s (run 37): two buckets of 0.5 m that reach 0.1 m past
each other at the shaft, 1 m high, between two round end plates. The report shows the power as a curve.

G. Ferrari, D. Federici, P. Schito, F. Inzoli and R. Mereu, "CFD study of Savonius wind turbine: 3D model validation and parametric analysis",
Renewable Energy 105 (2017), calculated this rotor with k-ω SST in two dimensions (50 960 cells) and in three (7.25 million), and gives how far the
latter is from the measurement: 7.8, 8.8 and 9.0 % too little power at tip speed ratios of 0.58, 0.80 and 1.00. The measured numbers here
are worked out from that.

The report puts the torque's uncertainty at 0.8 in·lbf, that of the friction in the bearings at as much, and that of the wind's dynamic pressure at
1.5 % and 0.017 lbf/ft² more. At 7 m/s the three make some 9 % of the power.

reference.csv has the numbers.

## Set-up
`fv/tests/savonius.rs`. The grid is made there: a cell for each of a set of dots, all that lies nearest to it, so that the line between two neighbours is square to the face they share. The dots stand
in layers on both sides of each bucket (3 layers, the first 4 mm, 4 to 12 mm along it), in half rings round its edges and in rings along a circle of 0.65 m that turns with the rotor, and between them as
evenly as they come to stand when each moves to the middle of its own cell over and over. Rings of cells go from the circle out to 16 m. The largest angle between a face and the line between its two cells is 19°.
The buckets and the end plates have no thickness (the buckets of the calculations above are 2 mm thick). In three dimensions half of the height is in the grid, with a symmetry plane in the middle, and the
end plate is as wide as those of the calculations, 1 m.

k-ω SST with wall functions, a wind with 1.4 % turbulence and eddies of 0.37 m as in the calculations, and air of the viscosity that gives a Reynolds number of 432 000 on the rotor's width of 0.9 m, as
theirs. (The report's 432 000 is for a length of 1 m: 390 000 on the width. In two dimensions the first two turns have the same torque with both, within 0.3 %.)
The runs start from an even wind and take steps of 1 degree, the step that the program takes by itself for a sliding mesh, with 3 iterations each: 16 turns in two dimensions, and in three 6 turns with steps of
2 degrees and one more with steps of 1. The wake takes that long to fill the room. In two dimensions the torque falls by 4, 5 and 9 % from the fifth turn to the sixteenth at the three speeds, and by 0.2 % or less in the last.

## Results
Torque C_m = M / (½ρU²AR) and power C_P = C_m times the tip speed ratio, with A the rotor's height times its width and R half of the width: means over the last four turns in two dimensions and the last one in three.

| Tip speed ratio | Cells | C_m | Calculated 2017 | Measured 1977 | C_P | Calculated 2017 | Measured 1977 |
|---|---|---|---|---|---|---|---|
| 0.58, two dimensions | 10 362 | 0.374 | 0.377 (−0.8 %) |  | 0.215 | 0.219 (−1.6 %) |  |
| 0.80, two dimensions | 10 362 | 0.309 | 0.313 (−1.2 %) |  | 0.249 | 0.254 (−2.1 %) |  |
| 1.00, two dimensions | 10 362 | 0.265 | 0.263 (+0.7 %) |  | 0.265 | 0.266 (−0.2 %) |  |
| 0.58, with end plates | 103 614 | 0.352 | 0.323 (+8.9 %) | 0.350 (+0.5 %) | 0.203 | 0.186 (+8.9 %) | 0.202 (+0.3 %) |
| 0.80, with end plates | 103 614 | 0.277 | 0.251 (+10.3 %) | 0.275 (+0.7 %) | 0.223 | 0.202 (+10.2 %) | 0.221 (+0.7 %) |
| 1.00, with end plates | 103 614 | 0.224 | 0.187 (+19.8 %) | 0.206 (+8.7 %) | 0.224 | 0.188 (+19.4 %) | 0.207 (+8.4 %) |

**With the end plates** the power is 0.3, 0.7 and 8 % over the measured one, whose own uncertainty is some 9 %. The calculation of 2017 is 8 to 9 % under it at all three speeds, on seventy
times as many cells. In two dimensions no air can go round the ends of the buckets, so their torque is 6, 12 and 18 % higher. The length of the step counts for little in three: the seventh
turn, with steps of 1 degree, has the torque of the sixth, with steps of 2, within 0.4 %.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* The buckets have no thickness and there is no shaft or stand. The report does not give the plates' size or thickness; the plates here are those of the calculations.
* The grid and the step hold the torque within a few per cent, not better. On the quick test's 4 934 cells the torque at the speed of the wind is 0.278, 0.268 and 0.269 with steps of 3, 2 and 1 degrees,
  5, 1 and 2 % over the one on 10 362 cells.

## How to run
`cargo xtask validate fv-turbine-savonius` runs the quick test (two minutes), `--tier standard` the three speeds in two dimensions as well (some 40 minutes each on one core), and `--tier full` the three with end plates
as well (some two hours each on one core).

## Sources (clean-room)
The report: <https://www.osti.gov/biblio/7310710-wind-tunnel-performance-data-two-three-bucket-savonius-rotors>. The calculations, for their numbers and the plates:
<https://re.public.polimi.it/bitstream/11311/1009641/4/11311-1009641%20Schito.pdf>.
docs/models/rotating-frames.md.
