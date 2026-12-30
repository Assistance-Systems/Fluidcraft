# Wind and gusts at pedestrian height round a tower among low blocks, on a lattice (`lbm-wind-tower`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks what a [study of the wind comfort](../../docs/models/wind-comfort.md) on the lattice Boltzmann solver stands on: the
mean wind people on foot meet between buildings, and how much it swings there, with the
[gusts of the wind](../../docs/models/gusts.md) let in and taken from the run as a study takes them, and with the
[law of the wall](../../docs/models/lattice-wall-law.md) on the ground and the buildings.
[`fv-wind-tower`](../fv-wind-tower/README.md) holds the finite-volume solver against the same measurements.

## Reference
Y. Tominaga & M. Shirzadi (2021), Wind tunnel measurement dataset of 3D turbulent flow around a group of generic
buildings with and without a high-rise building. *Data in Brief* 39, 107504,
[doi:10.1016/j.dib.2021.107504](https://doi.org/10.1016/j.dib.2021.107504), licence
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The points are in
[fv-wind-tower/points.csv](../fv-wind-tower/points.csv): the mean velocity and the variances of its three parts at 105 places
in the plane z = 0.1 H, for the block with the high-rise building (their file mmc5).

A run in time tells the wind as an anemometer does: the mean and the standard deviation of its *speed*. The measurements give
the velocity, and in a wake, where the wind comes from all sides in turn, the speed has a far higher mean than the velocity.
So the reference is what an anemometer would have read there: the square of the speed has the mean that follows exactly from the
measured velocity and variances, and the mean of the speed is that of three parts that swing each by itself, by the bell curve.
Behind the tower this gives 0.53 of the wind at the height H, where the speed of the mean velocity is 0.32.

Kind: experiment.

## Set-up
* Nine cubes with sides H = 0.1 m, H apart in both directions; the middle one is 3 H tall. The wind meets them head on,
  with 3.1 m/s at the height H.
* A domain with 5 H in front of the cubes, 10 H behind them, 4.5 H on each side and 5 H above the tower. The sides and the top
  are mirrors.
* The wind over ground with a roughness length of 0.2 mm, as the log law has it. It is within 4 % of the measured one from
  0.2 H to 1.75 H, 7 % weaker at 0.15 H, where the measurements begin, and up to a tenth weaker higher up, at the top of the
  tower. The ground is a wall with the same roughness length.
* Gusts of 22 % along the wind at the height H, as was measured there. How long they were was not, so they are 3.4 H: as
  long as over a town at a height of 30 m, with houses of that height for cubes.
* Large-eddy simulation (Smagorinsky) with the cumulant collision. The walls of the cubes take the friction of the law of the wall
  (**Wall treatment** *Wall functions*). Houses of full size get it by themselves. These cubes are so small that they would not:
  the law begins at a Reynolds number of 500 000, and theirs is 106 000.
* [Finer cells](../../docs/models/lattice-refinement.md) in a box on the ground that reaches 1.5 H from the cubes to all sides,
  as a study of the wind comfort has them round the buildings: H/8 there and H/4 outside it on the processor, 0.30 million in all.
  On a graphics card they are half as large.
* The wind passes through the domain twenty times, and the mean and the standard deviation are over the last ten. The gusts of
  those ten passes are a whole train of them.

## Results
Measured 2026-12-26 on the processor, with 8 cells along a cube. The means are over ten passes of the wind, from the third to the
twelfth, and both runs have the same gusts. The speed is over that of the wind at the height H:

| | Measured | Law of the wall | Walls that hold the air |
|---|---|---|---|
| All 105 points | 0.588 | 0.474 (−19 %) | 0.428 (−27 %) |
| In front of the tower | 0.650 | 0.616 (−5 %) | 0.592 (−9 %) |
| Beside it | 0.575 | 0.431 (−25 %) | 0.346 (−40 %) |
| Behind it | 0.534 | 0.357 (−33 %) | 0.317 (−41 %) |
| Points within a factor of two | | 95 % | 79 % |
| Points within 25 % (VDI 3783 asks for 66 %) | | 47 % | 37 % |
| Correlation | | 0.64 | 0.54 |
| Standard deviation, all points | 0.220 | 0.171 (−22 %) | 0.130 (−41 %) |
| The wind that counts with its gusts, all points | 0.734 | 0.592 (−19 %) | 0.494 (−33 %) |
| its points within 25 % | | 63 % | 34 % |

In front of the tower the wind is right. Beside it and in its wake it is too weak: the air that comes down the tower and goes
round its foot is a cell or two thick there, and the points lie less than one cell above the ground. Walls that hold the air slow
down a layer as thick as their cells are large, which is a large part of the street. The law of the wall brings the wind closer
to the measured one in all three places, and beside the tower it does so in every one of the ten passes. With it the wind swings
three quarters as much as was measured and not three fifths, and few points are off by more than a factor of two.

**A short run has much luck in it.** From one pass of the wind to the next the mean over all points swings by 9 %, and that at a
typical point by 18 %. Over four passes one run had 73 % of the points within 25 %, and another 41 to 64 %, by which four passes
were counted. Over ten the luck is about 3 % for all points together and 6 % for one.

**The mean fields of the run itself** (*Statistics* under **Scale-resolving**, the fields `Mean velocity` and `Velocity RMS`) hold
what a steady run gives: the speed of the mean velocity, and not the mean of the speed that an anemometer and the study at the
points read. Measured 2026-12-30 on the processor, with 8 cells along a cube and ten passes of the wind (2 h 36 min on four cores,
and the two halves of the mean 9 % apart):

| | Measured | From the mean fields |
|---|---|---|
| The speed of the mean velocity, all 105 points | 0.568 | 0.568 (−0.0 %) |
| In front of the tower | 0.568 | 0.568 (−0.0 %) |
| Beside it | 0.482 | 0.382 (−21 %) |
| Behind it | 0.320 | 0.194 (−39 %) |
| Points within a factor of two | | 89 % |
| Correlation | | 0.77 |
| The swings of the velocity, all points | 0.217 | 0.150 (−31 %) |

From point to point the speed of the mean velocity follows the measurements better than the mean of the speed does, 0.77 against
0.63, and over all points it is 0.84 of the measured one against 0.80. Beside the tower and in its wake it is too weak for the
same reason, and by a little more. In that same run the study at the points gave 0.80 of the measured mean speed and a
correlation of 0.63, as the run of 26 December did.

Behind the tower the wind comes from all sides in turn, and there the two measures are 0.32 and 0.53 of the wind at the height H.
So a run must be held against the one it computes, and a mean field may not be compared with a measured mean speed.

## Tolerances
Nine in ten points within a factor of two, the mean over the 105 points within 25 %, the mean in each of the three places within
40 %, and the correlation of the speed above 0.5. That is what cells of this size give, with room for the luck of a run, and less
than a study should ask for: the guideline VDI 3783 part 9 wants two thirds of the points within 25 %, and the run does not have
them. The finite volumes come closer to the mean and are held to 10 % over all points and 25 % in each place. The points within
25 %, the standard deviation, the gust-equivalent mean and what the mean fields have are told and not judged.

## Known limitations
* The wind is too weak beside the tower and behind it, by a quarter to a third. A place there may come out a class or two too
  calm. For the mean wind the finite volumes are the better choice on cells of this size.
* One direction of the wind on one simple block.
* The points are less than one cell above the ground, 0.1 H with cells of H/8. The lowest layers of cells see the wind less well
  than those higher up. In a study at Standard the height that the wind is judged at is in the third cell above the ground.
* The length of the gusts is not known from the measurements.

## How to run
`cargo xtask validate lbm-wind-tower --tier standard` (about an hour on four cores), and `--tier full --gpu` for the finer cells on a
graphics card.

## Sources (clean-room)
* Tominaga & Shirzadi (2021), above.
* VDI 3783 part 9, *Environmental meteorology. Prognostic microscale wind field models. Evaluation for flow around
  buildings and obstacles*; its hit rate of 66 % as told in
  [the proceedings of HARMO 11](https://www.harmo.org/Conferences/Proceedings/_Garmisch-Partenkirchen/publishedSections/1.10.pdf).
