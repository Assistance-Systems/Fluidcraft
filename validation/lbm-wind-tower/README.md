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
* The wind passes through the domain eight times on the processor and sixteen on the graphics card, and the mean and the standard
  deviation are over the last half of that.

## Results
Measured 2026-12-25 on the processor, with 8 cells along a cube. The speed is over that of the wind at the height H:

| | Measured | Law of the wall | Walls that hold the air |
|---|---|---|---|
| All 105 points | 0.588 | 0.519 (−12 %) | 0.471 (−20 %) |
| In front of the tower | 0.650 | 0.611 (−6 %) | 0.624 (−4 %) |
| Beside it | 0.575 | 0.491 (−15 %) | 0.368 (−36 %) |
| Behind it | 0.534 | 0.443 (−17 %) | 0.382 (−28 %) |
| Points within 25 % (VDI 3783 asks for 66 %) | | **75 %** | 61 % |
| Points within a factor of two | | 99 % | 78 % |
| Correlation | | 0.64 | 0.50 |
| Standard deviation, all points | 0.220 | 0.187 (−15 %) | 0.108 (−51 %) |
| The wind that counts with its gusts, all points | 0.734 | 0.636 (−13 %) | 0.513 (−30 %) |
| its points within 25 % | | 81 % | 54 % |

Walls that hold the air slow down a layer that is as thick as their cells are large. Beside and behind the tower that is a large
part of the street, and the wind there got a third too weak and hardly swung. With the law of the wall both come much closer.

The run with the law was over eight passes of the wind and the one without over sixteen. At a typical point the two halves of the
time that the mean is over differ by 25 % in the first and by an eighth in the second, and half of that is about how much luck is
in the mean at one point. The means over a place have far less of it.

## Tolerances
Two thirds of the points within 25 %, which is the hit rate that the guideline VDI 3783 part 9 asks of a model for flow round
buildings, and nine in ten within a factor of two. The mean over the 105 points within 15 %, the mean in each of the three places
within 25 %, and the correlation of the speed above 0.6. The finite volumes come closer to the mean over all points and are held to
10 % there. The standard deviation and the gust-equivalent mean are told and not judged.

## Known limitations
* The wind is too weak: by 6 % where it is strongest, and by a sixth behind the tower. A place near the edge between two comfort
  classes may come out one class too calm.
* One direction of the wind on one simple block.
* The points are less than one cell above the ground, 0.1 H with cells of H/8. The lowest layers of cells see the wind less well
  than those higher up. In a study at Standard the height that the wind is judged at is in the third cell above the ground.
* The length of the gusts is not known from the measurements.

## How to run
`cargo xtask validate lbm-wind-tower --tier standard` (half an hour on four cores), and `--tier full --gpu` for the finer cells on a
graphics card.

## Sources (clean-room)
* Tominaga & Shirzadi (2021), above.
* VDI 3783 part 9, *Environmental meteorology. Prognostic microscale wind field models. Evaluation for flow around
  buildings and obstacles*; its hit rate of 66 % as told in
  [the proceedings of HARMO 11](https://www.harmo.org/Conferences/Proceedings/_Garmisch-Partenkirchen/publishedSections/1.10.pdf).
