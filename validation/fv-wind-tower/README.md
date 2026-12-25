# Wind at pedestrian height round a tower among low blocks (`fv-wind-tower`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks what a [study of the wind comfort](../../docs/models/wind-comfort.md) stands on: the mean wind people on foot
meet between buildings, and how much it swings there, from the steady finite-volume solver with k-ω SST, taken from the
run as a study takes them.

## Reference
Y. Tominaga & M. Shirzadi (2021), Wind tunnel measurement dataset of 3D turbulent flow around a group of generic
buildings with and without a high-rise building. *Data in Brief* 39, 107504,
[doi:10.1016/j.dib.2021.107504](https://doi.org/10.1016/j.dib.2021.107504), licence
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Measured with a split-fibre probe in a wind tunnel of the
Niigata Institute of Technology; the uncertainty they give is below 10 %.

* [points.csv](points.csv): the mean velocity and the variances of its three parts at 105 points in the plane z = 0.1 H,
  for the block with the high-rise building (their file mmc5). The file repeats x/H = −1.4 in its 9th row, where the
  pattern of the points has −1.2; that is used here.
* [approach.csv](approach.csv): the wind that comes in to the block, and its turbulence energy (their file mmc1).

Kind: experiment.

## Set-up
* Nine cubes with sides H = 0.1 m, H apart in both directions; the middle one is 3 H tall. The wind meets them head on,
  with 3.1 m/s at the height H.
* The tunnel is 1.8 m wide and high, as theirs, with 1 m in front of the cubes and 2.5 m behind them. The ground is a
  wall with a roughness length of 0.2 mm.
* The inlet has the wind and the turbulence energy they measured in front of the cubes, as a table. Its ω is that of a
  layer whose dissipation is √C_μ k dU/dz (Tominaga et al. 2008).
* Steady SIMPLE, second order in space, k-ω SST. A stopping criterion ends the run after 500 iterations with 10 cells
  along a cube and after 450 with 15. The wind is the mean over the last half of the run, which goes on for up to half
  as many iterations again until the two halves of that part are within 2 % of each other.
* The cells in the streets are H/10 or H/15, twice that on the ground round the cubes and up the tower, and eight
  times that far away. A study at Draft has 15 cells along the side of a building 18 m tall, and one at Standard 30.

## Results
The speed over that of the wind that comes in at the height H, as the mean over the points in each place:

| | Points | Measured | 10 cells along a cube | 15 cells along a cube |
|---|---|---|---|---|
| All | 105 | 0.453 | 0.453 (−0.1 %) | 0.489 (+7.9 %) |
| Between the tower and the row in front of it | 40 | 0.568 | 0.578 (+1.8 %) | 0.605 (+6.6 %) |
| Beside the tower | 25 | 0.482 | 0.430 (−10.8 %) | 0.465 (−3.5 %) |
| Behind the tower | 40 | 0.320 | 0.341 (+6.5 %) | 0.387 (+21.0 %) |

| | 10 cells along a cube | 15 cells along a cube |
|---|---|---|
| Cells | 192 060 | 553 346 |
| Iterations | 750 | 675 |
| The two halves of the mean differ by | 7.0 % | 2.4 % |
| Points within a factor of two | 99.0 % | 99.0 % |
| Points within 25 % | 56.2 % | 55.2 % |
| Correlation of the speed | 0.757 | 0.751 |
| Root mean square of the difference | 0.116 | 0.126 |

The mean wind comes out right within the 10 % that the measurements themselves may be off, and the windy streets and the
calm ones are where they were measured. The cells matter as much as the model: with the finer ones the wind is 8 %
stronger, and behind the tower it is a fifth too strong. So the result has not settled with the cells, that the coarser
ones hit the mean is partly luck, and finer ones do not by themselves come closer. At a single point a run is often a
quarter off or more, mostly where the speed changes fast from one place to the next.

The same run with 10 cells along a cube, for how much the wind swings and for the wind that counts with its gusts, all over
the wind at the height H. The swings are the standard deviation of one part of the velocity: √(2k/3) from the run, and the
square root of the mean of the three variances from the measurements. The wind that counts is the higher one of the mean U and
the gust-equivalent mean (U + 3.5 σ)/1.85:

| | σ measured | σ computed | With gusts, measured | With gusts, computed |
|---|---|---|---|---|
| All | 0.236 | 0.170 (−28 %) | 0.691 | 0.568 (−18 %) |
| Between the tower and the row in front of it | 0.217 | 0.198 (−9 %) | 0.718 | 0.693 (−3.5 %) |
| Beside the tower | 0.214 | 0.186 (−13 %) | 0.666 | 0.584 (−12 %) |
| Behind the tower | 0.268 | 0.131 (−51 %) | 0.681 | 0.434 (−36 %) |

In front of the tower and beside it the wind with its gusts is no further off than the wind without them. Behind it the wind
swings twice as much as the run says. The wake of a tall building sways from side to side, and a steady run has the
turbulence of its eddies but not the swaying. So with gusts counted, a place in the lee of a tower comes out too calm.

25 December 2026, on the CPU of a machine that had other work: 25 minutes with two threads, and 33 minutes with three.

## Tolerances
The mean over the 105 points within 10 %, which is what the authors give for the uncertainty of the measurements; the
mean in each of the three places within 25 %, the deviation the guideline VDI 3783 part 9 allows a value; the
correlation of the speed above 0.7, and nine in ten points within a factor of two. For the wind between buildings that
guideline asks for more: that two thirds of the single values are within a quarter of those of the wind tunnel. Here it
is a little more than half, so the case counts as *partial*. The swings and the wind with its gusts are printed and not
asserted.

## Known limitations
* One direction of the wind on one simple block. A corner that points into the wind is not in it.
* A steady run has no eddies that come and go: the wake of the tower is not mixed as it should, and swings slowly from
  iteration to iteration. Runs that follow the eddies in time do better there and cost many times more.
* The swings of a tall building's wake are half of what they should be, as the results say.

## Sources
* Tominaga & Shirzadi (2021), above.
* Y. Tominaga et al. (2008), AIJ guidelines for practical applications of CFD to pedestrian wind environment around
  buildings. *J. Wind Eng. Ind. Aerodyn.* 96, 1749–1761.
* VDI 3783 part 9, *Environmental meteorology. Prognostic microscale wind field models. Evaluation for flow around
  buildings and obstacles*; its hit rate of 66 % as told in
  [the proceedings of HARMO 11](https://www.harmo.org/Conferences/Proceedings/_Garmisch-Partenkirchen/publishedSections/1.10.pdf).

Run it: `cargo xtask validate fv-wind-tower --tier standard`, and `--tier full` for the finer cells.
