# 3D dam break against a box (`vof-kleefsman-dambreak`)

The "green water" dam break of the Maritime Research Institute Netherlands (MARIN), published
by Kleefsman, Fekken, Veldman, Iwanowski and Buchner (2005), *A volume-of-fluid based simulation
method for wave impact problems*, J. Comput. Phys. 206, 363–393, and the basis of SPHERIC
benchmark test 2 (Issa and Violeau, EDF, release 1.1, 2006). It is the standard open test of a free
surface that hits a structure: a column of water is released, runs along a tank and hits a box
that stands for a container on a deck. Measured: water height at four probes, pressure at eight
sensors on the box, force on the box.

![Dam break with a box against the MARIN measurements](../../results/kleefsman-dambreak/kleefsman_dambreak.png)

## Set-up

Tank 3.22 × 1 × 1 m, open roof. A door holds back a column of 1.228 × 1 × 0.55 m at one end; it is
pulled up almost instantly (the computation removes it at t = 0). The box is 0.161 m long in the
flow direction, 0.403 m across and 0.161 m high, 0.744 m from the far wall, centred across the
tank. Coordinates as on the ComFLOW page of MARIN: x along the tank (the water runs toward −x), y
across (−0.5 to 0.5) and z up; the door is at x = 1.992 m, the box front at x = 0.8305 m.

| Probe | Position | Note |
|---|---|---|
| H1, H2, H3 | x = 1.488, 0.992, 0.496 m, y = 0 | H1 nearest the door, H3 behind the box |
| H4 | x = 2.638 m, y = 0 | in the reservoir |
| P1–P4 | front of the box, z = 21, 61, 101, 141 mm | y = −26 mm |
| P5–P8 | top of the box, 21, 61, 101, 141 mm behind the front edge | y = +26 mm |

The numbering of H1 and H3 in the data file is the reverse of their order in the figure of the
SPHERIC report: the file's H1 is wet at 0.25 s, before the water reaches the box, so it is the
probe nearest the door. FluidCraft's probes follow the data file.

## Reference data

`reference.csv` is the file `test_case_2_exp_data.xls` of the SPHERIC test case (ERCOFTAC SPH
European Research Interest Community, test case 2, from the SPHERIC web site; the measurements are
MARIN's), turned into CSV with the columns named as in the file: time (s), P1–P8 (Pa), H1–H4 (m);
1 kHz, 7.4 s. Nothing in it was changed.

## What is run

`fv/examples/dambreak_box.rs` (octree mesh with the box cut out, cells of h in the water's path and
h/2 round the box, laminar, no-slip walls (`--slip` for free slip), open top, no door model). `--layers H` puts thin cells along the floor and the box, the first H thick,
`--floor-only` along the floor only, and `--sst` has the k-ω SST model with wall functions:

```text
cargo run --release -p fluidcraft-fv --example dambreak_box -- --h 0.05 --t-end 3 --out out
# on the GPU: add --features gpu after -p fluidcraft-fv, and --gpu after the --
python3 scripts/plot_kleefsman_dambreak.py out/history_h50.0.csv
```

`results/kleefsman-dambreak/` has four runs. Two have even cells: h = 80 mm (27 700 cells, 3 s, about an hour on one core) and h = 50 mm (89 500 cells, stopped at 1.3 s).
Two are on 80 mm with the k-ω SST model and thin cells, the first of them 4 mm thick: along the floor only (`--layers 0.004 --floor-only --sst`, 33 500 cells, 1.25 s), and along the
floor and the box (`--layers 0.004 --sst`, 34 300 cells, 3 s). The h = 30 mm run (974 000 cells, 14 130 steps to 2.5 s, 3 h 26 min with `--gpu` on an RTX 4070 Ti) was run on the
author's PC; its numbers are in the table, its history file is not in the repository.

## Result (status: partial)

The walls of the tank hold the water, as in the experiment. The runs on 80 and 50 mm are from the solver after 0.14.0, with the
rules for the free surface and the walls that VALIDATION.md describes ("The face between water and air" and "Beside walls, and where
faces turn"). The run on 30 mm is 0.14.0's and has not been made again.

| | measured | 80 mm | 50 mm | 80 mm, thin cells on the floor, SST | 80 mm, thin cells on the floor and the box, SST | 30 mm (0.14.0) |
|---|---|---|---|---|---|---|
| H1 above 50 mm (s) | 0.250 | 0.251 | 0.261 | 0.260 | 0.260 | |
| H2 above 50 mm (s) | 0.406 | 0.382 | 0.414 | 0.407 | 0.407 | 0.396 |
| H3 above 50 mm (s) | 0.933 | 0.986 | 0.934 | 0.967 | 0.889 | 0.935 |
| H4 below 0.40 m (s) | 0.584 | 0.598 | 0.609 | 0.597 | 0.597 | 0.607 |
| P1 peak, 20 ms mean (kPa) | 9.86 | 7.67 | 8.38 | 7.19 | 7.42 | 11.76 |
| P2 peak (kPa) | 7.60 | 5.56 | 6.87 | 6.18 | 6.19 | 8.02 |
| P3 peak (kPa) | 6.32 | 4.80 | 4.32 | 5.23 | 5.07 | 4.55 |
| P4 peak (kPa) | 6.87 | 3.73 | 2.64 | 4.14 | 4.14 | 3.30 |
| P1 less P4, 0.5 to 0.6 s (kPa) | 1.43 | 2.63 | 3.46 | 0.92 | 0.85 | |
| P1 less P4, 0.6 to 0.7 s (kPa) | 1.05 | 1.70 | 2.21 | 0.43 | 0.10 | |
| P1 to P4 from 0.8 to 1.2 s, mean over the measured mean | 1 | 1.13, 1.18, 0.94, 0.95 | 1.03, 1.14, 0.90, 0.89 | 1.05, 1.11, 0.93, 1.00 | 0.73, 0.78, 0.67, 0.78 | 1.04, 0.98, 0.80, 0.92 |
| Lowest on the top of the box, 0.4 to 1.0 s (kPa) | −0.01 | 0.00 | −0.00 | −0.40 | −0.04 | |

(The peaks are those of the first blow, when the water hits the front of the box and is thrown up along it.)

* **Release and front.** The water is at the two probes before the box within 0.024 s of the measured times and behind the box within 0.053 s, and the
  reservoir's level H4 stays within 21 mm of the measurement for the first 2.5 s. With thin cells on the floor the front is at H2 at 0.407 s, measured 0.406.
  On 80 mm without them it is 0.024 s early: a layer of water a few centimetres deep lies in one cell there, and the floor's friction holds back less of it than it should.
* **The first blow** on the lowest sensors grows with the grid: P1 78, 85 and 119 % of the measured peak, P2 73, 90 and 105 %. P3 gives
  68 to 76 % and P4, 2 cm under the box's top edge, 38 to 54 %. The measured peak there is a very short blow, when
  the water hits the sensor on its way up; cells of 3 to 8 cm smear it (Kleefsman used about
  14 mm). The missing opening of the door and the air are the other candidates. Thin cells lift the two highest sensors, to 83 and 60 %.
* **A pool in front of the box.** 0.2 s after the blow the pressure up the front falls off about as in still water in the
  experiment (1.05 kPa from P1 to P4; still water 1.18). A pool of slow water stands there: the floor has slowed down the lowest of the
  stream, that comes to rest in front of the box, and the rest goes over it. This layer is a few millimetres to two centimetres thick and has
  no room in the cells of the first two runs. There the stream turns up along the box itself, and the pressure falls off 1.4 and 1.9 times as
  fast as in still water. With thin cells on the floor and a turbulence model the pool is there: P1 less P4 is 0.92 kPa from 0.5 to 0.6 s, measured 1.43, and from 0.8 to
  1.2 s the front carries 1.05, 1.11, 0.93 and 1.00 times what was measured (P1 to P4). Between 0.6 and 0.7 s it is 0.43 kPa, less than half of the measured: the eddy in the pool is
  stronger than it was. With thin cells on the box as well it is stronger still (0.85 and 0.10 kPa). The dam break in two dimensions
  shows the same (test `the_floor_makes_a_pool_in_front_of_the_box`): on 40 mm cells the pressure falls off 1.7 times as fast as in still water, with 4 mm cells along the floor and the box
  0.1 times. Without a turbulence model the first cell has to be 1 to 2 mm. Up to 0.14.0 coarse cells made a pool too, by an error: the scheme took the floor's own speed for the
  slope of the flow in the cells on it, which held back the water there as a thick layer would.
* **After the blow** the front of the box carries about what was measured, except with thin cells on the box too, where it carries 22 to 33 % less from 0.8 to 1.2 s. The mean pressure over the measured one (P1 to P4) is 1.13, 1.18, 0.94 and 0.95 at 0.8 to 1.2 s and
  0.88, 0.98, 1.02 and 1.10 at 1.5 to 2.5 s on 80 mm; 1.03, 1.14, 0.90 and 0.89 at 0.8 to 1.2 s on 50 mm; 0.73, 0.78, 0.67 and 0.78 and 0.91, 0.99, 1.03 and 1.07 with thin cells on the floor and the box;
  1.04, 0.98, 0.80 and 0.92, and 0.92, 0.96, 0.84 and 0.82 on 30 mm.
* **On the top of the box** the sensors read nothing in the experiment for the first second: the water shoots up the front and leaves the top dry. On 80 and 50 mm the water
  that passes does not suck at it, with thin cells on the floor only it sucks at it with up to 0.40 kPa (over 20 ms), and with thin
  cells on the box too with up to 0.04 kPa. (0.14.0 sucks with up to 0.31 kPa with the same thin cells.) The peaks before 2 s are 1.94, 1.88, 1.92 and 2.06 kPa (P5 to P8) on 80 mm and 2.46, 2.29, 2.09 and 1.92 with thin cells on the box, against
  1.92, 1.81, 1.81 and 1.95 measured. 0.14.0 on 30 mm gave 3.1, 3.9, 3.5 and 2.9.
* **The level at H2** follows the measured one after the front: 0.185 m on 80 mm between 1.0 and 1.2 s, 0.187 on 50 mm, 0.211 with thin cells on the floor and 0.223 with them on the box
  too, measured 0.188. When the wave comes back from the wall it reaches 0.411 m on 80 mm at 1.84 s, 0.356 m at 2.25 s with thin cells, and 0.359 m on 30 mm, where 0.340 m
  was measured at 1.79 s.
* **Up to 0.14.0**, the same grids and walls gave: water at H2 at 0.417 s on 80 mm, P1 to P4 6.8, 5.8, 5.0 and 4.5 kPa there and 8.1, 7.3, 5.2 and 3.9 on 50 mm.
  The error at the floor made the pool there, so the two highest sensors were nearer the measurement on coarse cells than they are now.
* **Walls that the water slides along** (`--slip`) make the runs worse in timing: with 0.14.0 on 30 mm the water reaches H3 at 0.861 s, 0.07 s early, and
  P1 to P4 are 111, 99, 67 and 49 % of the measured peaks.
* **The sensors** read the faces within 1.5 cells on their own side of the box. (The first runs took all faces that near, so
  P4 was pulled down by dry faces on the top and P5 to P8 were pushed up by the front's.)
* The water's volume is kept to one part in 10¹² or better over the runs. The jet that rises in front of the box leaves through the
  open top plane at 1 m, about 0.1 % of the water by 0.7 s; the monitor counts that as outflow.

What is not yet done: the 30 mm run with the solver after 0.14.0 and past 2.5 s, a grid finer than 30 mm, thin cells on finer grids,
the force on the box (measured by MARIN, but the file has no force column) and the opening of the door. The example runs its steps on the GPU with `--gpu`
(`--features gpu`, 64-bit numbers, the outputs every millisecond); on lavapipe it follows the CPU
(P1 3.92 against 3.95 kPa at 0.42 s). On the 4070 Ti (through WSL, Vulkan over D3D12) a step takes
0.2 s at 73 000 cells and 0.9 s at 974 000 cells.

## Test

`cargo test -p fluidcraft-fv --release --test vof_kleefsman -- --nocapture` (standard tier, about
4 minutes): the 80 mm grid to 0.7 s (`kleefsman_dambreak_box_80mm`), and the dam break in two dimensions with and without thin cells along the floor and the box
(`the_floor_makes_a_pool_in_front_of_the_box`). Gates in `tolerances.toml`.
