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
h/2 round the box, laminar, free-slip tank walls, open top, no door model):

```text
cargo run --release -p fluidcraft-fv --example dambreak_box -- --h 0.05 --t-end 3 --out out
# on the GPU: add --features gpu after -p fluidcraft-fv, and --gpu after the --
python3 scripts/plot_kleefsman_dambreak.py out/history_h50.0.csv
```

`results/kleefsman-dambreak/` has the two runs: h = 80 mm (27 700 cells, 3 s, about 20 minutes on
4 cores) and h = 50 mm (89 500 cells, stopped at 1.23 s, 40 minutes for that part).

## Result (status: partial)

| | measured | h = 80 mm | h = 50 mm |
|---|---|---|---|
| H1 above 50 mm (s) | 0.250 | 0.255 | 0.258 |
| H2 above 50 mm (s) | 0.406 | 0.408 | 0.397 |
| H3 above 50 mm (s) | 0.933 | 0.993 | 0.952 |
| H4 below 0.40 m (s) | 0.585 | 0.583 | 0.599 |
| P1 peak, 20 ms mean (kPa) | 9.86 | 7.57 | 9.54 |
| P2 peak (kPa) | 7.62 | 4.93 | 6.78 |
| P3 peak (kPa) | 6.32 | 3.01 | 3.61 |
| P4 peak (kPa) | 6.89 | 2.13 | 1.74 |

* The release and the front are right on both grids: the water arrives at the four probes within
  0.01 s (H3 within 0.06 s on 80 mm, 0.02 s on 50 mm), and the reservoir level H4 follows the
  measurement to 0.01 m for the first 2.5 s.
* The peak pressure on the front of the box is the lowest sensor's: 77 % of the measurement on the
  80 mm grid and 97 % on the 50 mm grid, so it converges toward the measured value. P2 goes from
  65 % to 89 %.
* The sensors higher on the front (P3, P4) read 25 to 60 % of the measured peak on both grids,
  and the peak does not converge on these two grids. The measured peak is a very short blow when
  the water hits the sensor and is thrown up the front of the box; a laminar, sharp-interface
  computation with 5 cm cells smears it (Kleefsman used about 14 mm cells; a finer grid is the
  first thing to try, not yet run). Later the front sensors agree (80 mm grid, ratio of the mean
  pressure, computed over measured): P1 and P2 1.13 and 1.01 at 0.8 to 1.2 s, 0.88 and 0.92 at
  1.5 to 2.5 s; P3 and P4 0.64 and 0.48 at 0.8 to 1.2 s, 0.91 and 0.95 at 1.5 to 2.5 s.
* On the top of the box (P5–P8, 80 mm grid only, to 2 s) the peaks are 8 to 28 % above the
  measurement, and the shape of the curve follows it.
* The 80 mm water height at H2 follows the measured rise (mean level between 1.0 and 1.2 s: 0.185 m
  against 0.188, 50 mm 0.191) but the peak at 2 s is 0.376 m against 0.333 m measured.
* The solver's volume monitor stays below 1e-13 over the run. The jet that rises in front of the box
  leaves through the open top plane at 1 m, about 0.1 % of the water by 0.7 s; the monitor counts
  that as outflow.

What is not yet done: the 50 mm run to the end, a finer grid than 50 mm (the cloud runs here are
too slow: 90 000 cells need about 1 s of computing per step, and the step falls below 0.3 ms when
the water splashes), the force on the box (measured by MARIN, but the file has no force column),
a turbulence-model or door-opening comparison. The example runs its steps on the GPU with `--gpu`
(`--features gpu`, 64-bit numbers, the outputs every millisecond); on lavapipe it follows the CPU
(P1 3.92 against 3.95 kPa at 0.42 s), the speed on the 4070 Ti is not measured yet.

## Test

`cargo test -p fluidcraft-fv --release --test vof_kleefsman -- --nocapture` (standard tier, about
4 minutes): the 80 mm grid to 0.7 s, gates in `tolerances.toml`.
