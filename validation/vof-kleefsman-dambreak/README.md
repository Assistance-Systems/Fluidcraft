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
h/2 round the box, laminar, no-slip tank walls (`--slip` for free slip), open top, no door model):

```text
cargo run --release -p fluidcraft-fv --example dambreak_box -- --h 0.05 --t-end 3 --out out
# on the GPU: add --features gpu after -p fluidcraft-fv, and --gpu after the --
python3 scripts/plot_kleefsman_dambreak.py out/history_h50.0.csv
```

`results/kleefsman-dambreak/` has the two runs: h = 80 mm (27 700 cells, 3 s, about 20 minutes on
4 cores) and h = 50 mm (89 500 cells, stopped at 1.23 s, 40 minutes for that part). The h = 30 mm run
(973 600 cells, 14 200 steps to 2.5 s, 3.5 hours with `--gpu` on an RTX 4070 Ti) was run on the
author's PC; its numbers are in the table, its history file (2 226 rows) is not in the repository.

## Result (status: partial)

**With the correction at walls.** All the numbers below are from the solver of 0.14.0. After it, the cells beside a wall
get the whole of the push from the wall (VALIDATION.md, "Beside walls, and where faces turn"). The test's run
(80 mm, no-slip walls, to 0.7 s) then gives, with 0.14.0's in brackets and the measurement last: water at H2 at 0.400 s
(0.417), 0.406; H4 below 0.40 m at 0.584 s (0.584), 0.585; P1 7.0 kPa (6.8), 9.9; P2 5.7 (5.8), 7.6; P3 4.9 (5.0), 6.3; P4
4.4 (4.5), 6.9. The other runs have not been made again.

**Walls.** The tables below are with free-slip tank walls. The example now defaults to no-slip walls
(the tank walls have friction in the experiment; `--slip` gives the old setting), which raises the
peaks on the box in the cases run: peaks in kPa, slip to no-slip, measured in brackets, 20 ms mean.
80 mm (to 0.75 s): P1 6.1 to 6.8 (9.9), P2 5.0 to 5.7 (7.6), P3 4.0 to 5.0 (6.3), P4 3.3 to 4.5
(6.9). 50 mm (to 0.73 s): P1 9.6 to **8.1**, P2 6.8 to 7.3, P3 4.3 to 5.2, P4 2.5 to 3.9. So P3 and
P4 improve (P4 reaches 57 to 65 % of the measured peak) but P1 gets worse on the 50 mm grid
(97 % to 82 % of the measurement), and the water reaches H2 0.011 s later on 80 mm (0.417 s against
0.406).

30 mm with no-slip walls (974 000 cells, 14 130 steps to 2.5 s, 3 h 26 min on the GPU, 20 ms mean,
t < 2 s): P1 to P4 peaks 11.76, 8.02, 4.55, 3.30 kPa, that is 119, 105, 72 and 48 % of the measured
peaks (free-slip: 111, 99, 67, 49 %). The mean pressure over 0.8 to 1.2 s is 1.04, 0.98, 0.80, 0.92 of
the measured, and 0.92, 0.96, 0.84, 0.82 over 1.5 to 2.5 s. H3 arrives at 0.935 s (measured 0.933;
free-slip 0.861), H2 at 0.396 s (0.406), the reservoir H4 falls below 0.40 m at 0.607 s (0.585), and
the H2 peak at 2 s is 0.359 m against 0.333. The top sensors P5 to P8 are 3.1, 3.9, 3.5 and 2.9 kPa
against 1.9, 1.8, 1.8 and 1.95 measured. So friction brings the wave timing and the mean pressure on
the box in line with the measurement, but the highest front sensor's peak stays at about half of the
measured one at every grid (3.3, 2.6 to 3.9, 3.3 kPa), so its remainder is not the walls and not the
grid; the candidates are the missing door opening, air and the laminar model.

| | measured | h = 80 mm | h = 50 mm | h = 30 mm |
|---|---|---|---|---|
| H1 above 50 mm (s) | 0.250 | 0.255 | 0.258 | 0.256 |
| H2 above 50 mm (s) | 0.406 | 0.408 | 0.397 | 0.398 |
| H3 above 50 mm (s) | 0.933 | 0.993 | 0.952 | 0.861 |
| H4 below 0.40 m (s) | 0.585 | 0.583 | 0.599 | 0.607 |
| P1 peak, 20 ms mean (kPa) | 9.86 | 6.13 | 9.61 | 10.94 |
| P2 peak (kPa) | 7.62 | 5.01 | 6.78 | 7.52 |
| P3 peak (kPa) | 6.32 | 4.02 | 4.29 | 4.26 |
| P4 peak (kPa) | 6.89 | 3.26 | 2.55 | 3.38 |

* **Sensor read-out fixed (2026-12-20).** The first runs averaged all box faces within 1.5 cells of
  a sensor, also faces on the other side of the box, so P4 (2 cm under the top edge) was pulled down
  by dry top faces and P5-P8 were pulled up by front faces. The example now uses only faces on the
  sensor's own side. 80 and 50 mm columns are re-run with this (80 mm: 20 ms mean, t < 1.4 s; 50 mm:
  t < 0.74 s); the 30 mm column was re-run with it too (974 000 cells, 13 340 steps to 2.5 s, 3 h 20 min on the GPU). The change alone
  lifts P3 by 19 to 33 % and P4 by 80 to 105 %, but P4 is still 37 to 47 % of the measured peak, so
  it is not the whole explanation. On the top sensors the 80 mm peaks (t < 1.4 s) are now 0.85 to
  0.91 kPa against 0.79 to 0.88 measured.
* The release and the front are right on both grids: the water arrives at the four probes within
  0.01 s (H3 within 0.06 s on 80 mm, 0.02 s on 50 mm), and the reservoir level H4 follows the
  measurement to 0.01 m for the first 2.5 s.
* The peak pressure on the front of the box is the lowest sensor's: 77 % of the measurement on the
  80 mm grid and 97 % on the 50 mm grid, so it converges toward the measured value. P2 goes from
  65 % to 89 %.
* The sensors higher on the front (P3, P4) read 25 to 60 % of the measured peak on both grids,
  and the peak does not converge on these two grids. The measured peak is a very short blow when
  the water hits the sensor and is thrown up the front of the box; a laminar, sharp-interface
  computation with 5 cm cells smears it (Kleefsman used about 14 mm cells; 30 mm below). Later the front sensors agree (80 mm grid, ratio of the mean
  pressure, computed over measured): P1 and P2 1.13 and 1.01 at 0.8 to 1.2 s, 0.88 and 0.92 at
  1.5 to 2.5 s; P3 and P4 0.64 and 0.48 at 0.8 to 1.2 s, 0.91 and 0.95 at 1.5 to 2.5 s.
* h = 30 mm (up to 2 s): P1 and P2 are 111 % and 99 % of the measured peak, P3 and P4 67 % and
  49 %. The mean pressure, as a ratio to measured, is 1.24, 1.27, 0.92, 0.81 for P1 to P4 over 0.8
  to 1.2 s, and 0.95, 1.00, 0.94, 0.93 over 1.5 to 2.5 s. P3 improves with the grid (4.0, 4.3,
  4.3 kPa) but P4 stays about half the measured peak (3.3, 2.6, 3.4 kPa); the cause is not found
  (a short blow the laminar sharp-interface solution still smears, the missing door opening, or
  air). H3 arrives 0.07 s early (0.861 against 0.933 s), the reservoir level drops 0.02 s late,
  and the peak of H2 at 2 s is 0.303 m against 0.333 (80 mm: 0.376).
* On the top of the box (P5–P8, to 2 s, 30 mm grid) the 20 ms mean peaks are 2.8, 2.5, 2.9 and
  3.2 kPa against 1.9, 1.8, 1.8 and 1.95 measured (+30 to +65 %); they occur late (after 1 s),
  while up to 1.4 s the 80 mm peaks agree with the measurement. Not understood.
* The 80 mm water height at H2 follows the measured rise (mean level between 1.0 and 1.2 s: 0.185 m
  against 0.188, 50 mm 0.191) but the peak at 2 s is 0.376 m against 0.333 m measured.
* The solver's volume monitor stays below 1e-13 over the run. The jet that rises in front of the box
  leaves through the open top plane at 1 m, about 0.1 % of the water by 0.7 s; the monitor counts
  that as outflow.

What is not yet done: the 50 mm run to the end, the 30 mm run past 2.5 s, a grid finer than 30 mm,
the force on the box (measured by MARIN, but the file has no force column),
a turbulence-model or door-opening comparison. The example runs its steps on the GPU with `--gpu`
(`--features gpu`, 64-bit numbers, the outputs every millisecond); on lavapipe it follows the CPU
(P1 3.92 against 3.95 kPa at 0.42 s). On the 4070 Ti (through WSL, Vulkan over D3D12) a step takes
0.2 s at 73 000 cells and 0.9 s at 974 000 cells.

## Test

`cargo test -p fluidcraft-fv --release --test vof_kleefsman -- --nocapture` (standard tier, about
4 minutes): the 80 mm grid to 0.7 s, gates in `tolerances.toml`.
