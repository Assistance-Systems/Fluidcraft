# TalTech wedge free-fall slamming, 2D sections (`vof-taltech-wedge`)

A 3D aluminium wedge, 1.5 m long and 0.94 m wide, dropped on guide rails into calm water at the
TalTech towing tank. Its deadrise varies linearly from 20° at one end to 30° at the other, and its
bottom has a chine with vertical sides above it, like a lifeboat's. This is the open model test
chosen for the free-fall lifeboat (step L2 of the ladder after the wedge drop, VAL-08). This
case has 2D sections at the two pressure lines and the whole wedge in 3D, with the measured
speed and in free fall.

![TalTech wedge: 2D sections against the drop test](../../results/taltech-wedge/taltech_wedge.png)

## Reference data

From the TalTech data repository, doi [10.48726/j0mys-2dr75](https://data.taltech.ee/records/j0mys-2dr75),
licence CC BY 4.0, described in Data in Brief 56 (2024) 110818
([PMC11378083](https://pmc.ncbi.nlm.nih.gov/articles/PMC11378083/)). Masses 55 kg (m1) and
82.5 kg (m2), drop heights 25–200 cm, fresh water at 17 °C (998.77 kg/m³). Pressure sensors
(PCB CA102B18, 8.6 mm face, kPa) on two transverse lines 500 mm apart: section A-A at 27°
deadrise (P1–P4) and B-B at 23.5° (P5–P8), 83.3 mm apart along the bottom from the keel, on the
stiffened and the unstiffened bottom. The section angles and the bottom shape (straight sections,
chine 469.8 mm from the keel, its height growing linearly from 171 to 271 mm) were checked
against the IGES geometry in the dataset.

`scripts/extract_taltech_wedge.py` writes from the dataset:

- `reference.csv`: the dataset's peak pressure per sensor, drop height and mass.
- `run_<mass>_H<cm>.csv`: per drop, every 0.1 ms from 2 ms before to 60 ms after impact, the
  drop speed (from the IMU, down positive) and the pressure at P1–P8 on both bottoms. The
  recorders have separate clocks: impact is set from the IMU (first sample above 1 g), and
  each pressure recorder is aligned on P1 crossing 1 kPa, shifted back by the time a Wagner
  wetted width takes to reach P1 at the impact speed. The pressure timing is therefore known
  to about 2 ms; intervals between sensors are exact.

The 1 m drop of the 55 kg wedge hits the water at 4.02 m/s (free fall would give 4.43 m/s; the
rails take the rest) and is slowed to 2.5 m/s within 20 ms; the peak deceleration is 11 g.

## Set-up

As VAL-08: a half model, earth frame, the whole 2D mesh moved down along the measured drop
speed into water at rest. Bottom out to the chine 0.4698 m from the keel, vertical side above
it, air up to an open top 0.7 m above the keel. The water goes twelve half-breadths of the wedge, about 5 m, to the side and
down (1.4 m up to 0.14.0, where it had to rise in a narrow tank), slip walls, no gravity. 40, 60 or 80 cells along the bottom. The sensor pressure is the mean over the
sensing face; peaks are taken from a 0.25 ms running mean (the computed wall pressure carries
cell noise; the sensors were low-pass filtered). For the total force, sections at 20°, 25° and
30° are combined with Simpson's rule over the 1.5 m length.

## Results (55 kg, 1 m drop)

Peak pressure, computed over measured (mean of both bottoms):

| Cells along the bottom | P1 | P2 | P3 | P4 | P5 | P6 | P7 | P8 |
|---|---|---|---|---|---|---|---|---|
| 40 | 0.75 | 1.03 | 1.70 | 2.4 | 0.86 | 1.29 | 2.18 | 2.7 |
| 60 | 0.83 | 1.06 | 1.71 | 2.6 | 0.96 | 1.40 | 2.36 | 3.3 |
| 80 | 0.87 | 1.15 | 1.84 | 2.8 | 1.03 | 1.56 | 2.65 | 3.4 |
| Measured (kPa) | 57.1 | 30.6 | 10.4 | 4.2 | 66.8 | 35.6 | 13.5 | 6.2 |

- **Next to the keel** (P1, P5) the 2D section comes up to the measured peak as the cells get smaller: 0.87 and 1.03 of it on
  80 cells. The interval between the peaks at P1 and P2 (P5 and P6) is 8.0 ms (6.4 ms) on 80 cells
  computed against 7.9 ms (6.9 ms) measured, so the wetted width grows at about the right rate.
- **Farther out** the 2D section is too high, increasingly so: 1.15 to 1.56 × at 167 mm on 80 cells, up to 3.4 ×
  at 333 mm. (Up to 0.14.0, whose tank was 1.4 m to the side and deep, it was 1.2 to 1.6 × and up to 5 ×.) The measured pressure falls off
  much faster than any 2D flow can make it: the water also escapes along the 1.5 m length and
  round the ends, which a section cannot do.
- **Total force**: the 2D strips (60 cells) give 15.9 kN at 9.7 ms, or 14.6 kN with a mean over 1 ms instead of
  0.25; the drop's IMU gives m (a + g) = 6.6 kN
  at 17 ms. The 3D relief is a factor of about 2.4 on the whole wedge.

## 3D free fall (`fv/examples/taltech_wedge.rs`)

![TalTech wedge in 3D against the drop test](../../results/taltech-wedge/3d/taltech_wedge_3d.png)

These runs are from a version before 0.13.0 and have not been made again; the sections in the table below are from the same
version, so that the two can be compared.

The whole wedge on an octree mesh (half model, centre plane as symmetry), 12.5 mm cells on the
bottom and in the spray region (365 000 cells), moving down with the wedge into water at rest,
no gravity in the flow. The bottom is built from the dimensions checked against the IGES model.
The keel starts two cells above the water: started touching it at full speed, the first
pressure solution is an impulsive start of several MN. Two motions:

- **Measured speed**: the mesh follows the IMU speed, as the 2D sections.
- **Free fall**: 6-DOF heave with implicit coupling, 55 kg, released at the impact speed, no
  rail friction (`--free 55`).

| 55 kg, 1 m drop | P1 | P2 | P5 | P6 | Peak force | Impulse 0–30 ms | Speed at 30 ms |
|---|---|---|---|---|---|---|---|
| 2D sections, 80 cells | 1.04 | 1.45 | 1.11 | 1.80 | 16.6 kN (strips) | | |
| 3D, measured speed, 25 mm | 0.62 | 0.85 | 0.68 | 1.15 | 13.0 kN | 200 N s | (1.86 m/s) |
| 3D, measured speed, 12.5 mm | 0.72 | 0.87 | 0.78 | 1.12 | 12.6 kN | 201 N s | (1.86 m/s) |
| 3D, free fall 55 kg, 12.5 mm | 0.53 | 0.50 | 0.59 | 0.69 | 8.3 kN | 145 N s | 1.66 m/s |
| Measured | 57.1 kPa | 30.6 kPa | 66.8 kPa | 35.6 kPa | 6.5 kN | 135 N s | 1.86 m/s |

(pressure: computed peak over measured; force and impulse: the fluid's vertical load, measured
as m (a + g) with m = 55 kg. The 3D runs and the sections beside them are from a version before 0.13.0 and have not been
made again; today's sections are in the table above.)

- **3D relief.** Farther from the keel the 3D pressure is far below the 2D one (P6 1.12 against
  1.80) and the peak force falls from 16.6 to 12.6 kN: the water escapes along the length and
  round the ends.
- **The force and the mass do not add up.** With the measured speed the computed impulse over
  the first 30 ms is 201 N s on both grids, against 135 N s from 55 kg × the measured change of
  speed. The 82.5 kg drop gives the same picture (25 mm, measured speed): 251 N s against
  194 N s. Both are matched by a moving mass about 25 kg above the stated one (81.6 and
  107 kg), the same for both drops. A part of the rig that falls with the wedge would do that.
  The article gives the masses "including all sensors, screws, welding, and the top frame"; the
  wedge runs on two HepcoMotion linear guide rails, and it does not say whether the carriages
  on the rails are in the stated mass, nor anything on rail friction. It also gives the heavier
  wedge as 82.5 kg in the text and Table 2 but 85.5 kg in Table 4. The speed is the IMU
  acceleration (XSens MTi-300 on the keel, logged on a separate laptop; rate and filter not
  stated) integrated over time, so an offset or a filter lag in it also enters. Open: the
  falling mass with the carriages, from the authors (Part I, Ocean Eng. 2023,
  doi 10.1016/j.oceaneng.2023.114510). With the stated 55 kg the free
  fall slows faster than measured (1.66 against 1.86 m/s at 30 ms), so its pressures are lower.
- **The pressure next to the keel** is 0.72–0.87 × measured with the measured speed on 12.5 mm
  cells and still rises with the grid (0.62 on 25 mm). The sensor is 8.6 mm across; the
  computed value is the mean of the faces within 19 mm.
- **Outer sensors.** The measured P3, P4, P7 and P8 peaks come 40–60 ms after impact and are
  below 2 kPa before 30 ms; the 3D run wets them earlier (P3 at 26 ms, P7 at 19 ms). Open: the
  measured wetting slows down much more than the computed one, although the speed is the same.

Status: **partial**. The 2D sections give the local slamming pressure next to the keel; the 3D
run gives the relief along the length, which a 2D model cannot. The total load agrees with the
drop test once the falling mass is about 25 kg above the stated one; until the rig mass is
confirmed, and the outer sensors and the keel pressure on finer cells are understood, the case
stays partial. The gates hold the 2D 40-cell level at P1 and P5 (tolerances.toml).

## Run

`cargo test -p fluidcraft-fv --release --test vof_wedge taltech_wedge_sections -- --nocapture`
(40 cells, both sections, about 2 minutes). `GRID=<n>` sets the cells, `TEND=<s>` the end time,
`RUNS=m1_H050,m2_H100` other drops, `VOF_WRITE=<folder>` writes the histories. The strip force:
`cargo test -p fluidcraft-fv --release --test vof_wedge taltech_strip -- --ignored --nocapture`
(`RUN=`, `GRID=`). `python3 scripts/plot_reference_cases.py` draws the figures. The 3D run:
`cargo run --release -p fluidcraft-fv --example taltech_wedge -- --h 0.0125 [--free 55] [--run m2_H100]`
(12.5 mm: about 7 h with the measured speed and 11 h in free fall on a 32-thread desktop; 25 mm:
30 minutes). The histories are in `results/taltech-wedge/3d/`.

## Sources

- TalTech wedge slamming dataset, doi 10.48726/j0mys-2dr75, CC BY 4.0.
- Experimental dataset on aluminium wedge slamming: measurements of acceleration, pressure,
  strain, and video data, Data in Brief 56 (2024) 110818, doi 10.1016/j.dib.2024.110818.
