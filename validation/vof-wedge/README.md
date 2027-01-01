# VAL-06: constant-speed water entry of a 30° wedge, Zhao & Faltinsen (1993) (L1)

A 2D wedge with 30° deadrise enters calm water at constant speed V = 1 m/s, without gravity.
The computation runs in the wedge's frame: the wedge is fixed, the water flows up at V
through the bottom, the far side is a slip wall and the top beyond the wedge is open to the
atmosphere. The flow is then the same as for a wedge falling at V into still water, and the
pressure on the wedge is self-similar in η = z/(V t) − 1 (z above the apex).

Compared quantities: the peak of the time-averaged pressure coefficient Cp = p/(½ρV²) along the
wedge, averaged in η over the second half of the run (t = 0.02–0.04 s), its position, and the
vertical force of the averaged profile on the whole wedge, F/(ρV³t).
The similarity solution has Cp_max = 6.927 at η = 0.4243 and a force of 14.139 (`reference.csv`). The instantaneous
peak swings by about ±20 % as the jet root crosses cell faces; the averaged profile does not.

Tolerance (brief): Cp_max within 10 % on a three-grid family, and the force too; η_max within 0.1; water volume
error below 1e-9.

Mesh: n × n graded cells (grading 3 along the wedge towards the apex, 0.3 across, so the cells
next to the wedge are not much thinner than they are long). With thinner cells there (grading 0.1
across, `GY=0.1`) the peak is within 2.1 % on all three grids. (Until 2026-12-30 this page said that they
over-predict the peak by up to 11 %. That was an older version: 0.14.0 gives the same as today.)

Run: `cargo test -p fluidcraft-fv --release --test vof_wedge -- --nocapture` (60 × 60, about
30 s); `VOF_SURVEY=1` runs 60, 90 and 120; `GRID`, `GX`, `GY` and `ICO` (the interface Courant number, 0.25) change the set-up. Results: VALIDATION.md.
