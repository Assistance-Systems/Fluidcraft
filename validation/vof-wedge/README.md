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

Tolerance (brief): Cp_max within 10 % on a three-grid family, the force within 5 %; η_max within 0.1; water volume
error below 1e-9.

Mesh: n × n graded cells (grading 3 along the wedge towards the apex, 0.3 across, so the cells
next to the wedge are not much thinner than they are long). With thinner cells there (grading 0.1
across, `GY=0.1`) the peak is up to 2 % higher on the same grid (−8.4, −6.4 and −3.1 % on 60, 90 and 120) and the
force the same within 1 %.

The family starts at 90 × 90. On 60 × 60 cells the peak is 12 % low, and the force 1 % high like on the
others. Up to 0.14.0 the peak was 6 % low there and the force 4 to 6 % high on every grid: the last cell of water got half of its
push from the pressure (VALIDATION.md, "The face between water and air").

Run: `cargo test -p fluidcraft-fv --release --test vof_wedge -- --nocapture` (90 × 90, about
30 s); `VOF_SURVEY=1` runs 90, 120 and 180; `GRID`, `GX`, `GY` and `ICO` (the interface Courant number, 0.25) change the set-up. Results: VALIDATION.md.
