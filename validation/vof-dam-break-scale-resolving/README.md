# vof-dam-break-scale-resolving: dam break (Martin & Moyce 1952) with the scale-resolving models on

The collapsing water column of [VAL-05c](../vof-dam-break/README.md) (a column a wide and 2a high, a = 2¼ in. = 0.05715 m,
n² = 2, on a dry floor in a tank open at the top) run with each of the scale-resolving models of the free-surface solver on:
SST-DES, SST-DDES, SST-IDDES, LES (WALE and Smagorinsky), SST-SAS, and SST-IDDES with the damping at the interface (B = 10 and 10000). It is the
benchmark with numbers of the row "Free-surface DES, DDES, IDDES, LES, SAS and interface damping" in the wave-10 table of
VALIDATION.md: until it, the free-surface models had an exact case (the decaying standing wave) and closed-box smoke tests, and no
comparison with a measurement.

The measured record is the one of the laminar case and is read from there, not copied: the surge front Z = x/a against
T = t √(2g/a) (Martin & Moyce 1952, Table 2, `../vof-dam-break/reference.csv`) and the residual column height at the wall
H = h/(2a) against τ = t √(g/a) (Table 6, `../vof-dam-break/reference_height.csv`). The comparison is the laminar case's, to the
letter: the computed time is shifted so the front passes Z = 1.44 at T = 1.19, then the largest relative error of Z over the
record from T = 1.19 to 3.4; the column height is shifted to pass H = 0.67 at the recorded τ and compared at the records with
H ≥ 0.2.

## What it shows, and what it does not

A model that is switched on must keep a measured free-surface flow where it was measured, and it must be on. The first is the
comparison above; the second is checked in the same run: the eddy viscosity in the water has to rise above 2 ν and stay below
1e-2 m²/s. The water volume has to be kept to round-off.

It does **not** show that the models represent the turbulence of a free-surface flow well. The front of a dam break is carried by
gravity and inertia, and the eddy viscosities the models give here (27 to 69 times that of water, 3e-5 to 7e-5 m²/s, at the largest
cell and instant) act over a time (a²/ν_t, about a minute) that is far longer than the flow's (T = 3.4 is 0.18 s), so the front moves by 0.6
to 0.8 percentage points between the laminar run and any model. The mesh is one cell thick (2D), where a large-eddy simulation has
no third direction to resolve. So this is a check of the coupling of the models with the interface, the wall treatment and the
time stepping against a measurement, not a test of three-dimensional turbulence (that is the single-phase channel and the isotropic
decay, which have no free surface) nor of what the models do at a breaking or air-entraining surface (a hydraulic jump, a plunging
breaker: the cases `vof-des-hydraulic-jump` and `vof-les-plunging-breaker`, whose measurements are in figures and have no open table).
The status is therefore **partial**.

## Set-up

Tank 6a long and 2.5a high, open at the top (atmosphere), no-slip walls, uniform square cells, 16 per a (96 × 40, one cell thick), no
surface tension, g = 9.81 m/s². Implicit Euler, PISO, flow Courant number 0.5, interface Courant number 0.25, time step at most 1 ms
(about 300 steps to T = 3.4). The models use the all-y+ wall treatment; those with transport equations (SST, SAS) start from a weak
turbulence (speed √(2ga), intensity 2 %, viscosity ratio 10), because the water at rest has none to start from; LES takes its eddy viscosity
from the resolved field. The hybrid convection of a DES uses the column's height over its fall speed, 0.1 s, as its time scale. The interface damping is the
one of Egorov (2004), with B = 10 (the usual value, the standing-wave case's) and with 10000 (a thousand times it, the value the closed-box tests use to make the effect plain).

## Acceptance (tolerances.toml)

| Metric | Gate |
|---|---|
| Front Z at the measured T, 1.19 ≤ T ≤ 3.4, after the shift | within 5.5 % (the laminar run within 5 %, as in VAL-05c) |
| Front error against the laminar run's | at most 1.5 percentage points more |
| Time shift | below 0.5 |
| Column height H at the records with H ≥ 0.2, after the shift | within 0.08 of the initial height |
| Largest eddy viscosity in the water | above 2 ν (the model is on) and below 1e-2 m²/s |
| Water volume balance | 1e-9 |

## Results (16 cells per a, release build, 2026-12-30)

| Run | Largest front error | Time shift | Column height, largest deviation | Largest ν_t / ν in the water | Steps |
|---|---|---|---|---|---|
| no model (VAL-05c) | 4.11 % | 0.291 | 0.036 | 0 | 327 |
| SST-DES | 4.76 % | 0.288 | 0.035 | 39.6 | 317 |
| SST-DDES | 4.76 % | 0.288 | 0.034 | 47.4 | 316 |
| SST-IDDES | 4.77 % | 0.288 | 0.034 | 37.9 | 318 |
| LES, WALE | 4.77 % | 0.291 | 0.023 | 37.5 | 308 |
| LES, Smagorinsky | 4.78 % | 0.291 | 0.023 | 68.9 | 304 |
| SST-SAS | 4.86 % | 0.291 | 0.022 | 34.9 | 307 |
| SST-IDDES with interface damping, B = 10 | 4.75 % | 0.288 | 0.035 | 26.7 | 318 |
| SST-IDDES with interface damping, B = 10000 | 4.77 % | 0.288 | 0.036 | 26.7 | 318 |

The water volume changes by 8e-15 to 1.0e-14 in every run. Every model gives a front 0.6 to 0.8 points further from the record than the
laminar run does (4.8 to 4.9 % against 4.1 %); the three DES variants and both damping factors agree to 0.02 point. The two LES
models and SAS leave the column height 0.022 to 0.023 from the record (the laminar run 0.036). The damping lowers the largest eddy viscosity in
the water from 37.9 ν (SST-IDDES) to 26.7 ν and changes nothing else that shows at this resolution. Why the models move the front
the way they do was not looked into.

## Known limitations

* Weak sensitivity: see above. A model with a wrong eddy viscosity of a factor of two would pass.
* 2D, one cell thick; no surface tension; the release in the experiment was not instantaneous (a paper diaphragm), which shows as the time
  shift of 0.29 and makes the start of the record the least reliable part (the same as VAL-05c).
* One grid (16 cells per a), the quick tier of the laminar case; the 8, 16 and 32 family and the long tank of VAL-05c were not run with the models.
* Spalart–Allmaras DES is not in the run (its eddy viscosity in the water, with a 2 % start, is not comparable to the SST ones; it is in the closed-box tests).

## Run

`cargo test -p fluidcraft-fv --release --test vof_dam_break_scale -- --nocapture` (laminar, SST-IDDES, LES WALE and SST-IDDES with damping B = 10, about 50 s);
add `--include-ignored` for all eight runs of the table (about 2 minutes).

## Sources

J. C. Martin and W. J. Moyce (1952), Part IV. An experimental study of the collapse of liquid columns on a rigid horizontal plane,
Phil. Trans. R. Soc. A 244, 312–324, Tables 2 and 6. Y. Egorov (2004), Contribution to the validation of CFD for two-phase flows, ANSYS CFX validation
report (the damping source, as quoted by Fan & Anglart 2019). The models are those of `docs/models/free-surface-des.md`.
