# k-ω SST on the 2D backward-facing step (`fv-backstep`)

Full write-up: [VALIDATION.md, backward-facing step](../../VALIDATION.md#k-ω-sst-backward-facing-step-driver--seegmiller).

## Purpose

The backward-facing step of Driver & Seegmiller (1985) is the standard test of a RANS model on
separated flow: a turbulent boundary layer leaves a sharp edge, the free shear layer spreads
over a recirculation bubble, reattaches on the floor and recovers downstream. The reattachment
length depends on how fast the shear layer spreads, so it measures the model's eddy viscosity
away from walls, which the flat plate (`fv-flat-plate-sst`) does not. The case checks the
finite-volume solver (SIMPLEC with a RANS model, a convex edge, recirculation) and the k-ω SST
model against the experiment and against TMR's CFL3D results.

The harness (`fv/tests/common/backstep.rs`) takes any `Model` and `WallTreatment`, so the other
models (Spalart–Allmaras, realizable k-ε, Wilcox k-ω) run on the same mesh, with the same
post-processing and the same model-independent shape checks.

## Reference

* **Experiment:** Driver, D. M. and Seegmiller, H. L., "Features of a Reattaching Turbulent
  Shear Layer in Divergent Channel Flow", AIAA Journal 23(2), 163–171, 1985,
  doi:10.2514/3.8890; the straight-roof (0°) configuration. Reattachment x_r/H = 6.26 ± 0.10
  (laser oil-flow interferometry, zero of C_f), C_f along the lower wall with its error band,
  C_p, and u/U_ref profiles at x/H = −4, 1, 4, 6 and 10.
* **Code to code:** the NASA Turbulence Modeling Resource (TMR), case 2DBFS: CFL3D with SSTm
  (TMR's "SST" before 2020) on TMR's second-finest grid (257 × 257, 97 × 257, 385 × 449 and
  129 × 449 points, about 320 000 cells), M = 0.128, Tu = 0.061 %, ν_t/ν = 0.009. TMR notes
  that SST does not converge readily to a steady state on that grid, in CFL3D or in FUN3D; the
  results come from a time-accurate run that settles to a quasi-steady state. The zero of its
  C_f is at x/H = 6.543 (TMR's page: "near 6.50"); its corner bubble ends at x/H = 1.34.
* **Provenance:** every number in `reference.csv` was typed in from TMR's files
  (`Backstep_validation/cf.exp.dat`, `cp.expnew.dat`, `profiles.exp.dat`,
  `backstep_cfl3d_cf_sst.dat`, `backstep_cfl3d_cp_sst.dat`, `backstep_cfl3d_vel_sst.dat`),
  each row with its source; the CFL3D curves were interpolated linearly to the measured
  stations and heights. No TMR file is in the repository. Provenance codes W (the experiment,
  from TMR's files) and C (CFL3D) in `validation/references.md`.

## Set-up

Lengths in step heights H = 1, x = 0 at the step.

* **Geometry (TMR's):** inflow channel 1 < y < 9 from the inlet at x = −130 to the step, the
  step face x = 0, 0 < y < 1, and the channel 0 < y < 9 behind it to the outlet at x = 50.
  Floor and roof are no-slip walls from x = −110 on; ahead of that both are symmetry planes,
  so the boundary layers start at a leading edge and grow to the measured thickness near
  x/H = −4. Straight roof.
* **Flow:** incompressible, Re_H = U_ref H / ν = 36 000 with ν = 1/36 000. U_ref is the speed at
  the centre of the channel at x/H = −4, the reference of the experiment and of TMR for C_f, C_p
  and u. The inlet speed is 0.95, which gives U_ref = 0.999; every coefficient uses the computed
  U_ref. Inlet: uniform velocity and TMR's free stream, k = 9e-9 a² and ω = 1e-6 a²/ν with
  a = U_ref/0.128 (Tu = 0.061 %, ν_t/ν = 0.009). Outlet: fixed pressure. C_p is shifted to zero
  at x/H = 40, as TMR plots it.
* **Mesh:** structured quadrilaterals, one cell thick, in TMR's four zones. Columns: 4 ahead of
  the walls, 40 along the inflow channel to x = −4 (1 H at the leading edge), 24 in the
  approach to the step, 82 in the bubble 0 < x < 8 and 24 to the outlet. The column next to the
  step is 0.002 H wide; behind the step the columns grow by 1.2 per column to a uniform
  0.124 H from x/H = 0.65 on, ahead of it by 1.31 per column. Rows: 32 on the step face and 48
  across the channel, clustered at both ends to 1.5e-3 H. 11 744 cells; y+ of the wall cells
  0.96 on average, 1.6 at most. The cells are rectangles: the rows along y = 1 run on to the
  outlet instead of spreading out as in TMR's grids (see Known limitations). The fine grid
  doubles every count and halves the spacings (46 976 cells).
* **Numerics:** SIMPLEC, linear-upwind momentum, limitedLinear (TVD) k and ω, least-squares
  gradients. k-ω SST (Menter et al. 2003) in low-Reynolds form, ω = 6ν/(β₁y²) in the wall
  cells; wall treatments LowYPlus and AllYPlus.
* **Iteration:** α_u = 0.8, α_p = 1.0 (the solver's SIMPLEC defaults), turbulence 0.7 (the
  model's default), from a uniform start. The run stops when every residual is below 1e-6, or
  when over the last 300 iterations the reattachment point has stayed within 0.01 H and the
  mean wall shear on the floor at 16 < x/H < 36 within 0.5 %; the second counts as converged
  only if every residual is then below 1e-3. On the fine grid the wall shear has to stay within
  0.25 % over 600 iterations: each iteration moves its solution less, and with the coarse
  grid's criterion the run stopped while the far recovery was still changing (see
  Convergence).

## Results

| Mesh | Cells | y+ (mean, max) | Wall treatment | Iterations | x_r/H | vs experiment 6.26 ± 0.10 | vs CFL3D SST 6.543 |
|---|---|---|---|---|---|---|---|
| coarse | 11 744 | 0.96, 1.6 | LowYPlus | 1 775 | 6.453 | +0.193 (+3.1 %) | −0.090 (−1.4 %) |
| coarse | 11 744 | 0.96, 1.6 | AllYPlus | 1 775 | 6.453 | +0.193 (+3.1 %) | −0.090 (−1.4 %) |
| fine | 46 976 | 0.49, 0.95 | LowYPlus | 6 275 | 6.434 | +0.174 (+2.8 %) | −0.109 (−1.7 %) |
| CFL3D SSTm, TMR's second-finest grid | ≈ 320 000 | | | | 6.543 | +0.283 (+4.5 %) | |

At y+ ≈ 1 the two wall treatments give the same flow, to every digit printed: the all-y+ blend
is the low-Reynolds wall there, and SST's wall ω is the same in both. Only the iterations
differ a little on the way (x_r/H 5.552 and 5.549 at iteration 275); from iteration 900 on the
printed x_r agree.

**Skin friction on the lower wall** (LowYPlus):

| x/H | coarse | fine | experiment | CFL3D SST | coarse vs CFL3D | fine vs CFL3D |
|---|---|---|---|---|---|---|
| −3.956 | 2.754e-3 | 2.847e-3 | 2.880e-3 | 2.934e-3 | −6.1 % | −3.0 % |
| −0.804 | 2.938e-3 | 3.032e-3 | 3.110e-3 | 3.139e-3 | −6.4 % | −3.4 % |
| 1.804 | −4.62e-4 | −4.64e-4 | −1.10e-4 | −3.66e-4 | | |
| 3.804 (strongest backflow) | −1.343e-3 (lowest, at 3.70) | −1.368e-3 (at 3.75) | −1.02e-3 | −1.429e-3 | −6 % | −4 % |
| 7.090 | 3.66e-4 | 3.88e-4 | 4.50e-4 | 3.55e-4 | | |
| 11.196 | 1.407e-3 | 1.455e-3 | 1.540e-3 | 1.521e-3 | −7.5 % | −4.3 % |
| 20.196 | 1.699e-3 | 1.761e-3 | 2.020e-3 | 1.838e-3 | −7.6 % | −4.2 % |
| 35.994 | 1.786e-3 | 1.836e-3 | 2.300e-3 | 1.977e-3 | −9.6 % | −7.1 % |

On the coarse grid the corner bubble at the foot of the step ends at x/H = 1.14 (CFL3D 1.34).
**Pressure:** C_p follows CFL3D within 0.014 everywhere; the largest differences are at
x/H = 3.5–5, where the pressure starts to rise a little earlier in the shorter bubble. Lowest
C_p −0.207 at x/H = 2.1, highest 0.025 at x/H = 9.4 (CFL3D 0.023 at 9); the rise through
reattachment is 0.232, the measured one 0.230. Both codes sit 0.03 below the measured C_p
ahead of the step and 0.015 below its maximum. **Velocity profiles:** rms difference of
u/U_ref from CFL3D 0.008, 0.011, 0.008, 0.008 and 0.008 at x/H = −4, 1, 4, 6 and 10; from the
experiment 0.018, 0.039, 0.044, 0.068 and 0.056, which is CFL3D's own difference from the
experiment (0.016, 0.037, 0.044, 0.072, 0.057).

**Fine grid.** x_r/H moves by −0.019 H to 6.434, and the corner bubble ends at x/H = 1.10.
C_f ahead of the step comes up by about 3 %, to 3.0–3.4 % below CFL3D, and the strongest
backflow by 2 %, to 4 % below: C_f depends on the height of the wall cells, as on the flat
plate (`fv-flat-plate-sst`: −4.3 % at y+ 1, −2.2 % at y+ 0.25 on TMR's layout). In the
recovery C_f is 4.2–4.4 % low up to x/H = 24 and 5.3–7.1 % at x/H = 28–36, where the run still
leaves a convergence error: between iterations 5 500 and 6 000, C_f at x/H = 30 and 40 still
rose by 0.7 % and 1.1 %, and extrapolating these progress lines puts their converged values
about 2 % and 5 % higher. That would leave the whole recovery about 4 % below CFL3D, as ahead
of the step. C_p (within 0.015 of CFL3D) and the velocity profiles (rms 0.004–0.009 from
CFL3D, 0.016–0.068 from the experiment) barely change from the coarse grid.

### Convergence

The quick test stops after 1 775 iterations with u residuals 1.3e-5 and 2.2e-5, k 3.6e-5 and
p 3.3e-4, and the solution then still moves only in the recovery: by 2 500 iterations C_f at
x/H = 36 has risen another 1.7 % and C_p behind x/H = 9 has dropped by about 0.001, while x_r
and C_f up to x/H = 20 change by less than 0.2 %. The pressure residual levels off at 3e-4
with α_p = 1; with α_u = 0.7, α_p = 0.3 (the flat plate's settings) every residual falls to a
few 1e-6 by 4 000 iterations, to the same solution, but x_r settles only after about 2 000
iterations instead of 1 400, and the recovery later still.

The fine grid settles more slowly, its far recovery slowest of all. With the coarse grid's
criterion (0.5 % over 300 iterations) it stopped after 4 400 iterations with C_f falling from
x/H ≈ 25 to the outlet (1.77e-3 to 1.74e-3), where it rises on the coarse grid and in CFL3D,
and the shape check failed. With 0.25 % over 600 iterations it stops after 6 275 iterations,
with the largest residual 1.3e-5, x_r where it was (6.431 and 6.434) and C_f rising to the
outlet. C_f in the far recovery approaches its final value with a time constant of about
2 700 iterations at x/H = 40 on the fine grid, against about 500 at x/H = 34 on the coarse
grid. Why it is so slow there has not been looked into; the long cells of the recovery (up to
3.5 H at the outlet on the fine grid, aspect ratios of several thousand at the walls) are a
candidate.

The first mesh had uniform 0.125 H columns from the step on, so the wall cells on the step
face were 0.0625 H from it (y+ up to 9). On it the iteration never converged: the bubble and
the wall quantities settled, but the residuals levelled off at u 3e-5 and 2–4e-4, p 5e-3 to
1e-2, because two or three cells just behind the step's edge (x/H < 0.1, y/H ≈ 1) ran through a
limit cycle in which u changed by 0.1–0.2 U_ref every 20 iterations. Coarse-grid sweep on that
mesh, 1 500 iterations each:

| Change | Limit cycle at the edge | Residuals at 1 500 (u_y, p) | x_r/H at 1 500 |
|---|---|---|---|
| none (α_u 0.7, α_p 0.3, turbulence 0.7) | yes | 3.5e-4, 5e-3 to 1e-2, flat | 6.437 (6.433 after 3 000) |
| α_u 0.5, α_p 0.2, turbulence 0.5 | no | 1.1e-3, 3.3e-3, falling | 6.45, still moving |
| turbulence 0.5 | yes | 2.4e-4, 4.7e-3 | 6.392, still moving |
| α_u 0.6 | yes | 3.8e-4, 4.3e-3 | 6.488, still moving |
| limitedLinear momentum | yes | 1.8e-4, 5.3e-3 | 6.421 |
| first columns 0.02 H wide | yes | 1.5e-4, 5.7e-3 | 6.439 |
| first column 0.002 H wide | no | 3.1e-4, 5.6e-4, falling | 6.42, settling |
| rows spreading out over 8 H behind the edge, as in TMR's grids | larger, through the shear layer to x/H 2.4 | 6.9e-3, 4e-2 | 6.32–6.37, swinging |

A first column as thin as the wall rows (0.002 H) removes the limit cycle; 0.02 H does not.
With it the residuals fall by two more orders of magnitude and the step face is resolved to
y+ ≈ 1 like the other walls, so the mesh keeps it. The settled solutions on both meshes agree:
x_r/H 6.433 on the first, 6.452 on this one.

## Tolerances

The test asserts, besides convergence and the shape checks:

* **Against CFL3D SST** (measured values in parentheses, coarse grid; fine grid): x_r within
  0.15 H (−0.090; −0.109); C_f within 8 % ahead of the step (−6.1 to −6.4 %; −3.0 to −3.4 %),
  15 % at the strongest backflow (−6 %; −4 %) and 13 % in the recovery, x/H = 16–36 (−7.5 to
  −9.6 %; −4.2 to −7.1 %); u/U_ref rms per profile within 0.025 (at most 0.011; 0.009).
* **Against the experiment:** x_r within 0.35 H (+0.193; +0.174); C_f within 8 % ahead of the
  step (−0.4 to −5.5 %; −2.5 to +2.9 %), 45 % at the strongest backflow (+32 %; +34 %) and 28 %
  in the recovery (−14.0 to −22.3 %; −11.2 to −20.2 %); u/U_ref rms within 0.08 (at most
  0.068 on both). These hold the solver to what SST gives on this case, not to the
  experiment's band: SST itself reattaches 0.28 H late in CFL3D and gives a backflow 40 %
  stronger than measured.
* **Shape (any model):** reattachment between x/H = 4 and 9; C_f lowest between 1.5 and
  0.8 x_r; a corner bubble ending between 0.1 and 2.5; no second separation from x_r + 0.5 to
  x/H = 40; C_f rising at every measured station from x_r + 2 on; C_p lowest before 0.75 x_r and
  highest between x_r and x_r + 8; the pressure rise through reattachment within 25 % of the
  measured 0.230; C_p falling from its maximum + 2 H to x/H = 40.

The limits leave room for the fine grid, for the convergence error left in the recovery and
for small changes in the solver; tighten them as the solver improves.

## Known limitations

* **Status partial.** Against CFL3D the reattachment, C_p and the profiles agree well, but C_f
  is 6 % low ahead of the step and 8–10 % low in the recovery on the coarse grid (3 % and
  4–7 % on the fine grid). Against the experiment, x_r is outside the measured band, as it is
  for SST in CFL3D.
* **C_f low on attached walls.** The deficit ahead of the step is the flat plate's: it halves
  from y+ 1 to y+ 0.5 (−6.4 to −6.1 % on the coarse grid, −3.4 to −3.0 % on the fine one), as
  C_f on the flat plate depends on the height of the wall cells on TMR's layout (ω 10–20 % high
  in the buffer layer; see `fv-flat-plate-sst`). The same boundary-layer error is in the
  recovery, where the layer grows again after reattachment. Closing it in the wall treatment
  should bring both within a few per cent.
* **No spreading rows.** TMR's grid lines spread out behind the step's edge. The sheared cells
  this makes in the shear layer gave a larger limit cycle on the first mesh (table above), so
  the mesh keeps rectangles; the shear layer is resolved by the fine rows along y = 1, which
  run on to the outlet. `Grid::spread` keeps the option.
* **Slow recovery.** The recovery downstream of x/H ≈ 20 settles last, and more slowly the
  finer the grid: the quick test leaves about 2 % in its C_f at x/H = 36, the fine test 2–5 %
  at x/H = 30–40 (see Convergence).
* **Incompressible.** TMR runs M = 0.128; compressibility effects are negligible at that Mach
  number.

## How to run

```
cargo test --release -p fluidcraft-fv --test backstep -- --nocapture --test-threads=1  # coarse, both wall treatments
cargo test --release -p fluidcraft-fv --test backstep -- --nocapture --ignored         # fine, 46 976 cells
BACKSTEP_OUT=out/backstep cargo test --release -p fluidcraft-fv --test backstep        # also writes cf.csv, cp.csv, profiles.csv
cargo xtask validate fv-backstep
```

Each coarse test takes 1 775 iterations, 140–155 s on 4 cores shared with other jobs (less on
an idle machine). The fine test takes 6 275 iterations, 50 minutes; every 500 iterations the
tests print the residuals, x_r and C_f in the recovery.

## Sources (clean-room)

* Driver & Seegmiller (1985), above.
* TMR's case and data pages: `backstep_val.html`, `backstep_val_sst.html` and
  `backstep_grids.html` for the set-up, the free stream and the reference curves; the data
  files listed under Provenance; CFL3D's input deck for the case
  (`Backstep_validation/backstep_cfl3d_typical_sst.inp`, run parameters) and the connectivity
  file of TMR's grid (`Backstep_grids/backstep5_3levdn.nmf`) for the zones and boundary
  conditions. No solver source code was read.
* Menter, Kuntz & Langtry (2003), "Ten years of industrial experience with the SST turbulence
  model", Turbulence, Heat and Mass Transfer 4, for the model (already in the solver).
