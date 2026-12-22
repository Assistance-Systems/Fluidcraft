# Using local equation defects to propose a mesh change

Experimental CPU workflow for a fixed, uncoupled, constant-density mesh.
The normal generator and the production solve never run a mesh trial.
A proposal changes the positions of free core vertices only. The reference
mesh stays available and no solver changes mesh while running.

## Run from the repository root

```bash
cargo test --locked --release -p fluidcraft-mesh --lib selected_walls
cargo test --locked --release -p fluidcraft-fv --lib simple::defects
cargo test --locked --release -p fluidcraft-fv --lib auto_mesh::feedback
cargo test --locked --release -p fluidcraft-api --test mesh_transient
FC_FEEDBACK_H=0.5 FC_MESH_DT_STAR=0.01 FC_MESH_OUTER=200 \
FC_MESH_WARMUP=2 FC_MESH_SAMPLES=4 FC_FEEDBACK_TARGETS=32 \
bash scripts/test-mesh-validation.sh --feedback
```

The script prints the report directory. Keep the complete log with the CSVs.
This is a short SST startup experiment on the 1 m sphere. The first two
steps and four pilot samples are measured in full steps. The half-step run
makes twice as many steps to reach the same physical instants. Use at least
one warmup step for BDF2 and at least three matched samples. The budget
limits the number of targeted wall faces. Zero gives diagnostics only.
Set `FC_FEEDBACK_VALIDATION` to extend just the validation window in full
steps. It defaults to `FC_MESH_SAMPLES` and must be at least that large.
For example, use `FC_FEEDBACK_TARGETS=8 FC_FEEDBACK_VALIDATION=8` with
the other settings above to double the window and keep the same pilot.

- `feedback-control.csv` and `feedback-control-half.csv` report the original
  mesh. Each row gives convergence, outer iterations, largest equation
  residual and its field, continuity, Courant number and drag coefficient.
  Both meshes also log the peak target's cell and equation in validation
  and the global residuals for Ux, Uy, Uz, p, k and omega at each step.
  Missing fields are empty.
- `feedback-targets.csv` ranks eligible wall faces. The cell number and
  coordinates locate the strongest persistent signal associated with each
  column. A selected face is a proposed target. Shared vertices may affect
  neighbours. The optimiser can refuse a move.
- `feedback-candidate.csv` and `feedback-candidate-half.csv` exist only when a
  geometrically valid change fixes at least one selected transition. The
  validation flag is true for the independent comparison window. The peak
  field is a placeholder zero outside that window.
- `feedback-windows.csv` records paired summaries for each time step size.
  The two rows of a pair cover the same physical interval. The mean drag
  coefficients and peak defects are local to that interval. The
  `*_capped_all` counts also include startup and earlier intervals.
- Read the final log message. A completed experiment can recommend keeping
  the original mesh. No candidate is automatically installed or saved.

## Longer validation with fixed targets

```bash
CARGO_PROFILE_RELEASE_OPT_LEVEL=2 RAYON_NUM_THREADS=2 \
bash scripts/test-mesh-validation.sh --feedback-long
```

With no mesh overrides this uses h = 0.5 m, dimensionless step 0.01,
200 outer iterations at most, two warmup steps, four matched pilot
samples and eight targets. It replays the same pilot on the candidate.
Each mesh runs to step 126 or 252, including 120 full or 240 half
validation steps. The 30 non-overlapping windows start with steps 7–10
and 13–20 respectively. An override such as `FC_FEEDBACK_VALIDATION=8`
runs two windows. When the length is not divisible by the pilot sample
count, the last window includes the remainder.

Each window uses the same target list. Eight is a budget. To reproduce
the earlier h = 0.5 m trial, verify that the selected rows in
`feedback-targets.csv` match these eight wall, cell and equation triples.
Changing the mesh or the pilot can change the ranking and cell IDs.

| Wall | Cell | Equation |
| ---: | ---: | --- |
| 203161 | 24357 | p |
| 203081 | 23297 | p |
| 204081 | 38415 | p |
| 204161 | 39267 | p |
| 202329 | 10933 | Uz |
| 202323 | 10850 | Uz |
| 204921 | 51433 | Uz |
| 204915 | 51367 | Uz |

A recommendation requires both step
sizes to pass in every window and over the full interval. A single
unconverged step on either mesh vetoes acceptance, including the pilot.
The per-window `window_pass` and aggregate `aggregate_pass` fields describe
only their respective intervals. A completed run must also report
`recommend candidate=true` to recommend further testing. A truncated
run or an unmatched row cannot establish a pass.

## What the comparison measures

Call `Simple::request_cell_defects` before a CPU outer iteration. The
observation computes the signed, cell-integrated difference between the
assembled right-hand side and matrix times the current field. It samples
each active velocity equation before solving it and the first pressure
corrector before solving pressure. It reuses buffers and performs an extra
matrix-vector product per observed equation. Re-arming invalidates the old
result. Unobserved iterations and new steps invalidate old data as well.
No buffers are allocated unless requested. Use `clear_cell_defects` to
release them. The sphere experiment requests every iteration and retains
the final one per step.

For a cell of volume V, reference speed U and length L, the absolute
momentum defect is scaled by L/(V U²) and the pressure defect by L/(V U).
These are algebraic residuals at entry to the last outer iteration.
They depend on the iteration limit. The solve's global normalised residual
and the corrected local mass imbalance have different meanings. Turbulence
equations can limit convergence. Their names and global residuals can appear
in the step log, but their individual rows are not used for targeting.

`auto_mesh::feedback::Study` checks cell and face correspondence, patch
definitions, time alignment, step ratio and effective integration order.
Use the same physical setup, numerical settings, initialisation and reference
scales in both runs. Changing the solver tolerance or outer iteration
budget is a separate experiment.

The initial screening thresholds are engineering choices for evaluation.

1. Per equation and time, retain the upper 1% of values including ties,
   with a minimum of four times the spatial mean and a floor of 1e-10.
2. Require the same cell and equation to meet both cutoffs at the same
   physical time. The smaller signal must be at least a quarter of the larger.
3. Require a hit in at least half the matched samples. Rank each movable weak
   column by its strongest cell and equation, using the sum of the smaller
   paired magnitudes divided by the total sample count. The column includes
   its first core neighbour. Strong columns, incomplete stacks and unrelated
   high-Courant cells do not seed moves.
4. Try the selected weak transitions using the existing core balancer on a
   clone. Keep all layered patches in the quality checks. The wall and
   prism points remain locked. There are no splits or changes to cell IDs.
5. Start each candidate from the same potential-flow initial condition.
   Replay the pilot interval, then compare both meshes on the next sample
   window at each step size. The reference runs continue into this window.

Both time steps must show a reduction of more than 5% in the peak defect
at the targeted cell/equation pairs. Reject a candidate if either run
fails to converge at any step, including startup, or if validation outer
iterations increase, peak CFL rises by more than 5%, or mean drag
coefficient differs by more than 0.005.
The maximum global equation residual and continuity in validation may rise
by at most 10%, with absolute allowances of 1e-12 and 1e-10 respectively.

These thresholds and short windows require validation across more cases
before any production use. A positive trial is only a reason to run a
longer comparison against a reference solution. A negative trial leaves
the original mesh intact.

## Paired sphere results

CPU release runs on the 1 m sphere used Rust 1.100.1, two Rayon threads
and release optimisation level 2 with LTO off. Use the command above and
vary `FC_FEEDBACK_H` and `FC_FEEDBACK_TARGETS` as shown. The pilot found
92 persistent columns at h = 1 m and 110 at h = 0.5 m. The 32- and
110-target searches on the finer grid produced no eligible mesh. On that
grid, a geometry-only screen of smaller groups identified the top 16 and
top 8 as candidates for separate flow checks.

The weak count covers all wall columns below the 0.20 spacing ratio,
including neighbours sharing moved core vertices. The percentages compare
the peak defect at each run's selected cell/equation pairs against its own
reference. Iterations are totals over the four or eight validation steps.

| h (m) | Cells | Targets | Weak before → after | Peak change, Δt | Peak change, Δt/2 | Iterations, Δt | Iterations, Δt/2 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 23,217 | 32 | 432 → 388 | +13.39% | +5.03% | 49 → 47 | 68 → 66 |
| 0.5 | 61,612 | 16 | 1,320 → 1,308 | -22.40% | +4.85% | 55 → 51 | 65 → 65 |
| 0.5 | 61,612 | 8 | 1,320 → 1,316 | -22.07% | -6.69% | 55 → 51 | 65 → 65 |

All reference and trial steps converged. Only the eight-target trial
passed the short comparison at both step sizes. Its absolute changes in
mean drag coefficient were below 0.00004, and peak global equation
residuals changed by less than 1%. The 16-target trial failed the
half-step local defect check. The coarser mesh also showed a 19.26%
increase in the maximum global equation residual at the half step.

### Longer check on the eight-target mesh

Keeping the original pilot, we doubled the observation window to eight
full steps or sixteen half steps. The initial portion reproduced the
short run. The last row isolates the new steps as a separate diagnostic.

| Full steps (half steps) | Peak change, Δt | Peak change, Δt/2 | Iterations, Δt | Iterations, Δt/2 |
| --- | ---: | ---: | ---: | ---: |
| 7–14 (13–28) | -22.04% | -6.69% | 101 → 99 | 129 → 129 |
| 11–14 (21–28) | +0.33% | -4.18% | 46 → 48 | 64 → 64 |

The original aggregate check passed at both step sizes. With the
per-window gate above, these measurements would reject the candidate.
During the added full steps the trial needed two more iterations and
its peak rose slightly. During the added half steps the reduction was
below 5%. Keep the original mesh as the default.

## 30-window sphere comparison

Keep the original mesh for this case. Only window 1 of 30 passed at
both step sizes. The experiment completed and returned
`recommend candidate=false`. A passing test process means the comparison
ran to completion.

The [window data](mesh-feedback-long.csv) come from `be80a73` using
`--feedback-long` with the settings above. The build used Rust 1.100.1
on Linux, two Rayon threads, release optimisation level 2, 16 codegen
units and LTO off. Both meshes had 61,612 cells. The eight selected
triples matched the list above. The number of weak transitions fell
from 1,320 to 1,316. All 18 pilot steps on each mesh converged.

| Dimensionless step | Validation steps | Windows passed | Outer iterations, original → trial | Peak defect change | Unconverged steps, original → trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | 7–126 | 2/30 | 1,067 → 1,289 | +8.01% | 0 → 1 |
| 0.005 | 13–252 | 1/30 | 1,516 → 1,519 | −6.69% | 0 → 0 |

The full-step trial reached 200 outer iterations at step 21, while the
reference converged in 11. The largest global residual was pressure
(1.0663e-5). Among the eight targets the largest defect was in the
pressure equation of cell 24357. This locates the peak without identifying
its cause. The next step converged. Excluding step 21 from both meshes
leaves 1,056 versus 1,089 iterations.

An independent restart with `FC_FEEDBACK_VALIDATION=16` reproduced the
first four windows, including the failed step. The four time histories,
the target list and the window summary matched the corresponding rows
of the long run byte for byte.

The half-step maximum on each mesh occurred at step 13, the first
validation step. Excluding the first window changes the peak difference
from −6.69% to +0.02%. The early reduction did not persist. These
measurements cover one sphere and a short physical interval. They do
not establish accuracy or long-term drag statistics.

In the CSV, peak change is 100 × (trial / reference − 1) for the
maximum defect among the same eight targets in each window. Values are
rounded for display. The checks use the unrounded values. Multiple
failures are joined by `+`. The codes in this run are `defect` for
insufficient peak reduction, `outer` for extra iterations, `global`
for excess global equation residual and `convergence` for a missed
convergence criterion. Each row is evaluated on its own. An earlier
convergence failure still vetoes the final recommendation.

## Why the pressure iteration stalled at step 21

The outer iteration on the eight-target mesh settled into a two-cycle.
The linear pressure solves succeeded. Keep the original mesh as the default.
A temporary pressure relaxation experiment in the test harness recovers
this case without changing the convergence tolerance. The normal solver
never enables the experimental damping.

### Reproduce the pressure trace

From the repository root on Linux or WSL, run each mode in a separate
report directory. The script creates and prints that directory.

```bash
export RAYON_NUM_THREADS=2 CARGO_PROFILE_RELEASE_OPT_LEVEL=2
export FC_PROBE_END=22 FC_PROBE_HALF=0
for mode in reference trial tight single extra relax guard; do
    FC_PROBE_MODE=$mode bash scripts/test-mesh-validation.sh --pressure-probe || exit 1
done
```

The CPU probe is available at `8a4f8bf`. The measurements used the same
Linux toolchain and release settings as the 30-window check above.
The probe rebuilds the 61,612-cell sphere, verifies the eight saved wall
and cell associations, and applies the same five-sweep allowance to the
selected walls. It skips pilot ranking to keep the geometry fixed across
replays. The candidate moves 12 vertices, touching 32 cells. All runs
start from potential flow. The full time step is 0.01 in dimensionless
units. The baseline uses two pressure solves per outer iteration, a
relative linear tolerance of 0.01 and pressure relaxation of 1.0.

- `pressure-steps.csv` reports convergence, outer iterations, summed PCG
  iterations, linear failures, damping events, pressure residual, continuity,
  Courant number and drag coefficient. Check the convergence flags directly.
- `pressure-passes.csv` records the initial and final residuals, convergence
  and iteration count of every linear pressure solve from step 18.
- `pressure-outer.csv` records the signed pressure defect at cell 24357,
  changes in pressure, the matrix diagonal there, and the raw and
  volume-scaled maxima over all cells from step 18. The watched cell was
  the peak among the eight original targets. The distance fields count
  internal face crossings from cells incident on a moved point.
  The touched and first-ring shares use absolute, cell-integrated defects.

### Controlled changes

The four fixed changes below apply only during step 21. All other
iterations use the original controls. Each candidate run reproduced the
same first 20 step records before intervention. The outer threshold
remained 1e-5 with a limit of 200 iterations.

| Mesh and intervention | Outer iterations | PCG iterations | Last outer pressure residual | Converged |
| --- | ---: | ---: | ---: | --- |
| Original (`reference`) | 11 | 139 | 8.9520e-6 | Yes |
| Candidate (`trial`) | 200 | 2,408 | 1.0662e-5 | No |
| Candidate, linear tolerance 0.001 (`tight`) | 200 | 4,004 | 1.0658e-5 | No |
| Candidate, one pressure solve (`single`) | 200 | 1,200 | 1.0855e-5 | No |
| Candidate, three pressure solves (`extra`) | 200 | 3,813 | 1.0647e-5 | No |
| Candidate, relaxation 0.8 for step 21 (`relax`) | 14 | 177 | 9.6123e-6 | Yes |
| Candidate, automatic one-update damping (`guard`) | 17 | 212 | 8.3344e-6 | Yes |

For the unmodified candidate, all 400 PCG solves met their linear
stopping criteria. The pressure residual used for outer convergence
is measured **before** the first linear pressure solve in each outer
iteration. Over the last 20 iterations the cosine between consecutive
signed pressure defect vectors was approximately −1 while their absolute
sums barely changed. Cell 24347 was the largest contributor by both raw
and scaled magnitude in the last 50 iterations. It lies 24 face crossings
from the nearest changed cell. The 32 cells touching moved points
accounted for about 1.19% of the absolute defect in the last iteration.
This identifies a global oscillation, without proving which geometry
change initiated it.

### Detecting and interrupting a cycle

The [step 21 trace](mesh-pressure-cycle.csv) contains one row per outer
iteration for the original mesh and for the candidate with and without
automatic damping. `p` and `l1` are the normalised pressure residual
and the sum of absolute pressure defects before the first pressure solve.
`cosine` compares the signed defect vector with the preceding iteration
(zero on the first). `alpha_p` is the relaxation used for that update.
`pcg_iterations` sums both linear solves in the row.

In the test harness, `guard` and `guard-reference` watch for three
consecutive reversals with cosine ≤ −0.99. Each pressure residual must
stay between 95% and 105% of the previous value. The detector resets
on convergence, below 1e-5, after a damped update and at a new time step.
It uses neither the step number nor the target cells. The next update
uses pressure relaxation 0.8, then the solver returns to 1.0. A damped
update cannot end the step or use the last available iteration.

The two candidate runs agree through the start of iteration 16 at
step 21. Damping that update reduced the next initial pressure residual
from 1.0564e-5 at iteration 16 to 8.3344e-6 at iteration 17. Iteration 17
passed the ordinary convergence check with full pressure relaxation.

### Matched time intervals

Use the same environment as above. Each run includes startup and reaches
dimensionless time 1.26.

```bash
for mode in reference guard-reference trial guard; do
    FC_PROBE_MODE=$mode FC_PROBE_END=126 FC_PROBE_HALF=0 \
        bash scripts/test-mesh-validation.sh --pressure-probe || exit 1
done
for mode in trial guard; do
    FC_PROBE_MODE=$mode FC_PROBE_END=252 FC_PROBE_HALF=1 \
        bash scripts/test-mesh-validation.sh --pressure-probe || exit 1
done
```

These counts start at step 1. The earlier 30-window check excludes
startup. The arrows compare the same mesh and time step before and
after enabling the detector.

| Mesh and step | Steps | Outer iterations | PCG iterations | Unconverged steps | Damped updates |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, 0.01 | 126 | 1,194 → 1,194 | 15,276 → 15,276 | 0 → 0 | 0 |
| Candidate, 0.01 | 126 | 1,419 → 1,233 | 18,213 → 15,977 | 1 → 0 | 1 |
| Candidate, 0.005 | 252 | 1,688 → 1,688 | 21,511 → 21,511 | 0 → 0 | 0 |

All linear pressure solves passed in the six runs. At 0.01 on the candidate,
183 of the 186 saved outer iterations came from step 21. Step 22 used
10 instead of 13. The maximum absolute difference in drag coefficient
between the two candidate runs at 0.01 was 6.03e-7. For both control
pairs (original mesh at 0.01 and candidate at 0.005), all three CSV
files matched byte for byte with the detector on and off.

For a sensitivity check, we rescored the undamped traces from step 18.
We tried cosine cutoffs of −0.98, −0.99 and −0.999 with residual changes
of at most 2%, 5% and 10%. All nine combinations flagged only step 21
on the full-step candidate, with the first eligible update between
iterations 14 and 19. None flagged the half-step candidate. The looser
−0.98 cutoff with 5% or 10% would also have damped iteration 19 of
step 24 on the original mesh, which converged unaided. Only the −0.99
and 5% combination was run in the solver.

The guarded candidate still took 39 more outer iterations than the
original mesh at 0.01. The runs shared CPUs, so we compare iteration
counts. The probe measures pressure convergence on one sphere. It does
not re-evaluate every local mesh acceptance check or
establish physical accuracy. Retain the original mesh and solver defaults
until the detector has been tested on independent cases.
