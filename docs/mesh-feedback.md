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

- `feedback-control.csv` and `feedback-control-half.csv` report the original
  mesh. Each row gives convergence, outer iterations, largest equation
  residual and its field, continuity, Courant number and drag coefficient.
- `feedback-targets.csv` ranks eligible wall faces. The cell number and
  coordinates locate the strongest persistent signal associated with each
  column. A selected face is a proposed target. Shared vertices may affect
  neighbours. The optimiser can refuse a move.
- `feedback-candidate.csv` and `feedback-candidate-half.csv` exist only when a
  geometrically valid change fixes at least one selected transition. The
  validation flag is true for the independent comparison window. The peak
  field is a placeholder zero outside that window.
- Read the final log message. A completed experiment can recommend keeping
  the original mesh. No candidate is automatically installed or saved.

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
at the targeted cell/equation pairs. Reject a candidate if any candidate
step fails to converge, validation outer iterations increase, peak CFL rises
by more than 5%, or mean drag coefficient differs by more than 0.005.
The maximum global equation residual and continuity in validation may rise
by at most 10%, with absolute allowances of 1e-12 and 1e-10 respectively.

These thresholds and short windows require validation across more cases
before any production use. A positive trial is only a reason to run a
longer comparison against a reference solution. A negative trial leaves
the original mesh intact.
