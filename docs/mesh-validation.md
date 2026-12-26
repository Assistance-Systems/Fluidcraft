# Mesh validation on the sphere, sharp features and narrow gaps

*The tables are from before the ordinary mesh halved its coarse wall cells as
well. It has no volume jumps on this sphere now, and as many cells as the
adaptive one: [the present numbers](adaptive-mesh-quality.md#sphere-results).*

The opt-in trimmed generator eliminates all 48 flagged volume jumps on
the reference sphere. A second, experimental operation improves spacing
outside its prisms. Keep that operation out of automatic generation while
the steady SST drag still depends on the mesh and the iteration window.

The [follow-up study](mesh-topology-transient.md) reports the new
wedge and slot retries, local core subdivision and time-dependent
sphere runs. The results below describe the earlier generator.

## Geometry and spacing

The [original experiment](mesh-quality-experiment.md) identified the last
prism to coarse core interface. The [adaptive mesh](adaptive-mesh-quality.md)
refines the wall before snapping. Both tests share the Studio setup, a
1 m diameter level-4 icosphere in air, base size 0.5 m, speed 17.1 m/s,
kinematic viscosity 1.5e-5 m²/s, SST and a target wall y+ of 30.

The builder's estimate uses the original local wall cell height and a
nominal distribution of displacement into the core. On a finished mesh,
trace each requested wall face through its unique opposite cap in each
prism. Let **n** point from the last prism into its adjacent core cell.
The last height is the projection of the distance between the two cap
centres onto **n**. The core height is twice the projected distance from
the final cap to the adjacent cell centre. This is a finite-volume spacing
measure. An irregular polyhedron may have a different overall depth.
Neither quantity is the neighbouring cell volume ratio.

| Metric | Standard | Adaptive | Adaptive with core grading |
| --- | ---: | ---: | ---: |
| Cells | 59,476 | 61,612 | 61,612 |
| Wall columns, all nine layers | 2,648 | 2,792 | 2,792 |
| Prisms | 23,832 | 25,128 | 25,128 |
| Minimum first normal height in mm | 0.59657 | 0.60874 | 0.60874 |
| Builder estimate of terminal ratio | 0.04556 | 0.10355 | same input |
| Measured minimum terminal ratio | 0.04276 | 0.08761 | 0.11702 |
| Columns below 0.2 | 1,104 | 1,248 | 678 |
| Worst wall face ID | 198024 | 203948 | 203159 |
| Minimum neighbour volume ratio | 0.008581 | 0.023953 | 0.023953 |
| Smaller cells at or below 0.01 | 48 | 0 | 0 |
| Peak internal non-orthogonality in degrees | 55.44 | 54.66 | 54.66 |
| Peak skewness | 0.49894 | 0.48999 | 0.49000 |
| Invalid cells, internal faces or boundary faces | 0 | 0 | 0 |

IDs are zero-based and specific to that mesh. At the worst adaptive cap
the measurements were 3.0685 / 35.0249 mm. After grading the worst cap
was elsewhere, at 3.0674 / 26.2131 mm. The absolute number of thin
transitions rose between the standard and adaptive meshes as the number
of columns changed. The proportions were 41.7%, 44.7% and 24.3%.

The API and Studio feed the measured minimum into the existing
`last_layer` check and the `bp.mesh.layer_transition` recommendation.
Incomplete stacks expose a labelled estimate. Adaptive generation
requires complete, distinct columns with positive terminal and core
heights. In the automatic box regression, all 8,008 measured columns
fell below 0.2 despite the nominal plan meeting that criterion.

### Fixed-stack experiment

`optimise::transition::handoff::grade` operates on an uncoupled mesh
with a verified, complete stack and no existing volume jumps. Only
free points of the adjacent core cells may move. Each point proposal
averages the inward corrections for its deficient caps. Backtracking
checks every affected cap and all faces of every changed cell,
including opposite faces. Every deficient cap must hold or improve
and each move must improve at least one. A passing cap must stay
above the threshold. The checks also include signed pyramids, face
triangles, closure, aspect ratio, face angle, skewness and volume ratio.

An early version left 621 columns below 0.2 but
reduced the worst volume ratio to 0.01783. That version was discarded.
The retained version preserves the input minimum volume ratio at every
trial. Five sweeps accepted 4,552 of 49,107 trials. Repeating the pass
from the same input reproduced every coordinate. The test also compares
all boundary and prism points, cell count, topology, coverage and peak
quality with the original. The pass took about 0.61 s in a shared CPU
run. It uses auxiliary adjacency and geometry arrays for the whole mesh.
The large runs below exercise automatic generation without this pass.

## Flow comparisons

The tests use the same CPU finite-volume solver, boundary setup and
physical model within each comparison. Drag uses the integrated streamwise
wall force per unit density divided by half the squared inlet speed times
the projected sphere area. The tests record every step including the
initial limited scheme. The [window data](mesh-flow-windows.csv) group
them without overlap. The pressure and velocity residuals below are
reported by the solver. The flux sums use the signed, integrated flux
imbalance of each cell. The absolute sum does not allow cancellation.

### Laminar check at Re = 100

At 0.0015 m/s both meshes passed the repository's existing drag tolerance
of 12% around 1.087 and last-25 drift limit of 0.2%. The automatic
planner chose two layers. The control is a separate low-speed case.

| At 250 iterations | Standard | Adaptive |
| --- | ---: | ---: |
| Cells | 40,940 | 42,068 |
| Final Cd | 1.111132 | 1.113001 |
| Relative difference from 1.087 | +2.22% | +2.39% |
| Relative drift over 25 iterations | 5.02e-6 | 7.11e-6 |
| Final pressure residual | 2.22e-7 | 2.90e-7 |
| Sum of absolute cell flux imbalances in m³/s | 1.28e-12 | 1.82e-12 |

The adaptive result is 0.168% higher, slightly farther from the reference.
See [Johnson and Patel, 1999](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/flow-past-a-sphere-up-to-a-reynolds-number-of-300/47906D7124155BF7F14833133FB854F8)
for the laminar flow regime. The acceptance value comes from
`api/tests/sphere_fv.rs`.

### Steady k-ω SST at Re = 1.14 million

![Drag coefficient from iteration 100 to 800, with the final 100 iterations shaded](mesh-flow.svg)

The chart shows each recorded iteration from 100 onward. The footer
summarises the shaded interval. The CSV includes the initial settling iterations.

| Quantity | Standard | Adaptive | Adaptive with core grading |
| --- | ---: | ---: | ---: |
| Mean Cd, iterations 601–700 | 0.19126 | 0.17013 | 0.15796 |
| Mean Cd, iterations 701–800 | 0.18587 | 0.16694 | 0.16767 |
| Population SD of Cd, iterations 701–800 | 0.00302 | 0.00297 | 0.00922 |
| Min to max Cd, iterations 701–800 | 0.18159–0.19297 | 0.16242–0.17455 | 0.15397–0.18305 |
| Cd at iteration 800 | 0.18650 | 0.17370 | 0.18055 |
| Relative range of Cd over last 25 | 2.95% | 4.52% | 4.26% |
| Final maximum velocity component residual | 0.00253 | 0.00922 | 0.00350 |
| Final pressure residual | 0.00202 | 0.00570 | 0.00230 |
| Final continuity residual | 4.72e-8 | 1.24e-7 | 5.66e-8 |
| Net cell flux imbalance in m³/s | 2.87e-7 | −4.03e-6 | 1.36e-6 |
| Sum of absolute imbalances in m³/s | 3.70e-4 | 9.69e-4 | 4.45e-4 |
| Wall y+ at p05, median, p95 | 5.72, 18.54, 26.10 | 6.18, 20.24, 25.49 | 6.57, 20.33, 25.56 |
| Mean wall y+ | 16.94 | 17.83 | 17.93 |

The runs stayed bounded for 800 iterations. Independent 300-step runs
of the standard and adaptive meshes reproduced the first 300 CSV rows
of their longer runs byte for byte. Yet their respective final Cd values
at step 300 were 0.14032 and 0.20425, reversing the ordering seen at
step 800. The change in the final 100-step means between standard and
adaptive is about −10.2%. The graded result has triple the standard
deviation of the adaptive result over those steps. These are solver
iteration windows, with no physical time averaging.

The y+ statistics use one final wall field weighted by face area. Preserving
the first spacing does not guarantee y+ = 30. The geometric improvement
has not established converged drag or improved physical accuracy.
The runs used this branch's solver without the separate solver branch's
CQR changes. The next flow comparison should include a time-resolved
wake, grid refinement and matched inlet turbulence, wall roughness and
blockage. See [Achenbach, 1974](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/effects-of-surface-roughness-and-tunnel-blockage-on-the-flow-past-spheres/B9276280823D702358961E435CA661C8)
for the experimental sensitivity to surface and tunnel conditions.

## Sharp edges, concavity, gaps and multiple parts

The six fixtures in `fv/tests/mesh_challenges.rs` use closed synthetic
surfaces, speed 17.1 m/s, four requested layers, first spacing 7% of
the nominal surface size and growth 1.2. Both modes receive identical
input. Passing the test requires a usable adaptive mesh for the fin,
bracket, sphere pair and parallel plates. The wedge and taper can return
a controlled quality rejection. All returned adaptive meshes must
pass the full geometry, coverage, jump, boundary, skewness, angle and
surface gap checks. The tests independently trace every prism column.

| Part | Standard maximum skewness | Adaptive result | Cells | Prisms | Minimum first normal height / target in mm |
| --- | ---: | --- | ---: | ---: | ---: |
| Rectangular fin | 0.49183 | 0.49183 | 8,280 | 1,792 | 3.268 / 4.375 |
| Parallel plates | 0.49183 | 0.49183 | 11,332 | 3,200 | 3.268 / 4.375 |
| Recessed bracket | 0.63146 | 0.49931 | 14,748 | 3,296 | 4.347 / 4.375 |
| Pair of spheres | 0.56585 | 0.47202 | 24,284 | 5,952 | 2.176 / 2.188 |
| Sharp wedge | 2.49783 | Rejected, at least 6 bare faces | — | — | — |
| Tapered clearance | 3.90219 | Rejected, 101 bare faces | — | — | — |

The fin and parallel plates show why full coverage alone cannot verify
first height. The normal component at a sharp edge can be smaller than
the extrusion distance. The parallel plates pass a connected path check
through the core, excluding prism cells and paths around the sides.
The taper narrows from 125 to 62.5 mm. Its incomplete standard mesh
passed only a fluid passage check. Adaptive generation returned no mesh.
The standard wedge and taper had 7 and 26 uncovered faces respectively,
and 65 and 248 cells at severe volume jumps.

The initial high skewness on the bracket and sphere pair occurred
between prisms. Moving the free core cannot repair such a face. A complete
but skewed first stack now triggers a second attempt with at most five
tangential relaxation passes. For uncompressed orthogonal corners the
retry uses the intersection of the offset planes, blending 2.5% back
towards a unit bisector. Repeated coplanar triangles count once. The
displacement must fit the local room limit. Symmetry and other constrained
boundaries retain their projected direction. The bracket's minimum first
normal height rose from 3.264 to 4.347 mm. Its skewness margin is narrow.
The two-sphere mesh also cleared 96 standard volume jumps.

The extra attempt runs only with adaptive quality enabled. All three
attempts together must respect cancellation, coverage, geometry and
numerical quality requirements. When merging leaves the faces unchanged,
a failed layer search is no longer repeated on the identical snapped wall.

## Large-grid measurements

The scaling test fixes a triangulated 1 m sphere in an 8 m cube and
disables wake refinement. It varies the root count per axis. The nominal
wall size is half the base size. Four layers start at 5% of the wall
size and grow by 1.2. These are synthetic scaling inputs and differ from
the Studio flow case. No flow solve is timed here.

| Roots per axis | Mode | Cells | Smaller cells at ratio ≤ 0.01 | Minimum volume ratio | Max skewness | Peak angle |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 64 | Standard | 265,968 | 48 | 0.006508 | 0.49149 | 51.74° |
| 64 | Adaptive | 266,304 | 0 | 0.027897 | 0.46229 | 49.00° |
| 96 | Standard | 892,632 | 0 | 0.013769 | 0.50482 | 54.23° |
| 96 | Adaptive | 893,160 | 0 | 0.022038 | 0.49746 | 54.07° |
| 126 | Standard | 2,012,920 | 96 | 0.005315 | 0.52498 | 50.21° |
| 126 | Adaptive | 2,014,048 | 0 | 0.024092 | 0.46130 | 50.19° |

All six runs passed geometry checks. The 96-root cases were measured
in the preliminary sweep before topology reuse. At 126 roots the adaptive
mesh had 6,097,932 faces, 10,752 prisms, no uncovered wall faces and
no non-positive volumes. Despite clearing every volume jump, **1,512
of 2,688 columns** still had a terminal ratio below 0.2, with minimum
0.0707. Surface settings, shape and clearance still matter.

### Time and memory

The standard path now borrows the merged mesh during layer trials.
The adaptive path saves coordinates and reuses the existing pre-merge
topology on rejection. A failure before merge still requires a new tree.
On the 126-root adaptive run, the first octree stage took 29.00 s.
The repeated octree checkpoint took 1.49 s including the previous
candidate's final checks and restoration. The second pass used a
shorter wall slide. Cell, point and face counts, aggregate quality,
snap and layer statistics matched a separate full-rebuild trial.
This comparison does not establish byte-for-byte identity at that size.
The small repeated-attempt regression compares restored points,
cell centres, volumes, faces and patches exactly.


Each sample ran in a fresh process with two Rayon workers. The comparison
uses the same scaling example built against the previous branch tip
`3a0e89d` and the implementation at `0a0c59e`. Generation includes
production retries and final quality checks. The separate audit, compilation
and reading the process status are excluded from generation time.
Peak memory is Linux VmHWM sampled through the end of generation.
See [the measurements](mesh-scaling.csv) for per-stage timings.

The 64-root entries below are medians of three runs per version,
interleaved on the same machine. At 126 roots there is one fresh sample
per mode. Run-to-run variation makes a precise speedup estimate premature.

| Mode | Cells | Generation in seconds | Peak resident memory in MiB |
| --- | ---: | ---: | ---: |
| Previous standard | 265,968 | 5.33 | 710 |
| Current standard | 265,968 | 5.24 | 620 |
| Previous standard | 2,012,920 | 45.77 | 5,084 |
| Current standard | 2,012,920 | 47.10 | 4,350 |
| Current adaptive | 2,014,048 | 63.21 | 4,413 |

At 126 roots the standard peaks differed by 734 MiB (14.4%).
The new standard build and the previous one produced the same counts,
volume, skewness and angle summaries. The adaptive version spent
16.11 additional seconds, including a second wall and layer trial.
The largest mesh tested here has four layers. A more complex CAD model
or more wall cells can require much more memory.

## Reproduction on WSL or Linux

Use Bash, Git, a Rust toolchain compatible with the lock file, and
Python 3.8+ for the optional CSV summaries. Run from the repository root.
The script prints a new temporary directory for each run. The flow
commands write per-iteration CSVs there. With no arguments the script
runs only the geometry suite. Use the same profile and worker count when
comparing two builds. A sample size of 126 needs several GiB of free
memory. Check the smaller runs first.

```bash
export RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=3
bash scripts/test-mesh-transition.sh --adaptive
bash scripts/test-mesh-validation.sh --transition
bash scripts/test-mesh-validation.sh --geometry
bash scripts/test-mesh-validation.sh --laminar
FC_MESH_STEPS=800 bash scripts/test-mesh-validation.sh --sst
FC_MESH_STEPS=800 bash scripts/test-mesh-validation.sh --graded
bash scripts/test-mesh-validation.sh --scaling 32 64 96
bash scripts/test-mesh-validation.sh --scaling --adaptive 64 96
bash scripts/test-mesh-validation.sh --scaling 126
bash scripts/test-mesh-validation.sh --scaling --adaptive 126
```

To summarise solver traces, pass their CSV paths to
`python3 scripts/mesh-flow-summary.py`. The default window is 100 steps.
A final partial window is retained. The script rejects missing steps and
non-finite values. To reproduce the pre-change generator comparison, build
the same `fv/examples/mesh_scaling.rs` at `3a0e89d` in a separate checkout.

The numerical inputs are synthetic. The default script profile is release. The figures here used a temporary
Linux sandbox, four vCPUs, 8 GiB of RAM, Rust 1.100.1, two Rayon workers,
`FC_MESH_PROFILE=dev`, `CARGO_PROFILE_DEV_DEBUG=0` and
`CARGO_PROFILE_TEST_DEBUG=0`. The local Cargo configuration set the
following package optimisation levels for both dev and test profiles.

| Package | Level |
| --- | ---: |
| fluidcraft-mesh | 2 |
| fluidcraft-fv | 3 |
| fluidcraft-case | 1 |
| rayon and rayon-core | 3 |

These overrides were confined to the temporary environment. The
measurements exclude Studio, disk caching of meshes and GPU execution.
The tests ran on Linux. Native Windows and WSL execution remain unverified.

### Verification scope

The targeted Linux checks covered 184 distinct tests across the mesh
crate (144), FV automatic meshing (18), synthetic geometry (6),
advisor (3), API layer reporting and automated meshing (6), sphere
meshing and advice (4) and flow comparisons (3). Two of the geometry
tests passed by correctly rejecting a mesh. The scaling example is
additional. No full workspace, graphics or GPU test suite was run.

The long flow histories were collected while the diagnostics and retry
logic were under development. The final build reproduced all CSV rows of
the 250-step laminar cases and the first 100 steps of all three SST runs
byte for byte. The 800-step runs were not repeated in full on that build.
