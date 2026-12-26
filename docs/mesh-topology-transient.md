# Adaptive wall topology, core spacing and transient sphere tests

*The tables are from before the ordinary mesh halved its coarse wall cells as
well: [what the sphere has now](adaptive-mesh-quality.md#sphere-results).*

These tests left the standard generator as it was. Adaptive trimmed
meshing got one geometry-specific fallback after its usual three
attempts. Core subdivision remains an explicit experiment. No CPU or GPU
equation, solver tolerance, CQR rule, automatic recommendation or default
changed.

## Geometry

The [prior tests](mesh-validation.md) rejected both difficult fixtures
in adaptive mode. The regular path still leaves bare faces on the
taper. The table shows full generation including rejected candidates.
The timing ranges span two Linux runs with other jobs running on the
same four vCPUs. They are indicative and include all retries.

| Geometry and mode | Cells | Wall faces | Prisms | Bare faces | Cells at jumps | Peak internal angle | Peak boundary angle | Peak skew | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Wedge, standard | 9,336 | 384 | 1,536 | 0 | 0 | 57.34° | 55.23° | 1.02952 | 0.40–0.51 |
| Wedge, adaptive | 9,528 | 416 | 1,664 | 0 | 0 | 59.86° | 67.65° | 0.49881 | 1.08–1.09 |
| Taper, standard | 44,957 | 4,407 | 16,308 | 26 | 247 | 65.42° | 89.38° | 3.79181 | 3.26–3.68 |
| Taper, adaptive | 157,736 | 894 | 3,576 | 0 | 0 | 4.86° | 3.58° | 0.10285 | 38.24–39.07 |

Both adaptive cases retain four prisms per wall face with a projected
first height of 4.375 mm. The independent trace checks every column.
Both have zero invalid cells, internal faces and boundary faces in the
finite-volume audit. The minimum internal neighbour volume ratios are
0.05487 and 0.06648. A jump counts each smaller cell once at or below
0.01. That is a separate test from the spacing target below.

### Wedge

An aligned plane through four corners can replace a leaf by half a cell.
Each shared rectangle is partitioned once. End triangles must remain
present where the extrusion ends. The wall and its CAD triangles are
checked for coverage in both directions before extrusion. Ambiguous
sides and partial cuts that require new intersections fail closed.

The exact cut alone does not solve the ridge problem. A trial partition
with relative width 0.16 covered the wall but still reached skew 0.530.
The accepted candidate splits the narrower strip at 0.205 times the
opposite width. It slides the next row on the wide side by 29% of its
width in the incident planes. First offsets intersect the wall planes
at the requested distance. Subsequent offsets limit growth at the acute
edge. The trial uses tangential displacement 0.42 times cumulative height
and targets mean projected increments of 1.14 first heights near the edge.
These dimensionless values were calibrated on this synthetic wedge.
They have little margin to the skew limit. A general CAD ridge needs
independent testing.

All changed cells must have outward signed pyramids and correctly
oriented face triangles. Unselected boundaries stay fixed. The final
area of 1.7071068 m² agrees with the analytical area. Eighteen ridge
points use a shorter total stack. The minimum projected first height
survives, but the target growth profile changes locally. There are
still 288 of 416 columns below the terminal spacing target, with a
minimum of 0.13350. The boundary peak exceeds the preferred 60° and
remains below the existing boundary threshold of 70°.

### Tapered slot

This fallback recognises two closed panels with a common rectangular
footprint, separate wall patches and affine facing surfaces. A conformal
grid uses the maximum opening to size the core and the minimum opening
to prevent collision. Offsets account for incline. Exterior edge and
corner fill belongs to the core. The method checks wall samples against
CAD, every projected layer increment and the analytical fluid volume.
It refuses inconsistent triangulations, closed passages, unsupported
controls, more than 4,096 intervals per segment or a tensor product
over 350,000 cells before solid removal.

The gap decreases from 125 to 62.5 mm. A path through core cells alone
connects its two ends. There are 894 columns, no thinning and no terminal
ratios below 0.2. The minimum is 0.29779. The wall area is 3.2197256 m².
A second regression changes the origin, axes, part order and slope and
checks the remaining integrated core volume. The main cost is propagating
small spacing into the exterior. The taper has 3.51 times as many cells
as the incomplete standard mesh. Restricting the fine spacing to the
slot and its lips is an open problem.

## Sizing the sphere core

The [sphere setup](mesh-validation.md) is unchanged. The terminal ratio
is the last projected prism height divided by twice the projected
distance from its cap to the adjacent core centre. A ratio of 0.2
corresponds to a core height five times the last prism height.

| Operation | Cells | Prism cells | Volume jumps | Minimum volume ratio | Columns below 0.2 | Minimum terminal ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Standard | 59,476 | 23,832 | 48 | 0.008581 | 1,104 | 0.04276 |
| Adaptive | 61,612 | 25,128 | 0 | 0.023953 | 1,248 | 0.08761 |
| Adaptive and five smoothing passes | 61,612 | 25,128 | 0 | 0.023953 | 678 | 0.11702 |
| Adaptive and local splits | 62,428 | 25,128 | 0 | 0.023953 | 432 | 0.12918 |
| Splits followed by five smoothing passes | 62,428 | 25,128 | 0 | 0.023953 | 386 | 0.14680 |

The 816 extra cells increase the adaptive count by 1.32%. They reduce
the number of columns below target by 43.1% relative to smoothing alone.
Internal angle and skew are 54.59° and 0.48999. Two consecutive trials
gave identical points, face lists, owners and neighbours. All 25,128
prism volumes, centres, faces and vertices and all boundary coordinates
agree exactly with the input. Across eight timed repetitions splitting
took 0.26–0.59 s and five sweeps 0.38–0.69 s on the prepared mesh. This
excludes generation, the optional FV wrapper's copy and its final audit.
The split has a relative volume guard of 1e-10. Subsequent grading
changes the planar approximation to warped core faces, and a cell that
becomes thin gets its volume from the triangles of its faces instead.
Summed FV volumes changed by 2.60e-9 relative. The boundary geometry is
checked independently.

Call `fluidcraft_fv::auto_mesh::refine_core(&mut result, &walls, 5)`
before allocating fields and supply every layered patch. This call is
optional. The experimental path does not transport zones or coupled
indices. Eligible hexes have a unique prism cap and four free vertices
on the opposite face. The last height sets a 45–50% split. A shared
edge gets one point, also inserted in incident uncut polygons. Face
winding and owner labels are updated on both sides. There are 864
proposals and 816 retained after two trials. Each retained split must
improve its own transition. An uncut column cannot cross below target
or worsen an existing deficit. A failed signed triangle or a new
quality violation cannot be offset by fixing a different cell.
The algorithm rebuilds the whole candidate and prunes failed cuts,
at most eight times. Memory and time on million-cell meshes remain
unmeasured for this operation.

## Balancing the prism-to-core spacing

For this sphere, call `fluidcraft_fv::auto_mesh::balance_core(&mut result, &walls, 5)`
directly on the adaptive mesh before allocating solver fields. Supply
every layered patch. This optional step moves core points without adding
cells. It also works after `refine_core` on an already subdivided mesh.
Neither operation runs in the default generator.

| Base size, m | Input | Cells | Columns | Below 0.2 before | Below 0.2 after | Minimum after | Peak internal angle | Peak skew |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.0 | Adaptive | 23,217 | 744 | 432 | 0 | 0.201528 | 49.02° | 0.44165 |
| 0.5 | Adaptive | 61,612 | 2,792 | 1,248 | 0 | 0.201805 | 51.39° | 0.48999 |
| 0.5 | Split and smoothed | 62,428 | 2,792 | 386 | 0 | 0.200015 | 52.66° | 0.48999 |
| 0.4 | Adaptive | 89,649 | 4,600 | 1,788 | 0 | 0.201908 | 54.80° | 0.47098 |

All four cases have zero volume jumps. On the 0.5 m adaptive mesh the
minimum neighbour volume ratio rose from 0.023953 to 0.025139. Moving
2,526 free points took three sweeps. The summed FV volume changed by
7.27e-9 relative, as some warped cells became thin. Two runs gave
identical points. A third call on the balanced result made no moves. The
split mesh took 1,306 point moves in three sweeps; its volume changed by
1.39e-9 relative. Both 0.5 m checks compare all 25,128 prism cells and
boundary points exactly and verify unchanged face lists, owners and
neighbours.

A single point can be blocked by the angle on a shared face. The new
pass moves the free points of neighbouring columns together. It
estimates each affected face's response to small coordinate changes
using the solver's own cell geometry. Eight passes over the
linearised constraints propose a displacement for each sweep. The trial
uses 80% of that displacement. The search aims at a spacing ratio of
0.205 to leave a margin above the acceptance threshold of 0.2.

A trial must reduce the number of weak columns, preserve every other
column's lower bound, keep peak angle and skew within roundoff and
retain the minimum neighbour volume ratio. Every changed cell must pass
the signed triangle checks. The summed FV volume is no test: a cell with
warped faces gets another volume once it counts as thin, while the space
that the cells fill stays the same. The algorithm keeps the best
accepted positions and checks the rebuilt mesh before committing.
Inspect `result.layers.handoff` after the call. Locked points or
conflicting constraints can leave unresolved columns on other
geometries. The test mode `balanced` rejects any such result.

On the last sweep the search can undo moves in cells that block
a candidate and recheck the surrounding faces up to eight times.
This lets independent improvements survive a conflict at a gap or
ridge. The geometry checks below allow up to five sweeps on each
adaptive mesh. They trace the layers again after balancing and check
that the passages between plates remain open.

| Geometry | Columns below 0.2 before | After |
| --- | ---: | ---: |
| Pair of spheres | 480 | 0 |
| Recessed bracket | 824 | 0 |
| Rectangular fin | 448 | 0 |
| Tapered slot | 0 | 0 |
| Opposing plates | 800 | 332 |
| Sharp wedge | 288 | 40 |

## Transient SST comparison

The 1 m diameter sphere uses 17.1 m/s, kinematic viscosity 1.5e-5 m²/s,
a target wall y+ of 30 and requested first height 0.609668 mm. The
fixture uses the CPU solver with a potential-flow initial condition,
Euler startup and BDF2 thereafter. Time is expressed as t* = t U / D.
The reported interval is (0.4, 1.2] in these units, about 23.4–70.2 ms.
Each sample follows a complete time step. Drag uses pressure and shear
and projected reference area π D² / 4. The two transverse forces are
retained separately.

The [CSV](mesh-transient.csv) contains completed comparisons. The
four-iteration runs below exercise stability. Every one reached the
iteration cap at all 60 steps. Reported coefficients describe startup,
with substantial drift between the two halves of the window.

| Base size, m | Mode | Cells | Wall faces × layers | Peak CFL | Mean Cd | Second half minus first |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1.0 | Standard | 22,881 | 744 × 12 | 1.788 | 0.07463 | +0.02637 |
| 1.0 | Adaptive | 23,217 | 744 × 12 | 1.407 | 0.07046 | +0.02694 |
| 0.5 | Standard | 59,476 | 2,648 × 9 | 4.721 | 0.06092 | +0.02484 |
| 0.5 | Adaptive | 61,612 | 2,792 × 9 | 2.672 | 0.05541 | +0.02530 |
| 0.5 | Adaptive, smoothed | 61,612 | 2,792 × 9 | 2.697 | 0.05647 | +0.02483 |
| 0.5 | Adaptive, split and smoothed | 62,380 | 2,792 × 9 | 2.688 | 0.05677 | +0.02566 |
| 0.5 | Adaptive, balanced | 61,612 | 2,792 × 9 | 2.701 | 0.05720 | +0.02596 |
| 0.4 | Standard | 88,445 | 4,544 × 8 | 4.213 | 0.06103 | +0.03063 |
| 0.4 | Adaptive | 89,649 | 4,600 × 8 | 3.317 | 0.05648 | +0.02758 |

The standard controls deliberately retain legacy quality issues for
comparison. The finest standard case reaches skew 0.55043. Between
the two finer adaptive grids mean Cd changes by +1.93%. On the 0.5 m
grid, subdivision followed by smoothing raises the mean by 2.46%
relative to adaptive and 0.53% relative to smoothing alone. Direct
balancing raises the mean by 3.23% relative to adaptive and 0.76%
relative to subdivision with smoothing. The automatically
planned layer count changes across base sizes, and the minimum local
stack share varies. These are coupled changes in resolution and
wall treatment. There is no basis here for an observed order, a grid
convergence index or a physically validated drag coefficient.

### Final wall and wake samples

These are instantaneous readings at t* = 1.2 on the 0.5 m base grid,
with four iterations per step. The y+ quantiles are weighted by wall
area. The wake columns are volume-weighted axial velocity divided by
inlet velocity.

| Mesh | y+ p05 | y+ median | y+ p95 | x/D = 1 | x/D = 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Standard | 4.82 | 19.97 | 25.95 | 0.80206 | 0.98501 |
| Adaptive | 5.82 | 20.90 | 25.38 | 0.81289 | 0.98553 |
| Adaptive, smoothed | 5.87 | 20.92 | 25.43 | 0.80198 | 0.98502 |
| Adaptive, split and smoothed | 5.85 | 20.86 | 25.43 | 0.80847 | 0.98561 |
| Adaptive, balanced | 5.93 | 20.92 | 25.50 | 0.80152 | 0.98500 |

Preserving the first layer leaves the geometric distance unchanged.
Wall shear still depends on the flow. None of the medians equals the
requested y+ of 30. These short histories cannot calibrate a new first
height for the recommender.

### Time and iteration sensitivity

At base size 1.0 m on the adaptive mesh, doubling the time resolution
keeps the physical window fixed. The cap applies to every time step,
including startup. Convergence uses the solver's equation tolerance.
Continuity and relative boundary flux imbalance are logged separately.
The latter divides absolute net flux by half the sum of absolute
boundary fluxes.

| Δt* | Outer cap | Unconverged warmup steps | Unconverged sampled steps | Mean Cd | Peak CFL |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.02 | 4 | 20/20 | 40/40 | 0.07046 | 1.407 |
| 0.02 | 20 | 13/20 | 1/40 | 0.07070 | 1.407 |
| 0.02 | 50 | 9/20 | 0/40 | 0.07083 | 1.408 |
| 0.02 | 200 | 8/20 | 0/40 | 0.07081 | 1.408 |
| 0.01 | 50 | 1/40 | 0/80 | 0.07291 | 0.715 |
| 0.01 | 200 | 0/40 | 0/80 | 0.07291 | 0.715 |

Even with a cap of 200, halving Δt* changes the mean by +2.96%.
The smaller step meets the equation tolerance throughout, but its
second-half mean exceeds its first-half mean by 0.02430. A longer
wake history after startup, with matched wall treatment and converged
steps on every grid, is required before choosing production settings.

An additional adaptive run at 0.5 m and Δt* = 0.02 with 50 outer
iterations was stopped within the compute budget. Each of the first
26 fully recorded steps reached the cap, with maximum equation residual
1.41e-4 at step 26. It contributes no mean or CSV summary. The coarse
case with Δt* = 0.01 and cap 200 passed a repeat with strict convergence
enabled. Its peak sampled relative boundary flux imbalance was 5.38e-14.

## Reproduction

Use a Linux or WSL checkout with Rust installed. The scripts default to
release. This study used the [same dev/test package optimisation
settings](mesh-validation.md) as the previous study
on Linux with Rust 1.100.1, two Rayon workers, four vCPUs and 8 GiB.
Wall times exclude compilation. Jobs overlapped. No native Windows,
WSL, GPU or interactive Studio run was performed.

```bash
bash scripts/test-mesh-validation.sh --geometry
bash scripts/test-mesh-validation.sh --transition
bash scripts/test-mesh-validation.sh --sizing
for h in 1 0.5 0.4; do
  FC_MESH_GRIDS=$h FC_MESH_MODES=balanced bash scripts/test-mesh-validation.sh --screen || exit 1
done
FC_MESH_GRIDS=0.5 FC_MESH_MODES=balanced FC_MESH_OUTER=4 bash scripts/test-mesh-validation.sh --transient
FC_MESH_GRIDS=1,0.5,0.4 bash scripts/test-mesh-validation.sh --screen
FC_MESH_GRIDS=1,0.5,0.4 FC_MESH_OUTER=4 bash scripts/test-mesh-validation.sh --transient
FC_MESH_GRIDS=0.5 FC_MESH_MODES=adaptive,graded,sized FC_MESH_OUTER=4 bash scripts/test-mesh-validation.sh --transient
FC_MESH_GRIDS=1 FC_MESH_MODES=adaptive FC_MESH_DT_STAR=0.01 \
  FC_MESH_OUTER=200 FC_MESH_WARMUP=40 FC_MESH_SAMPLES=80 \
  FC_MESH_REQUIRE_CONVERGED=1 bash scripts/test-mesh-validation.sh --transient
```

The screen generates each requested mesh and prints the eligible
combinations without running the solver. It succeeds if at least one
complete group passes. A transient run requires every requested case
to pass. Supported modes are `standard`, `adaptive`, `graded`, `sized` and
`balanced`. Use descending positive base sizes and an even sample count.
The default transient settings are 20 outer iterations, 20 startup
steps, 40 samples and Δt* = 0.02. `FC_MESH_REQUIRE_CONVERGED=1` fails
the test if any step reaches the cap without satisfying the solver,
including startup. Each invocation prints its own output directory.
CSV files include force traces, residuals, CFL and sampled flux checks.
The wake probes use volume-weighted axial velocity over cells whose
centres lie within radius 0.25 D and ±0.25 D axially of x/D = 1 or 2.
The log records the included volume and final area-weighted wall y+
statistics. Probe volumes can differ across grids.

The earlier Linux checks passed 148 mesh tests, 19 FV automatic mesh tests,
eight geometry cases, six advisor tests and 12 API integration tests
for automated meshing, checking, progress and physics zones. Additional
checks covered frozen columns, the time window calculation, grid
screening and the transient runs. On repeat runs of standard, adaptive
and sized meshes at 0.5 m and the strict 1 m case, every previously
logged field matched step by step. The full workspace was not tested.

The balancing follow-up used the same Linux profiles and two Rayon
workers. The checks covered 151 mesh tests, 19 FV automatic mesh tests,
eight geometry cases, 188 advisor tests, 12 API meshing tests, the force
window calculation, transition and sizing checks, the three-grid
screen and the 60-step balanced run at 0.5 m. The columns below
threshold fell to zero on all three sphere grids. The CPU solver still
reached the four-iteration cap at every step of the balanced run.

The initial short comparisons preceded the addition of the flux and
wake probes. Empty probe and imbalance fields in the summary CSV
mean unmeasured. The extra probes only read existing fields. No solver
source or project build profile was modified.
