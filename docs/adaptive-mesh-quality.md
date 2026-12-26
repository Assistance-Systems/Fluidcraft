# Adaptive quality for trimmed meshes

See the [flow and scaling study](mesh-validation.md) for finished prism
spacing, measured wall y+, drag histories, corner cases and two million cells.

The 17.1 m/s SST sphere has **zero** cells at or below a neighbour volume
ratio of 0.01 with adaptive quality enabled. The 48 smaller cells that the
ordinary mesh had all touched a coarse core cell across the ninth prism cap.
Removing the coarse wall owners costs 2,136 extra cells in the finished
mesh. The thinnest first layer is within 0.16% of the requested height on
this geometry.

**The ordinary trimmed mesh has the first of these steps too now.** It halves
its coarse wall owners, so this sphere has the same 61,612 cells and no volume
jump with the setting off. What the setting still adds is the choice between
several smoothing limits, the protected first layer, and the checks a finished
mesh has to pass. A mesh that fails them is refused, with the reason. That
depends on how the part lies in the grid: with a base size of 0.5, 0.45, 0.36
or 0.3 m this sphere passes. With 0.4 and 0.375 m it is refused, since the best
of the tries leaves faces with a skewness of 0.52, just over the limit of 0.5.

## Try it

1. Generate a trimmed automated mesh. In Studio, choose **Colour by → Volume
   change → Histogram and worst volume pair** in the mesh scene. The
   histogram covers the whole mesh even when a section or filter is active.
   Hover a bin for counts. **Inspect pair in 3D** isolates both cells, their
   IDs, centres, volumes and shared face ID. Orbit and zoom independently.
   **Back to mesh** restores the previous view. Other quality fields also
   have a histogram.
2. In **Best practice**, the recommendation for a large volume jump offers
   **Enable Adaptive mesh quality** on a supported mesh. The same checkbox
   is available next to the mesher choice. It is off by default. Changing
   the setting marks the old mesh stale. The user retains control of when
   to regenerate.
3. Generate again. Compare **Cells at volume jumps**, **Min volume change**,
   the face checks, wall gap, prism count and **Last layer to the cell above**.
   The report also records the directly refined wall cells, smoothing limit
   and number of attempts. A smoothing pass can converge early.

For the command interface, `value.set` accepts the following arguments.

```json
{"node":"meshes/Automated mesh","field":"adaptive_quality","value":true}
```

Use `mesh.make` to keep the result, `mesh.check` for diagnostics and
`advice.list` for the recommendations. Reset with `value.reset` on the
same node and field. The disabled flag is omitted from the saved settings
and mesh input hash. A change to a different mesher clears the flag.

The advisor reads raw numbers on the **current, generated** mesh. A one-off
check without saving the mesh does not replace those measurements. The
Studio path reuses the status worker's result. The API verifies current
inputs before emitting a recommendation. Missing counts on old reports
remain unknown to the advisor. Loading the mesh for a full check can supply
the new counts. Invalid geometry takes priority over grading advice.
Imported meshes get source-mesher guidance. A small last-layer thickness
ratio and a small neighbour volume ratio have separate rules.

## What changes during generation

1. After ordinary refinement, classify centres as fluid or solid. Inspect
   interfaces from removed leaves and use the nearest body surface size.
   Halve oversized fluid owners once along the required axes. Restore 2:1
   balance, respect the cube limit and reclassify before polygon assembly.
   The first balance scan after this correction visits the new children.
   Neither the external domain nor a refinement-only zone is a body wall.
   The other trimmed meshes around parts have this step too, except those of a
   sea: without it about one flat wall in four had cells of twice its size.
   This replaces the prototype's per-cell zones. The detector has no
   sphere coordinates or recorded cell IDs.
2. For snapping, collect sorted incident faces and affected cells. Refresh
   geometry locally with the same polygon and cell formulae. Reuse work
   buffers and parallelise independent points, faces and cells with Rayon.
   Retain the full update on coupled meshes. These speed improvements also
   apply to the standard generator. In adaptive mode, enforce signed cell
   and face checks even on initially stretched cells. Check geometry after
   snapping and after merging wall faces.
3. If any wall cells were split, try 45, 30 and 60 smoothing passes in that
   order. Otherwise start at 60, then try 45 and 30. These are trial limits
   based on the [earlier sweep](mesh-quality-experiment.md#preventive-refinement).
   If the first complete layered candidate fails the skewness check, the
   second attempt uses five passes and bounded offsets at right angles.
   The first acceptable complete mesh wins. After merging, the snapped
   topology can be restored to its original points for the next trial.
   Observers can see repeated checkpoints. Standard settings are unchanged.
4. Require every requested layer and full coverage of the specified patches.
   Retry a failed merged-wall extrusion on the snapped faces if merging
   changed any faces. Trace columns to verify positive terminal and core
   spacing before accepting the adaptive candidate. Coverage alone
   cannot terminate the adaptive search when thinning leaves a volume jump.
   For uniformly compressed columns with at least three layers and growth
   above one, hold the wall, outermost prism and core fixed. Protect exposed
   lateral walls as well. Starting at the fixed last height, the preceding
   height must be at least the next height divided by the allowed growth.
   Use the requested first height as a floor and bisect for the mildest
   growth that fits the available length. Growth may exceed the requested
   factor by up to 10%. If necessary, reduce the floor at that limit. Try
   the full displacement, then half, one quarter and one eighth before
   restoring the original columns. The check compares jumps at each shared
   face and preserves the identity of the smaller cell.
5. Reject the final candidate for invalid volumes, closure or face projections,
   an internal angle of 60° or more, skewness of 0.5 or more, boundary angles
   over 70°, aspect ratios over 10,000 or any smaller cell with volume at or
   below 1% of a neighbour. The snap gap limit is 25% of a wall cell. Failed
   attempts produce a diagnostic instead of silently removing layers. The
   legacy `bad_cells` definition is unchanged. Separate checks identify invalid
   cells, internal and boundary faces, severe boundary angles and distinct
   smaller cells. The projection test cannot rule out every self-intersection.

## Sphere results

Same STL round trip and plan as the [initial trace](mesh-quality-experiment.md).
Each run uses a 1 m sphere, 0.5 m base size, 31.25 mm surface request and nine
layers. The original and accelerated standard paths reproduce the reference
counts and measured extrema. Each two-run test compares topology and point
coordinate bits. The adaptive run split 120 coarse wall owners and accepted
the first candidate with a smoothing limit of 45. *Before* is the ordinary
mesh until it halved its coarse wall owners too, *Ordinary* the one of now.

| Measurement | Before | Ordinary | Adaptive |
| --- | ---: | ---: | ---: |
| Cells / faces | 59,476 / 199,188 | 61,612 / 205,020 | 61,612 / 205,020 |
| Prism cells / covered wall faces | 23,832 / 2,648 | 25,128 / 2,792 | 25,128 / 2,792 |
| Uncovered wall faces | 0 | 0 | 0 |
| Invalid cells / internal faces / boundary faces | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Smaller cells at ratio ≤ 0.01 | 48 | 0 | 0 |
| Minimum volume ratio | 0.00858076 | 0.02397337 | 0.02394162 |
| Largest volume jump | 116.5 to 1 | 41.7 to 1 | 41.8 to 1 |
| Maximum / mean internal angle | 55.438° / 4.918° | 53.059° / 4.713° | 52.879° / 4.700° |
| Maximum boundary angle | 8.641° | 8.611° | 8.584° |
| Maximum skewness | 0.498940 | 0.496633 | 0.489676 |
| Maximum aspect ratio | 122.53 | 103.91 | 103.17 |
| Maximum reported snap gap | 0.25450 mm | 0 | 0 |
| Compressed stack points | 432 | 144 | 144 |
| Normal first height range | 0.59657–0.60922 mm | 0.60790–0.60928 mm | 0.60873–0.60927 mm |
| Builder estimate of last layer to core height | 0.04556 | 0.10317 | 0.10351 |
| Minimum measured after core displacement | 0.04276 | 0.08746 | 0.08760 |

| Adaptive checkpoint | Cells | Minimum volume ratio | Jump cells |
| --- | ---: | ---: | ---: |
| Octree | 36,484 | 0.125000 | 0 |
| Snap | 36,484 | 0.025426 | 0 |
| Merge | 36,484 | 0.026493 | 0 |
| Layers | 61,612 | 0.023942 | 0 |

The first height target along each extrusion edge was 0.609668 mm with
growth 1.224015. The test projects the line from the wall face centre to
the opposite cap centre onto the wall normal. On the **same refined wall**
with uniform compression the minimum was 0.60785 mm. The final backwards
calculation raised the height on 216 faces relative to uniform
compression. (When more of the stacks were compressed, uniform compression
gave 0.40158 mm and an earlier bounded blend 0.44949 mm.) None lost height
beyond the test tolerance. The test compares every wall vertex and the
volume bits of every core and outermost prism cell against that control.

**Remaining limitation.** The thickness ratio is still below the independent
0.2 advisory threshold. Check the transition outside the stack before
adopting the setting more broadly. The [follow-up measurements](mesh-validation.md)
include separate tests of wall y+, drag, curved assemblies and narrow
gaps. Force accuracy and grid convergence remain open.

## Timings

The [18 measurements](adaptive-sphere.csv) give the individual stage times
and final quality numbers. The table gives medians in seconds for six generations per variant in the
same Linux environment with four available vCPUs, two Rayon workers and
Rust 1.100.1. The original commit was `078cc47`. The measured changes correspond to
`b831ce0`. The generator timer includes its internal checks and excludes
the observer's extra audits, comparison copies, STL import, compilation,
storage and any flow iterations. Stage medians are independent. The total
also includes the final check.

| Stage | Original | New standard | Adaptive |
| --- | ---: | ---: | ---: |
| Octree | 0.479 | 0.500 | 0.550 |
| Snap | 1.954 | 0.826 | 0.647 |
| Merge | 0.104 | 0.117 | 0.121 |
| Layers | 0.332 | 0.348 | 0.374 |
| Whole generator | **2.897** | **1.813** | **1.746** |
| Observed total range | 2.811–2.954 | 1.759–2.042 | 1.649–2.141 |

The standard path saved 37.4% of the median time against the original.
The adaptive run saved 39.7% and also used a shorter slide on this sphere.
The ranges overlap between the new paths. Retries on other shapes can
increase the cost. These are development-profile comparisons. Multi-million
cell scaling and end-to-end Studio latency have not been measured.

## Reproduce on Linux or WSL

```bash
bash scripts/test-mesh-transition.sh --adaptive
```

The default script profile is release. For the timing comparison above,
the local Cargo configuration used `opt-level = 2` for the
`fluidcraft-mesh` package under both `profile.dev.package` and
`profile.test.package`. No workspace profile was changed.

```bash
export CARGO_BUILD_JOBS=3 RAYON_NUM_THREADS=2
export CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0
FC_MESH_PROFILE=dev bash scripts/test-mesh-transition.sh --adaptive
```

The script prints a temporary output path for the log and original failing
cell pairs. It runs the reference, the locked-prism control, the integrated
adaptive path twice and a command-level test of the generated mesh,
recommendation, explicit settings action, stale-report suppression and
regeneration. For six observations, repeat the two-generation tests
`sphere_transition` and `sphere_adaptive` twice more.

## Validation scope

The targeted Linux run covered 735 distinct tests.

| Selection | Passed |
| --- | ---: |
| Mesh library and integration tests | 140 |
| FV automatic mesh tests | 18 |
| Advisor library | 188 |
| Studio | 339 |
| Mesh view | 7 |
| Case setting | 1 |
| Advice, automated meshing, mesh values and mesh checks through the API | 39 |
| Explicit sphere regressions including the recommendation action | 3 |

This includes a 2D cylinder, an independent coarse-owner count on a second
sphere triangulation, cube limits, a layer-free box, cancellation, rejection
of a one-layer box with an extreme jump, opposing walls, a concave corner,
geometry rollback and a same-face jump check. Studio tests exercised the
histogram and pair view through egui. Native Windows, WSL, a manual desktop
session and the full workspace validation suite remain untested.

An existing pressure-advice integration test also failed on unchanged
`078cc47`. Its 8,000-cell input was outside the rule's range of fewer
than 4,000 cells. The fixture now uses 1,000 cells as in the advisor unit
test. Solver selection, thresholds and CPU and GPU code are unchanged.
The Studio naming check required a small wording change to the wall
resolution tooltip.

See the [baseline investigation](mesh-quality-experiment.md) for the
separate imported DFG problem, the locked-prism experiment, sources and
the rationale for treating geometry and numerical quality separately.
