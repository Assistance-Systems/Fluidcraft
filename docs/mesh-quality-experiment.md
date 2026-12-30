# Mesh quality at the prism interface

The [adaptive quality follow-up](adaptive-mesh-quality.md) integrates the
wall correction and reports new timings, checks and Studio controls. The
original reference measurements below describe the earlier experiment.

Reproduction on `main` at `7b6cab0`. Solver comparison at `aca88d0` on
`codex/fv-solver-performance-4b3ad45`. No solver or turbulence settings change.
The volume pass is an explicit experiment. The default mesher never calls it.

## Reproduce on Linux or WSL

Use a Linux checkout and run one benchmark at a time. Rust and Cargo are
enough for the sphere. The API links GPU support but this test requests no
adapter and takes no solver steps.

```bash
bash scripts/test-mesh-transition.sh --quick
bash scripts/test-mesh-transition.sh --sphere
bash scripts/test-mesh-transition.sh --refine
bash scripts/test-mesh-transition.sh --dfg path/to/original.msh
# The next two need Python with the gmsh module and its system libraries
bash scripts/test-mesh-transition.sh --dfg
bash scripts/test-mesh-transition.sh --dfg-guarded
```

Each command prints a fresh directory containing its log. The sphere writes
`before.csv` and `after.csv`, one row per affected smaller cell. IDs are
zero-based within that mesh. Layer zero is core. Distances are in metres.
`pairs.csv` traces the same 72 interfaces back to the octree and forward to
the smoothed mesh. The full face list, including repeated cells, is in `Audit::jumps`.
The unguarded import command exits nonzero for invalid geometry. Compare
generated and archived files separately. Keep the Gmsh version in the log.

## Which checks run where

1. `api/src/fv.rs::automated_plan` resolves geometry, fluid and mesh controls.
   `fv/src/auto_mesh.rs` sets surface refinement, wake, growth and layer targets.
2. The trimmed path in `mesh/src/octree.rs` balances adjacent leaf levels
   per axis (2:1), extracts the external fluid and builds the staircase wall.
   This does not bound the volumes after vertex motion and extrusion.
3. `snap.rs` projects points, relaxes along the wall and reduces displacements
   on failures. The `already_bad` exclusion is real, both during snapping and
   relaxation. An old angle violation can bypass the combined cell check.
   Separate unconditional signed geometry tests from any future angle allowance.
4. `merge.rs` combines multiple wall faces of a cell when they form a simple
   outline and reduce tilt within its fold limit. Cell count need not change.
5. `layers.rs` thins columns, pushes the core and can retract stacks.
   It checks geometric faults, including boundary projection, and angles.
   It may stop after the first profile with sufficient coverage. The outer
   choice tries fewer layers and may retry on the unmerged wall. It compares
   counts of legacy bad cells, so a jump alone does not trigger a retry.
6. `quality.rs::check` counts cells with nonpositive volume or an internal angle
   above 70° as bad. Skewness, aspect and volume change exist as separate
   metrics. The new audit keeps that public count stable and reports failures
   by cause. Its jump test matches the solver branch's volume trigger
   `Vsmall <= 0.01 * Vlarge`, one flag on the smaller cell. It does not
   simulate the limiter or its two neighbour rings.

`generate_observed` borrows the real meshes at four checkpoints. Layer time
includes retries and the event records which wall was used. The final check
is included in generation time. Measurements exclude the callback, snapshot
copies and analysis. Normal callers do not take snapshots. Cut tetrahedral
and dual meshers first try surface inflation and inward extrusion in
`offset_layers.rs`, with fallback to a cut core and layer growth. They do not
emit trimmed events. The solver branch already changes the offset checks
and angle optimiser. Keep those edits separate from this trimmed experiment.

## Reproducing the sphere

The fixture uses the same STL round trip as `api/tests/sphere_fv.rs`, a
radius 0.5 m icosphere at subdivision 4, air at 17.1 m/s, steady k-ω SST and
0.5 m base size. The wall size is 31.25 mm. The domain extends from
(−2.5, −2.5, −2.5) to (6.5, 2.5, 2.5) m. The 59,476-cell reference has
199,188 faces, 194,120 internal, and 82,592 points. The plan requests
0.609668 mm first height, growth 1.224015 and total height 14.0625 mm.

These are the numbers of the time of the experiment. The layers have
been made in another way since, and thin cells have their centre and
volume by another rule. The ordinary mesh halves its coarse wall cells as
well now, so the 72 small cells are gone and it has
[the adaptive one's cells](adaptive-mesh-quality.md).

| Checkpoint | Cells | Faces | Minimum volume ratio | Smaller cells ≤ 0.01 | Max internal angle | Max boundary angle | Max skew | Median seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Octree | 35,644 | 115,804 | 0.125000 | 0 | 25.24° | 35.26° | 0.142134 | 0.449 |
| Snap | 35,644 | 115,804 | 0.020250 | 0 | 47.13° | 80.94° | 0.312331 | 1.953 |
| Merge | 35,644 | 113,580 | 0.020482 | 0 | 46.87° | 49.77° | 0.304337 | 0.099 |
| Layers from merged wall | 59,476 | 199,188 | 0.006222 | 72 | 54.97° | 16.30° | 0.498779 | 0.307 |

The first violations appear **when the stacks are added**. There were no
nonpositive volumes, failed closure checks or nonpositive internal or
boundary projections at any checkpoint. The boundary value at snapping
is the angle from owner centre to face centre against the outward normal.
It explains why merging matters. It is distinct from internal non-orthogonality.

### Why these particular cells

The [72 matched pairs](../results/mesh-sphere-jumps.csv) all join layer 9
to the core, 36 with x < 0 and 36 with x ≥ 0. The CSV uses the small cell's
centre for x, y, z. Follow disjoint opposite faces from each wall polygon
to recover layer numbers, then match the cap's sorted vertex IDs against
the old wall polygon. Core indices are interleaved with descending stacks.
All 72 affected caps had four vertices. None of their wall cells lost a
face during merging. Their volumes were identical after snapping and merging.

All 72 distinct core neighbours began as 62.5 mm cubes (0.000244140625 m³),
eight times the volume of a cube at the requested wall size. A coarse fluid
cell can meet the staircase over just one fine subface. The last prism
scales with this small cap and the local layer thickness, while the core
retains most of its coarse volume. The median affected cap area was
820 mm² and median core volume 253 cm³. The corresponding medians for
the other columns were 1,392 mm² and 14.4 cm³. A height ratio by itself
misses the area difference. The minimum reported last-to-core height ratio
was 0.04556 even though the minimum volume ratio was 0.00622.

For example, face 28603 joins prism 8963 (1.459 cm³) to core 8962
(234.46 cm³) near (0.06814, 0.06813, −0.49944) m. The ratio is 1:160.71.
Check both neighbours when locating a problem. This finding concerns the
mesh, not the cause of a particular solver instability.

## Two ways to address the interface

| Quantity | Reference | Locked-prism smoothing | Early refinement and 45 relaxation passes |
| --- | ---: | ---: | ---: |
| Cells | 59,476 | 59,476 | 61,612 |
| Small cells ≤ 0.01 | 72 | 0 | 0 |
| Minimum ratio | 0.00622244 | 0.01001245 | 0.02395307 |
| Largest jump | 160.71:1 | 99.88:1 | 41.75:1 |
| Max internal angle | 54.968° | 54.968° | 54.280° |
| Mean internal angle | 4.914° | 4.993° | 4.730° |
| Max skewness | 0.498779 | 0.498779 | 0.491820 |
| Max aspect ratio | 140.74 | 140.74 | 135.20 |
| Invalid cells / internal projections / boundary projections | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Layers / prism cells | 9 / 23,832 | 9 / 23,832 | 9 / 25,128 |
| Covered faces / wall faces | 2,648 / 2,648 | 2,648 / 2,648 | 2,792 / 2,792 |
| Thinned points | 1,824 | 1,824 | 1,632 |
| First normal height range, mm | 0.39834–0.60920 | unchanged bit for bit | 0.40158–0.60926 |
| Max surface gap, mm | 0.25450 | unchanged | 0.25450 |
| Median time, s | 2.819 | +0.113 | 2.943 including detection |

### Fixed topology

`optimise::transition::smooth` takes a complete cell lock mask. On the
sphere the test verifies that every prism vertex, including all caps, and
all external boundaries remain fixed. For each failing face, try normal
and radial moves of free vertices with decreasing step lengths. Use the
existing local geometry cache and CSR adjacency. A move must improve the
target ratio. Check every changed cell and all its faces, including faces
whose vertices have not moved. Reject nonfinite data, lost closure,
nonpositive fan tetrahedra or projected triangle areas, excessive aspect
ratio, a new jump, a worse failing pair, and new or worse angle or skew
exceedances. Rebuild once and compare local and full volumes and centres.
This is a conservative local test for uncoupled meshes. It does not prove
absence of all distant surface intersections.

A 60° trial removed the jumps but raised the maximum angle to 59.805°.
The experiment instead limits new angles to 50° and prevents faces already
above it from getting worse. One sweep accepted 180 of 876 trials. Relative
total volume change was −2.66 × 10⁻¹⁵. The gain has little margin. 70 cells
still have ratios ≤ 0.0125. Cells above 45° increased from 936 to 1,012.
The count above 50° stayed at 240. Do not enable this by default on the
strength of passing the 0.01 test.

### Preventive refinement

The separate `--refine` trial detects all 120 oversized staircase wall
owners on the initial octree, before snapping. It requests the surface
size in a small sphere at each centre and regenerates. It does not use
the 72 measured IDs as input. The fixed topology experiment remains separate.

| Local refinement | Snap relaxation passes | Jump cells | Max skew | Faces over 0.5 | Result |
| --- | ---: | ---: | ---: | ---: | --- |
| No | 60 | 72 | 0.498779 | 0 | Reference |
| No | 45 | 72 | 0.489594 | 0 | Relaxation alone leaves all jumps |
| Yes | 60 | 0 | 0.500781 | 48 | Reject |
| Yes | 45 | 0 | 0.491820 | 0 | Candidate for broader validation |
| Yes | 30 | 0 | 0.478005 | 0 | More thinned points (1,872) |

The 45-pass case preserved coverage, gave fewer thinned points and had the
lowest mean angle of these three refined meshes. It changes the realised
first layer. The extra 2,136 cells (+3.59%) and the new distribution of
wall positions need a flow comparison. The original zone list and second octree build remain as a control.
The opt-in implementation splits leaves directly before polygon assembly.

## Timings and repeatability

Measured on a temporary Linux x86-64 machine with two vCPUs, 4 GiB RAM,
two Rayon workers and rustc 1.100.1. The mesh crate and dependencies used
release optimisation level 2, 16 code generation units and no LTO. To fit
the test window, the sphere driver used unoptimised builds of the other
FluidCraft crates, including the FV orchestration and API. These numbers
compare variants on one build. Do not treat them as production benchmarks.
The WSL script uses the workspace optimisation level unless overridden.

Three sequential trials each generated two fresh baseline meshes, one
smoothing pass, a 45-pass control and a refined mesh. Baseline generation
took 2.759–2.910 s across six runs. Smoothing took 0.111–0.119 s (+4.0%
of median baseline), including its own before and after geometry audits.
Early refinement took 2.895–2.983 s (+4.4% vs default), including a median
0.429 s to detect candidates. Compared with 45 passes alone (2.357 s),
the refinement cost was 24.9%. The separate control run is excluded.
Snapping accounted for about 69% of baseline time. Profile its repeated
geometry updates first. Parallelise independent trials only when their
affected cell and face sets do not intersect.

Replaying the original layer code twice on the same merged sphere yielded
16 different point bit patterns, with a largest displacement of
1.11 × 10⁻¹⁶ m in that comparison. Sorting the inward neighbours before
summing both displacements and lengths keeps all existing edge weights.
This is the only change to the ordinary trimmed mesh calculation. All four
checkpoints then had identical point bits, face connectivity, owners,
neighbours and patches in each pair of runs. This is a same-machine result.
It does not establish cross-platform bit identity.

## Checks run

* All 130 tests in `fluidcraft-mesh` passed, including the positive-volume
  reversed boundary, imported overlapping quads, equality at the jump limit,
  fixed slab, fully locked mesh and individual face guards.
* All 16 `fluidcraft-fv` tests in `auto_mesh::tests` passed. Both new API
  sphere tests passed through the Bash script on Linux. Native WSL and
  Windows were not exercised. The workspace-wide gates were not run.
* The stock 17.1 m/s sphere regression passed 100 steps on the reference
  before the neighbour sort. No drag, convergence or y+ claim is made for
  either modified mesh. No change to CPU or GPU solver code was needed.

## DFG import is a different failure

Using `scripts/dfg_mesh.py`, h = 0.0037 m, depth 0.01 m and MSH 4.1 on Linux,
we inspected the exported quadrilateral winding before import and signed FV
projections after import. Gmsh's minimum reported element Jacobian was
positive even in the failing run. The independent XY corner signs located
a reversed region in the generated file.

| Gmsh Python package | Algorithm | Cells | Reversed quads | Invalid internal projections | Max internal angle |
| --- | --- | ---: | ---: | ---: | ---: |
| 4.14.1, 4.15.0, 4.15.1, 4.15.2 | 8 | 20,119 | 0 | 0 | 34.40° |
| 5.0.0 | 8 | 19,782 | 3 | 2 | 174.60° |
| 5.0.0 | 6 after rejection | 22,360 | 0 | 0 | 38.47° |

On 5.0.0 all four signed corner determinants were negative for Gmsh tags
20521–20523. On import, five cells failed the volume/closure audit despite
positive volumes. Faces 39186 and 39188 pointed backwards near
(0.186, 0.303, 0.005) and (0.182, 0.304, 0.005) m. This reproduces the
reported failure pattern. The original file and generating version were
not available for an identity check.

The optional `--guard` checks the known XY orientation of this planar DFG
fixture, clears a failed mesh, switches from algorithm 8 to 6 and retries
once with the original size field, layer settings and subdivision. It refuses
to write a second failing candidate. This costs about 13% more cells here.
A general CAD surface may have a different normal. Do not apply this XY
test to arbitrary imports. The Rust checker uses oriented area vectors on
both internal and boundary faces, and never repairs topology by flipping
a normal. It reports the offending indices before any flow calculation.

## Studio and further validation

Studio already colours meshes by volume change. Select **Colour by → Volume
change**, then **Show bad cells**. With no metric selected the legacy count
applies. The mesh check already lists the worst cell centres per metric.
The follow-up adds pre-run histograms and a separate 3D view of the
worst volume pair, including its reciprocal ratio. Stage and layer analysis
and before/after comparisons are available in the sphere regression log.

Start the next validation set with a wedge, a tapered clearance, a concave
corner and a curved multi-part case. Record covered wall area, minimum
normal height, local growth, cap area, layer count, invalid faces, tail
percentiles and time. A fixed first layer preserves measured geometry.
The solved wall shear and y+ still require a flow comparison. For partial
coverage, carry explicit column IDs out of extrusion before enabling the
pass. Do not infer them from a contiguous cell range. Validate a split or
merge by its new local geometry and conservative interface matching, not
only a reduction in aggregate defect counts.

## Public design references

These informed independent experiments. No other CFD implementation was used.

* [OpenFOAM v13 user guide, sections 5.5.7–9](https://doc.cfd.direct/openfoam/user-guide-v13/snappyhexmesh)
  describes local displacement backoff, separate boundary and internal limits
  and a volume-ratio criterion. Skewness normalisations differ across tools.
* [Fluent Meshing, section 7.9](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/flu_ug/tgd_user_prism.html)
  describes keeping the first offset while compressing the rest of the stack,
  with local layer termination for unresolved collisions. Compare actual first
  heights for FluidCraft's Alike and Graded profiles before changing selection.
* [Simcenter STAR-CCM+ 2602](https://blogs.sw.siemens.com/simcenter/simcenter-star-ccm-2602-released/)
  discusses prism continuity at corners and hanging nodes. Use these as
  regression geometries. The article does not disclose the algorithm.
* [SimScale mesh quality](https://www.simscale.com/docs/simulation-setup/meshing/mesh-quality/)
  shows the worst adjacent volume ratio per cell. FluidCraft flags the smaller
  side only. Reversing the ratio alone does not reproduce its mask.
* [Gmsh reference manual](https://gmsh.info/doc/texinfo/gmsh.html)
  documents the 2D meshing algorithms and element quality queries.
* [Freitag, 1997](https://digital.library.unt.edu/ark%3A/67531/metadc691827/m2/1/high_res_d/505716.pdf)
  studies accepting local moves by quality and targeted optimisation for
  simplices. Here the objective and constraints use FluidCraft's FV polyhedra.
* [Numerow and Ollivier-Gooch, 2017](https://doi.org/10.2514/6.2017-3453)
  discuss front collisions and remeshing the intersection region.
  [Ye et al.](https://doi.org/10.1016/j.cja.2023.05.018) discuss spatial
  filtering and contiguous storage for front checks. Test a broad phase
  and local connectivity before parallelising competing point updates.
