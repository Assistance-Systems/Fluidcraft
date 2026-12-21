# Outer prism quality experiment

These are explicit pre-solve operations on complete, uncoupled wall stacks.
The default generator and solver settings are unchanged. The aim is to
reduce large spacing jumps without moving the wall or the first cap.
Check both the geometry and a matched flow case before adopting a change.

## Run the optional pass

Use an adaptive `AutoMesh` before allocating fields, with all the layered
wall patch names in `walls`. The tests use this sequence.

```rust
use fluidcraft_fv::auto_mesh::{balance_core, improve_prisms};
use fluidcraft_mesh::optimise::transition::handoff::profile;

balance_core(&mut mesh, &walls, 5)?;
let before = profile::examine(&mesh.mesh, &walls, &mesh.layers)?;
let budget = 0; // Start with fixed connectivity.
let changes = improve_prisms(&mut mesh, &walls, budget)?;
let after = profile::examine(&mesh.mesh, &walls, &mesh.layers)?;
```

- Set the budget to zero to preserve connectivity. A positive budget permits a local core split if movement leaves weak transitions. A split can renumber faces. Resolve patch faces again afterwards. The budget limits the number of added cells accepted, not the cost of trying a split.
- `enhance_prisms` exposes the movement stage alone. It tries three fractions of a displacement along shared extrusion edges. Ambiguous edges and boundary points stay fixed. If there are at least three layers, the last two increments can share the adjustment. Two-layer stacks keep their first cap fixed.
- Test the signed projected spacing and volume, cell and face quality, and the spacing across every cap. Roll back failing neighbourhoods. Recheck the optional free-core motion against the initial mesh. Rank successful trials by recovered wall area and prefer the smaller step on a tie.
- `changes.outer.recovered_area` counts movement only. Inspect `added_cells` and `split_warning` and use the final profile to include the split. A split that increases peak warpage or concavity is explicitly flagged. Compare it with the zero-budget result before choosing a mesh. The original extrusion estimates still describe layer construction. Use the measured profile for current thickness.

## Reproduce the geometry checks

```bash
bash scripts/test-mesh-validation.sh --geometry
cargo test --release --locked -p fluidcraft-fv --test mesh_challenges -- \
  --ignored --exact rotated_prism_challenges --nocapture
cargo test --release --locked -p fluidcraft-fv --test periodic -- --nocapture
bash scripts/test-mesh-validation.sh --transition
```

The geometry script prints its output directory. Each complete adaptive
case writes CSV and VTU files for three stages, such as
`plates-adaptive`, `plates-balanced` and `plates-enhanced`. The plate and wedge cases also export `fixed` for the zero-budget pass.
CSV rows follow patch and wall-face order. Match positions and areas
after a split. A missing or coupled stack makes the profile fail explicitly.
VTU fields `weak`, `last_to_core` and `column_warpage_deg` use -1 outside
the prism cells. `gradient_reciprocal` covers the whole mesh.

The ratio is the last projected prism height divided by twice the normal
distance from the cap to the first core centre. Below 0.2 counts as weak.
The three `ring` values are cumulative minima of adjacent volume ratios
up to three core face hops, including lateral paths. The column's
`non_ortho_deg` uses the cell centre to face centre direction. The
standard mesh check uses the connection between cell centres.
The reciprocal gradient score measures directional coverage of the
weighted least-squares stencil, with empty directions removed. It does
not measure absolute errors due to short distances. Geometry reports
use a fixed scalar boundary condition. Flow reports use pressure.

### Measurements on synthetic fixtures

Baseline `61ec5bb`, Linux CPU, two Rayon threads, Rust 1.100.1, release
with opt-level 2, 16 codegen units and LTO off. The exported plate and wedge CSVs matched byte for byte on repeat runs. These are development fixtures. The movement fractions and bounds were tuned on the plate
and wedge cases.

| Case | Generated | Balanced | Fixed connectivity | With 1% cell budget | Added cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| Opposing plates, 11,332 cells | 800 | 332 | 99 | 0 | 99 |
| Sharp wedge, 9,528 cells | 288 | 44 | 32 | 20 | 8 |
| Tapered gap, 157,736 cells | 0 | 0 | 0 | 0 | 0 |

The four central columns count weak wall faces. Movement alone met the
50% weak-area reduction goal on the plates. The wedge needed local splits
to meet it. The fixed pass retains 0.386719 m² and 0.071560 m² of weak
area respectively. Its whole-mesh peak warpage and concavity stayed
unchanged on both geometries.

With the 1% budget, the plate case went from 1.296875 m² of weak area
to zero. Of the 332 weak faces, 256 faced into the slot. The wedge went from 0.109375 m² to
0.029215 m², a 73.3% decrease. The remaining weak faces are on the base
near the two sharp ends. Wall coverage, four layers and the actual first
spacing were preserved. On the plates the smallest first spacing was
already 3.268 mm versus a 4.375 mm request. The prism pass does not undo
that thinning. The fin, bracket, curved pair and tapered gap retained
zero weak transitions after balancing.

Some indicators moved in opposite directions. Peak column warpage on the
plates rose from 1.377° to 1.670° and the lowest column gradient score
fell from 0.9127 to 0.9006. Whole-mesh peak concavity on the plates rose from 0.05094 to 0.14282 after splitting. On the wedge, whole-mesh peak warpage rose from 28.59° to 38.87°. The positive-budget run flags both increases. Peak mesh skewness and non-orthogonality
did not increase in the six fixtures. Neither the weak count nor a
single shape metric establishes solver stability.

Two held-out rotated and translated tapered slots retained zero weak
transitions. The two extra ridge heights (0.375 and 0.625 m on a 1 m
base) exceeded the generator's skewness limit before prism adjustment.
The diagnostic reports those rejections separately. Halving the surface size alone to 0.03125 m also produced rejections for both extra ridges.

### Periodic flow

Generate three layers before coupling the ends. In the 3D test the
outer surface of one stack has a local depression of 1.2 mm. The pass
moves 50 points and removes 32 weak transitions. The bulk velocity is
one and the channel has unit height.

| 3D channel | Pressure gradient | Mean wall shear | Peak cell flux defect / bulk flux |
| --- | ---: | ---: | ---: |
| Analytical | 0.12 | 0.06 | 0 |
| Depressed cap | 0.11962774 | 0.05981392 | 1.89e-17 |
| Adjusted cap | 0.11962793 | 0.05981399 | 3.15e-18 |

Both solutions meet the 1% pressure-gradient and 5% shear tolerances.
The flux differences are at roundoff scale. A 2D control with all cap
points on empty planes stays fixed.

## Transient SST diagnostics

Run each mode separately so a strict convergence failure remains visible
and does not prevent other modes from running. Use the same thread count,
time step, startup, sampling window and outer iteration budget for each
comparison.

```bash
FC_MESH_GRIDS=0.5 FC_MESH_MODES=enhanced FC_MESH_HOTSPOTS=1 \
FC_MESH_DT_STAR=0.01 FC_MESH_OUTER=200 FC_MESH_WARMUP=30 \
FC_MESH_SAMPLES=10 FC_MESH_REQUIRE_CONVERGED=1 \
bash scripts/test-mesh-validation.sh --transient

# Replace RUN with the directory printed by the script.
python3 scripts/mesh-hotspots.py RUN/hotspots-*.csv --top 5
```

Use `adaptive` for the original mesh, `balanced` for core motion and
`enhanced` for core motion followed by the optional prism pass. Each
hotspot file records the maximum local Courant number and the maximum
absolute cell flux imbalance times dt divided by volume per step. An
empty ratio means no associated complete column. The summary ranks
cells by how often they contain the largest value, then by magnitude.
Cell numbers are specific to one mesh. Inspect coordinates when
comparing runs. A peak does not identify the cause of non-convergence.

### Sphere results and limitations

The 61,612-cell sphere starts with 1,320 weak transitions. Five permitted
core sweeps resolve all of them in three sweeps. The outer pass makes
zero moves on that mesh. This isolates the effect of core balancing.
The changed 3D channel above exercises the outer pass directly.

For the long comparison use 40 warmup steps, 80 samples and a dimensionless
time step of 0.01. The adaptive run converged at all 120 steps. The balanced
run hit the 1,460 s process timeout after reporting step 100. Its first
94 complete saved rows include four failures at steps 3, 34, 35 and 79.
There is no complete 120-step result for that mode. On the matched first
94 rows the adaptive run used 938 outer iterations and the balanced one
used 1,963. The cap was 200 per step in both runs.

Compare only the common startup window through dimensionless time 0.1.
For the smaller step use 14 warmup steps and six samples. Totals below
include startup and all steps in the window.

| Time step | Steps | Mesh | Outer iterations | Unconverged steps | Peak CFL |
| ---: | ---: | --- | ---: | ---: | ---: |
| 0.01 | 10 | Adaptive | 182 | 0 | 1.3694 |
| 0.01 | 10 | Balanced | 359 | 1 | 1.3753 |
| 0.005 | 20 | Adaptive | 236 | 0 | 0.6935 |
| 0.005 | 20 | Balanced plus outer pass | 218 | 0 | 0.6968 |

The smaller step cleared the early failure on the balanced mesh. This
short comparison does not establish long-run stability or a speedup.
The runs shared CPUs and the startup drag still drifted. Do not use
these samples as steady drag coefficients.

In the first 40 adaptive steps the maximum Courant number was in a
weak column or its adjacent core cell 40 times and the largest local
flux defect 32 times. Despite this, all 40 steps converged. The repeat
with balancing reached the iteration limit even with zero weak columns.
The diagnostic repeat saved local extrema for 36 steps before a 990 s
timeout. It reproduced the failures at steps 3, 34 and 35. On step 35
the largest local flux defect was 9.90e-6 in cell 29494 with a spacing
ratio of 0.2033 and a gradient score of 0.9916. The adaptive mesh had
a smaller peak defect (5.17e-7 over 40 steps). A favorable stencil
score alone also misses this case.

Keep the pass opt-in. The next comparison should repeat the shorter
time step over the full window, log residuals by equation and test a
geometry that needs both a prism change and a turbulent flow solve.
