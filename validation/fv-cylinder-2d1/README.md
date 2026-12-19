# Cylinder in a channel, Re = 20, finite volume (`fv-cylinder-2d1`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

* **Purpose:** steady drag and pressure drop on a curved wall with the finite-volume solver
  (SIMPLEC, Rhie–Chow, wall forces from the pressure extrapolated to the wall), the same
  benchmark the lattice Boltzmann solver runs in `lbm-cylinder-2d1`.
* **Reference:** The [FEATFLOW 2D-1 results](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)
  provide the numerical reference values. The acceptance bands come from Schäfer & Turek (1996).
* **Set-up:** cylinder D = 0.1 at (0.2, 0.2) in a 2.2 × 0.41 channel, parabolic inflow
  U_max = 0.3, ν = 10⁻³, Re = 20; one cell thick. The checked-in coarse mesh
  `fv/tests/data/dfg_h010.msh` has 2,808 quadrilaterals and 60 faces on the cylinder.
  The mesh generator takes h = 0.01 as input and subdivides the elements before export.
* **Quick check:** `cargo xtask validate fv-cylinder-2d1` runs the coarse mesh. The solver test
  accepts 0.5% error in drag and pressure drop. Its pressure probes use a gradient reconstruction
  at the wall. The Studio project samples nearby cells, so its pressure readings can differ.

## One mesh, three answers

On the coarse mesh, drag was within 0.01% of FEATFLOW. Pressure drop was 0.14% high,
just above the 1996 paper's band of 0.1172–0.1176. Both pass the solver test.
Lift was 42.7% low. Its reference value is only 0.19% of the drag coefficient, so a small
absolute change makes a large relative difference. The test reports lift without using it
as a pass criterion.

## Repeat the mesh study

The [recorded runs](mesh-study.csv) include the actual face counts, iterations, coefficients,
pressure drop and signed percentage errors. To reproduce them from the repository root,
use Python with the Gmsh 4.15.0 module for the two finer grids. These commands use a POSIX shell.

```sh
mkdir -p target/dfg
export OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 scripts/dfg_mesh.py 0.005 target/dfg/medium.msh
python3 scripts/dfg_mesh.py 0.0025 target/dfg/fine.msh
cargo run --locked --release -p fluidcraft-fv --example dfg -- --csv \
  fv/tests/data/dfg_h010.msh target/dfg/medium.msh target/dfg/fine.msh > target/dfg/runs.csv
```

The example solves each mesh to an equation residual tolerance of 10⁻⁸. It exits with an
error if a mesh fails to converge in 5,000 iterations. Check that all three rows are present.
The percentage columns use the high-precision values in `reference.csv` before rounding.
