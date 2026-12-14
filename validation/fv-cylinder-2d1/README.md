# Cylinder in a channel, Re = 20, finite volume (`fv-cylinder-2d1`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

* **Purpose:** steady drag and pressure drop on a curved wall with the finite-volume solver
  (SIMPLEC, Rhie–Chow, wall forces from the pressure extrapolated to the wall), the same
  benchmark the lattice Boltzmann solver runs in `lbm-cylinder-2d1`.
* **Reference:** DFG benchmark 2D-1, Schäfer & Turek (1996); reference values from the FEATFLOW
  high-accuracy results, accepted band from the 1996 paper (numerical benchmark, code-to-code).
* **Set-up:** cylinder D = 0.1 at (0.2, 0.2) in a 2.2 × 0.41 channel, parabolic inflow
  U_max = 0.3, ν = 10⁻³, Re = 20; one cell thick. The checked-in coarse mesh
  `fv/tests/data/dfg_h010.msh` from `scripts/dfg_mesh.py 0.01`: 2 808 quadrilaterals, D/10 at
  the cylinder (31 cells round it). Steady SIMPLEC to residuals of 10⁻⁸.
* **Result (2026-12-03):** C_D 5.5790 (−0.01 %, inside the band) and Δp 0.11768 (+0.14 %, just
  above the band of 0.1172–0.1176). The lift is 0.00608 (−43 %): it is 0.2 % of the drag and needs a smooth surface
  mesh; on the finer meshes of the example it lands within 3 %.
* **Tolerances:** 0.5 % on C_D and Δp, asserted by the test (`tolerances.toml`).
* **Known limitations:** the suite reruns the coarse mesh only; the finer meshes need Gmsh
  (`scripts/dfg_mesh.py`) and run with `cargo run --release -p fluidcraft-fv --example dfg`.
* **How to run:** `cargo xtask validate fv-cylinder-2d1` (about 10 s after the build).
