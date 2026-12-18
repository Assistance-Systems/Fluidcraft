# Turek & Hron CSM2 (`fsi-turek-hron-csm2`)

**Status: validated.** The tip displacement of the flag agrees with the benchmark's finest level to 1.590 % (ux) and 0.916 % (uy) on the 16 x 2 mesh of the quick tier, to 0.267 % and 0.146 % on 64 x 8 and to 0.445 % and 0.248 % on 128 x 16 (full tier). The error does not shrink below that: extrapolated to a mesh-independent solution it is about 0.5 % (ux) and 0.3 % (uy). The remainder is the straight root of the block, not the solid: the benchmark lies between the blocks of the two root lengths (see Results).

## Purpose
Structure-only static test, four times stiffer than CSM1 (smaller deflection, nearly linear).

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Values: FeatFlow benchmark page, CSM tests, finest level 5+1 (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html), read 2026-12-17: ux(A) = -0.469000e-3 m, uy(A) = -16.9739e-3 m.

## Set-up
The flag alone: 0.35101 m x 0.02 m (from the cylinder's surface to point A at its tip), clamped at its root, plane strain, rho_s 1000 kg/m3, nu_s 0.4, gravity 2 m/s2 along -y. FluidCraft: `Structure::Solid`, quadratic hexahedra (16 x 2 x 1 in the quick tier, 32 x 4 x 1 and 64 x 8 x 1 in the mesh study, 128 x 16 x 1 in the full tier), St. Venant-Kirchhoff, load applied in steps. mu_s = 2.0e6 Pa (E = 5.6 MPa).

## What to compare
Displacement of point A: ux = -0.469000e-3 m, uy = -16.9739e-3 m.

## Results
Measured 2026-12-17, release build (`cargo test --release -p fluidcraft-fsi --test solid_csm csm1_and_csm2_converge -- --ignored --nocapture`; the 128 x 16 row: `--test solid_csm_fine -- --ignored --nocapture`), error against the benchmark:

| Mesh (elements along x, y) | ux(A) [m] | error | uy(A) [m] | error |
| --- | --- | --- | --- | --- |
| 16 x 2 | -0.461541e-3 | -1.590 % | -16.8184e-3 | -0.916 % |
| 32 x 4 | -0.467790e-3 | -0.258 % | -16.9479e-3 | -0.153 % |
| 64 x 8 | -0.470252e-3 | +0.267 % | -16.9987e-3 | +0.146 % |
| 128 x 16 | -0.471088e-3 | +0.445 % | -17.0159e-3 | +0.248 % |
| Benchmark | -0.469000e-3 | | -16.9739e-3 | |

The error falls by a factor of 6 from 16 x 2 to 32 x 4, changes sign at 64 x 8 and keeps growing at 128 x 16 (+0.45 % in ux, +0.25 % in uy): the flag is a straight-rooted block 0.35101 m long, while the benchmark's flag is clamped on the cylinder's arc (0.35 m long on the centre line, 0.35101 m on its two edges), so the block is a little too long and its tip too soft, and on the coarse meshes the stiffness of the discretisation hid it. The successive changes of ux over the last three meshes fall by a factor of about 3 (2.54 and 2.95 in ux); extrapolating with that factor (an estimate, not a measurement) puts the mesh-independent solution of the 0.35101 m block +0.5 % (ux) and +0.3 % (uy) from the benchmark. The tests `the_benchmarks_arc_root_lies_between_the_two_straight_roots` (64 x 8) and `csm1_and_csm2_on_the_128_by_16_mesh_with_the_two_straight_roots` (128 x 16) separate this from the model:

| Straight root | ux(A), 64 x 8 [m] | uy(A), 64 x 8 [m] | ux(A), 128 x 16 [m] | uy(A), 128 x 16 [m] |
| --- | --- | --- | --- | --- |
| block 0.35 m long | -0.460890e-3 | -16.8046e-3 | -0.461708e-3 | -16.8216e-3 |
| benchmark | -0.469000e-3 | -16.9739e-3 | -0.469000e-3 | -16.9739e-3 |
| block 0.35101 m long | -0.470252e-3 | -16.9987e-3 | -0.471088e-3 | -17.0159e-3 |

The benchmark lies between the two blocks on both meshes: 87 % of the way to the longer one on 64 x 8 in all four numbers (ux and uy of CSM1 and CSM2) and 77.7 to 78.4 % on 128 x 16 (CSM1: 77.8 % in ux and 78.4 % in uy; CSM2: 77.7 % and 78.4 %). The position changes with the mesh; if the short block converges at the same rate as the long one it tends to about 74 % (an estimate), i.e. the benchmark's flag acts like a straight-rooted flag about 0.3507 m long, between the centre line's 0.35 m and the edges' 0.35101 m. So the differences left (+0.45 % in ux, +0.25 % in uy at 128 x 16) are of the size of the geometry and no model error is needed to explain them; the arc is not meshed, so this does not exclude a model error of a few tenths of a per cent.

## Tolerances
The coarse run asserts ux within 6 % and uy within 2 % of the benchmark (-1.590 % and -0.916 % measured). The mesh study asserts that the error at 32 x 4 is under 0.3 of the 16 x 2 error (measured 0.16 to 0.17) and that at 64 x 8 ux is within 0.35 % and uy within 0.2 % (measured +0.267 % and +0.146 %). The 64 x 8 limits are the measured values with a margin; they are not a claim for finer meshes (+0.45 % in ux, +0.25 % in uy at 128 x 16). The full-tier test on 128 x 16 asserts that the benchmark lies strictly between the two blocks and 60 to 95 % of the way to the longer one in ux and uy (measured 77.7 % and 78.4 %); it asserts no limit on the longer block's own error, which the bracket attributes to the root: a limit below +0.5 % in ux would test the straight root and not the solid. To first order a linear solid gives ux(A) = 0 (the tip centre lies on the neutral axis), so the ux comparison tests the geometric nonlinearity directly; in CSM2 the foreshortening is 0.47 mm of the 17 mm deflection.

## Known limitations
* The root is straight; the cylinder is not meshed, so the arc root's difference of 0.00101 m (0.29 % of the length) between its edges and its centre line is bracketed (above), not reproduced. The bracket shows that the benchmark's values are consistent with the root geometry, not that the root is the only cause.
* Static load only; the flag's dynamic response is `fsi-turek-hron-csm3`, the solid coupled to a flow is `fsi-solid-panel-vs-beam`, and the cylinder-and-flag set-ups FSI1 to FSI3 are not run (see their READMEs).
* One element through the plane (plane strain in z).

## How to run
`cargo xtask validate fsi-turek-hron-csm2` (quick tier: the 16 x 2 mesh, a second); `cargo xtask validate fsi-turek-hron-csm2 --tier standard` adds the mesh study (35 s) and the arc-root bracketing (58 s); `cargo xtask validate fsi-turek-hron-csm2 --tier full` adds the 128 x 16 meshes of CSM1 and CSM2 together (342 s on two cores, 720 MB peak).

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Bathe, K.-J. (2014), Finite Element Procedures, 2nd ed., KJ Bathe; Bonet, J. and Wood, R. D. (2008), Nonlinear Continuum Mechanics for Finite Element Analysis, 2nd ed., Cambridge University Press (FluidCraft's solid, docs/models/fsi.md).
