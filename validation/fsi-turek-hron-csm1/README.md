# Turek & Hron CSM1 (`fsi-turek-hron-csm1`)

**Status: validated.** The tip displacement of the flag agrees with the benchmark's finest level to 1.548 % (ux) and 0.889 % (uy) on the 16 x 2 mesh of the quick tier, to 0.257 % and 0.140 % on 64 x 8 and to 0.429 % and 0.237 % on 128 x 16 (full tier). The error does not shrink below that: extrapolated to a mesh-independent solution it is about 0.5 % (ux) and 0.3 % (uy). The remainder is the straight root of the block, not the solid: the benchmark lies between the blocks of the two root lengths (see Results).

## Purpose
Structure-only test of the geometrically nonlinear solid before it is coupled: static deflection of an elastic flag under gravity (about a fifth of its length).

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Values: FeatFlow benchmark page, CSM tests, finest level 5+1 (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html), read 2026-12-17: ux(A) = -7.18767e-3 m, uy(A) = -66.1023e-3 m.

## Set-up
The flag alone: 0.35101 m x 0.02 m (from the cylinder's surface to point A at its tip), clamped at its root, plane strain, rho_s 1000 kg/m3, nu_s 0.4, gravity 2 m/s2 along -y. FluidCraft: `Structure::Solid`, quadratic hexahedra (16 x 2 x 1 in the quick tier, 32 x 4 x 1 and 64 x 8 x 1 in the mesh study, 128 x 16 x 1 in the full tier), St. Venant-Kirchhoff, load applied in steps. mu_s = 0.5e6 Pa (E = 1.4 MPa).

## What to compare
Displacement of point A: ux = -7.18767e-3 m, uy = -66.1023e-3 m.

## Results
Measured 2026-12-17, release build (`cargo test --release -p fluidcraft-fsi --test solid_csm csm1_and_csm2_converge -- --ignored --nocapture`; the 128 x 16 row: `--test solid_csm_fine -- --ignored --nocapture`), error against the benchmark:

| Mesh (elements along x, y) | ux(A) [m] | error | uy(A) [m] | error |
| --- | --- | --- | --- | --- |
| 16 x 2 | -7.07638e-3 | -1.548 % | -65.5148e-3 | -0.889 % |
| 32 x 4 | -7.16962e-3 | -0.251 % | -66.0040e-3 | -0.149 % |
| 64 x 8 | -7.20611e-3 | +0.257 % | -66.1945e-3 | +0.140 % |
| 128 x 16 | -7.21848e-3 | +0.429 % | -66.2592e-3 | +0.237 % |
| Benchmark | -7.18767e-3 | | -66.1023e-3 | |

The error falls by a factor of 6 from 16 x 2 to 32 x 4, changes sign at 64 x 8 and keeps growing at 128 x 16 (+0.43 % in ux, +0.24 % in uy): the flag is a straight-rooted block 0.35101 m long, while the benchmark's flag is clamped on the cylinder's arc (0.35 m long on the centre line, 0.35101 m on its two edges), so the block is a little too long and its tip too soft, and on the coarse meshes the stiffness of the discretisation hid it. The successive changes of ux over the last three meshes fall by a factor of about 3 (2.55 and 2.95 in ux); extrapolating with that factor (an estimate, not a measurement) puts the mesh-independent solution of the 0.35101 m block +0.5 % (ux) and +0.3 % (uy) from the benchmark. The tests `the_benchmarks_arc_root_lies_between_the_two_straight_roots` (64 x 8) and `csm1_and_csm2_on_the_128_by_16_mesh_with_the_two_straight_roots` (128 x 16) separate this from the model:

| Straight root | ux(A), 64 x 8 [m] | uy(A), 64 x 8 [m] | ux(A), 128 x 16 [m] | uy(A), 128 x 16 [m] |
| --- | --- | --- | --- | --- |
| block 0.35 m long | -7.06770e-3 | -65.4678e-3 | -7.07982e-3 | -65.5318e-3 |
| benchmark | -7.18767e-3 | -66.1023e-3 | -7.18767e-3 | -66.1023e-3 |
| block 0.35101 m long | -7.20611e-3 | -66.1945e-3 | -7.21848e-3 | -66.2592e-3 |

The benchmark lies between the two blocks on both meshes: 87 % of the way to the longer one on 64 x 8 in all four numbers (ux and uy of CSM1 and CSM2) and 77.7 to 78.4 % on 128 x 16 (CSM1: 77.8 % in ux and 78.4 % in uy; CSM2: 77.7 % and 78.4 %). The position changes with the mesh; if the short block converges at the same rate as the long one it tends to about 74 % (an estimate), i.e. the benchmark's flag acts like a straight-rooted flag about 0.3507 m long, between the centre line's 0.35 m and the edges' 0.35101 m. So the differences left (+0.43 % in ux, +0.24 % in uy at 128 x 16) are of the size of the geometry and no model error is needed to explain them; the arc is not meshed, so this does not exclude a model error of a few tenths of a per cent.

## Tolerances
The coarse run asserts ux within 3 % and uy within 2 % of the benchmark (-1.548 % and -0.889 % measured). The mesh study asserts that the error at 32 x 4 is under 0.3 of the 16 x 2 error (measured 0.16 to 0.17) and that at 64 x 8 ux is within 0.35 % and uy within 0.2 % (measured +0.257 % and +0.140 %). The 64 x 8 limits are the measured values with a margin; they are not a claim for finer meshes (+0.43 % in ux, +0.24 % in uy at 128 x 16). The full-tier test on 128 x 16 asserts that the benchmark lies strictly between the two blocks and 60 to 95 % of the way to the longer one in ux and uy (measured 77.8 % and 78.4 %); it asserts no limit on the longer block's own error, which the bracket attributes to the root: a limit below +0.5 % in ux would test the straight root and not the solid. To first order a linear solid gives ux(A) = 0 (the tip centre lies on the neutral axis), so the ux comparison tests the geometric nonlinearity directly; in CSM1 the foreshortening is 7 mm of the 66 mm deflection.

## Known limitations
* The root is straight; the cylinder is not meshed, so the arc root's difference of 0.00101 m (0.29 % of the length) between its edges and its centre line is bracketed (above), not reproduced. The bracket shows that the benchmark's values are consistent with the root geometry, not that the root is the only cause.
* Static load only; the flag's dynamic response is `fsi-turek-hron-csm3`, the solid coupled to a flow is `fsi-solid-panel-vs-beam`, and the cylinder-and-flag set-ups FSI1 to FSI3 are not run (see their READMEs).
* One element through the plane (plane strain in z).

## How to run
`cargo xtask validate fsi-turek-hron-csm1` (quick tier: the 16 x 2 mesh, a second); `cargo xtask validate fsi-turek-hron-csm1 --tier standard` adds the mesh study (35 s) and the arc-root bracketing (58 s); `cargo xtask validate fsi-turek-hron-csm1 --tier full` adds the 128 x 16 meshes of CSM1 and CSM2 together (342 s on two cores, 720 MB peak).

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Bathe, K.-J. (2014), Finite Element Procedures, 2nd ed., KJ Bathe; Bonet, J. and Wood, R. D. (2008), Nonlinear Continuum Mechanics for Finite Element Analysis, 2nd ed., Cambridge University Press (FluidCraft's solid, docs/models/fsi.md).
