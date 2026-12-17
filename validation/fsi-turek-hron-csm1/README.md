# Turek & Hron CSM1 (`fsi-turek-hron-csm1`)

## Purpose
Structure-only test of the geometrically nonlinear solid before it is coupled: static deflection of an elastic flag under gravity.

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Values: FeatFlow benchmark page, CSM tests, finest level (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html).

## Set-up
The flag alone: 0.35101 m x 0.02 m (from the cylinder's surface to point A at its tip), clamped at its root, plane strain, rho_s 1000 kg/m3, nu_s 0.4, gravity 2 m/s2 along -y. FluidCraft: `Structure::Solid`, 16 x 2 x 1 quadratic hexahedra, St. Venant-Kirchhoff. mu_s = 0.5e6 Pa (E = 1.4 MPa).

## What to compare
Displacement of point A: ux = -7.18767e-3 m, uy = -66.1023e-3 m.

## Results
Not run as a full study. The quick tier runs the named test on a coarse mesh (seconds) and asserts the stated tolerance.

## Known limitations
Coarse meshes only; no refinement study yet.

## How to run
`cargo xtask validate fsi-turek-hron-csm1` (quick tier).

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Bathe, K.-J. (2014), Finite Element Procedures, 2nd ed., KJ Bathe; Bonet, J. and Wood, R. D. (2008), Nonlinear Continuum Mechanics for Finite Element Analysis, 2nd ed., Cambridge University Press (FluidCraft's solid, docs/models/fsi.md).
