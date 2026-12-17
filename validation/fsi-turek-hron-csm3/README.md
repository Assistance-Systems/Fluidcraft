# Turek & Hron CSM3 (`fsi-turek-hron-csm3`)

## Purpose
Structure-only dynamic test: gravity suddenly switched on, undamped oscillation of the tip about its static value.

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Values: FeatFlow benchmark page, CSM tests, finest level (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html) (the bracketed 1.0995 in the CSM3 row is the oscillation frequency in Hz; the page does not label it, so this reading is to be confirmed against the paper's table).

## Set-up
The flag alone: 0.35101 m x 0.02 m (from the cylinder's surface to point A at its tip), clamped at its root, plane strain, rho_s 1000 kg/m3, nu_s 0.4, gravity 2 m/s2 along -y. FluidCraft: `Structure::Solid`, 16 x 2 x 1 quadratic hexahedra, St. Venant-Kirchhoff. mu_s = 0.5e6 Pa; time step 0.01 s, rho_inf 1.

## What to compare
ux(A) = -14.305e-3 +- 14.305e-3 m, uy(A) = -63.607e-3 +- 65.160e-3 m (mean +- amplitude), frequency 1.0995 Hz.

## Results
Not run as a full study. The quick tier runs the named test on a coarse mesh (seconds) and asserts the stated tolerance.

## Known limitations
Coarse meshes only; no refinement study yet.

## How to run
`cargo xtask validate fsi-turek-hron-csm3` (quick tier).

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Bathe, K.-J. (2014), Finite Element Procedures, 2nd ed., KJ Bathe; Bonet, J. and Wood, R. D. (2008), Nonlinear Continuum Mechanics for Finite Element Analysis, 2nd ed., Cambridge University Press (FluidCraft's solid, docs/models/fsi.md).
