# Turek & Hron FSI3: flapping flag behind a cylinder, density ratio 1 (Re 200) (`fsi-turek-hron-fsi3`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Flapping of an elastic flag behind a cylinder at Re 200 with a structure as dense as the fluid:
the added mass of the fluid is as large as the flag's own, so one exchange per step (explicit
coupling) is unstable and the coupling must iterate (Causin, Gerbeau & Nobile 2005). It is the
test of the implicit coupling's acceleration (IQN-ILS) and of the coupling at small time steps
(the flag flaps at about 5 Hz). Status not-validated: the case is meant for FluidCraft's
geometrically nonlinear finite-element solid; the full run has not been made.

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385: the benchmark's definition (geometry, Table 1 parameters) and its results for
  the finest levels. Code-to-code reference (no experiment): the authors' monolithic ALE
  finite-element solution, refined in space and time.
- reference.csv holds the 2006 FSI3 reference values as quoted (row "TurekHron") in Table 3 of
  the Feel++ documentation of the Turek-Hron FSI benchmark.

## Set-up
A 2D channel 2.5 m x 0.41 m with a rigid cylinder (radius 0.05 m, centre (0.2, 0.2) m, slightly
off the channel's centre line) and an elastic flag 0.35 m x 0.02 m fixed to its back, the flag's
tip A at (0.6, 0.2) m. Parabolic inflow (1.5 x the mean speed at the centre), zero gauge pressure
at the outlet, no slip elsewhere. Fluid and structure as in case.toml ([flow], [structure]).
In FluidCraft: a 2D polyhedral mesh one cell deep, the flag's three surfaces in one FSI coupling
with a finite-element solid (`model = "solid"`: `corner` (0.24899, 0.19, 0), `size` (0.35101, 0.02, mesh depth), `divisions` 16 x 2 x 1 or finer, `clamped` x_min, `plane_strain` z, St. Venant-Kirchhoff).
Mean inflow 2 m/s, ramped up over the first 2 s; a time step of 0.0005 s or less (at least 40 steps
per period of the 10.9 Hz drag oscillation); the values are taken over periods of the settled
oscillation.

## Results
None yet: the case has not been run as the benchmark (status `not-validated`). Re-run 2026-12-17 (release build): the smoke test passes in 0.7 s (once built). The benchmark itself needs the cylinder-and-flag mesh, which is not in the repository; the numbers in reference.csv (Turek and Hron 2006) are therefore not compared with anything yet. The finite-element solid it needs is tested alone against CSM1 to CSM3 and coupled to a flow in `fsi-solid-panel-vs-beam`. The quick tier
runs the coupled solver's smoke test instead (`implicit_panel_in_a_channel_stays_finite_and_converges`: a light panel under a liquid (strong added mass), IQN-ILS, every step converged).

## Tolerances
None yet. tolerances.toml gets the metrics of reference.csv with their tolerances when the full
case is run.

## Known limitations
- The solid is a block meshed with quadratic hexahedra, plane strain; its clamped end is a straight face at x = 0.24899 (the benchmark's is the cylinder's arc, a 0.29 % difference in length, the effect on the tip displacement is bracketed in `fsi-turek-hron-csm1`).
- Mesh morphing only: the flapping of FSI3 (tip moving about 0.035 m across a 0.41 m channel)
  is near what radial basis function morphing of a 2D mesh can follow without remeshing.

## How to run
`cargo xtask validate fsi-turek-hron-fsi3` runs the quick tier: `cargo test --release -p fluidcraft-fsi --test coupled`
with the filter in case.toml (seconds). The benchmark itself has no run yet.

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Feel++ documentation, Turek-Hron FSI benchmark (docs.feelpp.org/toolboxes/latest/fsi/TurekHron),
  Table 3: quotes the FSI3 reference values (only the table was read).
- docs/models/fsi.md (FluidCraft's FSI model and its references).
- Causin, P., Gerbeau, J.-F. and Nobile, F. (2005), Added-mass effect in the design of partitioned
  algorithms for fluid-structure problems, Comput. Methods Appl. Mech. Engrg. 194, 4506-4527.
- Degroote, J., Bathe, K.-J. and Vierendeels, J. (2009), Performance of a new partitioned procedure
  versus a monolithic procedure in fluid-structure interaction, Computers & Structures 87, 793-801.
- de Boer, A., van der Schoot, M. S. and Bijl, H. (2007), Mesh deformation based on radial basis
  function interpolation, Computers & Structures 85, 784-795.
