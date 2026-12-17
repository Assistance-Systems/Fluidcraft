# Turek & Hron FSI1: steady flexible flag behind a cylinder (Re 20) (`fsi-turek-hron-fsi1`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Steady fluid-structure interaction: laminar flow (Re 20) bends an elastic flag fixed behind a
cylinder a little (tip deflection about 0.8 mm, 0.2 % of its length). It checks the load transfer
from the fluid to the structure (pressure and friction on the flag), the structure's static
response, the mesh morphing and the steady coupling (the structure solved statically every few
flow iterations). The small deflection suits FluidCraft's linear beam; the finite-element solid (`model = "solid"`, as in fsi-turek-hron-csm1) can be used as well.

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385: the benchmark's definition (geometry, Table 1 parameters) and its results for
  the finest levels. Code-to-code reference (no experiment): the authors' monolithic ALE
  finite-element solution, refined in space and time.
- Turek, S., Hron, J., Razzaq, M., Wobker, H. and Schaefer, M. (2010), Numerical benchmarking of fluid-structure interaction: a comparison of different discretization and solution approaches, in: Bungartz, H.-J., Mehl, M. and Schaefer, M. (eds.), Fluid Structure Interaction II, Lecture Notes in Computational Science and Engineering 73, Springer: Table 2, the finest-level FSI1 results of
  their method 3, typed into reference.csv. The FSI1 table of the 2006 proposal is to be digitised.

## Set-up
A 2D channel 2.5 m x 0.41 m with a rigid cylinder (radius 0.05 m, centre (0.2, 0.2) m, slightly
off the channel's centre line) and an elastic flag 0.35 m x 0.02 m fixed to its back, the flag's
tip A at (0.6, 0.2) m. Parabolic inflow (1.5 x the mean speed at the centre), zero gauge pressure
at the outlet, no slip elsewhere. Fluid and structure as in case.toml ([flow], [structure]).
In FluidCraft: a 2D polyhedral mesh one cell deep, the flag's three surfaces in one FSI coupling
with a cantilever beam from the cylinder to A (`root` (0.249, 0.2, z), `tip` (0.6, 0.2, z),
`normal` (0, 1, 0)), its area and second moment per the mesh's depth.
Steady flow: mean inflow 0.2 m/s; the structure is solved statically.

## Results
None yet: the case has not been run as the benchmark (status `not-validated`). Re-run 2026-12-17 (release build): the smoke test passes in 0.6 s (once built). The benchmark itself needs the cylinder-and-flag mesh, which is not in the repository (the repository's coupled examples are a channel with a panel, and the DFG cylinder without a flag); the numbers in reference.csv (Turek et al. 2010) are therefore not compared with anything yet. The finite-element solid that FSI1 to FSI3 need is tested alone against CSM1 to CSM3 (`fsi-turek-hron-csm1/2/3`) and coupled to a flow against the beam in `fsi-solid-panel-vs-beam`. The quick tier
runs the coupled solver's smoke test instead (`steady_panel_settles_under_the_static_load`: a panel forming the floor of a channel settles under steady flow).

## Tolerances
None yet. tolerances.toml gets the metrics of reference.csv with their tolerances when the full
case is run.

## Known limitations
- The built-in beam is linear (Euler-Bernoulli, small rotations); the benchmark's flag is a
  St. Venant-Kirchhoff solid. Deflections of more than a few per cent of the flag's length need a
  geometrically nonlinear structure (an external solver over the FSI protocol).
- The flag is modelled as a beam along its centre line, carrying the surfaces of the flag; the
  short part inside the cylinder and the thickness's own bending are not modelled.

## How to run
`cargo xtask validate fsi-turek-hron-fsi1` runs the quick tier: `cargo test --release -p fluidcraft-fsi --test coupled`
with the filter in case.toml (seconds). The benchmark itself has no run yet.

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Turek, S., Hron, J., Razzaq, M., Wobker, H. and Schaefer, M. (2010), Numerical benchmarking of fluid-structure interaction: a comparison of different discretization and solution approaches, in: Bungartz, H.-J., Mehl, M. and Schaefer, M. (eds.), Fluid Structure Interaction II, Lecture Notes in Computational Science and Engineering 73, Springer.
- docs/models/fsi.md (FluidCraft's FSI model and its references).
- Causin, P., Gerbeau, J.-F. and Nobile, F. (2005), Added-mass effect in the design of partitioned
  algorithms for fluid-structure problems, Comput. Methods Appl. Mech. Engrg. 194, 4506-4527.
- Degroote, J., Bathe, K.-J. and Vierendeels, J. (2009), Performance of a new partitioned procedure
  versus a monolithic procedure in fluid-structure interaction, Computers & Structures 87, 793-801.
- de Boer, A., van der Schoot, M. S. and Bijl, H. (2007), Mesh deformation based on radial basis
  function interpolation, Computers & Structures 85, 784-795.
