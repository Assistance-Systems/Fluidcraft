# Khalak & Williamson: vortex-induced vibration of a cylinder on springs, low mass and damping (`fsi-khalak-williamson-viv`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Vortex-induced vibration (VIV) of a rigid cylinder on springs, free to move across the flow: as
the flow speed passes the cylinder's natural frequency the vortex shedding locks onto the motion and
the cylinder vibrates with amplitudes near one diameter (initial, upper and lower branches at low
mass-damping). It checks the spring-mounted body model, the transient coupling at moderate added
mass (a cylinder about as dense as water) and the morphing of a moving body.

## Reference
- Khalak, A. and Williamson, C. H. K. (1997), Fluid forces and dynamics of a hydroelastic structure with very low mass and damping, Journal of Fluids and Structures 11, 973-982: experiment in a water channel (amplitude and frequency
  response against reduced velocity). Values to be digitised (see reference.csv).

## Set-up
An elastically mounted rigid cylinder in water, free to move across the flow only, with the mass
ratio and damping of the experiment (to be taken from the paper). In FluidCraft: a 2D polyhedral
mesh, the cylinder's surface in one FSI coupling with a `spring_mount` structure (free y, the
spring stiffness from the natural frequency, the damping from the mass-damping), runs swept over
the reduced velocity U* = U / (f_n D), each long enough for the response to settle.

## Results
None yet: the case has not been run as the benchmark (status `not-validated`). The quick tier
runs the coupled solver's smoke test instead (`spring_mounted_and_modal_panels_stay_finite`: a rigid panel on a spring moves across the flow only, every step converged).

## Tolerances
None yet. tolerances.toml gets the metrics of reference.csv with their tolerances when the full
case is run.

## Known limitations
- The experiment's Reynolds numbers (thousands and above) have a turbulent wake and a 3D
  shedding; a 2D laminar run reproduces the lock-in only qualitatively (lower peak amplitude, no
  upper branch). A 3D or turbulence-resolving run is needed for the upper branch.
- Mesh morphing only: amplitudes near one diameter are near what radial basis function morphing
  can follow; for the upper branch an overset mesh would be better.

## How to run
`cargo xtask validate fsi-khalak-williamson-viv` runs the quick tier: `cargo test --release -p fluidcraft-fsi --test coupled`
with the filter in case.toml (seconds). The benchmark itself has no run yet.

## Sources (clean-room)
- Khalak, A. and Williamson, C. H. K. (1997), Fluid forces and dynamics of a hydroelastic structure with very low mass and damping, Journal of Fluids and Structures 11, 973-982.
- docs/models/fsi.md (FluidCraft's FSI model and its references).
- Causin, P., Gerbeau, J.-F. and Nobile, F. (2005), Added-mass effect in the design of partitioned
  algorithms for fluid-structure problems, Comput. Methods Appl. Mech. Engrg. 194, 4506-4527.
- Degroote, J., Bathe, K.-J. and Vierendeels, J. (2009), Performance of a new partitioned procedure
  versus a monolithic procedure in fluid-structure interaction, Computers & Structures 87, 793-801.
- de Boer, A., van der Schoot, M. S. and Bijl, H. (2007), Mesh deformation based on radial basis
  function interpolation, Computers & Structures 85, 784-795.
