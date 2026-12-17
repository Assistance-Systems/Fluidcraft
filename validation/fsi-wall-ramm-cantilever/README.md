# Wall & Ramm: flexible cantilever in the wake of a square cylinder (Re 333) (`fsi-wall-ramm-cantilever`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Vortex-induced vibration of a thin, light cantilever in the wake of a square cylinder in air:
the shedding of the square (Re 333) excites the cantilever near its first natural frequency and
it settles to large, periodic bending. It checks the transient coupling at a high density ratio
(the structure about 85 times denser than air, so the added mass is small), the load transfer of
an unsteady wake and the morphing of large bending.

## Reference
- Wall, W. A. and Ramm, E. (1998), Fluid-structure interaction based upon a stabilized (ALE) finite element method, in: Idelsohn, S., Onate, E. and Dvorkin, E. (eds.), Computational Mechanics - New Trends and Applications, Proc. 4th World Congress on Computational Mechanics, CIMNE, Barcelona: the set-up and the computed tip displacement history
  (code-to-code reference: their stabilized ALE finite-element solution). Values to be digitised
  (see reference.csv).

## Set-up
A 2D square cylinder (side D = 0.01 m) with a cantilever 0.04 m long and 0.0006 m thick fixed to the
middle of its back face, in a uniform air stream of 0.513 m/s (Re 333 on D). Fluid and structure
as in case.toml. In FluidCraft: a 2D polyhedral mesh one cell deep, the cantilever's surfaces in one
FSI coupling with a cantilever beam along the flow from the square's back face, `normal` across the
flow; a time step that resolves both the square's vortex shedding and the 3 Hz bending with 40 or
more steps per period.

## Results
None yet: the case has not been run as the benchmark (status `not-validated`). Re-run 2026-12-17 (release build): the smoke test passes in 0.5 s (once built). reference.csv holds no published numbers yet, and the square cylinder and cantilever mesh is not in the repository, so nothing is compared with Wall and Ramm's measurements. The quick tier
runs the coupled solver's smoke test instead (`aitken_and_explicit_coupling_stay_finite`: Aitken and explicit coupling of a panel in a channel stay bounded).

## Tolerances
None yet. tolerances.toml gets the metrics of reference.csv with their tolerances when the full
case is run.

## Known limitations
- The built-in beam is linear (small rotations); the cantilever's tip moves about a quarter of its
  length in published results, where geometric nonlinearity starts to matter.
- Mesh morphing only; large bending close to the square squeezes the cells between the square and
  the cantilever's root.
- The domain size is to be taken from the paper.

## How to run
`cargo xtask validate fsi-wall-ramm-cantilever` runs the quick tier: `cargo test --release -p fluidcraft-fsi --test coupled`
with the filter in case.toml (seconds). The benchmark itself has no run yet.

## Sources (clean-room)
- Wall, W. A. and Ramm, E. (1998), Fluid-structure interaction based upon a stabilized (ALE) finite element method, in: Idelsohn, S., Onate, E. and Dvorkin, E. (eds.), Computational Mechanics - New Trends and Applications, Proc. 4th World Congress on Computational Mechanics, CIMNE, Barcelona.
- docs/models/fsi.md (FluidCraft's FSI model and its references).
- Causin, P., Gerbeau, J.-F. and Nobile, F. (2005), Added-mass effect in the design of partitioned
  algorithms for fluid-structure problems, Comput. Methods Appl. Mech. Engrg. 194, 4506-4527.
- Degroote, J., Bathe, K.-J. and Vierendeels, J. (2009), Performance of a new partitioned procedure
  versus a monolithic procedure in fluid-structure interaction, Computers & Structures 87, 793-801.
- de Boer, A., van der Schoot, M. S. and Bijl, H. (2007), Mesh deformation based on radial basis
  function interpolation, Computers & Structures 85, 784-795.
