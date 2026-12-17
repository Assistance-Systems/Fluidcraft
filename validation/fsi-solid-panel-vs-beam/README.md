# FSI: finite-element solid panel in a laminar flow against the beam of its plane-strain modulus (`fsi-solid-panel-vs-beam`)

**Status: verified.** The solid and the beam, coupled to the same flow, deflect alike: the solid's steady mid-span deflection is 0.51 % larger than the beam's of the plane-strain modulus (measured 2026-12-17), against a 2 % limit. This is a consistency check of the coupled solid against the solver's beam model and beam theory, not a published measurement: the published coupled benchmarks (Turek & Hron FSI1 to FSI3, Wall & Ramm) are not run, see their READMEs.

## Purpose
`fsi-turek-hron-csm1/2/3` test the finite-element solid on its own. This case tests it once it is coupled: the fluid's pressure and shear go through the interface to the solid, the solid's displacement goes back through the interpolation (RBF mapping), the mesh moves, and the IQN-ILS coupling iteration converges. If any link has a wrong sign, a wrong scale or a lost term, the deflection of the panel differs from the beam's, which is the thin-slab limit of the same structure.

## Reference
There is no published number for this panel. The reference is the beam model of the same solver, loaded by the same flow, with the plane-strain modulus E' = E / (1 - nu^2) of the slab (a beam is a plane-stress model; the slab is in plane strain). The two differ by the slab's shear deformation, which Timoshenko's beam theory puts at the fraction 4 (E'/G)(h/L)^2 / kappa of the bending deflection for a clamped-clamped beam under uniform load (E'/G = 2/(1 - nu), kappa = 5/6): 2.6 % for h/L = 0.04. The slab's clamped end faces, which beam theory does not resolve, add a further difference of either sign that this case does not separate.

## Set-up
The channel of `fsi/tests/coupled.rs`: a laminar liquid (1000 kg/m3, 1 Pa s) at 0.1 m/s, 1 m x 0.5 m in 20 x 10 cells, with the panel as the floor between x = 0 and 1 m. The solid: a plane-strain slab 1 m x 0.04 m, E = 1 MPa, nu = 0.4, 20 x 2 x 1 quadratic hexahedra, clamped on both end faces. The beam: the same section, 10 elements, clamped-clamped, E = 1 MPa / (1 - 0.4^2). Steady coupled run, 90 iterations of one coupling step each with 5 flow iterations; transient run: three steps of 0.02 s.

## What to compare
The mid-span deflection of the panel (monitor point), solid against beam; the coupling residual; the transient run's convergence and restart.

## Results
Measured 2026-12-17, release build (`cargo test --release -p fluidcraft-fsi --test solid a_solid_panel_deflects -- --nocapture`, 1.6 s):

| Structure | Mid-span deflection | Coupling residual after 90 iterations |
| --- | --- | --- |
| Solid (20 x 2 quadratic elements, plane strain) | -1.17293e-3 m | 2.6e-4 |
| Beam (10 elements, E / (1 - nu^2)) | -1.16697e-3 m | 2.5e-4 |
| Solid / beam - 1 | +0.51 % | |

The transient run (`a_solid_panel_in_a_channel_converges_and_restarts`) has no unconverged coupling step in three steps and its saved state continues to the same displacement.

## Tolerances
2 % on the deflection ratio: the shear term above is 2.6 % of the bending deflection and the end faces add an unseparated difference, so the limit is set by the expected size of the difference between the two models; the measured +0.51 % is inside it. A wrong plane-strain modulus would be 16 % off, a lost interface term of the order of 100 %.

## Known limitations
* A consistency check between two structure models of the same solver, in a laminar, steady flow over a stiff panel: the fluid-structure coupling is exercised in a weak form (small deflection, no added-mass instability). The strongly coupled benchmarks (FSI2, FSI3) need a cylinder-and-flag mesh that is not in the repository.
* The beam is the reference: an error that both structures share, such as one in the fluid load integrated on the interface, would not be seen here.

## How to run
`cargo xtask validate fsi-solid-panel-vs-beam` (quick tier, a few seconds).

## Sources (clean-room)
* Timoshenko, S. P. and Goodier, J. N. (1970), Theory of Elasticity, 3rd ed., McGraw-Hill (plane strain); Timoshenko, S. P. (1955), Strength of Materials, Part I, 3rd ed., Van Nostrand (shear deflection of beams).
* docs/models/fsi.md (FluidCraft's coupling and its references); Degroote, J., Bathe, K.-J. & Vierendeels, J. (2009). Performance of a new partitioned procedure versus a monolithic procedure in fluid-structure interaction. *Computers & Structures* 87, 793-801 (IQN-ILS).
