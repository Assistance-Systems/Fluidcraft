# KCS self-propulsion with a sliding-mesh propeller in calm water, Tokyo 2015 Case 2.3a (`vof-kcs-self-propulsion-sliding`)

Skeleton: the run is not set up yet.

## Purpose
Self-propulsion of the KRISO Container Ship at model scale with its propeller KP505 resolved:
the five blades turn as a sliding mesh in the free-surface run, so the blade-rate thrust and
torque, the blades' interaction with the hull's wake and the rudder, and the propeller's effect
on the stern wave are part of the result. It checks the sliding mesh of free-surface runs on a
ship, against the body-force propeller of `kcs-self-propulsion-body-force` and the measurements.

## Reference
Tokyo 2015 Workshop on CFD in Ship Hydrodynamics, KCS self-propulsion at Fr = 0.26, model scale
1:31.6, in calm water (the case number 2.3a as given in the task brief; the existing
`kcs-self-propulsion-body-force` cites case 2.5 for the body-force variant: check both against
the workshop's case list). Measured data: Hino, T., Stern, F., Larsson, L., Visonneau, M.,
Hirata, N. & Kim, J. (eds.) (2021), Numerical Ship Hydrodynamics: An Assessment of the Tokyo 2015
Workshop, Lecture Notes in Applied and Computational Mechanics 94, Springer, Cham,
doi:10.1007/978-3-030-47572-7, chapter "Experimental Data for KCS Resistance, Sinkage, Trim, and
Self-propulsion" (pp. 53–59); the CFD assessment in "Evaluation of Resistance, Sinkage, Trim and
Self-propulsion Predictions for KCS" (pp. 311–331). SIMMAN 2014 gives the same hull and
propeller. reference.csv: still to be digitised (n, KT, 10KQ, sinkage, trim), with table numbers.

What to compare: the rotation rate at the self-propulsion point (thrust = resistance less the
skin-friction correction), KT and 10KQ at that point, and the time-mean thrust and torque over
whole revolutions.

## Set-up
* The free-surface set-up of `kcs-resistance` (hull with rudder, domain, k-ω SST), calm water.
* Sinkage and trim fixed at the measured self-propulsion values: rotating zones do not run yet
  on a mesh that moves with the hull (the run refuses the combination).
* The propeller KP505 (D = 0.25 m, five blades, hub ratio 0.18, clockwise seen from behind)
  meshed apart inside a cylinder about its shaft, between the blade tips and the hull and
  rudder, joined to the hull's mesh by a mesh interface; an imported mesh (Gmsh or an OpenFOAM
  polyMesh), since FluidCraft's automated mesh is made in one piece.
* Rotating zone around it, rotor motion sliding mesh, the blades and hub turning with it;
  automatic time step (1° per step and the free surface's Courant number); started from the
  body-force run or a frozen rotor; at least 5 revolutions before averaging.
* Keep the interface clear of the free surface (the advisor's bp.physics.sliding_free_surface).

## Results
Not run yet. The quick tier runs the free-surface sliding mesh's conservation smoke test
(fv/tests/vof_rotation.rs).

## Tolerances
Targets in tolerances.toml (n within 2 %, KT and KQ within 5 %), as for the body-force
propeller, to be checked against the spread of the resolved-propeller submissions.

## Known limitations
Sinkage and trim fixed (rotating zones on a moving mesh are not supported yet); the
self-propulsion point is found by hand (runs at two or three rates, interpolated); the sliding
mesh's near-wall pressure error of the inertial frame (docs/models/free-surface-rotation.md)
applies along the hull's walls next to the interface.

## How to run
`cargo xtask validate vof-kcs-self-propulsion-sliding` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Hino, T., Stern, F., Larsson, L., Visonneau, M., Hirata, N. & Kim, J. (eds.) (2021),
  Numerical Ship Hydrodynamics: An Assessment of the Tokyo 2015 Workshop, Lecture Notes in
  Applied and Computational Mechanics 94, Springer, Cham, doi:10.1007/978-3-030-47572-7.
* ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, Practical Guidelines for Ship
  Self-Propulsion CFD, 2014 (0.5° to 2° per time step).
* M. M. Rai, A conservative treatment of zonal boundaries for Euler equation calculations,
  Journal of Computational Physics 62(2), 472–503, 1986.
