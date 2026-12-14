# Central vortex of an unbaffled stirred tank (Rieger, Ditl and Novák 1979; Nagata 1975) (`vof-stirred-tank-vortex`)

## Purpose
An impeller in a tank without baffles sets the liquid turning and draws a central vortex into
its free surface: close to a forced vortex near the shaft and a free vortex outside, deeper the
faster the impeller turns. The case checks rotating zones in free-surface runs on a flow that
matters in practice (mixing vessels, bioreactors, crystallisers), the frozen rotor first (the
vortex is round about the axis, so it is steady in the rotor's frame) and the sliding mesh
after. Model page: docs/models/free-surface-rotation.md.

## Reference
* Experiment and correlation: F. Rieger, P. Ditl and V. Novák, Vortex depth in mixed unbaffled
  vessels, Chemical Engineering Science 34(3), 397–403, 1979: the central vortex depth for
  several impeller types against the Galileo and Froude numbers and D/d. reference.csv names
  what is still to be transcribed (no values entered yet).
* Surface profile: S. Nagata, Mixing: Principles and Applications, Kodansha and Wiley, 1975:
  the forced–free (Rankine) vortex and the radius between the two.
* Set-up and a computation to compare with: G. M. C. Glover and J. J. Fitzpatrick, Modelling
  vortex formation in an unbaffled stirred tank reactor, Chemical Engineering Journal 127(1–3),
  11–22, 2007 (volume of fluid with a multiple reference frame and the SST model).

What to compare: the vortex depth (surface height at the wall minus that at the shaft) against
the correlation at each speed, and the surface profile h(r) against Nagata's.

## Set-up
* Cylindrical tank, D = 0.585 m, water to 0.585 m, no baffles (as Glover and Fitzpatrick
  2007); air above, up to a lid well above the highest surface (our choice).
* Eight-bladed flat paddle, d = 0.2925 m, 0.2925 m above the base, on a central shaft; 72 rpm
  (Re about 1e5, Fr = N^2 d/g = 0.043), more speeds within the correlation's range.
* Rotating zone: a cylinder about the shaft just enclosing the paddle (frozen rotor; blades,
  hub and the shaft inside the zone turning with it; the shaft above it turning on its own).
  Keep the zone below the vortex: the advisor warns when the still water level runs through it
  (bp.physics.frozen_rotor_free_surface).
* Variant: a sliding mesh, the paddle's surroundings meshed apart and joined to the tank by a
  mesh interface, transient, 1° per step, started from the frozen-rotor run.
* k-ω SST, transient free surface run to a steady vortex (the vortex depth changing by less
  than 1 % over ten revolutions).

## Results
Not run yet. The quick tier runs the free-surface frozen rotor built from a case (a small box
tank with a rotor zone and a turning floor, fv/tests/vof_rotation.rs).

## Tolerances
Targets in tolerances.toml (vortex depth within 10 %), to be confirmed against the scatter of
the measurements once transcribed.

## Known limitations
A RANS run gives the mean vortex: the vortex of an unbaffled tank precesses and its surface
oscillates (macro-instabilities), which a steady frozen rotor does not show. When the vortex
reaches the impeller (air drawn down), the frozen rotor no longer applies: use the sliding mesh.

## How to run
`cargo xtask validate vof-stirred-tank-vortex` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* F. Rieger, P. Ditl and V. Novák, Vortex depth in mixed unbaffled vessels, Chemical Engineering
  Science 34(3), 397–403, 1979.
* S. Nagata, Mixing: Principles and Applications, Kodansha and Wiley, 1975.
* G. M. C. Glover and J. J. Fitzpatrick, Modelling vortex formation in an unbaffled stirred tank
  reactor, Chemical Engineering Journal 127(1–3), 11–22, 2007.
* J. Y. Luo, R. I. Issa and A. D. Gosman, Prediction of impeller-induced flows in mixing vessels
  using multiple frames of reference, IChemE Symposium Series 136, 549–556, 1994.
