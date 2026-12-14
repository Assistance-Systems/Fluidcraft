# NREL 5-MW reference turbine on its blade elements, code-to-code (`fv-blade-nrel-5mw`)

## Purpose
A full-scale three-bladed wind turbine whose blade and aerofoil data are public: a check that a
propeller disk on its blade elements, given the same blade and polars, gives the rotor power and
thrust that blade-element momentum theory gives (code-to-code: no measurement exists). It
exercises the preset (`nrel_5mw`), aerofoil blending between sections, the root cylinders'
drag-only polars and the turbine's coefficients at full-scale Reynolds numbers.

## Reference
Jonkman, J., Butterfield, S., Musial, W. & Scott, G. (2009), Definition of a 5-MW reference
wind turbine for offshore system development, NREL/TP-500-38060 (blade in Table 3-1; aerofoil
data in its appendix of AeroDyn input data; steady performance against wind speed from its
blade-element momentum model). Code-to-code: the reference is itself a model. reference.csv:
still to be digitised.

## Set-up
Rotor: preset `nrel_5mw` (17 blade nodes of Table 3-1, R = 63 m, hub radius 1.5 m, Prandtl's
tip loss); type the six DU and NACA 64 polars from the report's aerofoil data (the preset names
them; `case.check` lists those still empty). Open air at wind speeds of 5 to 11 m/s with the
report's rotor speed at each (rated 11.4 m/s, 12.1 rpm), blade pitch 0. Domain at least 5 D
upstream, 10 D downstream and 5 D to the sides; at least 20 cells along the radius in a
refinement zone around the disk. k-ω SST, steady.

## Results
Not run yet. The quick tier runs the blade-element disk smoke test (`fv/tests/blade_element.rs`).

## Tolerances
Targets in tolerances.toml (not checked until the reference is digitised): power and thrust
within 10 %.

## Known limitations
No tower, nacelle, shaft tilt or precone (the report's rotor has 5° tilt and 2.5° precone); the
CFD disk takes the induction from the flow while BEM takes it from momentum theory with its own
corrections, so part of any difference is the reference's model, not FluidCraft's.

## How to run
`cargo xtask validate fv-blade-nrel-5mw` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Jonkman, J., Butterfield, S., Musial, W. & Scott, G. (2009), NREL/TP-500-38060.
* Glauert, H. (1935), Airplane propellers, in Durand (ed.), Aerodynamic Theory, vol. IV,
  division L (blade-element theory, Prandtl's tip loss).
