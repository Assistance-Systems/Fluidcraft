# Mooring: hanging cable with an oscillated top (Lindahl & Sjöberg 1983) (`mooring-dynamic-oscillated-cable`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated (skeleton).** The reference values are still to be digitised. The quick run is a smoke test: a harmonically driven fairlead of a dynamic line gives a periodic tension.

## Purpose
The measured tension at the top of a cable whose upper end is moved harmonically tests everything a dynamic line adds to the quasi-static catenary: the line's inertia, the drag on it and the snapping of a line that goes slack. The case checks the amplitude and phase of the tension of the dynamic line against the experiment.

## Reference
Lindahl, J. & Sjöberg, A. (1983). *Dynamic analysis of mooring cables*. Chalmers University of Technology, Gothenburg: the experiment of a cable hanging from an oscillated top, with the measured tension and the comparison of dynamic models. The exact report, its table and figure numbers and the cable's data are to be confirmed and the values digitised before any row is entered in reference.csv. Alternative: the DeepCwind mooring-line tensions of Hall & Goupee (2015), Ocean Engineering 104, 590–603.

## Set-up
To be fixed with the data: the cable's length, mass, stiffness and diameter, the top's amplitude and period, the water depth, the drag coefficients (from the report). The dynamic line takes `diameter`, `weight`, `ea`, `dynamic.segments`, drag and added-mass coefficients.

## Results
Not run against the experiment. The smoke test (`a_driven_fairlead_gives_a_periodic_tension`): a 230 m chain driven ±2 m at 10 s gives a tension 41–84 kN, the same cycle to cycle within 0.4 %.

## Tolerances
To be set with the first comparison; the quick test asserts that the tension is periodic and the cycle-to-cycle difference below 5 % of its range.

## Known limitations
* No reference values yet; the data of the experiment are to be located and digitised.

## How to run
`cargo xtask validate mooring-dynamic-oscillated-cable` runs the quick tier (the smoke test): `cargo test --profile fast -p fluidcraft-motion --test mooring_dynamic a_driven_fairlead_gives_a_periodic_tension`.

## Sources (clean-room)
* Lindahl, J. & Sjöberg, A. (1983). Dynamic analysis of mooring cables. Chalmers University of Technology (details to be confirmed).
* docs/models/mooring.md (FluidCraft's mooring model and its references).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Huang, S. (1994). Dynamic analysis of three-dimensional marine cables. *Ocean Engineering*
  21(6), 587–605.
