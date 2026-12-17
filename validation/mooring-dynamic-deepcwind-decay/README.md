# Mooring: OC4-DeepCwind semi-submersible on dynamic lines, surge decay (`mooring-dynamic-deepcwind-decay`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated.** No published reference values could be read from an open source (searched 2026-12-17, see Reference), so this case has no benchmark leg yet; the dynamic mooring's published-measurement leg is `mooring-dynamic-oscillated-cable` (validated). The quick run is the coupling check that does run: the platform's mass on three dynamic lines has the surge period of the quasi-static lines (87.43 s against 87.07 s, 0.4 % apart; re-run 2026-12-17).

## Purpose
A moored platform's surge free decay shows the mooring's stiffness (the period) and the damping the lines' drag adds (the decay per cycle). The quasi-static lines give the stiffness but no damping; the dynamic lines give both. This case compares the dynamic lines' period and decay with the reference.

## Reference
Robertson, A., Jonkman, J., Masciola, M., Song, H., Goupee, A., Coulling, A. & Luan, C. (2014). *Definition of the Semisubmersible Floating System for Phase II of OC4*. NREL/TP-5000-60601 (platform: table 3-3; chains: table 5-1); the free-decay periods and decay from the DeepCwind 1/50-scale tank tests (Coulling et al. 2013, J. Renewable Sustainable Energy 5, 023116) or the OC4 Phase II code comparison, and the lumped-mass line validation of Hall & Goupee (2015) and Wendt et al. (2016). Values to be digitised with the set-up each belongs to (see reference.csv).

Searched again on 2026-12-17 for open numbers (no value was entered, none read matches this set-up): the OC6 Phase Ia definition document (Robertson, Mucha, Wendt & Jonkman 2022, NREL/TP-5000-80803) gives the free-decay offsets of its MARIN tests (table 14: surge -1.86 and -3.39 m, heave -1.06 and -1.57 m, pitch -2.21 and -3.95 degrees) but no periods, and its model is moored on taut springs in 180 m of water, not on catenary chains; the CFD comparison of Chandramouli et al. (MARINE 2021 conference, University of Edinburgh) reports surge and sway periods of a 1:72.73 model on four linear springs (tables 8 and 9), which is not the chain system either; the OC4 definition report and the DeepCwind tank-test paper (Coulling et al. 2013) are the sources the case still needs to be read from (the NREL document server refused automated access, the journal is paywalled).

## Set-up
As in `mooring-oc4-deepcwind-free-decay` with the three lines dynamic: 20 segments (Wendt et al. 2016), mass 113.35 kg/m, 108.63 kg/m in water, EA 753.6 MN, nominal diameter 0.0766 m, drag 2.4 and 1.15 on it, added mass 1.0 and 0, internal damping 5 % of critical.

## Results
Not run against the reference (there is none). The smoke test (`oc4_dynamic_lines_hold_the_platform_like_the_quasi_static_ones_in_a_slow_decay`) lets the platform's mass go 2 m from its balance in surge with no water and compares the period with the quasi-static lines (measured 2026-12-05 and again 2026-12-17: surge period 87.07 s quasi-static, 87.43 s dynamic, 0.4 % apart; largest tension 1196 and 1192 kN; it asserts 3 %). The platform's real surge period is longer (the water's added mass is not in this test), so the 87 s is not comparable with the tank tests.

## Tolerances
To be set with the first comparison.

## Known limitations
* No reference values yet. The test holds the platform's mass on its lines alone (no hydrodynamics): the benchmark's run in waves and with the hulls' loads is not set up.

## How to run
`cargo xtask validate mooring-dynamic-deepcwind-decay` runs the quick tier (the smoke test): `cargo test --release -p fluidcraft-motion --test mooring_dynamic oc4_dynamic_lines`.

## Sources (clean-room)
* Robertson et al. (2014), NREL/TP-5000-60601.
* Wendt, F. F., Andersen, M. T., Robertson, A. N. & Jonkman, J. M. (2016). Verification and Validation of the New Dynamic Mooring Modules Available in FAST v8. ISOPE 2016, NREL/CP-5000-65822.
* docs/models/mooring.md (FluidCraft's mooring model and its references).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Huang, S. (1994). Dynamic analysis of three-dimensional marine cables. *Ocean Engineering*
  21(6), 587–605.
