# Mooring: OC4-DeepCwind semi-submersible, moored free decay (`mooring-oc4-deepcwind-free-decay`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated.** The quick run checks the platform's mooring as a run uses
it (the three chains alone, no water) and passes (surge period 87.04 s against 87.09 s from the
lines' stiffness, -0.06 %; re-run 2026-12-17). The benchmark itself, a free-surface run of
the platform let go in calm water, is not set up, and no reference period could be read from
an open source (searched 2026-12-17, see Reference).

## Purpose
A floating platform on catenary moorings, let go from an offset, swings back and forth with the
periods its lines, its water plane and its mass with the water's added mass give, and the
motion dies away through the water's damping and the waves it makes. Free decay is the first
check of a moored floating body in CFD: it tests the mooring loads in the coupling loop (every
coupling iteration), the slow surge motion on the lines, and heave and pitch, where the water
plane dominates and the lines add a little.

## Reference
* Set-up: Robertson, A., Jonkman, J., Masciola, M., Song, H., Goupee, A., Coulling, A. & Luan,
  C. (2014), *Definition of the Semisubmersible Floating System for Phase II of OC4*,
  NREL/TP-5000-60601: platform mass, centre of mass and inertia (table 3-3), water depth
  (table 4-6), mooring system (table 5-1).
* Results to compare with, still to be digitised (see reference.csv): free-decay periods and
  decay of the DeepCwind 1/50-scale tank tests (Coulling, Goupee, Robertson, Jonkman & Dagher
  2013, J. Renewable Sustainable Energy 5, 023116) or of the OC4 Phase II code comparison,
  whichever matches the run's set-up (the platform alone, or with the turbine and tower). The
  definition report has no table of periods; it names the whole system's platform-pitch natural
  frequency, 0.037 Hz (section 6), with the turbine and tower.
* Searched again on 2026-12-17 for open numbers (no value was entered, none read matches this set-up): the OC6 Phase Ia definition document (Robertson, Mucha, Wendt & Jonkman 2022, NREL/TP-5000-80803) gives the free-decay offsets of its MARIN tests (table 14: surge -1.86 and -3.39 m, heave -1.06 and -1.57 m, pitch -2.21 and -3.95 degrees) but no periods, and its model is moored on taut springs in 180 m of water, not on catenary chains; the CFD comparison of Chandramouli et al. (MARINE 2021 conference, University of Edinburgh) reports surge and sway periods of a 1:72.73 model on four linear springs (tables 8 and 9), which is not the chain system either; the OC4 definition report and the DeepCwind tank-test paper (Coulling et al. 2013) are the sources the case still needs to be read from (the NREL document server refused automated access, the journal is paywalled).

## Set-up
* Platform: 1.3473e7 kg with ballast, centre of mass 13.46 m below the still water, inertia
  6.827e9, 6.827e9 and 1.226e10 kg m² in roll, pitch and yaw (table 3-3); geometry of
  section 3 (main column, three offset columns with base columns, pontoons and braces) as a
  closed surface part.
* Mooring (table 5-1): three catenary chains at 120°, fairleads 40.868 m from the centre line
  and 14 m below the still water, anchors 837.6 m out and 200 m down, 835.5 m long, 0.0766 m
  in diameter, 108.63 kg/m in water (1065.3 N/m), EA = 753.6 MN.
* Sea: 200 m deep (table 4-6), calm; free-surface (VOF) finite-volume run, the platform a free
  body (6 DOF), its lines added in Studio under the body's **Mooring lines** node or with
  `body.mooring_add`, one catenary line each.
* Runs: let go from an offset in surge (e.g. a few metres), in heave, and in pitch, one at a
  time, long enough for several periods (surge on the lines alone is about 87 s for the
  platform's mass; with the added mass and the turbine longer).
* Compared: the periods from the zero crossings, and the decay per cycle.

## Results
None yet for the benchmark. The quick tier
(`oc4_platform_swings_in_surge_with_the_period_of_its_lines`, measured 2026-12-04 and again 2026-12-17): the three
lines balance at the start, each with a pretension of 1098.5 kN and 245.1 m on the seabed;
their surge stiffness is 70.12 kN/m, which gives the platform's mass a period of 87.09 s on the
lines alone; a free decay from 2 m without water swings with 87.04 s (−0.06 %).

## Tolerances
None yet: tolerances.toml gets the periods of reference.csv with their tolerances when the
full case runs. The quick tier asserts the free-decay period within 1 % of 2π √(m/K): the
trapezoidal rule at 200 steps a period lengthens it by about (ωΔt)²/12 ≈ 0.008 % (Hughes 1987,
ch. 9), and the lines' non-linearity over 2 m and the reading of the zero crossings add a few
hundredths of a percent (−0.06 % measured in all); a missing or doubled line load changes the
period by tens of percent.

## Known limitations
* The lines are quasi-static: their own inertia and the water's drag on them, which add
  damping to the platform's surge (Hall & Goupee 2015), are left out.
* A run of several surge periods (several minutes of model time) in a free-surface CFD run is
  long; the full tier is a long run.
* Bodies move in free-surface finite-volume runs only.

## How to run
`cargo xtask validate mooring-oc4-deepcwind-free-decay` runs the quick tier:
`cargo test --release -p fluidcraft-motion --test mooring oc4_platform_swings_in_surge_with_the_period_of_its_lines`
(well under a second once built). The benchmark itself has no run yet.

## Sources (clean-room)
* Robertson, A., Jonkman, J., Masciola, M., Song, H., Goupee, A., Coulling, A. & Luan, C.
  (2014). *Definition of the Semisubmersible Floating System for Phase II of OC4*.
  NREL/TP-5000-60601, National Renewable Energy Laboratory.
* Robertson, A., Jonkman, J., Musial, W., Vorpahl, F. & Popko, W. (2013). Offshore Code
  Comparison Collaboration, Continuation: Phase II Results of a Floating Semisubmersible Wind
  System. EWEA Offshore 2013, NREL/CP-5000-60600.
* Coulling, A. J., Goupee, A. J., Robertson, A. N., Jonkman, J. M. & Dagher, H. J. (2013).
  Validation of a FAST semi-submersible floating wind turbine numerical model with DeepCwind
  test data. *J. Renewable Sustainable Energy* 5, 023116 (doi:10.1063/1.4796197).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Hughes, T. J. R. (1987). *The Finite Element Method: Linear Static and Dynamic Finite Element
  Analysis*. Prentice-Hall, ch. 9 (period error of the trapezoidal rule).
* docs/models/mooring.md (FluidCraft's mooring model and its references).
