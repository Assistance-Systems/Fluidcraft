# Mooring: chain with a circling upper end, measured maximum tension (`mooring-dynamic-oscillated-cable`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: validated** (run 2026-12-17). The dynamic line gives the 30 measured maxima of the
upper-end tension of a model chain within 2.6 % on average and 6.8 % at worst (R² 0.987), and its
static tension within 0.7 %.

## Purpose
The tension at the top of a chain whose upper end is moved on a circle tests everything a dynamic
line adds to the quasi-static catenary: the line's inertia and added mass, the drag on it, the
snap as a slack line goes taut, and the seabed it lies on. The case checks the maximum tension of
the dynamic line against an experiment, over five orbit radii and six periods.

## Reference
Experiment (open data, model scale 1:37.6): the model chain of the Chalmers experiment of
Lindahl (1985), published with its inputs and the digitised table of measurements in
*Dynamically scaled model experiment of a mooring cable*, J. Mar. Sci. Eng. 4(1), 5 (2016),
doi:10.3390/jmse4010005, open access (authors as listed by Chalmers Research,
research.chalmers.se/en/publication/231260: L. Bergdahl, C. Eskilsson, J. Palm, J. Lindahl; the DOAJ record, which is used in reference.csv, has Palm before Eskilsson).
* Table 3: the chain (33 m, 0.699 N/m in water, K = 10 kN) and its **static tension 22.68 N**.
* Table 7: **the measured mean of the maximum upper-end tension** for the radii 0.075, 0.1, 0.125,
  0.15 and 0.2 m and the periods 1.25, 1.5, 2, 2.5, 3 and 3.5 s (30 values, N). The authors digitised
  it from the Chalmers report of 1985 and quote about 5 % of reading error. All 30 values are in
  reference.csv, copied from the table (read three times from the open full text: the same numbers
  each time). No figure was digitised for this case.
* Table 8: the inputs of the authors' own simulation (below).

Uncertainty: the measured maxima have the digitising error of about 5 %; the report does not give
the experiment's repeatability. The authors' own discontinuous-Galerkin line model reaches R² = 0.98
against the same table (their Figure 9).

## Set-up
* Chain (tables 3 and 8): unstretched length 33 m, mass 0.0818 kg/m in air (steel, 7800 kg/m³), weight
  in water 0.699 N/m (water 1000 kg/m³), axial stiffness EA = K = 10 kN, link diameter 2.2 mm, normal and
  tangential drag coefficients 2.5 and 0.5 on that diameter, added-mass coefficient 3.8 on the steel's
  cross-section (0.0818/7800 m²), bottom friction 0.3. In FluidCraft's convention (one hydrodynamic
  diameter) the drag takes d = 2.2 mm and the added-mass coefficient is 3.8 times the steel's
  cross-section over the circle of d: 10.5. No tangential added mass.
* Geometry: the anchor on the floor of the 3 m deep basin; the orbit's centre 32.554 m out and 3.3 m above
  the floor (table 8: spans to the centre of the sheave). The chord to the centre is 32.72 m, so the
  33 m chain is slack by 0.28 m and 19 m of it lies on the floor at rest.
* Seabed: FluidCraft's default stiffness (3 MPa/m) and damping, friction 0.3.
* Dynamic line: 40 segments, internal damping 5 % of the segment's critical damping (chosen before the
  run and not tuned), RK4 with substeps at the stability limit.
* Motion: the upper end follows a circle of radius r and period T about the centre, in the vertical plane
  through the chain, starting at the point nearest the anchor. 16 cycles, the maximum of each
  cycle at the upper end (the top segment's tension), the mean of the last 8 cycles. The paper
  says the sheave turned in "a circular orbit" but not in which plane (its table 3 gives an "angle
  between motion and the horizontal" of 0.455 rad that the text does not explain): see the sensitivity below.
* Not modelled: the 0.3 m of the chain between the water surface and the sheave (the line model has no
  free surface; the chain there is treated as submerged).

## What to compare
The 30 maxima of table 7 and the static tension of table 3.

## Results
Measured 2026-12-17 (`cargo test --release -p fluidcraft-motion --test mooring_orbit -- --nocapture`,
6 s). Tension in N, measured / FluidCraft (error):

| T (s) \ r (m) | 0.075 | 0.100 | 0.125 | 0.150 | 0.200 |
|---|---|---|---|---|---|
| 1.25 | 42.5 / 41.4 (−2.7 %) | 46.8 / 47.3 (+1.1 %) | 54.1 / 54.0 (−0.2 %) | 60.4 / 59.7 (−1.1 %) | 70.3 / 71.5 (+1.7 %) |
| 1.50 | 41.0 / 39.5 (−3.7 %) | 45.3 / 46.0 (+1.5 %) | 51.5 / 51.5 (0.0 %) | 59.0 / 56.6 (−4.1 %) | 68.0 / 67.4 (−0.9 %) |
| 2.00 | 36.0 / 35.7 (−1.0 %) | 39.5 / 41.5 (+5.1 %) | 47.5 / 47.2 (−0.6 %) | 54.1 / 52.8 (−2.5 %) | 62.3 / 63.1 (+1.3 %) |
| 2.50 | 31.1 / 32.7 (+5.1 %) | 35.4 / 37.8 (+6.8 %) | 42.5 / 43.2 (+1.6 %) | 49.0 / 48.5 (−1.1 %) | 57.3 / 59.1 (+3.1 %) |
| 3.00 | 29.5 / 30.7 (+4.0 %) | 33.1 / 35.1 (+6.1 %) | 39.3 / 40.1 (+1.9 %) | 45.8 / 45.0 (−1.8 %) | 54.0 / 55.2 (+2.2 %) |
| 3.50 | 27.8 / 29.4 (+5.7 %) | 31.5 / 33.3 (+5.6 %) | 37.5 / 37.6 (+0.3 %) | 42.5 / 42.2 (−0.7 %) | 50.1 / 51.9 (+3.6 %) |

Mean |error| **2.6 %**, largest 6.8 %, R² 0.987. Static tension at the orbit's centre: 22.53 N against 22.68 N
(**−0.7 %**). The errors are within the data's own 5 % reading error for 24 of the 30 points; the six above it (5.1 to 6.8 %,
all too high) are at the periods of 2 s and more and the two smaller radii, the lowest tensions (an absolute error of 1.5 N is
5 % there).

**Sensitivity** to what the report leaves open (`sensitivity_of_the_comparison`, `--tier standard`, 54 s), mean error
(largest) over the 30 points: orbit in the vertical plane 2.6 % (6.8 %); plane turned by 0.455 rad about the chain's axis
2.5 % (6.4 %); orbit in the horizontal plane 3.0 % (7.0 %); no internal damping 2.5 % (6.8 %); 20 % of critical
2.6 % (6.8 %); 20 segments 2.5 % (7.1 %); 80 segments 2.6 % (7.0 %). The answer depends on none of them.

## Tolerances
The tests assert mean |error| below 5 %, largest below 10 %, R² above 0.95, and the static tension within 3 %. The
table has about 5 % of reading error, so a better match would only fit the digitising; a missing line term (added mass,
drag, the seabed, the stiffness) moves the maxima by 20 % or more. See tolerances.toml.

## Known limitations
* Model scale (1:37.6) and one chain; no full-scale data and no comparison of the time history: the paper gives
  digitised force series for two runs (T = 3.5 s and 1.25 s at r = 0.2 m) that are not compared here.
* The plane of the orbit and the 0.3 m of dry chain are not as the experiment had them or not known (above); the
  sensitivity run shows the first does not matter.
* The paper's inputs are used as given, including drag and added-mass coefficients the authors fitted for their own
  model; FluidCraft's Morison forces use the same form.

## How to run
`cargo xtask validate mooring-dynamic-oscillated-cable` (quick tier, 8 s once built):
`cargo test --release -p fluidcraft-motion --test mooring_orbit -- --nocapture`;
`--tier standard` adds the sensitivity study.

## Sources (clean-room)
* Dynamically scaled model experiment of a mooring cable, J. Mar. Sci. Eng. 4(1), 5 (2016), doi:10.3390/jmse4010005
  (open access): tables 3, 7 and 8, the only source of the numbers.
* Lindahl, J. (1985), Chalmers University of Technology report of the model experiment, as digitised there (the report
  itself was not read).
* docs/models/mooring.md (FluidCraft's mooring model and its references).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Huang, S. (1994). Dynamic analysis of three-dimensional marine cables. *Ocean Engineering*
  21(6), 587–605.
