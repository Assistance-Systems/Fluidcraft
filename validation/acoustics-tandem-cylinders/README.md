# Far-field noise of tandem cylinders, L = 3.7 D, Re_D = 166 000 (NASA BART/QFF, BANC-I) (`acoustics-tandem-cylinders`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated (skeleton).** The far-field noise chain this case needs exists, but
the tandem-cylinder run has not been set up and the measured spectra have not been digitised.
The quick run is a smoke test of the wall chain only.

## Purpose
The airframe-noise benchmark of NASA's Benchmark problems for Airframe Noise Computations
(BANC): the turbulent wake of a cylinder hits a second one 3.7 diameters downstream, a model of
landing-gear struts. The sound is a strong tone at the shedding frequency over a broadband
level, both made mostly on the downstream cylinder. It checks a scale-resolving transient
run, the wall record of two bodies and FW-H on their walls against an anechoic-tunnel
measurement.

## Reference
* Lockard, D. P., Khorrami, M. R., Choudhari, M. M., Hutcheson, F. V., Brooks, T. F. &
  Stead, D. J. (2007). Tandem cylinder noise predictions. AIAA Paper 2007-3450 (Quiet Flow
  Facility acoustics).
* Lockard, D. P. (2011). Summary of the tandem cylinder solutions from the Benchmark problems
  for Airframe Noise Computations-I workshop. NASA Langley (NTRS 20110005482): the benchmark's
  set-up and the comparison of the workshop's solutions with the experiments.
* Jenkins, L. N., Khorrami, M. R., Choudhari, M. M. & McGinley, C. B. (2005), AIAA Paper
  2005-2812; Jenkins, L. N., Neuhart, D. H., McGinley, C. B., Choudhari, M. M. &
  Khorrami, M. R. (2006), AIAA Paper 2006-3202; Neuhart, D., Jenkins, L., Choudhari, M. &
  Khorrami, M. (2009), AIAA Paper 2009-3275: flow measurements in the Basic Aerodynamic
  Research Tunnel (BART).

Kind: experiment (BART: closed-wall tunnel, steady and unsteady surface pressure, PIV and
hot-wire; QFF: open-jet anechoic tunnel, surface pressure and far-field sound). reference.csv
holds no values until they are digitised with the figure number and tool recorded there.

## Set-up
* Two cylinders of D = 0.05715 m (2.25 in), axes L = 3.7 D apart along the stream.
* Air, U = 44 m/s (BART; QFF nominal M = 0.1274, 43.4 m/s), Re_D = 1.66 × 10⁵.
* Span 3 D with periodic sides as in BANC-I (longer spans encouraged); experiment spans
  12.4 D (BART) and 16 D (QFF), so the computed level is corrected to the measured span.
* Transient scale-resolving finite-volume run; time step 1/(20 f_max) for f_max of a few
  times the shedding frequency.
* Far-field noise: FW-H on both cylinders' walls (`acoustics.source` with
  `{type: walls, surfaces: ["<part>/*"]}` for each), a point receiver at (9.11 D, 32.49 D)
  from the upstream cylinder's centre; record after the start-up, 4–8 Welch blocks.

## Results
None yet: the tandem-cylinder run is not set up. The quick smoke run checks that FW-H on walls
at rest and Curle's compact dipole agree with the exact point force within 1 %
(acoustics/tests/exact.rs, `compact_walls_agree_with_curle_and_the_point_force`).

## Tolerances
No checks yet (tolerances.toml). Planned: tone frequency within 5 % and its level within 3 dB
of the QFF spectrum after the span correction; the broadband level as information.

## Known limitations
* The finite-volume solver is incompressible: the wall record gives the far field to leading
  order for walls compact against the wavelength. One cylinder is (k D ≈ 0.2 near St = 0.2);
  the pair, 4.7 D long, is not (k L ≈ 0.8), which is why FW-H on the walls is used, not
  Curle.
* The wall pressure is the wall cell's value (first order in the wall-normal direction).
* No span correction is built in yet; it is applied by hand to the level.
* URANS would miss the broadband part; a scale-resolving model is needed for it.

## How to run
`cargo xtask validate acoustics-tandem-cylinders` runs the smoke test (seconds). The tandem
run itself is to be added as a `full` run once it is set up.

## Sources (clean-room)
Ffowcs Williams & Hawkings (1969), Phil. Trans. R. Soc. A 264; Farassat (2007),
NASA/TM-2007-214853; Lockard et al. (2007), AIAA Paper 2007-3450; Lockard (2011), NTRS
20110005482; Jenkins et al. (2005, 2006) and Neuhart et al. (2009), AIAA Papers. See
docs/models/acoustics.md.
