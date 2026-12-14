# Far-field noise of a circular cylinder at Re = 89 000, M = 0.2 (Revell, Prydz & Hays 1977) (`acoustics-cylinder-revell`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated (skeleton).** The far-field noise chain this case needs exists (a
transient finite-volume run records the cylinder's wall pressure; FW-H on the walls and Curle
compute the sound at the observer; spectra and levels), but the cylinder run has not been set
up and the measured spectrum has not been digitised. The quick run is a smoke test of the
wall chain only.

## Purpose
The classic aeolian-tone case: the sound of the vortex street behind a circular cylinder, a
dipole at the shedding (Strouhal) frequency radiated by the fluctuating lift and drag. It
checks the whole chain a user follows for a bluff body: transient run, wall record, FW-H on
the walls (and Curle's compact dipole, the cylinder being compact at the shedding frequency:
k D ≈ 0.25), and the spectrum at a far microphone.

## Reference
Revell, J. D., Prydz, R. A. & Hays, A. P. (1977). *Experimental study of airframe noise vs.
drag relationship for circular cylinders.* Lockheed Report 28074, final report for NASA
contract NAS1-14403. Experiment in air at Re = 89 000 and M = 0.2, with the far-field sound
measured 128 diameters from the cylinder at 90° to the stream, as quoted by Cox, Rumsey,
Brentner & Younis, *Computation of vortex shedding and radiated sound for a circular cylinder*
(NASA Langley, NTRS 20040110243), whose Fig. 6 plots the measured spectrum. Kind:
experiment. Uncertainty: not yet read from the report. reference.csv holds no values until
they are digitised with the figure number and tool recorded there.

## Set-up
* Air at 15 °C; D ≈ 0.019 m and U ≈ 68 m/s give Re_D = 89 000 and M = 0.2.
* A cylinder spanning the domain with periodic or slip sides; a span of a few diameters, the
  computed level then corrected to the experiment's span for the spanwise coherence of the
  shedding (e.g. Kato et al. 1993, AIAA Paper 93-0145).
* Transient finite-volume run (k-ω SST URANS as the first step, a scale-resolving model
  later); time step 1/(20 f_max) with f_max a few times the shedding frequency
  (St ≈ 0.2 gives f ≈ 700 Hz).
* Far-field noise: `acoustics.around_part {source: walls, receiver: point}` and a point
  receiver moved to 128 D at 90°; FW-H on the walls; Curle for comparison
  (`acoustics.set {acoustics: {method: curle}}` and `acoustics.compute` again).
* Record after the start-up (`start`), 20 or more shedding periods, 4–8 Welch blocks.

## Results
None yet: the cylinder run is not set up. The quick smoke run checks that FW-H on the walls
and Curle's compact dipole of a small sphere agree with the exact point force within 1 %
(acoustics/tests/exact.rs, `compact_walls_agree_with_curle_and_the_point_force`).

## Tolerances
No checks yet (tolerances.toml). Planned: shedding frequency within 5 % and the tone's level
within 3 dB of the measurement, after the span correction.

## Known limitations
* The finite-volume solver is incompressible; with the walls as the source surface and a
  compact body this gives the far field to leading order in k D.
* The wall pressure is the wall cell's value (first order in the wall-normal direction).
* No span correction is built in yet; it is applied by hand to the level.
* URANS damps the broadband part of the spectrum; only the tone is expected to match.

## How to run
`cargo xtask validate acoustics-cylinder-revell` runs the smoke test (seconds). The cylinder
run itself is to be added as a `standard`/`full` run once it is set up.

## Sources (clean-room)
Ffowcs Williams & Hawkings (1969), Phil. Trans. R. Soc. A 264; Farassat (2007),
NASA/TM-2007-214853; Curle (1955), Proc. R. Soc. Lond. A 231; Revell, Prydz & Hays (1977),
Lockheed Report 28074; Cox, Rumsey, Brentner & Younis (NTRS 20040110243); Kato, Iida, Takano,
Fujita & Ikegawa (1993), AIAA Paper 93-0145. See docs/models/acoustics.md.
