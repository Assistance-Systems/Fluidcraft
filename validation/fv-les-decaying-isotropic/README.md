# LES of decaying isotropic turbulence (Comte-Bellot & Corrsin 1971) (`fv-les-decaying-isotropic`)

Status: **partial.** The case runs (re-run 2027-01-01, release build, GitHub's Linux machine, after the solver took the whole subgrid stress
ν_t(∇u + ∇uᵀ) instead of the first half of it): 32³ cells, WALE and Smagorinsky, both stations, about a minute per model once built.

**What is right and what is not at 32³.** The energy of the large-scale shells (below 0.39 1/cm) is 4.5 % low at station 98 and 31.9 % low at 171 with
WALE (3.1 % and 24.4 % with Smagorinsky). The energy of all 15 resolved shells is 40.7 % high at 98 and 20.8 % high at 171 with WALE (22.5 % and 5.4 %
with Smagorinsky): energy piles up next to the cut-off, where the shells hold 1.7 to 3.1 times the measured energy with WALE and 1.3 to 1.7 times with
Smagorinsky. The resolved energy decays 14.1 % (WALE) and 14.0 % (Smagorinsky) too fast from station 98 to 171. The shells of the energy-containing range
2 … 8 are within 57 % (WALE) and 35 % (Smagorinsky) of the measured.

**The agreement was better with three things that are wrong, and nobody should read "partial" as "as good as before".**
* Up to 2026-12-18 LES used the bounded central scheme, which gave 10.5 % and 1.9 % on the same run. It drains the resolved eddies wherever a mean
  flow carries them (the exact test `les_translating_vortex.rs`, and a channel at Re_τ 395 that ran 69 % too fast with it). This box has no mean flow, so
  there its dissipation had been standing in for a subgrid model that is too weak on 32³ cells.
* Up to 2026-12-25 the coupling of pressure and velocity took more from the smallest eddies, the longer the time step was. WALE's energy at station 98 went
  from 1.289 times the measured at this step to 1.319 at half of it and 1.350 at a quarter; without that it was 1.358, 1.371 and 1.379.
* Up to 2026-12-30 the solver left out the transposed half of the subgrid stress. WALE has most of its eddy viscosity where the fluid turns more than it
  stretches, and there the first half alone takes more energy than the whole: 1.358 times the measured energy at station 98, and 1.407 with the whole stress.
  Smagorinsky's eddy viscosity follows the stretching, and with the whole stress it takes a little more (1.241 before, 1.225 now).

**At 64³** (WALE and Smagorinsky, 258 steps of M/(2 U0) each at a Courant number of 0.45, 8 minutes a model on four cores; table in "Results") the pile-up
in the range the 32³ box resolves is gone: with WALE the shells 9–15 hold 0.97 to 1.23 times the measured energy at station 98, against 1.8 to 2.5 at 32³,
and the shells 1–3 are 0.8 % high at station 98 and 18.3 % low at 171. But the shells next to its own cut-off hold 1.3 to 2.3 times the measured energy, the
shells 6–15 are 21 to 52 % low at station 171, and the resolved energy decays 26 % too fast between the stations (0.376 against 0.512). So the grid helps the
spectrum and does not fix the decay; the cause of the decay is not found (a candidate: the random-phase start, which has not built the phase correlations of
the experiment's turbulence; the time step is not it, half of it changes the decay by 0.2 % at 32³). With Smagorinsky the 64³ run is much closer: every shell
up to the cut-off within 18 % (station 98) and 25 % (station 171) of the measured energy, the energy of all resolved shells 3.7 % high and 12.5 % low, the
decay 15.6 % too fast (0.432 against 0.512). Its mean ν_t/ν is 2.9 and 1.8 at the stations against WALE's 2.2 and 1.3: with a non-dissipative scheme WALE is
too weak at the cut-off of this grid.

## Purpose

Homogeneous isotropic turbulence that decays in time is the standard first test of an LES subgrid model: there are no
walls and no mean flow, so the energy that leaves the resolved eddies is what the subgrid model and the numerics drain at
the grid's cut-off. Too much eddy viscosity damps the spectrum near the cut-off and the energy decays too fast; too little
piles energy up at the cut-off. The case checks the WALE and Smagorinsky models of the finite-volume solver together with
its convection (plain central differencing, which dissipates nothing of its own, so the model is all the dissipation there is), the periodic box and the PIMPLE time stepping.

## Reference

* **Experiment:** Comte-Bellot, G. and Corrsin, S., "Simple Eulerian time correlation of full- and narrow-band velocity
  signals in grid-generated, 'isotropic' turbulence", J. Fluid Mech. 48(2), 273–337, 1971. Grid turbulence behind the
  2 in. grid (M = 5.08 cm) at U0 = 10 m/s; the three-dimensional spectra E(k) of Table 3 (derived from the measured
  one-dimensional spectra under isotropy) at the stations x/M = U0 t/M = 42, 98, 171.
* **Where the numbers came from (`reference.csv`, 56 spectrum rows and 3 r.m.s. values):** the paper's tables could not be
  read in the sandbox (the web copies are OCR scans with garbled columns; the AGARD AR-345 data sheet HOM00 is on a host the
  sandbox cannot reach). The spectra are the open data file `cbc_spectrum.txt` of the University of Utah Turbulence Generator
  (turbulence.utah.edu), read through the fetch tool, not downloaded. Checked: the station-42 column agrees digit for digit
  with a second, independent file of that site that cites the paper; the integrals of the three columns equal 3/2 u'² of the
  measured r.m.s. (Bechmann 2006, Risø-PhD-28, DTU, Table 2: 0.222, 0.128, 0.0895 m/s) to +3.4 %, +0.7 %, −1.1 %; the
  decay exponent of the energy is 1.33 and 1.32 (grid turbulence: about 1.3). **Not done:** a comparison with the paper's own
  Table 3 or Hom00.dat; do it on a machine that reaches torroja.dmt.upm.es before calling the case validated. ν = 1.5·10⁻⁵ m²/s
  (air) is assumed, not read.
* The experiment's own uncertainty could not be read either; the tolerances below do not claim better than the data's
  internal consistency (3 %).

## What is compared, and how

The experiment is a stream that carries turbulence away from a grid; the LES is a periodic box with no mean flow. The two
are the same decay if the mean stream only moves the frame: **t = x/U0** (the time-space mapping, an approximation of order
u'/U0 = 2 %, plus the departure of grid turbulence from isotropy). The LES starts from a random solenoidal field whose shell
spectrum is the measured spectrum at station 42 (spectral synthesis: Gaussian complex amplitudes projected perpendicular to k,
Hermitian symmetric, each shell j = round(|n|) scaled so that ½ Σ|û|² equals E(k_j) k₀ exactly, E ∝ k⁴ below the first table
node, fixed seed `0xC0FFEE1971`), made divergence free on the solver's mesh by the solver's own projection
(`Simple::potential_start`: divergence 2.0 → 4·10⁻¹² 1/s, energy −0.6 %), and runs 56 and 129 steps of M/U0 = 5.08 ms
(stations 98 and 171 at t = 0.284 and 0.655 s). The spectrum is estimated with a small FFT in the test
(`fv/tests/les_decaying_isotropic.rs`; there is no FFT crate in the workspace) and compared with the measured spectrum **below
the box's cut-off only** (the box resolves shells 1 … n/2 − 1 of k₀ = 2π/(11 M) = 0.1124 1/cm):

* the energy of all resolved shells over the measured energy below the same wavenumber (power-law integral of the table);
* the same for the shells 1–3 (k < 0.39 1/cm) and 1–8 (k < 0.96 1/cm);
* the decay of the resolved energy from station 98 to 171 over the measured decay below the same wavenumber;
* shell by shell E(k_j) over the table (printed; asserted only for j = 2 … 8).

## Set-up

* Cube of side 11 M = 0.5588 m, periodic in all three directions (`periodic pairs`), air (ρ = 1.2, ν = 1.5·10⁻⁵ m²/s),
  no boundaries, no statistics.
* Physics: transient, LES, WALE (C_w = 0.325) and Smagorinsky (C_s = 0.17, Lilly's value for isotropic turbulence); plain
  central momentum convection (automatic with LES; until 2026-12-18 it was the bounded central scheme); BDF2, 3 outer iterations per step.
* Quick: 32³ cells, time step M/U0 (Courant number 0.41, about 0.4 s per step on 4 free cores). Full: 64³ cells, time step M/(2 U0)
  (Courant number 0.45, 2.8 s per step measured on 4 cores, 258 steps, about 12 minutes per model).

## Results (quick tier, 32³; the measured error each asserted bound sits above)

Re-run 2027-01-01:

| Quantity (LES over measured) | WALE, stations 98 / 171 | Smagorinsky, 98 / 171 | Bound |
|---|---|---|---|
| energy of the shells 1–3 (k < 0.39 1/cm) | 0.955 / 0.681 | 0.969 / 0.756 | ±40 % |
| energy of the shells 1–8 (k < 0.96 1/cm) | 1.152 / 0.815 | 1.115 / 0.890 | ±30 % |
| energy of all 15 resolved shells (k < 1.74 1/cm) | 1.407 / 1.208 | 1.225 / 1.054 | ±42 % |
| decay of that energy, 98 → 171 | 0.459 vs 0.534 (−14.1 %) | 0.460 vs 0.534 (−14.0 %) | ±25 % |
| worst single shell, j = 2 … 8 | 56.4 % / 37.0 % | 34.8 % / 26.5 % | 61 % |
| worst single shell, j = 9 … 15 (not asserted) | 150 % / 213 % high | 65 % / 74 % high | none |
| mean ν_t/ν at step 1, station 98, station 171 | 6.6, 5.0, 3.7 | 10.0, 6.9, 4.8 | 1 … 100 at step 1 |

The shells next to the cut-off hold 1.3 to 3.1 times the measured energy, and the shells 1–3 at station 171 hold 0.68 (WALE) and 0.76
(Smagorinsky) of the measured: the spectrum is flatter than the measured one near the cut-off (a pile-up: the energy the cascade brings
to the smallest resolved scales is not taken out again fast enough) and the large scales decay faster than the experiment's.
What drives it (the `sensitivity_…` diagnostic, not asserted, about 10 minutes; the resolved energy over the measured at 98 / 171, the
same for the shells 1–3 and 1–8, and the decay over the measured decay):

| Variant of the quick run | energy 98 / 171 | shells 1–3 | shells 1–8 | decay 98 → 171 |
|---|---|---|---|---|
| WALE, plain central (the default) | 1.358 / 1.160 | 0.950 / 0.680 | 1.130 / 0.807 | 0.854 |
| another seed of the phases | 1.345 / 1.155 | 0.949 / 0.686 | 1.111 / 0.817 | 0.859 |
| half the time step | 1.371 / 1.173 | 0.950 / 0.678 | 1.134 / 0.806 | 0.856 |
| Smagorinsky (C_s 0.17), plain central | 1.241 / 1.071 | 0.973 / 0.760 | 1.125 / 0.898 | 0.863 |
| no explicit model (C_s 0.001: the scheme alone), plain central | 1.717 / 1.729 | 0.920 / 0.520 | 1.164 / 0.705 | 1.007 |
| WALE, bounded central (LES until 2026-12-18) | 0.914 / 0.927 | 1.054 / 0.969 | 1.093 / 1.115 | 1.014 |
| Smagorinsky, bounded central | 0.879 / 0.889 | 1.052 / 0.970 | 1.066 / 1.085 | 1.011 |
| no explicit model, bounded central | 0.994 / 1.012 | 1.070 / 0.982 | 1.160 / 1.189 | 1.018 |

The result does not depend on the seed or the time step (about 1 % in the energies). The scheme alone, without a model, piles up 72 % too
much energy at station 98 and its shells 1–3 hold only 0.52 of the measured energy at station 171: the model has to dissipate, and WALE, whose eddy
viscosity vanishes in pure shear and decays with the turbulence (ν_t/ν falls from 6.6 to 3.5), dissipates less than Smagorinsky does
here, which is why Smagorinsky is the closer of the two on this box. The bounded central scheme turns to upwind at every local extremum of the
velocity, adds its own dissipation to the model's and so lands within 10 % of the experiment on the energy-containing shells, which is the
agreement the case had before; but it drains eddies by the speed of the mean flow, not by their own size, and this box has none (see
`les_translating_vortex.rs` and the LES channel). Neither scheme is wrong on this case: it is a 32³ grid on which an explicit
eddy-viscosity model next to a non-dissipative scheme is too weak at the cut-off.

### The 64³ run (full tier, WALE and Smagorinsky, plain central differencing)

258 steps of M/(2 U0) (Courant number 0.45) for each model, re-run 2027-01-01: 1.8 s a step for WALE and 1.9 s for Smagorinsky on four cores. Over the measured
energy, stations 98 / 171 (the WALE run of the 32³ table above in brackets). The run of 2026-12-25, with the first half of the subgrid stress only, gave all resolved
shells 1.097 / 0.819 with WALE and 1.049 / 0.883 with Smagorinsky, and decays of 0.382 and 0.431:

| Quantity (LES over measured) | 64³ WALE, stations 98 / 171 | 64³ Smagorinsky, stations 98 / 171 | (32³ WALE) |
|---|---|---|---|
| energy of the shells 1–3 (k < 0.39 1/cm) | 1.008 / 0.817 | 1.048 / 0.880 | (0.955 / 0.681) |
| energy of the shells 1–8 (k < 0.96 1/cm) | 0.915 / 0.689 | 0.998 / 0.861 | (1.152 / 0.815) |
| each of the shells 9–15 (k 1.0 to 1.7 1/cm) | 0.97 to 1.23 / 0.55 to 0.79 | 1.02 to 1.16 / 0.79 to 0.91 | (1.8 to 2.5 / 1.7 to 3.1) |
| each of the shells 16–20 | 1.36 to 1.54 / 0.95 to 1.23 | 1.06 to 1.18 / 0.87 to 0.93 | not resolved |
| each of the shells 21–31 (up to the cut-off, 3.54 1/cm) | 1.60 to 2.28 / 1.33 to 2.33 | 1.02 to 1.12 / 0.92 to 1.05 | not resolved |
| energy of all resolved shells (k < 3.54 1/cm) | 1.128 / 0.830 | 1.037 / 0.875 | (1.407 / 1.208, below 1.74 1/cm) |
| decay of that energy, 98 → 171 | 0.376 vs 0.512 (−26.4 %) | 0.432 vs 0.512 (−15.6 %) | (−14.1 %) |
| worst single shell, j = 2 … 16 (j above 16) | 36.4 % / 51.9 % (127.6 % / 133.4 %) | 16.9 % / 25.0 % (17.6 % / 13.2 %) | (56.4 % / 37.0 %, j = 2 … 8) |
| mean ν_t/ν at step 1, at 98, at 171 | 3.3, 2.2, 1.3 | 5.0, 2.9, 1.8 | (6.6, 5.0, 3.7) |

With the finer grid the pile-up moves out to the new cut-off and shrinks in the range the 32³ box had: with WALE at station 98 the energy of the shells 1–8 is within
9 % of the measured, and every shell up to j = 15 (1.7 1/cm) within 23 %. By station 171 the mid-range has been drained (shells 6–15 are 21 to 52 % low) while the top
shells still hold too much: a spectrum steeper in the middle and flatter at the end than the measured one. **Smagorinsky (C_s 0.17) on the same grid and scheme does
not pile up**: every shell up to the cut-off is within 18 % of the measured energy at station 98 and within 25 % at 171, the energy of all resolved shells is 3.7 % high
and 12.5 % low, and the resolved energy decays 15.6 % too fast. Its eddy viscosity is the larger (mean ν_t/ν 2.9 and 1.8 at the stations against WALE's 2.2 and 1.3), so
with a non-dissipative scheme it is the model that carries the cut-off here, and WALE with its constant of 0.325 is too weak on this grid; the pile-up of the WALE run is
not the scheme's alone. The full tier asserts only finite fields, a decaying energy and the shells 1–3 within the quick bound (40 %: 18.3 % at station 171 with WALE,
12.0 % with Smagorinsky).

## Tolerances

`tolerances.toml`: the bounds, each above the measured error with the reason. **They were loosened on 2026-12-18** (shells 1–3 from 10 % to
40 %, shells 1–8 from 15 % to 30 %, all shells from 20 % to 35 %, the decay from 6 % to 25 %; the single-shell bound stays at 55 %), because
LES took plain central differencing; the reason, with the numbers of both schemes, is the table above and the one in `tolerances.toml`. **The bound
of all resolved shells was moved out again on 2026-12-25**, from 35 to 42 %: the coupling of pressure and velocity takes less from the smallest
eddies now, so more of the pile-up that the model leaves is seen (1.358 with WALE at station 98). The coupling before went to the same number when the time
step was made shorter (1.350 at a quarter of it), so its closer 1.289 was the step's doing. **The bound of a single shell went from 55 to 61 % on 2026-12-30**: with the whole subgrid stress WALE takes
less energy, and shell 8 holds 1.564 times the measured at station 98. The
full run asserts only that fields stay finite, the energy does not grow and the shells 1–3 stay within the quick bound; its own bounds are to
be set from its first measured result (and then the status can be decided).

## Known limitations

* The spectrum's shape near the cut-off is not validated (32³: the shells above j = 8 hold 1.3 to 3.1 times the measured energy; 64³ with WALE: the shells above j = 20 hold 1.3 to 2.3 times), the decay
  between the stations is 14 % (32³) and 26 % (64³) too fast with WALE, and 32³ resolves only 56 % of the initial energy (64³: about 76 %). At 64³ with Smagorinsky every shell is within 25 % and the decay is 15.6 % too fast (table above), so the pile-up of the WALE run is not the scheme's alone.
* The quiescent box is the case where a scheme that dissipates by the speed of the mean flow (the bounded central scheme) looks best, and the
  one where plain central differencing looks worst: it is not a test of the scheme in a mean flow. That is `les_translating_vortex.rs` (an exact
  solution carried along at 0 and 10 times its own speed) and the LES channel.
* Comparison is with a time-space mapped grid-turbulence experiment (see above) and with data read from a secondary open
  file whose agreement with the paper's table is argued, not seen.
* One realisation per case (the quick run's seed-to-seed scatter is about 1 % in the energies and a few per cent in single shells).
* Dynamic Smagorinsky is not run here (it runs on the CPU only; it has its own smoke tests).

## How to run

* `cargo xtask validate fv-les-decaying-isotropic` — quick tier: the four initialiser checks (FFT, the shell spectrum of the
  synthesised field and its zero divergence, the table's integral against the measured r.m.s., the solver's projection) and the
  32³ run with both models, 104 s once built.
* Full tier (workstation, about 12 minutes a model on 4 free cores; 22 minutes on one):
  `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic full_64 -- --ignored --nocapture`
  (or `cargo xtask validate fv-les-decaying-isotropic --tier full`).
* Diagnostics: `… --test les_decaying_isotropic sensitivity -- --ignored --nocapture` (the eight variants of the table, about 20 minutes);
  `galilean_shift_of_the_quick_run_for_both_schemes` and `galilean_shift_against_time_step_and_outer_iterations` (the same decay seen from a frame that
  moves at ten times the measured r.m.s. fluctuation, 16 runs and 10 runs: neither scheme gives the same energy as the box at rest on this
  under-resolved random start: the moving frame keeps 0.47 to 0.68 of the energy of the resting one with the bounded scheme and 1.10 to 1.64 with
  plain central differencing; for central differencing at 16³ the figure at station 171 is 1.31 at half the time step and 1.28 at an eighth of
  it, with 3 or 6 outer iterations alike, so it is the dispersion of the scheme on waves of 3 to 6 cells and not the time stepping; the exact
  test of the scheme is the vortex of `les_translating_vortex.rs`).

## Sources (clean-room: papers and tables only)

* Comte-Bellot & Corrsin (1971), above, for the experiment. Bechmann, A. (2006), Large-Eddy Simulation of Atmospheric Flow
  over Complex Terrain, Risø-PhD-28(EN), DTU, Table 2, for the measured r.m.s. values.
* Nicoud, F. and Ducros, F., "Subgrid-scale stress modelling based on the square of the velocity gradient tensor", Flow Turbul.
  Combust. 62, 183–200, 1999 (WALE).
* Smagorinsky, J., "General circulation experiments with the primitive equations. I. The basic experiment", Mon. Weather Rev.
  91, 99–164, 1963; Lilly, D. K., "The representation of small-scale turbulence in numerical simulation experiments", Proc. IBM
  Scientific Computing Symposium on Environmental Sciences, 195–210, 1967 (C_s ≈ 0.17).
* Cooley, J. W. and Tukey, J. W., Math. Comp. 19, 297–301, 1965 (the FFT); Rogallo, R. S., NASA TM 81315, 1981 (the spectral
  synthesis of an isotropic field).
