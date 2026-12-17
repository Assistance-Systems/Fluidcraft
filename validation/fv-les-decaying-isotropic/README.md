# LES of decaying isotropic turbulence (Comte-Bellot & Corrsin 1971) (`fv-les-decaying-isotropic`)

Status: **partial.** The case runs (re-run 2026-12-17, release build, 4 cores): 32³ cells, WALE and Smagorinsky, both
stations, 104 s for the whole quick tier. The energy of the resolved large scales follows the experiment (shells below
0.39 1/cm within 5.0 %, below 0.96 1/cm within 10.5 %, about three quarters of the resolved energy), the decay from
station 98 to 171 is within 1.9 %, and the energy of all resolved shells is 9 to 14 % low. The spectrum shape does **not**
match: single shells of the energy-containing range are off by up to 44 %, and the shells next to the cut-off hold only
14 to 35 % of the measured energy, because the second-order scheme and the subgrid model drain the smallest resolved
scales. The 64³ run is defined (`full_64`) but has NOT been run; it is the one that can move the status to validated.

## Purpose

Homogeneous isotropic turbulence that decays in time is the standard first test of an LES subgrid model: there are no
walls and no mean flow, so the energy that leaves the resolved eddies is what the subgrid model and the numerics drain at
the grid's cut-off. Too much eddy viscosity damps the spectrum near the cut-off and the energy decays too fast; too little
piles energy up at the cut-off. The case checks the WALE and Smagorinsky models of the finite-volume solver together with
its low-dissipation convection (bounded central differencing), the periodic box and the PIMPLE time stepping.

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
* Physics: transient, LES, WALE (C_w = 0.325) and Smagorinsky (C_s = 0.17, Lilly's value for isotropic turbulence); bounded
  central momentum convection (automatic with LES); BDF2, 3 outer iterations per step.
* Quick: 32³ cells, time step M/U0 (Courant number 0.37, 0.33–0.37 s per step). Full: 64³ cells, time step M/(2 U0)
  (Courant number 0.42, 2.8 s per step measured on 4 cores, 258 steps, about 12 minutes per model).

## Results (quick tier, 32³; the measured error each asserted bound sits above)

| Quantity (LES over measured) | WALE, stations 98 / 171 | Smagorinsky, 98 / 171 | Bound |
|---|---|---|---|
| energy of the shells 1–3 (k < 0.39 1/cm) | 1.050 / 0.969 | 1.048 / 0.971 | ±10 % |
| energy of the shells 1–8 (k < 0.96 1/cm) | 1.078 / 1.105 | 1.052 / 1.076 | ±15 % |
| energy of all 15 resolved shells (k < 1.74 1/cm) | 0.898 / 0.915 | 0.864 / 0.878 | ±20 % |
| decay of that energy, 98 → 171 | 0.544 vs 0.534 (+1.9 %) | 0.543 vs 0.534 (+1.7 %) | ±6 % |
| worst single shell, j = 2 … 8 | 26.6 % / 44.3 % | 24.9 % / 40.3 % | 55 % |
| worst single shell, j = 9 … 15 (not asserted) | 78 % / 82 % low | 83 % / 86 % low | none |
| mean ν_t/ν at steps 1, 56, 129 | 6.5, 3.0, 2.0 | 9.8, 4.8, 3.4 | 1 … 100 at step 1 |

The shells 4 and 5 hold 25–44 % too much energy and the shells 9–15 are 20–85 % too low: the spectrum is steeper than the
measured one near the cut-off. What drives the error (`sensitivity_…`, not asserted; resolved energy ratio at 98 / 171):

| Variant of the quick run | energy 98 / 171 | shells 1–8 | decay 98 → 171 |
|---|---|---|---|
| WALE, as above | 0.898 / 0.915 | 1.078 / 1.105 | 1.019 |
| another seed of the phases | 0.897 / 0.923 | 1.078 / 1.116 | 1.029 |
| half the time step | 0.906 / 0.922 | 1.086 / 1.111 | 1.018 |
| no explicit model (C_s = 0.001: the scheme alone) | 0.972 / 0.994 | 1.141 / 1.175 | 1.023 |
| WALE, plain central differencing | 1.289 / 1.077 | 1.096 / 0.787 | 0.835 |

The result does not depend on the seed or the time step (about 1 %). The bounded central scheme (which turns to upwind at local
extrema of the velocity) is dissipative at the smallest scales: with no explicit model the resolved energy is within 3 % of
the experiment's, so the explicit model adds its dissipation to the scheme's and the energy is 9–14 % low; plain central
differencing with the same WALE piles energy up near the cut-off (the top shells hold twice the measured energy) and its
large scales lose energy faster than the experiment (0.68 of it in the shells 1–3 at station 171). Neither is a bug of the
models; the sum of a second-order scheme and an eddy-viscosity model on a 32³ grid is what the numbers show.

## Tolerances

`tolerances.toml`: the bounds, each above the measured error with the reason. The full run asserts only that fields stay
finite, the energy does not grow and the shells 1–3 stay within the quick bound; its own bounds are to be set from its first
measured result (and then the status can be decided).

## Known limitations

* The 64³ run has not been run; the spectrum's shape near the cut-off is not validated, and 32³ resolves only 56 % of the
  initial energy.
* Comparison is with a time-space mapped grid-turbulence experiment (see above) and with data read from a secondary open
  file whose agreement with the paper's table is argued, not seen.
* One realisation per case (the quick run's seed-to-seed scatter is about 1 % in the energies and a few per cent in single shells).
* Dynamic Smagorinsky is not run here (it runs on the CPU only; it has its own smoke tests).

## How to run

* `cargo xtask validate fv-les-decaying-isotropic` — quick tier: the four initialiser checks (FFT, the shell spectrum of the
  synthesised field and its zero divergence, the table's integral against the measured r.m.s., the solver's projection) and the
  32³ run with both models, 104 s once built.
* Full tier (workstation, about 25 minutes on 4 cores):
  `cargo test --release -p fluidcraft-fv --test les_decaying_isotropic full_64 -- --ignored --nocapture`
  (or `cargo xtask validate fv-les-decaying-isotropic --tier full`).
* Diagnostics (about 8 minutes): `… --test les_decaying_isotropic sensitivity -- --ignored --nocapture`.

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
