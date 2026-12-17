# LES of decaying isotropic turbulence (Comte-Bellot & Corrsin 1971) (`fv-les-decaying-isotropic`)

Status: **not validated; does not run yet.** Periodic boundary pairs exist now (all three
directions can be paired), but the case still needs an initial velocity field with a given
spectrum and the spectrum of the box after the run. The quick tier runs the smoke test of the
subgrid models instead. Re-run 2026-12-17 (release build): the quick run passes in 0.4 s (once built). reference.csv holds no published numbers yet and the box's set-up is not built, so nothing is compared with Comte-Bellot and Corrsin's spectra.

## Purpose

Homogeneous isotropic turbulence that decays in time is the standard first test of an LES
subgrid model: there are no walls and no mean flow, so the energy that leaves the resolved
eddies is exactly what the subgrid model drains at the grid's cut-off. Too much eddy viscosity
damps the spectrum near the cut-off and the energy decays too fast; too little piles energy up
at the cut-off. The case checks the WALE, Smagorinsky and dynamic Smagorinsky models of the
finite-volume solver and its low-dissipation convection (bounded central differencing), whose
numerical dissipation adds to the model's.

## Reference

* **Experiment:** Comte-Bellot, G. and Corrsin, S., "Simple Eulerian time correlation of full-
  and narrow-band velocity signals in grid-generated, 'isotropic' turbulence", J. Fluid Mech.
  48(2), 273–337, 1971. Grid turbulence behind a grid of mesh M = 5.08 cm at U0 = 10 m/s;
  hot-wire spectra at three stations, t U0 / M = 42, 98 and 171 (t = x / U0), corrected for the
  wire's length. Experimental uncertainty: see the paper; the turbulence is close to isotropic,
  not exactly (the paper uses a contraction to improve it).
* **Provenance:** nothing is in `reference.csv` yet. The spectra are to be typed in from the
  paper's tables, each row with its table number.

## Set-up

* A cube of side about 11 M (0.56 m), periodic in all three directions; air, ν = 1.5·10⁻⁵ m²/s.
* Initial field: a random, divergence-free velocity field whose three-dimensional energy
  spectrum is the measured one at t U0 / M = 42 (phases random); the pressure from it.
* Grids: 32³ and 64³ cubic cells (the experiment's spectra extend beyond both cut-offs).
* Physics: transient, LES with each subgrid model in turn (`scale_resolving.set` subgrid
  `wale`, `smagorinsky` with constant 0.17, `dynamic_smagorinsky`); bounded central
  differencing for momentum (automatic with LES); automatic time step (Courant 0.5).
* Run to t U0 / M = 171 (simulated time (171 − 42) M / U0 = 0.66 s); no time statistics (the
  flow is not statistically steady): compare instantaneous spectra.

## Results

None yet.

## Tolerances

None yet (see `tolerances.toml` for the planned checks).

## Known limitations

* The periodic box is not set up as a case file yet (periodic pairs exist: see
  [docs/models/periodic-and-interfaces.md](../../docs/models/periodic-and-interfaces.md)).
* There is no initialiser for a random field with a given spectrum.
* There is no spectrum post-processing (three-dimensional E(k) of a periodic box) yet.

## How to run

`cargo xtask validate fv-les-decaying-isotropic` runs the quick tier: the smoke test
`les_subgrid_models_run_a_few_finite_steps` in `fv/tests/les_des.rs` (a few LES steps of each
subgrid model on a tiny channel; seconds).

## Sources (clean-room)

* Comte-Bellot & Corrsin (1971), above, for the experiment.
* Nicoud, F. and Ducros, F., "Subgrid-scale stress modelling based on the square of the velocity
  gradient tensor", Flow Turbul. Combust. 62, 183–200, 1999 (WALE).
* Smagorinsky, J., "General circulation experiments with the primitive equations. I. The basic
  experiment", Mon. Weather Rev. 91, 99–164, 1963; Lilly, D. K., "The representation of
  small-scale turbulence in numerical simulation experiments", Proc. IBM Scientific Computing
  Symposium on Environmental Sciences, 195–210, 1967 (C_s ≈ 0.17 in the inertial range).
* Germano, M., Piomelli, U., Moin, P. and Cabot, W. H., "A dynamic subgrid-scale eddy viscosity
  model", Phys. Fluids A 3, 1760–1765, 1991; Lilly, D. K., "A proposed modification of the
  Germano subgrid-scale closure method", Phys. Fluids A 4, 633–635, 1992.
