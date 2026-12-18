# Wall-resolved LES of turbulent channel flow, Re_τ = 395 (`fv-les-channel-retau395`)

Status: **not validated.** The channel now builds from the case contract (two periodic pairs, the streamwise one driven by a pressure drop of 1 Pa/m, WALE, time statistics averaged over x, z and the two halves) and its quick tier runs (re-run 2026-12-17, release build, about 13 s): a 16 x 24 x 16 smoke channel over one time unit (105 steps at a Courant number of 0.5 along the flow), the mean-flow momentum balance d<u>/dt = drive - mean wall shear holding to 0.3 % (tolerance 1 %), the drive exactly the one asked, finite fields. That is a check of the set-up and the bookkeeping, not a validation: the coarse 48 x 64 x 48 run against the Moser-Kim-Mansour (MKM) profiles has NOT been run (an estimated 12 hours on this 4-core box: 15 700 steps of 3.2e-3 at 2.8 s each, extrapolated linearly from the measured 1.9e-5 s per cell-step of the quick run, not measured on the coarse grid; see validation/fv-les-channel-retau395/pc-run.md for the PC command) and `reference.csv` has no DNS rows: the data hosts (turbulence.oden.utexas.edu, torroja.dmt.upm.es) were not reachable from the sandbox that built this case, and numbers are never typed from memory. Whether the start (Reichardt's profile with a modest disturbance) sustains turbulence on the coarse grid is also not known yet.

## Purpose

Fully developed turbulent channel flow is the standard test of wall-resolved LES: the mean
velocity in wall units (viscous sublayer, buffer layer, log law) and the near-wall peaks of the
Reynolds stresses depend on how well the grid and the subgrid model resolve the near-wall
streaks. It checks the WALE model's behaviour at a wall (its eddy viscosity vanishes there by
itself, as y³), the bounded central convection, the automatic time step and the time
statistics (mean velocity, RMS, resolved shear stress), against DNS.

## Reference

* **DNS:** Moser, R. D., Kim, J. and Mansour, N. N., "Direct numerical simulation of turbulent
  channel flow up to Re_τ = 590", Phys. Fluids 11(4), 943–945, 1999. The Re_τ = 395 case:
  domain 2πδ × 2δ × πδ, spectral method; mean velocity and Reynolds-stress profiles are
  published as data files by the authors. A DNS has no measurement error; its statistical
  uncertainty is small against the LES's.
* **Provenance:** nothing is in `reference.csv` yet; the profiles are to be typed in from the
  authors' data files, each row with the file it came from.

## Set-up

* Domain 2πδ × 2δ × πδ (x streamwise, y across, z spanwise), periodic in x and z, no-slip
  walls at y = 0 and 2δ. Lengths in δ, speeds in u_τ, ν = 1/395.
* Driven by a constant mean pressure gradient −dp/dx = u_τ²/δ (then Re_τ = 395 by
  construction and the bulk velocity is the result), or by a constant bulk velocity (then
  Re_τ is the result).
* Grids (wall units): coarse 48 × 64 × 48 cells (Δx⁺ ≈ 52, Δz⁺ ≈ 26), medium 64 × 96 × 64
  (Δx⁺ ≈ 39, Δz⁺ ≈ 19); y graded so the first cell centre sits at y⁺ < 1. These follow the
  usual wall-resolved LES spacings, Δx⁺ ≈ 50–150, Δz⁺ ≈ 15–40, Δy⁺ < 1 at the wall (Piomelli &
  Chasnov 1996), which the advisor checks (`bp.les.wall_resolution`).
* Physics: transient, LES (WALE; dynamic Smagorinsky for comparison), all-y⁺ wall law (it
  reduces to no slip with y⁺ < 1), bounded central differencing, automatic time step
  (Courant 0.5).
* Start from a mean profile with random disturbances; let the flow become statistically
  steady (about 20 δ/u_τ), then average over at least another 20 δ/u_τ, also over the two
  halves of the channel and the homogeneous directions.

## Results

Quick tier only (the full run is not done):

| Check | Result |
|---|---|
| d<u>/dt against drive - mean wall shear (105 steps, t = 1.006) | 0.4396 against 0.4408 (0.3 %) |
| Pressure gradient reported by the drive | -1 (as asked) |
| Cost | 1.9e-5 s per cell-step with 3 outer iterations on 6 144 cells (12.3 s for 105 steps) |

The wall shear of the smoke channel falls from 1.0 to 0.43 within the time unit and the first cell
centre (y+ 2.4) has U+ 1.3 (a developed profile has 2.4): the start does not carry turbulence over that short a run, as expected
for a smoke test; nothing is concluded about the full run from it.

## Tolerances

`tolerances.toml`: the quick run's bounds with their reasons; the full run's bounds are to be set
from its first measured result.

## Known limitations

* The full run (coarse grid, 50 time units) is not run and its DNS reference rows are missing.
* The solver's automatic LES time step takes the case's initial speed (here 1) as the reference speed and the
  smallest cell as the length: for this channel it would run at a Courant number above 2 along the flow. The tests
  pass their own step (Courant 0.5 at the centreline speed of about 20.5 u_tau). A case that sets the bulk speed as
  the initial velocity gets a safe but over-small step from the solver.
* The start may not stay turbulent (a perturbed Reichardt profile): if the wall shear decays and
  does not recover within about 10 time units, seed it harder or start from a precursor.
* The averages use the resolved statistics only (the subgrid stress is not added; it is small at
  a wall-resolved grid but not zero), over layers of cells (a stretched grid in y has the mean at
  cell centres, with no interpolation to the DNS stations beyond the linear one in the test).
* The statistics are in time and, in the test, over x, z and the two halves of the channel; the
  halves enter with the proper signs (-u'v' flips) and the first layers are compared in wall units
  with u_tau = 1 (the drive), not with the measured friction velocity.

## How to run

`cargo xtask validate fv-les-channel-retau395` runs the quick tier: the periodic-channel smoke
test `quick_a_small_periodic_channel_runs_and_its_momentum_balances` in
`fv/tests/les_channel_retau395.rs` (seconds) and the earlier LES statistics and restart smoke test.
The full tier is an ignored test (`cargo test --release -p fluidcraft-fv --test les_channel_retau395 -- --ignored --nocapture`,
`LES_T_SPIN` and `LES_T_STATS` set the lengths in time units; defaults 25 and 25); it needs the DNS rows of
`reference.csv`, which the conversion in validation/fv-les-channel-retau395/pc-run.md writes from the authors' data files.

## Sources (clean-room)

* Moser, Kim & Mansour (1999), above.
* Piomelli, U. and Chasnov, J. R., "Large-eddy simulations: theory and applications", in
  Turbulence and Transition Modelling (Hallbäck, Henningson, Johansson and Alfredsson, eds.),
  Kluwer, 269–336, 1996 (grid spacings of wall-resolved LES).
* Choi, H. and Moin, P., "Grid-point requirements for large eddy simulation: Chapman's
  estimates revisited", Phys. Fluids 24, 011702, 2012.
* Nicoud, F. and Ducros, F., Flow Turbul. Combust. 62, 183–200, 1999 (WALE).
