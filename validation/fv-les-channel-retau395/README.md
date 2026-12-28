# Wall-resolved LES of turbulent channel flow, Re_τ = 395 (`fv-les-channel-retau395`)

Status: **partial.** The full-size run (48 x 64 x 48, 4070 Ti, 2026-12-18) gives a bulk velocity 2.7 % under the DNS's, the mean velocity within 4.1 % and the shear stress within 3.5 % at y+ 15 to 300, but the fluctuations 11 to 28 % off near the wall. What exists: the channel builds from the case contract (two periodic pairs, the streamwise one driven by a pressure drop of 1 Pa/m, WALE, time
statistics averaged over x, z and the two halves); its quick tier runs (re-run 2026-12-18, release build, about 22 s with the box shared): a 16 x 24 x 16 smoke channel over one
time unit (105 steps at a Courant number of 0.5 along the flow), the mean-flow momentum balance d<u>/dt = drive - mean wall shear holding to 0.3 % (tolerance 1 %), the drive
exactly the one asked, finite fields; and the DNS rows of Moser, Kim and Mansour (1999) are in `reference.csv`. The runs made so far (the full-size one, the 2026-12-18 run on the 4070 Ti, is the one that decides):

| Run | Bulk velocity (DNS 17.54) | What it showed |
|---|---|---|
| 2026-12-17, 48 x 64 x 48, the bounded central scheme LES had then, CPU and the 4070 Ti | 24.0 (CPU), 24.2 (GPU): +38 % | CPU and GPU agree; the flow relaminarised at the start and turbulence came back at t about 8 |
| 2026-12-18, 24 x 32 x 24, WALE, CPU, to t = 40 (statistics from 20), bounded central | 29.65: +69 % | wall shear 0.975, u' +115 % and v' -80 % at y+ about 30: the near-wall cycle is broken |
| the same with plain central differencing | 19.25: +9.8 % | wall shear 1.042, U+ +3 to +14 %, -u'v' within -3 to +4 % at y+ 100 to 300, but u' +50 to +58 % and w' +23 % at y+ 5 to 30 (a pile-up on a grid this coarse) |
| 2026-12-25, the same grid and scheme, after the coupling of pressure and velocity was made to take less from the smallest eddies | 18.96: +8.1 % | wall shear 1.046, U+ +2 to +13 %, -u'v' within -4 to +4 % at y+ 100 to 300, u' +25 to +56 % at y+ 5 to 50, w' +23 to +30 % at y+ 5 to 15. 0.13.0 beside it, with the same start and steps: 19.32 (+10.1 %), U+ +3 to +15 %. The runs below are from before this change |
| 2026-12-18, 32 x 48 x 32, WALE, CPU, plain central differencing, to t = 30 (statistics from 15) | 17.78: +1.3 % | wall shear 1.04 (the last ten reports 1.01 to 1.10), the bulk velocity still falling slowly (17.84 at t = 22, 17.78 at t = 30); U+ -1 to +6 %, -u'v' -7 to +3 % over y+ 5 to 300, but u' +23 to +36 % at y+ 5 to 50, v' -45 % (y+ 5) to -12 % (y+ 300), w' +25 % (y+ 5) to -18 % (y+ 300): the mean flow is right to a few percent, the fluctuations of a grid with dx+ about 78 and dz+ about 39 are not |
| 2026-12-18, **48 x 64 x 48 (full size)**, WALE, the 4070 Ti in 64-bit, plain central differencing, to t = 50 (statistics from 25: 783 samples, 25 time units) | **17.07: -2.7 %** | wall shear 1.02 to 1.05; the bulk velocity fell from 17.33 (t = 21) to 17.09 (t = 37) and stayed within 17.07 to 17.09 from t = 41.5 to 50; U+ within 4.1 % at y+ 5 to 300 (within 0.6 % at y+ 15 to 100), -u'v' within 3.5 % at y+ 15 to 300, but u' +11 to +20 % at y+ 5 to 50, v' -11 to -28 % and w' -9 to -16 % at y+ 30 to 300 (the worst of the 40 comparisons is v' at y+ 5, -28.0 %) |
| the same grid and run with the bounded central scheme LES had before and a strong start (`--amp 3 --u0 0.8`), the 4070 Ti, stopped at t = 36.7 for memory | 23.06: +31 %, still rising (21.7 at t = 25.6, 22.7 at 33.5, 23.06 at 36.7) | wall shear 0.85 to 0.96: with the old scheme the flow stays far off whatever the start; no profile table (stopped before the statistics were written) |

The first run is why LES now takes plain central differencing for the momentum: the bounded scheme adds a viscosity of about U dx/2 at every local extremum of the velocity, many
times the molecular viscosity and the model's eddy viscosity when the mean flow is ten or more times the fluctuations (`fv/tests/les_translating_vortex.rs` shows it on an exact solution;
`docs/models/les-des.md`, "Why LES takes plain central differencing"). The full-size run (the recipe is in `pc-run.md`, section 3) took 5 539 s for 15 656 steps, a second run sharing the card most of the time. **Not done:** the same run on the CPU (about 15 hours; the ignored test), a longer average
(this one is one realisation of 25 time units, the DNS convention is 20 or more flow-throughs), the medium grid (64 x 96 x 64) and a lower Courant number (0.25) to see how much of the fluctuation error is the time step.

## Purpose

Fully developed turbulent channel flow is the standard test of wall-resolved LES: the mean
velocity in wall units (viscous sublayer, buffer layer, log law) and the near-wall peaks of the
Reynolds stresses depend on how well the grid and the subgrid model resolve the near-wall
streaks. It checks the WALE model's behaviour at a wall (its eddy viscosity vanishes there by
itself, as y³), the central convection (a non-dissipative scheme: the model has to carry all the dissipation), the automatic time step and the time
statistics (mean velocity, RMS, resolved shear stress), against DNS.

## Reference

* **DNS:** Moser, R. D., Kim, J. and Mansour, N. N., "Direct numerical simulation of turbulent
  channel flow up to Re_τ = 590", Phys. Fluids 11(4), 943–945, 1999. The Re_τ = 395 case:
  domain 2πδ × 2δ × πδ, spectral method; mean velocity and Reynolds-stress profiles are
  published as data files by the authors. A DNS has no measurement error; its statistical
  uncertainty is small against the LES's.
* **Provenance:** the rows of `reference.csv` were converted on the workstation from the authors' data files `chan395.means` and `chan395.reystress` (read
  from the mirror at torroja.dmt.upm.es; the files have Re_τ = 392.24, the paper's nominal value is 395) with the conversion in `pc-run.md`; each row names the file and the
  interpolation (linear in y⁺). The bulk velocity 17.54472 is the integral of the mean profile of the file over the half height.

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
  reduces to no slip with y⁺ < 1), plain central differencing (what LES takes since 2026-12-18; the bounded
  central scheme before), automatic time step (Courant 0.5).
* Start from a mean profile with random disturbances; let the flow become statistically
  steady (about 20 δ/u_τ), then average over at least another 20 δ/u_τ, also over the two
  halves of the channel and the homogeneous directions.

## Results

The cloud runs of the table at the top (the bench `gpu_les_bench --cpu-run T ...`, which runs the case on the CPU with the statistics and prints the profile against the DNS rows;
cost 2.3 to 2.6e-5 s per cell-step on two shared threads, so 49 minutes for the 24 x 32 x 24 runs to t = 40).

The 32 x 48 x 32 run (dx+ about 78, dz+ about 39, dt 0.00479; 6265 steps in 7083 s, 2.3e-5 s per cell-step; 627 samples of the statistics over 15.0 time units, from t = 15 to 30) against the DNS rows:

| y+ | U+ | u' | v' | w' | -u'v' |
|---|---|---|---|---|---|
| 5 | +2.9 % | +23.4 % | -44.8 % | +25.0 % | -7.1 % |
| 10 | +4.1 % | +32.2 % | -35.8 % | +22.4 % | -2.6 % |
| 15 | +4.2 % | +34.9 % | -30.8 % | +13.9 % | -2.9 % |
| 30 | +5.1 % | +36.4 % | -23.9 % | +0.5 % | -3.5 % |
| 50 | +5.9 % | +33.3 % | -20.1 % | -4.7 % | -2.8 % |
| 100 | +5.2 % | +15.8 % | -16.5 % | -6.5 % | -0.6 % |
| 200 | +1.6 % | -2.4 % | -12.2 % | -7.1 % | +2.5 % |
| 300 | -0.9 % | -5.3 % | -11.7 % | -18.4 % | +2.9 % |

The worst of the 40 comparisons is v' at y+ 5 (-44.8 %). What the grids show: the bulk velocity goes +69 % (24 x 32 x 24, bounded) to +9.8 % (24 x 32 x 24, central; +8.1 % since 2026-12-25) to +1.3 % (32 x 48 x 32, central), and with the central scheme the excess of u' at y+ 30 goes from +58 % to +36 % and the deficit of v' from -33 % to -24 % when the grid is refined. The mean profile and the shear stress are within a few percent; the split of the fluctuations between the directions is not (the streamwise ones too large, the wall-normal ones too small near the wall), and that is the part a finer grid has to bring. It is not known whether the full size (48 x 64 x 48) closes it. The run is not settled to the last percent either: the bulk velocity still fell by 0.06 between t = 22 and 30, and 15 time units of averaging is short against the 20 or more of the DNS convention. The full-size run with the central scheme is the one that decides (about 65 minutes on the 4070 Ti, `pc-run.md` section 3).

The full-size run (48 x 64 x 48, dx+ 52, dz+ 26, first cell centre y+ 0.8; the 4070 Ti, 64-bit; WALE, plain central differencing, Courant 0.5, 15 656 steps; 783 samples of the statistics from t = 25 to 50) against the DNS rows:

| y+ | U+ | u' | v' | w' | -u'v' |
|---|---|---|---|---|---|
| 5 | +1.8 % | +17.2 % | -28.0 % | +9.6 % | +15.7 % |
| 10 | +0.9 % | +19.8 % | -21.8 % | +6.2 % | +7.5 % |
| 15 | +0.2 % | +19.4 % | -18.1 % | +0.3 % | +3.5 % |
| 30 | -0.6 % | +16.0 % | -15.0 % | -8.9 % | -1.0 % |
| 50 | -0.0 % | +11.2 % | -14.1 % | -13.0 % | -1.3 % |
| 100 | -0.5 % | -0.4 % | -13.9 % | -14.6 % | -0.4 % |
| 200 | -2.7 % | -8.2 % | -10.9 % | -9.7 % | +1.8 % |
| 300 | -4.1 % | -8.4 % | -13.4 % | -16.1 % | +1.8 % |

The bulk velocity is 17.069 against the DNS's 17.545 of the rows (-2.7 %; it was 18.40 at t = 1.6, 17.74 at 11.2, 17.33 at 20.8, 17.13 at 31.9, 17.09 at 36.7 and 17.07 to 17.09 over the last 8.5 time units), and the mean wall shear is 1.02 to 1.05 at the reports (1 when the drive and the wall balance), so the friction velocity of the run is about 1 to 2 % above the drive's that the table's wall units use. Against the 32 x 48 x 32 cloud run the finer grid brings the
near-wall u' from +23..+36 % to +11..+20 %, v' at y+ 5 from -45 % to -28 %, w' at y+ 5 from +25 % to +10 %; the mean velocity is closer near the wall and now below the DNS from y+ 200 out. The mean flow and the shear stress are right to a few percent; the fluctuations are not: the
streamwise ones 11 to 20 % too high and the wall-normal ones 14 to 28 % too low in the buffer layer, and the wall-normal and spanwise ones 9 to 16 % low in the outer part. That is the picture of a grid with dx+ 52 and dz+ 26 and a model that adds little eddy viscosity near the wall; it was not
tested here whether the medium grid or a smaller time step closes it. The statistic of the planned gate (bulk velocity within 5 %) is met.

Quick tier:

| Check | Result |
|---|---|
| d<u>/dt against drive - mean wall shear (105 steps, t = 1.006) | 0.4396 against 0.4408 (0.3 %) |
| Pressure gradient reported by the drive | -1 (as asked) |
| Cost | 1.9e-5 s per cell-step with 3 outer iterations on 6 144 cells (12.3 s for 105 steps) |

The wall shear of the smoke channel falls from 1.0 to 0.43 within the time unit and the first cell
centre (y+ 2.4) has U+ 1.3 (a developed profile has 2.4): the start does not carry turbulence over that short a run, as expected
for a smoke test; nothing is concluded about the full run from it.

## Tolerances

`tolerances.toml`: the quick run's bounds with their reasons, and the full run's, set from the first full-size run (the 4070 Ti, 2026-12-18) with a margin: bulk velocity within 5 % of the DNS
(measured -2.7 %), U+ at the eight stations within 6 % (measured at most 4.1 %), -u'v' at y+ 15 to 300 within 6 % (at most 3.5 %; at y+ 5 and 10 the shear stress is small and the error 16 and 8 %, not gated),
u', v' and w' within 25, 35 and 22 % at the eight stations (at most 19.8, 28.0, 16.1 %). The fluctuation bounds hold the grid's present quality; they are not the accuracy asked of a good wall-resolved LES.
They are asserted by the ignored CPU test, which has not been run (about 15 hours); the 4070 Ti run is what they were set from.

## Known limitations

* The full run (coarse grid 48 x 64 x 48, 50 time units) has been made once, on the 4070 Ti in 64-bit numbers (one realisation, 25 time units of statistics); the ignored CPU test (about 15 hours on 4 cores) has not been run;
  the cloud runs are on 24 x 32 x 24 and 32 x 48 x 32 grids, average 15 to 20 time units, and are single realisations. A GPU run and a CPU run part company in detail after a few steps (the flow is chaotic), so the CPU run would give other
  statistics within their sampling error, which was not measured.
* A full-size run on the 4070 Ti through WSL (the dzn driver) grows by about 1.2 MB of resident memory per step (165 MB a minute, 12 GB after 10 000 steps; the same run on a software device stays flat): two runs at once took the 32 GB
  workstation to 3 GB free. Run one at a time and watch the memory (`pc-run.md`).
* Plain central differencing does not dissipate by itself, so the result depends on the model on a grid that is too coarse for it (the 24 x 32 x 24 run has u' 25 to 56 % too high next to the wall, the 32 x 48 x 32 run 23 to 36 %).
  The time stepping loses energy too (a Taylor-Green vortex of 8 cells loses 3 % more than the exact decay at Courant 0.05 and 5 % at 0.12, and 33 % when it is carried along at 0.56:
  `les_translating_vortex.rs`, `docs/models/les-des.md`), and the channel runs at Courant 0.5: a run at 0.25 would show how much of the error is the time step. Not run.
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
`LES_T_SPIN` and `LES_T_STATS` set the lengths in time units; defaults 25 and 25) on the CPU, which reads the DNS rows of `reference.csv`. A smaller grid or the card:
`cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench -- --n 32 48 32 --cpu-steps 0 --no-f32 --no-f64 --cpu-run 30 --report 200 --stats-every 5 --stats-from 15 --profile`
(the CPU run of the cloud, with the cell counts you choose), and `... gpu_les_bench -- --scheme central --cpu-steps 0 --no-f32 --steps 10 --run 50 --report 500 --stats-every 10 --stats-from 25 --profile`
for the full size on a real card (`pc-run.md`, section 3).

## Sources (clean-room)

* Moser, Kim & Mansour (1999), above.
* Piomelli, U. and Chasnov, J. R., "Large-eddy simulations: theory and applications", in
  Turbulence and Transition Modelling (Hallbäck, Henningson, Johansson and Alfredsson, eds.),
  Kluwer, 269–336, 1996 (grid spacings of wall-resolved LES).
* Choi, H. and Moin, P., "Grid-point requirements for large eddy simulation: Chapman's
  estimates revisited", Phys. Fluids 24, 011702, 2012.
* Nicoud, F. and Ducros, F., Flow Turbul. Combust. 62, 183–200, 1999 (WALE).
