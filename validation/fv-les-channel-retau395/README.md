# Wall-resolved LES of turbulent channel flow, Re_τ = 395 (`fv-les-channel-retau395`)

Status: **not validated; does not run yet.** Periodic boundary pairs and a flow drive (a mass
flow or a mean pressure gradient) exist now; the channel still has to be set up as a case file
with them, and the statistics averaged over the homogeneous directions. The quick tier runs an
LES smoke test instead. Re-run 2026-12-17 (release build): the quick run passes in 0.3 s (once built). reference.csv holds no published numbers yet and the channel's set-up is not built, so nothing is compared with the DNS of Moser, Kim and Mansour.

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

None yet.

## Tolerances

None yet (see `tolerances.toml` for the planned checks).

## Known limitations

* The channel is not set up with periodic pairs and the flow drive yet (both exist: see
  [docs/models/periodic-and-interfaces.md](../../docs/models/periodic-and-interfaces.md)).
* The time statistics average in time only; averaging over the homogeneous directions (x, z)
  and the two halves is post-processing still to write.

## How to run

`cargo xtask validate fv-les-channel-retau395` runs the quick tier: the smoke test
`les_restart_continues_the_statistics_exactly` in `fv/tests/les_des.rs` (an LES on a tiny
channel, its time statistics and an exact restart from a checkpoint; seconds).

## Sources (clean-room)

* Moser, Kim & Mansour (1999), above.
* Piomelli, U. and Chasnov, J. R., "Large-eddy simulations: theory and applications", in
  Turbulence and Transition Modelling (Hallbäck, Henningson, Johansson and Alfredsson, eds.),
  Kluwer, 269–336, 1996 (grid spacings of wall-resolved LES).
* Choi, H. and Moin, P., "Grid-point requirements for large eddy simulation: Chapman's
  estimates revisited", Phys. Fluids 24, 011702, 2012.
* Nicoud, F. and Ducros, F., Flow Turbul. Combust. 62, 183–200, 1999 (WALE).
