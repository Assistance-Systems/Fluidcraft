# LES of the circular cylinder wake, Re = 3900 (`fv-les-cylinder-re3900`)

Status: **not validated; does not run yet.** The case needs a spanwise-periodic mesh around
the cylinder (periodic boundaries are not on this branch) and a few hours of a workstation
per grid. The quick tier runs an LES smoke test instead. Re-run 2026-12-17 (release build): the quick run passes in 0.5 s (once built). reference.csv holds no published numbers yet and the cylinder's set-up is not built, so nothing is compared with the measurements and simulations the case names.

## Purpose

The cylinder at Re = 3900 is the classic test of LES for bluff-body wakes: the boundary layer
separates laminar, the separated shear layers turn turbulent a short way behind the cylinder,
and the length of the mean recirculation bubble, the shape of the mean velocity just behind it
and the shedding frequency all depend on where that transition happens. That makes the case
sensitive to the subgrid model's eddy viscosity in laminar and transitional flow (where WALE
is designed to vanish), to numerical dissipation (plain central differencing has none of its own: the model's eddy viscosity is all the dissipation there is) and to the
length of the time statistics.

## Reference

* **Experiment and LES:** Parnaudeau, P., Carlier, J., Heitz, D. and Lamballais, E.,
  "Experimental and numerical studies of the flow over a circular cylinder at Reynolds number
  3900", Phys. Fluids 20, 085101, 2008: PIV and hot-wire measurements of the near wake with long
  averaging, and LES on a high-order code.
* **Earlier PIV:** Lourenco, L. M. and Shih, C., "Characteristics of the plane turbulent near
  wake of a circular cylinder: a particle image velocimetry study", 1993 (unpublished; the data
  are reproduced by Beaudan and Moin 1994 and by Kravchenko and Moin 2000). Their mean velocity
  at x/D = 1.06 has a V shape, Parnaudeau et al.'s a U shape, with a longer bubble; the
  difference is attributed to the experiments' conditions and averaging (see Parnaudeau et al.).
* **Compiled values:** Kravchenko, A. G. and Moin, P., "Numerical studies of flow over a
  circular cylinder at Re_D = 3900", Phys. Fluids 12(2), 403–417, 2000 (experimental drag,
  base pressure, Strouhal number and recirculation length with their sources).
* **Provenance:** nothing is in `reference.csv` yet; values are to be digitised from the
  figures and tables named there.

## Set-up

* Cylinder of diameter D in a domain from 10 D ahead of its axis to 20 D behind, 10 D to
  either side; span π D, periodic. Uniform inflow U, pressure outlet, slip (or free-stream)
  sides. Re = U D / ν = 3900.
* Grids: an O-grid around the cylinder blended into the wake, 128 (coarse) and 256 (medium)
  cells around the cylinder, 32 and 48 across the span, the first cell at y⁺ ≤ 1 (the
  advisor checks it, `bp.les.wall_resolution`), cells in the near wake with sides of about
  equal length.
* Physics: transient, LES (WALE; dynamic Smagorinsky for comparison), plain central
  differencing (the LES default since 2026-12-18), automatic time step (Courant 0.5 in the smallest cells).
* Statistics: automatic start after two flow-throughs; average over at least 50 shedding
  periods (about 240 D/U), spanwise averaging in post-processing.

## Results

None yet.

## Tolerances

None yet (see `tolerances.toml` for the planned checks).

## Known limitations

* Periodic boundaries are not available on this branch; slip walls on the span's sides would
  constrain the wake's three-dimensional structures and are no substitute.
* There is no spanwise averaging or spectrum (Strouhal number) post-processing for fields
  yet; the Strouhal number can come from a lift-coefficient report.
* A whole run takes hours on a workstation (CPU solver).

## How to run

`cargo xtask validate fv-les-cylinder-re3900` runs the quick tier: the smoke test
`les_subgrid_models_run_a_few_finite_steps` in `fv/tests/les_des.rs` (seconds).

## Sources (clean-room)

* Parnaudeau et al. (2008), Lourenco & Shih (1993) and Kravchenko & Moin (2000), above.
* Beaudan, P. and Moin, P., "Numerical experiments on the flow past a circular cylinder at
  sub-critical Reynolds number", Report TF-62, Thermosciences Division, Stanford University,
  1994.
* Nicoud, F. and Ducros, F., Flow Turbul. Combust. 62, 183–200, 1999 (WALE).
