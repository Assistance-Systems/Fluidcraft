# SST-DDES of the backward-facing step (`fv-ddes-backstep`)

Status: **not validated; does not run yet.** The case needs the backstep mesh of
`fv-backstep` extruded over a periodic span. The periodic pairs themselves exist (the channel cases `fv-les-channel-retau395` and
`fv-des-channel-retau395` run with them, on the card too); what is missing is the extruded mesh with its spanwise pair and a three-dimensional run of a size that needs the card.
The quick tier runs a DES smoke test instead. Re-run 2026-12-17 (release build): the quick run passes in 0.8 s (once built). reference.csv holds the published reattachment length (6.26 +- 0.10 H, Driver and Seegmiller 1985, NASA TMR); the full run is not built, so nothing is compared with it.

## Purpose

Detached-eddy simulation is meant for exactly this kind of flow: an attached boundary layer
that the RANS model handles well, then separation at a sharp edge into a shear layer whose
large eddies are resolved. The case checks that delayed DES keeps the incoming boundary
layer in RANS (the shielding function stays near 0 there), that the shear layer switches to
LES and forms resolved eddies soon after the edge (the grey area, `bp.des.grey_area`), the
hybrid central/upwind convection, and the time statistics, against the experiment and against
the RANS results of `fv-backstep` on the same set-up. RANS models predict the reattachment
length from the shear layer's spreading rate; a DES resolves it.

## Reference

* **Experiment:** Driver, D. M. and Seegmiller, H. L., "Features of a Reattaching Turbulent
  Shear Layer in Divergent Channel Flow", AIAA Journal 23(2), 163–171, 1985,
  doi:10.2514/3.8890; straight roof. Reattachment x_r/H = 6.26 ± 0.10, C_f and C_p along the
  lower wall, mean velocity profiles; as set up by the NASA Turbulence Modeling Resource
  (case 2DBFS).
* **Provenance:** `reference.csv` holds the reattachment length, typed in from TMR's 2DBFS page
  (the same row as `fv-backstep`). The wall distributions and profiles are still to be typed in
  from TMR's files, as `fv-backstep` did.

## Set-up

* The 2D geometry and inflow of `fv-backstep` (Re_H = 36 000; inlet at x/H = −130 with symmetry
  ahead of the walls, outlet at x/H = 50, roof at y/H = 9), extruded over a span of 4 H,
  periodic.
* Grid: the coarse 2D grid of `fv-backstep` with the columns in the bubble and the shear
  layer made about as long as they are high (cells of about equal sides where the eddies
  are resolved; Spalart 2001), 32 cells across the span.
* Physics: transient, DES with delayed DES (default) on k-ω SST; IDDES and Spalart–Allmaras
  DDES for comparison; all-y⁺ wall treatment (the first cell at y⁺ ≈ 1 as in `fv-backstep`);
  hybrid central/upwind convection (automatic with DES); automatic time step (Courant 1 in
  the LES region).
* Statistics: automatic start after two flow-throughs; average over at least 10 passes of the
  flow through the region x/H = 0–20, and over the span in post-processing.

## Results

None yet.

## Tolerances

None yet (see `tolerances.toml` for the planned checks).

## Known limitations

* The extruded mesh with a periodic span is not built (the periodic pairs are available, the channel cases use them).
* The inflow carries no resolved turbulence: with DDES the incoming boundary layer is RANS, so
  this is the intended set-up, but the shear layer's first eddies form from its own
  instability (the grey area), which delays them on coarse grids.
* No spanwise averaging in post-processing yet.

## How to run

`cargo xtask validate fv-ddes-backstep` runs the quick tier: the smoke test
`des_variants_run_a_few_finite_steps` in `fv/tests/les_des.rs` (a few steps of SST-DES,
-DDES, -IDDES and SA-DDES, -IDDES on a tiny channel; seconds).

## Sources (clean-room)

* Driver & Seegmiller (1985) and the NASA TMR 2DBFS page, above.
* Gritskevich, M. S., Garbaruk, A. V., Schütze, J. and Menter, F. R., "Development of DDES and
  IDDES formulations for the k-ω shear stress transport model", Flow Turbul. Combust. 88,
  431–449, 2012.
* Spalart, P. R., Deck, S., Shur, M. L., Squires, K. D., Strelets, M. Kh. and Travin, A., "A new
  version of detached-eddy simulation, resistant to ambiguous grid densities", Theor. Comput.
  Fluid Dyn. 20, 181–195, 2006.
* Spalart, P. R., "Young-person's guide to detached-eddy simulation grids", NASA CR-2001-211032,
  2001; Spalart, P. R., "Detached-eddy simulation", Annu. Rev. Fluid Mech. 41, 181–202, 2009.
* Travin, A., Shur, M., Strelets, M. and Spalart, P. R., "Physical and numerical upgrades in the
  detached-eddy simulation of complex turbulent flows", in Advances in LES of Complex Flows,
  Kluwer, 239–254, 2002 (hybrid convection scheme).
