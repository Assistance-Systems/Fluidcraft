# SSG/LRR-ω Reynolds stress model: secondary flow in a straight square duct (`fv-rsm-square-duct`)

Status: **not validated.** The model is experimental. A smoke test shows that it gives the
corner vortices in the right sense, mirror-symmetric about the corner bisectors, where a linear
eddy-viscosity model gives none; the comparison with the DNS is still to do.

## Purpose

The corner vortices of a straight square duct (Prandtl's secondary flow of the second kind;
Bradshaw 1987) come from the differences between the turbulent normal stresses across the flow.
The SSG/LRR-ω model (`fv/src/turbulence/rsm.rs`; Eisfeld, Rumsey & Togiti 2016) transports the
six stresses, so the differences come from their own equations. The case checks the sense,
place and size of the secondary flow and its effect on the streamwise velocity and the wall
shear stress, as [fv-earsm-square-duct](../fv-earsm-square-duct/README.md) does for the EARSM
and [fv-qcr-square-duct](../fv-qcr-square-duct/README.md) for QCR.

## Reference

* **DNS** (shared with fv-qcr-square-duct): S. Gavrilakis (1992), J. Fluid Mech. 244, 101–129;
  R. Huser & S. Biringen (1993), J. Fluid Mech. 257, 65–95; A. Pinelli, M. Uhlmann, A. Sekimoto
  & G. Kawahara (2010), J. Fluid Mech. 644, 107–122 (full titles in `reference.csv`).
* **Review:** P. Bradshaw (1987), "Turbulent secondary flows", Annu. Rev. Fluid Mech. 19,
  53–74.
* **Provenance:** nothing is in `reference.csv` yet; the Reynolds numbers, profiles and wall
  shear stress are to be typed in from the papers' figures and tables named there.

## Set-up (planned)

* A slab of the duct, 0.25 D long, its ends a periodic pair with a mass-flow drive (fully
  developed flow), no-slip walls on all four sides; the Reynolds number of one of the DNS.
* Grids: 32 and 64 cells across, graded to the walls with the first cell at y+ ≈ 1 (the model
  is made for a resolved sublayer).
* Physics: steady, SSG/LRR-ω with low y+.

## Results

None against the DNS yet. The quick tier's smoke test (`fv/tests/reynolds_stress_case.rs`,
`the_reynolds_stress_models_drive_the_corner_vortices_of_a_square_duct`): a bulk Reynolds number
of 10⁴ on a 2 × 16 × 16 slab, all y+ (the wall cells at y+ ≈ 20, in the buffer layer), 600
iterations. k-ω SST gives a largest secondary speed of 9e-17 U_b (round-off); the Reynolds
stress model 2.64e-2 U_b, and near the corner, at (0.16, 0.16) D on its bisector, the flow
points into the corner, (v, w) = (−0.0166, −0.0166) U_b, as in the DNS; v(y, z) = w(z, y) to
round-off.

## Tolerances

None yet (`tolerances.toml` says what the smoke test asserts and lists the planned checks).

## Known limitations

* The model is experimental (see `docs/models/reynolds-stress-models.md`).
* The smoke grid is far too coarse for the DNS comparison and puts the wall cells in the
  buffer layer, where the model's all-y+ treatment is only an approximation.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test reynolds_stress_case the_reynolds_stress_models_drive_the_corner_vortices_of_a_square_duct -- --nocapture`
(seconds; the quick tier of `cargo xtask validate fv-rsm-square-duct`; the same test runs the
EARSM).

## Sources (clean-room)

* B. Eisfeld, C. Rumsey & V. Togiti (2016), Verification and validation of a second-moment
  closure model, AIAA J. 54(5), 1524–1541.
* T. Cécora, R. Radespiel, B. Eisfeld & A. Probst (2015), Differential Reynolds-stress modeling
  for aeronautics, AIAA J. 53(3), 739–755.
* NASA Turbulence Modeling Resource, SSG/LRR-RSM-w2012 model page.
* The references above.
