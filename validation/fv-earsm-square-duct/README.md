# EARSM: secondary flow in a straight square duct (`fv-earsm-square-duct`)

Status: **not validated.** A smoke test shows that the EARSM gives the corner vortices in the
right sense, mirror-symmetric about the corner bisectors, where a linear eddy-viscosity model
gives none; the comparison with the DNS is still to do.

## Purpose

In a straight duct of square section the turbulence drives a weak secondary flow across the
section: eight vortices, two to each corner, that carry fluid from the core into the corners
along their bisectors and back out along the walls (Prandtl's secondary flow of the second
kind; Bradshaw 1987). It comes from the differences between the turbulent normal stresses
across the flow, which a linear eddy-viscosity model makes equal. The EARSM
(`fv/src/turbulence/earsm.rs`; Hellsten 2005 on Wallin & Johansson 2000) gives the normal
stresses their own anisotropy. The case checks the sense, place and size of the secondary flow
and its effect on the streamwise velocity and the wall shear stress, as
[fv-qcr-square-duct](../fv-qcr-square-duct/README.md) does for QCR.

## Reference

* **DNS** (shared with fv-qcr-square-duct): S. Gavrilakis (1992), "Numerical simulation of
  low-Reynolds-number turbulent flow through a straight square duct", J. Fluid Mech. 244,
  101–129; R. Huser & S. Biringen (1993), "Direct numerical simulation of turbulent flow in a
  square duct", J. Fluid Mech. 257, 65–95; A. Pinelli, M. Uhlmann, A. Sekimoto & G. Kawahara
  (2010), "Reynolds number dependence of mean flow structure in square duct turbulence", J.
  Fluid Mech. 644, 107–122.
* **Review:** P. Bradshaw (1987), "Turbulent secondary flows", Annu. Rev. Fluid Mech. 19,
  53–74.
* **Provenance:** nothing is in `reference.csv` yet; the Reynolds numbers, profiles and wall
  shear stress are to be typed in from the papers' figures and tables named there.

## Set-up (planned)

* A slab of the duct, 0.25 D long, its ends a periodic pair with a mass-flow drive (fully
  developed flow), no-slip walls on all four sides; the Reynolds number of one of the DNS.
* Grids: 32 and 64 cells across, graded to the walls with the first cell at y+ ≈ 1.
* Physics: steady, EARSM k-ω with low y+ (and all y+ for comparison).

## Results

None against the DNS yet. The quick tier's smoke test (`fv/tests/reynolds_stress_case.rs`,
`the_reynolds_stress_models_drive_the_corner_vortices_of_a_square_duct`): a bulk Reynolds number
of 10⁴ on a 2 × 16 × 16 slab, all y+, 600 iterations. k-ω SST gives a largest secondary speed of
9e-17 U_b (round-off); the EARSM 1.66e-2 U_b, and near the corner, at (0.16, 0.16) D on its
bisector, the flow points into the corner, (v, w) = (−0.0111, −0.0111) U_b, as in the DNS; the
flow along the walls runs away from the corner, and v(y, z) = w(z, y) to round-off.

## Tolerances

None yet (`tolerances.toml` says what the smoke test asserts and lists the planned checks).

## Known limitations

* The smoke grid is far too coarse for the DNS comparison (16 cells across, the first cell at
  y+ ≈ 20, in the buffer layer).
* The EARSM's extra stress is explicit; on the fine grids the steady runs may need more
  iterations than a linear model.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test reynolds_stress_case the_reynolds_stress_models_drive_the_corner_vortices_of_a_square_duct -- --nocapture`
(seconds; the quick tier of `cargo xtask validate fv-earsm-square-duct`; the same test runs the
Reynolds stress model).

## Sources (clean-room)

* A. Hellsten (2005), New advanced k-ω turbulence model for high-lift aerodynamics, AIAA J.
  43(9), 1857–1869.
* S. Wallin & A. V. Johansson (2000), An explicit algebraic Reynolds stress model for
  incompressible and compressible turbulent flows, J. Fluid Mech. 403, 89–132.
* The references above.
