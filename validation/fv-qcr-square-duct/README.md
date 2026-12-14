# QCR: secondary flow in a straight square duct (`fv-qcr-square-duct`)

Status: **not validated.** A smoke test shows that a linear eddy-viscosity model gives no
secondary flow and QCR2000 gives the corner vortices in the right sense; the comparison with the
DNS is still to do.

## Purpose

In a straight duct of square section the turbulence drives a weak secondary flow across the
section: eight vortices, two to each corner, that carry fluid from the core into the corners
along their bisectors and back out along the walls (Prandtl's secondary flow of the second
kind). It is only a few percent of the bulk velocity (Bradshaw 1987), but it bulges the
streamwise velocity into the corners and evens out the wall shear stress along each wall. It
comes from the differences between the turbulent normal stresses across the flow, which a
linear (Boussinesq) eddy-viscosity model makes equal, so Spalart–Allmaras and k-ω SST give
none. The quadratic constitutive relation (QCR; Spalart 2000), `fv/src/turbulence/qcr.rs`,
makes them differ. The case checks the sense, place and size of the secondary flow and its
effect on the wall shear stress.

## Reference

* **DNS:** S. Gavrilakis (1992), "Numerical simulation of low-Reynolds-number turbulent flow
  through a straight square duct", J. Fluid Mech. 244, 101–129; R. Huser & S. Biringen (1993),
  "Direct numerical simulation of turbulent flow in a square duct", J. Fluid Mech. 257, 65–95;
  A. Pinelli, M. Uhlmann, A. Sekimoto & G. Kawahara (2010), "Reynolds number dependence of mean
  flow structure in square duct turbulence", J. Fluid Mech. 644, 107–122 (several Reynolds
  numbers).
* **Review:** P. Bradshaw (1987), "Turbulent secondary flows", Annu. Rev. Fluid Mech. 19,
  53–74.
* **Provenance:** nothing is in `reference.csv` yet; the Reynolds numbers, profiles and wall
  shear stress are to be typed in from the papers' figures and tables named there.

## Set-up (planned)

* A slab of the duct, 0.25 D long, its ends a periodic pair with a mass-flow drive (fully
  developed flow), no-slip walls on all four sides; the Reynolds number of one of the DNS.
* Grids: 32 and 64 cells across, graded to the walls with the first cell at y+ ≈ 1.
* Physics: steady; Spalart–Allmaras and k-ω SST, each without QCR and with QCR2000 (QCR2013
  and QCR2013-V give QCR2000's velocity field in flow of constant density).

## Results

None against the DNS yet. The quick tier's smoke test (`fv/tests/turbulence_zoo_case.rs`,
`qcr_drives_the_corner_vortices_of_a_square_duct`): k-ω SST at a bulk Reynolds number of 10⁴ on
a 2 × 16 × 16 slab. Without QCR the largest secondary speed is 9e-17 U_b, round-off; with
QCR2000 it is 2.7e-2 U_b, and near the corner, at (0.16, 0.16) D on its bisector, the flow
points into the corner, (v, w) = (−0.0076, −0.0076) U_b, as in the DNS.

## Tolerances

None yet (`tolerances.toml` says what the smoke test asserts and lists the planned checks).

## Known limitations

* The smoke grid is far too coarse for the DNS comparison (16 cells across, the first cell at
  y+ ≈ 20, in the buffer layer).
* QCR is explicit; on the fine grids the steady runs may need more iterations than without it.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo_case qcr_drives_the_corner_vortices_of_a_square_duct -- --nocapture`
(seconds; the quick tier of `cargo xtask validate fv-qcr-square-duct`).

## Sources (clean-room)

* P. R. Spalart (2000), Strategies for turbulence modelling and simulations, Int. J. Heat Fluid
  Flow 21(3), 252–263 (QCR2000).
* M. Mani, D. A. Babcock, C. M. Winkler & P. R. Spalart (2013), AIAA Paper 2013-0860 (QCR2013);
  C. L. Rumsey, H. C. Lee & T. H. Pulliam (2020), AIAA Paper 2020-1304 (QCR2013-V).
* NASA Langley Turbulence Modeling Resource, the Spalart–Allmaras page (SA-QCR2000, SA-QCR2013,
  SA-QCR2013-V: equations and constants).
* The references above.
