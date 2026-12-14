# Laminar flat plate at Mach 2 (`ns-flat-plate-mach2`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-laminar-flat-plate-at-mach-2).

* **Purpose:** friction and heat conduction of the density-based solver in a supersonic laminar
  boundary layer: skin friction, and the temperature an insulated wall settles at (friction
  heats the gas next to it), with Sutherland's law for the viscosity.
* **Reference:** the compressible similarity solution of the laminar boundary layer in
  Howarth–Dorodnitsyn variables (White, *Viscous Fluid Flow*, 3rd ed., ch. 7), solved by
  shooting in the test: c_f √Re_x = 0.6305 and T_w/T_e = 1.6761 at Mach 2, 300 K, Pr = 0.72.
  The same solver gives Blasius' 0.664 in the incompressible limit.
* **Set-up:** air at Mach 2 and 300 K, plate 1 m long at Re = 10⁵, 2D mesh 110 × 56 cells with
  the rows growing 1:40 from the plate (first cell 0.5 mm), top at 0.3 m, slip wall 0.1 m ahead
  of the plate, free stream at the inlet and the top, supersonic outflow, HLLC.
  `fv/tests/navier_stokes.rs`.
* **Result:** means over x = 0.2–0.8 m: c_f √Re_x = 0.6309 (+0.06 %), T_w/T_e = 1.6730
  (−0.19 %), after 11 986 iterations (residual down eight orders, 69 s on 4 cores).
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate ns-flat-plate-mach2 --tier full` (about 70 s with `--release`).
