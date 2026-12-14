# Couette flow heated by friction (`ns-couette-heating`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-couette-flow-heated-by-friction).

* **Purpose:** the viscous and heat-conduction fluxes of the density-based solver, the no-slip
  wall that moves, and the wall's temperature condition, against an exact solution that has all
  of them: shear, conduction and the heat friction makes.
* **Reference:** air between a wall at rest and one sliding at U, both at T_w, constant μ and k:
  the velocity grows linearly across the gap, the temperature is the parabola
  T = T_w + Pr U²/(2 c_p) η(1 − η), the shear is μU/h on both walls and each wall takes away
  μU²/(2h), half the friction work (White, *Viscous Fluid Flow*, 3rd ed., ch. 3).
* **Set-up:** gap 20 μm, U = 300 m/s along z (out of the plane of the one-cell-wide 2D mesh, so
  nothing flows through the sides), 16 cells across, walls at 300 K, μ = 1.8e-5 Pa·s, Pr = 0.72.
  `fv/tests/navier_stokes.rs`.
* **Result:** shear and heat flux exact to the printed digits (270.0000 Pa, −40 500.0 W/m²),
  temperature within 0.39 % of the 8.06 K rise, velocity to 3·10⁻¹⁰ U.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate ns-couette-heating`.
