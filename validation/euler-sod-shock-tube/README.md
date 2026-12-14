# Sod shock tube (`euler-sod-shock-tube`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-sod-shock-tube).

* **Purpose:** the density-based compressible solver resolves the three waves of a shock tube:
  a rarefaction, a contact surface and a shock. It checks the flux schemes (HLLC, HLLE,
  Rusanov), the limiters and the Runge–Kutta time stepping against an exact answer.
* **Reference:** the exact solution of the Riemann problem (Toro 2009, ch. 4; test 1 of
  Table 4.3), computed by `fluidcraft_case::gas::riemann`, whose unit tests check Toro's table.
* **Set-up:** a tube from x = 0 to 1, membrane at 0.5, left (ρ, u, p) = (1, 0, 1), right
  (0.125, 0, 0.1), γ = 1.4, one row of 200 or 400 cells, Courant number 0.5, to t = 0.2.
  `fv/tests/euler.rs`.
* **Result:** L1 density error 0.0034 (HLLC), 0.0035 (HLLE), 0.0043 (Rusanov) on 200 cells,
  0.0018 on 400; the star-region pressure within 0.01 % of the exact value. First order gives
  0.0141.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate euler-sod-shock-tube`.
