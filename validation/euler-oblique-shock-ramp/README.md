# Oblique shock on a compression ramp (`euler-oblique-shock-ramp`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-oblique-shock-on-a-ramp).

* **Purpose:** a steady supersonic flow turned by a wall: the solver must place an attached
  oblique shock at the corner and give the exact pressure behind it, and march to a steady
  state with local time steps.
* **Reference:** the exact oblique-shock relations (θ-β-M): Mach 2 turned 10° gives a weak
  shock at β = 39.31° and p₂/p₁ = 1.7066 (Anderson, *Modern Compressible Flow*), computed by
  `fluidcraft_case::gas::oblique_shock`.
* **Set-up:** 2D channel 1.5 × 1 m, ramp from x = 0.5 m, 90 × 60 cells, Mach 2 air at 1 bar
  and 300 K. `fv/tests/euler.rs`.
* **Result:** wall pressure behind the shock +0.01 % (HLLC) and +0.02 % (HLLE) from exact; the
  residual falls four orders in about 500 iterations.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate euler-oblique-shock-ramp`.
