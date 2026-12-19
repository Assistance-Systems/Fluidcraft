# k-ω SST decay against the exact solution (`ns-sst-decay-exact`)

Full write-up: [VALIDATION.md, compressible k-ω SST decay](../../VALIDATION.md#compressible-k-ω-sst-decay-of-k-and-ω-against-the-exact-solution).

* **Purpose:** the source terms of the k-ω SST model in the density-based solver and the transport of ρk
  and ρω by the flow, against a closed-form answer. This is the check the model has before any boundary layer.
* **Reference:** far from walls the blending function F1 is 0 and, without shear, the two equations are
  dk/dt = −β* ω k and dω/dt = −β₂ ω² along the gas's path (β* = 0.09, β₂ = 0.0828), with the exact solution
  ω = ω₀ / (1 + β₂ ω₀ t) and k = k₀ (1 + β₂ ω₀ t)^(−β*/β₂): decay in time in a closed box, and decay along a
  uniform stream with t = x / U.
* **Set-up:** three tests in `fv/tests/compressible_sst.rs`. A closed box of gas at rest (2 × 2 × 2 cells, slip
  walls) to β₂ ω₀ t = 2.5, at Courant 0.8 and 0.4. A uniform stream at Mach 0.3 through a 2 m channel of 20 and
  40 cells (k₀ = 1, ω₀ = 2400, four flow-through times). The same stream through the case solver: the wind-tunnel
  template with k-ω SST, a free-stream inlet whose k and ω the case works out from the intensity (1 %) and a
  viscosity ratio of 40 (k₀ = 1.627, ω₀ = 2560), 40 cells, steady.
* **Result:** box, 394 steps: k +1.2·10⁻³, ω +9.5·10⁻⁴ off the exact value; 787 steps (half the step): +6.0·10⁻⁴ and
  +4.7·10⁻⁴, so first order in time. Stream: worst error along the channel 6.3 % (k) and 5.9 % (ω) on 20 cells,
  4.0 % and 3.7 % on 40 (first-order upwind, the error falls with the cell size). The case channel: 4.2 % and 3.9 %.
* **Tolerances:** tolerances.toml (the tests assert them).

`cargo xtask validate ns-sst-decay-exact` (a few seconds).
