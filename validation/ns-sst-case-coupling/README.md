# k-ω SST through the case (`ns-sst-case-coupling`)

Full write-up: [VALIDATION.md, compressible k-ω SST on the solver contract](../../VALIDATION.md#compressible-k-ω-sst-a-case-on-the-solver-contract).

* **Purpose:** the turbulence model reaches the solver the way a user's case does: the physics' turbulence choice
  builds the model, the boundaries carry its inlet values, the fields and the wall y⁺ come out under their names, and
  a restart file carries the model's state. It is the regression check for that wiring; the model's numbers are
  checked in `ns-sst-decay-exact` and `ns-sst-flat-plate-2dzph`.
* **Reference:** none published. The friction of a turbulent boundary layer is several times the laminar friction on
  the same mesh, the restart is exact by construction.
* **Set-up:** the wind-tunnel template at Mach 2, 300 K and 1 kPa over a plate held at 350 K on a coarse mesh
  (40 × 24 cells, the first cell about nine wall units high), laminar and k-ω SST, 500 iterations each.
  `fv/tests/compressible_sst.rs`.
* **Result:** drag of the plate 0.0834 N laminar and 0.3148 N with k-ω SST (ratio 3.78); wall y⁺ 8.65 to 10.12; the
  restart equals the original bit for bit after another step.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate ns-sst-case-coupling` (a few seconds).
