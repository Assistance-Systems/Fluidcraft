# The ideal gas of the pressure-based solver through the case (`fv-gas-case-coupling`)

Full write-up: [VALIDATION.md, compressible flow in the pressure-based solver: the gas through the case solver](../../VALIDATION.md#compressible-pressure-based-the-gas-through-the-case-solver).

* **Purpose:** the gas reaches the solver the way a user's case does: the material's gas constant and heat-capacity ratio and the
  case's reference pressure and temperature set the density, the boundaries carry the speed and the temperature, the derived
  fields come out under their names, what the gas does not do yet is refused in plain words, and a restart file carries the
  state. It is the regression check for that wiring; the model's numbers are checked in `fv-gas-exact-flows`, `fv-gas-nozzle`,
  `fv-gas-low-mach-limit`, `fv-gas-flat-plate-laminar` and `fv-gas-flat-plate-sst`.
* **Reference:** none published. A uniform stream is a solution of the equations whose every number is a formula (the density of
  the ideal gas, the Mach number, the total temperature and total pressure of the isentropic relations, the mass flow); the
  restart is exact by construction.
* **Set-up:** `fv/tests/compressible_case.rs`. A duct of 1 m by 0.1 m with slip walls, an inlet at Mach 0.5 and 300 K, an outlet at a
  gauge pressure of 5 kPa, 20 × 4 cells, started on its own solution; the refusals are built on an 8 × 2 mesh; the restart runs a
  16 × 4 duct at Mach 0.4 for 40 iterations, writes the checkpoint, reads it into a new solver and goes on for ten.
* **Result:** the uniform stream stays uniform to rounding (speed, temperature, density, Mach number and the total conditions to
  about 1e-15, the pressure to 2e-11 Pa); the density is 1.2347 kg/m³ and the mass flow through the outlet 2.1434 kg/s, the exact
  values; seven refusals each name their cause (the way out is asserted for three of them); the restart gives the same density, absolute pressure, Mach number
  and temperature bit for bit after reading, and the density agrees to 3.5e-9 ten iterations later. See VALIDATION.md.
* **Tolerances:** tolerances.toml (the tests assert them).
* **Not covered:** the nozzle of the same test file, which goes through the case too, is the run `40x16-through-the-case` of
  `fv-gas-nozzle`.

`cargo xtask validate fv-gas-case-coupling` (under a minute).
