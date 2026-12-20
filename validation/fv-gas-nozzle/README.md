# Converging nozzle with the gas of the pressure-based solver (`fv-gas-nozzle`)

Full write-up: [VALIDATION.md, compressible flow in the pressure-based solver](../../VALIDATION.md#compressible-pressure-based-converging-nozzle-mach-03-to-08).

* **Purpose:** the first flow of the gas in which the density, the speed and the temperature all change a lot (the Mach number
  rises from 0.3 to 0.8), with a viscous wall: does the ideal-gas path of the pressure-based solver give the isentropic
  core flow of the area-Mach relation, and does it do so through the case solver as it does through the test's own set-up?
* **Reference:** the isentropic flow of an ideal gas in a duct of slowly changing area (Shapiro, *The Dynamics and
  Thermodynamics of Compressible Fluid Flow*, 1953, ch. 4): the Mach number follows A/A* = (1/M) [(2/(γ+1))(1 + (γ−1)M²/2)]^((γ+1)/(2(γ−1)));
  the temperature and the total pressure follow from it; the total pressure and temperature of the core are constant.
  The nozzle is 2-D with a no-slip wall, so the flow has a boundary layer (friction: the pressure drop of the whole
  nozzle is 3 % larger than the isentropic one) and a wall that slopes; the tolerances are what the exact solution of the
  quasi-1-D equations can be asked for in the row of cells next to the axis.
* **Set-up:** `fv/tests/compressible_pb.rs` (the solver's own set-up: ideal gas, constant viscosity) and
  `fv/tests/compressible_case.rs` (the same nozzle built from a case: the ideal-gas material's R and γ, the boundary
  conditions and the derived fields). Inlet Mach 0.3 at 300 K, outlet at the isentropic static pressure of the exit (Mach 0.8008),
  40 × 16 and 80 × 24 cells.
* **Result:** Mach number 1.75 % on 40 × 16 and 0.42 % on 80 × 24, temperature 1.49 and 0.53 K, total pressure 2.65 and 1.15 % of the
  drop; through the case 1.62 %, 1.48 K, 2.51 %. See VALIDATION.md.
* **Tolerances:** tolerances.toml (the tests assert them).
* **Known limits:** the momentum convection is first-order upwind (the second-order scheme limit-cycles in the thinnest wall cells of
  this stretched mesh, as the incompressible solver does at this speed ratio); the outlet cell is first order; steady only (the
  pseudo-time term of the pressure equation makes the run settle).

`cargo xtask validate fv-gas-nozzle`.
