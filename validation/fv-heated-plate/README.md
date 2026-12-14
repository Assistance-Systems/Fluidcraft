# Turbulent heat transfer from an isothermal flat plate (`fv-heated-plate`)

Full write-up: [VALIDATION.md, heat](../../VALIDATION.md#heat-turbulent-flat-plate-kays--crawford).

* **Purpose:** turbulent heat transfer with the energy equation and k-ω SST, through a
  resolved sublayer and through the thermal wall function (Kader 1981).
* **Reference:** open textbook results. Kays & Crawford (1993), §13, St Pr^0.4 = 0.0287
  Re_x^−0.2 for the isothermal turbulent plate, and Reynolds' analogy St Pr^0.4 = C_f/2 with
  the run's own skin friction. Replaces the Vogel & Eaton heated step, whose data are not open.
* **Set-up:** the NASA TMR flat plate (Re 5·10⁶ per unit length), plate at T = 1, inflow at
  T = 0, air (Pr = 0.71). `fv/tests/heat_plate.rs`.
* **Result:** St within −0.5 to +5.7 % of Kays & Crawford at Re_x 2.5·10⁶ to 7.5·10⁶;
  wall functions within 0.7 % of the analogy.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate fv-heated-plate`.
