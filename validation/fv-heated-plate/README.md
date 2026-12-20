# Turbulent heat transfer from an isothermal flat plate (`fv-heated-plate`)

Full write-up: [VALIDATION.md, heat](../../VALIDATION.md#heat-turbulent-flat-plate-kays--crawford).

* **Purpose:** turbulent heat transfer with the energy equation and k-ω SST, through a
  resolved sublayer and through the thermal wall function (Kader 1981).
* **Reference:** open textbook results. Kays & Crawford (1993), §13, St Pr^0.4 = 0.0287
  Re_x^−0.2 for the isothermal turbulent plate, and Reynolds' analogy St Pr^0.4 = C_f/2 with
  the run's own skin friction. Replaces the Vogel & Eaton heated step, whose data are not open.
* **Set-up:** the NASA TMR flat plate (Re 5·10⁶ per unit length), plate at T = 1, inflow at
  T = 0, air (Pr = 0.71). `fv/tests/heat_plate.rs`.
* **Result:** St +3.4, +6.9 and +9.5 % of Kays & Crawford at Re_x 2.5·10⁶, 4.85·10⁶ and 7.5·10⁶
  with the sublayer resolved (+0.7, +3.2 and +5.5 % with wall functions); +4.1 to +4.5 % above Reynolds'
  analogy with the resolved sublayer and −0.7 % below it with wall functions. Before SST took the cell mean of
  its ω sources next to walls (2026-12-19) the same runs read −0.5, +3.1 and +5.7 % (resolved) and −0.9, +1.5
  and +3.8 % (wall functions): the skin friction was 4 % low then, which brought the Stanton number close to
  the correlation. The friction is TMR's now (−0.4 % at x = 0.97), 2.9 % above the 1/5-power-law friction the
  correlation rests on at x = 0.97 and 5.2 % above it at x = 1.5, so the Stanton number is further from the
  correlation (which is itself good to a few per cent, and stated up to Re_x 5·10⁶) and as far from the analogy
  as before.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate fv-heated-plate`.
