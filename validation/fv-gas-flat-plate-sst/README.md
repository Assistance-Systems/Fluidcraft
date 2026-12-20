# k-ω SST with the gas of the pressure-based solver: the turbulent flat plate at Mach 0.2 to 0.8 (`fv-gas-flat-plate-sst`)

Full write-up: [VALIDATION.md, compressible pressure-based k-ω SST flat plates](../../VALIDATION.md#compressible-pressure-based-k-ω-sst-turbulent-flat-plates-mach-02-to-08).

* **Purpose:** the turbulent boundary layer of the pressure-based solver's k-ω SST where the gas's density and viscosity
  change across the layer and with the Mach number: skin friction and recovery temperature of a fully turbulent
  adiabatic plate at Mach 0.2, 0.5 and 0.8. It also measures what it costs that this solver carries k and ω without
  the density in their equations (the density-based solver carries ρk and ρω).
* **Reference:** the NASA Turbulence Modeling Resource's flat plate 2DZP ([page](https://tmbwg.github.io/turbmodels/flatplate_val.html):
  Re = 5 million per unit length, M = 0.2): c_f at x = 0.970084 of the finest grid, 0.0027174 (FUN3D; 0.0027109 to
  0.0027212 for the other codes), and **van Driest II**, the compressible-flow correlation of the Resource's page
  ([page](https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html)), against the momentum-thickness Reynolds
  number from 5000 to 12 000 ([reference.csv](reference.csv)). There is no published compressible-code result for
  this plate at Mach 0.5 and 0.8, so those two are checked against the correlation and the model's offset from it at
  Mach 0.2, a few per cent whichever the Mach number.
* **Set-up:** the Resource's layout (1/3 of symmetry plane ahead of the plate, the plate 2 long, the top at 1), 16 + 60
  columns by 80 rows, the first cell at y⁺ about 1; air at 300 K and 101 325 Pa, lengths scaled so that the Reynolds number
  is 5 million per unit length at the Mach number of the run; the plate adiabatic, Sutherland's viscosity, Pr 0.71,
  Pr_t 0.9; inlet speed and temperature fixed, the top and the outlet at the free-stream pressure; the Resource's free-stream k and ω;
  SIMPLEC with a momentum relaxation of 0.9 and the pressure not relaxed, the pseudo-time term of the gas; 1000 to 2400
  iterations until c_f changes by less than 10⁻⁵ in 200. `fv/tests/compressible_pb_sst.rs`, one test a Mach number
  (`#[ignore]`d, about a minute each).
* **Result:**

| Mach number | c_f at x = 0.97 | against the Resource's | against van Driest II, mean (worst) from Re_θ 5000 to 12 000 | wall's temperature rise over the 0.89 recovery's | y⁺ of the first cell |
|---|---|---|---|---|---|
| 0.2 | 0.002691 | −0.96 % | −2.66 % (3.30 %) | 98.0 % | 0.94 to 1.03 |
| 0.5 | 0.002645 | (no reference) | −2.78 % (3.38 %) | 97.9 % | 0.89 to 0.98 |
| 0.8 | 0.002567 | (no reference) | −3.08 % (3.71 %) | 97.9 % | 0.81 to 0.89 |

  The model's offset from the correlation changes by 0.4 points from Mach 0.2 to 0.8: the fall of the friction with the
  Mach number follows van Driest II. That is the cost of the kinematic transport of k and ω, at most 0.4 % of c_f up to
  Mach 0.8 (the density across the layer falls by 11 % at Mach 0.8). The density-based solver's offset at Mach 2 is
  −2.4 % (`ns-sst-flat-plate-2dzph`): the offset is the model's.
* **Status: partial.** The Mach 0.2 plate meets the target (within 1.5 % of the Resource's value); at Mach 0.5 and 0.8
  the only references are the correlation and the model's own offset from it, so they are checks of the trend and not of the
  value. No separated or transitional flow is run; the wall is resolved (no wall functions with the gas yet).
* **Tolerances:** tolerances.toml (the tests assert them).

`cargo xtask validate fv-gas-flat-plate-sst --tier standard` (about 3 to 4 minutes).
