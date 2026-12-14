# Heat flux at the stagnation point of a cylinder at Mach 3.5 (`ns-stagnation-heat-cylinder`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-heat-flux-at-the-stagnation-point-of-a-cylinder-at-mach-35).

* **Purpose:** the heat flux into a blunt body where the gas comes to rest, which is why
  Rudolph's nose glows in the Santa example: the laminar boundary layer, the wall temperature
  condition and the flux's dissipation across a thin thermal layer.
* **Reference:** the laminar boundary layer at a two-dimensional stagnation point with
  properties that change with temperature, the similarity solution in Levy–Lees variables
  (White, *Viscous Fluid Flow*, 3rd ed., ch. 7), solved by shooting in the test (Hiemenz's
  f″(0) = 1.2326 at constant properties, checked too). q = c_p T₀ s √(ρ_e μ_e a) with
  s = 0.4708, the edge from the run's own wall pressure. Newton's velocity gradient gives
  75.7 kW/m² at the pitot pressure, for orientation.
* **Set-up:** air at Mach 3.5, 263.15 K and 1 kPa (total temperature 907.9 K) onto the front
  half of a cylinder of radius 0.055 m held at 300 K, Sutherland's law, Pr = 0.72. Polar mesh
  of 96 × 74 cells, rows growing 10 % from 10 μm at the wall, smooth across the stagnation
  line; HLLC, local time steps, until the residual falls six orders. `fv/tests/navier_stokes.rs`.
* **Result:** 74.5 kW/m² against 74.7 from the similarity solution (−0.3 %), −0.5 % on a finer
  mesh (96 × 144, 5 μm); HLLE +14 %. A mesh with a corner in its rows at the stagnation line
  put HLLC's heat flux 17 % higher through a false jet down the line. A body ten times as large
  (R = 0.55 m) does not settle: on this mesh a jet grows on the line, and with cells as deep as
  wide at the shock the heat flux wanders ±3 % around a mean within 1 % of the theory. Status:
  partial (verified for the nose).
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate ns-stagnation-heat-cylinder` (runs the ignored test, about 6 minutes).
