# Sod shock tube as a transient case (`euler-sod-transient-case`)

Full write-up: [VALIDATION.md, transient Sod through the case solver](../../VALIDATION.md#compressible-transient-sod-shock-tube-through-the-case-solver).

* **Purpose:** the transient density-based solver, as a run of a case (the way Studio, the command line and the MCP
  server drive it) rather than a direct call of the explicit scheme: the run's time step, the solver's own sub-cycling
  of Runge–Kutta steps to reach it, the fields, and a restart file.
* **Reference:** the exact solution of the Riemann problem (Toro 2009, ch. 4; test 1 of Table 4.3), computed by
  `fluidcraft_case::gas::riemann`, in the units of air: left 1 bar and 300 K, right an eighth of the density and a
  tenth of the pressure.
* **Set-up:** the wind-tunnel template with transient inviscid physics, a tube of 200 × 1 cells, a user step 1/40 of
  the run, more than twice the stable one, HLLC with the limiter's default. Half-way a restart file is written, read
  into a fresh solver, and that solver runs the other half. `fv/tests/euler.rs`.
* **Result:** 198 Runge–Kutta steps for 40 steps of the run; L1 error of the density 0.0052 of the left density
  (0.0034 for the direct run of the steady-state test, at Courant 0.5: the first ten steps of a transient run are first
  order); the plateau pressure +0.016 % off the exact star pressure; mass kept to 4·10⁻¹⁵. The restarted run ends with
  the same step count, time and conservative variables as the uninterrupted one, bit for bit. The test found that the
  restart file stored the user's step count where the solver counts Runge–Kutta steps, so a restarted run replayed its
  first-order start: fixed together with this case.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate euler-sod-transient-case` (a second).
