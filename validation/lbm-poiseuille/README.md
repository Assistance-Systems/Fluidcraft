# Plane Poiseuille flow (`lbm-poiseuille`)

Full write-up with the result tables: [VALIDATION.md, section 1](../../VALIDATION.md#1-plane-poiseuille-flow-exact-solution).

* **Purpose:** checks wall placement (half-way bounce-back and interpolated bounce-back for walls
  at arbitrary positions), the viscosity and the pressure gradient.
* **Reference:** exact solution u(y) = 4U y(h − y)/h², dp/dx = −8μU/h² (verification, not experiment).
* **Set-up:** channel 10 and 20 cells wide, lower wall 0.25, 0.5 or 0.8 cells above a node,
  velocity inlet, pressure outlet, ν = 0.1 (lattice), u_max = 0.02.
* **Tolerances:** half-way walls must be exact to round-off (1e-5). Off-lattice walls are
  second order: limits sit about 20 % above the measured errors, and the h = 20 limit is a
  quarter of the h = 10 limit, so a loss of second-order accuracy fails the case.
* **How to run:** `cargo xtask validate lbm-poiseuille` (about 15 s).
