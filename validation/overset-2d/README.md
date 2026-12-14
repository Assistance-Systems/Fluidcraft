# VAL-07b-A: overset meshes in 2D (lagged interpolation)

Checks the overset assembly (hole cutting, interpolated cells, donor search, quadratic
interpolation) and its coupling to the SIMPLEC solver, where interpolated and cut-out cells
are held fixed during each linear solve and refreshed after each outer iteration.

* **Poisson with a manufactured solution** on a unit-square background with a rotated square
  patch on top: second-order convergence over the solved cells of both meshes.
* **Plane Poiseuille flow** through a channel with a rotated overset patch in the middle: the
  patch must not spoil the parabola (error within 1.3× of the single-mesh error).
* **DFG 2D-1** (Schäfer & Turek 1996), cylinder at Re = 20: a uniform Cartesian channel with an
  O-grid around the cylinder. C_D, C_L and the front–back pressure difference against the
  benchmark ranges.

Run: `cargo test --release -p fluidcraft-overset -- --nocapture` and
`cargo run --release -p fluidcraft-overset --example dfg_overset -- 0.005 160`.
Results and discussion: VALIDATION.md, section "Overset meshes".

Part 2 proper (whole-domain motion vs overset on a moving body, ≤ 3 % peak force, α mass)
needs the transient solver and motion and follows in step B.
