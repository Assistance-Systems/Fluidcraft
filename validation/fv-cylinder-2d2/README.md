# Cylinder in a channel, Re = 100, finite volume (`fv-cylinder-2d2`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

* **Purpose:** unsteady vortex shedding with the transient finite-volume solver (BDF2 in time,
  SIMPLEC outer iterations in every step until the residuals drop below 10⁻⁵); the same
  benchmark the lattice Boltzmann solver runs in `lbm-cylinder-2d2`.
* **Reference:** DFG benchmark 2D-2, Schäfer & Turek (1996), FEATFLOW finest-level values.
* **Set-up:** as `fv-cylinder-2d1` with U_max = 1.5 (Re = 100), on the same checked-in coarse
  mesh (input h = D/10, 60 cylinder faces, 2 808 cells); Δt = 0.01 (about 33 steps a shedding period,
  Courant number up to about 5), from rest to t = 8 s; peaks and the period (from the upward
  zero crossings of the lift) over the last third.
* **Result (2027-01-01):** max C_D 3.2210 (+0.03 %, inside the band), Strouhal number 0.2945
  (−2.4 %, just below the band), max C_L 0.9658 (−2.0 %, below the band; it was −3.5 % before the
  pressure pushed through the faces of each cell). On the
  finer mesh of the example (input h = D/20, Δt = 0.005) the peak drag and the Strouhal number lie inside
  the band and the peak lift 1.2 % below it (VALIDATION.md).
* **Tolerances:** 1 % on the peak drag, 5 % on the peak lift, 3 % on the Strouhal number, and at
  least five periods in the window, asserted by the test (`tolerances.toml`).
* **Known limitations:** the coarse mesh and time step keep the peak lift a few percent low; the
  suite reruns the coarse mesh only (the finer meshes need Gmsh, `scripts/dfg_mesh.py`).
* **How to run:** `cargo xtask validate fv-cylinder-2d2` (standard tier, about 4 minutes).
