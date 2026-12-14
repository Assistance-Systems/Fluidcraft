# Cylinder in a channel, Re = 100 (`lbm-cylinder-2d2`)

Full write-up: [VALIDATION.md, section 3](../../VALIDATION.md#3-flow-around-a-cylinder-re--100-dfg-benchmark-2d-2).

* **Purpose:** unsteady vortex shedding; time accuracy of the force history.
* **Reference:** DFG benchmark 2D-2, Schäfer & Turek (1996), FEATFLOW finest-level values.
* **Set-up:** as 2D-1 with U_max = 1.5 (Re = 100); 6 s settling, then 4 s recorded at every step.
  An extra run at half the lattice velocity separates the compressibility error.
* **Tolerances:** about 1.3× the measured errors. Periodicity guards: at least 5 periods in the
  window, peak lift drift under 1 %.
* **How to run:** `cargo xtask validate lbm-cylinder-2d2` (n20, about 1 min); `--tier full`
  adds the other runs (about 10 min).
