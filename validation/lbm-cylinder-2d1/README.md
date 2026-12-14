# Cylinder in a channel, Re = 20 (`lbm-cylinder-2d1`)

Full write-up: [VALIDATION.md, section 2](../../VALIDATION.md#2-flow-around-a-cylinder-re--20-dfg-benchmark-2d-1).

* **Purpose:** steady drag and lift on a curved wall; interpolated bounce-back with exact wall
  distances; force by momentum exchange.
* **Reference:** DFG benchmark 2D-1, Schäfer & Turek (1996); reference values from the FEATFLOW
  high-accuracy results, accepted band from the 1996 paper (numerical benchmark, code-to-code).
* **Set-up:** cylinder D = 0.1 at (0.2, 0.2) in a 2.2 × 0.41 channel, parabolic inflow
  U_max = 0.3, Re = 20; 10, 20 and 40 cells per D (refinement ratio 2); D2Q9-equivalent slab of
  D3Q19, TRT; one extra run with the D3Q27 cumulant collision.
* **Tolerances:** about 1.5× the measured errors, rounded; the finest grid must sit inside the
  published band for C_D.
* **Known limitations:** Δp is read at the fluid node next to the wall, not on it.
* **How to run:** `cargo xtask validate lbm-cylinder-2d1` (n10, 15 s); `--tier full` adds
  n20, cumulant and n40 (about 10 min on 4 cores).
