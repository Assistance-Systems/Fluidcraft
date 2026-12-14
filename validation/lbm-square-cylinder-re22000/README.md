# Square cylinder, Re = 22 000 (`lbm-square-cylinder-re22000`)

Full write-up: [VALIDATION.md, section 6](../../VALIDATION.md#6-turbulent-flow-square-cylinder-at-re--22-000-not-validated-yet).

* **Status: not validated.** On 10 cells per side C_D is −11 % and St +20 %. The next step is
  20–40 cells per side on a GPU.
* **Reference:** Lyn et al. (1995) experiment; LES workshop band (Rodi et al. 1997).
* **How to run:** `cargo xtask validate lbm-square-cylinder-re22000` (about 40 min on 4 cores).
