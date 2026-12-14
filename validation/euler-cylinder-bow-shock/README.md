# Bow shock in front of a cylinder at Mach 3 (`euler-cylinder-bow-shock`)

Full write-up: [VALIDATION.md, compressible flow](../../VALIDATION.md#compressible-bow-shock-in-front-of-a-cylinder-at-mach-3).

* **Purpose:** a blunt body in supersonic flow: the density-based solver must stand a detached
  bow shock off the body, bring the air to rest at the stagnation point with the right total
  pressure and temperature, and stay free of the carbuncle.
* **References:** Billig's correlation for the stand-off of a cylinder, Δ/R = 0.386 exp(4.67/M²)
  (Billig 1967, a fit to measurements): 0.6485 at Mach 3. The Rayleigh pitot formula for the
  stagnation pressure, p₀/p∞ = 12.061, and the total temperature, 700 K (both exact).
* **Set-up:** front half of a cylinder of radius 1 m, polar mesh of 120 × 80 cells (240 × 160 for
  the grid study) out to r/R = 3 + 3.5 (1 − cos θ): 3 R in front and 6.5 R at the shoulders, with
  no corner on the stagnation line. Air at Mach 3, 1 bar and 250 K, slip wall, supersonic outflow
  at the shoulders, local time steps, Venkatakrishnan limiter, 12 000 iterations.
  `fv/tests/euler.rs`.
* **Result:** stand-off 0.6991 R with HLLE (+7.8 %; +7.5 % on the fine grid, so converged),
  stagnation pressure −0.42 % (HLLE) and −0.41 % (HLLC with the switch to HLLE at strong
  shocks; −0.04 % on the fine grid), stagnation temperature −0.2 %. At Mach 2 the stand-off is
  +6.9 % from Billig, at Mach 6 +1.4 %. An earlier mesh with a corner on the stagnation line
  (outer boundary 3 + 3.5 |sin θ|) put 5–6 % too much total pressure behind the shock and the
  stagnation pressure 1–5 % high; VALIDATION.md describes it. Status: partial.
* **Tolerances:** tolerances.toml (the test asserts them).

`cargo xtask validate euler-cylinder-bow-shock` (runs the ignored test, about 4 minutes).
