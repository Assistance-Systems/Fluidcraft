# Sphere, Re = 100 (`lbm-sphere-re100`)

Full write-up: [VALIDATION.md, section 4](../../VALIDATION.md#4-sphere-re--100).

* **Purpose:** first fully 3D case; symmetry planes (quarter domain); STL import, ray-parity
  voxelisation and wall distances from triangles.
* **Reference:** Schiller–Naumann standard drag correlation, C_D = 1.0917 at Re = 100, accurate
  to a few percent (empirical correlation of experiments).
* **Set-up:** quarter domain, inlet 6 D upstream, half-width 4 D; 12, 16, 20 cells per D;
  analytic sphere and the same sphere as a 5120-triangle STL.
* **Tolerances:** finest grid inside the ±3 % band; STL and analytic within 0.3 % of each other;
  convergence at least order 0.8.
* **How to run:** `cargo xtask validate lbm-sphere-re100` (standard tier, about 20 min on
  4 cores); `--tier full` adds n20 (about 15 min more).
