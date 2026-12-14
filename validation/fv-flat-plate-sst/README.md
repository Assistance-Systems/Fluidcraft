# k-ω SST on the zero-pressure-gradient flat plate (`fv-flat-plate-sst`)

Full write-up: [VALIDATION.md, k-ω SST flat plate](../../VALIDATION.md#k-ω-sst-zero-pressure-gradient-flat-plate).

* **Reference:** NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat
  plate, SST, incompressible codes: C_f = 0.0027174 at x = 0.97 from FUN3D on the finest grid
  (545 × 385 points), SC/Tetra 0.0027212 and GHOST 0.0027109 on the same grid. Values typed
  in from TMR's file `FlatPlate/validation/cf_incomp_results_sstv.dat` (code-to-code, cited in
  [references.md](../references.md)). TMR runs at M = 0.2; the compressible CFL3D results are
  about 1 % lower, so the incompressible set is the like-for-like reference.
* **Set-up:** Re = 5 million per unit length (U = 1, ν = 2e-7), TMR's free-stream k and ω
  (ν_t/ν = 0.009), SST-2003 in low-Reynolds form. Two layouts at y+ ≈ 1 near x = 1: the plate
  from the inlet (60 × 80 cells) and TMR's, with a symmetry plane for −1/3 < x < 0 ahead of the
  plate (16 + 60 columns, 80 rows), where the boundary layer must turn turbulent on its own.
* **Result:** −2.7 % (plate from the inlet) and −4.3 % (TMR layout) at y+ 1; −2.2 % at y+ 0.25
  and −0.8 % at y+ 0.05 on TMR's layout.
* **Wall treatments:** on TMR's layout with 30 rows (wall y+ about 40), all y+ gives −0.7 % and
  wall functions −0.1 %; at y+ 1 all y+ gives the low-y+ result (−4.3 %).
* **Why the status is partial:** on TMR's layout C_f with a resolved wall still depends on the
  first cell's height (−5.1 % at y+ 2), because ω is 10–20 % high in the buffer layer. All y+
  does not change this (its weight is close to zero at y+ 1); the target for "validated" is
  within 3 % at y+ 1.

`cargo test --release -p fluidcraft-fv --test turbulence -- --nocapture` prints both resolved
results, `--test wall_treatment` the three wall-treatment runs.
`cargo xtask validate fv-flat-plate-sst`.
