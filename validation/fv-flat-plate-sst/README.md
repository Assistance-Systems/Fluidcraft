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
* **Result (2026-12-19):** C_f at x = 0.97 against TMR's 0.0027174: +1.4 % on the plate from
  the inlet and −0.37 % on TMR's layout at y+ 1. On TMR's layout with a resolved wall: −1.05 %
  at y+ 2, −0.37 % at y+ 1, −0.05 % at y+ 0.25 and −0.04 % at y+ 0.05; 120 columns instead of 60
  give −0.41 %, 160 rows instead of 80 −0.25 %.
* **Wall treatments:** on TMR's layout with 30 rows (wall y+ about 40), all y+ gives +1.0 % and
  wall functions +1.5 %; at y+ 1 all y+ gives the low-y+ result (−0.4 %).
* **What changed the result:** before 2026-12-19 the result was −2.7 % (plate from the inlet)
  and −4.3 % (TMR layout) at y+ 1, −2.2 % at y+ 0.25 and −0.8 % at y+ 0.05, and −5.1 % at
  y+ 2: the sources of ω (production and destruction) were taken at the cell centre, but in the
  viscous sublayer, where ω ∝ 1/y², the mean over the second cell is about 1.5 times the
  centre value of the destruction, so the solution made up for it with an ω 20–30 % too high
  in the buffer layer and a ν_t too low. Both sources now carry the cell mean (VALIDATION.md,
  "The cell mean of the ω sources next to walls"; test `fv/tests/sst_near_wall.rs`). The
  two wall-treatment results on the coarse mesh moved up by 1.7 points with it (they were −0.7
  and −0.1 %).
* **Status validated:** the target was within 3 % on TMR's layout at y+ 1 with a resolved wall,
  with the dependence on the first cell's height closed (spread 1 point from y+ 2 to 0.05,
  before 3 points).

`cargo test --release -p fluidcraft-fv --test turbulence -- --nocapture` prints both resolved
results, `--test wall_treatment` the three wall-treatment runs.
`cargo xtask validate fv-flat-plate-sst`.
