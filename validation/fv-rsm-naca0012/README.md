# SSG/LRR-ω Reynolds stress model on the NACA 0012 (`fv-rsm-naca0012`)

Status: **not validated; a skeleton.** The case does not run yet: it needs TMR's airfoil grids
(or a rebuilt family) in the harness. The quick tier runs the model's smoke test from a case.

## Purpose

Lift and drag of an airfoil in attached flow and near stall with the SSG/LRR-ω Reynolds stress
model (`fv/src/turbulence/rsm.rs`; Eisfeld, Rumsey & Togiti 2016), against the same model in
three other codes. It is the model's second verification case after the flat plate: curved
walls, a pressure gradient and, at 15°, a boundary layer close to separation at the trailing
edge, where the stress anisotropy and its history matter.

## Reference

* NASA Turbulence Modeling Resource (TMR), "2D NACA 0012 Airfoil Validation – SSG/LRR-RSM-w2012
  Model Results": CFL3D, FUN3D and TAU on the 897 × 257 grid at M = 0.15 (code-to-code). The
  table, copied into `reference.csv`:

  | Code | CL (10°) | CL (15°) | CD (0°) | CD (10°) | CD (15°) |
  |---|---|---|---|---|---|
  | CFL3D | 1.0769 | 1.5031 | 0.00811 | 0.01251 | 0.02197 |
  | FUN3D | 1.0835 | 1.5092 | 0.00811 | 0.01267 | 0.02252 |
  | TAU | 1.0861 | 1.5140 | 0.00813 | 0.01253 | 0.02211 |

  CL at 0° is 0 by symmetry.
* B. Eisfeld, C. Rumsey & V. Togiti (2016), Verification and validation of a second-moment
  closure model, AIAA J. 54(5), 1524–1541.
* The experiments TMR compares with (to be typed in from their figures): C. L. Ladson (1988),
  Effects of independent variation of Mach and Reynolds numbers on the low-speed aerodynamic
  characteristics of the NACA 0012 airfoil section, NASA TM 4074; N. Gregory & C. L. O'Reilly
  (1970), Low-speed aerodynamic characteristics of NACA 0012 aerofoil section, including the
  effects of upper-surface roughness simulating hoar frost, ARC R&M 3726.

## Set-up (planned)

* TMR's 2D NACA 0012 (the sharp trailing edge of TMR's definition), chord 1, Re = 6 million
  per chord, M = 0.15 run incompressible, α = 0°, 10°, 15°.
* Grids: TMR's structured C-grid family, the 897 × 257 grid of the reference table and the
  next coarser one; first cell at y+ below 1; one cell thick in the spanwise direction with
  empty sides (2D).
* Physics: steady, SSG/LRR-ω with low y+; the far field a free stream at 500 chords as TMR's.

## Results

None yet.

## Tolerances

None yet (`tolerances.toml` lists the planned checks: inside the three codes' band widened by
2 % for CL and 5 % for CD).

## Known limitations

* No airfoil grid family in the harness; FluidCraft's automated mesh would need a first prism
  layer at y+ below 1 and about 100 000 cells around the airfoil to come close.
* The model is experimental (see `docs/models/reynolds-stress-models.md`); its steady runs
  converge more slowly than k-ω SST's.

## How to run

Only the smoke test so far:
`cargo test --profile fast -p fluidcraft-fv --test reynolds_stress_case the_reynolds_stress_models_run_from_a_case -- --nocapture`
(seconds; the quick tier of `cargo xtask validate fv-rsm-naca0012`).

## Sources (clean-room)

* NASA Turbulence Modeling Resource: the SSG/LRR-RSM-w2012 model page and the 2D NACA 0012
  validation case (grids, conditions and the results above).
* B. Eisfeld, C. Rumsey & V. Togiti (2016), AIAA J. 54(5), 1524–1541.
