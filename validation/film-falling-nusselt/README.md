# Liquid film falling down an inclined plate: Nusselt's thickness and surface velocity (exact) (`film-falling-nusselt`)

## Purpose
The first check of any wall film model: a film fed at the top of an inclined plate runs down it
under gravity, held back by the wall's friction. Steady and smooth, its thickness and velocity
profile are Nusselt's (1916), the exact solution of the equations the film model solves. The
case checks the whole chain in FluidCraft: the film's finite-area mesh built from the wall's
faces, the feed at the edge the film wall shares with another boundary, the film leaving at the
open edge at the outlet, the steady run that settles the film, the film fields on the walls and
the run notes.

## Reference
Nusselt, W. (1916). Die Oberflächenkondensation des Wasserdampfes. Zeitschrift des Vereines
deutscher Ingenieure 60, 541–546 and 569–575. Exact solution of the lubrication equations for a
smooth laminar film on a plane inclined at θ, fed with q per width:

    h = (3 μ q / (ρ g sin θ))^(1/3),   Ū = q / h,   u_s = ρ g sin θ h² / (2μ) = 3/2 Ū

Kind of reference: exact. reference.csv holds the values for the quick run's set-up, computed
from these formulas.

## Set-up
* Geometry: a 2D room 1.2 m × 0.3 m, 0.1 m deep, on 12 × 6 cells: a feeder wall on the left
  (*Feeder*), an outlet on the right (*Drain*), the floor below (*Floor*, the film wall), the
  roof above.
* Inclination: gravity turned by 30° (9.81 sin 30° along the floor towards the drain).
* Liquid: water at 20 °C (998.2 kg/m³, 1.0 × 10⁻³ Pa·s), *Liquid film* ticked on the floor.
* Feed: *Liquid fed into the film here* on the feeder, 9.982 × 10⁻⁴ kg/s (q = 10⁻⁵ m²/s over the
  0.1 m depth).
* Flow: still air, steady laminar; the film settles at the end of the run.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (12 faces) | film thickness on every face | within 10⁻⁵ | 1.82988 × 10⁻⁴ m |
| quick | mean velocity, surface velocity | within 10⁻⁵ | 0.0546485 m/s, 0.0819728 m/s |
| quick | liquid leaving at the drain | within 10⁻⁵ of the feed | 9.982 × 10⁻⁴ kg/s |

## Tolerances
10⁻⁵ is the steady settling tolerance: the run steps the film until its liquid changes by less
than 10⁻⁶ of what passes through it per step. The discretisation is exact for a film of uniform
thickness.

## Known limitations
The film Reynolds number 4Γ/μ is 40 here: a real film would start to carry waves on its surface
from about 30 (Incropera et al. 2007, §10.7; the advisor's `bp.film.waves` says so). The model
gives the smooth film, which is what Nusselt's solution describes. The film does not act on the
air.

## How to run
`cargo xtask validate film-falling-nusselt` (quick tier, under a second), or
`cargo test -p fluidcraft-fv --test film falling_film_through_the_case_contract`.

## Sources (clean-room)
Nusselt (1916) as above; the lubrication film of Oron, Davis & Bankoff (1997), Rev. Mod. Phys.
69, 931–980; the finite-area method of Tuković & Jasak (2012), Computers & Fluids 55, 70–84.
No code of other CFD programs was used.
