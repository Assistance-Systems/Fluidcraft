# Capillary rise between two wetted plates against Jurin's law (`vof-capillary-rise`)

Status: **not validated** — a skeleton with an exact reference. The quick tier runs the smoke
test of a meniscus in a wetted slot built from a case; the plates in a reservoir have not been
run yet.

## Purpose
Water climbs between two wetted plates until the weight of the raised column balances the pull
of the walls: the classic test of wall adhesion (the contact angle) together with surface
tension and gravity. A contact angle that does not act, or acts too weakly, gives too low a
column; one that draws a film of water up the walls ahead of the meniscus gives too much water
in the gap and a column that never settles. The case tests the contact angle of the
free-surface solver's surface tension (docs/models/surface-tension.md), set per wall boundary
in the case, with σ from the materials.

## Reference
Exact for the 2D set-up: the weight of the water raised in the gap balances the vertical pull
of the two wetted walls, Δρ g h̄ d = 2σ cos θ per unit length of the plates, so the mean rise
(the raised volume over the gap) is Jurin's law

    h̄ = 2σ cos θ / (Δρ g d)

(J. Jurin, Phil. Trans. R. Soc. 30 (1718) 739–747; P.-G. de Gennes, F. Brochard-Wyart, D.
Quéré, *Capillarity and Wetting Phenomena*, Springer, 2004, ch. 1). The balance holds whatever
the meniscus' shape, as long as the plates are wetted at θ along the contact lines and the
reservoir's level is measured far from the plates. For gaps well below the capillary length
(2.7 mm for water) the meniscus is close to an arc of radius d/(2 cos θ). reference.csv lists
h̄ for water under air (σ = 0.0728 N/m, Δρ = 996.975 kg/m³, g = 9.81 m/s²): 12.89 mm for a
1 mm gap at 30°, 6.45 mm for a 2 mm gap at 30°, 14.89 mm for a 1 mm gap at 0°.

## Set-up
* Geometry (2D): two parallel vertical plates 0.2 mm thick, a gap d apart (1 mm and 2 mm),
  from 5 mm below the reservoir's level up to the top of the domain; the reservoir 20 mm wide
  and 10 mm deep with 30 mm of air above its level (twice the highest rise); walls all round
  except the open top.
* Fluids: water (998.2 kg/m³, 1.002·10⁻³ Pa·s) under air (1.225 kg/m³, 1.789·10⁻⁵ Pa·s),
  σ = 0.0728 N/m (automatic for water against air), gravity 9.81 m/s² down.
* Contact angles: 0° and 30° on the plates (both faces), 90° (the default) on the tank's walls.
* Start: calm water at the reservoir's level, also in the gap; run until the column is at rest
  (in the wider gap it may overshoot and swing about its height first).
* Grids: 10, 20 and 40 cells across the gap, uniform in and around the gap.
* In Studio: the plates and the tank as parts of the region's mesh, a free-surface physics of
  Water and Air with surface tension on, calm water at the reservoir's level; each plate's wall
  boundary gets its *Contact angle*.
* Measured: the volume of water in the gap above the reservoir's level far from the plates,
  over d; the meniscus' depth at the centre of the gap.

## Results
Quick tier (the smoke test, a slot 2 mm wide closed at the bottom, walls at 30°, 20 × 40 cells
of 0.1 mm, 4 ms): the meniscus climbs the walls, 2.58 mm at the wall column against 1.80 mm at
the centre, with no film along the walls and the volume kept to 10⁻⁹; the curvature at the
centre within the band around the arc's −866 1/m. The plates in a reservoir have not been run.

## Tolerances
No checks yet (target in tolerances.toml: the mean rise within 5 % of Jurin's height on 20
cells across the gap). The smoke test's own bounds are listed in tolerances.toml.

## Known limitations
On a no-slip wall the contact line moves only through the slip of about one cell the
discretisation gives it (Renardy, Renardy & Li 2001), so how fast the column rises depends on
the mesh; the height it settles at does not. One static contact angle: no hysteresis, so a
column that overshoots falls back to the same height.

## How to run
`cargo xtask validate vof-capillary-rise` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_surface_tension a_meniscus_climbs_a_wetted_wall_in_a_case`
(a few seconds with `--profile fast` or `--release`).

## Sources (clean-room)
* J. Jurin, *An account of some experiments shown before the Royal Society; with an enquiry into
  the cause of the ascent and suspension of water in capillary tubes*, Phil. Trans. R. Soc. 30
  (1718) 739–747.
* P.-G. de Gennes, F. Brochard-Wyart, D. Quéré, *Capillarity and Wetting Phenomena*, Springer,
  2004.
* J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface tension*,
  J. Comput. Phys. 100 (1992) 335–354 (wall adhesion).
* M. Renardy, Y. Renardy, J. Li, *Numerical simulation of moving contact line problems using a
  volume-of-fluid method*, J. Comput. Phys. 171 (2001) 243–263.
