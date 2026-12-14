# Discharge of a flat-bottomed silo through its orifice against Beverloo's correlation (1961) (`dem-hopper-discharge`)

## Purpose
How fast a silo or hopper empties is the classic question of granular flow, and the classic
check of a DEM: a dense flow of many contacts at once, which the contact law, friction and the
time step must all get right. Unlike a liquid, a granular solid drains at a rate that does not
depend on how high the silo is filled, and the rate follows Beverloo's correlation in the
orifice diameter. The case checks FluidCraft's DEM against it.

**Status: partial** (December 2026). A 3D silo of 55 125 spheres reproduces the form of
Beverloo's correlation: the fitted C = 0.591 and k = 1.83 lie inside the ranges the literature
gives (0.55 to 0.65 and 1 to 2). The rates themselves are 7 to 19 % below the central curve
(C = 0.58, k = 1.4), and only the largest of the four orifices meets the 10 % planned for them.
The reference is the correlation, not Beverloo's own measurements, which were not read.

## Reference
* Beverloo, W.A., Leniger, H.A. and van de Velde, J. (1961). The flow of granular solids through
  orifices. Chemical Engineering Science 15(3–4), 260–269. Experiment: the mass flow of granular
  solids (seeds and sand) out of flat-bottomed containers through circular orifices of several
  diameters, correlated as

  W = C ρ_b √g (D_o − k d)^(5/2)

  with W the mass flow rate, ρ_b the bulk density, D_o the orifice diameter, d the particle
  diameter, and C and k constants fitted to the measurements. Kind of reference: experiment and an
  empirical correlation.
* For a slot (a 2D silo, per unit length of the slot) the same dimensional reasoning gives
  W ∝ ρ_b √g (W_o − k d)^(3/2); the quick run is such a silo, but compares no rate.

Data: the correlation above. The paper needs a subscription and was not read, so C and k are
those of later work: C = 0.58 (Nedderman's value, as quoted by Madrid, M.A., Darias, J.R. and
Pugnaloni, L.A. (2017), arXiv:1611.05277), k = 1.4 (the typical value they quote), and the band
0.55 < C < 0.65, 1 < k < 2 (Mankoc, C., Janda, A., Arévalo, R., Pastor, J.M., Zuriguel, I.,
Garcimartín, A. and Maza, D. (2007), The flow rate of granular materials through an orifice,
arXiv:0707.4550).

**What to compare:** the mass flow rate against the orifice diameter, for orifices from about 5 to
20 particle diameters: C and k fitted to the DEM's rates, and the rates themselves, against the
correlation with the values above.

## The full run
`silo_discharge_follows_beverloo` (particles/tests/dem_silo.rs, release build, 788 s on a shared
desktop computer): the DEM engine on its own, dry.

* A flat-bottomed square silo, 0.40 × 0.40 m and 0.55 m high (40 d × 40 d × 55 d), filled with
  55 125 spheres of d = 10 mm ± 10 % (the spread stops them crystallising), ρ = 2500 kg/m³,
  E = 10 MPa, ν = 0.25, restitution 0.9, sliding friction 0.3, rolling friction 0.01 (walls the
  same). They start on a jittered lattice and settle for 0.7 s with the floor closed, to a bed
  31 d high with a solids fraction of 0.609 (bulk density 1522 kg/m³).
* The orifice is a patch of the floor, circles of 6, 8, 10 and 12 d on cells of d/2; its diameter
  is taken from its area. It opens all at once; the mass out is counted from 0.4 to 1.4 s.
* The silo is square and the correlation was fitted to cylinders; at 40 d across the walls are
  at least 14 d from the orifice's edge.

## The quick run: a 2D silo drains through its orifice
`a_silo_drains_through_its_orifice` (particles/tests/dem.rs): a 2D silo, one sphere deep, of
80 × 120 mm on 8 × 12 cells, with an orifice of 40 mm (8 sphere diameters) in the middle of its
floor. 120 spheres of 5 mm (2500 kg/m³), soft and rough (E = 10⁷ Pa, ν = 0.25, restitution 0.5,
sliding friction 0.5, rolling friction 0.05), are filled loosely into the silo and fall, pack and
drain under gravity for 0.4 s in steps of 0.01 s, dry. The spheres must leave through the
orifice only, more than 95 of them within 0.4 s (the rest stay in the dead zones on the floor
beside the orifice, as in any flat-bottomed silo), none may be lost or pass a wall, and spheres
must leave in every tenth of a second until the silo is nearly empty.

## Results

Quick run:

| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (2D, 120 spheres, orifice of 8 d) | spheres out through the orifice in 0.4 s | 105 of 120, through the orifice only, no jam | qualitative |

Full run (W in kg/s; the halves are 0.4–0.9 s and 0.9–1.4 s):

| Orifice D (from its area) | W | Halves | Beverloo (C = 0.58, k = 1.4) | Difference | Band |
|---|---|---|---|---|---|
| 5.97 d | 0.998 | 0.991, 1.005 | 1.235 | −19.2 % | 0.82 to 1.71 |
| 8.14 d | 2.811 | 2.762, 2.860 | 3.257 | −13.7 % | 2.45 to 4.22 |
| 10.03 d | 5.345 | 5.297, 5.392 | 6.048 | −11.6 % | 4.79 to 7.59 |
| 11.94 d | 9.257 | 9.354, 9.161 | 9.976 | −7.2 % | 8.17 to 12.27 |

The fit of W^(2/5) against D gives **C = 0.591, k = 1.83**. The discharge is steady (the halves
agree within 4 %), no sphere passed a wall, and the largest overlap was 0.07 to 0.09 radii while
draining (0.13 over the settling, impacts included).

The shortfall is largest at the smallest orifice, as a k above 1.4 gives. What causes it was not
tested: the correlation's k depends on the grains' friction and shape, and the soft spheres
overlap more than real glass.

## Tolerances
Quick run: qualitative checks (see tolerances.toml). Full run: each rate and the fitted C and k
inside the literature's band, 0.55 < C < 0.65 and 1 < k < 2 (asserted). The target set before the
run, each rate within 10 % of C = 0.58 and k = 1.4, is met by one orifice of four.

## Known limitations
In a case, walls cannot move or open, so an orifice is open from the start and a fill settled over
it loses spheres while it settles (a closing wall, or a boundary whose particle condition changes
at a time, would fix it). The full run drives the DEM engine directly and swaps the floor's walls
after settling. Spheres only: real grains' shape is stood in for by rolling friction. One run of
one filling and one softness: the sensitivity of the rate to E, the friction, the time step and the
random fill was not measured.

## How to run
`cargo xtask validate dem-hopper-discharge` (quick tier, under a second), or with
`--tier full` (minutes), or
`cargo test --release -p fluidcraft-particles --test dem_silo -- --ignored --nocapture`.

## Sources (clean-room)
Beverloo et al. (1961) as above; the DEM's contact law from Tsuji, Y., Tanaka, T. and Ishida, T.
(1992). Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal
pipe. Powder Technology 71(3), 239–250, and the rolling resistance from Ai, J., Chen, J.-F.,
Rotter, J.M. and Ooi, J.Y. (2011). Assessment of rolling resistance models in discrete element
simulations. Powder Technology 206(3), 269–282. No code of other DEM programs was used.
