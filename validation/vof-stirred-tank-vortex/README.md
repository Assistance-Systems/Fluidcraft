# A tank without baffles, stirred by a Rushton turbine (`vof-stirred-tank-vortex`)

Full write-up: [VALIDATION.md, a tank without baffles](../../VALIDATION.md#rotating-parts-a-tank-without-baffles).

## Purpose
Without baffles nothing stops the water from going round with the turbine. It turns almost as one body near the
shaft and slower outside, the turbine takes a fifth of the power it takes in a baffled tank, and the surface sinks to a
deep vortex in the middle. How deep, and how much power, is settled by the turbulence between the fast water and the slow:
the water's angular momentum grows outwards there, which damps the eddies. A turbulence model that does not feel curved
streamlines passes on far too much. The case checks three things together: a rotating zone (frozen rotor) whose surface
lies in water that turns, the curvature correction of k-ω SST, and both in the free-surface solver.

## Reference
The tank of the University of Palermo: 190 mm across, water as deep, a Rushton turbine of 65 mm with six blades a third of
the depth over the floor, a shaft of 17 mm.

* **Power.** Scargiali and others (2013, *Ind. Eng. Chem. Res.*) measured the torque that the water passes on to the tank,
  which stood on a turntable without static friction. As long as the vortex does not reach the blades their fit is
  N_P = P/(ρ N³ D⁵) = 19.5 Re^−0.3, as quoted by Schembri and others (2025), who give 0.93 as measured at 400 rpm, where
  the fit has 0.90.
* **Vortex.** Scargiali and others (2013, *Chem. Eng. Trans.*) saw it reach the blades at about 550 rpm in water; Busciglio
  and others (2013) have that between 500 and 600 rpm. They also found that the vortex keeps its shape and deepens as the
  square of the speed. So a run below that speed says at which one its vortex would reach the blades: where the water at the
  shaft has sunk by 126.7 mm.

reference.csv has the numbers. A formula for the depth by Rieger, Ditl and Novák (1979) is often quoted, but the papers that
could be read do not say from which level it counts, and by it the vortex would reach these blades at 480 to 500 rpm.

## Set-up
`fv/tests/unbaffled_tank.rs`, on hexahedra of its own about the axis, whose lines follow the flat sides of the blades:

* **Under a lid**, by the solver for one fluid: a sixth of the tank, one blade, between rotational periodic sides, steady. The
  surface is a flat lid without friction, and the pressure on it says how high the water would stand.
* **With its surface free**, by the free-surface solver: the whole tank with 60 mm of air over the water, in time, started
  from the flow under the lid with the surface where the pressure on the lid puts it.
* A drum round the blades (42 mm in radius, 28 mm high) is the rotating zone, a frozen rotor. The shaft over it turns by
  itself. The zone is small on purpose: with the whole tank in the turbine's frame the slow water outside crosses the
  cells fast and loses its turning: on 7 000 cells the turbine then takes 2.5 instead of 1.4.
* k-ω SST with the curvature correction, solved down to the walls. Water of 10⁻⁶ m²/s, Re = N D²/ν = 28 167 at 400 rpm.
* Blades and disk are 2 mm thick. The measurements do not say how thick theirs are.

## Results
Under the flat lid, with the solver for one fluid of 0.14.0. N_P from the torque on the turbine with its shaft, and from the
torque on the tank, which is what was measured:

| Turns a minute | Cells | N_P, turbine | N_P, tank | measured | | Water at the shaft, at the wall, mm | Blades reached at, turns a minute |
|---|---|---|---|---|---|---|---|
| 200 | 61 572 | 1.352 | 1.152 | 1.110 | +4 % | −18, +2 | 529 |
| 300 | 61 572 | 1.224 | 1.038 | 0.983 | +6 % | −43, +5 | 514 |
| 400 | 61 572 | 1.154 | 0.973 | 0.902 | +8 % | −79, +9 | 506 |
| 500 | 61 572 | 1.105 | 0.931 | 0.843 | +10 % | −126, +14 | 501 |
| 400 | 26 392 | 1.185 | 0.961 | 0.902 | +7 % | −69, +8 | 541 |
| 400 | 189 243 | 1.235 | 1.006 | 0.902 | +11 % | −80, +9 | 505 |
| measured | | | | | | | about 550 |

* **Power.** The tank takes up 4 to 11 % more than the fit says, and the power number falls with the speed as it should, a little
  more slowly.
* **Vortex.** It would reach the blades at 501 to 541 turns a minute, where it was seen to at about 550. At a given speed that is a
  vortex up to a fifth too deep.
* **The two torques** are equal once the water is at rest in the turbine's frame, but here the turbine gives off 17 to 23 % more
  than the tank takes up. Part of that is an error that the solver for one fluid had up to 0.14.0: it left out the half of the
  turbulent stress that comes from the transposed velocity gradient, so water that turns with an uneven eddy viscosity felt a
  torque that is not there. A trial with that half in, on 26 392 cells, gives 1.14 on the turbine and 1.00 on the tank, 15 % apart instead of 23 %, and
  a vortex as deep as without it. A little of it is that the runs had not quite come to rest: over
  the last quarter of their 2000 to 3000 iterations, which the numbers are means of, the turbine's power number fell by 3 to
  8 %, while the tank's moved by less than 2 %.
* **Without the curvature correction** (26 392 cells) the turbine takes 2.17, 2.4 times the measured power, and the water at the
  shaft stands 34 mm under the still level instead of 69. The correction is needed for such a tank.
* **The EARSM and the Reynolds stress model** do not make up for it: tried on 21 000 cells they give 2.6 and 2.2 on the turbine. They
  do not take the turning of the zone's frame yet, and the case's check says so.

**With its surface free.** The whole tank with the cells of the 26 392 for each sixth, 187 920 with the air, started from the flow
under the lid of the same grid and run for half a second, three turns and a third. It starts as the lid left it: after 0.05 s the
tank takes up 0.96, and the water stands 69 mm under the still level at the shaft, as the pressure on the lid had said. Then the
power rises and the vortex flattens. At 0.45 s the turbine takes 1.12 and the tank 1.03, and the water stands 61 mm under the still
level. The means over the last 0.2 s are 1.10 and 1.02, which is 13 % over the measured power, 63 mm at the shaft and 8 mm over the still
level at the wall, and the blades would be reached at 566 turns a minute.

* **The power rises** because the free-surface solver has the half of the turbulent stress that the solver for one fluid left out (see
  above). Run on in time under the lid for as long, the solver for one fluid goes from 0.96 to 0.97 on the tank without that half and to
  1.02 with it, and the water stands 70 and 68 mm under the still level.
* **The vortex flattens** for the most part through an error of the free-surface solver. Between a cell full of water and an empty one it takes all of the way
  between their centres for air. The pressure in the water is then that of a surface half a cell off, and a steep surface
  sinks together. A vortex without friction on the same grid, v = 2 V a r/(a² + r²) with V = 0.65 m/s and
  a = 22 mm between walls that turn with it, should stand still, and goes from 60.1 to 57.5 mm in the same time. In a trial where water and
  air each count with their share of the way it stands at 59.7 mm, and the vortex of the whole tank at 66 mm after 0.45 s instead of 61,
  with the power on the tank at 1.02. That rule moves every run with a free surface, so it comes in a change of its own.

The swirl as a whole takes some fifteen seconds to change, so half a second does not show where it ends. Until then the depth from the
pressure on the lid is the one to go by.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* The blades' thickness is assumed.
* The turbine's torque comes out about a fifth too high (see the results). Judge the power of such a tank by the torque on its wall.
* With its surface free the vortex loses some depth to the solver itself, where the surface is steep: 5 mm of 69 in half a second (see the results).
* A steady flow in the turbine's frame has no waves on the surface and no vortex that wanders. When the vortex reaches the
  blades and air is drawn down, the frozen rotor no longer applies.

## How to run
`cargo xtask validate vof-stirred-tank-vortex` (the tank on 8 876 cells and the small tank with a free surface, half a
minute), `--tier standard` and `--tier full` for the finer grids, the other speeds and the free surface.

## Sources (clean-room)
* F. Scargiali, A. Busciglio, F. Grisafi, A. Tamburini, G. Micale and A. Brucato, "Power consumption in
  uncovered-unbaffled stirred tanks: influence of viscosity and flow regime", *Industrial & Engineering Chemistry
  Research* 52(42), 14998–15005, 2013, [doi:10.1021/ie402466w](https://iris.unipa.it/handle/10447/89964).
* L. Schembri, G. Caputo, M. Ciofalo, F. Grisafi, S. Lima and F. Scargiali, "CFD simulations of the transition between
  non-aerated and aerated conditions in uncovered unbaffled stirred tanks", *Chemical Engineering Science* 302, 120824,
  2025, <https://iris.unipa.it/retrieve/c7387aca-9e40-4c3b-91db-9214087171e0/Schembri_CES_2025.pdf>.
* F. Scargiali, A. Busciglio, F. Grisafi and A. Brucato, "Influence of viscosity on mass transfer performance of
  unbaffled stirred vessels", *Chemical Engineering Transactions* 32, 2013, <https://www.aidic.it/cet/13/32/248.pdf>.
* A. Busciglio, G. Caputo and F. Scargiali, "Free-surface shape in unbaffled stirred vessels: experimental study via
  digital image analysis", *Chemical Engineering Science* 104, 868–880, 2013, doi:10.1016/j.ces.2013.10.019.
* F. Rieger, P. Ditl and V. Novák, "Vortex depth in mixed unbaffled vessels", *Chemical Engineering Science* 34(3),
  397–403, 1979, its formula as quoted by T. Devi and B. Kumar, *Chemistry & Chemical Technology* 11(3), 301–307, 2017,
  <https://science.lpnu.ua/sites/default/files/journal-paper/2017/sep/6265/fulltext.pdf>.
* J. Y. Luo, R. I. Issa and A. D. Gosman, "Prediction of impeller-induced flows in mixing vessels using multiple frames
  of reference", IChemE Symposium Series 136, 549–556, 1994.
* docs/models/free-surface-rotation.md, docs/models/curvature-correction.md.
