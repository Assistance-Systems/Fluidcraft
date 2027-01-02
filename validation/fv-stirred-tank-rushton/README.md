# Baffled stirred tank with a Rushton turbine (`fv-stirred-tank-rushton`)

Full write-up: [VALIDATION.md, a stirred tank](../../VALIDATION.md#rotating-parts-a-stirred-tank-rushton-turbine).

## Purpose
The standard test of rotor models in mixing: a Rushton turbine (six flat blades on a disk)
turning in a baffled cylindrical tank throws a radial jet towards the wall, where the baffles
turn it into two ring vortices. Users of a stirred vessel want the power draw (the torque on
the turbine) and the flow pattern. This case checks the rotating zone (frozen rotor) round the
turbine, walls turning with it, the torque report, and the zone's surface between blade tips
and baffles in a flow where rotor and stator interact. In two longer runs the turbine really turns
past the baffles (a sliding mesh), and the stream it throws out is held to measured velocities too.
The mixing-plane variant, not run yet, is described under *Set-up*.

## Reference
**Power number.** K. Rutherford and others (1996) measured the torque in a tank of 294 mm with a
turbine a third of it across, for blades and disks of several thicknesses t. In turbulent flow
they found N_P = P / (ρ N³ D⁵) = 6.405 − 55.673 t/D between t/D = 0.0082 and 0.034, which explains
why published power numbers of "the" Rushton turbine lie anywhere from 4.5 to 6. The fit is quoted
in an open paper by Gimbun and others (2012), with 4.99 at Re = 29 000 for t/D = 0.0204,
interpolated between the measurements, where the fit gives 5.27.

**The stream from the blades.** B. Kysela and others (2014) measured the velocities beside such a
turbine by laser-Doppler anemometry: water in a tank of 300 mm, the turbine a third of it across and a
quarter of it above the floor, Re = 58 000 and 67 000. They fit the mean radial speed over the height,
as a share of the speed of the blade tips, with A₁ (1 − tanh²(A₂ (z* − A₃))), where z* is the height over
the disk in half blade heights. Its largest value A₁ is 0.91 at 1.1 times the radius of the tips and
falls to 0.45 at 2.2 times, and that is what the test compares with. They note that others measured
lower speeds: close to the tips the measurements listed in A. Rammohan's thesis have 0.69 to 0.87. The
same list gives the flow that the turbine pumps between the upper and the lower edges of its blades,
0.69 to 0.79 N D³ as a mean over the whole turn.

H. Wu and G. K. Patterson (1989) measured the turbulence in the stream as well, but their numbers are
not in an open source. The comparison of steady multiple-frame, impeller-boundary-condition and
sliding-grid models by Brucato and others (1998) shows what a frozen rotor can be expected to give.

## Set-up
`fv/tests/stirred_tank.rs`: Rutherford's tank, water at Re = N D²/ν = 29 000. Half of it is run,
three blades and two of the four baffles between rotational periodic sides, on hexahedra about
the axis whose lines follow the flat sides of blades and baffles, so that the blades' thickness
is in the grid. A rotating zone (frozen rotor) with its surface halfway between blade tips and
baffles holds the turbine; every baffle stands 15° from the nearest blade. The free surface is a
symmetry plane. k-ω SST.

**Sliding mesh.** The whole tank with the middle blades (t/D 0.0204), on hexahedra of the same kind in
two parts that meet on a cylinder halfway between blade tips and baffles, from the floor to the
surface. The inner part is the rotating zone, and a mesh interface joins the two. Rotor motion *Sliding
mesh*, physics transient, the automatic time step (1° of turn a step, 360 steps a revolution; ITTC 2014
asks for 0.5° to 2°) with five iterations in each. A frozen rotor on the same mesh comes first: a
steady run, then a quarter of a turn's time steps with the blades still standing, so that what the
turning does can be told from what the time steps do. From there the turbine turns five times. The
powers are means over whole revolutions, and the speed of the stream is the mean over a revolution and
round the axis. With a mesh of one's own the same is set up with `interface.add` and `run.resume` from
the frozen rotor's run. FluidCraft 0.14.0 and older refuse the steady run at a seam as coarse as these
have; the next version takes it.

**Mixing-plane variant (a sensitivity study).** The turbine's surroundings meshed apart as for
the sliding mesh, and the zone's cylinder between the blade tips and the baffles joined to the
tank by a mesh interface of kind *Mixing plane* (`interface.mixing_plane`; see
docs/models/mixing-plane.md): axial bands across the impeller stream (automatic, at least 10),
the turbine's side upstream. A closed tank has no inlet to find the upstream side from, so set
it on each plane, and make the zone's end discs above and below the blades mixing planes of
their own with the tank's side upstream (the flow is drawn in along the shaft). The tank then
sees the impeller stream averaged round the circumference, as the impeller-boundary-condition
approach imposes it from measurements (Brucato et al. 1998), and the turbine sees the baffles'
averaged back-pressure. Steady, frozen rotor. Compare the impeller stream's mean radial and
tangential velocity and k, and the power number, with the measurements and with the frozen
rotor. It fits a stirred tank less well than a pump stage: the flow crosses the zone's ends both
ways, so bands near the ends may turn back (the run warns; area averaging is steadier there),
and the trailing vortices are averaged away at the plane.

## Results
With the version after 0.14.0, k-ω SST:

| t/D | N_P, measured (the fit) | 84 000 to 92 000 cells | | 388 000 to 441 000 cells | |
|---|---|---|---|---|---|
| 0.0082 | 5.95 | 5.44 | −8 % | 5.67 | −5 % |
| 0.0204 | 5.27 | 5.01 | −5 % | 5.24 | −1 % |
| 0.0337 | 4.53 | 4.70 | +4 % | 4.85 | +7 % |

The thinner the blades, the more power the turbine takes in the runs too, but by 16 % and 17 % on
the two grids from the thickest to the thinnest where the fit has 31 %. The middle blades come out
at 5.01, next to the 4.99 that Gimbun and others interpolate between the measurements themselves. On
the coarser grid a blade is two cells thick, and four on the finer one. The flow does not come quite
to rest: tank and baffles take up the turbine's torque within 1 to 5 %, and in long runs the power
number swings by up to 2 % about its mean. The numbers here are means over 200 iterations in which
it stood still within half a per cent, after 650 to 1250 of them.

**The turbine turning past the baffles** (sliding mesh, t/D 0.0204). N_P is 5.27 by the fit and 4.99
between the measurements themselves:

| Cells, the whole tank | Frozen rotor, steady | | Frozen rotor, in time | Turning, the fifth revolution | |
|---|---|---|---|---|---|
| 51 128 | 4.45 | −16 % | 4.62 | 4.66 | −11 % |
| 146 900 | 4.97 | −6 % | 5.09 | 5.01 | −5 % |

The turning itself does little to the power: the turbine takes 0.9 % more on the coarser grid and
1.5 % less on the finer one than the same rotor standing still, both stepped in time. The steps in
time do more. A steady run of the frozen rotor takes 4 and 2 % less power than one in time, since it
smooths the pressure from cell to cell more ([known limits](../../docs/known-limits.md)). With the
turbine turning, the power is 11 % under the fit on 51 000 cells and 5 % under it on 147 000. From
the second turn on it stands still within 1.4 %. In the fifth, tank and baffles take up 0.4 % and
8.7 % more torque than the turbine gives. On the finer grid that share still grows from turn to turn
(5.13 in the first, 5.45 in the fifth), as it did with 0.14.0: the stream in the tank takes longer
to settle than the power. The turbine pumps 0.65 and 0.74 N D³ out between the edges of its blades,
where 0.69 to 0.79 have been measured.

The largest mean radial speed of the stream, over the speed of the tips, in the fifth revolution:

| Radius over that of the tips | 51 128 cells | 146 900 cells | | Measured by Kysela and others |
|---|---|---|---|---|
| 1.1 | 0.74 | 0.79 | −14 % | 0.91 |
| 1.2 | 0.74 | 0.80 | −11 % | 0.90 |
| 1.4 | 0.67 | 0.72 | −2 % | 0.74 |
| 1.8 | 0.56 | 0.61 | +10 % | 0.56 |
| 2.0 | 0.54 | 0.57 | +13 % | 0.50 |
| 2.2 | 0.50 | 0.53 | +18 % | 0.45 |

On the finer grid the stream leaves the blades 14 % slower than Kysela and others measured, but
within the 0.69 to 0.87 that others did, and it loses less speed on its way out, so that it is 18 %
too fast at 2.2 times the radius of the tips. That fits with the too weak turbulence that RANS
models have in this stream (below). The mixing plane is not run yet.

With the curvature correction, which the advisor suggests for all that turns, the thin blades' power
number is 5.35 (−10 %) for 5.44 without it.
[More on it](../../VALIDATION.md#rotating-parts-with-the-curvature-correction).

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* A frozen rotor gives the flow for one position of the blades against the baffles; the
  trailing vortices and the periodic part of the impeller stream need the sliding mesh. That
  needs a mesh with the turbine's surroundings meshed apart (FluidCraft's automated mesh is
  made in one piece; the tests make their own), and costs at least 5 × 360 time steps.
* The sliding mesh is run with the middle blades only, and its finer grid has 147 000 cells where
  half the tank with a frozen rotor has 388 000 to 441 000.
* The free surface is flat, so the vortex at the shaft is not resolved.
* The measured power is quoted as a fit; the points it was fitted to are not tabled in an open
  source.
* RANS models are known to underpredict the turbulent kinetic energy in the impeller stream; part
  of what a measurement counts as turbulence near the blades is the periodic passing of the
  trailing vortices, which a sliding mesh resolves and a frozen rotor does not.

## How to run
`cargo xtask validate fv-stirred-tank-rushton` (the tank on a coarse grid, about 40 seconds of
processor time, and the checks of the rotating frame and the sliding mesh on circular Couette
flow), `--tier standard` (three thicknesses on 84 000 to 92 000 cells, about 12 minutes on four
processors), `--tier full` (the same three on 390 000 cells, an hour and a half there, and the
two sliding meshes, 40 minutes and two hours; one alone goes with `cargo xtask validate
fv-stirred-tank-rushton:whole-tank-coarse-sliding`).

## Sources (clean-room)
* K. Rutherford, S. M. S. Mahmoudi, K. C. Lee and M. Yianneskis, "The influence of Rushton impeller
  blade and disk thickness on the mixing characteristics of stirred vessels", *Transactions of the
  Institution of Chemical Engineers* 74(A), 369–378, 1996.
* J. Gimbun, C. D. Rielly, Z. K. Nagy and J. J. Derksen, "Detached eddy simulation on the turbulent
  flow in a stirred tank", *AIChE Journal* 58, 3224–3241, 2012,
  <https://sites.ualberta.ca/~jos/pbl/jolius_cproof.pdf>.
* B. Kysela, J. Konfršt, I. Fořt, M. Kotek and Z. Chára, "Study of the turbulent flow structure around a
  standard Rushton impeller", *Chemical and Process Engineering* 35(1), 137–147, 2014,
  <https://www.czasopisma.pan.pl//Content/84939/PDF/10-paper-Kysela.pdf> (table 1).
* A. R. Rammohan, "Characterization of single and multiphase flows in stirred tank reactors",
  thesis, Washington University in St. Louis, table 2.2
  (<https://crelonweb.eec.wustl.edu/theses/RAMMOHAN,%20ARAVIND/Characterization%20of%20Single%20and%20Multiphase%20Flows%20in%20Stirred%20Tank%20Reactors%20by%20Aravind%20R.%20Rammohan/table2.2d-j.doc>).
* H. Wu and G. K. Patterson, "Laser-Doppler measurements of turbulent-flow parameters in a
  stirred mixer", *Chemical Engineering Science* 44(10), 2207–2221, 1989,
  doi:10.1016/0009-2509(89)85155-3.
* A. Brucato, M. Ciofalo, F. Grisafi and G. Micale, "Numerical prediction of flow fields in
  baffled stirred vessels: a comparison of alternative modelling approaches", *Chemical
  Engineering Science* 53(21), 3653–3684, 1998.
* J. Y. Luo, R. I. Issa and A. D. Gosman, "Prediction of impeller-induced flows in mixing vessels
  using multiple frames of reference", IChemE Symposium Series 136, 549–556, 1994.
* J. H. Rushton, E. W. Costich and H. J. Everett, "Power characteristics of mixing impellers",
  *Chemical Engineering Progress* 46, 1950 (parts 1 and 2).
* A. Bakker, R. D. LaRoche, M.-H. Wang and R. V. Calabrese, "Sliding mesh simulation of laminar
  flow in stirred reactors", *Chemical Engineering Research and Design* 75(A1), 42–44, 1997
  (revolutions a sliding mesh takes to become periodic from rest).
* ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, "Practical Guidelines for Ship
  Self-Propulsion CFD", 2014 (0.5° to 2° of rotor turn per time step).
* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992 (the mixing plane).
* docs/models/rotating-frames.md, docs/models/mixing-plane.md.
