# Baffled stirred tank with a Rushton turbine (`fv-stirred-tank-rushton`)

Full write-up: [VALIDATION.md, a stirred tank](../../VALIDATION.md#rotating-parts-a-stirred-tank-rushton-turbine).

## Purpose
The standard test of rotor models in mixing: a Rushton turbine (six flat blades on a disk)
turning in a baffled cylindrical tank throws a radial jet towards the wall, where the baffles
turn it into two ring vortices. Users of a stirred vessel want the power draw (the torque on
the turbine) and the flow pattern. This case checks the rotating zone (frozen rotor) round the
turbine, walls turning with it, the torque report, and the zone's surface between blade tips
and baffles in a flow where rotor and stator interact. Its sliding-mesh and mixing-plane
variants, not run yet, are described under *Set-up*.

## Reference
**Power number.** K. Rutherford and others (1996) measured the torque in a tank of 294 mm with a
turbine a third of it across, for blades and disks of several thicknesses t. In turbulent flow
they found N_P = P / (ρ N³ D⁵) = 6.405 − 55.673 t/D between t/D = 0.0082 and 0.034, which explains
why published power numbers of "the" Rushton turbine lie anywhere from 4.5 to 6. The fit is quoted
in an open paper by Gimbun and others (2012), with 4.99 at Re = 29 000 for t/D = 0.0204,
interpolated between the measurements, where the fit gives 5.27.

**Velocities** (not compared yet). H. Wu and G. K. Patterson (1989): laser-Doppler measurements of
mean velocities and turbulence in the impeller stream. The comparison of steady multiple-frame,
impeller-boundary-condition and sliding-grid models by Brucato and others (1998) shows what a
frozen rotor can be expected to give.

## Set-up
`fv/tests/stirred_tank.rs`: Rutherford's tank, water at Re = N D²/ν = 29 000. Half of it is run,
three blades and two of the four baffles between rotational periodic sides, on hexahedra about
the axis whose lines follow the flat sides of blades and baffles, so that the blades' thickness
is in the grid. A rotating zone (frozen rotor) with its surface halfway between blade tips and
baffles holds the turbine; every baffle stands 15° from the nearest blade. The free surface is a
symmetry plane. k-ω SST.

**Sliding-mesh variant.** The same tank on an imported mesh with the turbine's surroundings
meshed apart: the zone's cylinder (between blade tips and baffles, its ends above and below the
blades) is a seam in the mesh, the rotor's side and the tank's side as separate surfaces joined
by a mesh interface (`interface.add`). Rotor motion *Sliding mesh*, physics transient, the
automatic time step (1° of turbine turn per step, 360 steps per revolution; ITTC 2014 asks for
0.5° to 2°). Start from the converged frozen-rotor run (`run.resume` with that run), run at
least 5 revolutions until the torque repeats from one revolution to the next within a few per
cent, then average the velocities, k and the torque over whole revolutions (time statistics on,
their start after the periodic state is reached) and compare the averages with the measured
profiles and the power number.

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
FluidCraft 0.13.0, k-ω SST:

| t/D | N_P, measured (the fit) | 84 000 to 92 000 cells | | 390 000 cells | |
|---|---|---|---|---|---|
| 0.0082 | 5.95 | 5.08 | −15 % | 5.55 | −7 % |
| 0.0204 | 5.27 | 5.00 | −5 % | not yet | |
| 0.0337 | 4.53 | 4.67 | +3 % | not yet | |

The thinner the blades, the more power the turbine takes in the runs too, but by 9 % from the
thickest to the thinnest where the fit has 31 %. The middle blades come out at 5.00, next to the
4.99 that Gimbun and others interpolate between the measurements themselves. On the coarser grid a
blade is two cells thick, and four on the finer one. The runs on 390 000 cells are still to come.
The flow does not come quite to rest: tank and baffles take up the turbine's torque within 3 to 6 %,
and in runs of 900 iterations the power number swings by up to 2 % about its mean. The velocities in
the turbine's stream, the sliding mesh and the mixing plane are not compared yet.

With the curvature correction, which the advisor suggests for all that turns, the thin blades' power
number is 5.18 (−13 %) for 5.03 without it, both as means from iteration 450 to 900.
[More on it](../../VALIDATION.md#rotating-parts-with-the-curvature-correction).

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* A frozen rotor gives the flow for one position of the blades against the baffles; the
  trailing vortices and the periodic part of the impeller stream need the sliding-mesh variant.
  That needs a mesh made elsewhere with the turbine's surroundings meshed apart (FluidCraft's
  automated mesh is made in one piece), and costs at least 5 × 360 time steps.
* The free surface is flat, so the vortex at the shaft is not resolved.
* The measured power is quoted as a fit; the points it was fitted to are not tabled in an open
  source.
* RANS models are known to underpredict the turbulent kinetic energy in the impeller stream; part
  of what a measurement counts as turbulence near the blades is the periodic passing of the
  trailing vortices, which a sliding mesh resolves and a frozen rotor does not.

## How to run
`cargo xtask validate fv-stirred-tank-rushton` (the tank on a coarse grid, about 40 seconds of
processor time, and the checks of the rotating frame and the sliding mesh on circular Couette
flow), `--tier standard` (three thicknesses on 84 000 to 92 000 cells, about 25 minutes of
processor time), `--tier full` (the same three on 390 000 cells, hours).

## Sources (clean-room)
* K. Rutherford, S. M. S. Mahmoudi, K. C. Lee and M. Yianneskis, "The influence of Rushton impeller
  blade and disk thickness on the mixing characteristics of stirred vessels", *Transactions of the
  Institution of Chemical Engineers* 74(A), 369–378, 1996.
* J. Gimbun, C. D. Rielly, Z. K. Nagy and J. J. Derksen, "Detached eddy simulation on the turbulent
  flow in a stirred tank", *AIChE Journal* 58, 3224–3241, 2012,
  <https://sites.ualberta.ca/~jos/pbl/jolius_cproof.pdf>.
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
