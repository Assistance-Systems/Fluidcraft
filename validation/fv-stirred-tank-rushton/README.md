# Baffled stirred tank with a Rushton turbine (`fv-stirred-tank-rushton`)

## Purpose
The standard test of rotor models in mixing: a Rushton turbine (six flat blades on a disk)
turning in a baffled cylindrical tank throws a radial jet towards the wall, where the baffles
turn it into two ring vortices. Users of a stirred vessel want the power draw (the torque on
the turbine) and the flow pattern. This case checks the rotating zone (frozen rotor) around the
turbine, walls turning with it, the torque report, and the zone's placement between blade tips
and baffles in a flow where rotor and stator interact; and, in its sliding-mesh variant, the
sliding mesh, whose turbine turns past the baffles every time step, so the trailing vortices
behind the blades and the periodic part of the impeller stream are resolved.

## Reference
H. Wu and G. K. Patterson (1989): laser-Doppler measurements of mean velocities and turbulence
quantities in the impeller stream of a baffled tank stirred by a Rushton turbine (experiment).
The comparison of steady multiple-frame, impeller-boundary-condition and sliding-grid models in
baffled stirred vessels by Brucato et al. (1998) used comparable data and shows what a frozen
rotor can be expected to give. The power number of a standard Rushton turbine in turbulent
flow is about 5 (e.g. Rushton, Costich and Everett 1950). reference.csv has no values yet: they
are to be transcribed from the paper (with table or figure numbers) before the case is run.

## Set-up
To be set up from the paper: tank, turbine, baffles, clearance, liquid height and speed as in
Wu & Patterson (1989). A rotating zone (frozen rotor) about the shaft holds the turbine; its
surface is a cylinder whose radius lies between the blade tips and the baffles and whose ends
lie above and below the blades, so it cuts no blade. Blades, disk and the shaft inside the zone
turn with it; the shaft outside turns on its own at the same rate; tank, bottom and baffles are
at rest; the free surface is a slip wall. k-ω SST with wall functions; a steady run with a
torque report on the turbine, stopped when the torque has settled. Then repeat with the
turbine turned by 30° (half the blade pitch) to see how much the answer depends on where the
blades stand relative to the baffles.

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
None yet. The quick tier runs the rotating-frame check on circular Couette flow
(`fv-couette-rotating`) and the sliding mesh set up from a case on the same flow
(`fv-sliding-couette`, `fv/tests/sliding_case.rs`); the exchange of the mixing-plane variant is
checked by `fv-mixing-plane-annulus` (`fv/tests/mixing_plane.rs`).

## Tolerances
See tolerances.toml (targets, not yet asserted).

## Known limitations
A frozen rotor gives the flow for one position of the blades relative to the baffles; the
trailing vortices and the periodic part of the impeller stream need the sliding-mesh variant.
That needs a mesh made elsewhere with the turbine's surroundings meshed apart (FluidCraft's
automated mesh is made in one piece), and costs at least 5 × 360 time steps. The free surface
is a slip wall, so the vortex at the shaft is not resolved. RANS models are known to
underpredict the turbulent kinetic energy in the impeller stream; part of what a measurement
counts as turbulence near the blades is the periodic passing of the trailing vortices, which a
sliding mesh resolves and a frozen rotor does not.

## How to run
`cargo xtask validate fv-stirred-tank-rushton` (quick tier: the rotating-frame check and the
sliding-mesh check on circular Couette flow).

## Sources (clean-room)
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
