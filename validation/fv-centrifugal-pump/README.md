# Centrifugal pump with a vaned diffuser (`fv-centrifugal-pump`)

## Purpose
Turbomachinery is where rotating frames are used most: the impeller is solved in a frozen-rotor
zone and the diffuser or volute around it at rest. This case checks a rotating zone around a
centrifugal impeller with the walls that turn with it, a wall at rest inside the zone (the
shroud over unshrouded blades, a surface of revolution), the torque report (shaft power), and
how far a steady frozen rotor gets where the impeller and the diffuser vanes interact; and, in
its sliding-mesh variant, the sliding mesh, whose impeller turns past the diffuser vanes every
time step, so the diffuser-induced unsteadiness the experiment measured is resolved; and, in
its mixing-plane variant, the steady mixing plane between impeller and diffuser, which gives
the impeller's flow without the dependence on where its blades stand relative to the vanes.

## Reference
The ERCOFTAC centrifugal pump test case: an unshrouded centrifugal impeller with backswept
blades ahead of a vaned diffuser, measured by Ubaldi, Zunino, Barigozzi and Cattanei (1996)
with phase-locked hot-wire probes at the impeller outlet for many relative positions of the
diffuser vanes, separating the impeller's own steady relative flow from the unsteadiness the
diffuser induces (experiment). reference.csv has no values yet: geometry, operating point and
measured profiles are to be transcribed from the test case description and the paper (with
figure numbers) before the case is run.

## Set-up
To be set up from the test case description. A rotating zone (frozen rotor) about the shaft
holds the impeller; its outer surface is a cylinder in the vaneless gap between the blade tips
and the diffuser vanes, so it cuts neither. Blades and hub turn with the zone; the stationary
shroud wall over the blade tips stays at rest inside the zone (right, as a surface of
revolution about the axis); the diffuser is at rest. Mass-flow inlet at the design point,
pressure outlet, k-ω SST on low-y+ meshes. Steady runs at several impeller positions relative
to the diffuser vanes (a fraction of the vane pitch apart).

**Sliding-mesh variant.** The same pump on an imported mesh with the impeller's surroundings
meshed apart: the zone's cylinder in the vaneless gap, closed at hub and shroud, is a seam in
the mesh, the impeller's side and the diffuser's side as separate surfaces joined by a mesh
interface (`interface.add`). The shroud wall over the blade tips stays at rest on the zone's
cells (it slides along itself, as a surface of revolution about the axis must), and so does the
inlet if it lies on them (a disc or annulus about the axis). Rotor motion *Sliding mesh*,
physics transient, the automatic time step (1° of impeller turn per step; ITTC 2014 asks for
0.5° to 2°). Start from the converged frozen-rotor run (`run.resume` with that run) and run at
least 5 revolutions, until the torque repeats from one revolution to the next within a few per
cent. The outflow at each relative position of impeller and diffuser vanes then comes from the
time steps at which the impeller stands there, for comparison with the phase-locked
measurements; head and shaft power are averaged over whole revolutions.

**Mixing-plane variant.** The impeller and the diffuser meshed apart as for the sliding mesh,
the seam a cylinder about the axis in the vaneless gap, about midway between the blade tips and
the vane leading edges, joined by a mesh interface of kind *Mixing plane*
(`interface.mixing_plane`; see docs/models/mixing-plane.md): axial bands across the passage
width (automatic, at least 10), mass averaging, the impeller's side upstream (found from the
inlet). The impeller in a frozen-rotor zone, steady. The impeller and the diffuser may then be
meshed as one blade passage each (sectors of different pitch closed by rotational periodic
pairs). The impeller's outflow upstream of the plane is the flow relative to the impeller
without the diffuser's influence through time: compare it with the impeller's steady relative
flow that Ubaldi et al. (1996) separated from the diffuser-induced unsteadiness, and the head
and shaft power with the frozen-rotor runs at several impeller positions. After the run the
advisor checks the plane's mass imbalance (below 0.5 %) and its place in the gap (between 25 %
and 75 %).

## Results
None yet. The quick tier runs the rotating-frame check on circular Couette flow
(`fv-couette-rotating`), the sliding mesh set up from a case on the same flow
(`fv-sliding-couette`, `fv/tests/sliding_case.rs`) and a stage with a mixing plane on an
annular duct (`fv-mixing-plane-annulus`, `fv/tests/mixing_plane.rs`).

## Tolerances
See tolerances.toml (targets, not yet asserted).

## Known limitations
A frozen rotor gives the flow for one impeller position: the diffuser-induced unsteadiness the
experiment resolves needs the sliding-mesh variant (`mode = "sliding_mesh"`), which needs a
mesh made elsewhere with the impeller's surroundings meshed apart (FluidCraft's automated mesh
is made in one piece) and at least 5 × 360 time steps. A sector with periodic pairs does not
work with a sliding mesh yet: the whole pump is meshed. Turbulence models without rotation and
curvature corrections affect the blade boundary layers and the jet-wake pattern of the outflow.
The mixing-plane variant averages the diffuser's influence out by design: the jet-wake pattern
it gives is the impeller's own, and the plane in the narrow vaneless gap sits close to both the
blade tips and the vane leading edges, where the flow is least even round the circumference.

## How to run
`cargo xtask validate fv-centrifugal-pump` (quick tier: the rotating-frame check and the
sliding-mesh check on circular Couette flow, and the stage with a mixing plane).

## Sources (clean-room)
* M. Ubaldi, P. Zunino, G. Barigozzi and A. Cattanei, "An experimental investigation of stator
  induced unsteadiness on centrifugal impeller outflow", *Journal of Turbomachinery* 118(1),
  41–51, 1996.
* J. F. Gülich, *Centrifugal Pumps*, 3rd ed., Springer, 2014 (numerical flow calculations: frozen
  rotor and transient rotor–stator calculations).
* ANSYS Fluent Theory Guide (flows with moving reference frames; flows using sliding and dynamic
  meshes): concepts only.
* ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, "Practical Guidelines for Ship
  Self-Propulsion CFD", 2014 (0.5° to 2° of rotor turn per time step).
* M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation calculations",
  *Journal of Computational Physics* 62(2), 472–503, 1986 (sliding zonal boundaries that
  conserve).
* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992 (the mixing plane).
* docs/models/rotating-frames.md, docs/models/mixing-plane.md.
