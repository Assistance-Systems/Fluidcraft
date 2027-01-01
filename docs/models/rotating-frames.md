<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Rotating frames, sliding meshes and rotating walls

(A wall can also slide along itself at a velocity, a belt, a lid or a moving ground: *Wall moves*
> *Slides*, see the Boundaries table in the [user guide](../user-guide.md).)

Three ways to make parts of a case turn:

* A **wall that turns** (*Wall moves*: *Rotates about an axis*): a shaft, a rotating cylinder,
  disk or drum, the inner cylinder of a Taylor–Couette cell. The wall must be a surface of
  revolution about its axis, so that it slides along itself. STAR-CCM+: a wall with a
  *tangential velocity* given as a *local rotation rate*; Fluent: a *moving wall, rotational*.
* A **rotating zone** around a rotor (an impeller, fan, propeller, stirrer, pump or turbine),
  whose walls *turn with the zone*. The mesh stays where it is; inside the zone the flow is
  solved as seen from the rotor, which then stands still. This is the **frozen rotor**, also
  called a moving or **rotating reference frame**: *Moving reference frame* in STAR-CCM+,
  *Frame motion* or **MRF** (multiple reference frames) in Fluent.
* A **sliding mesh**: the same rotating zone, with its rotor motion set to *Sliding mesh*. The
  rotor is meshed apart from the stator, and its cells turn with it every time step of a
  transient run, sliding past the stator's cells along a mesh interface, so the blades really
  pass the baffles, guide vanes or volute tongue. STAR-CCM+: *Rigid body motion* with an
  in-place interface; Fluent: *Mesh motion* (sliding mesh) with a mesh interface.

| You have | Use |
|---|---|
| a smooth part turning about its own axis: shaft, cylinder, disk, drum | a wall that turns |
| a rotor with blades, in a steady machine | a rotating zone (frozen rotor), blades and hub turning with it |
| blades passing a stator, where the passing itself matters | a sliding mesh, transient, the rotor meshed apart: see [Sliding mesh](#sliding-mesh) |
| a stage whose rows have different blade counts or pitches, run steady for its averaged performance | a rotating zone (frozen rotor) and a mixing plane between the rows: see [Mixing planes](mixing-plane.md) |

All three run on the pressure-based finite-volume solver (`fv_rans`), single phase, laminar or
with a RANS model; walls and frozen rotors steady or transient, a sliding mesh transient only.
Free-surface (VOF) runs turn walls, frozen rotors and sliding meshes too, with the forces and
fluxes written for two fluids: see [Rotating zones in free-surface runs](free-surface-rotation.md).
A propeller under the free surface can also be a
[propeller disk](propeller-disk.md#in-a-free-surface-run).

## Direction and rate

A rotation rate is in revolutions per minute (rpm) and **right-handed** about its axis: point
the right thumb along the axis, and the fingers curl the way the part turns. Seen from the tip
of the axis looking back at its origin, a positive rate turns counter-clockwise; a negative
rate turns the other way. Studio writes the direction out in these words under the rate, with
ω in rad/s. Only the axis's direction counts, not its length (the advisor suggests making it
unit length).

## How it works

The velocity solved for is the **absolute velocity** u (the one a fixed observer sees)
everywhere, in the zone too. In a zone turning at Ω about an axis through o, the momentum
equation is written for u as seen from the turning frame (Batchelor 1967; Greenspan 1968):

```text
∂u/∂t + ∇·(w ⊗ u) + Ω × u = −∇p/ρ + ∇·(ν_eff ∇u),   w = u − Ω × r,  r = x − o
```

* **Relative flux.** Momentum, the turbulence quantities, temperature and scalars are carried
  by the flux relative to the frame, w·S = u·S − (Ω × r)·S. The frame's own flux (Ω × r)·S is
  taken on the faces inside the zone and on the walls that turn with it; on the zone's surface
  the flux stays the absolute one, which is how the two frames meet. On a surface of revolution
  about the axis (Ω × r)·S is zero anyway; on a mesh that only approximates one (stair-stepped
  cells) the frame's flux is corrected once, by a discrete potential, so that it is divergence
  free in every cell and zero through the zone's surface: a fluid at rest stays at rest.
* **The frame's force** −Ω × u (the Coriolis and centripetal accelerations together, in the
  absolute velocity) is a source of momentum, made stable by moving part of it to the
  diagonal (Patankar 1980), and it reaches the pressure equation face by face like the
  pressure gradient it balances (the balanced-force treatment of Francois et al. 2006), so that
  a solid-body rotation holds its pressure p = ρΩ²r²/2 + const instead of driving a spurious
  flow.
* **Walls that turn with a zone** move at Ω × r on each face. **Walls that turn on their own**
  keep the part of Ω × r along each face, so that their faces, which only approximate the
  surface of revolution, pass no flow.
* **The shear stress of a turning wall** is μ ∂(u − Ω × r)/∂n: a rigid rotation has no strain.
  Forces, moments, wall shear stress and y+ take it into account (without it the torque of
  circular Couette flow would miss 3/8 of its value).

A zone without its own axis turns about its cylinder's axis through the cylinder's centre; a box
or sphere zone needs an axis of its own. The module documentation of `fluidcraft_fv::mrf` has the
details and the derivations.

## Setting up a rotor in Studio

1. **Add the zone.** Right-click the region's **Physics zones** folder > *Rotating frame*. Place the
   cylinder around the whole rotor: its axis along the shaft, its surface in the gap between the
   blade tips and the stator (baffles, volute, diffuser vanes), where the flow varies least around
   the circumference. It must not cut blades, and it should be a cylinder (or another surface of
   revolution) about the axis.
2. **Set the rate.** *Rotation rate* in rpm; the direction is written below it. *Rotor motion*
   stays *Frozen rotor*. *Axis in use* shows the axis: the cylinder's unless the zone has its
   own (*Set the axis here* gives it one, starting from the cylinder's; *Use the cylinder's axis*
   goes back).
3. **Let the rotor's walls turn with it.** Select each wall of the rotor (blades, hub, the
   shaft inside the zone) and set *Wall moves* to *Rotates with a rotating zone*, *Turns with
   zone*: the zone. The zone's properties list the *Walls that turn with it*. Walls at rest
   inside the zone are right where they are surfaces of revolution about the axis (a casing, a
   shroud over open blades). A shaft or hub that runs out through the zone's surface can turn
   with the zone as a whole: as a surface of revolution about the axis it slides along itself on
   both sides.
4. **Report the torque.** *Add torque report* in the zone's properties adds a moment report on
   those walls about the zone's axis, recorded through the run.
5. **Run steady**, and stop on the torque settling.

## A wall that turns on its own

Select the wall and set *Wall moves* to *Rotates about an axis*, with the *Rotation rate*
(rpm), the *Axis origin* (a point on the axis, m) and the *Axis direction*. No zone is needed.
If the wall is not a surface of revolution about that axis (a blade, a cam), the run keeps only
the part of its motion along the wall and warns: put a rotating zone around it instead.

**Laminar flow in a whole ring** (a shaft in a round casing with nothing flowing through it): run
it in time, or take a thin slice (5° or less) between rotational periodic sides. The steady solver
gives every cell a time step of its own, about as long as the fluid takes to cross the cell, so all
layers of the ring turn by the same angle in an iteration. In the real flow the layers slide past
each other, and that wipes out a disturbance; in a steady run it does not, and from a Reynolds
number of about 150 on (the shaft's surface speed and the width of the gap) the fluid leaves its
circles after some hundred iterations. At 300, in a casing four times as wide as the shaft, the
torque ended 8 to 25 % too high, depending on the mesh and on when the run stopped; in time it
stays within 1 % of the exact one. Turbulent flow with k-ω SST keeps to its circles in a steady run
too (tried at 12 000 and 150 000).

The lattice Boltzmann solver turns such walls too, and slides them: the wheels of a car on its
moving ground, a belt, a drum. Each of its small steps takes the wind less than a twentieth of a
cell on, and a wall never more than a tenth, so a wall that goes more than twice as fast as the
wind makes the steps shorter and the run longer. It has no rotating zones.

## Commands and case file

```json
{"command": "zone.add", "region": "Tank",
 "zone": {"name": "Rotor",
          "shape": {"type": "cylinder", "centre": [0, 0, 0.1], "axis": [0, 0, 1], "radius": 0.06, "length": 0.05},
          "model": {"type": "rotating", "rpm": 300}}}

{"command": "boundary.motion", "region": "Tank", "name": "Impeller",
 "motion": {"type": "with_zone", "zone": "Rotor"}}

{"command": "boundary.motion", "region": "Drum", "name": "Shaft",
 "motion": {"type": "rotating", "rpm": 300, "origin": [0, 0, 0], "axis": [0, 0, 1]}}

{"command": "report.add",
 "report": {"name": "Torque on Rotor", "surfaces": ["Impeller/blades", "Impeller/hub"], "type": "moment", "axis": [0, 0, 1], "about": [0, 0, 0.1]}}
```

`model` also takes `"origin"` and `"axis"` (the zone's own axis; left out: the cylinder's) and
`"mode"`: `"frozen_rotor"` (the default) or `"sliding_mesh"`. `zone.set` replaces a zone
(matched by name), `"motion": null` in `boundary.motion` stops a wall, and renaming a zone with
`setup.rename` renames it in the walls that turn with it. Only no-slip walls turn. In the case
file:

```toml
[[setup.regions.zones]]
name = "Rotor"
shape = { type = "cylinder", centre = [0.0, 0.0, 0.1], axis = [0.0, 0.0, 1.0], radius = 0.06, length = 0.05 }
model = { type = "rotating", rpm = 300.0, mode = "frozen_rotor" }

[[setup.regions.boundaries]]
name = "Impeller"
surfaces = ["Impeller/blades", "Impeller/hub"]
type = "wall"
motion = { type = "with_zone", zone = "Rotor" }
```

## Results

* **Rotor summary.** When the run ends, every rotor (a rotating zone with its walls, or a wall
  that turns on its own) gets a line: the torque of the fluid about its axis (N·m,
  right-handed, so negative when the fluid holds the rotor back), the **shaft power** that keeps
  it turning, P = −T ω (W, positive when the rotor drives the fluid), and the **moment
  coefficient** C_M = 2|T| / (ρ ω² R⁵) with R the largest radius of its walls (the coefficient of
  enclosed rotating disks, Daily and Nece 1960, with T on both faces; some references quote it
  per face, half as large). A rotating zone also reports its swirl.
* **Relative velocity**, u − Ω × r in the rotating zones and u elsewhere, is a field of the
  run next to the (absolute) velocity: the flow as the blades see it.
* A **moment report** (*Add torque report*) records the torque through the run, for stopping
  criteria and plots.

## Frozen rotor or sliding mesh

A frozen rotor holds the blades in one position relative to the stator and gives the flow for
that position: close to the time average where the flow at the zone's surface varies little
around the circumference, and the right tool for fans, propellers, pumps and stirred tanks at
their operating point. Where rotor and stator interact strongly (small clearances between blade
tips and baffles, vanes or the volute tongue, forces that swing in a steady run) the answer
depends on where the blades stand: compare runs with the rotor turned by part of a blade pitch,
or use a sliding mesh, which turns the rotor's cells past the stator every time step
(Brucato et al. 1998; Gülich 2014). A transient run with a frozen rotor runs, but its blades
stay where they stand.

To see what the turning itself does, compare the sliding mesh with the frozen rotor stepped in time
on the same mesh, not with the steady run. In a [stirred
tank](../../VALIDATION.md#rotating-parts-a-stirred-tank-rushton-turbine) the steps in time move the
power of the frozen rotor by 3 % on 51 000 cells and 2 % on 147 000, and the turning by +1 and +1 %.

Between the two lies the **mixing plane** of turbomachinery: the rotor's row in a frozen-rotor
zone, the stator's row at rest, meshed apart and joined by an interface that passes the flow
averaged around the circumference in bands, so the result does not depend on where the blades
stand and the rows may have different pitches. It is steady and leaves out the rows' unsteady
interaction; see [Mixing planes between blade rows](mixing-plane.md).

## Sliding mesh

### What it needs

* **The rotor meshed apart.** Its cells lie inside a surface of revolution about the axis: a
  cylinder in the gap between the blade tips and the stator, closed by discs (or cones) above
  and below, with the rotor's side and the stator's side of that seam as separate boundary
  surfaces of the mesh. FluidCraft's block and automated meshes are made in one piece; import
  a mesh (Gmsh `.msh` or an OpenFOAM `polyMesh`) made with the rotor as a part of its own. The
  faces of the two sides need not match.
* **A mesh interface** joining the two sides of the seam (`interface.add`, see
  [Periodic pairs and mesh interfaces](periodic-and-interfaces.md)): side A the rotor part's
  outer surfaces, side B the stator's surfaces that touch them, or the other way round.
* **A rotating zone** whose shape holds the rotor: an interface is the zone's sliding interface
  when the cells of one side's part lie mostly (by volume) inside the zone's shape and those of
  the other side's part mostly outside. The zone's cells are then the cells of the rotor's part,
  however the shape is drawn. Its *Rotor motion* is *Sliding mesh*.
* **Transient physics.**

Without an interface around the zone, or in a steady run, the set-up check stops the case
(`zone.sliding_mesh`) with a fix: switch the physics to transient; add the interface when the
region has exactly two free surfaces it could join; otherwise go back to the frozen rotor.

### How it works

* **The rotor turns.** At the start of every time step the zone's points turn by Ω Δt about the
  axis, and the sliding interfaces are joined again: the faces of the two sides are intersected
  into pieces that become ordinary internal faces between the cells on either side, so every
  equation couples across them implicitly and what leaves one side enters the other in full, as
  at Rai's (1986) conservative zonal boundaries. Interfaces that do not bound the zone are
  joined once.
* **Moving-mesh form.** The velocity solved for is the absolute velocity, everywhere, with no
  frame force. Momentum, turbulence, heat and scalars are carried by the flux relative to the
  moving faces: the flow flux minus the mesh flux, the volume each face sweeps in the step. The
  mesh fluxes keep the space conservation law, so a uniform flow stays uniform on the moving
  mesh and the cells' volumes stay exact (Demirdžić and Perić 1988; Ferziger, Perić and Street
  2020). The second-order time scheme (BDF2) is used for the mesh flux as for the flow.
* **Walls in the zone.** Walls that turn with the zone move at Ω × r (any part of them outside
  the zone's cells slides along itself). Every other boundary on the zone's cells (a wall at
  rest, an inlet, an outlet) turns with the cells, so it must be a surface of revolution about
  the axis that slides along itself (a casing, a shroud, an end disc); one that is not would
  move through the fluid, and the run stops with the fix (let it turn with the zone, or mesh it
  outside the zone). A sliding interface that is not a surface of revolution about the axis
  stops the run too.
* **Forces and torque** are taken on the walls where they stand, every time step: moment and
  torque reports, the rotor summary.
* **Turbulence models** take the wall distance where the walls are, again every step; a laminar
  run keeps (and scenes show) the distance at the start.
* **Scenes** draw the mesh as it was read, with the rotor turned to where it stands, and the
  run's report lists how far the zone has turned and how much flows across each sliding
  interface.
* **Restarts.** A restart file holds the rotor's angle and the mesh motion's state: a resumed
  run turns the rotor back to where it stood and goes on bit for bit as if it had not stopped.

### Time step and run length

The automatic time step turns the fastest sliding rotor **1° per step**: Δt = 1/(6 rpm) s, 360
steps per revolution. The ITTC's guidelines ask that a propeller advance 0.5° to 2° per time
step (ITTC 2014); larger steps let the blades jump past the stator's cells and smear the wakes
and pressure pulses they carry. An LES or DES takes the smaller of this step and its Courant
step. The zone's properties show the *Time step for 1°* and the *Turns per time step* at the
physics' time step (in orange outside 0.5° to 2°).

A sliding mesh starts from its initial condition and takes several revolutions before the flow
repeats from one revolution to the next (the periodic state). Started from rest, laminar flow in
stirred tanks took about 15 revolutions at Re = 40 and 35 at Re = 1200 (Bakker et al. 1997).
Start instead from a **converged frozen-rotor run** of the same case, whose flow field is the
usual initial condition of a sliding mesh (ANSYS Fluent Theory Guide), and let the rotor turn at
least **5 revolutions** (FluidCraft's lower bound) until the torque changes by less than a few
per cent from one revolution to the next (5 % in the Fluent User's Guide). Average torque and
fields over whole revolutions after that. Automatic time statistics start after 5 revolutions
at the earliest; they average each cell where it is, which in the zone is the flow as the rotor
sees it.

A rotor that the stream goes **across**, such as a wind or water turbine with an upright shaft, takes
longer: its torque goes on falling until the wake has filled the room. The Savonius turbine of
`fv-turbine-savonius` took about 15 revolutions in two dimensions, and in the fifth its torque was
still 4 to 10 % too high; in three dimensions, with its end plates, five were enough. A frozen rotor to
start from does not shorten that. Where vortices leave a turning body at a rhythm of their own, average
over whole rounds of that rhythm: behind the two thicker ellipses of `fv-ellipse-turning` one round
takes 4.7 and 3.5 revolutions.

### Setting up a sliding mesh in Studio

1. **Import the mesh** with the rotor meshed apart.
2. **Join the seam.** Right-click the region's **Periodic pairs and interfaces** folder >
   *Mesh interface*; pick the rotor part's outer surfaces as side A and the stator's matching
   surfaces as side B.
3. **Add the rotating zone** around the rotor and let the rotor's walls turn with it, as for a
   frozen rotor (above).
4. **Run the frozen rotor first:** *Rotor motion* *Frozen rotor*, physics steady, until the
   torque settles.
5. **Switch to sliding:** *Rotor motion* *Sliding mesh*, physics transient. The time step is
   automatic (1° per step); stopping criteria of at least 5 revolutions of simulated time.
6. **Continue from the frozen run:** `run.resume` with that run (or its restart file). The rotor
   starts where it was meshed, the cells' fields are read, the face fluxes are made from the
   velocity and the time stepping starts afresh (the step count goes on from the frozen run's).

### Commands

```json
{"command": "interface.add", "region": "Tank",
 "interface": {"name": "Sliding interface", "side_a": ["Rotor/outside"], "side_b": ["Tank/rotor_gap"]}}

{"command": "zone.set", "region": "Tank",
 "zone": {"name": "Rotor",
          "shape": {"type": "cylinder", "centre": [0, 0, 0.1], "axis": [0, 0, 1], "radius": 0.07, "length": 0.08},
          "model": {"type": "rotating", "rpm": 300, "mode": "sliding_mesh"}}}

{"command": "physics.set", "name": "Water", "time": "transient"}

{"command": "run.resume", "run": 1}
```

Here run 1 is the frozen-rotor run's number in `results.list`; `"file"` names a restart file
instead.

### Connecting the sliding mesh (developers)

The case's sliding zone is set up by `fluidcraft_fv::interface::case` (its module
documentation has the details):

1. `FvSolver::new` joins each region through `interface::case::join_region`, which goes to
   `periodic::join_region` unchanged when the region has no sliding zone. For a sliding zone it
   checks the case (transient, one sliding zone, no frozen zone, periodic pair, overset mesh or
   radiation beside it), sorts the interfaces (sliding: one side's cells mostly inside the
   zone's shape; the rest glued once with `glue`), builds `SlidingMesh::new` on the zone's cells
   (`region_of` the rotor sides) and checks that the interfaces and the boundaries on the zone's
   cells are surfaces of revolution about the axis. It returns the glued mesh and a
   `SlidingZone`.
2. Walls that turn with the zone become moving walls (`SlidingZone::moves`), and
   `mrf::Rotation::build_with(flow, reg, Some(rotor))` gives them their velocities (Ω × r on the
   zone's cells, the part along the face elsewhere) and the rotor summary, without a frame
   source; frozen rotors go through `Rotation::build`, unchanged.
3. Every time step, after `Simple::begin_step`, `SlidingZone::advance` turns the zone
   (`SlidingMesh::advance`) and brings the walls' velocities, the face viscosity, the
   turbulence wall distance and the scene's mesh up to date. `FvSolver::max_dt` takes the 1°
   step (`SlidingZone::max_dt`), and the statistics start goes through
   `SlidingZone::statistics_start`.
4. Checkpoints: `SlidingZone::save` writes `sliding.angle` and the motion's state
   (`Simple::save_motion`); `before_load` turns the zone to the saved angle
   (`SlidingMesh::place`) before the face data are read, and `after_load` restores the motion
   (`Simple::load_motion`) or, for a checkpoint without an angle (a frozen-rotor run), starts
   afresh from the cells' fields (`Simple::flux_from_velocity`).
5. The case contract: `fluidcraft_case::rotation::sliding_issues` (the `zone.sliding_mesh`
   checks and fixes) and `refresh_time_step` (the automatic `dt.sliding` step), called from
   `Setup::check` and `Setup::refresh_auto`.

Runs without a sliding zone take none of these paths and stay bit for bit as they were.

## Checks

| Rule | Severity | When |
|---|---|---|
| `boundary.motion_kind` | error | a wall motion on a boundary that is not a no-slip wall (fix: remove the motion) |
| `boundary.motion_invalid` | error | a wall motion without a rate, origin or axis that makes sense |
| `boundary.motion_zone` | error | a wall turns with a zone that does not exist, is not a rotating frame or has no axis (fix: the region's only rotating zone) |
| `zone.invalid` | error | a rotating zone without an axis (a box or sphere without one of its own) |
| `zone.sliding_mesh` | error | a sliding mesh in a steady run (fix: transient physics), without a mesh interface around it (fix: an interface between the region's two free surfaces when it has exactly two, else frozen rotor), or beside a second sliding zone, a frozen rotor, periodic pairs or radiation (fix: frozen rotor) |
| run error | error | a sliding interface, or a boundary on the sliding zone's cells that does not turn with it, that is not a surface of revolution about the axis; an interface whose sides do not cover each other; a sliding mesh with an overset mesh |
| run warning | warning | a wall at rest inside a rotating zone that is not a surface of revolution about its axis (if it is part of the rotor, let it turn with the zone) |
| run warning | warning | a wall turning on its own that is not a surface of revolution about its axis |
| run warning | warning | part of a wall that turns with a zone, and is not a surface of revolution about its axis, lies outside the zone (the zone cuts the rotor) |
| run error | error | in 2D, an axis that does not point out of the plane (z) |
| `bp.physics.rotating_zone_shape` | advice | the zone is a box, a sphere off the axis, or a cylinder tilted from or beside the axis (fix: a cylinder about the axis around the box, the sphere centred on the axis, or the cylinder's own axis). Sources: Luo, Issa & Gosman (1994); Brucato et al. (1998); ANSYS Fluent Theory Guide |
| `bp.boundary.rotor_walls_still` | advice | no wall turns with a rotating zone, so it moves no fluid (fix: the region's only wall at rest turns with it). Sources: Luo, Issa & Gosman (1994); ANSYS Fluent User's Guide |
| `bp.physics.frozen_rotor_unsteady` | advice | a frozen rotor in a transient run, or in a steady run whose reports keep swinging. Sources: Brucato et al. (1998); Gülich (2014); ANSYS Fluent Theory Guide |
| `bp.physics.rotation_axis` | advice | the zone's own axis is not of unit length (fix: normalise it). Source: Batchelor (1967) |
| `bp.physics.rotation_solver` | advice | rotating zones on the lattice Boltzmann method, or zones or walls that turn on the density-based solver, which leave them at rest (fix on the lattice Boltzmann method: the finite-volume method) |
| `bp.mesh.sliding_interface` | advice | a sliding mesh on a block or automated mesh, made in one piece with no seam about the axis (fix: frozen rotor). Sources: Rai (1986); ANSYS Fluent User's Guide |
| `bp.time.sliding_step` | advice | a time step set by hand that turns a sliding rotor more than 2° (warning) or less than 0.5° (info, not for LES or DES) per step (fix: the automatic 1° step). Source: ITTC 7.5-03-03-01 (2014) |
| `bp.run.sliding_revolutions` | advice | the stopping criteria end the run before 5 revolutions (warning), or the time statistics start before 5 (info; fix: start them after 5). Sources: Bakker et al. (1997); ANSYS Fluent User's Guide |
| `bp.physics.sliding_start` | advice | a sliding mesh before any run of the setup: start it from a converged frozen-rotor run. Sources: ANSYS Fluent Theory Guide; Bakker et al. (1997) |
| `bp.physics.frozen_rotor_free_surface`, `bp.physics.sliding_free_surface`, `bp.time.sliding_courant` | advice | rotating zones in free-surface runs: see [free-surface-rotation.md](free-surface-rotation.md) |

## How fine a rotor's grid must be

What the measured rotors ([VALIDATION.md, rotating parts](../../VALIDATION.md#rotating-parts))
needed at their design points, with k-ω SST and the first cells at y+ about 1:

| Rotor | Cells per blade | Off from the measurement |
|---|---|---|
| Ship propeller P4119: thrust, torque | 16 000 | −1, +6 % |
| | 74 000 | −4, +0.7 % |
| | 217 000 | −2, +1 % |
| Wind turbine NTNU T1: power, thrust | 19 000 | −19, −9 % |
| | 70 000 | −6, −6 % |
| | 156 000 | 0, −3 % |
| | 305 000 | +1, −4 % |
| Axial fan FAN-01: pressure rise, power | 26 000 | +17, +5 % |
| | 45 000 | +11, +3 % |
| | 120 000 | +8, +1 % |
| | 355 000 | +5, 0 % |

A fine grid takes long to come to rest: at its design flow the fan needs about 1000 iterations on 26
000 to 120 000 cells and 3350 on 355 000, and what it shows on the way there can be 10 % off. At its
other flows it needs 700 to 1100 on 120 000 cells.

These grids follow the blade: 20 to 56 cells along each side of its section, close together at the
nose and the trailing edge. The automatic mesh does not do that yet. Its cells are as long as they are
wide, so it takes more of them: from one STL at *Standard* the propeller has 646 000 cells, 215 000
for each blade, and gets 1 % more thrust and 5 % more torque than was measured
([known limits](../known-limits.md#meshing)).

## Limitations

* Only the pressure-based finite-volume solver has rotating zones, single-phase and with a
  free surface ([free-surface-rotation.md](free-surface-rotation.md)). The lattice Boltzmann
  method turns walls about an axis of their own, and the density-based solver only slides them
  (the advisor says what they leave at rest).
* A frozen rotor gives one rotor position.
* Sliding meshes: one sliding zone per region, not beside frozen-rotor zones, periodic pairs (a
  sector), overset meshes, thermal radiation or FSI; a steady rotation rate; transient only.
  Conducting solids stay coupled to the faces they touched at the start, which holds for a solid
  that touches only the rotor's walls (it turns with them) or only the stator's; particles in a
  sliding run are not tested yet. The
  whole sliding interface is joined again every step. Disc-shaped (planar) sliding interfaces
  need rims that match closely, since the two sides' polygonal rims must cover each other to
  0.1 %. LES and DES on a sliding mesh are wired but not yet tested. Resuming a sliding run from
  a frozen-rotor run continues the frozen run's step count.
* The Coriolis force is explicit (with a stabilising diagonal), so steady runs at high rotation
  rates converge more slowly than a non-rotating case; under-relax velocity more if they swing.
  In a closed casing, compare the torque on the walls at rest with the rotor's: they are equal once
  the liquid has come to rest, and the rotor's own torque can look settled long before that.
* k-ω SST and Spalart–Allmaras feel that the flow turns only with the [curvature
  correction](curvature-correction.md) on, which is off by default and which the advisor suggests
  for what turns. The measured fan up to its design flow and the stirred tank come nearer to the
  measurement with it, and the disk, the propeller and the wind turbine stay as they are
  ([VALIDATION.md](../../VALIDATION.md#rotating-parts-with-the-curvature-correction)). A tank without
  baffles needs it: without it the turbine takes 2.4 times the measured power.
* Where the fluid outside the rotor turns more slowly than the rotor, as in a tank without baffles,
  let the zone close round the blades. In the turning frame the slow fluid crosses the cells fast,
  and a coarse grid smears its rotation out: with the whole of such a tank in the zone 7000 cells
  gave 2.5 for the turbine's power number, where the small zone gives 1.4 and 0.9 is measured.
* Turbulent water that turns with an uneven eddy viscosity feels a torque that is not there, since
  the solver for one fluid leaves out the half of the turbulent stress that comes from the
  transposed velocity gradient. In a tank without baffles the turbine's torque comes out about a
  fifth higher than the tank's: go by the tank's. The other measured rotors do not notice it.
* 0.13.0 did not turn everything that has a direction between rotational periodic sides, the force
  of a rotating zone among others. That is corrected since. On grids as fine as those of the
  measured rotors in [VALIDATION.md](../../VALIDATION.md#rotating-parts) it moves little, but a
  coarse sector was 5 % off: [known limits](../known-limits.md#solvers-and-packages).
* In 2D the axis must point out of the plane.
* Turning walls must be no-slip walls; a slip wall has no friction to pass motion on.

## Validation

* `fv-mrf-solid-body`: a closed drum whose walls turn, on their own or with a zone: solid-body
  rotation (exact). Test: `cargo test -p fluidcraft-fv --test rotating a_drum_whose_walls_all_turn`.
* `fv-couette-rotating`: circular Couette flow with the inner cylinder turning on its own, with a
  rotating zone around it, and with a zone holding the casing too (exact velocity and torque).
  Test: `cargo test -p fluidcraft-fv --test rotating`.
* `fv-sliding-couette` (verified): circular Couette flow with the inner cells sliding (exact velocity and
  torque), all the flow crossing the sliding interface every step, a restart going on bit for
  bit, and a sliding run started from a frozen rotor agreeing with it. Tests:
  `cargo test -p fluidcraft-fv --profile fast --test sliding_case`,
  `cargo test -p fluidcraft-fv --test sliding`.
* Unit tests: `cargo test -p fluidcraft-fv --lib mrf` (the frame's force, its divergence-free
  flux, a frame in fluid at rest, a closed rotating box); `cargo test -p fluidcraft-advisor
  rotation`; `cargo test -p fluidcraft-case rotation`.
* Against measurements, with a frozen rotor or turning walls and k-ω SST
  ([VALIDATION.md, rotating parts](../../VALIDATION.md#rotating-parts)): `fv-rotating-disk-enclosed`
  (torque of a disk in a casing, Daily and Nece 1960), `fv-stirred-tank-rushton` (power of a Rushton
  turbine, Rutherford et al. 1996), `vof-stirred-tank-vortex` (power and vortex of a tank without
  baffles, Scargiali et al. 2013), `fv-propeller-p4119` (thrust and torque of a ship propeller),
  `fv-fan-fan01` (pressure rise, power and velocities of an axial fan) and `fv-turbine-ntnu-t1`
  (power and thrust of a model wind turbine).
* Walls that turn on their own in a laminar stream, against published calculations: `fv-cylinder-spinning` (lift and torque
  of a cylinder at three and four times the stream's speed, Mittal and Kumar 2003, Padrino and Joseph 2006) and
  `fv-wheel-rolling` (drag and moment of a wheel that rolls or slides along a moving ground, Terrington et al. 2023 and 2025).
* A paddle in thick liquids, laminar, on half a tank cut through its blades: `fv-stirred-tank-paddle` (power number against two formulas made from
  measurements, Kamei et al. 1995 and Hiraoka et al. 1974).
* `fv-taylor-vortices`: the rings that a turning shaft throws out into the gap round it above a Reynolds number of 68 (their speed after Jones 1985, the
  torque after Moser et al. 1983 and Marcus 1984).
* A body that is not round on a sliding mesh in a laminar stream, against published calculations: `fv-ellipse-turning` (mean drag and lift of three elliptic
  cylinders).
* A sliding mesh against measurements: `fv-stirred-tank-rushton` turns the turbine past the baffles
  for five revolutions, and compares its power and the stream that leaves its blades (Kysela et al.
  2014).
* A rotor that the wind goes across, in time on a sliding mesh: `fv-turbine-savonius` (torque and power of two half-circle buckets, measured by Sandia in 1977
  and calculated by Ferrari et al. 2017).
* Not validated yet (set-ups and references recorded): the mixing plane in the stirred tank, and
  `fv-centrifugal-pump` (ERCOFTAC; Ubaldi et al. 1996; frozen rotor and sliding mesh).
* Mixing planes: `fv-mixing-plane-annulus` (exact) and `fv-utrc-turbine-stage` (a turbine of three blade
  rows against measurements); see [Mixing planes between blade rows](mixing-plane.md#validation).

## Sources

* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967 (the
  equation of motion relative to rotating axes; flow between rotating cylinders).
* H. P. Greenspan, *The Theory of Rotating Fluids*, Cambridge University Press, 1968 (ch. 1).
* S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*, Hemisphere, 1980 (ch. 4, source-term
  linearisation).
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian and M. W. Williams, "A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework", *Journal of Computational Physics* 213(1), 141–173, 2006.
* J. Y. Luo, R. I. Issa and A. D. Gosman, "Prediction of impeller-induced flows in mixing vessels
  using multiple frames of reference", IChemE Symposium Series 136, 549–556, 1994.
* A. Brucato, M. Ciofalo, F. Grisafi and G. Micale, "Numerical prediction of flow fields in
  baffled stirred vessels: a comparison of alternative modelling approaches", *Chemical
  Engineering Science* 53(21), 3653–3684, 1998.
* J. F. Gülich, *Centrifugal Pumps*, 3rd ed., Springer, 2014 (numerical flow calculations).
* J. W. Daily and R. E. Nece, "Chamber dimension effects on induced flow and frictional
  resistance of enclosed rotating disks", *Journal of Basic Engineering* 82(1), 217–230, 1960.
* H. Wu and G. K. Patterson, "Laser-Doppler measurements of turbulent-flow parameters in a
  stirred mixer", *Chemical Engineering Science* 44(10), 2207–2221, 1989.
* M. Ubaldi, P. Zunino, G. Barigozzi and A. Cattanei, "An experimental investigation of stator
  induced unsteadiness on centrifugal impeller outflow", *Journal of Turbomachinery* 118(1),
  41–51, 1996.
* H. Schlichting and K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017 (ch. 5).
* M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation calculations",
  *Journal of Computational Physics* 62(2), 472–503, 1986.
* I. Demirdžić and M. Perić, "Space conservation law in finite volume calculations of fluid
  flow", *International Journal for Numerical Methods in Fluids* 8(9), 1037–1050, 1988.
* J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed.,
  Springer, 2020 (moving grids, the space conservation law, sliding interfaces).
* ITTC, Recommended Procedures and Guidelines 7.5-03-03-01, "Practical Guidelines for Ship
  Self-Propulsion CFD", revision 00, 2014 (the propeller advances 0.5° to 2° per time step).
* A. Bakker, R. D. LaRoche, M.-H. Wang and R. V. Calabrese, "Sliding mesh simulation of laminar
  flow in stirred reactors", *Chemical Engineering Research and Design* 75(A1), 42–44, 1997.
* ANSYS Fluent 12.0 Theory Guide, section 2.3.1, "The Multiple Reference Frame Model" (its flow
  field as the initial condition of a sliding mesh), and User's Guide, sections 11.2.1 and
  11.2.3 (sliding meshes: requirements and constraints; solution strategies, the time-periodic
  solution), ANSYS Inc., 2009.
* ANSYS Fluent Theory Guide and User's Guide (moving reference frames; sliding and dynamic
  meshes; moving walls) and the Simcenter STAR-CCM+ documentation (moving reference frames,
  rigid body motion): terms and concepts only.
