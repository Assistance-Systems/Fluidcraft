<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Periodic pairs and mesh interfaces

Two ways to join surfaces of a region so that they carry no boundary condition:

* A **periodic pair** makes two surfaces one: what flows out through side A comes back in
  through side B. Use it when the flow repeats, so a slice gives the whole: a long channel or
  pipe, one hill of a row of hills, one tube of a tube bank, one blade passage of a fan.
  STAR-CCM+ calls it a *periodic interface*, Fluent a *periodic boundary condition*.
* A **mesh interface** joins two surfaces that touch but whose faces do not match: parts
  meshed apart, a refined block next to a coarse one, a rotating zone meshed on its own.
  STAR-CCM+ calls it an *interface*, Fluent a *mesh interface* or *non-conformal interface*.

Both are joined by the pressure-based finite-volume solver (`fv_rans`) for single-phase flow of
constant density, steady or transient, laminar, with a RANS model, or as an LES or DES. Joined
faces become ordinary internal faces between the cells on either side, so every equation
(momentum, pressure, turbulence, heat, scalars) couples across them implicitly and what leaves
one side enters the other in full.

## Periodic pairs

Side B is side A **shifted** (a translation) or **turned about an axis** (a rotation). The two
sides must be meshed alike: every face of side A, moved by the shift or the turn, must land on
a face of side B (within 1 % of the face's size). The shift is found from the mesh when you
leave it out (from the centre of side A to the centre of side B), and so is the angle of a
rotation (between the two centres about the axis; give it when a side's centre lies on the
axis). A pair that does not match stops the run with an error that names the pair, the face
and what to change.

Across a rotational pair the velocity turns with the period: the flow leaving through side A
at one angle comes in through side B turned by the period's angle. The solver handles this
exactly at convergence, so a converged sector gives the same flow as the full ring. What you
set has to repeat round the axis too: gravity along it, an inlet that blows along it or square
to its own surface, walls that turn about it.

### Driving the flow

In a region closed by periodic pairs and walls, nothing moves the fluid unless something drives
it. A translational pair can **drive** the flow with a uniform pressure drop along the period
(Fluent: *specified mass flow rate or pressure gradient*; STAR-CCM+: *fully developed flow*):

| Drive | You give | The solver |
|---|---|---|
| Bulk velocity | m/s through the pair, from side A to side B | finds the pressure drop that holds it |
| Mass flow | kg/s through the pair | finds the pressure drop that holds it |
| Pressure drop | Pa per metre along the period | applies it; the flow follows |

The pressure of a streamwise-periodic flow is a mean gradient along the period plus a part that
repeats (Patankar, Liu and Sparrow 1977); the drive is that mean gradient, applied as a force on
every cell. For a held flow the gradient is corrected every outer iteration from the flow
through the pair, so the flow settles on the target as the run converges. The run reports the
bulk velocity and the pressure gradient along the period it found. A rotational pair has no
direction along the period and takes no drive.

### Commands and case file

```json
{"command": "periodic.add", "region": "Channel",
 "pair": {"name": "Streamwise", "side_a": ["domain/x-"], "side_b": ["domain/x+"],
          "transform": {"type": "translation"},
          "drive": {"type": "bulk_velocity", "velocity": 1.5}}}

{"command": "periodic.add", "region": "Fan",
 "pair": {"name": "Passage", "side_a": ["Blade row/left"], "side_b": ["Blade row/right"],
          "transform": {"type": "rotation", "axis": [0, 0, 1], "origin": [0, 0, 0], "angle": 30}}}
```

`transform.offset` (m) and `transform.angle` (degrees, right-handed about the axis, from side A
to side B) are optional. `periodic.set` replaces a pair (matched by name), `setup.delete` with
`"kind": "periodic"` and the region removes it, `setup.rename` renames it. In the case file:

```toml
[[setup.regions.periodic]]
name = "Streamwise"
side_a = ["domain/x-"]
side_b = ["domain/x+"]
transform = { type = "translation" }
drive = { type = "mass_flow", mass_flow = 0.12 }
```

## Mesh interfaces

For every face of side A, the faces of side B it overlaps are found; both are projected onto
the plane of the face of A and the projection of B is clipped by A (Sutherland and Hodgman
1974). Each overlap becomes an internal face between the two cells (a "piece"), so the flux
leaving one side enters the other in full: the interface is conservative by construction, and
each cell keeps its volume and centre. The two sides must cover each other: a face with more
than 0.1 % of its area left uncovered, or covered twice, is an error that names the face and
where it is. As at any abrupt change of cell size, accuracy suffers where the cells on the two
sides differ much in size: keep them similar.

```json
{"command": "interface.add", "region": "Duct",
 "interface": {"name": "Joint", "side_a": ["Inlet block/end"], "side_b": ["Main block/start"]}}
```

`interface.set`, `setup.delete` (`"kind": "interface"`) and `setup.rename` work as for pairs.

### Sliding interfaces

A mesh interface around a rotating zone whose *Rotor motion* is *Sliding mesh* slides: one side
belongs to the rotor's cells, which turn with the rotor every time step of a transient run, and
the interface is joined again every step (see
[Rotating frames, sliding meshes and rotating walls](rotating-frames.md#sliding-mesh)). An
interface is the zone's when the cells of one side's part lie mostly (by volume) inside the
zone's shape and those of the other side's part mostly outside; the region's other interfaces
are joined once, as usual. A sliding interface must be a surface of revolution about the zone's
axis (a cylinder in the gap between rotor and stator, the discs or cones that close it), so that
it does not move through itself as the rotor turns: the run stops with a message on one that is
not. A region with a sliding zone takes no periodic pairs yet.

### Mixing planes

A mesh interface of kind *Mixing plane* is not glued: its two sides stay boundaries, and in a
steady run each gets the other's flow averaged around the circumference in bands, between a
blade row that turns and one that stands still. See
[Mixing planes between blade rows](mixing-plane.md).

### Sliding meshes (developers)

`fluidcraft_fv::interface::SlidingMesh` turns a zone of cells (a rotor, a stirrer) about an
axis at a steady rate in a transient run, gluing its interfaces again every time step; the
faces' swept volumes keep the space conservation law, and the zone's walls move at Ω × r.
`fluidcraft_fv::interface::case` builds it from the case: `join_region` (in place of
`fluidcraft_fv::periodic::join_region`, which it calls for regions without a sliding zone)
sorts a region's interfaces into sliding and fixed ones, glues the fixed ones once, builds the
`SlidingMesh` on the rotor's cells and returns a `SlidingZone`, which the solver turns after
`Simple::begin_step` every time step (`SlidingZone::advance`), saves and loads with checkpoints
(the angle `sliding.angle` and the mesh motion's state; `SlidingMesh::place` turns the zone to
a saved angle) and reports (the angle turned; per interface its pieces, the share of every face
covered and the flow across it). `SlidingMesh::faces_now` maps the glued mesh's faces to the
base mesh's.

## In Studio

Each region has a folder **Periodic pairs and interfaces**. Right-click it for a new
translational pair, a rotational pair about z, or a mesh interface; pick the surfaces of
side A and side B in the properties. A pair's properties also show its type, the shift (or the
axis, its origin and the angle), with *Auto* while the mesh decides and *Reset* to hand a
value back, and its flow drive. Surfaces in a pair or an interface take no boundary and are not
walls.

## Checks

| Rule | Severity | When |
|---|---|---|
| `periodic.invalid`, `interface.invalid` | error | a side without surfaces, a surface on both sides, a zero shift or axis, an angle outside ±180°, a drive on a rotational pair, a drive of zero flow |
| `periodic.surface_missing`, `interface.surface_missing` | error | a side names a surface no part has (fix: delete the pair or interface) |
| `periodic.surface_twice`, `interface.surface_twice` | error | a surface is also in a boundary, another pair or another interface |
| `periodic.density_based` | error | pairs or interfaces in the region on the density-based solver, which does not join them and stops the run (fix: the pressure-based solver; or delete them) |
| `bp.boundaries.periodic_flow_without_drive` | advice | a translational pair in a region with no inlet or outlet, no drive, no fan zone, no buoyancy (fix: hold the starting speed as bulk velocity). Source: Patankar, Liu & Sparrow (1977) |
| `bp.physics.periodic_solver` | advice | pairs or interfaces on the lattice Boltzmann, density-based or free-surface solver, which do not join them (fix on lattice Boltzmann: switch to finite volume) |
| `bp.domain.sector_angle` | advice | a rotational pair whose angle does not go a whole number of times into 360° |

## Limitations

* Only the pressure-based finite-volume solver joins pairs and interfaces. The lattice
  Boltzmann method keeps its tunnel's sides; the density-based and free-surface solvers stop
  with a message.
* The two sides of a periodic pair must match face by face (no non-conformal periodic pairs).
* Across a rotational pair, the six stresses of the Reynolds stress model
  (`physics.rsm_rotational_periodic` warns of it) and the directions of radiation by discrete
  ordinates are not turned.
* Not carried across a pair of either kind: a particle that reaches a side leaves the flow there,
  a liquid film stops at it as at a closed edge, and of the radiation from surface to surface only
  what meets a surface inside the slice counts.
* In fully developed parallel flow the normalised residuals of the cross-stream velocity and
  pressure compare round-off with round-off and stop falling: stop such runs on a report (the
  bulk velocity, a wall force) rather than on residuals.
* Scenes draw the mesh as it was read, with the joined sides still as boundaries; they show no
  boundary values (wall shear stress, y+) there.
* Sliding meshes glue the whole interface again every step, and a laminar run keeps the wall
  distance of its start (turbulence models take it where the walls are, every step). Planar
  (disc) sliding interfaces need sides whose polygonal rims match closely: each face must be
  covered to 0.1 %.

## Validation

* `fv-periodic-poiseuille` (verified): plane Poiseuille flow through a periodic pair held at a bulk
  velocity (exact), second order on 8 to 64 cells across. Tests: `cargo test -p fluidcraft-fv --test periodic`,
  `cargo test -p fluidcraft-fv --test periodic_case`.
* `fv-sliding-couette` (verified): circular Couette flow across a sliding interface, and in a 30° sector
  closed by a rotational pair against the full ring (exact); set up from a case: the profile
  and torque, all the flow crossing the sliding interface every step, a restart going on bit
  for bit and a start from a frozen rotor. Tests:
  `cargo test -p fluidcraft-fv --test sliding`,
  `cargo test -p fluidcraft-fv --profile fast --test sliding_case`,
  `cargo test -p fluidcraft-fv --test periodic circular_couette`.
* A quarter of a ring with a turning hub and a wavy shroud, closed by a rotational pair, against
  the whole ring, cell by cell: 33 kinds of physics (the turbulence models, LES and DES, heat,
  densities and properties that follow it, a mixture, a non-Newtonian liquid, a porous block, a
  frozen rotor) agree to 1e-6 of each field's largest value. Test:
  `cargo test --release -p fluidcraft-fv --test sector_of_a_ring`.
* `fv-interface-mms` (verified): a linear field (exact), a manufactured solution of diffusion and
  convection–diffusion (second order) and uniform flow across a non-conformal interface. Tests:
  `cargo test -p fluidcraft-fv --test periodic interface`,
  `cargo test -p fluidcraft-fv --test periodic_case`.
* `fv-periodic-hill`: the periodic hill at Re_H = 10 595 (ERCOFTAC UFR 3-30; Breuer et al.
  2009), not validated yet.

## Sources

* S. V. Patankar, C. H. Liu and E. M. Sparrow, "Fully developed flow and heat transfer in ducts
  having streamwise-periodic variations of cross-sectional area", *Journal of Heat Transfer*
  99(2), 180–186, 1977.
* I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", *Communications of the ACM*
  17(1), 32–42, 1974.
* P. J. Roache, "Code verification by the method of manufactured solutions", *Journal of Fluids
  Engineering* 124(1), 4–10, 2002.
* P. E. Farrell and J. R. Maddison, "Conservative interpolation between volume meshes by local
  Galerkin projection", *Computer Methods in Applied Mechanics and Engineering* 200(1–4),
  89–100, 2011.
* M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation calculations",
  *Journal of Computational Physics* 62(2), 472–503, 1986.
* P. D. Thomas and C. K. Lombard, "Geometric conservation law and its application to flow
  computations on moving grids", *AIAA Journal* 17(10), 1030–1037, 1979.
* M. Breuer, N. Peller, Ch. Rapp and M. Manhart, "Flow over periodic hills – Numerical and
  experimental study in a wide range of Reynolds numbers", *Computers & Fluids* 38(2), 433–457,
  2009.
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006 (plane Poiseuille and circular
  Couette flow).
