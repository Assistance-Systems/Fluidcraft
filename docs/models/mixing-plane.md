<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Mixing planes between blade rows

A **mixing plane** joins a blade row that turns to one that stands still (an impeller and its
diffuser, a rotor and its stator) in a **steady** run. The two rows are meshed apart and each
is solved in its own frame: the rotor in a rotating zone (frozen rotor), the stator at rest.
At the plane between them the flow leaving the upstream row is averaged around the
circumference in **bands** across the passage and enters the downstream row as its inflow; the
static pressure the downstream row gives back is averaged the same way. The wakes and the
blades' own pressure field are mixed out at the plane, so the run gives about the time-averaged
flow of the stage, and the rows may have different blade counts and be meshed as sectors of
different pitch (Denton 1992).

STAR-CCM+ calls it a *Mixing Plane interface*, Fluent the *Mixing Plane model* (a mixing plane
pair: a pressure outlet upstream, an inlet downstream), CFX a *Stage (mixing-plane)* interface.

| You have | Use |
|---|---|
| one rotor, and the stator's flow hardly varies round the circumference | a rotating zone (frozen rotor) with a glued interface: [Rotating frames](rotating-frames.md) |
| a stage whose rows have different blade counts or pitches, and you want its steady performance (head, pressure rise, efficiency, the averaged flow into each row) | a mixing plane, steady |
| the rows' interaction itself: pressure pulsations, unsteady blade forces, blade-passing tones | a sliding mesh, transient: [Sliding mesh](rotating-frames.md#sliding-mesh) |

A frozen rotor beside a mixing plane is the usual set-up: the rotor's row is a rotating zone,
and the mixing plane joins it to the stator. The mixing plane runs on the pressure-based
finite-volume solver (`fv_rans`), single phase and constant density, laminar or with a RANS
model, steady only.

## How it works

The two sides of the interface stay boundaries of the mesh; nothing is glued. Before every
outer iteration the solver averages the upstream side band by band and passes the averages
across (the pairing of the ANSYS Fluent 12.0 Theory Guide, section 2.3.2):

* **Mass.** The downstream faces of a band take, together, the band's net flow through the
  upstream side, scaled by the ratio of the two sides' shares of the circumference when the
  rows are sectors of different pitch. A side's share is the angle it covers on circles about the
  axis, so it is the pitch also where the sides between the passages lean and bend with the blades
  (up to 0.13.0 it came out too large there). The through-flow speed is the same over the band and is
  solved for so that the band's inflow is that flow exactly: mass is conserved across the plane
  at every iteration, to round-off, as through a mass-flow inlet.
* **Flow direction and swirl.** The band's velocity along the plane (radial on a disc, axial on
  a cylinder) and its angular momentum r·u_θ cross averaged; each downstream face turns at
  u_θ = (r·u_θ)/r at its own radius, so the band's flux of angular momentum crosses unchanged.
  The rotating zones solve for the absolute velocity, so nothing changes frame at the plane.
* **Turbulence, temperature and scalars** cross averaged, so their fluxes cross unchanged too.
* **Pressure.** The downstream band's static pressure, averaged by area, becomes the upstream
  band's outlet pressure, under-relaxed by one half per iteration (FluidCraft's choice; Fluent
  relaxes its mixing-plane profiles too).

**Circumferential averaging.** *By mass flow* (the default): the pressure by area, the rest
weighted by the mass flow through each face, so the band carries the same angular momentum,
heat and scalars across the plane. *By area*: everything by area, steadier where the flow turns
back near the plane. The band's mass flow crosses unchanged either way. Fluent's dialog starts
from area averaging; FluidCraft starts from mass averaging because it conserves the fluxes of
what the flow carries (Cumpsty and Horlock 2006), and the advisor suggests area averaging where
the flow turns back.

**Bands.** The bands follow the plane's meridional line: radial bands on a disc across the axis
(an axial machine), axial bands on a cylinder about it (a radial machine), bands along the cone
in between; the layout is found from the plane's shape. They split the plane's extent evenly.
Their number, unless you set it, is that extent over the typical face size across the passage
on the coarser side, at least 10 (so the profile from hub to tip crosses the plane) and at most
400; Fluent asks for as many as the surface mesh resolves (its *Interpolation Points*). A band
without faces on both sides is merged with its neighbour.

**Flow that turns back.** Where a part of a band's flow comes back through the upstream side, as it
may behind the tips of a rotor, it has taken its speed from the band's pressure: its faces have
p − ½ ρ u_n², with the speed u_n through the face (the directional do-nothing condition, Bruneau
and Fabrie 1994). So it only comes in as fast as a lower pressure inside draws it. Up to 0.13.0 it
met the band's whole pressure and brought its speed along for nothing, and it could grow until the
run ran away. A band whose net flow goes from the downstream side to the upstream one has nothing
to pass on: its downstream faces keep their own values (those of the cells next to them) until the
flow goes the right way again, and the run's warnings say how many bands did.

**Which side is upstream.** Unless you set it, the side the region's inlets reach first (through
the mesh and the other mixing planes); without inlets, the side away from the outlets; with
neither, side A. The upstream side is an outlet of its row, the downstream side an inlet of its
own.

**The axis.** The rotating zone that holds most of the cells along one side gives the axis; that
side turns with the zone and the other stands still. A plane between two rows at rest (in a
multistage machine) takes the axis of the zone nearest to holding either side, and the run
notes it.

**Where the plane lies.** Walls that lean round the axis (blade faces) are found on both sides;
the run reports where the plane lies across the gap, 0 % at the upstream row's blades and 100 %
at the downstream row's. About midway is best: next to the trailing edges the wakes have not
begun to mix, next to the leading edges the downstream row's pressure field still varies round
the circumference (CFX-Solver Modeling Guide, section 5.6.3).

## Setting up a stage in Studio

1. **Mesh the rows apart.** The plane's two sides are separate surfaces of the mesh: the rotor
   row's outlet surface and the stator row's inlet surface, both on one surface of revolution
   about the axis (a disc across the axis, a cylinder about it, or a cone), facing each other.
   They need not match face by face, nor cover the same angle.
2. **A rotating zone round the rotor**: right-click the region's **Physics zones** folder >
   *Rotating frame*, rotor motion *Frozen rotor*, the rotor's blades and hub turning with the
   zone (see [Setting up a rotor in Studio](rotating-frames.md#setting-up-a-rotor-in-studio)).
3. **The mixing plane**: right-click the region's **Periodic pairs and interfaces** folder >
   *New periodic pair or interface* > *Mixing plane (between blade rows, steady)*, and pick the
   surfaces of side A and side B. An interface you already have becomes one with *Interface
   type* *Mixing plane*.
4. **Its settings**: *Bands across the passage* (*Auto*, or a count; *Reset* hands it back),
   *Circumferential averaging* (by mass flow or by area), *Upstream side* (automatic, side A or
   side B). The panel names the region's rotating zone: the side whose cells lie in it turns.
5. **Steady physics** of constant density.
6. After the run, a field scene's *Mixing plane bands* displayer shows the cells along each
   plane coloured by their band.

## Commands and case file

A mixing plane is a mesh interface with a `kind`:

```json
{"command": "interface.add", "region": "Pump",
 "interface": {"name": "Stage", "side_a": ["Impeller/outlet"], "side_b": ["Diffuser/inlet"],
               "kind": {"type": "mixing_plane", "bands": 20, "averaging": "mass", "upstream": "side_a"}}}
```

`bands` (a count; leave it out for the mesh's), `averaging` (`"mass"`, the default, or
`"area"`) and `upstream` (`"side_a"` or `"side_b"`; leave it out to find it from the inlets) are
optional. `interface.mixing_plane` makes an interface a mixing plane, changes its settings, or
glues it again with `"mixing_plane": null`:

```json
{"command": "interface.mixing_plane", "region": "Pump", "name": "Stage", "mixing_plane": {"averaging": "area"}}
```

An interface without a `kind` is glued, as before; case files from before mixing planes load
unchanged.

## Results

The run's notes give, for each plane:

```
mixing plane Stage: 412.6 kg/s upstream, 412.6 kg/s downstream (mass imbalance 0.001 %); total pressure 152300 Pa upstream (mixed out 151900 Pa), 151800 Pa downstream (mixing loss 500.0 Pa); 20 radial bands, mass-averaged; it lies 48 % of the way from the upstream row's blades to the downstream row's
mixing plane Stage: side A turns with zone Impeller, side B stands still; side A is upstream (from the inlets)
```

* the mass flow through each side, over the full circumference (a sector's flow divided by its
  share of the circumference), and the imbalance between them;
* the mass-averaged total pressure on each side, and upstream also the **mixed-out** total
  pressure: that of the uniform flow with each band's mass flow, momentum normal to the plane,
  momentum along it and angular momentum (Denton 1993; Cumpsty and Horlock 2006);
* the **mixing loss**, the drop in mass-averaged total pressure across the plane: what evening
  the flow out round the circumference costs. The mixed-out value lies below the mass-averaged
  one by the loss that mixing in a duct downstream would cause;
* the bands, their layout and the averaging; where the plane lies between the rows; the bands
  whose flow turned back;
* which side turns with which zone, and which is upstream and how that was found.

The field *Mixing plane band* numbers the bands (from 1) in the cells along each plane and on
the faces of its sides.

## Checks

| Rule | Severity | When |
|---|---|---|
| `interface.mixing_plane_rotor` | error | the region has no rotating zone: add one round the rotor (fix: glue the interface) |
| `interface.mixing_plane_steady` | error | the physics runs through time (fix: make it steady; for an LES or DES, glue the interface and use a sliding mesh) |
| `interface.mixing_plane_sliding` | error | a zone in the region is a sliding mesh (fix: make it a frozen rotor; or glue the interface for the sliding mesh) |
| `interface.mixing_plane_density` | error | the density varies (ideal gas, mixtures): set it constant or Boussinesq (fix: glue the interface) |
| `interface.invalid` | error | no bands, or more than 400 |
| `bp.physics.mixing_plane_interaction` | advice | every steady mixing plane: it leaves out the rows' unsteady interaction; a warning when a finished run's reports keep swinging. Source: Denton (1992); Fluent Theory Guide 2024 R2, 2.3.2.3 |
| `bp.mesh.mixing_plane_bands` | warning | fewer than 10 bands set (fix: count them from the mesh), or fewer than 10 found on the mesh. Source: Fluent User's Guide 2024 R2, 14.3.1.3 |
| `bp.mesh.mixing_plane_position` | warning | after a run, the plane lies in the first or the last quarter of the gap between the rows' blades. Source: CFX-Solver Modeling Guide 2024 R2, 5.6.3 |
| `bp.run.mixing_plane_imbalance` | warning | after a run, the mass flows on the two sides differ by more than 0.5 % (fix, where the flow turned back with mass averaging: average by area). Source: Fluent 12.0 Theory Guide, 2.3.2; Fluent Theory Guide 2024 R2, 2.3.2.4 |

The run itself stops with a message on a plane whose sides are not one surface of revolution
about the zone's axis (or do not face each other), a surface on both sides or on none of the
mesh, a zone without an axis, or thermal radiation.

## Limitations

* Steady runs only, single phase, constant density; not beside a sliding mesh, not with thermal
  radiation. Only the pressure-based finite-volume solver has mixing planes.
* The averaging is by area or by mass flow; a mixed-out state is reported upstream but not
  imposed downstream (Fluent's *Mixed-Out* averaging).
* The downstream side gets a uniform through-flow speed in each band, the band's mean direction
  along the plane and its mean angular momentum; the variation inside a band is lost by design.
* The plane does not reflect less than a pressure outlet and an inlet do: put it about midway in
  the gap, where the flow is most even.
* Bands split the plane's extent evenly; there is no clustering towards hub and casing.
* A plane between two rows at rest takes the axis of the nearest rotating zone; multistage
  machines with several rotating zones about different axes are not supported.

## Validation

* `fv-mixing-plane-annulus` (exact, verified): an axisymmetric swirling flow crosses the plane unchanged,
  every band keeps its mass to round-off (also between rows of different pitch whose sides lean), a non-uniform
  inflow leaves the plane uniform round the circumference with the same band fluxes of mass,
  angular momentum, turbulence and scalar, a stage runs end to end and reports the plane, and a
  glued interface is the old one bit for bit. Tests:
  `cargo test -p fluidcraft-fv --profile fast --test mixing_plane`.
* `fv-utrc-turbine-stage` (partial): guide vanes, rotor and second vanes of UTRC's large-scale
  rotating rig, one passage of each between rotational periodic pairs, joined by two mixing planes.
  At the design flow the force on the three rows at midspan is −4, +3 and +1 % from the one
  measured, and the pressures round their airfoils are 0.27 or less off on average between the
  edges, where they range over 5 to 7
  ([VALIDATION.md](../../VALIDATION.md#rotating-parts-a-turbine-of-three-blade-rows-utrc)). Tests:
  `cargo test --release -p fluidcraft-fv --test turbine_stage`.
* Mixing-plane variants of `fv-centrifugal-pump` (ERCOFTAC; Ubaldi et al. 1996: the impeller's
  averaged outflow) and `fv-stirred-tank-rushton` (Wu and Patterson 1989: the impeller stream),
  set-ups recorded in their READMEs.
* Unit tests: `cargo test -p fluidcraft-case mixing` (the case contract, the command and the set-up
  checks); `cargo test -p fluidcraft-advisor mixing` (the advisor rules).

## Sources

* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992 (the mixing plane between
  blade rows).
* J. D. Denton, "Loss mechanisms in turbomachines", *ASME Journal of Turbomachinery* 115(4),
  621–656, 1993 (mixing loss; the mixed-out state).
* C.-H. Bruneau and P. Fabrie, "Effective downstream boundary conditions for incompressible
  Navier–Stokes equations", *International Journal for Numerical Methods in Fluids* 19(8), 693–705,
  1994.
* N. A. Cumpsty and J. H. Horlock, "Averaging nonuniform flow for a purpose", *ASME Journal of
  Turbomachinery* 128(1), 120–129, 2006 (area, mass and mixed-out averages).
* ANSYS Fluent 12.0 Theory Guide, section 2.3.2, "The Mixing Plane Model", ANSYS Inc., 2009 (the
  upstream pressure outlet and downstream inlet, area and mass averaging, a mass-flow inlet that
  conserves mass at every iteration, under-relaxation of the profiles).
* Ansys Fluent Theory Guide, Release 2024 R2, section 2.3.2 (the mixing plane concept, mixing
  plane averaging), and User's Guide, Release 2024 R2, section 14.3, "Blade Row Interaction
  Modeling" (bands of the mixing-plane interface): concepts only.
* ANSYS CFX-Solver Modeling Guide, Release 2024 R2, section 5.6.3 (stage interfaces midway
  between rotor and stator): concepts only.
* R. P. Dring, H. D. Joslyn, L. W. Hardin and J. H. Wagner, "Turbine rotor-stator interaction",
  *ASME Journal of Engineering for Power* 104(4), 729–742, 1982.
* M. Ubaldi, P. Zunino, G. Barigozzi and A. Cattanei, "An experimental investigation of stator
  induced unsteadiness on centrifugal impeller outflow", *Journal of Turbomachinery* 118(1),
  41–51, 1996.
* H. Wu and G. K. Patterson, "Laser-Doppler measurements of turbulent-flow parameters in a
  stirred mixer", *Chemical Engineering Science* 44(10), 2207–2221, 1989.
* The Simcenter STAR-CCM+ documentation (mixing plane interfaces): terms only.
