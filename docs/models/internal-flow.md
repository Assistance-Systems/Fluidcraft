<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Internal flow: the fluid inside the parts

A pipe, a duct, a valve, a manifold or a tank: the fluid is inside the part, and the part's own
walls are the edge of the flow. Import the solid as it is drawn, wall thickness and all, and tell
the region that the fluid is inside. FluidCraft puts lids on the openings, makes them the inlet and
the outlets, and meshes the hollow.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Where the fluid is: *Inside the parts* | Extract Volume | Volume Extract (SpaceClaim), fluid region from capping surfaces |
| Lids on the openings (*Close the openings with lids*) | Fill Holes | Create Capping Surfaces |
| Opening | the inlet or outlet surface of the extracted volume | capping surface |
| Hydraulic diameter | (a report of your own) | hydraulic diameter |

It runs with the pressure-based finite-volume solver, on trimmed hexahedra with prism layers. The
lattice Boltzmann solver runs the flow around parts only.

## Setting it up

[Tutorial 3](../tutorials/03-pipe-bend.md) does it step by step with a pipe bend, from the first run to how far
the cells decide the answer.

**In Studio.** Pick **Flow inside a part** under **File > New case** or on the start page, give it
the part, the speed at the inlet and the fluid, and press **Create**. A flow goes in the box of the
speed too: `120 L/min`, `7.2 m³/h` or `2 kg/s`. The inlet then brings that much, and the Output says
what speed it makes. The case opens on its region, *Fluid volume*, which lists the openings and says
which one is the inlet. In a case you have already, import the part, select its region and set
**Where the fluid is** to *Inside the parts* (or right-click the region > *Where the fluid is*).
Either way, in one undo step this

* puts a lid on every opening of the part, each a surface of its own (`Pipe/Opening 1`, …),
* makes one opening the velocity inlet, normal to it (the first from low to high x, unless a surface
  is named *Inlet*), the others pressure outlets, and everything else a wall,
* switches from the lattice Boltzmann solver to the finite-volume solver, and the automated mesh to
  trimmed hexahedra, when they were on something else,
* replaces the drag and lift reports by the **pressure drop** from inlets to outlets, with its plot,
* where the fluid can leave through several openings, reports how much goes through each (*Flow through
  Opening 2*, …). The answer then says how the flow divides: "5 % leaves through Opening 2 and 95 %
  through Opening 3",
* with heat on, reports how warm the fluid leaves (*Outlet temperature*, over all that flows out, and that of each
  opening where there are several), and adds a picture of the temperature through the middle of the parts.

The reports follow when you make an opening something else or switch heat on or off. One that you changed
stays as it is, and one that you deleted stays away.

The Output says what was done. The region's panel then lists the openings with their boundaries, the
volume of the fluid, its wall area and its mean hydraulic diameter, and the geometry scene shows the
fluid: its walls see-through, a blue arrow into each inlet and an orange one out of each outlet.
To change an opening, pick another type for it in that list, or right-click it in the geometry view >
*Type of "Opening 2"*. It gets a boundary of its own then, and the others stay as they are. *Wall* closes
it. *Around the parts* takes you back; the lids stay until you take them off (right-click the part > *Take
the lids off*).

An inlet can give a flow in place of a speed (*Volume flow inlet*, *Mass flow inlet*): it starts with what
the speed brought. Where you know the pressure and not the flow, as at a compressor or a tank, make it a
*Total-pressure inlet*. How much goes through is the answer then: the case gets the report *Volume flow*, or *Mass
flow* of a gas that compresses, before the pressure drop, and the run goes on until that has settled.

**With commands** (the API and the MCP server take the same):

```json
{"command": "template.apply", "inputs": {"template": "internal_flow", "part": "elbow.stl", "scale": 0.001, "speed": 2.0, "fluid": "Water"}}
{"command": "template.apply", "inputs": {"template": "internal_flow", "part": "elbow.stl", "scale": 0.001, "flow": 0.002, "fluid": "Water"}}
{"command": "region.set", "name": "Tunnel", "domain": {"fluid": "inside"}}
{"command": "region.inside"}
{"command": "part.surface.close_openings", "part": "Pipe"}
{"command": "part.surface.close_openings", "part": "Pipe", "remove": true}
```

`template.apply` starts a new case, whose run ends when the pressure drop stands still. In place of
`speed` (m/s) it takes `flow` (m³/s; 0.002 is 120 L/min) or `mass_flow` (kg/s). `region.set` moves
the fluid of the case you have, and with `{"fluid": "around"}` back again. `region.inside` lists the
openings (surface, boundary, middle, normal, area, hydraulic diameter), what comes in through each
inlet (its speed, and the volume and the mass each second) and the size of the fluid. **In the case
file** the region has `domain = { fluid = "inside" }`, and the part's lids are one of its
`surface_ops`: `{ op = "close_openings", name = "Opening" }`.

## Two flows that meet

Hot water into a pipe through its branch, and how warm the two are where they leave:

1. Start as above, with the speed in the pipe. The first opening is the inlet and the others are outlets.
2. Select the physics and tick **Heat (energy equation)**. Its *Starting temperature* is also what comes in
   through each inlet that has none of its own.
3. Make the branch's opening an *Inlet (velocity)*. It begins with the speed of the inlet there is.
4. Give it its own speed and **Temperature**.

```json
{"command": "energy.set", "physics": "Fluid", "energy": {"initial_temperature": 293.15}}
{"command": "boundary.type", "region": "Fluid volume", "name": "Outlet", "surface": "Part/Opening 2", "type": "inlet"}
{"command": "boundary.thermal", "region": "Fluid volume", "name": "Opening 2", "thermal": {"type": "temperature", "value": 333.15}}
```

The answer has the pressure drop and, after it, the temperature at the outlet. In a tee 50 mm wide with a
branch of 30 mm and 1 m/s in through both, 20 °C and 60 °C leave at 30.5 °C at Draft; what comes in makes
30.6 °C. As long as nothing in the case is warmer or colder than the rest the advice says that there is no heat to
solve (`bp.heat.nothing_warmer`).

## What counts as fluid

* **A part with openings** (a pipe, a valve housing, a tank with ports) is a solid around the fluid:
  the fluid is in its hollows. A hollow without an opening, such as a closed tank, is fluid too. The
  wall may be drawn with its thickness, or as a sheet without one.
* **A closed part beside it** is a body in the flow: the disc of a butterfly valve, a probe, a
  baffle.
* **Parts that meet** share their fluid. Put a flange on a pipe, or a pipe in several pieces end to
  end: a lid against another hollow is no opening, and the flow goes on through it.
* **The fluid itself.** When your CAD program has extracted the volume of the fluid already, import
  that: a closed part without hollows is the fluid. Name its surfaces *Inlet* and *Outlet* in the CAD
  program, or right-click the walls' boundary > *Split by surface* and set the *Type* of the two ends. A part inside it is a body.

## How it is found

**Openings.** In a solid an opening is a hole in one of its flat faces: the ring at a pipe's end, or
the face of a flange, has the rim of the bore as its inner outline. The surface is cut along every such
outline and each piece is closed with flat lids. The normals of a solid point out of its material, so
the pieces they point into are hollows, and the lids between a hollow and the outside are the openings.
In a sheet the openings are its free edges.

Bolt holes and other details are left out: a hollow smaller than 5 % of the largest one, and, when some
hollow has two openings or more, those with fewer, since no flow passes them.

**Mesh.** The automated mesh is made from the same octree of cubes as around a part, but keeps the
cells on the fluid's side of the walls. The lids cut it as walls do, so the openings are flat patches
whatever way the pipe points. The prism layers stand on the walls and end at the openings.

**Sizes.** There is no box around a body, so the sizes follow the width of the passages, the hydraulic
diameter. With the volume V of the fluid, the area A of its walls, and the area A_o and the rim P_o of
an opening,

```text
D = 4 V / A        (the whole fluid)          D_o = 4 A_o / P_o        (an opening)
```

both are the diameter of a round pipe, and twice the gap between two plates.

| Row of the mesh | Automatic, inside the parts |
|---|---|
| Base size | D / 16; D / 8 at the fidelity Draft, D / 32 at Final |
| Gap refinement | 8 cells across a passage narrower than that, and across every opening; 4 at Draft, 16 at Final |
| First layer thickness | from the target y+ and the friction of a smooth pipe at the opening where the flow is fastest: u_τ = U √(f / 8), with f = 64 / Re of a laminar flow or Petukhov's (0.790 ln Re − 1.64)⁻² |
| Wake refinement | none |
| New refinement zones | 0.5 D in radius |

**When it stops.** At a [fidelity](../user-guide.md#a-run-from-start-to-answer) a steady run stops when
the pressure drop stays within 1 % (Draft), 0.5 % (Standard) or 0.2 % (Final) over 100 iterations. The
temperature at the outlet is not waited for. It has a plot of its own, and the table of reports says whether it
has settled.

**Laminar or turbulent.** The Reynolds number is that of the passages, Re = U D_o / ν at the opening
where the flow is fastest. Flow in a pipe stays laminar below about 2300 and is turbulent above about
4000. The automatic turbulence model follows it: laminar below 2300, k-ω SST from there on (between the
two a real flow switches back and forth, and the turbulent one has the higher pressure drop). When you
picked a model yourself, the advisor says when the flow runs the other way
(`bp.physics.passage_regime`) and has the fix.

**Scenes.** The parts' walls are see-through in the scenes that show the flow, and streamlines start at
the inlets.

## Heat in the wall

Let the part *Conduct heat inside it* ([conjugate heat transfer](conjugate-heat-transfer.md)) and its
wall is meshed for conduction and joined to the fluid along the bore. The outside of the wall touches
no fluid and is adiabatic, unless you split it off (*Split by angle…*) and give that surface a
temperature, a heat flux or convection to the room. For a thin wall of one material with the same
condition all over, a **thin wall** on the bore is simpler and has no cells of its own.

A sheet has no thickness to conduct in, and a part that is the fluid itself has no material: the case
check says so.

## How accurate it is

The validation case `fv-pipe-inside-part` imports a pipe as an STL file and compares the friction
factor on the automated mesh, over the last 40 % of the pipe:

* **Laminar** (Re 50, 6 diameters long): within 0.2 % of Hagen and Poiseuille's 64/Re, in a pipe along
  the mesh's axis and in one that lies 25° askew to it.
* **Turbulent** (Re 10⁵, k-ω SST, 20 diameters long): within 2.5 % of Petukhov's correlation for smooth
  pipes, which is itself good to about 5 %: 2.3 % below it along the axis and 2.0 % above it askew, and on
  cells 0.7 times the size within 0.1 % askew. The flow is not quite developed after 20 diameters. Keep the
  cell size the mesh picks, or a smaller one: with cells twice the size it goes over to wall functions, and
  the friction is 6 to 16 % too high.
* **Heat**: 50 W made in the wall of a pipe leave with the water, to 5 digits.

## What it does not do

* The tetrahedral and polyhedral meshers and *Adaptive mesh quality* work around parts only.
* An opening in a curved wall with no flat face around it is not found: cut it flat in the CAD program,
  or import the volume of the fluid. A part that stays open is refused, with its name.
* The inlet has one velocity over its area, and the profile develops along the pipe. For a developed
  flow give the inlet a [profile from a file](../user-guide.md#the-simulation-tree), or make the pipe
  longer.
* Free surfaces inside the parts (a sloshing tank) have not been checked.

## Sources

* F. P. Incropera & D. P. DeWitt, *Fundamentals of Heat and Mass Transfer*, chapter 8: the hydraulic
  diameter, the critical Reynolds number, the friction factor 64/Re of laminar flow and Petukhov's of
  turbulent flow (equations 8.19 and 8.21).
* B. S. Petukhov (1970), Heat transfer and friction in turbulent pipe flow with variable physical
  properties, *Advances in Heat Transfer* 6, 503–564.
