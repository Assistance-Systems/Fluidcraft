<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 2: A wing section in 2D (NACA 0012)

You will make a 2D mesh around a NACA 0012 airfoil, run it at the flow NASA uses for its
turbulence-model checks (Reynolds number 6 million, no angle of attack), read the drag
coefficient, see how far to trust it, and try the section at other angles. About half an hour, most
of it the runs.

**You need:** FluidCraft Studio. Nothing to import: the mesh is made for you.

**The idea.** Two dimensions exist only in theory. A real wing has a span and tips; a 2D case is
one slice of an endless wing, which is the right thing to ask when you want to check a *profile*
against published numbers. FluidCraft makes the slice one cell thick with empty front and back
faces, so nothing is solved along Z, and it divides the forces by the chord times that thickness.
The coefficients are therefore those of the section and do not change if you change the
thickness.

## 1. Make the mesh

1. **File > New case**, **Empty case**, **Create**.
2. In the tree, right-click **Meshes** and pick **New mesh > NACA airfoil, 2D…** (or press Ctrl+K
   and type `naca`).
3. Leave **NACA section** on `0012`, **Chord** 1 m, **Reynolds number** 6 000 000, **Angle of
   attack** 0°, **Points around** 240 and **2D thickness** 10 mm, and press **Make**.

**You should see** the wing with its mesh, very fine at the wall (the first cell is made for y+ of
1). It has about 74 000 cells in a round domain that reaches 100 chords out to every side: press
**Fit** and the wing is a dot in the middle of it, **Fit part** and it is back. The solver is set
to the finite-volume solver, steady, k-ω SST.

The surfaces of the mesh have become boundaries with the same names: `wall_airfoil` (a wall),
`inlet` (the half of the circle the flow comes from) and `outlet`. `frontAndBack` needs no
boundary: it is the empty front and back. The boundaries of the wind tunnel read *(not used)*:
they are on the sides of a domain this mesh does not have.

*No part is needed.* An imported mesh stands on its own.

## 2. Look at what was set up

Select the boundary **inlet**. Its speed is 87.6 m/s: the speed that gives Reynolds number 6 million
on a 1 m chord in air. Select **wall_airfoil**: it is a no-slip wall; **Slip** is a setting you
can tick, not a separate type. A far-field surface in an imported mesh (a name with `farfield`
in it) starts as a pressure outlet; change its type in the same panel.

Under **Reports**, *Drag coefficient* is along the flow and *Lift coefficient* square to it, and each
has a plot. Both divide by chord × thickness (0.01 m²), so there is nothing to set.

Open **Tools > Best practice…**. The advisor knows the case is 2D: it asks nothing about a part, and
it would warn if you picked large-eddy simulation (a 2D case cannot hold the eddies) or ran a
transient wake above Reynolds number 190.

## 3. Run it

The box above the tree says how many cells the mesh has and how long the run can take. Press **Run**,
and it shows the drag coefficient as it comes down. The run stops by itself when that stays within
0.2 % over 100 iterations, here after about 880 of them, and after 2000 at the latest (both are under
**Stopping criteria**).

## 4. Read the answer

The box says that the drag coefficient has settled at about **0.0085**. The lift coefficient is 0
but for rounding (below 0.00001), as it must be for a symmetric section in a flow without an angle.

NASA's [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val_sst.html) gives
**0.0081** for the same flow and the same turbulence model, from three programs on a mesh of about
230 000 cells. This run is 5 % above that. How much of it is the mesh? The quickest way to find out is
a mesh with half the points: make it as in step 1, with **Points around** 120, and run it. It has
22 000 cells, and its run takes a few minutes. The box then says how far its drag is from that of
the run before: about 7 % higher.

The reports can also show which part of the drag the mesh changes. Right-click *Drag coefficient*, pick
**Duplicate**, and set **Part of the force** of the copy to *Shear*: its value is the friction alone, and
*Pressure* gives the rest. (Leave the report itself as it is, since the run stops by it.)

| Drag coefficient | Friction | Pressure | Together |
|---|---|---|---|
| Half as many, 120 points around | 0.0071 | 0.0020 | 0.0091 |
| This mesh, 240 points around | 0.0070 | 0.0015 | 0.0085 |
| [Flow360](https://docs.flexcompute.com/projects/flow360/en/latest/caseStudies/NACA0012/NACA0012.html), k-ω SST, on a mesh of NASA's | 0.0067 | 0.0013 | 0.0080 |

Three times as many cells took 7 % off the drag, so the answer still depends on the mesh, and the next
step would take less off it than this one did. The friction hardly moves. The pressure drag does: it is
the small difference between large forces that push the section back and forwards, which is why the drag
of a thin section needs a finer mesh than its lift or the pressure along it.

That is what a run on one mesh cannot tell you. Before you quote a drag value, run it on two meshes,
and on a third with 480 points (266 000 cells, three quarters of an hour on four processor cores) when
the two do not agree well enough for what you need.

## 5. Try several angles

A section is judged by its lift and drag over the angle of attack. One mesh serves every angle, since
the section lies along X and it is the flow that turns. Stay on the mesh with 120 points: its runs take
a few minutes each.

1. Select the boundary **inlet** and right-click the number after **Angle of attack**. Pick **Try
   several values…**: the **Study** tab opens with the angle in it.
2. Type `0 5 10` as the values and press **Run the study**. The case has the run at 0° from step 4, so
   the study makes the two others.

**You should see** a row for each angle, and over them the report you pick as a chart. The drag of each
run is along its own flow and the lift square to it:

| Angle of attack | Lift coefficient | Drag coefficient |
|---|---|---|
| 0° | 0 | 0.0091 |
| 5° | 0.54 | 0.0100 |
| 10° | 1.03 | 0.0153 |
| 10°, NASA's three programs | 1.08 | 0.0125 |

At 10° the lift is 5 % below NASA's and the drag a good fifth above it, where at 0° it was an eighth:
the higher the angle, the more the drag asks of the mesh. Take the lift from a mesh like this one, and
make a finer one for the drag.

Close to the angle where the flow lets go of the section, a steady run finds its answer slowly. At 15°
this mesh has a lift of 1.20 after 2000 iterations, 1.30 after 4000 and 1.33 after 6000. The table puts
a star on a value that still changed when its run ended, and **Run it twice as long** under it makes
that run again with twice the iterations and keeps the others. NASA's programs have 1.51 there, so that
angle needs a finer mesh as well.

## What to do if it does not look like that

* **The trailing edge.** The mesh uses the original NACA formula, whose trailing edge is 0.25 % of the chord thick. NASA's reference grids have a sharp one: `mesh.airfoil` takes `sharp: true` for that, but an O-grid is skewed at a sharp edge (two cells of 173°), and the advisor's mesh check will say so. Expect the drag within a few counts of the sharp-edge reference, not equal to it.
* **The drag is far off.** Look at **Wall y+** in the run's notes: the first cell must be near 1
  for the low-y+ wall treatment. The window makes it for the **Reynolds number** you give there, so
  make the mesh again when you have changed the speed, or give `first_cell` to `mesh.airfoil`.
* **A flow at an angle.** The airfoil stays along X, and **Angle of attack** at the boundary **inlet**
  turns the flow, with the drag's reports along it and the lift's square to it. The mesh stays. The same
  field in the window that makes the mesh is the angle the case starts with.
* **Your own 2D mesh.** **Import mesh file…** reads a 2D Gmsh file the same way: one cell thick,
  one boundary per surface named from its name (`inlet`, `outlet`, `wall`, `symmetry`,
  `farfield`), and the body found as the walls shorter than half the domain.

With an AI agent the same is `mesh.airfoil {"naca": "0012", "reynolds": 6e6}` and `run.start`, and
`study.start {"parameters": [{"key": "angle_of_attack", "values": [0, 5, 10]}]}` for the angles: see
[AI agents](../ai-agents.md).
