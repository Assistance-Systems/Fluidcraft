<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 2: A wing section in 2D (NACA 0012)

You will make a 2D mesh around a NACA 0012 airfoil, run it at the flow NASA uses for its
turbulence-model checks (Reynolds number 6 million, no angle of attack) and read the drag
coefficient. About 20 minutes, most of it the run.

**You need:** FluidCraft Studio. Nothing to import: the mesh is made for you.

**The idea.** Two dimensions exist only in theory. A real wing has a span and tips; a 2D case is
one slice of an endless wing, which is the right thing to ask when you want to check a *profile*
against published numbers. FluidCraft makes the slice one cell thick with empty front and back
faces, so nothing is solved along Z, and it divides the forces by the chord times that thickness.
The coefficients are therefore those of the section and do not change if you change the
thickness.

## 1. Make the mesh

1. **File > New case**, **Empty case**, **Create**.
2. In the tree, right-click **Meshes** and pick **NACA airfoil, 2D…** (or press Ctrl+K and type
   `naca`).
3. Leave **NACA section** on `0012`, **Chord** 1 m, **Reynolds number** 6 000 000, **Angle of
   attack** 0° and **2D thickness** 10 mm, and press **Make**.

**You should see** a mesh of about 70 000 cells in a round domain 100 chords across, very fine at
the wall (the first cell is made for y+ of 1), and the solver set to the finite-volume solver,
steady, k-ω SST. The surfaces of the mesh have become boundaries with the same names:
`wall_airfoil` (a wall), `inlet` (the half of the circle the flow comes from) and `outlet`.
`frontAndBack` needs no boundary: it is the empty front and back.

*No part is needed.* An imported mesh stands on its own.

## 2. Look at what was set up

Select the boundary **inlet**. Its speed is 87.6 m/s: the speed that gives Reynolds number 6 million
on a 1 m chord in air. Select **wall_airfoil**: it is a no-slip wall; **Slip** is a setting you
can tick, not a separate type. A far-field surface in an imported mesh (a name with `farfield`
in it) starts as a pressure outlet; change its type in the same panel.

Open **Check**. The advisor knows the case is 2D: it asks nothing about a part, and it would warn if
you picked large-eddy simulation (a 2D case cannot hold the eddies) or ran a transient wake above
Reynolds number 190.

## 3. Add the coefficients and run

1. Right-click **Reports** and add two **Force coefficient** reports, **Cd** along X (1, 0, 0) and
   **Cl** along Y (0, 1, 0). Leave the **Reference area** on automatic: it is chord × thickness
   (0.01 m²), and the reference length is the chord.
2. Under **Stopping**, add **Maximum steps** 3000 and press **Run**.

## 4. Read the answer

On the default mesh (240 points around, domain radius 20 chords, 1200 iterations, k-omega SST, Re 6e6, alpha 0) the drag coefficient settles slowly near **0.0116** (about 55 000 cells, 3 minutes on a laptop-class CPU). Cl stays near zero, as it must for a symmetric section.

NASA's Turbulence Modeling Resource gives **0.00828** for the same case, computed on a mesh of about 230 000 cells with a *sharp* trailing edge. So this coarse run is about 40 % high. That is the honest state of the quick mesh, not a reason to trust the number: more points around the section (`points_around`), a smaller first cell and a longer run all bring it down. Treat this tutorial as a check that the whole route works, and run a mesh study (halve the cell size twice) before you quote a drag value. Cl and the pressure distribution are much less sensitive than Cd.

## What to do if it does not look like that

* **The trailing edge.** The mesh uses the original NACA formula, whose trailing edge is 0.25 % of the chord thick. NASA's reference grids have a sharp one: `mesh.airfoil` takes `sharp: true` for that, but an O-grid is skewed at a sharp edge (two cells of 173°), and the advisor's mesh check will say so. Expect the drag within a few counts of the sharp-edge reference, not equal to it.
* **The drag is far off.** Look at **Wall y+** in the run's notes: the first cell must be near 1
  for the low-y+ wall treatment. Make the mesh again with a smaller **Reynolds number** or give
  `first_cell` to `mesh.airfoil`.
* **A flow at an angle.** Set **Angle of attack**: the airfoil stays along X and the flow comes
  in at that angle, so make the Cd report along (cos α, sin α) and Cl along (−sin α, cos α).
* **Your own 2D mesh.** **Import mesh file…** reads a 2D Gmsh file the same way: one cell thick,
  one boundary per surface named from its name (`inlet`, `outlet`, `wall`, `symmetry`,
  `farfield`), and the body found as the walls shorter than half the domain.

With an AI agent the same is `mesh.airfoil {"naca": "0012", "reynolds": 6e6}`, two `report.add`
and `run.start`: see [AI agents](../ai-agents.md).
