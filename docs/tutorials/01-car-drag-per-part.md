<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Tutorial 1: A car in the wind tunnel, and the drag on each part

You will set up a car in a wind tunnel, run it, and read the drag on the whole car and on its
parts: the body, the wheels and the mirrors. About 30 minutes the first time, most of it the run.

**You need:** FluidCraft Studio and an STL file of a car, in metres or millimetres (any model; a
simplified one runs fastest). The tutorial calls the file `car.stl`. The pictures come from a simple
box-shaped test car with eight parts, so your numbers will be different.

**The idea.** An STL file is a bag of triangles. To ask "how much of the drag is the wheels?" you
first cut the car into named *surfaces*, then ask for a force report that gives one value for each
surface. Two things follow. The value for each surface needs the finite-volume solver, which a new
case starts with (step 3); the lattice Boltzmann solver gives only the total force. And a car needs
a road that moves with the wind (step 4). Everything else is an ordinary wind-tunnel case.

## 1. Start a case and import the car

1. **File > New case** (Ctrl+N; Studio asks first if you have unsaved changes). Pick **Wind
   tunnel**. Next to **Part** press **Browse…** and choose `car.stl`. Leave **Units** on *guess
   from the part's size* and read the **Size** under it: "4.2 × 1.7 × 1.4 m, if the file is in mm" is
   a car. If it comes out 4 500 m long, pick **mm** yourself. Set **Velocity** to 30 m/s, leave the
   fluid on **Air**, tick **Ground at the part's lowest point** (the car stands on the road) and
   press **Create**.
2. The unit can be changed later too: select **Geometry > Parts > Part** in the tree, whose panel
   has the **Size** and the **Units**.

**You should see** the car in the Geometry view and, in the tree, **Part (car.stl)** with
**Surfaces (N)** under it. If the file has each part as its own named solid (`solid Wheel_FL` and
so on) you already have N named surfaces and can go to step 3. If it is one solid you have one
surface, named after the solid (`surface` in some cases), and step 2 cuts it up.

## 2. Cut the car into surfaces

Click the surface under **Surfaces**. Its panel holds the cutting tools:

![The surface panel: Name, Split by angle with Preview, Split apart, Combine with](images/01-split-surface-panel.png)

* **Split apart** makes one surface for each piece that shares no edge with another. A car whose
  body, wheels and mirrors are separate shells falls apart into exactly those. **Start here.**
  The test car gives 8 surfaces.
* **Split by angle** cuts a surface where neighbouring triangles' normals differ by more than the
  angle (89° to start with). Press **Preview** first: it counts the pieces without changing
  anything ("Makes 36 surfaces"). Use it for what Split apart cannot separate, such as wheels that
  share edges with the body: lower the angle until the wheels are separate pieces, and raise it if
  the body falls into slivers. On the box-shaped test car 89° gives 36 pieces, one for each flat
  side, which is more than you want: Split apart is the right tool for that car.
* **Combine with** joins two surfaces into one, for pieces you do not care about.

Click a surface in the tree to see which piece it is: it is drawn in colour in the Geometry view.
Give it a name in **Name** and press **Rename** (or select it and press F2): `Body`, `Cabin`,
`Wheel_FL`, `Wheel_FR`, … A surface that is hidden behind the others (a wheel behind the body) is
not outlined in the view: orbit the view (left-drag) to the other side to find it. The pieces are
numbered in the order of the file.

![After Split apart: eight surfaces in the tree, the selected one drawn in colour](images/01-split-apart.png)

The cuts and names are kept on the part and replayed if you import the file again.
*Agent commands:* `part.surface.preview`, `part.surface.split`, `part.surface.rename`,
`part.surface.combine`.

## 3. Check the solver

1. In the tree open **Solvers** and click **Flow solver**. A new case has *Flow solver (finite
   volume, RANS)* with **Time** on *Steady*, which is what the value on each surface needs.
2. Set **Turbulence** to *k-ω SST*. FluidCraft may have chosen *k-ω SST + γ transition* ("Chosen
   by: FluidCraft (automatic)"). The automatic mesh then makes its first cell thin enough for it
   (y+ about 1, with up to 20 prism layers), which costs cells, and a car is a blunt body whose
   drag is set by separation, so plain k-ω SST is the cheaper and usual choice for it.
   "Chosen by" then reads *you (locked)*.

In a case on the lattice solver, the box above the tree says so once step 6 asks for a value for
each surface, and offers a button **Use the finite-volume solver**.

## 4. The tunnel, the road and the wheels

1. **Regions > Tunnel.** The domain is sized from the car: 6 part lengths behind it (+X), 2 to
   each side and a little more before it (−X), since an inlet close to a car raises its drag.
   **Ground at the part's lowest point** should be ticked: you ticked it in step 1, and if you did
   not, tick it now. Without it the floor of the tunnel is two car lengths below the car, and a
   moving road there does nothing for the wheels; the panel says so when the floor is far from
   the car.
2. **The road moves with the wind.** Right-click **Tunnel sides** in the tree and pick **Split by
   surface (4)**: you get Tunnel sides −Y, +Y, −Z and +Z. Select **Tunnel sides −Z** (the floor)
   and press **Moving ground at the free-stream speed**. The side becomes a wall that slides at
   the inlet speed (*Wall moves: Slides*, velocity 30 0 0 m/s). Press it after you have set the
   speed. Without a moving road the floor grows a boundary layer that a road does not have, and
   the flow under the car is wrong.

   ![Tunnel sides −Z as a wall that slides at 30 m/s](images/01-moving-ground.png)
3. **The wheels turn** (skip this for a first run: the case works with fixed wheels, but the drag
   will differ somewhat from a car whose wheels turn). Right-click **Part surface (wall)** and
   pick **Split by surface**, select a wheel's boundary and set **Wall moves** to *Rotates about
   an axis*. Give the **Axis origin** (the wheel's centre, X, Y and Z in metres), an **Axis
   direction** of `0 -1 0` (the bottom of the tyre then moves towards +X, like the road) and the
   **Rotation rate** in rpm: speed ÷ tyre radius × 9.55. At 30 m/s and a radius of 0.33 m that is
   868 rpm. Repeat for each wheel. (The run behind the pictures below had fixed wheels.)

## 5. The mesh

**Fidelity**, in the box above the tree and on the **Solve** tab, decides how fine the mesh is and
when the run stops. A new case has **Draft**: 54 000 cells for the test car, and a rough answer in a
minute or a few. **Standard** gave 181 000 cells, and **Final** has about four times as many. The list
says what each one costs on your computer. Stay on Draft until the set-up is right.

The sizes themselves are under **Meshes > Automated mesh**: a *Base size*, the cell size on the
surfaces and the prism layers on the walls. Press **Generate** on the **Mesh** tab to look at the
mesh before you run (Run makes it anyway), and **Check** to find the worst cells.

The advisor keeps a note that "the cells next to the wall are the wrong size for the wall
treatment" on the default mesh. For a first run read it as "this drag is a rough number": thinner
prism layers and a finer mesh are for the numbers you will quote (step 8).

## 6. Ask for the drag, per part

**Reports** already holds *Drag force*, *Drag coefficient*, *Lift force* and *Side force*.

1. Select **Drag force**. The direction is +X, the way the wind blows. Tick **Per surface**: the
   run then gives one value for each surface besides the total.

   ![The Drag force report with Per surface ticked](images/01-drag-per-surface.png)

   With no surface ticked the report takes **the whole part**: all of the car's own surfaces, and
   not the tunnel's walls, so the road is not counted as part of the car. (Release 0.11.0 still
   counted it: about 2 % of the drag here, and a lift force several times too large, because the
   road also carries the pressure from under the car. With that version type `Part/*` under
   **Surfaces** of each force report and press **Add**, which takes every surface of the part and
   nothing else.)
2. Do the same on **Drag coefficient**. Its panel shows the reference area it divides by: the car's
   frontal area along X (1.96 m² for the test car). The coefficient is the force divided by
   ½ρU² times that area.
3. The **Force monitor** plot under **Plots** has **Show each surface**: one line for each surface.

## 7. Run and read

1. Press **Run** (Solve tab, or Ctrl+R). FluidCraft makes the mesh, then iterates. The box above
   the tree says how far the mesh is, and then shows the drag so far. The bar at the bottom shows
   the iteration, seconds per iteration, memory and the longest it can still take. The plots and
   the scenes update as it goes.

   The run stops when the drag coefficient has stayed within 1 % over 100 iterations (0.5 % at
   Standard, 0.2 % at Final), when every residual is below 1e-5, or after 500 iterations at Draft
   and 2000 at Standard and Final. The lift has to have stopped rising or falling too. The test
   car at Standard settled after 415 iterations, which took about six minutes on four CPU threads.
2. When it ends, the box shows the drag coefficient and the force, and says whether they have
   settled. After a Draft, **Run at Standard** beside them runs the same case with cells half the
   size. That is the result to read on from here.
3. **Results > Values** opens a table: the total drag, and under it each surface's drag and its
   share in %. *At the end of the run* says whether each has settled; *Mean*, *Minimum* and
   *Maximum* are over the last quarter of the run.

   ![The Report values table: the total and each surface's value and share](images/01-report-values.png)
4. Look at the **Force monitor**: the total and each surface as lines. Check that the total has
   stopped moving before you believe the number. The first tenth of the run swings wildly, so the
   vertical axis leaves it out and the curves you care about fill the plot. Drag or zoom the plot
   to see the start or to look closer; a double-click gives the automatic range back. With more
   than four lines the names stand in a list beside the plot: click a name to hide its line, and
   the axis fits the lines that are left.

   ![The Force monitor with a line for each surface and their names beside it](images/01-force-per-surface.png)
5. **Results > New scene > Pressure** shows where the pressure pushes on the car.

A steady run on a blunt car often never settles into one state, because the wake sheds vortices.
The advisor then says so ("The flow never settles into one state …") and offers **Make the run
transient**: the run then follows the flow in time and the report gives its mean.

## 8. Make it a number you can trust

* Make the mesh finer and run again: **Fidelity** on **Final**, or **Meshes > Automated mesh** with
  a *Base size* of your own (Fidelity then reads *Custom*) and thinner prism layers. A drag that
  moves more than a few percent between two meshes is not converged in the mesh.
* **File > Create HTML report…** writes the setup, the plots and the advisor's remarks into one
  page.
* **Tools > Macro > Start recording** keeps what you do as a macro that **Play…** runs on another
  car. Or, afterwards, **Edit > History… > Journal > Save as macro…** keeps what you have already
  done.

## If it does not look right

| You see | Probably | Do |
|---|---|---|
| A car 4 500 m long in the view | Millimetres read as metres | Set **Units** on the part to mm |
| "…which the lattice Boltzmann solver does not give" in the Next box | A value for each surface asked of the lattice solver | Press **Use the finite-volume solver** (step 3) |
| Drag low and no flow under the car | The floor is far below, or does not move | **Ground at the part's lowest point** and **Moving ground** (step 4) |
| The wheels and the body are one surface | Wheels share edges with the body | Split by angle with a lower angle (step 2) |
| Residuals do not fall | Poor cells at sharp edges | **Mesh > Check**: look at the worst cells |
| The drag curve keeps wobbling | A steady run on a blunt body | **Make the run transient** (step 7) |
| The first iterations are not on the plot | The axis leaves out the first tenth of the run, where the numbers swing wildly | Drag or zoom the plot to see them; double-click gives the automatic range back (step 7) |

## Do it with an AI agent

Give the agent the file and say: "Set up this car in a 30 m/s wind tunnel with a moving ground, split the
car into body, wheels and mirrors, and report drag per part." It uses the same commands as above,
and the advisor checks it as it goes. See [AI agents](../ai-agents.md).
