# Tutorial 1: A car in the wind tunnel, and the drag on each part

You will set up a car in a wind tunnel, run it, and read the drag of the whole car and of its
parts: the body, the wheels and the mirrors. About 45 minutes the first time, most of it the run.

**You need:** FluidCraft Studio, and an STL of a car in millimetres or metres (any model; a
simplified one runs fastest). The tutorial calls the file `car.stl`.

**The idea.** An STL file is a bag of triangles with no names. To ask "how much of the drag is
the wheels?" you first cut the car into named surfaces, then ask for a force report that gives
one value per surface. Everything else is an ordinary wind-tunnel case.

## 1. Start a case and import the car

1. **File > New case** (Ctrl+N). Pick a wind tunnel, **Air**, and a speed of 30 m/s. Leave the rest.
2. **Geometry > Import part** and pick `car.stl`. The dialog shows the size it makes in the unit it
   guessed: if the car comes out 4.5 mm long, change the unit to mm.
3. If the file holds each part as its own solid (body, wheels, mirrors), tick **One part per solid**.
   You get one part for each, with the names from the file, and can skip to step 3.

**You should see** the car in the Geometry view and, in the simulation tree, the part under
**Geometry > Parts**. Press **Run** now only to see what the advisor says: it will tell you
what is missing. Do not run yet.

## 2. Cut the car into surfaces

If the car is one part, open **Geometry > Parts > Car > Surfaces**. A single STL gives one surface.
The advisor says so under the part ("A part that is one surface") once a force report exists, and
offers the fix below.

1. Right-click the surface and pick **Split by angle…**. Start with 89° and press **Preview**: it
   counts the pieces. A car is typically a handful at 89°: a big body and a piece for each sharp-edged
   part.
2. If the wheels stay part of the body, lower the angle (try 60°, then 45°) and Preview again. If the body
   falls into dozens of slivers, raise it. Pick the angle where the wheels are separate pieces and
   the body is a few.
3. If a piece is several things that touch nothing (the four wheels), use **Split apart**: one
   surface for each piece that shares no edge with another.
4. Click a surface in the tree: it lights up in the 3D view. Rename it with F2: `Body`, `Wheel FL`,
   `Wheel FR`, … Pieces you do not care about can be combined (**Combine with**).

The surfaces are kept on the part and replayed if you import the file again.
*Agent commands:* `part.surface.preview`, `part.surface.split`, `part.surface.rename`, `part.surface.combine`.

## 3. The tunnel, the road and the walls

1. Under **Regions**, look at the **Tunnel** region. Its domain is sized from the car by default:
   about 5 car lengths behind and 2 in front. Leave it.
2. Select the inlet and check the speed: 30 m/s. The advisor will warn about a very short tunnel or one
   where the car blocks more than a few percent of the cross-section.
3. **The road moves.** On the tunnel's **Tunnel sides**, split them per surface, pick the −Z face
   (the floor) and press **Moving ground at the free-stream speed**. Without it the floor grows a
   boundary layer a road does not have, and the underbody flow is wrong.
4. The wheels should turn too: select each wheel surface's boundary and set **Wall moves** to
   *Rotates about an axis* with the axis through the wheel's centre along Y, at the rate
   that gives the road speed at the tyre (speed ÷ tyre radius, in rpm).
   Skip this for a first run: the drag changes a few percent but the numbers work.

## 4. Choose the solver and the mesh

1. **Physics**: leave **Steady**, k-ω SST. Turbulent flow at this speed is what this model is for.
2. **Mesh > Generate**. The automatic mesher makes cells around the car with prism layers on its
   walls. Look at the mesh scene: the cells should be small near the wheels and the underbody.
3. For a first run, set **Fidelity** to *Draft*. Draft is fast and rough: good for finding mistakes,
   not for numbers you will quote.

## 5. Ask for the drag, per part

1. Right-click **Reports > New report > Force**. Name it `Drag`, direction X (flow runs along +X).
2. In its panel, tick **Per surface**. The run then gives one value for each surface besides the total.
   (Without it you get the total only. The advisor reminds you: "Load on the whole body only".)
3. Add a **Force coefficient** report the same way. Its panel shows the reference area and where it
   comes from: the car's frontal area along X unless you set another.
4. Right-click the report and make a monitor plot of it so you can watch the drag settle.

## 6. Run and read

1. Press **Run**. The *Before you run* window shows the estimate and the advisor's remarks. Read
   them, then go on. Residuals, the drag and the coefficient update live.
2. A steady run stops when its residuals reach their limits. Check that the **Drag** curve is
   flat before you believe the number: the advisor's convergence check (*settled*) says so.
3. **Results > Report values** opens a table: the total drag, and under it each surface's drag and
   its share in %. On a road car the wheels often carry a good fifth to a third of the drag and the mirrors a few
   percent; yours will differ with the model.
4. Make a scene to see why: **Results > New scene > Scalar** with *Pressure coefficient* on the car's surfaces
   shows where the pressure pushes.

## 7. Make it a number you can trust

* Re-run with **Fidelity** *Standard*, then *Final*. A drag that moves more than a few percent between
  two fidelities is not converged in the mesh: the **Parameter study** (Study tab) runs the grids and
  gives an uncertainty.
* **Create HTML report** (Results) writes the setup, the plots and the advisor's remarks into one page.
* **Save as macro…** (Edit > History) keeps the commands that worked as a file, which **Play macro…**
  runs on another car.

## If it does not look right

| You see | Probably | Do |
|---|---|---|
| Drag 5× too high | Car in mm read as metres | Fix the unit on the part |
| Drag too low, flow under the car looks stuck | Fixed floor | Moving ground (step 3) |
| Wheels and body in one surface | Angle too high | Split by angle with a lower angle |
| Residuals do not fall | Mesh poor at sharp edges | **Mesh > Check**: look at the worst cells |
| Per-surface values add up to less than the total | Some surfaces are not in the report | The total includes every surface of the part |

## Do it with an AI agent

Give the agent the file and say: "Set up this car in a 30 m/s wind tunnel with a moving ground, split the
car into body, wheels and mirrors, and report drag per part." It uses the same commands as above,
and the advisor checks it as it goes. See [AI agents](../ai-agents.md).

---
*Status: written from the user guide and the command layer; screenshots to be added after a full run of this case in Studio.*
