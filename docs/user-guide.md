<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# FluidCraft user guide

**Start here.** New to FluidCraft? Do the [first run in 10 minutes](tutorials/00-first-run.md): it
needs no file of your own. Common questions are in the [FAQ](faq.md), and what FluidCraft cannot
do yet is in the [known limits](known-limits.md).

This guide covers FluidCraft Studio, the case file, the command line, the AI-agent (MCP) server
and the finite-volume meshes. For what FluidCraft is, its status and how to install it, see the
[README](../README.md); for the validation results, see [VALIDATION.md](../VALIDATION.md).

FluidCraft's core is a self-contained Rust library. It can also take parametric designs from
[SolidCraft](https://solidcraft.io), the open-source CAD program, through its
command-line tool (see [parts](parts.md)).

## FluidCraft Studio (desktop app)

![FluidCraft Studio after a run: the answer above the simulation tree, and a scene of the wake](images/studio-run-dark.png)

FluidCraft Studio is the desktop front end. The ribbon groups tools by task. The browser holds
the simulation tree with geometry, regions and boundaries, physics, meshes, solvers, stopping
criteria, reports, plots and scenes. Select a node to edit its properties. Scenes and plots open
as tabs.

Use the **Workspace** button at the start of the ribbon or **View > Workspace** to choose a layout.

* **Model** puts properties under the tree. Drag the divider to change their share of the panel.
* **Inspect** puts properties in a separate panel on the right. In windows narrower than 1100
  points they move under the tree until the window is wide again.
* **Focus** hides both panels. Choose another workspace to restore them, or use Ctrl+F to
  bring back the browser and search the tree. Picking in 3D keeps Focus. Editing an object,
  pasting objects or going to a report's properties brings the browser back.

Studio remembers the workspace between sessions. **View > Layout** still controls split views.

Start with **File > New case**, or a card on the start page: **Wind tunnel** for the flow around a
part, **Flow inside a part** for the flow through a pipe, a duct, a valve or a tank, **Wind on a
building**, **Wind comfort round buildings**, or **Cooling a hot part** ([Ready-made
starts](#ready-made-starts)). Pick the part (an STL, 3MF or STEP file), the speed and the few other
values it asks for, and press **Create**. The dialog shows how large the part becomes,
so a file in millimetres read as metres is seen before the case is made. Then pick a
[fidelity](#a-run-from-start-to-answer) and press **Run**. **Import part** (or a file dropped on the
window) adds parts later. It takes one or more STL,
3MF or STEP files at once: each starts in the unit FluidCraft guesses (mm for a part larger than
20 of the file's units, else m), which you change per file (m, cm, mm, µm, in, ft) while the
dialog shows the size it makes, and each becomes a part, or each solid of an STL file one with
*One part per solid*. A 3MF or STEP file carries its own unit. STEP files are read through SolidCraft: without it on your computer, save the part as STL or 3MF in your CAD program. One STL file takes the place of the case's part. The solver runs in the
background, and the flow field and the drag update live while it runs. Cases are
saved as small TOML files (`*.fluidcraft.toml`). The command-line tool runs lattice Boltzmann
cases from them (`fluidcraft run case.fluidcraft.toml`), so a case set up in the app can go to
a bigger machine. Finite-volume and density-based cases run in Studio or through the MCP server
(see [AI agents (MCP)](#ai-agents-mcp)).

### The ribbon

**Run** stays in the upper right corner and changes to **Stop** during a run.
Each ribbon tab groups the tools for one part of the work.

| Tab | What it holds |
|---|---|
| **Geometry** | Import part, show the geometry, new derived parts (plane, sphere, line, point, isosurface) |
| **Mesh** | Generate, import, check and clear a mesh |
| **Physics** | The models, materials, boundaries and initial conditions, field functions, units |
| **Solve** | Initialize, Step, Start over, Continue, Clear solution, Jobs; the Step count, **Fidelity** with the cells and the time it takes, and **Run on** GPU or CPU |
| **Results** | New scenes (section, pressure on the part, streamlines, vectors, vortices), the plots, the report values, the runs side by side, HTML report, export, animation, Render in Blender, saved states |
| **Study** | Parameter study, parameters, best practice, compare, versions, history |
| **Scene** | Split or one view, light or dark, the user guide and the keyboard shortcuts |

The dot on the first four tabs says how the case stands there: red for an error, orange for a
warning, green when there is neither. A greyed button says why when the mouse is on it. The row
above holds the menus, the case's name (a dot after it: unsaved changes), **Back** and **Forward**,
**Save**, **Undo**, **Redo** and **Search** (Ctrl+K).

Under the views, a track shows how far the latest run is, with a diamond for each saved state:
click one to look at it, **Live** to come back. **Output** opens the messages; while it is closed, the latest one stands in the status bar, and a new error opens them
by itself. Studio starts in light mode unless you have saved a theme. **View > Theme** also
offers dark mode and the computer's theme.

**Settings** (the cog at the top right, **File > Settings…** or Ctrl+,) holds every preference of
Studio in one window, a page per kind, with a search line: *Appearance* (theme, description
strip, Output panel), *3D views and mouse* (mouse style, layout, linked cameras), *Units* and
*Keyboard* (every shortcut). They are kept on this computer between sessions, not in the case;
only the units can be saved with a case, on the Units page.

### A run from start to answer

The box above the simulation tree follows a case from its set-up to its result. Before a run it
says what to do **Next**, how accurate the run will be and what that costs. Afterwards it says what
the run found and how far it has settled.

**Fidelity** trades run time for accuracy. It is in the box, on the **Solve** tab and in the
**Before you run** window, and sets both the grid and when the run stops:

| Fidelity | For | Finite volume, automated mesh | Lattice Boltzmann |
|---|---|---|---|
| **Draft** | a rough answer in minutes, to check the set-up | cells twice the Standard size; a steady run stops when the drag stays within 1 % over 100 iterations and the rest of the force within 4 %, after 500 at most | 16 cells across the part, 2 flow-throughs |
| **Standard** | a usable answer | a base size of a fifth of the part's length; within 0.5 % (the rest of the force 2 %), after 2000 at most | 32 cells across the part, 3 flow-throughs |
| **Final** | numbers you hand over, and which of two designs is better | cells half the Standard size; within 0.2 % (the rest of the force 0.8 %), after 2000 at most | 48 cells across the part, 4 flow-throughs |

The rest of the force is the lift and the side force. They may sway by that much; while one of them
keeps rising or falling, half as much is let through, so a run doesn't end with the lift still on its
way.

With the [fluid inside the parts](models/internal-flow.md) the Standard base size is a sixteenth of
the fluid's hydraulic diameter, and the pressure drop takes the drag's place: a steady run stops when
it has settled, and it is the answer in the box.

A finite-volume run in time takes as many flow-throughs as the lattice's. With a cell size (base,
surface, wake or minimum), cells or a run length of your own the fidelity reads *Custom*. Pick one
and the sizes are FluidCraft's again: with a surface cell size of your own all three would have the
same cells on the walls, and comparing them would tell you nothing. A size in percent of the base size
goes along by itself, and so do the settings you gave single surfaces. A block mesh or an imported mesh
has the cells it was given, so it has none, and a steady run on it goes on as long as at Final.
(STAR-CCM+: base size and stopping criteria; Fluent: mesh sizing and number of iterations.)

**What it costs** stands beside the fidelity: the cells, the time and the device, such as "about
221 k cells, 2 to 23 min on the CPU". The span is for a steady run that stops when its answer has
settled: from the first iteration at which that can be told to the most it may take. Once a run of
the case has settled on about as many cells, it is that run's iterations that count: "about 6 min
on the CPU, like run 2". The mouse on it shows the memory, the time of an iteration and what ends
the run. The speed is a rough figure until a run on this computer has measured it, and Studio
remembers what the runs measured. When a run could use the graphics card but stays on the CPU, it
says why: some models, such as the γ transition model, do not run there yet. On an imported mesh,
which has no fidelity, the cost stands there alone. When a run takes more memory than the computer
has left, it says so before it starts, with a button for a fidelity that fits; one that takes far
more than there is does not start.

**While it runs** the box shows the drag so far. A finite-volume run without an up-to-date mesh
makes one first, and the box says how far that has come. **Stop** works then too. The mesh stays in
memory, so the next run of the same mesh starts at once.

**The answer** is there when the run ends: the drag coefficient and the drag force, and whether
to trust that they have settled ("Settled: it moved by 0.5 % over the last fifth of the run"). A run
that you stop early has to have stood still for its last 100 iterations to be called that, and so has
a long one that ended by itself. For a part that makes heat, ask for how hot it gets: right-click it
under *Solids* and pick **Report its highest temperature**. That comes first then, with how far it is
over the flow that comes in and what that makes for each watt, as a heat sink's data sheet gives it,
and the run goes on until it has settled. Each report also has its latest value after its name in the
tree. Click the numbers for the **Report values** table, whose *At the end of the run* column
says the same for every report. When the forces still changed at the end, the box says to run longer,
with a button that goes on from there (**Run 200 more iterations**). After a Draft, **Run at Standard**
runs the same case with cells half the size, and says what that costs. When a run fails, the box says
why, with a button for the change to try when there is one.

**When the answer is not to be used.** A run can come to its end with a flow that is wrong somewhere,
most often in cells that are too coarse or too thin for it round a sharp edge. The solver finds that
out where the flow holds far more energy than what drives it, which no steady flow can. The box then
says **Do not use this answer** in red under the numbers, however still they stand, and the advice says
where in the flow it is. The way out is a finer fidelity, or finer cells there. It says so too when the
flow as a whole leaves with more energy than it came in with, such as water that gains pressure in a pipe
with no pump in it: cells of two sizes across a passage can do that, so give *Base size* and *Surface size*
the same value there, or leave both to FluidCraft. Other runs are not compared with such a run, and a
parameter study leaves its values out.

**Beside the run before it.** After the next run the box also says how far each number is from the last
one, and what you changed in between ("Speed 10 → 20 m/s"), so that you see what the change did. It
names a newer version of FluidCraft too, since the same case can answer a little differently in it. When
you change the set-up after a run, the box says what is different now, and whether an earlier run had
just that set-up.

**Which of two designs is better.** Run both at **Final** before you pick one; the box says so where a run
is beside another design's. Larger cells can turn two designs round. In a wind tunnel a simple car has a fifth
less drag with a slant of 12.5° at its back than with one of 25°. At Standard it has 6 % more here, and at
Final 11 % less ([the Ahmed body](../validation/fv-ahmed-body/README.md)).

**How far the mesh decides it.** A Draft and a Standard run of the same set-up differ only in their
cells, so what the answer moved by between them says how far a finer mesh may still move it. The box
says that after the second fidelity ("A finer mesh may still move it by about 4 %"), and more surely
after the third. With three of them the case can reach *Verified* on the
[validity ladder](#best-practice-and-the-validity-ladder). The order does not matter: when an earlier
run had finer cells, the box says what that one gave.

**Run after a run.** After a run you stopped, **Run** goes on where it stopped. After one that ended by
itself Studio asks what you want: the same case at the next fidelity, more iterations, or to start
over. In a case you open again **Run** starts afresh, and **Continue** on the **Solve** tab goes on
from where the last run left off, as a run of its own. It has the curves and the values of that run
too, from the start of the flow, so what it answers is judged over all of it. After a change of the
part, the flow, the models or the mesh its curves begin where it went on: that is another flow. A run
that was cut off, by a power cut say, goes on in the same way from the last state it saved. It saves
one every 15 minutes and when it ends.

### The runs side by side

**Results > Runs** is a table of the case's runs, the newest first: what each of them answered, how far
that is from the run before it, and what was changed since. Click one to see more of it:

* **Show its flow** puts the flow it ended with in the scenes, until you close it or run again.
* **Use its set-up** gives the case the part, the physics, the mesh and the solver settings of that run.
  Your scenes, plots and reports stay, and Undo brings back what you had.
* **Compare the others with it** measures every run against this one, to hold several versions of a part
  against the first.
* **Open its folder** opens its files.

**Columns** picks the reports the table shows. At first they are those of the answer; tick any other
report of the case to see it for every run. When you add a report after the runs, or move a point, the
table says so, and a button beside it reads the report from the flow that each run ended with, without
a new run. What was read stays with the run for the next time you open the case. A dash stands where
that flow does not tell: for a mean over the run, and in a run whose flow swings or goes in time.

**Copy** takes the table to a spreadsheet. The runs of a case go with it when it is saved, and stay
with it when its file is renamed or its folder is moved or copied. Agents have `results_list`, with
`reports` for more than the answer, and `version_restore` with `run 3`.

### A parameter study

**Study > Parameter study** runs the case for several values of one thing or more: the speed (or the
flow, where an inlet gives how much comes in), the heat that a hot part makes, where the wind comes
from, the angle of attack of a wing section, the angle or the size of a part, a boundary's number, a
cell size, a fidelity, or several files of the same part. Pick what to vary and type the values:
`5, 10, 20`, or `10..30 step 5` for one every 5 from 10 to 30 (`0..30 / 4` is four of them, evenly
apart). They are in the unit that stands beside them, the one you [prefer](#preferred-units);
`5, 10, 20 kn` gives another. Before any of them starts the tab says how many runs that makes, how
many of them the case has already, what the rest take, and which of them does not fit in the
computer's memory.

When a run is done its answer is in the table and on the chart, and the lowest and the highest value
are named. A study that turns the part or changes its size shows the force first, since each run then
divides its coefficient by another area. A study of several designs of a part finds the best of them
[at Final](#a-run-from-start-to-answer). A value with a star still changed when its run ended, so it is
not final: **Run it twice as long** under the table lets those runs go on to twice the iterations and
keeps the others. Each run of a study is one of the case's own: it is in the **Runs** tab with the
others, with its flow and its set-up a click away. **Stop** leaves what there is, and **Run the study**
makes the rest later. The run that was stopped goes on from where it was, and so does one that was cut
off with the program, from the last state it saved. The values are of the case as it was when the
study ran. When you change something else in it afterwards, the tab says what, until you run the study
again. A result that you think of later, such as the force on one surface or the pressure between two,
needs no new runs: add the report to the case and press **Add it to the table**. A steady run saves the
flow it ended with, and the value is read from that. **Read it again** does the same for a report that
you moved to another point, or whose formula you changed. What a run saves holds no mean over the run,
and not the value of a flow that swings or goes in time. For those the button says how many runs it
makes again. **Write a report…** puts the table and the charts on a page that opens in any browser.

![The Study tab after a house was tried with the wind from five directions: what to vary and the values, the chart of the drag force, and the table of all the answers](images/studio-study-dark.png)

### Ready-made starts

A new case begins with one of these. Each asks for a few physical values and sets up the rest: the
domain, the boundaries, the models, the grid, what ends the run, the reports and a picture. All of it
can be changed afterwards.

| Start | You give | The answer |
|---|---|---|
| **Wind tunnel** | the part, the speed, the fluid, and whether it stands on the ground | the drag and the other forces |
| **Flow inside a part** | the part, the speed at the inlet or how much flows through it (`120 L/min`, `2 kg/s`), the fluid | the pressure drop, and how the flow divides where it has several ways out ([Internal flow](models/internal-flow.md)) |
| **Wind on a building** | the building, the wind, where it comes from, the terrain | the forces, the moment that tips it over, the highest pressure and the strongest suction on its walls |
| **Wind comfort round buildings** | the buildings, from a map or a model, the terrain, a file of measured wind | how often it blows too hard for people on foot ([Wind comfort](models/wind-comfort.md)) |
| **Cooling a hot part** | the part, its material, the heat it makes, the speed (0 where nothing blows) and the temperature of the air or water | how hot the part gets |

#### Wind on a building

For a building, a group of buildings, a mast or anything else that stands on the ground, drawn with its
height along Z. An STL file larger than 1000 units is taken to be in millimetres, else in metres.

* **Wind speed** is the wind 10 m above the ground where the building stands. A weather station and a
  building code give the wind over open land. At the same height it is about three quarters of that in
  a suburb and about half in a town centre.
* **Wind from** is where the wind comes from, with north along the drawing's +Y and east along its +X.
  The building is turned so that the wind runs along +X, the way of the tunnel. *Wind from* on the
  inlet of the finished case turns it again for another direction, with everything that stands beside
  it, and makes the room around it fit.
* **Terrain** is the land the wind comes in over, from the open sea to a town centre. The rougher it is,
  the slower the wind near the ground ([the roughness lengths](models/wind-comfort.md#the-tunnel-round-the-buildings)).

The case gets the ground as a rough wall under the building, a wind at the inlet that follows the
logarithmic law of that ground and fills the whole room when the run starts, and the room that the
guidelines ask for: 5 building heights before the building, to its sides and over it, and 15 behind
it (COST Action 732, Franke et al. 2007), with more to the sides where the building would fill over
3 % of the wind's way.

Several buildings in one file are one surface, and the forces are those on all of them together.
*Best practice* (under **Study**) then offers **Split apart**, which gives each building a surface of its
own, and after that the load on each of them besides the total.

The run gives the mean wind and what it does. **Gusts are not in it**: the wind load of a design code
has them on top, and this does not replace that. The cells near the ground are also too large for the
wind that people feel at walking height. That is what the start *Wind comfort round buildings* is for,
also with the buildings of a map file.

**The worst wind is often not the one onto the widest wall**, so try several directions: **Study >
Parameter study** starts with *Wind from* the four sides of the building. Type others in degrees or by
name (`north, north-east`), or `0..315 step 45` for every 45°. Each direction is a run of its own, and under
the chart stands which of them gives the lowest and the highest value of the force, the moment or the
pressure you look at. Trees, screens and [mesh zones](#meshes-for-the-finite-volume-solver) turn with
the building.

#### Cooling a hot part

For a part that makes heat in a stream of air or water, or where nothing blows: a heat sink with its
chip, a motor, a lamp.
An STL file larger than 3 units is taken to be in millimetres, else in metres.
The part conducts its heat to its surface, and the flow carries it away
([Conjugate heat transfer](models/conjugate-heat-transfer.md)). The answer is the highest temperature
of the part, and a steady run goes on until that has settled, also when the drag did so long before.
How closely it has settled is a share of how far the temperature has gone from the one the air came
with, so a part 30 °C above the air is within 0.3 °C at Draft.

* The stream goes along X. The fins of a heat sink should stand along it too: across it, little of the
  air gets in between them. FluidCraft says so before the run, with a button that turns the part a
  quarter round. A heat sink with 12 fins and 20 W was 17.7 °C warmer than the air one way, and
  10.5 °C the other.
* The heat is spread evenly over the part. When a chip sits on a heat sink, import both, give the chip
  its heat under *Solids*, and add the heat sink there as a solid without any.
* How much air the part needs, or how much heat it can take: a [parameter study](#a-parameter-study)
  varies the speed of the air and the heat that the part makes, and its chart shows where the part
  gets too hot.
* The heat that the part radiates is left out, so the answer is too high. The advice says by how much
  once that is worth knowing: a small block with 20 W in air at 3 m/s was at 405 °C, and painted black it
  would have been at about 290 °C. Bare metal radiates little.
* **Where nothing blows, give 0 as the speed.** The part's own warmth then sets the air in motion: it
  comes in from rest through the sides and the floor of the box, rises past the part and leaves through
  the top, and the run shows how warm it is there. A plate of 15 × 15 cm and 10 W got to 57 °C in a room
  at 20 °C. Height is along Z: turn the part when it should stand another way. In a case of your own,
  right-click the region > **Let the air stand still**, and switch **Heat** and **Buoyancy (warm fluid rises)** on
  ([Where nothing blows](models/conjugate-heat-transfer.md#where-nothing-blows)). Here the heat that the
  part radiates counts most: painted black, that plate would be at about 37 °C.
* In a slow stream, such as a draught, warm air rises by itself too, and the run leaves that out until
  you switch **Buoyancy** on. The advice says so when it counts, with a button that does it.

### The simulation tree

Every object of a case is a node in the tree, and you right-click a folder or a node for what
you can do with it:

| Right-click | What you get |
|---|---|
| **Parts** (under Geometry) | Import part (STL, 3MF or STEP files), or add parts: a box, sphere or cylinder, an STL, 3MF or STEP file, or a parametric [SolidCraft](parts.md) design. A part's panel sets its sizes or design parameters, its file's unit (m, cm, mm, µm, in, ft; also for the case's one STL part in a case of the setup tree made from the wind tunnel) and where it sits, and lists its named surfaces, and sets its **Feature angle** (automatic 30°: the angle between neighbouring triangles above which an edge is a sharp edge; pick the part to see these feature curves in the Geometry view; `part.feature_curves` lists them). Under a part, the **Surfaces** folder lists each surface; right-click one: **Rename** (F2), **Split by angle…** (cut where neighbouring triangles bend by more than an angle, 89° to start with, or the part's feature angle; **Preview** counts the surfaces it would make), **Split apart** (one surface for each piece that touches no other) and **Combine with**. These are kept on the part and replayed when its file is imported again; boundaries, bodies and reports on a surface follow (`part.surface.rename`, `part.surface.split`, `part.surface.combine`). Where it sits: scaled, then turned about X, then Y, then Z, then moved along X, Y and Z, as the panel says; **Turn about** picks the part's centre (what a new part takes: it turns in place) or the origin of its file or shape (what a part saved before keeps), and **90° about X**, **Y** or **Z** turns it a quarter through that point after the turns it has. The case's one STL part has the same placement, also in a case of the setup tree made from the wind tunnel: placed, it becomes a part of its own. A lifeboat's hull stays where its file puts it, as its body's mass properties are given in the file's coordinates. On a part: vary one of its values in a parameter study |
| **Materials** | New material, or *Add from library…* (right-click the folder: a search over about twenty fluids with their temperature and source, the built-in materials and your own; *Save to library* on a material keeps it for later cases, in `materials.json` in your config folder). Its panel sets the density and viscosity (or a non-Newtonian law); with heat in the physics, a *Method* per property (constant, Sutherland's law, polynomial in T, table in T) makes it follow the temperature. The wind tunnel's fluid is its physics' material: change it and both solvers, the Reynolds number and the report follow |
| **Physics** | New physics. Its panel picks the material (one fluid, or a liquid and a gas with a free surface) and the models: steady or transient, turbulence, gravity and initial conditions (a uniform velocity, *From the inlets*, *Expressions of x, y, z* or calm water, with an initial pressure and turbulence; see [Initial conditions](#initial-conditions); a region's panel gives it a start of its own). A lattice Boltzmann run takes the material and the start of the flow from here; its own settings (collision model, cells) are on the lattice mesh and the solver |
| **Regions** | Right-click Regions > **New region** (the first region's physics, an automatic domain, its six sides one no-slip wall boundary, *Domain sides*, to change or split), or **Assign parts to a region…**. Right-click a part under Geometry > Parts > **Assign to region…**: tick the parts, pick an existing region or name a new one, and get one boundary for each surface (named after the part and the surface) or one for all; the surfaces leave the boundaries they were in and keep their conditions (else they are no-slip walls), in one undo step. The solvers run the first region only, so far. A region's panel picks the physics, lists its parts and sets the domain: the free length from the parts towards each side (−X, +X, −Y, +Y, −Z, +Z) in part lengths (the largest size of the parts' box; a length typed, `3 m`, is converted to them) or metres, and *Ground at the part's lowest point* (the wind tunnel of New case offers it too: tick it for a car or a building that stands on the ground, leave it off for a ball or a wing that floats in the tunnel; the panel says so when the floor is far from the part). Until you set it the domain is automatic: the finite-volume mesh takes 2 part lengths towards −X, 6 towards +X and 2 to the other sides, the lattice Boltzmann tunnel 2 frontal sizes towards −X, 5 towards +X and 1.5 to the other sides. *Ground* on an automatic domain moves only its floor to the part: the other sides stay each solver's own. A domain you set is both solvers'. **Let the air stand still** in a region's menu is for a warm part, a fire or a leak where nothing blows ([Where nothing blows](models/conjugate-heat-transfer.md#where-nothing-blows)). **Where the fluid is** set to *Inside the parts* leaves the box and puts the fluid in the hollows of the parts instead (a pipe, a valve, a tank): their openings get lids, one becomes the inlet and the others outlets, and the panel lists them with the volume, wall area and hydraulic diameter of the fluid. See [Internal flow](models/internal-flow.md) |
| **Boundaries** (under Regions) | New boundary of any type. On a boundary: **Type** (wall, slip wall, velocity inlet, pressure outlet, symmetry plane, …; a type the region's physics cannot use is greyed out, with the reason; the boundary keeps its name and surfaces and starts from values that suit: those it had when it last was that type, else for an inlet the speed and direction of another inlet of the region, the physics' initial velocity or the tunnel's speed, coming in through the sides it covers; an inlet into a part keeps its flow, so a speed becomes the volume or the mass each second that it brings, and the other way round; the status bar says where they came from), **Type of one surface** (that surface gets a boundary of its own, of the type you pick, and the others stay as they are: one opening of a part, one side of the tunnel), **Split by surface** (one boundary per side of the tunnel or part surface, each with the same settings, to set them one by one), **Combine with** another boundary, **Copy conditions to…** the boundaries you tick in its dialog (they get its type and values, heat and roughness too, and keep their names and surfaces; one undo step), rename, duplicate, delete. Its panel sets its values (an inlet's velocity, an outlet's pressure, heat) and the surfaces it covers. An inlet's *Velocity given as* is its speed and direction (buttons +X to −Z, or the angle of attack about Y and the yaw angle about Z, which write the direction; on a 2D mesh the angle of attack is about Z, from +X towards +Y), its X, Y and Z components, or its speed normal to the boundary, into the domain at each face; the 3D view shows the sides of the tunnel it covers. The sides of a wind tunnel are walls, which turn a flow that comes in at an angle back along them: the case check warns, with a button that turns the part instead. Other inlet types: **Mass flow inlet** (kg/s) and **Volume flow inlet** (m³/s), one uniform velocity from the flow rate and the inlet's area, normal to the boundary or along a direction you give (the panel of an inlet into a part says what speed the flow makes, and under a speed what flow that is); **Total-pressure inlet** (total pressure, gauge, with an optional total temperature), where the flow takes the speed the pressure drives and comes in square to the inlet's faces. Every inlet, and a free stream, has the turbulence that comes in with the flow: an intensity, and a viscosity ratio or a length scale (1 % and 10 unless you set them). At an inlet with a flow rate or a total pressure the third number says *found by the run*, as it goes with the speed there. A velocity inlet can also take its velocity **Profile from file** (a CSV with a header row `x,y,z,u,v,w`; nearest point or inverse distance; a missing or malformed file is an error in the case check), or a **Profile from a table** of the case (Tools > Tables: a file table, or an extracted one, so an outlet's velocities can be mapped onto an inlet): you pick its X, Y and Z columns and the three velocity columns (`boundary_profile {region, name, profile: {table: {name, x, y, z, value: [u, v, w]}, method}}`). A velocity inlet's panel has a **Profile from table** row (shown when the case has a table) with the table and its X, Y, Z and velocity X, Y, Z columns. A temperature wall's temperature (`boundary_temperature_profile`, one value column) and a velocity inlet's turbulence (`boundary_turbulence_profile`: the intensity, or k and omega or epsilon) take a profile from a table the same way; each face takes the value of the nearest point or the inverse-distance mean of the four nearest. A table or column that is missing, or a table without rows, is refused with the reason. The flow-rate and total-pressure inlets run in the finite-volume solvers (the density-based solver takes the total-pressure inlet only), not in the lattice Boltzmann solver. A pressure outlet also has **Backflow** (*Normal* lets in flow that comes back, as the plain outlet does; *Prevent* closes the faces where the flow would come in, for a wake or recirculation that reaches a short tunnel's outlet: they are walls that the flow slides along until the pressure inside is above the outlet's) and an optional **Target mass flow** (kg/s, for an outlet that shares the inflow with others: its pressure is adjusted every iteration until the flow reaches the target, and the run log gives the adjusted pressure and the faces the flow comes back in through). A **Flow-split outlet** (outflow) has no pressure: it takes its **Flow split**, a fraction of everything that comes in, with zero-gradient velocity; the splits of several outflows must add up to 1, and an outflow is not mixed with a pressure outlet (the case check warns, as STAR-CCM+ and Fluent do). Flow-split outlets run in the finite-volume solver; the density-based solver treats them as an outflow, the lattice Boltzmann solver does not have them. With a free surface a velocity inlet has an **Inlet water level**, water below it and air above ([A stream with a free surface](#a-stream-with-a-free-surface)). Both solvers run the boundaries as they are set up; the tunnel's speed is its inlet's, or what a flow rate makes of it. A part's surface or a side of the domain that no boundary takes is a no-slip wall in both solvers: the case check names such sides (−X to +Z) with a fix that adds them to the boundary of the region's other walls, or else makes them slip walls |
| **Moving walls and moving ground** | A no-slip wall's panel has **Wall moves**: *Fixed* (the default), *Slides* (a belt, the lid of a cavity, a moving ground: a velocity X, Y and Z in m/s), *Rotates about an axis* (a rate in rpm, the axis origin and direction; a shaft or a rotating cylinder, see [Rotating zones and turning walls](models/rotating-frames.md)) or *Rotates with a rotating zone*. Only the part of a sliding velocity along the wall counts: on each face the part through the wall is dropped, so the wall is no inlet. The fluid sticks to the wall and is dragged with it; the wall treatment reads the velocity relative to the wall. For a **moving ground**, split *Tunnel sides* per surface and press **Moving ground at the free-stream speed** on the −Z face: it becomes a no-slip wall that slides at the inlet's velocity (the road under a car; a ground at rest grows a boundary layer a road does not have). `boundary.motion` sets it for agents. Both the finite-volume solvers (the density-based one slides flat walls; it does not turn them yet) and the lattice Boltzmann solver do it. A wall that rotates with a zone needs the finite volumes: a lattice has no such zones, and the case check says so, with a fix. A **slip wall** is not a mirror: for the flow both give no flow through and no shear, but for heat and passive scalars a slip wall is a wall (adiabatic without a condition, and it takes a temperature, a flux or a scalar value) while a symmetry plane is a mirror that nothing crosses (a heat condition on it is ignored, and the check says so). |
| **Meshes** | New lattice (LBM), or for the finite-volume solver an automated mesh, a block mesh (an empty box, without the parts) or an imported Gmsh/OpenFOAM mesh. Each mesh shows its cells after its name ("· 1.24 M cells", in grey "about 1.2 M cells" before it is generated) and a warning sign when its generated mesh is out of date (hover: what changed). On a mesh: use it for the solver, **Generate mesh**, **Clear generated mesh**, show it in a new scene, export it for ParaView or OpenFOAM; on an automated mesh, **New surface control** (its **Surface controls** folder lists them). The **Mesh** menu has the same for the selected mesh (or the solver's) |
| **Solvers** | Switch solver (LBM TRT, LBM cumulant, finite-volume RANS steady or transient, finite-volume density based for supersonic flow), pick its mesh, run on GPU or CPU |
| **Stopping criteria** | Physical time, flow-throughs, maximum steps, wall-clock time, "report converged" (the report varies less than a tolerance over a window; a steady run that is to stop on the drag waits until the lift and the side force stand still too), a report below or above a value, its standard deviation over its last samples, its relative change from sample to sample (as STAR-CCM+'s Minimum, Maximum and Standard Deviation criteria and Fluent's convergence conditions, each checked from an iteration or time on; a report's right-click menu adds them on that report, under *More stopping criteria*), or residuals below a limit. Each can be switched off (the folder's menu has *Enable all* and *Disable all*), and combined with *or* (any one stops the run) or *and* (all together); while a case runs the tree ticks (✓) each criterion it meets. Steady finite-volume runs count iterations: they get *Residual limit* (every residual below 1e-5) and *Maximum steps* (2000) when you pick the solver, do not use physical-time or flow-through criteria (the tree shows them as *not used*), and stop after 2000 iterations when nothing limits them. *Stop when converged* judges a steady run's report over iterations (by default within 0.2 % over 100 iterations, from iteration 200) and a report of a run in time over half a flow-through, from the end of the first one; its panel says what the window counts, and the case check warns when the window holds fewer than 10 samples (a finite-volume run samples every iteration or time step). Finite-volume runs in time get *Maximum inner iterations* (20) and *Inner residuals below* (1e-5): each time step is iterated until its residuals are below the limit or it has taken the maximum, then the run goes on to the next one. They end time steps, not the run; without an inner residual limit every time step takes the maximum |
| **Reports** | Force or force coefficient along any direction, moment or moment coefficient about any axis, point probes, the frontal area of the part along X, Y or Z (from the geometry, no run needed), **Surface statistic** (the area average, mass flow average, integral, minimum, maximum, standard deviation or uniformity index of a field, or the mass flow, volume flow or area, over the boundaries and derived parts you tick; mass flows are positive out of the fluid, so an inlet's is negative, and through a plane along its normal) and **Pressure drop** (the total or static pressure averaged over the inlets, or boundaries you pick, minus that over the outlets, by mass flow or by area). Surface statistics and pressure drops need the finite-volume solver, which computes them at every sample from its values on the boundary faces; a run keeps them in `reports.csv`. A **Statistic** report (right-click a report > **Create statistic**, or New report > Statistic) is the mean, standard deviation, minimum, maximum, RMS or sum of another report's values over a window of samples (all of them, the last N samples, the last T seconds, or from a step or a time on): at every sample the statistic of the window that ends there, so it plots as a running mean beside the report and can stop a run. **Average over** in any report's panel makes its own values a running mean over such a window (Fluent: Average Over). An **Expression** report works a value out at every sample from other reports and the parameters, `${Lift force} / ${Drag force}` or `${Pressure drop} / (0.5 * rho * U_inf^2)` (the parameters' language, with the sample's `Time` and `Step`); its unit follows from what it uses, and its box completes report and parameter names with Tab. A force or moment report is on the whole part, or on named surfaces you tick in its panel (both solvers). A report added or changed after a finite-volume run has its value at once, from the flow the run ended with, also when you have opened the case again since. One added or changed while a run goes is sampled from the run's next sample on (its curves start there; its panel says "starts at the next sample" until then), and so is one added after a lattice run, when that goes on; what the running solver cannot take as it goes (a force on named surfaces in a lattice run that started without any) says "takes effect when the run restarts or resumes". A report follows the derived part and the field function it is taken on: move a plane, and the report has the flow through it where it is now, without its values from where it was. Undo brings those back. A coefficient's panel shows the reference area it divides by and where it comes from, and sets the reference area, length, speed and density. Every report has a **Display unit** (kN, kN m, bar, km/h, cm², …): its values are shown, plotted and exported in it, and kept in SI. On the folder: **Show values** (or double-click it) opens the Report values tab. On a report: **Show value** (prints "Drag force = 12.31 N (run 3, step 4000)" to the Output panel), make a monitor plot of it, stop when it has converged, add it to a plot. **Probe** reports take any field (built-in, derived or a field function) at a point or on a point derived part, any number of them; New report > Point probe > **Probe set from file…** makes one per row of an x, y, z file. A **Volume** report is the volume or mass average or integral, the minimum, maximum, volume or mass of a field over the cells of regions and box, sphere, cylinder or threshold derived parts. A force or moment report's **Part of the force** is the total, the pressure's share or the wall shear's, **Centre of pressure** gives where on a plane (X, Y or Z) the force acts, and **Per surface** adds a value for each surface under the report ("Drag force: Hull/Deck"). **System** reports record the number of cells, the time of a step, the elapsed time, the memory and the million cell updates per second. These are computed by the finite-volume solver (the lattice solver gives the total force and the system reports) |
| **Plots** | Monitor plots of any set of reports, against time or step (a steady run's against the iteration: it has no time). A report in another unit than the first (a coefficient beside a force) gets a second axis. The plot's panel sets its title, its axes (title, log scale, locked range, reversed, number format; a sliding window on the horizontal one) and each series' line (axis, colour, width, dashed, markers, shown). The residual plot has one curve per equation the solver solves: continuity and X/Y/Z momentum, and on the finite-volume solver pressure, the turbulence model's variables (`k`, `omega`, `epsilon`, `nu_tilde`, `intermittency`), energy and passive scalars; it draws a steady run's residual limits as dashed lines. Its *Normalisation* (STAR-CCM+'s Normalization of a residual monitor, Fluent's Normalize) is *Solver* (the default: as the solver scales each residual, the finite-volume solver by the size of the equation's terms, the lattice Boltzmann solver by its largest of the first 5 measurements), *First 5 iterations* (each divided by its largest value over the run's first 5 iterations, so every curve starts at about 1) or *Off* (as the solver measures them: the lattice Boltzmann solver's root-mean-square change per step; the finite-volume solver's are scaled already). A steady run's *Residual limit* reads the residuals as the case's residual plot (the first, if there are several) shows them, also while it runs, and so does the iteration table: the numbers you see are the numbers that stop the run. *Inner residuals below* reads them as the solver scales them. A click on a name in a plot's legend hides or shows its curve; with five curves or more the legend is a list beside the plot, and a curve you hide leaves the axis. There are ten colours, so an eleventh curve has the colour of the first and is dashed. A plot's vertical axis fits the curves without the first tenth of the run (the start-up, whose first iterations are far from the rest); drag or zoom the plot to see them, and a double-click gives the automatic axis back. An **XY plot** (right-click a line probe > **Plot along line**, or New plot > XY plot; STAR-CCM+: XY Plot, Fluent: Solution XY Plot) draws fields on line probes, section planes and other derived surfaces, and boundaries, against the distance along the line or X, Y or Z: a series for each field on each part, points on a surface being its vertices in order along the axis (a surface plotted against distance is plotted against X). Its panel ticks the parts, the fields and the horizontal axis, and the saved steps of the run to draw a series each (none: the flow as it is, or in a case opened again its latest saved fields). A **Histogram** plot (New plot > Histogram) sorts a field's values into bins and draws them as steps: the cells of regions and box, sphere, cylinder or threshold derived parts (count or volume), or the faces of boundaries and surfaces (count, area or mass flow); its panel sets the field, the parts, the bins, the range, the weighting and Cumulative, and it reads the flow as it is or a saved step of a run. A plot of reports has **Sample every** (every Nth sample or so many seconds), **Start at**, **Show running mean** (each report's mean over a window as a dashed line in its colour) and **Show each surface**; a long run's curves keep about 2000 points, the lowest and highest of each stretch. The residual plot's panel ticks the **Equations** it draws |
| **Frames** | Named coordinate systems, Cartesian (*New Cartesian frame*) or cylindrical (*New cylindrical frame*: radius, angle from X and height about its Z axis; vectors as radial, tangential and axial components). A frame's panel sets its kind, what it moves with, its origin and its X and Z axes. A velocity inlet's **Direction in frame** and a wind tunnel part's placement can name a frame (Lab, the global axes, is the default): the views, the sizes, the mesh and the run have the part where the frame puts it, and the directions turned into global X, Y and Z (for a cylindrical frame at its X axis, where the angle is 0). Moving the frame moves the part, and renaming a frame renames it where it is used. Field pickers offer the components of each vector field in each frame |
| **Field functions** | Fields made from others by an expression, such as `mag($Velocity) / 20`: New, Open editor (Tools > Field functions), Copy expression, Import and Export field functions (TOML files, to take them to another case). A function's panel sets its expression and unit, says what it gives and lists what uses it (**Used by**: scenes, derived parts, other functions); one in use cannot be deleted |
| **Scenes** | Geometry, velocity on the horizontal or vertical mid-plane, a mesh, and field scenes: sections, part surfaces, isosurfaces, streamlines, vector arrows, threshold cells and probes, coloured by any field of the solution (solver fields, derived fields such as vorticity, Q-criterion and pressure coefficient, or field functions you write under Tools > Field functions). **Derived parts** (planes, spheres, boxes, cylinders, STL surfaces, isosurfaces, thresholds, line and point probes) are made once in the tree and used by any scene: scalars and arrows on them, streamlines seeded from them, and constrained streamlines along walls (an oil-film picture) or along a derived part; a line probe plots any field along it. A **3D model** from an OBJ or STL file can be drawn over any field scene for show (Add… > 3D model from a file): it keeps its own colours and takes no part in the simulation. They show live while a case runs and the last saved fields when a case opens. Built-in derived fields also include the total pressure coefficient, the skin friction coefficient (the wall shear stress over ½ ρ U², in the cells next to the walls), the distance of each cell from the X, Y or Z axis and the step number |
| **Tools > Parameters** | New parameter: a named value with a unit that numbers of the case follow (see [Parameters and expressions](#parameters-and-expressions)) |

Every node's menu has the same order: its default action (**Open** for a plot or a scene,
**Edit** for the rest, in bold), **New …**, **Rename** (F2), **Duplicate** (Ctrl+D), **Copy**
(Ctrl+C), **Paste** (Ctrl+V), **Paste values** (Ctrl+Shift+V, for what takes the settings of another object of its kind), **Delete** (Del), what is special to the node, and **What is
this?** (F1). What a node cannot do stays in its menu, greyed, with the reason when you hover it
(*Built-in material: duplicate it to change it*); its key says the reason in the status bar. A copy of an object of the case or of the setup is put right after the original, named *… copy* (a part of a wind tunnel made of parts goes at the end of the list); **Move earlier** and **Move later** change an object's place in its folder (agents: `object.duplicate` and `object.move` for the case's objects, `setup.duplicate {kind, name, region}` and `setup.move {kind, name, region, by}` for the setup's). The
keys act on the node selected in the tree, Enter does its default action. Plots and criteria that
refer to a renamed report follow it, and the reports, scenes, parameter study, mesh surface
controls and bound numbers on a renamed part's surfaces, boundary or region follow it too.
**What each node can do.** Not every node does everything: a built-in material is not renamed, a
region is not copied, a wind tunnel's part moves with its parts. This table is made from the menus
themselves (and a test fails when it differs): *yes* means every node of that kind has the entry,
*some* that only some do (the Duplicate of a solid needs a part with no solid yet), *no* that none
does (the entry is greyed, with the reason on hover). **Move earlier** and **Move later** go
together.

<!-- node-table:start (generated by `cargo test -p fluidcraft-api --test node_actions`: UPDATE_GUIDE=1 rewrites it) -->

| Node | Rename | Duplicate | Move earlier | Copy | Paste values | Delete |
|---|---|---|---|---|---|---|
| Body | yes | yes | yes | yes | yes | yes |
| Calm sea | yes | yes | yes | yes | yes | yes |
| Derived part | yes | yes | yes | yes | yes | yes |
| Displayer | no | no | no | no | no | yes |
| Field function | yes | yes | yes | yes | yes | yes |
| Frame | yes | yes | yes | yes | yes | yes |
| Gravity | no | no | no | no | no | no |
| Initial conditions | no | no | no | no | no | no |
| Inlet | yes | yes | yes | yes | yes | yes |
| Launch | no | no | no | no | no | yes |
| Material | some | yes | some | yes | no | some |
| Mesh | yes | yes | yes | yes | yes | no |
| Mooring line | no | no | no | no | no | yes |
| Outlet | yes | yes | yes | yes | yes | yes |
| Parameter | yes | yes | yes | yes | yes | some |
| Part | some | some | some | no | no | some |
| Periodic pair | yes | yes | yes | yes | no | yes |
| Phases | no | no | no | no | no | no |
| Physics | yes | yes | yes | yes | no | yes |
| Physics zone | yes | yes | yes | yes | yes | yes |
| Plot | yes | yes | yes | yes | yes | yes |
| Region | yes | yes | yes | no | no | yes |
| Report | yes | yes | yes | yes | yes | yes |
| Scene | yes | yes | yes | yes | yes | yes |
| Sea mesh plan | no | no | no | no | no | no |
| Slip wall | yes | yes | yes | yes | yes | yes |
| Solver | no | no | no | no | no | no |
| Stopping criteria | yes | yes | yes | yes | yes | yes |
| Table | yes | yes | yes | no | no | yes |
| Time model | no | no | no | no | no | no |
| Turbulence | no | no | no | no | no | no |
| Wall | yes | yes | yes | yes | yes | yes |
| Wave damping | no | no | no | no | no | yes |

<!-- node-table:end -->

**Groups.** A folder with many reports, plots, scenes, stopping criteria, derived parts or
boundaries can be kept in order with groups (STAR-CCM+: New Group, Group, UnGroup; Fluent's tree is
flat). Right-click an object > **Move to group** puts it in a group of its folder or, with **New
group…**, in a new one you name; **Ungroup** takes it out. The tree draws each group as a sub-folder
before the objects that are in none, and its menu has **New …**, **Paste**, **Rename group…** and
**Ungroup all**. A group goes when its last object leaves. Groups only organise the tree: an object
keeps its name and its path (`reports/Drag force`), and a run does not notice them. The search finds
an object by its group's name too. Agents use `object.group {kind, names, group}` (kinds `stop`, `report`,
`monitor`, `scene`, `derived_part`) and `setup.group {region, names, group}` for a region's boundaries; a
group's path is `reports/group:Forces` or `regions/Tunnel/boundaries/group:Walls`.

Stopping criteria, reports, plots and scenes can be changed while a case runs, so you can stop a
run as soon as the drag has settled. To find a node, type in the line above the tree (Ctrl+F), or
show only the nodes with problems, with values you set or with unsaved changes: see
[Find in the tree](#find-in-the-tree).

**Show in scene.** Right-click a boundary, a part, a derived part or a physics zone (in the tree, or on it in the
geometry scene) > **Show in scene** to draw it in a field scene: **New scene** makes a scene of
its own, and a field scene's name adds a surfaces displayer of it to that scene, named after it
and coloured like the scene's first displayer, sharing its colour bar when both span the same
values. The scene opens with the new displayer chosen in its editor, and one Undo takes it back;
it works while a case runs too. A boundary shows the surfaces it covers, a physics zone its shape
(a tree's crown, a propeller disk, a porous block), see-through; its name must be its own, not also a part's or a boundary's. A lattice run draws the
part whole, so there a boundary or part on it shows all of the part, and the sides of the domain
cannot be shown (the menu says so). A scene that shows the same surfaces already is greyed in
the menu. Agents do the same with `scene_add_displayer`.

**Report values.** The Report values tab (double-click the Reports folder, View > Report
values, or "Show report values" in Search, Ctrl+K) has a row per report: its latest value, the
mean, minimum and maximum over the last quarter of the run (over its window for a report with
Average over), its unit, the number of samples,
where the values come from ("run 3", or "geometry" for a frontal area, which has its value
before any run) and the reference values a coefficient divides by. It updates while the case
runs. A case opened again shows the values of its newest run, read back from the run's folder,
until it runs again; the caption says which run ("run 3 (finished 2 h ago)"). **Copy** puts the
table on the clipboard tab-separated, so it pastes into a spreadsheet as rows and columns;
**Export CSV** writes it to a file. Agents read the same table with
`report_get`, compute values on request with `report_compute` (also from a stored run, or at an
earlier step) and write it with `report_export`.

**Plots.** A plot tab's toolbar has **Save picture** (PNG or SVG), **Export data (CSV)**, **Copy
data** (tab-separated, for a spreadsheet) and **Data table**: a column for physical time or step
and one per series, headed with their units ("Drag force [N]"). Right-click the plot for the
same and **Lock this range** (keeps the range you zoomed to; **Unlock the range** lets it follow
the data again), **Log scale** and **Show the last 1000 steps** (a sliding window that follows
the run; **Show the whole run** ends it). The plot's style is kept in the case file, so the HTML
report and the pictures agents get (`plot_render`) draw the plot as Studio does. A range that
cannot be drawn (a minimum not below the maximum, a log axis locked at zero or below) is a
warning on the plot, which then follows its data. Agents get the points of any plot, series by
series with their units, from `plot_data`, and add an XY plot with `plot_add`. A run keeps its
residuals in its folder (`residuals.csv`: as the solver scales them, over their largest of the
first 5 and not normalised), so the residual plot of a stored run (`run` in `plot_data`,
`plot_render`, `plot_export` and `report_html`) draws them in whichever normalisation the plot
is set to, also after the case is opened again. A case opened again shows its newest run in its
plots until it runs again, as STAR-CCM+ and Fluent show a saved simulation's monitors, and says
which over each plot ("Run 3, finished 2 h ago"); its reports are worked out from the run's
samples with their definitions as they are now. Clearing the solution starts the plots again.
Agents read the same run, or any stored run with `run`, in `report_get`, `report_history`,
`report_export`, `export_forces` and the plot commands; `from_run` in the answer says which.

![A field scene: vortices in the wake of a ball (a Q-criterion isosurface coloured by speed)](images/studio-vortices-dark.png)
![A monitor plot of the drag coefficient, with the answer above the tree](images/studio-drag-plot-dark.png)

The finite-volume solver (steady or transient, on an automated mesh with prism layers, a block
mesh or an imported one) runs from Studio and from agents, with k-ω SST, Spalart–Allmaras,
realizable k-ε (two-layer) or Wilcox k-ω and an all y+, low y+ or wall-function wall treatment.
Its turbulence models are partly validated (see VALIDATION.md): before you rely on a number,
check how close the validation cases nearest to your flow come. With a free surface the solver
runs laminar flow or k-ω SST only, and k-ω SST is not validated with a free surface; the other
models are errors there. Turbulent lattice Boltzmann (LES) is validated for the friction between
walls and in pipes. Round a car-like body it has the drag right but not the lift, and below a
Reynolds number of 500 000 it is qualitative only, so it is no safer choice for turbulent flow.

A transient finite-volume run picks its time step from its mesh unless you set one (physics >
**Time step**): Courant number 1 on the cell smallest along the flow at the fastest inflow, so
that the flow crosses at most about one cell per step (the thin cells along walls do not count,
since the flow goes along them); an LES or DES uses its own rule (Courant
number ½ or 1 on its smallest resolved cell), a sliding mesh turns its fastest rotor 1° a time
step (an LES or DES takes the shorter of that and its own); with far-field noise it is no longer
than 20 time steps a period of the noise's highest frequency of interest. The value the run used shows in the
physics panel, marked *Auto*, and hovering it (or `value.explain`) gives the cell size, the speed
and the Courant number (or the frequency) it came from. **Time stepping** is *Fixed* (the same step all through) or *Adaptive
(Courant)*: after each step the time step is scaled so that the largest Courant number comes to
its target (2) and the mean one to its own (0.5), growing at most 1.2 times a step, within a
smallest and largest time step you may set (the thin cells along walls do not count here either, except in an LES, which counts every cell).
A free surface steps adaptively by itself. While a
run goes, `run.status` gives the time step, the largest and mean Courant number (a free surface also the one at the surface, `interface_courant`) and the inner
iterations of the latest step. `courant_away_from_walls`, which the status bar shows, is the largest
of the cells that limit the time step; in the thin cells along walls it is often in the hundreds, and
does no harm there. The Courant number is also a saved field of a run in time and
two reports, *Maximum Courant number* and *Mean Courant number* of all cells, which a stopping criterion may
watch. Before a run starts, the pre-run check warns when a fixed time step gives a Courant number
above 5 (1 for LES and DES) and offers *Adaptive (Courant)*, and says when the mesh is out of date
and will be made first. When every time step runs out of inner iterations with its
residuals still above the limit, the advisor says so: the time step is probably too large.

A free surface can also move its water surface in sub-steps of a flow step: **Alpha sub-steps**
in the physics' *Time stepping* (a whole number; 1, the default, is none). It is the most a
step may take, and each step takes as many as its Courant number at the surface needs. The
surface's Courant limit (0.25) then applies to each sub-step, so the time step follows the
flow's Courant number, up to the largest time step (0.01 s unless you raise it) and the growth
limit. An agent sets it with `value.set` on `physics/<name>`, field `time_stepping`, value
`{"max_alpha_substeps": 8}`, which changes that value alone and keeps the free surface's own
Courant numbers, largest time step and growth, as long as no kind was picked by word first (that
starts from the generic adaptive values, with a largest Courant number of 2). Only a plain
two-phase run takes sub-steps: more fluids, evaporation and condensation and cavitation
sub-cycle the surface by themselves, and for them a count above 1 only lifts the surface's
Courant limit on the flow step in the same way.

While a finite-volume run goes, the status bar shows how far it is and what it costs: a steady
run its iterations (*iteration 512 / 2000*), the time per iteration and the memory the run's
process holds; a run in time its time steps, the simulated time, the largest Courant number and
the inner iterations of the latest time step, the time per time step and the memory. A lattice
Boltzmann run shows its speed in MLUPS (million cell updates per second) instead. `run.status`
gives the same figures (`steps_are`, `seconds_per_step`, `memory_bytes`). The Output window
prints an iteration table as the run goes, as STAR-CCM+ and Fluent do: about once a second a
row of the residuals (iteration, or time step and time), under a header naming the equations;
`run.log` gives agents the same lines.

**Initialize**, **Run**, **Step**, **Stop** and **Start over** on the ribbon and in the
**Solution** menu (Run Ctrl+R, Step Ctrl+T, outside text fields; when no run can start, the
key says why in the status bar) work as in STAR-CCM+.
Initialize sets the solution up from the initial conditions without running it. Run
starts the solver from the initial conditions (or goes on from an initialised solution); once a
run has ended (finished or stopped) its solution
stays in memory, and Run goes on with it from its latest iteration or time step until the
stopping criteria are met, in the same result folder (samples, residuals and saved fields count
on). Maximum steps counts every step of the run, so a run that stopped there goes on once you
raise it; Run says which criterion is met already. **Step** runs the number of iterations or time
steps in the box beside it (1 unless you set more; the count is kept with the case), whatever
the stopping criteria say; on a case without a solution it initialises the solution first.
**Start over** clears the solution and runs from the initial conditions, as a new run in a new
result folder. A solution goes on only while the case fits it: after a change to the setup, the
solver, the mesh, the part or the flow, Run and Step start a new run (the Run button's hover
says why); stopping criteria, reports, plots and scenes may change in between. **Clear
solution…** asks before it clears the solution of the latest run: *Fields* (the flow in memory,
with its history: the next run starts from the initial conditions) or *History* alone (the
samples, residuals and report histories the plots show start again, and Run goes on with the
flow). The run's folder on disk stays. Agents do the same with `run.initialize`, `run.more`
(`steps`: at most that many more; they run all the same when a stopping criterion is met
already, as Step runs them), `run.step` (`n`) and `run.clear` (`fields`, `history`);
`run.status` says whether
the run can go on (`can_go_on`) and the step it went on from (`went_on_from_step`).

In the tree the finite-volume **Solver** has children for the parts of the run that have numerics: *Time stepping* and *Flow* always, *Turbulence* with a RANS model (or DES) and *Energy* with heat or scalars. Selecting one shows its rows of the numerics below.

**Numerics** in the Solver panel of a finite-volume run holds the controls that
STAR-CCM+ keeps on its solver nodes and Fluent under Solution Methods and Solution Controls:
*Momentum convection* and *Turbulence convection* (*First order (robust)*, upwind, which smears
the flow, or *Second order (accurate)*), *Time discretization* of a run in time (*First order
(Euler implicit)* or *Second order (BDF2)*; automatic second order for all three), *Momentum*, *Pressure*,
*Turbulence* and *Energy under-relaxation* (the share of each iteration's change that is taken,
above 0 and at most 1), *Mesh correction passes* (extra pressure corrections for a
non-orthogonal mesh, 0 to 5) and *Robust start iterations* (the first iterations of a steady run
limit the convection gradient until the flow has settled). Each is *Auto*, the solver's own value
with its rule on hover (momentum 0.6 steady and 0.9 in time, pressure 1.0, turbulence 0.7,
energy 1.0, one pass, 60 iterations), until you set it, which locks it; *Reset* hands it back. A
row the run does not use is greyed with the reason (the turbulence values without a RANS
model, the time discretization of a steady run, the energy relaxation without heat or in time,
the robust start in time). The
pressure-velocity coupling is shown, not chosen: SIMPLEC for steady runs, PIMPLE in time. A case
that sets none runs exactly as before; the run's notes list what you set. When a steady run
diverges, its message names the Momentum under-relaxation and its value, and Studio opens the row:
lower it (0.3 to 0.5) and run again, or change it while the case runs: a running case takes
a changed value from its next iteration (in time, its next time step), and a run that waits
with its solution when Run or Step goes on; the output window says from which iteration.
A run that diverges also offers a one-click fix in the output window (a lower under-relaxation, a
halved time step, a robust flux for supersonic flow): it changes the value through `value.set` and
starts the run again; `run.status` gives it as `error_fix`.
The **Linear solvers (expert)** fold holds the linear solvers' *Pressure solver tolerance* (0.01), *Momentum solver
tolerance* (0.1), *Pressure solver maximum iterations* (1000) and *Momentum solver maximum iterations*
(200), set like the rest.
**CPU threads** (Solver panel; `value.set` field `threads`) is automatic: the environment variable
`RAYON_NUM_THREADS` when it is set, else all the cores; `job.submit` takes its own `threads`. **Solve** (a check box on the solver's *Flow*, *Turbulence* and *Energy*;
`value.set` field `frozen`, a list of `flow`, `turbulence`, `energy`) freezes an equation: it is
not solved and its fields stay as they are while the others go on, for example the energy
converged on a frozen flow; one equation has to stay solved, and a frozen equation shows no
residual. **Run on** (CPU or GPU) is a value too (`value.set` field `device`).
Agents use `value.set` and `value.reset` on
`solvers/solver` (fields `momentum_convection`, `turbulence_convection` and `time_order`, `first`
or `second`; `momentum_relaxation`, `pressure_relaxation`, `turbulence_relaxation`,
`energy_relaxation`, `mesh_correction_passes`, `thin_layer_gradient`, `start_iterations`). The density-based and
free-surface solvers keep their own numerics: of the free surface's, only the alpha sub-steps
(see *Time stepping*) are a setting of the case; its interface scheme, gradient limiter and
pressure tolerances are not yet.

### Typing numbers

Every number box takes a number in the unit shown beside it, or with any unit of the same kind:
`36 km/h` in a speed, `2 in` in a length, `68 °F` in a temperature, `14.7 psi` or `1 atm` in a
pressure, `1 cP` in a viscosity, `3 kW` in a power, `5 lbf` in a force. Units may have brackets
and a `·` or `*` below the line (`J/(kg·K)`, `W/(m*K)`), and `mol` counts an amount of substance
(`28.97 g/mol`). While you type anything other than a bare number the box shows what it comes
to in its own unit (`= 10 m/s`), and so does its tooltip. Enter, Tab or a click elsewhere sets
the number; Esc puts the old one back. A text that does not fit stays in the box in red, and
its tooltip says why: "a length was typed, a speed is expected (in m/s)", or the range the
number must be in ("it must be above 0 m"); a number out of range is refused, not cut to fit.
A comma is a decimal mark, so `1,000` is refused: type `1000`, or `1,0` for one. An expression
of the parameters (`${U_inf} * 1.1`) makes the number follow them, as **ƒx** does (below). To
change a number with the mouse, drag the unit beside it (Shift: finer); the box itself is for
typing. Positions, directions and sizes are written by axis, `X =`, `Y =`, `Z =`.

A value FluidCraft chooses for you shows a grey **Auto** beside it, one you set a blue **set by
you**; hover over the word to see why the value is what it is. Right-click the number or the
word: **Keep this value** makes FluidCraft's value yours, so it stops changing it, and **Reset to
automatic** (or **Reset**) hands yours back to FluidCraft's rule.

Values that carry the word: the setup panels' automatic values, an automated mesh's sizes, a
region's domain (the free length towards each side: set one side and all six are yours, Reset
lets each solver size the domain again), a coefficient report's reference area, length, speed
and density (the part's frontal area along X, its larger extent along Y or Z, the inlet's speed
and the fluid's density until you set them), and the settings of the stopping criteria that
FluidCraft suggests: Stop when converged's tolerance, window and start, a residual limit, the
inner residuals and inner iterations of a run in time. Those are **Auto** while they are the
suggestion and **set by you** once you type another; Reset puts the suggestion back. The tree's
**Set by you** filter shows the nodes that hold a value of yours. An agent lists them all with
`value.list` (nodes `regions/<name>`, `reports/<name>`, `stopping/<name>`, `meshes/<name>`, …),
asks why one is what it is with `value.explain`, and sets or hands back one with `value.set` and
`value.reset`.

### Preferred units

**Settings > Units** (Ctrl+, then Units) sets the unit each kind of quantity (length, speed, area,
mass, temperature, force, pressure, volume flow, mass flow, angle) is shown and typed in, in every
number box, in report values, on plot axes, in probe readouts and in the HTML report. Pick a unit
system at once, **SI**, **SI (mm, km/h, °C, kN)** or **US (ft, kn, °F, lbf, psi)**, or a unit per
kind from its drop-down, which shows an example (`1 m/s = 3.6 km/h`). The systems leave flows in
m³/s and kg/s; the drop-downs have L/s, L/min, m³/h, ft³/min and gpm (US gallons a minute), and g/s,
kg/h, t/h and lb/s. Without a choice every box and report is shown as it is (SI). **Use these units
for this case** saves the choice in the case file, so the case opens in its author's units;
otherwise the units are yours and Studio keeps them for next time. Right-click any number box >
**Show speeds in** (lengths, forces, …) changes one kind. A bare number typed in a box is in the
unit shown; a number with a unit of its own (`36 km/h`) is always what it says. A report's own
**Display unit** wins over the preferred one. A temperature in °C or °F counts from the zero of that
unit, and how far one has moved is told in steps of it. The colour bar of a picture and the value
under the pointer follow too; a displayer's **Display unit** gives it one of its own. So do the
advice, the warnings and the questions before a run. Only what you see changes: values are stored
and journaled in SI, and agents get reports in the unit that is shown, with its name. Agents use
`units.get` (the units in force, an example and the choices for each kind) and `units.set`
(`{"preset": "US"}`, or `{"quantity": "speed", "unit": "km/h"}`, with `"scope": "case"` for the
case's own units); a preference is no undo step and has no journal entry. (STAR-CCM+: Tools > Units;
Fluent: Set Units.)

### Parameters and expressions

Type a value once and use it everywhere. Right-click **Tools > Parameters** at the end of the
tree, pick **New parameter** and type its name, say `U_inf`. In its panel give it a value with a
unit, `36 km/h`, `1.2 kg/m^3` or `5 deg`, or an expression of other parameters such as
`0.5 * rho * U_inf^2`. The panel shows what it comes to in SI units (`= 10 m/s`) and what uses it.

A number with a small **ƒx** beside it can follow an expression: click ƒx and write `${U_inf}`,
or `U_inf * cos(alpha)` (Tab completes a parameter's name). The field then shows the expression
and what it comes to, and changes whenever a parameter does; **×**, or emptying the box, lets it
go and keeps the number. ƒx is on the wind tunnel's inlet speed and fluid, the setup's boundary
values (speed, direction X, Y and Z, pressure, water level, temperature), the physics' starting
velocity, gravity and time step, materials, bodies and the stopping criteria, the shapes of
derived parts (a plane's origin and normal, a sphere's centre and radius, a box's corners, a
line's ends, …), where a wind tunnel's part is, how it is turned and its scale, and an
automated mesh's sizes (base size, surface size, wake size, growth rate, prism layers, …). A
size FluidCraft chooses for you starts at the value it has now. The ƒx box says what the
expression comes to in the field's own unit (`= 15°` for a part's turn).

**Given as.** Right-click a number and pick **Given as**: **Number**, **Expression** (the ƒx
box above), **Function (x, y, z, t)** (below) or **Table (time)**. A table in time makes the
number follow a table of the case (Tools > Tables: a file table with a time column and a value
column, or an extracted one): the value is linear between its rows and held at the first value
before them and at the last after them. The row shows the table and its two columns, where the
value starts, and **Number**, which stops following it and keeps the value it has. A velocity
inlet's speed and a temperature wall's temperature of the finite-volume solver can follow a table;
on every other number the entry is greyed with the reason (a lattice Boltzmann run, an outlet, a
wall without a given temperature, an inlet with a profile). A run in time takes the value of the
time each step ends at; a steady run takes the value at time 0, and the case check says so. Units
of the table's columns are honoured (a time in min, a temperature in °C). A table that is gone, a
column that is not there, a table without rows, a negative speed or a temperature at or below 0 K
stop the run before it starts, with the reason. An expression and a table exclude each other:
giving one takes the other off. Commands:
`boundary_table {region, name, quantity: speed|temperature, table: {name, time, value} | null}`;
`boundary_set` and `boundary_thermal` take `{"table": {...}}` in place of the speed or the
temperature, which then is the table's value at time 0.

**Function (x, y, z, t).** The same menu lets a boundary's number vary over its surface and in time
by a formula: `2 * value * (1 - (2 * radius / width)^2)` is the developed flow in a round pipe,
`value * (1 + 0.5 * sin(2 * pi * 1 Hz * t))` a pulsating one. A row opens under the number, with
**Examples** to start from and what is wrong with the function as you type it. It is for the speed, the
flow rate and the total pressure of an inlet, the pressure of an outlet, the temperature or heat flux
of a wall and the passive scalars, in the pressure-based finite-volume solver; on other numbers the
entry is greyed with the reason. `value` is the number itself, which stays what the mesh, the Reynolds
number and the turbulence go by. The variables, more examples and the limits are in
[Boundary values as functions](models/boundary-functions.md). Command:
`boundary_function {region, name, field, expression | null}`.

An expression has numbers with units (`12 m/s`, `60 km/h`, `20 °C`, `5 %`), `+ - * / ^`,
brackets, the functions `sqrt exp ln log10 abs sin cos tan asin acos atan atan2 min max pow
floor ceil round`, `pi` and `e`, and parameters as `${Name}`, or `Name` when the name is one
word. A condition chooses between two values, `U_inf > 20 m/s ? 2 mm : 5 mm`, with the comparisons
`< <= > >= == !=` and `&& || !` between them. The units are checked through the arithmetic, so a speed cannot go where a pressure
belongs; a plain number counts in SI units. A unit belongs to the number right before it:
`2 m / t` divides by the parameter `t`, while `2 m/t` is metres per tonne.

An **Expression report** (Reports > New report > Expression) uses the same language with reports
too: `${Lift force} / ${Drag force}` or `${Drag force} / (0.5 * rho * U_inf^2 * A_ref)` is worked
out at every sample after the other reports, and `Time` and `Step` are the sample's. A report
wins over a parameter of the same name. Its unit follows from what it uses; a parameter it uses
cannot be deleted, and renaming a report or a parameter renames it in the expression.

Field functions (**Tools > Field functions**) read the parameters as numbers in SI units:
`$Velocity[0] / U_inf`, or `${U_inf}`. Where a field has the same name, `$U_inf` and `${U_inf}`
are the field; a bare name is a variable first (`x`, `y`, `z`, `r` and `theta` about the global
Z axis, `t` for the time and `n` for the step: the time step, or the iteration of a steady run).
Components in a frame of the case (Frames in the setup tree) are `radial($Velocity, "Propeller")`,
`tangential(...)`, `axial(...)` (about the frame's Z axis; without the frame, the global one),
`in_frame($Velocity, "Propeller")` (a vector along the frame's axes) and `r_in("Propeller")`,
`theta_in("Propeller")`; the field pickers list the same as *Velocity: radial in Propeller* and the like.

A parameter's unit carries through, so
`$Pressure - p_inf` is in Pa and `$Velocity[0] / U_inf` has no unit.

A new value for a parameter is one undo step, with every number that follows it. Renaming a
parameter renames it in every expression; one that is used cannot be deleted, and says what uses
it. A misspelt name, a loop (A uses B, which uses A) or a unit that does not fit is shown in red
with what to write instead. A number whose expression stops working keeps its last value, and
the case check blocks the run until it is put right (it offers the corrected expression, or to
unbind it).

Agents use `parameter.add`, `parameter.set`, `parameter.list`, `value.bind` (a node, a field and
an expression) and `value.unbind`, and `object.rename`, `object.duplicate` and `object.delete`
with kind `parameter`. A derived part's numbers are `derived_parts/<part>` `shape.origin.2` or
`shape.radius`; a wind tunnel's part's are `geometry/parts/<part>` `placement.translate.0`,
`placement.rotate.2` (an angle: write `15 deg`, a plain number is in radians) and
`placement.scale`; an automated mesh's sizes are `meshes/<mesh>` with the names `value.set`
uses (`base_size`, `surface_size`, `growth`, `prism_layers`, …). The case file keeps them as:

```toml
[[parameters]]
name = "U_inf"
expression = "36 km/h"
description = "free-stream speed"

[[bindings]]
node = "tunnel"            # the wind tunnel; or regions/<region>/<boundary>, physics/<name>, stopping/<name>, ...
field = "speed"            # direction.0 for one component of a vector
expression = "${U_inf}"
```

STAR-CCM+ calls these global parameters and values defined by an expression; Fluent calls them
named expressions and input parameters.

### Tables: measurements next to results

Right-click **Tools > Tables** and pick **Import CSV** to read a file of measurements, a
towing-tank run or a wind-tunnel traverse. The file may be separated by commas, semicolons, tabs
or spaces (`#` lines are comments); the first line names the columns, and a name such as `t [s]`
or `Drag (N)` gives the column its unit. The table's panel shows the columns, with units you can
correct, and the first rows. A copy of the file is kept in a `tables` folder next to the case file
when you save, so the case stays portable; if the copy is lost the case still opens, with a
warning on the table.

To compare, right-click the table and choose **Show in plot**, then the plot and the column, or
tick the column under **Measurements** in a plot's panel. The measured points are drawn beside the
plot's reports on the same axes (its first column on the horizontal axis, so give times in the
plot's own unit, seconds on a time plot). **Reload file** reads the file again, after more
measurements were added; the plots follow. Agents use `table.import`, `table.reload`,
`table.get`, `table.set_unit` and `monitor.table_series`. STAR-CCM+ calls this a File Table;
Fluent loads such data into an XY plot as File Data. Double-click a table to open all its rows as a
tab, with **Reload file**, **Copy** and **Export CSV…**. Tables of values read from the solution
are the other kind in the same folder: see *Tables: values on parts as CSV* below.

### Supersonic flow

(For air that compresses at Mach 0.3 to 0.8, with the heat of a fast flow, the pressure-based
solver runs an ideal gas too: see [An ideal gas in the pressure-based
solver](models/compressible-pressure-based.md).)

For flow near and above the speed of sound, right-click **Solvers** and pick **Switch solver >
Finite volume, density based**. It solves mass, momentum and energy of an ideal gas together, as
STAR-CCM+'s coupled solver and Fluent's density-based one do, and captures shock waves. Studio
sets the physics for you: **Density** becomes *Ideal gas (compressible)* (air, with a reference
pressure of 101 325 Pa), the flow *Inviscid* (a laminar physics stays laminar, and a turbulence
model gives way to inviscid flow: pick k-ω SST again under **Flow**) and the time *Steady*. Then:

1. Make the inlet a **Free stream**: Mach number, direction, static temperature and a pressure
   relative to the reference pressure (0 for sea-level air). An inlet you leave as it is becomes a
   free stream at its speed.
2. Make the side boundaries of the tunnel free streams too, so that the bow shock leaves the
   domain instead of reflecting off them, as walls and symmetry planes do. The advisor warns about
   the tunnel's sides from Mach 0.7 and offers this as a fix. The outlet takes the flow out,
   supersonic or not.
3. Pick the flux in the solver's panel: HLLC by default, HLLE for the most robust run at strong
   shocks, AUSM+-up or Rusanov. HLLC and AUSM+-up switch to HLLE at strong shocks by themselves.
   For wall heat flux keep HLLC: HLLE and Rusanov smear the thermal boundary layer (see below).

Colour scenes by **Mach number**, **Temperature**, **Total temperature**, **Total pressure**,
**Density** or **Schlieren** (the density gradient, as in a schlieren photograph). **Pressure** and
**Total pressure** are relative to the reference pressure, as forces are; **Absolute pressure** and
**Absolute total pressure** are not. Use the absolute total pressure for the total pressure recovery
across a shock, p₀₂/p₀₁. **Scenes > New scene > Field scene** offers two starters for a gas that
compresses: a section coloured by the Mach number, and a schlieren section in grey, where shocks
and expansion fans show as bright lines.

**Inviscid, laminar or turbulent.** Under **Flow** in the solver's panel, pick *Inviscid (Euler)*,
*Laminar (Navier–Stokes)* or *k-ω SST (Navier–Stokes)*. Inviscid flow has no viscosity: walls slip, forces are pressure forces
and there are no boundary layers, so the automated mesh makes no prism layers. Laminar flow adds
viscosity and heat conduction:

* The gas sticks to the walls. A wall takes the heat condition you give its boundary: a
  temperature, a heat flux into the gas, or none, which makes it adiabatic (insulated). Slip walls
  and symmetry planes still let the gas slide.
* The viscosity comes from the material. Air has **Sutherland's law** (in the material's panel),
  so its viscosity rises with the temperature, 2.3 times from 15 °C to 1000 K. The heat
  conductivity follows the viscosity at the material's Prandtl number. For a gas whose viscosity
  is the same at every temperature, the advisor warns from about Mach 0.8 and offers Sutherland's
  law for air as a fix.
* Forces add friction. Scenes and reports get **Wall shear stress**, **Wall heat flux** (into the
  gas: negative where the gas heats the wall) and **Wall temperature**, the one a wall is held at
  or the one an adiabatic wall takes.
* The automated mesh gives the walls prism layers from y⁺ = 1, sized from the free stream's own
  density and viscosity.
* For wall heat flux keep the flux on HLLC. HLLE and Rusanov smear the thin thermal boundary
  layer and put the heat flux too high, by 14 % with HLLE at the nose of a cylinder at Mach 3.5,
  where HLLC came within 1 % of theory; the advisor warns about them. On a mesh you make
  yourself, keep the cell rows smooth where the stagnation streamline crosses the bow shock: a
  kink in them there sends a false jet down the stagnation line, which put the heat flux at the
  nose 17 % too high with HLLC in FluidCraft's checks. Make the cells there about as deep as
  they are wide, too.
* On a large blunt body (a Reynolds number of about 5·10⁵ on the nose radius and more) the flow
  at the stagnation point may not settle with HLLC: the residuals stall and the heat flux there
  wanders by a few per cent, so take its mean over the last few thousand iterations. On cells
  twice as deep as wide at the bow shock, a jet grew down the stagnation line instead and the
  heat flux there swung between 15 and 65 % above theory (VALIDATION.md, the heat flux at the
  stagnation point).
* The boundary layers stay laminar along the whole body. Real ones turn turbulent from a Reynolds
  number of about 500 000 along the wall, with several times the friction and heat flux, and the
  advisor says so. Pick k-ω SST for the turbulent ones (below), or read friction and heat flux
  where the boundary layer is still laminar: near the nose and the leading edges, on small or
  slow bodies and in thin gas.
* At a free stream away from the reference pressure (high altitude), give the outlet the free
  stream's pressure too: the slow part of the boundary layer leaves through it subsonic and feels
  the pressure there.

**Turbulent flow (k-ω SST).** The same Navier–Stokes flow with Menter's k-ω SST model (2003), as
in the SST models of STAR-CCM+ and Fluent for compressible flow. The eddy viscosity adds to the
viscosity in the stress, and a turbulent heat conduction (turbulent Prandtl number 0.9) to the
heat flux. The turbulent kinetic energy *k* and the specific dissipation rate *ω* are carried with
the flow, at first order, and scenes get **Turbulent kinetic energy**, **Specific dissipation
rate**, **Turbulent viscosity**, **Turbulent viscosity ratio**, **Wall distance** and, on the
walls, **Wall y+**.

* It resolves the wall layer all the way: there are no wall functions in this solver, so the first
  cell must be at y⁺ of about 1 (at most 2). The automated mesh sizes its prism layers for that
  whatever the physics' wall treatment says, and the advisor, the run's last line and the **Wall
  y+** field tell what the run got. On a mesh you make yourself, grade the cells towards the wall.
* The turbulence of the free stream, and of an inlet, is an intensity and a viscosity ratio, as in
  the pressure-based solver (1 % and 10 unless you set them on the boundary or in the physics'
  initial turbulence).
* There is no laminar-to-turbulent transition: the boundary layers are turbulent from the leading
  edge, so a body with a long laminar run has too much friction.
* The model leaves out the ⅔ ρk terms of the stress and the energy, as the "m" variants of the
  NASA Turbulence Modeling Resource do; they are small while k stays small against the speed of
  sound squared (high-speed wall layers; not for hypersonic free-stream turbulence).
* It is checked against the exact decay of k and ω in time and along a stream, and on the
  supersonic flat plates of the NASA Turbulence Modeling Resource (Mach 2 and 5, three wall
  temperatures): with the first cell at y⁺ about 1 the skin friction is within 0.7 % of the
  Resource's own CFL3D at every station, and the same with a first cell a quarter as high
  (VALIDATION.md, status validated).

**On the GPU.** The density-based solver runs on the graphics card as the pressure-based one does: the **Run on** chooser of the
toolbar (or **Device** under the solver) is *Auto* (the GPU from 50 000 cells, the CPU below), *GPU* or *CPU*. Inviscid, laminar and
k-ω SST flow, steady and in time, with every flux scheme and every boundary type, run there in 64-bit numbers, so the card needs 64-bit
shader floats (most desktop cards have them; a software adapter is used only when you pick *GPU*). Forces, wall reports, scenes, probes
and restart files work as on the CPU, and a restart file written on the GPU goes on on either. On an RTX 4070 Ti the flat plate runs 3 to 9
times as fast as on the best CPU setting (k-ω SST on 320 000 cells: 15 ms an iteration). A case that does not fit the card (more than about
0.6 million cells in 2D or 0.8 million in 3D through WSL's Direct3D 12 layer, more on the card's own drivers) or that uses a viscosity law
other than constant, Sutherland's or a power law runs on the CPU, and the run says why.

The pressure coefficients are measured from the free stream's pressure (a free-stream boundary's;
a case with only a total-pressure inlet, as a nozzle, has no undisturbed stream and measures from
a gauge pressure of 0), so the **Pressure coefficient** is 0 in the undisturbed stream, also at
altitude. The **Total pressure coefficient** there is (p₀/p − 1)/(½ γ M²): 2.44 at Mach 2.
Incompressible and lattice Boltzmann runs measure the coefficients from a gauge pressure of 0.

A steady run does not settle behind a body that sheds eddies (the residuals stall and the values
there wander): run those in time. Below Mach 0.3 the pressure-based solvers give the flow faster and more
accurately, and the advisor says so. VALIDATION.md has the solver's checks against the Sod shock
tube, a ramp and a cylinder, and of the laminar flow against Couette flow, a flat plate at Mach 2
and the heat flux at the stagnation point of a cylinder at Mach 3.5.

The advisor's domain size and blockage rules are for subsonic flow. In supersonic flow nothing
travels ahead of the bow shock, so a domain a short way upstream with free-stream sides is enough;
accept those two pieces of advice with that reason, as the Santa case below does.

**The Santa case.** Why is Rudolph's nose red? Air brought to rest in front of a body heats up by
V²/(2 c_p), and the tip of the nose is where the air stops. To try it, make the case and open it:

```sh
cargo run --release -p fluidcraft-api --example santa_case -- --out santa
```

This writes `santa/santa.fluidcraft.toml` with the geometry beside it (`rudolph.stl`, his nose a
surface of its own, and `sleigh.stl`). Open the case in Studio and press **Run**: about 360 000
cells at Mach 3.5 and −10 °C. The run stops when its residuals are below 1e-5, after about 1 400
iterations (about 8 minutes on four cores; the case allows 2000). `--base` sets the automated
mesh's base size, 0.4 m by default, and `--mach` the speed. The mesh has a refinement zone,
*Nose*: a ball of 8 mm cells around the nose, which the 2.5 cm cells on the surfaces would cross only
four or five times. The scenes *Mach number*, *Temperature* and *Schlieren* show the plane
through the team, and *Rudolph's nose* his surface temperature. Under **Derived parts**, *Nose
tip* reads the temperature where the air stops (pick the field *Temperature in C*): about 603 °C
on this mesh, close to the 635 °C of air brought fully to rest and past the 525 °C at which things
start to glow red; *Line into the nose* plots it along the axis through the bow shock.

In this inviscid flow every point where the air stops gets as hot, at the front of the sleigh and
of Santa too. What glows first is what heats fastest: the heat flux where the air stops goes as
one over the square root of the radius of the surface there (Fay and Riddell, 1958), so a small
ball that meets the air head-on heats faster than a blunt body. Rudolph's nose is such a ball,
11 cm across, at the very front of the team. The example `santa` of the solver crate
(`cargo run --release -p fluidcraft-fv --example santa`) computes the same flow on half the team
with local refinement at the nose.

### Physics models

In the tree a physics shows the models it runs: phases, time, turbulence, gravity and initial
conditions always, the others (heat, particles, gases, films and the rest) once they are on.
**+ Turn on a model** under them lists the ones that are off; pick one to see it and switch it on
in its properties. With the tree filter on, every model shows.

Besides laminar flow, RANS turbulence, heat and free surfaces, the finite-volume solver has the
models below. Each has its own page. Few are validated yet: VALIDATION.md lists the reference cases
of each, what they compare and how far they have come.

* [Internal flow](models/internal-flow.md): the flow inside a pipe, a duct, a valve or a tank, from the
  part as it is drawn: lids on its openings, a mesh of its hollow, and the pressure drop.
* [Boundary values as functions](models/boundary-functions.md): speeds, flow rates, pressures,
  temperatures, heat fluxes and scalars that vary over the surface and in time by a formula.
* [Large-eddy and detached-eddy simulation](models/les-des.md): LES subgrid models, DES, DDES
  and IDDES, time statistics and synthetic inflow turbulence.
* [Non-Newtonian fluids](models/non-newtonian.md): viscosity laws for blood, polymer
  solutions, drilling mud and concrete (power law, Carreau, Cross, Herschel–Bulkley, Bingham,
  Casson).
* [Thermal radiation](models/radiation.md): P-1, discrete ordinates and surface-to-surface
  radiation with grey walls, coupled to the temperature.
* [Periodic pairs and mesh interfaces](models/periodic-and-interfaces.md): repeat a slice of the
  flow (channels, hills, blade passages) with a held bulk velocity, mass flow or pressure drop, and
  join surfaces whose faces do not match.
* [Porous zones and nets](models/porous-and-nets.md): packed beds, filters and perforated plates
  with Darcy–Forchheimer resistances, and aquaculture nets with screen models.
* [Trees and other vegetation in the wind](models/vegetation.md): crowns, hedges, forests and reeds as
  zones whose leaves hold the wind back, make turbulence and cool the air.
* [Wind comfort for people on foot round buildings](models/wind-comfort.md): the wind from every direction,
  weighed with the wind statistics of the place, as a map of the classes of NEN 8100 or Lawson.
* [Rotating zones and turning walls](models/rotating-frames.md): pumps, fans, mixers and rotating
  disks with a frozen rotor or a sliding mesh (rotor–stator), walls that turn, and rotor torque and
  power.
* [Conjugate heat transfer](models/conjugate-heat-transfer.md): solids that conduct heat between a
  flow and their surroundings, and to each other where they touch, with the resistance of the joint:
  chips and heat sinks, pipe walls, heated blocks and thin walls.
* [Fluid–structure interaction](models/fsi.md): flags, fins, panels and cylinders on springs that
  bend or move with the flow, with a built-in beam, modal or spring model, a large-deflection
  finite-element solid, or an external structural solver.
* [Lagrangian particles](models/particles.md): droplets, dust, sand and bubbles carried by the
  flow, with injectors, boundary fates, particle tracks and two-way coupling.
* [Far-field noise](models/acoustics.md): the sound a flow makes far from the body (Ffowcs
  Williams–Hawkings, Curle), with spectra, third octaves and dB(A), and broadband source fields.
* [Propeller disks and fans](models/propeller-disk.md): a propeller or fan as a body force in a
  disk-shaped zone (thrust and torque, open-water curve, fan curve), without meshing the blades.
* [Trees, filters, fans and propellers in the lattice Boltzmann solver](models/lattice-zones.md): the
  same zones in a run on the lattice, also on the graphics card, and how many cells they need.
* [A wind with gusts in the lattice Boltzmann solver](models/gusts.md): the swings that a wind over land or
  sea carries with it, let in at the inlet, and the friction of rough ground.
* [Finer cells round the part in the lattice Boltzmann solver](models/lattice-refinement.md): boxes of
  smaller and smaller cells inside each other, down to the ground the part stands on.
* [The law of the wall in the lattice Boltzmann solver](models/lattice-wall-law.md): the right friction on a
  car, a building or a ship where the cells are too large to see the layer of slow air on it.
* [Smoke, gas, heat and fires in the lattice Boltzmann solver](models/lattice-gas.md): exhaust, leaks, stacks and warm
  walls followed in time through a wind, also with gusts.
* [Cavitation](models/cavitation.md): a liquid boiling where its pressure falls below the vapour
  pressure (Schnerr–Sauer, Zwart, Kunz, Merkle) on the VOF solver, with the cavitation number.
* [More fluids](models/multiphase-vof.md): three or more immiscible fluids on a free surface, each
  with its own volume fraction and start layer.
* [Gas mixtures and variable density](models/species-and-variable-density.md): several gases mixing
  without reacting, release zones and leaks, flammable clouds, and a density that follows
  temperature and composition at low Mach number.
* [Blade-element rotors and actuator lines](models/actuator-line.md): propellers and turbines from
  their blade sections, as a disk or as turning lines of forces.
* [Solidification and melting](models/solidification-melting.md): materials that melt and freeze
  with latent heat, melt fronts and natural convection in the melt.
* [Wall roughness](models/wall-roughness.md): rough walls by sand-grain height, rough ground by
  roughness length, painted hulls.
* [Curvature correction](models/curvature-correction.md): SST and Spalart–Allmaras that feel the
  rotation and curvature of the streamlines.
* [Fire](models/fire.md): fires as sources of heat and smoke with a heat release rate you give,
  with visibility, smoke layer and toxic dose results.
* [Erosion, breakup and evaporation](models/particles.md#erosion): sand that wears walls, droplets
  that break up, heat and evaporate.
* [Ventilation and comfort](models/ventilation-and-comfort.md): age of air, air change
  effectiveness, contaminant removal, PMV/PPD, draught and humidity in rooms.
* [Mixing plane](models/mixing-plane.md): steady rotor–stator runs with the rows joined by
  circumferential averages.
* [Mixture model](models/mixture.md): bubbles, sediment, droplets or dust carried in the fluid with
  a slip velocity of their own.
* [Surface tension](models/surface-tension.md): surface tension and contact angles on a free
  surface; physics zones (porous zones, nets, vegetation, propeller disks, fans) also act in
  free-surface runs.
* [Mooring lines](models/mooring.md): catenary, spring and taut lines that hold a moving body, with
  pretension, offset curves and line tensions, and dynamic (lumped-mass) lines with clump weights
  and buoys.
* [Turbulence models](models/turbulence-models.md): standard and RNG k-ε, SST-SAS, the quadratic
  constitutive relation (QCR) and Kato–Launder production, and how to pick among the RANS models.
* [Heat, evaporation and condensation in free-surface
  runs](models/free-surface-heat-and-evaporation.md): temperature in two-fluid VOF runs, and the
  Lee model for a liquid evaporating into its own vapour and condensing.
* [Particles that collide (DEM)](models/dem.md): spheres with Hertz–Mindlin contacts, friction and
  rolling resistance, packed beds and hoppers, with or without the flow.
* [Reynolds stress models](models/reynolds-stress-models.md): the EARSM k-ω for anisotropic
  turbulence at two-equation cost, and the SSG/LRR-ω Reynolds stress transport model
  (experimental).
* [Broadband noise sources](models/broadband-noise.md): where the noise of a steady RANS flow comes
  from (Proudman, boundary-layer power).
* [Solar loads](models/solar-loads.md): the sun's position and light on the model, with shadows and
  glazing, heating the walls.
* [Reacting flow](models/combustion.md): global reactions in a gas mixture, finite-rate and
  eddy-dissipation rates, ignition zones.
* [Liquid wall films](models/wall-film.md): thin liquid films on walls, fed at their edges and by
  spray, with splashing.
* [Rotating zones with a free surface](models/free-surface-rotation.md): frozen rotors and sliding
  meshes in free-surface runs, with what each does to the surface.
* [Full viscous stress at the free surface](models/free-surface-viscous-stress.md): an option of free-surface
  runs for the viscous damping of waves on viscous liquids, with the standing wave it was tried on.
* [γ-Re_θ transition](models/gamma-re-theta-transition.md): k-ω SST with Langtry & Menter's
  four-equation transition model.
* [Elliptic-blending k-ε](models/elliptic-blending-k-epsilon.md): Billard & Laurence's near-wall
  k-ε, always at low y+.
* [k-ω SST in the density-based solver](models/compressible-sst.md): turbulent supersonic and
  transonic flow, resolved down to the wall.
* [An ideal gas in the pressure-based solver](models/compressible-pressure-based.md): air that
  compresses and heats, from Mach 0 to about 0.8, laminar or k-ω SST, steady or in time.
* [Eulerian multiphase](models/eulerian-multiphase.md): the two-fluid model for bubbles, drops and
  particles, with drag, lift, virtual mass and turbulent dispersion, bubble size classes, heat
  between the phases and gas that expands as it rises.
* [Film heat, evaporation and icing](models/film-icing.md): a liquid film's temperature, its
  evaporation into the gas, and ice from freezing droplets and sea spray.
* [Material properties](models/material-properties.md): densities, viscosities, conductivities and
  specific heats that follow the temperature, and the transport of gas mixtures.
* [Scale-resolving turbulence with a free surface](models/free-surface-des.md): DES, LES and SAS in
  free-surface runs, damping of turbulence at the interface, and time statistics.
* [Local viscosity in the turbulence models](models/turbulence-local-viscosity.md): what the models
  take when the viscosity varies with temperature, shear rate or composition.

### Best practice and the validity ladder

FluidCraft checks the whole case against published CFD guidelines (ITTC, ERCOFTAC, COST 732,
NASA TMR and FluidCraft's own validation) and helps you to a valid simulation: the flow regime
and turbulence model from the Reynolds number and inlet turbulence, the Mach number (the lattice
Boltzmann solver and the pressure-based solver with a constant density are incompressible: a
warning from Mach 0.3, with the pressure-based solver's ideal gas as the fix, and from Mach 0.7
that shock waves are missing, also for the pressure-based gas; the density-based solver gets a
warning below Mach 0.3), radiation
or reactions set up on the lattice Boltzmann method (which ignores them), wall treatment, domain
size and blockage, far sides that reflect shock waves, inlet turbulence, cells across the body
(and a Reynolds number the lattice grid cannot resolve, where its forces are indicative only), the
sea and free-surface mesh of a drop, the time step and run length, convergence criteria, and after
a run the residual drop, whether the forces settled (a force about zero is judged against the
largest force of its kind), the wall y+ and whether a grid study gives the numerical uncertainty.
The checks of a run stay while you go on with it (new stopping criteria, `run.more`), and when you
open the case again; when the setup changes afterwards they go, and the next step says to run the
case again. Each piece of advice says why it matters and where it comes from, and offers a fix where
there is one. The advisor is rule-based and runs locally, with no AI service.

Advice never blocks a run. When you deviate on purpose, accept the deviation with your reason;
it is kept in the case file (`[[accepted]]`) and shown as accepted; only advice that is firing can
be accepted, at the node it fires at. The **validity ladder**
in the box above the tree shows where the case stands: *Cannot run*, *Against best
practice*, *Ready to run* (*Rough answer* once a Draft has run), *Valid simulation* (the run
converged and its checks pass) and *Verified* (runs on three meshes, such as Draft, Standard and Final,
give the numerical uncertainty). Open it with
Tools > Best practice…; agents
use `advice.list`, `advice.rules`, `advice.accept` and `advice.revoke`. The rules live in
`advisor/` (fluidcraft-advisor).

The case file stores the objects in tables beside `[tunnel]` (format version 2; version 1
files still open):

```toml
[solver]
mesh = "Lattice"
method = "lbm"          # or "fv_rans"
collision = "cumulant"

[[meshes]]
name = "Lattice"
type = "lattice"
cells = 48

[[stopping]]
name = "Drag coefficient converged"
type = "asymptotic"
report = "Drag coefficient"
window = 0.5            # s of simulated time (basis = "iterations": iterations or time steps)
tolerance = 0.01
relative = true
start = 1.0             # not checked before this time, s

[[reports]]
name = "Drag coefficient"
type = "force_coefficient"
direction = [1.0, 0.0, 0.0]

[[reports]]
name = "Lid drag"               # on named surfaces only
type = "force"
direction = [1.0, 0.0, 0.0]
surfaces = ["Part/Top_lid"]     # "Part/*" is every surface of the part "Part"

[[reports]]
name = "Frontal area Z"         # the part's shadow along Z, m²: no run needed
type = "frontal_area"
normal = [0.0, 0.0, 1.0]

[[reports]]
name = "Lift coefficient"
type = "force_coefficient"
direction = [0.0, 0.0, 1.0]
reference_area = { report = "Frontal area Z" }  # or a number in m²; left out: the frontal area along X
reference_speed = 20.0          # m/s; left out: the inlet's speed
```

**Reference values.** Force and moment coefficients divide by ½ ρ U² A (and L for a moment).
Unless a report sets its own, A is the part's frontal area along X (the area of its shadow, the
same for both solvers), L its larger extent along Y or Z, U the inlet's speed and ρ the fluid's
density. In a 2D case A is the body's chord × the mesh's thickness and L the chord, so the
coefficients are those of the section. A run keeps the values it used in its `run.json`, so reports
of ended runs use them too.

For a lattice Boltzmann case the command line runs it until its stopping criteria are met and writes every
report to `forces.csv`; a finite-volume case runs in Studio or through the MCP server. Changes
to a case are values with stable ids (`report.add`, `object.rename`, `solver.set`, …, the edits
in `src/case.rs` that `api/src/commands.rs` offers as commands), so scripts and other front ends
can make the same changes as the menus.

### Working in Studio

#### Layout, tabs and selection history

Scenes, plots and the Report values open as tabs in the work area. **Right-click a tab** for
*Show side by side*, *Show stacked*, *Close others* and *Close all*; **View > Layout** divides the
work area into Single, Two side by side, Two stacked or Four panes, each showing one tab (click a
pane, then a tab, to put that tab in it; the pane with the outline has the focus). **View > Reset
layout** goes back to one view, and **Link cameras** (View > Layout, or the box at the end of the
tab row) makes two scenes turn, pan and zoom together. The search (Ctrl+K) has *Split view* too.

Studio remembers, for each case file on this computer, its open tabs, the active tab, the selected
node, the open folders of the tree and the layout, and brings them back when you open the case
again; an object that is gone is skipped. This is view state: it is not in the case file, not an
unsaved change and not an undo step.

**Expand all** and **Collapse all** (on a folder's right-click menu and in the View menu) open or
close every folder of the tree. **Back** and **Forward** (Alt+Left and Alt+Right, the mouse's back
and forward buttons, the arrows in the menu row, or the View menu) go through the last 50 nodes you
selected, for instance back to where you were before following an issue link.

#### Undo and redo

**Edit > Undo** (Ctrl+Z) takes back the last change to the case, and **Edit > Redo** (Ctrl+Y or
Ctrl+Shift+Z) brings it back. The Edit menu, the Undo button's hover and the output window say
what the step was in plain words, such as *Undo: delete report "Drag"* or *Undo: set inlet speed
to 30 m/s*. A change made in a panel is one step: one drag of a number field, however long, or
one burst of typing in a field. Undo restores the case, its file and its part; it never touches
results. Agents get the same words: `case.undo` answers with what it took back, and `can_undo`
and `can_redo` name the next steps.

While a case runs, a step that changes only stopping criteria, reports, plots (a residual plot's
normalisation too), scenes, derived parts, field functions or the solver's numerics can be undone
and redone, since the run takes those as it goes, and so can a new Step count, which only the
next Step reads. Any other step waits until the run stops: Ctrl+Z then says so in the status bar, and the message of
a deletion says which it is, "(Ctrl+Z to undo)" or "(undo waits until the run stops)".

**Edit > History…** lists the steps Undo and Redo go through, newest first: what each did, who
made it (*you*, *agent* or *script*) and when. Click a step to go back to just after it in one
move, or, for a step you undid (grey), forward to it; the last row, *Start*, goes back to before
them all. A new change after going back drops the grey steps, as it does for Redo. While a run
goes, the steps it cannot take as it goes are greyed with the reason. Up to 200 steps are kept.

The **Journal** tab lists every command of the session, newest first, also those that failed (in
red, with why on hover) or changed nothing to undo. **Save as macro…** writes the commands that
worked to a file, one per line; **Play macro…** runs such a file on the case open now, each
command a step Undo takes back, and stops at the first that fails. Agents get the same with
`case.history`, `case.undo {steps}`, `case.redo {steps}`, `journal.get`, `journal.save {path}` and
`script.run {path}`.

**Tools > Macro** records what you do as you do it. *Start recording* remembers where the journal
is; a red *Recording* chip with *Stop* shows in the status bar, and the Output window's *Macro*
chip lists each recorded command as it is added. *Pause recording* / *Resume recording* leave out
what you do in between. *Stop and save…* writes the commands since the start to a `.fcj` file:
one command per line as JSON, each after a `#` line saying what it did, so it reads as a list of
steps. *Play…* and *Recent macros* (the last ten) run a macro a few lines per frame, so Studio
stays alive: the status bar says "Playing line 12 of 40" and *Cancel* stops it between lines. A
line that fails stops the play, says which line and why, and asks *Continue* or *Stop*. Agents:
`journal.get` gives `last_seq`, and `journal.save {path, since, paused: [[first, last]], comments}`
writes the same file.

**Right-click a physics > Models…** opens one window with every model group of the physics
(phases, time, turbulence, wall treatment, gravity, density): the chosen model, the other choices
greyed with the reason they cannot be picked now, and the groups FluidCraft chose itself marked
*auto*. Time, turbulence, wall treatment and gravity are picked there (`physics.set`); phases and
density are changed in the physics' properties. Agents read the same choices with `physics.choices`.

#### Copy and paste

**Copy** (Ctrl+C, **Edit > Copy** or a node's menu) puts the selected object on the system
clipboard as text: the line `fluidcraft-clip/1`, then the object as the case file writes it.
**Paste** (Ctrl+V) adds it to this case or another one, in its own folder, named anew when the
name is taken (*Drag coefficient 2*); a boundary or a zone goes into the region you paste on (the
region's node or its Boundaries folder). What it refers to and the case lacks, such as a surface,
a report or a mesh, is left out, and the output window says what. One Undo takes the whole paste
back. The text pastes into a file or an agent's chat too, and back again. **Duplicate** (Ctrl+D)
makes a copy next to the object, named *… copy*. **Paste values** (Ctrl+Shift+V, or right-click >
Paste values) gives the selected object every setting of the object on the clipboard except its
name, its surfaces and other references (the parts, reports, mesh or body it refers to stay what it
has): copy one wall, select four others and Paste values, and they all have its wall settings, in
one undo step. The clipboard must hold one object of the same kind; the entry is greyed with the
reason when it holds another. The Edit menu has Copy, Paste, Paste values, Duplicate, Rename
and Delete for the selected node, greyed with the reason when it cannot, and the search (Ctrl+K)
finds what the selected node's menu offers ("rename", "stop when converged").

Agents get each node's menu with `node.actions {path}`: the same entries in the same order, each
with the command and the parameters that do it, or why it cannot be done.
`clipboard.copy {paths}` gives the clip, `clipboard.paste {clip, region}` pastes it and
`clipboard.paste_values {clip, onto}` pastes its settings onto the objects at `onto`.

#### Importing settings from a case

**File > Import settings from a case…** takes settings from another case file into the one
open, folder by folder: *Physics*, *Materials*, *Boundaries*, *Mesh settings*, *Solver*,
*Stopping criteria*, *Reports*, *Plots*, *Scenes* and *Derived parts*, each with a check box. Before
anything changes the dialog lists what each object of the other case goes to: *Inlet -> Inlet* (this
case has an object of that name, which gets the other's settings and keeps what it refers to),
*Drag force -> new* (added) or *Hull -> no match, skipped*. Boundaries only match by name and are
never added: the matching boundary gets the other's conditions and keeps its own surfaces. A
surface, report or derived part that an added object refers to and this case lacks is left out
(hover the line to see which). The solver folder is the solver method. The whole import is one
undo step and is journaled. Agents use `case.import_settings {path, include, match}` (`include`
lists the folders: `physics`, `materials`, `boundaries`, `mesh`, `solver`, `stopping`, `reports`,
`plots`, `scenes`, `derived_parts`; `match` is `name`) and
`case.import_settings_preview` for the list.

#### Several nodes at once

**Ctrl+click** a node of the tree, or a surface in the geometry scene (its boundary or part), to
add it to the selection, or to take it away again;
**Shift+click** picks the nodes of one folder from the last node you clicked to this one, and
**Ctrl+A** every node of the selected node's folder (all the boundaries of a region, all the
reports). A plain click or **Esc** selects one node again. The status bar says what is selected,
such as *3 boundaries selected*.

When the nodes are of one kind, the properties panel shows the settings they share: an inlet's
speed, a report's direction (X, Y and Z each), a criterion's tolerance. A field whose values
differ is empty and says *varies* with its values on hover; what you type there goes to all of
them, and those that already have the value stay as they are. Words, such as the report a
criterion watches, are shown but set on each object on its own. No-slip walls whose physics has a
solar load share their *solar absorptivity* and *solar transmissivity*; a transmissivity typed
for all of them leaves each absorptivity at most what is left of 1, as on one wall.

Right-click one of them (or use the keys) for their menu: **Delete**, **Duplicate** and **Copy**
act on all of them (Delete and Duplicate on several refinement zones of a mesh too), **Enable**
and **Disable** switch stopping criteria on or off, **Type** gives boundaries one type,
**Combine** joins boundaries of one region into the first (it keeps its settings and takes the
others' surfaces), **Copy conditions from** gives boundaries of one region the type and values of
the boundary you pick (they keep their names and surfaces), **Assign to region…** opens its dialog
with all the selected parts picked, and what each node's own menu has under the same words and
does to that node alone, such as **Stop when converged** on reports. **Rename** is one at a time.
What one of them cannot do is greyed with its reason: Copy with a region among them says *Tunnel:
A region is made by a template*. Each of these, and each value typed for all of them, is one step
that one Undo takes back.

Agents run several commands as one step with `case.batch {commands: [{command, params}, …],
label}`: one undo takes them all back and the journal has one entry. It is all or nothing: when a
step fails, the case is as it was and the error says which step. It takes the commands that
change the case only (not a run, a file or the history). `node.actions {paths}` gives the menu of
several nodes, each entry with the `case.batch` that does it.

#### Drag and drop

Drag a node of the tree onto another to:

- **show a report in a plot**: drop it on the plot; on the **Plots** folder it gets a new plot;
- **stop the run when a report converges**: drop it on the **Stopping criteria** folder (or one
  of its criteria) for a *Stop when converged* on it;
- **draw measurements beside the results**: drop a table on a plot of reports; each of its
  columns is drawn against the first (`monitor.table_series`);
- **put a surface on a boundary**: drop a part, or one of the surfaces the setup tree lists under
  a part, on a boundary; the boundary takes it from the boundary of its region that had it, since
  a surface has one boundary in a region. A surface that is already in a boundary of another
  region is refused, with the region and boundary named: take it out there first;
- **reorder**: drop a mesh, report, plot, scene, stopping criterion or other object on another of
  its folder to put it in that one's place (the others close up).

Drag one of several selected nodes and they all go: three reports dropped on the Stopping criteria
get a criterion each. While you drag, the row that takes it is framed and a hint beside the pointer
says what the drop does (*Show "Drag coefficient" in the plot "Forces"*); where it cannot go the
pointer shows a no-drop sign and the hint says why and where it can go. Esc cancels the drag. Each
drop is one step that Undo takes back, and the journal records it as the command it ran
(`monitor.set_reports`, `monitor.add`, `stopping.add`, `boundary.set`, `object.move`, or a
`case.batch` of them).

Files dropped on the window are opened as before: an STL, 3MF, STEP or SolidCraft file is
imported as a part, anything else is opened as a case. While you hold them over the window, a
note in the middle says which.

#### A folder as a table

**Show as table** in the menu of a region's **Boundaries**, of **Reports**, **Stopping criteria**
or **Meshes** (or a double-click on any of them but Reports) opens a tab with a row per object
and a column per main setting:

| Folder | Columns |
|---|---|
| Boundaries | type, surfaces, speed, pressure, temperature |
| Reports | kind, surfaces, direction, latest value |
| Stopping criteria | on, what it watches, its limit |
| Meshes | kind, size, cells, whether the solver uses it |

A cell that can be set is a field: type a number as in the properties panel (*36 km/h* in a speed
cell is 10 m/s) or tick a criterion's switch; each change is one step that Undo takes back. To
set a column from a spreadsheet, copy the column there, click the cell it starts at and press
**Ctrl+V**: the rows below take the rest, in the order shown, as one step. A value that does not
fit (a word where a number goes) pastes nothing and the status bar says which row. Click a
column's title to sort by it, again for the other way; double-click a name to select the object
in the tree. **Copy as CSV** puts the table on the clipboard, with the units, for a spreadsheet.
While a case runs only the stopping criteria can change; the other tables show the set-up as it
is.

Agents get the same table with `folder.table {path}` (`"regions/Tunnel/boundaries"`, `"reports"`,
`"stopping"`, `"meshes"`; `csv: true` adds the CSV): each cell has its text, its value and unit,
and `edit`, the setting it sets, which `object.set`, `boundary.set` or `stopping.enable` changes.

#### Find in the tree

The line above the tree (**Ctrl+F**, or **Edit > Find in the tree**) shows only the nodes with
the words you type in it, with the folders and nodes they are in, opened. It looks in each
node's name, in what is shown beside it (a boundary's *inlet*, a model's setting) and in the
folders it is in; when nothing there matches, it looks in what kind of thing each node is, in its
tooltip, in the kind's other names and in what STAR-CCM+ and Fluent call it, so *velocity inlet*
finds the inlet and *report plot* the plots; *under-relaxation* finds the solver (its Numerics
hold it) and *first 5 iterations* a residual plot with that normalisation. Below it, three chips
keep only some nodes; with several on, a node must match them all:

- **Problems**: the nodes with a red or yellow dot, what stops a run or is worth a look.
- **Set by you**: the nodes with a value you set instead of the automatic one (what
  `value.list` lists as yours), and the template's objects you changed.
- **Unsaved changes**: the nodes changed since the case was last saved or opened (what
  `version.diff` lists), and the folders of what was deleted.

**Esc** clears the words, and **×** clears the words and the chips; the tree comes back with its
folders open and closed as they were. The filter changes only what the tree shows, never the
case, so it has no command and nothing to undo.

The tree takes the keyboard when you click in it, or press **Enter** in the filter line (then
the first node shown is selected, unless the selected one is shown):

| Key | What it does |
|---|---|
| the arrow keys | as in a file browser: the next or the previous node; into a node that has nodes in it (a region, a physics), opening it, or out of it, closing it |
| Ctrl with an arrow key | opens or closes the node and every folder in it |
| Home, End | the first or the last node |
| a letter | the next node that starts with it; type a few letters quickly for a longer start |

The keys go from node to node; a folder such as Reports opens and closes with a click.
The letters go to the tree while the mouse is over it, so they do not reach the 3D view's keys.
Enter, F2, Del and the other keys of a node's menu work on the selected node as before.

#### Highlight and pick in the 3D views

The geometry scene draws the part in its domain, the box of the case's first region as its panel
shows it: the solver's own sizes while the domain is automatic, your lengths once you set them,
and the floor at the part's lowest point when **Ground at the part's lowest point** is ticked.
Change a side in the region's panel and the outline follows. With the fluid inside the parts it draws
the fluid instead of the box: its walls see-through, with a blue arrow into each inlet and an orange
one out of each outlet, and what you point at and pick is the surface around the fluid.

What you select in the tree is **highlighted** in the geometry scene in the pick colour (pink),
in every case: a boundary's surfaces of the parts and its sides of the domain (see-through, with
bold edges), a part's surfaces, a region's domain (its edges bold) with the surfaces of the parts
in it, the surfaces a force report, a body, a periodic pair, a mesh interface or a surface
control is on, the openings the report of a flow or a pressure drop is on, and the shape of a derived
part or a physics zone. The physics zones (trees, propeller
disks, fans, porous media, rotating frames) and the derived parts that have a shape of their own
(plane sections cut to the domain, boxes, spheres, cylinders, sample grids, lines and points) are
drawn over the geometry scene as thin outlines; the selected one is filled. A zone shows see-through
in the mesh scenes too while it is selected. Selecting one of
these brings the geometry scene to the front, unless a 3D scene is in front already.

The highlight shows over every open **field scene** too: the surfaces of what is selected are
tinted see-through in the pick colour, so the field's colours still show under the tint, and
outlined where they end. It covers what a displayer draws of the parts, the sides of the domain,
the derived parts and the physics zones; sections and isosurfaces are not tinted. In a boundary's panel or a
report's, hover a surface in its list of surfaces to highlight just that one, in every 3D view.
Agents get the same picture from `scene.render` with `highlight`: names of boundaries, parts,
regions, derived parts or physics zones, or surfaces as the setup names them (`"Hull/deck"`, `"Hull/*"`,
`"domain/x-"`). The scene editor's light setting for the glint on surfaces turned to the light is
called **shine**, so that highlight means only this.

It works the other way round too: **pick** a surface in the geometry scene, a click without
dragging, and the tree selects what it belongs to, opens at it and scrolls to it. A surface of a
part selects the boundary that takes it (the part when no boundary does), a side of the domain
its boundary (the region when none does), a derived part or a physics zone itself (a zone by its edges, or
where nothing lies behind it, so a rotating frame never hides the blades in it). The side of the domain a click
picks is the wall you see from inside, behind the part. Hover to see what the mouse is on in a
small label, such as *Inlet (velocity inlet), −X* or *Hull/deck: wall*; right-click for the menu
of that node, the same as in the tree. Where its boundary has other surfaces too, the type of the one you clicked
comes first: *Type of "Opening 2"* changes that opening alone. A drag still turns the view.

#### Texts, clipping, mirrors, views and pictures of a field scene

**Annotations** are texts on the picture. Their words take `{time}`, `{step}`, `{run}`,
`{case}` and `{report:Name}` (or `{report:Name:.3}` for three digits), filled in for the moment
the scene shows; **Insert** in the editor puts one in, and **Show time and step** adds the
usual line. The position is the **Width fraction** and **Height fraction** of the picture. A text
that would lie over the title of a saved picture goes below it, and one over the colour bars on the
screen goes above them.

**Clip planes** (*Add clip plane* > X, Y or Z in the scene editor) cut away what lies on the
side the plane's direction points to, on every displayer that has **Clipped** on. The
**Clipping** button above the view shows the scene whole for a moment. A displayer's **Mirror**
(or the scene's **Mirror at symmetry boundaries**) draws a reflection too, so that a half model
shows whole.

**Views** above the scene keeps how it is seen as a *named view* of the case, which any scene
can take. Right-click the scene for **Copy view** and **Paste view**; **Link views** makes the
open scenes turn together. A **colour bar** is read in the [preferred unit](#preferred-units), or in
the displayer's own **Display unit** (°C, km/h). It can lie along X or Y and be placed by fractions of
the picture, with its own number format; a **custom colour map** is read from a CSV file.

**Save picture…** asks for the size, the text scale and a transparent background, and **Copy
picture** puts the same picture on the clipboard. Agents get these as `scene.render`'s
`width`, `height`, `text_scale`, `transparent` and `view`.

In the tree, a field scene lists its **displayers**; the box beside each shows or hides it
(Ctrl+Z undoes it).

#### Probe a field scene

To read a value off a field scene, press **Probe** above the view (or hold Ctrl) and hover a
surface: the label beside the mouse gives the field the surface is coloured by, its value there,
the point in X, Y, Z and what it lies on, such as *Pressure: −312.4 Pa at X 1.204, Y 0.000,
Z 0.315 m (Hull/deck)*. The value is the one the picture shows: between the corners of the
triangle under the mouse, or the cell's own value where the displayer shows cell values, and
beyond the colour bar's range too. A surface in one colour gives only the point. Sections,
isosurfaces and arrows are named after their displayer; lines and streamlines are not probed.

A click **pins** the value: a marker stays on the surface with its label, and reads again as new
fields come in while the case runs (faint when something hides it). Right-click a pin for
**Create point probe report** (the field over the run: the pressure, the velocity or a component
of it, as shown) and **Create point part** (a point probe derived part, for scenes and plots),
both placed a hair off the surface into the flow, or to remove it. Agents read the same values
with `scene.pick`: the pixel of the picture `scene.render` gives.

#### Saving a case

**File > Save case** (Ctrl+S) writes the case to its file; pressed while you type in a field,
the field takes what you typed first, so the file has it. **Save case as…** (Ctrl+Shift+S)
writes it to another file and goes on working on that one. **Save a copy…** writes a copy to
another file and goes on working on the case's own file, whose unsaved changes stay unsaved: a
snapshot to send to someone or to try something out in. The generated meshes and named versions
go with the case either way. The window's title shows the case's file and its folder; hover the
case's name over the tree for its whole path. Agents save a copy with `case.save` and
`"copy": true`.

#### The Output window, the description strip and the mouse

The **Output** window (the **Output** button at the bottom left opens and closes it) has chips **All / Problems / Agent / Macro**, **Clear** (it empties the window only), **Copy all**
(the lines shown, with their time stamps: the time since Studio started) and, on a line, right-click > **Copy line**. A line about
an object an agent's command made or changed is clickable and selects the node.

**Double-click** a node, or press **Enter** on it, to do what its menu's first entry does: a scene or
plot opens as a tab, an object takes you to its first number field, and a node with nothing to type
in opens its glossary entry. A folder opens and closes with a click.

**View > Description** shows a strip under the properties with what the field under the mouse (or
the one you are typing in) is, with its STAR-CCM+ and Fluent names. Hover a part's rows or the X,
Y and Z before a number for the same text. When the panel is short, point at the field first,
then open **Description** beside **Properties** to read its explanation.

Each kind of node has a small icon in the tree; boundaries show their type (inlet, outlet, wall,
slip wall, symmetry, free stream, sea). A **dot** on the icon says you changed something there (a value you set, an object
you edited); a **ring** says it is not up to date, for example a mesh older than its settings.

**Settings > 3D views and mouse** picks the **Mouse style** of the 3D views (kept between sessions, not part of
the case). *FluidCraft*: left-drag turns, right- or middle-drag pans. *STAR-CCM+* and *Fluent*: left-drag turns,
middle-drag zooms, right-drag pans. In every style Ctrl+left-drag rolls the view, the wheel zooms about the cursor, F
or a double-click fits, **Save view** (the view's toolbar) keeps the view and **R** comes back to it.

The geometry view starts at the part when that is small in its tunnel, together with the zones that stand
beside it, such as trees. An arrow in front of the part shows the way the flow goes. **Fit** shows the entire
tunnel, and **Fit part** frames the part alone.
A mesh or a scene in which the body is tiny, such as a wing section in the middle of a domain 200
chords across, opens on the body, and has the same two buttons. Saved pictures start there too.
The framing follows panel size and projection changes until you move the camera yourself.
Loading a replacement part clears the previous geometry's saved view.
Click a letter on the axis compass to look from that side of the model. For example, **Z** looks
from positive Z toward the part. **Iso** restores the isometric view of the full domain.
The compass appears when the view is at least 300 by 200 points. Saved pictures retain the
standard axes.

Rarely used fields sit behind **More settings** (the automated mesh's growth rate and prism layers
so far); the open state is remembered, a field you set yourself stays shown, and Ctrl+K finds a hidden
field and opens the row.

**Recent cases** (File > Open recent, the start page): right-click > **Pin to the top** keeps a case on top of
the list; hover shows the full path and when it was last saved. Ctrl+K offers "Open recent: <name>".

#### Settings summary

**File > Export settings summary…** writes what the case simulates in words (its physics, what each boundary does, what
the solids are made of), every setting and where it came from (set by you, automatic, built-in default), the objects of the
setup and the automatic values as Markdown (or JSON when the file ends in
`.json`): plain text that diffs well in git and pastes into an e-mail. Agents use `report.summary` with
`format` `md` or `json`; it changes nothing.

#### Comparing with another case

**File > Compare with a case…** (also in Search, Ctrl+K) picks a case file and lists what differs
from the open case, setting by setting, as STAR-CCM+'s Simulation Tree Comparison does for two
simulation files: objects only one case has, and every value that differs, with this case's value
beside the other's. The list can be filtered by words of the setting's path. **Take this value** on
a row puts the other case's value into the open case (an object only the other case has is added,
one only the open case has is removed): one undo step each, so bring over just the changes you want
and take back any with Undo. The other file is only read. Agents use `case.diff {path}` (each row
has its `take` command) and `case.take {path, change}`; `version.diff` still compares versions of
the same case. Relative paths (the output folder, a part's file) are compared as each file reads
them, from its own folder.

#### When a run or a job ends

When a run, a study or a background job (Tools > Jobs) finishes or fails, a notice comes up in the
corner of the window with what it found and **Open results** (the case's plots; for a study, its
table; for a job, its saved states). **Show log** has what a run wrote, and for a job the job queue
with why it ended. When Studio is not the window in front, its taskbar button asks for attention
too, so a long run or a study that ends while you work in another program is not missed. A run or a
study you stop yourself, or a job you cancel, gives no notice, and the notice of a run or a study
goes when the next one starts.

Each row of **Tools > Jobs** has **Show log** (the job's output in a window: its notes, the
iteration table and how it ended, kept as the job runs), **Run again** (the same case and
settings, threads included, as a new job at the end of the queue), **Earlier** and **Later** (a
queued job's place in the queue; the runner takes the queued jobs in that order) and **Cancel**.
The *Threads* column shows the CPU threads the job was submitted with (*auto*: the case's own
value). Agents: `job.log {id, lines}`, `job.move {id, position}` (1: the next to run),
`job.rerun {id}`, and `job.list` gives each queued job's `position`.

#### Exporting the flow field for ParaView

**File > Export flow field…** writes the flow field for ParaView and VisIt: every cell with its
fields as a `.vtu` file (several mesh zones: one file each and a `.vtm` file that opens them
together). Pick the solution in the window: what the scenes show now (the saved state opened, or
the run in memory), or any run of the case with its saved states, also when no run is in memory,
as after opening a case again. **Step** is the latest saved step by default, any step the run
saved, or **Every saved step (time series)**: one file per step in a folder named after the file,
and a `.pvd` file that lists them with their times; open the `.pvd` file in ParaView and press
Play. The **Saved states** list (File > Saved states…) has **Export for ParaView…** on every row,
also for the states of another folder. A lattice Boltzmann run in memory is written by its solver
as one legacy `.vtk` file. (STAR-CCM+: export of a saved state; Fluent: File > Export > Solution
Data.) Agents use `export.vtk` with `run`, `step` (a number, `"latest"` or `"all"`), or `file`
and `folder` as `results.open` takes them.

**Fields** writes every field the solver saved, or the ones you tick: the solver's, the derived
fields (vorticity, Q-criterion, pressure coefficient, …) and your field functions, which are
computed before they are written, so ParaView shows them as Studio does. **Include derived parts**
writes each derived part as a `.vtp` file next to the flow field, named after it
(`flow_Plane 1.vtp` becomes `flow_Plane_1.vtp`): sections, isosurfaces and thresholds as surfaces,
line probes as lines, point probes as points, each with the same fields at its points. **Include
the scenes' streamlines** writes the streamlines of every field scene as lines, and **Surfaces
also as STL** writes each surface part as an STL file in metres, such as an isosurface for CAD.
In a time series each step's parts are blocks of that moment in the `.pvd` file. Agents give
`fields`, `parts` (a derived part by name, or `"Scene/Displayer"` for a scene's streamlines) and
`stl`.

#### Tables: values on parts as CSV

An **extracted table** (Tools > Tables) holds the values of several fields on boundaries and
derived parts, a row per place with its X, Y and Z, for a spreadsheet or a customer. Right-click a
boundary or a derived part and pick **Extract values to table**: a table of the pressure and the
velocity's X, Y and Z there opens as a tab. **Tools > Tables > New extracted table** makes one with
no parts yet, to pick in its panel. Select the table in the tree to set what it reads:
**Parts** (boundaries and derived parts, their rows one after the other), **Fields** (a column
each: any field of the solution, derived fields and your field functions, a vector by its X, Y or
Z or its magnitude), **Values at** and **Solution** (the one the scenes show, or a run and one of
its saved steps). **Values at**: *Face centres* gives a boundary's faces with the values carried to
them from the cells beside them, and a section's or isosurface's pieces, one per cell it cuts, with
that cell's values; *Cell centres* gives those cells at their centres with their own values;
*Vertices* gives the corners with the values the scenes colour them by. Line and point probes give
their points. The tab reads the rows again when you change the table or press **Extract**; **Copy**
puts them on the clipboard for a spreadsheet, **Export CSV…** writes them with the units in the
headings (`X [m]`, `Pressure [Pa]`; an empty cell where a field has no value), and **Export every
saved step…** writes one numbered file per step the run saved. (STAR-CCM+: XYZ Internal Table,
Extract and Export; Fluent: File > Export > Solution Data, ASCII.) Agents use `table.add` (with
`extract`: `parts`, `fields`, `at`, `run`, `step`), `table.extract` and `table.export` (with
`every_step`), and `object.set` with kind `table`.

#### Pictures while the case runs

A field scene can save a picture of itself as the case runs, to make a film of a run or to look
back at how the flow grew: select the scene in the tree and tick **Save a picture every**, with a
number of **steps** or **s simulated** (seconds of physical time), or of **iterations** for a steady
run, and the **Size** of each picture in pixels (1280 × 720 at first). Each picture is a PNG file in
the run's folder, `pictures/<scene>/<step>.png` (`runs/003/pictures/Mid plane/000400.png`), drawn
from the fields of that step with the scene's stored view, colour bars and title, as agents'
`scene.render` draws it. The setting may change while the case runs; the next picture follows
it. The pictures are drawn beside the solver, which does not wait for them; if drawing ever falls
behind, a picture is left out and the output window says so. The run's manifest lists them
(`results.get`, `pictures`). (STAR-CCM+: the scene's hardcopy update; Fluent: a solution
animation saved as picture files.) Agents set a field scene's `hardcopy` (`every`, `unit`
`"steps"` or `"sim_seconds"`, `width`, `height`) with `object.set`.

#### The HTML report

**File > Create HTML report…** (also under Tools) writes one page with the results, the scenes, what was
simulated, where its values come from, the plots and a QA stamp, and opens it in the browser. Its
window ticks the **Scenes** the page draws: each field scene and velocity plane of the case, drawn
as `scene.render` draws it, 1600 × 900 pixels, from the run's saved fields at **Scenes at** (the
latest saved, or any step or iteration the run saved). A scene you untick stays out of the report until
you tick it again; that is kept with the case and undone like any change. The **Plots** list ticks
each plot the same way (a plot's `in_report`): reports, residuals, XY plots and histograms.
**Title** and
**Language** (English or Norsk) are the page's own. (Fluent: Simulation Report.) Agents use
`report.html` with `run`, `step`, `scenes`, `title` and `lang`, and set a scene's `in_report`
(or a plot's) with `object.set`.

The page opens with how far to trust the run, and why: *Not to be used* (the flow it ended with is
wrong somewhere), *Rough answer* (a Draft or a coarse mesh, a run that was stopped, or a value that has
not settled) or *Not verified* (every value has settled, but one case alone does not tell how far they
are from the truth). A line under it counts the errors and warnings, which stand at the end of the
page. Then come the values, first the one Studio answers
the run with, each with whether it has settled in the words of the Report values table, and right
after them the pictures. A report with *a value for each surface* has a row for each under its own.
The page shows your home folder as `~`, as it is made to be passed on.

The **Set-up** section says what was simulated, for someone who has not seen the case: the parts with their
size, the fluid, the solver, how many cells the mesh has and how large the domain is; then what the physics takes
into account, what each boundary does ("inlet, 5 m/s along +X; 20 °C"), what each solid is made of and how much heat
it makes, how solids that touch pass heat on, and whatever else the case has been given (porous and rotating
zones, bodies that move, injectors). *Settings and their source* under it says which values are yours and by what rule
FluidCraft chose the rest, those of the mesh and the order of the solver's schemes too. When the files of the parts have been changed since the run, the page says so.

The page's **Run** section says how the run went: the mesh (its cells and its check), the
numerics with each value marked *yours* or *automatic*, the iterations or time steps, the total
wall time and the time per iteration, the peak memory, what ended the run (a stopping criterion and
what it asks for, stopped by hand, or diverged) and how many orders of magnitude each residual fell.
Time per iteration and memory are what the case's system reports measured (Reports > New report >
System); without them the page says *not measured* rather than guess.

#### Help: F1 and the glossary

Press **F1** with the mouse over a field's name or a node of the tree, or while you type in a
field: the Glossary opens at that word, with what it means and what STAR-CCM+ and Fluent call it.
Without either, F1 explains the node selected in the tree, as **Help > What is this?** does. An
entry this guide says more about has **Read more**, which opens the guide at that section in a
window inside Studio; **Help > User guide** opens the whole guide there, and **Help > Tutorials** the
lessons (the text, and in place of a picture what it shows; the start page's **Learn** row too). A link
there opens the section or the lesson in the same window, with **Back** to return, and any other document
in your browser. Agents look words up with `help.glossary`; its answer gives the section of this guide as
`guide`.

#### Keyboard shortcuts

**Help > Keyboard shortcuts** (the Keyboard page of Settings) lists every key, from the same table the keys and the menus take
theirs from. Ctrl is ⌘ on a Mac.

| Keys | What | Where |
|---|---|---|
| Ctrl+N | New case… | anywhere |
| Ctrl+O | Open case… | anywhere |
| Ctrl+S | Save case (a field being typed in takes its value first) | anywhere |
| Ctrl+Shift+S | Save case as… | anywhere |
| Ctrl+K or Ctrl+Shift+P | Search… | anywhere |
| Ctrl+F | Find in the tree | anywhere |
| Ctrl+, | Settings… | anywhere |
| F1 | What is this? | anywhere |
| Ctrl+Z | Undo | outside fields |
| Ctrl+Y or Ctrl+Shift+Z | Redo | outside fields |
| Ctrl+R | Run | outside fields |
| Ctrl+T | Step | outside fields |
| Enter | Edit or Open the selected node | on the selected node |
| F2 | Rename | on the selected node |
| Ctrl+D | Duplicate | on the selected node |
| Ctrl+C | Copy | on the selected node |
| Ctrl+V | Paste | on the selected node |
| Ctrl+Shift+V | Paste values | on the selected node |
| Del | Delete | on the selected node |
| Ctrl+A | Select all of its folder | on the selected node |
| Esc | the selected node alone again, after several | on the selected node |
| Down | the next node | in the tree |
| Up | the node before | in the tree |
| Home | the first node | in the tree |
| End | the last node | in the tree |
| Right | into a node, opening it | in the tree |
| Left | out of a node, or closing it | in the tree |
| Ctrl+Right | open a node and every folder in it | in the tree |
| Ctrl+Left | close a node and every folder in it | in the tree |
| F | Fit: everything in the view shows | in a 3D view, the mouse over it |
| Alt+Left | Back: the previous selection in the tree (also the mouse's back button) | outside fields |
| Alt+Right | Forward: the next selection in the tree (also the mouse's forward button) | outside fields |

### Download

Ready-made packages for Windows, macOS and Linux are attached to each
[release](https://github.com/Assistance-Systems/fluidcraft/releases). Windows offers
a per-user installer and a portable ZIP. For a portable build, unpack it and run
`fluidcraft-studio` on Linux, `fluidcraft-studio.exe` on Windows or `FluidCraft Studio.app`
on macOS.

* **Windows** users can check the installer or program under *Properties > Digital Signatures*.
  The expected publisher for a signed release is ASSISTANCE SYSTEMS AS.
* **macOS:** the app is not notarised yet. The first time, try to open it, then allow it under
  System Settings > Privacy & Security > Open Anyway.
* **Linux:** needs a Vulkan driver (Mesa or the NVIDIA driver) and `libxkbcommon-x11`, which
  desktop distributions normally have.

### Building from source

```sh
cargo run --release -p fluidcraft-studio            # the app
cargo build --release --features gpu               # the command-line tool with GPU support
```

## AI agents (MCP)

FluidCraft speaks the [Model Context Protocol](https://modelcontextprotocol.io), so an AI agent
(Claude Code, Claude Desktop, Codex, Cursor, …) can set up, run and read simulations.
`fluidcraft-mcp` is an MCP server on stdio. When FluidCraft Studio is open on the same computer it
drives that window, so you watch the agent import the part, change the case and run it, and you can
take over at any point. Without Studio it runs headless (no window) with its own case:

```sh
claude mcp add fluidcraft -- /path/to/fluidcraft-mcp        # Claude Code
```

```json
{ "mcpServers": { "fluidcraft": { "command": "/path/to/fluidcraft-mcp" } } }
```

**The advisor loop.** The server's instructions tell an agent to work with the best-practice
advisor ([Best practice and the validity ladder](#best-practice-and-the-validity-ladder)): once the
case is set up and before `run_start`, `advice_list`; each piece of advice's fix is applied (a fix
is a command, so its tool is the same name with the dots as underscores) or put to you when the
choice is yours; a deliberate deviation is accepted only with `advice_accept` and your reason; and
after the run `advice_list` again, now with the run checks (residuals, settled forces, wall y+).
The agent tells you where the case stands on the validity ladder and what the next step is, and
says so when a result is outside what FluidCraft has validated ([VALIDATION.md](../VALIDATION.md)).

**Prompts.** The server also offers three prompts that walk an agent through this. Clients show
them as slash commands (Claude Code: `/mcp__fluidcraft__wind_tunnel`, with the arguments after
the name):

* `wind_tunnel`, with `part` (the absolute path to an STL, 3MF or STEP file; required), `speed`
  (in m/s, a plain number such as `30`) and `fluid` (air or water), both optional: sets up a
  wind-tunnel case for the part, checks it with the advisor, explains each choice and each piece
  of advice in plain words, fixes it or asks you, runs coarse first, reads the forces and says how
  far the result can be trusted.
* `check_case`: reviews the open case against best practice, explains each piece of advice (why it
  matters, which published guideline it follows), proposes the fixes as commands and applies them
  only when you agree.
* `explain_results`: after a run, reads the reports and plots, runs the advisor's checks on the
  run, and explains the results and their limits.

**Compact tool schemas.** A client that puts every tool definition in the model's context at the
start of a conversation has no room for the full JSON Schemas: the list of the more than 300 command tools
would be over a million characters (more than 250 000 tokens, at about 4 characters per token: an
approximation), because the schema of every tool repeats the definitions of the objects it takes
(`physics_add` alone is about 128 000 characters). By default `tools/list` therefore carries compact
input schemas: every parameter keeps its name, type, description and default, a choice from a short
list keeps its values, and a small object is written out; a parameter that is a big object (a
report, a boundary, a physics) is shown as an object with no properties, and its description ends
with `Full schema: tool_schema {tool: "report_add"}`. The whole list is then a little under
300 000 characters (roughly 70 000 tokens or more, growing with each release), of which over a third are the tools' descriptions. The tool
`tool_schema {tool}` returns the full JSON Schema of one tool, with its definitions, exactly as the
command layer defines it, and the server's instructions tell an agent to read it before it fills in
such a parameter. `fluidcraft-mcp --full-schemas` sends the full schemas in the list instead, for a
client that can take them; `--tools` prints them either way. For a client with a tool limit,
`fluidcraft-mcp --toolset core` lists about 35 tools and reaches every other command through
`command_call` (see [AI agents](ai-agents.md)).

Every tool is a command of the shared command layer (`api/`, crate `fluidcraft-api`), the same
commands FluidCraft Studio uses, so an agent can do what a person can do:

| Tool | What it does |
|---|---|
| `geometry_import` | import the STL part (`unit` m, cm, mm, um, in or ft, guessed when absent), or several STL, 3MF or STEP files at once (`files: [{path, unit}]`), a part each or (`parts: per_solid`) a part for each solid |
| `geometry_import_buildings` | make [building solids from a map file](parts.md#buildings-from-map-data) (an Overpass `out geom` reply or GeoJSON) and add them as a part; `wind_from` turns the model so the wind runs along +X |
| `wind_comfort_prepare`, `wind_comfort_climate`, `wind_comfort_set`, `wind_comfort_plan`, `wind_comfort_start`, `wind_comfort_status`, `wind_comfort_stop`, `wind_comfort_results`, `wind_comfort_report` | [wind comfort for people on foot](models/wind-comfort.md): make the tunnel ready for the buildings, read the wind of the place from a weather file, run the wind from every direction, and get the classes of NEN 8100 or Lawson as numbers and as a page |
| `tool_schema {tool}` | the full JSON Schema of one tool's input, with all its definitions: the tool list carries compact input schemas, so read this before filling in a parameter shown as an object with no properties. The server's own tool, not a command of the shared layer: it needs no case, and it works the same headless and driving Studio |
| `case_open`, `case_save`, `case_new` | `*.fluidcraft.toml` case files, the same ones Studio opens |
| `case_get`, `case_set` | the whole case (simulation tree, problems, grid size, memory, Reynolds number); speed, fluid, initial condition, resolution, collision model, device, flow-throughs |
| `mesh_add`, `report_add`, `stopping_add`, `monitor_add`, `scene_add` | add objects to the simulation tree, as its right-click menus do |
| `node_actions` | what a node of the tree can do, as its menu offers it: each entry's command and parameters, or why it cannot be done now |
| `clipboard_copy`, `clipboard_paste` | copy objects of the tree as a text clip, and paste a clip into the case as one step that one undo takes back |
| `case_undo`, `case_redo`, `case_history` | take back or bring back the last change, or `steps` of them at once; the steps they go through, newest first, each with who made it, when and the command that goes back (or forward) to it |
| `journal_get`, `journal_save`, `script_run` | every command of the session (who asked, whether it worked); save the ones that worked as a macro (JSON lines) and run one again |
| `case_batch` | run several commands as one step, all or nothing: one undo takes them all back, and the journal has one entry |
| `folder_table` | a folder's objects as one table (`regions/<region>/boundaries`, `reports`, `stopping`, `meshes`): a row per object, a column per main setting, each cell with the setting it sets; `csv: true` adds it as CSV |
| `object_get`, `object_set`, `object_patch`, `object_rename`, `object_duplicate`, `object_delete`, `object_move` | read and change any object (mesh, stopping criterion, report, monitor, scene); `object_patch` changes some of its settings, by name: `{"kind": "mesh", "name": "Automated mesh", "changes": {"base_size": "12 mm", "controls.no_prism_layers": true}}` |
| `solver_set`, `solver_use_mesh`, `stopping_enable`, `monitor_set_reports`, `monitor_normalisation` | solver method and mesh, criteria on/off, plot contents, how a residual plot scales the residuals (`solver`, `first_5`, `off`; a steady run's residual limit reads them so) |
| `mesh_plan`, `mesh_generate`, `mesh_export`, `mesh_make`, `mesh_cancel`, `mesh_clear`, `mesh_status` | the automated mesh's sizes before meshing (with the cells planned and the mesher's limit); make a mesh to check it; Export mesh (any mesh of the case, as a .vtu file for ParaView or an OpenFOAM polyMesh folder; also in the right-click menu of a mesh, which asks where); Generate mesh (with `wait_s`, answer while it is still meshing with where the mesher is) and Cancel meshing; Clear generated mesh (keep the mesh with the case, so runs use it); whether a mesh is up to date and why not, with its cells and quality, and where the mesher is while it is being made |
| `advice_list`, `advice_rules`, `advice_accept {rule, node, reason}`, `advice_revoke {rule, node}` | the best-practice advisor: the case's place on the validity ladder with the next step, and every piece of advice with why it matters, the published guideline it follows and a fix as a command (after a run also the run checks); every rule it checks; accept a deviation on purpose with your reason, or take the acceptance back |
| `run_start`, `run_status`, `run_stop` | runs go on in the background until the stopping criteria are met; `run_status {wait_s, until_end}` waits |
| `run_log` | the run's output as the Output window shows it: its notes, how it ended and the iteration table (a row of residuals about once a second); `since` gives only what is new |
| `run_initialize`, `run_more`, `run_step`, `run_clear` | Initialize the solution without running it; Run and Step on the solution of a run that has ended: go on until the stopping criteria are met (or at most `steps` more), or run `n` steps whatever they say; clear the solution (its fields, or only the history the plots show) |
| `report_get {run?}`, `report_history {max_points?, run?}` | the Report values table (every report's latest value, mean, minimum and maximum over the last quarter, unit, samples, source and reference values; also before a run), and every report's history. A report added after a finite-volume run has its value at once (`made_after`: the flow the run ended with), in a case opened again too, from what the run saved. Where that cannot give one (what is on a boundary, in a run of a version that did not save it), `pending` says so |
| `report_compute {names?, run?, step?}`, `report_export {path, run?}` | compute reports on request, from the session's run, a stored run or an earlier step, with a line per report in words ("Drag force = 12.31 N (run 3, step 4000)"); frontal areas need no run. `report_export` writes the Report values table as CSV |
| `plot_add {type, name?, parts?, x?, fields?, steps?, reports?}`, `plot_data {name, run?, max_points?}` | add a plot: `xy`, an XY plot of `fields` (names, or `{"name": "Velocity", "component": "x"}`) on `parts` (line probes, derived surfaces, boundaries) against `x` (`distance`, `x`, `y`, `z`), from the flow or the saved `steps` of the run; or `monitor`, a plot of `reports`. `plot_data` gives a plot's points, series by series with their units (an XY plot's also with the steps it read and what it could not draw) |
| `plot_render {name, width?, height?, run?}`, `plot_export {name, path, format?, width?, height?, run?}` | a plot as a PNG picture (1200 × 600 unless sized), with its axis titles, series, number of points and latest values; `plot_export` writes its data as CSV (units in the headings) or a PNG or SVG picture, by the file's extension or `format`. With `run`, from a stored run |
| `units_get`, `units_set {preset?, quantity?, unit?, scope?, reset?}` | the preferred units (a unit per kind of quantity, with an example and the choices) and choosing them: a preset ("SI", "SI (mm, km/h, °C, kN)", "US (ft, kn, °F, lbf, psi)") or `quantity` "speed" with `unit` "km/h"; `scope` "case" saves them in the case. A preference: no undo step, no journal entry; values stay SI |
| `scene_render {scene?, plane?, width?, height?, run?, step?, highlight?}` | a field scene's picture (or the velocity magnitude on a mid plane) as a PNG image, and what each of its colour bars spans (`colour_scales`, in the field's own unit; `bar_in` is there when the picture's numbers are in another); `highlight` draws boundaries, parts, regions, derived parts or physics zones in the pick colour, as Studio shows what is selected |
| `scene_add_displayer {scene, parts, color_by?, name?}` | Show in scene: one surfaces displayer of boundaries, parts, derived parts or physics zones (by name or tree path, such as `"regions/Fluid/Hull"` or `"regions/Fluid/zones/Fan"`) or surfaces (`"Hull/*"`) added to a field scene, coloured like its first displayer unless `color_by` says how |
| `scene_pick {scene, x_px, y_px, width?, height?, run?, step?}` | what a field scene's picture shows at a pixel: the point (m), the boundary, part or displayer, and the value of the field there, also in words ("Pressure: −312.4 Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)"), as Studio's hover probe reads it |
| `report_html {path?, run?, step?, scenes?, title?, lang?}` | the HTML report of the case and a run (the session's own, or `run`), with the scenes whose `in_report` is on drawn from the run's saved fields at `step` (its latest by default) |
| `table_import {path, name?, delimiter?}`, `table_reload`, `table_get`, `table_set_unit`, `monitor_table_series` | file tables (Tools > Tables > Import CSV): measurements from a CSV file kept with the case, read again, their rows and units, and drawn in a plot beside the reports |
| `table_add`, `table_extract {name, max_rows?}`, `table_export {name, path, every_step?}` | extracted tables (Tools > Tables > New extracted table; `table_add` with `extract`): fields on boundaries and derived parts, a row per face centre, cell centre or vertex with X, Y, Z; the rows from the run's fields (the first 1000 unless `max_rows`), or a CSV file with the units in the headings, also one numbered file per saved step |
| `scene_show_state {state}`, `scene_animate {scene, path}` | show a saved state of a run in every field scene (view state: no undo step); write a scene over the saved steps as numbered PNG pictures and an MP4 when ffmpeg is installed |
| `scene_blender` | a field scene over every saved time step, rendered photo-realistically by Blender (Cycles) to an MP4 video or PNG, with colour bars and time; the `.blend` file stays to adjust by hand |
| `export_ensight {path, run?, steps?, fields?}` | the flow field as an EnSight Gold case (C Binary): `.case`, geometry and one file per variable, one value per cell. With `run`, the saved states of that run (`steps`: "all", "latest" or a list) as a time set; without, the live run's fields now. Studio: File > Export flow field (EnSight) |
| `export_results`, `export_vtk`, `export_forces {path, run?}` | forces.csv, PNG slices, VTK for ParaView; `export_vtk` writes the run in memory or any saved state of any run (`run`, `step`; `"all"` for a time series with a `.pvd` file); `export_forces` writes every report's history to a CSV file with units in the headings ("Drag force [N]"), as Studio's File > Export reports (CSV) does, from the session's run or a stored one (a report with a value for each surface has a column for each after its own) |

Runs use the same engine as Studio (`fluidcraft_api::run`): initialisation, stopping criteria
and reports behave the same whoever starts the run.

`fluidcraft-mcp --tools` prints every tool with its full JSON Schema. `--headless` never connects to
Studio, `--connect PORT` drives the Studio listening on PORT, and `--full-schemas` (with either, or
alone) sends the full schemas in `tools/list` instead of the compact ones.

Studio opens a control channel for this on 127.0.0.1 (port 27979, or the next free one up to
27994) and logs the port in its Output panel; every agent command shows up there too. Only
programs of the same user can use it: a client must send a 256-bit token that Studio writes to a
file only that user can read (`~/.local/share/fluidcraft/control` on Linux,
`~/Library/Application Support/FluidCraft/control` on macOS, `%LOCALAPPDATA%\FluidCraft\control` on Windows). Environment variables: `FLUIDCRAFT_CONTROL=off` keeps the channel closed,
`FLUIDCRAFT_CONTROL_PORT` picks the port, `FLUIDCRAFT_CONTROL_DIR` moves the token files.

## Reporting a problem

Help > Report a problem opens a window with what would be reported: your description, the
FluidCraft version, your operating system, and the last lines of Studio's log. You can copy it,
save it as a file, or open it as a prefilled issue on GitHub (you need a free GitHub account and
send it yourself there). FluidCraft sends nothing on its own (apart from the update check, see Updates). If Studio crashes, a crash report is
saved in FluidCraft's data folder (`crashes`) and offered the next time Studio starts; Dismiss crash
deletes it. Your home folder and user name are replaced by `~` and `<user>`. Case files are never
included: attach one by hand on GitHub if it helps.

## Updates

At start, Studio asks GitHub for the latest published release of FluidCraft. If it is newer than
the version you run, a note in the corner offers Download (opens the release page in your browser),
Later, and Skip this version. Nothing is downloaded or installed for you, and nothing about you,
your computer or your cases is sent: it is a plain request for a public page, the same as opening
the release page in a browser. The request is made with the `curl` program that Windows 10 and later,
macOS and most Linux installs have; without it, or without a network, nothing happens. Settings >
Appearance > Updates switches the check off and has Check now; the command palette (Ctrl+K) has
Check for updates.

## Validation

The validation cases, their references and FluidCraft's results are in
[VALIDATION.md](../VALIDATION.md); the README has a summary with the status of each case.

**Not for safety-critical work.** FluidCraft is alpha software. Do not base safety,
design-approval or certification decisions on its results. A finite-volume run that moves a
free body (a lifeboat drop) records the body's motion (`body.csv` in the run folder).

A free-surface finite-volume run also records the pressure on the case's hull panels after every
time step (`panels.csv` and `panels.json` in the run folder). The panels are boxes in the body's
own coordinates, laid out over the hull's mesh faces at the first step: about the panel size
along the hull and in height, and port and starboard apart (each side's panels reach across that
side's whole width). Each gets the area-averaged pressure of the faces in it, as gauge pressure
with zero at the domain's open top (the air above the water adds a few hundred pascals), and its
wetted area (the faces whose cells are at least half water). A case records at most 5000 panels:
a panels object whose panels would make more is left out, and the run says so. The report lists
the panels with the highest peaks, with the time of the peak, its 10–90 % rise time and the
wetted area then, and warns when the time steps or the mesh do not resolve the worst peak or the
record misses part of the run. Slamming is not validated either (in the wedge drop test the peak
force is 1.7 to 1.8 times the measurement), so the panel pressures are for information only.

## What the lattice Boltzmann solver does

| Part | Method |
|---|---|
| Lattice | D3Q19 (TRT) or D3Q27 (cumulant), with shifted populations for accuracy; single precision, or double with `--double` or in the solver's settings |
| Collision | TRT (two-relaxation-time) with magic parameter Λ = 3/16; in LES mode, regularised collision with the Smagorinsky model, the shear-improved one where a plume rises ([Lévêque et al. 2007](models/lattice-gas.md#how-it-works)). Or the cumulant collision (Geier et al. 2015) on D3Q27, built for very low viscosity |
| Equilibrium | Incompressible model of He & Luo (1997), so density acts only as pressure |
| Curved walls | Linear interpolated bounce-back (Bouzidi et al. 2001), using exact wall distances from the geometry |
| Walls with large cells | The friction of the [law of the wall](models/lattice-wall-law.md) (Reichardt 1951), given by walls that slide with the fluid (after Asmuth et al. 2021), where the turbulence model is on and the Reynolds number is 500 000 or more |
| Forces | Momentum exchange on every wall link |
| Inlet / outlet | Velocity faces by velocity bounce-back (moving-wall form, exact mass flux per link). Where the speed changes along the face, a link lets in what the two cells it joins carry on, so a wind over land keeps its profile; pressure outlet by regularised non-equilibrium extrapolation (Latt et al. 2008), [in still air](models/lattice-gas.md#still-air-and-open-sides) by anti-bounce-back (Ginzburg et al. 2008) |
| Atmospheric wind | An inlet's wind profile (`boundary.wind`) is the log law above the ground, on the inlet faces and in the starting field; the inlet's speed is the wind at its reference height. With [gusts](models/gusts.md) it has the swings and the stress of a wind over that land (Kraichnan 1970; Townsend 1976), and a rough ground holds it back |
| Other faces | Periodic, symmetry (free-slip mirror), no-slip wall; optional sponge layer that absorbs pressure waves (on by default in `tunnel`, but not in still air) |
| Local refinement | [Boxes inside each other](models/lattice-refinement.md) with cells of half the size and half the time step, clear of the sides of the tunnel or standing on its ground, a wall or a mirror. Handed over as density, velocity and strain rate (Filippova & Hänel 1998), between the cells with their gradients (Geier, Greiner & Korvink 2009) |
| Physics zones | [Trees, porous media, fans and propeller disks](models/lattice-zones.md) as forces in the cells they cover (Guo, Zheng & Shi 2002), with resistances solved for in the step (Guo & Zhao 2002) |
| Smoke, gas and heat | [Carried](models/lattice-gas.md) with the fluid that the lattice's own populations take from cell to cell, so nothing of it is lost: a finite volume whose faces are the links of the lattice, of the third order between limits (Leonard 1991). Its lift is a force in the cells |
| Geometry | Analytic shapes and STL meshes (binary or ASCII). Voxelised by winding number, so parts, bodies and shells that overlap make their union and a surface with [small faults](known-limits.md#importing-geometry-parts) still holds, with wall distances from exact segment–triangle intersection |
| Output | Force history (CSV), PNG slices, legacy VTK for ParaView; photo-realistic pictures and videos through Blender (Studio: Tools > Render in Blender) |
| Parallelism | Multithreaded on the CPU (rayon), or on the GPU with wgpu (`--features gpu`) |

## Quick start

```sh
cargo build --release
# Optional, faster on your own machine:
RUSTFLAGS="-C target-cpu=native" cargo build --release

# Put a part in the wind tunnel (STL in millimetres, 15 m/s air)
./target/release/fluidcraft tunnel part.stl --scale 0.001 --speed 15 --cells 32 --out run1

# Re-run the validation cases
./target/release/fluidcraft validate poiseuille
./target/release/fluidcraft validate cylinder --case 1 --n 20
./target/release/fluidcraft validate cylinder --case 2 --n 20
./target/release/fluidcraft validate sphere --n 16 [--stl]
```

### Thermal walls and the reference pressure

A wall's *Heat* choice (physics with heat) is *Temperature*, *Heat flux*, *Adiabatic* or
*Convection to surroundings*: the wall gives the fluid q = h (T ambient - T wall), with the
*Heat transfer coefficient* h (W/(m²·K)) and the *Ambient temperature*, and the wall temperature
is the fluid's next to it. A *Thin wall* (thickness t, conductivity k) on a temperature or
convection wall adds the layer's resistance in series, 1/h_eff = 1/h + t/k (a heat flux passes
through it unchanged, and the layer stores no heat). The commands are `boundary.thermal` and
`boundary.thin_wall`. The density-based and free-surface solvers do not have convection yet.

Every physics has a *Reference pressure* in its *Reference values* group beside gravity
(automatic 101 325 Pa; `physics.set` with `reference_pressure`, or `value.set`): the pressures
you enter and read are gauge pressures relative to it, and an ideal gas works with the absolute
pressure, reference plus gauge.

### Initial conditions

A finite-volume run starts from the physics' *Initial conditions* (Studio: *Physics → Fluid →
Initial conditions*), or from a region's own (the region's panel: *Initial conditions* other than
*As its physics*):

| Start | What it does |
|---|---|
| Uniform velocity | The same velocity everywhere (a wind tunnel's speed until you change it) |
| From the inlets | The first inlet's flow everywhere: its speed along its direction, a wind profile's speed at each height; at rest without an inlet |
| Expressions of x, y, z | Each velocity component an expression of the position (m) with units: `10 m/s * z / 2 m` is 10 m/s at z = 2 m; a plain number is m/s. Parameters cannot be used in it yet |
| Calm water | A free surface's liquid at rest below the water level, with hydrostatic pressure |

With one incompressible fluid it also starts at the *Initial pressure* (gauge, Pa; 0 by default)
and with the *Initial turbulence*: the first inlet's (the default), or an intensity and turbulent
viscosity ratio of its own, of the starting speed. **Start from**, below, says whether the run
first makes the starting velocity divergence free, whichever start it is. Agents:
`physics.set {name, initial}`, `initial.set {physics, initial, pressure, turbulence,
turbulence_from_inlet}`, `region.initial {region, initial}`.

### A stream with a free surface

A towing tank, a river round a pier or a hull held in a current has water that comes in at one end
and leaves at the other, with air above it:

* The run starts from *Calm water* at the height where the water stands.
* The velocity inlet has an **Inlet water level** (m against gravity): water comes in below it and air
  above it, both at the inlet's speed. Left empty (*Whole inlet*), water comes in over the whole
  height, as from a pipe.
* The far end is a *Calm sea* at the same level. It has the pressure of still water outside, so the
  stream passes through it and the water stays. A pressure outlet has the same pressure from top to
  bottom, and the water that stands against it runs out: that suits an edge the water falls over, or
  the open air at the top.

Such a run starts with the stream in it. Wave damping zones hold the water level and let the stream
pass. The check before the run warns when water comes in above the calm water, when an outlet drains
it and when a run starts without any water, each with a one-click fix: the way to make a towing tank
of a wind tunnel whose physics gets a free surface. On an imported mesh, whose surfaces only the
solver knows the shape of, the run itself says so when it starts. Agents: `boundary.water_level
{region, name, level}` (`null` for the whole inlet), `boundary.set` with `{"type": "calm_sea",
"level": 0.0, "pressure": 0.0}`.

A lattice Boltzmann tunnel run starts from one of three initial fields (Studio: *Physics → Fluid
→ Initial conditions*, offered when the lattice Boltzmann solver runs; command line: `--init`;
case file: `[tunnel.init]`). Where the inlet has a wind profile, the free-stream start has it
too:

| Mode | What it does |
|---|---|
| `freestream` (default) | Inlet velocity and uniform pressure everywhere, no start-up ramp |
| `precursor` | A simplified run first: laminar (no turbulence model), TRT on D3Q19, Reynolds number capped (500 by default, lower if the grid needs it for stability), on a grid with half the cells across the part. Its velocity and pressure field is interpolated onto the full grid, and the full model starts from there |
| `rest` | Fluid at rest, inlet speed ramped up over half a flow-through (the behaviour before 0.3) |

Each of them starts with a weak swirl across the wind, round the part (*Start disturbance*, 2 % of the
wind's speed in a new case). A real wind is never quite even. A ball, a mast or a box is the same on
both sides, though, and lies evenly on the lattice, and without anything uneven its wake stays even
for more than thirty lengths of the part, longer than most runs: no vortices show, and the drag is
lower than that of the developed flow. The swirl leaves with the wind in the first flow-through. 0
turns it off, and a case file from before this setting, which says nothing of it, has none.

```toml
[tunnel.init]
mode = "precursor"
disturbance = 0.02    # share of the wind's speed, 0 for none

[tunnel.init.precursor]
collision = "trt"     # or "cumulant"
coarsen = 2           # 1 = same grid, 2 = half the cells across, 4 = a quarter
max_reynolds = 500.0
flow_throughs = 1.0
```

A finite-volume run starts from the physics' starting velocity, and **Start from** (under
*Initial conditions*) says how: *Potential flow* makes it divergence-free and tangent to the
walls before the first iteration (automatic for steady runs, so the first pressure correction
does not take the whole mismatch of a uniform start around the parts), *Uniform velocity* takes
it as it is (automatic for runs in time). It is an automatic value of the physics: hover it for
the rule, pick the other to lock it (`value.set` on `physics/<name>`, field `start`).
**Initialize** on the ribbon's Solve tab sets the solution up this way without running it, so you can look
at the start in the scenes; Run and Step go on from it (`run.initialize`).

### On the GPU

The same solver also runs as a wgpu compute shader (`src/lbm.wgsl`), on Vulkan, Metal or
DX12. Build with the `gpu` feature and add `--gpu` to run on it:

```sh
cargo build --release --features gpu
./target/release/fluidcraft tunnel part.stl --scale 0.001 --speed 15 --cells 48 --gpu
./target/release/fluidcraft validate sphere --n 20 --gpu

# check that CPU and GPU give the same answer on your machine
cargo run --release --features gpu --example gpu_check
```

The CPU sets up the geometry, the GPU runs the time steps, and the state is copied back only
for images, VTK output and force read-out.

`--gpu` runs on the GPU and stops with an error if the GPU cannot be used. Without it, `validate`
and `tunnel` run on the CPU, while `run` and `study` use the GPU when the case asks for it
(`[solver]` `gpu`, on by default) and the build has GPU support, and fall back to the CPU, with a
warning, when the GPU cannot be used. `--cumulant` (the cumulant collision on D3Q27 instead of TRT
on D3Q19) and `--double` (double precision, on a GPU only where it computes in 64-bit) go with
`validate` and `tunnel`; `run` and `study` take the collision and the precision from the case's
`[solver]`. The command line runs lattice Boltzmann cases only: `run` and `study` refuse a case
with a finite-volume solver (open it in Studio, or run it with the MCP server). Wrong usage, such
as an unknown command or a value that is not a number, ends with exit code 2 and says what is
wrong; `fluidcraft --help` lists the commands, and `fluidcraft tunnel --help` (or `--help` after any
other command) shows that command's options without running anything.

On a computer without a graphics card the driver may offer one that it imitates on the CPU (llvmpipe,
Microsoft Basic Render Driver). It is slower than the solver for the CPU, so a case goes to the CPU
there, in Studio too, and FluidCraft says so before the run. Only `--gpu` takes it.

`tunnel` options:

| Option | Meaning | Default |
|---|---|---|
| `--scale` | Factor that converts STL units to metres | 1 |
| `--speed` | Free-stream speed, m/s (flow along +x) | 10 |
| `--nu` | Kinematic viscosity, m²/s (air 1.46e-5, water 1.0e-6) | 1.46e-5 (the library's air) |
| `--rho` | Density, kg/m³ | 1.225 |
| `--cells` | Grid cells across the part's largest frontal size | 32 |
| `--passes` | Flow-throughs of the tunnel to simulate | 3 |
| `--out` | Output folder | out |

The run reports the Reynolds number and the relaxation time τ. If τ falls below 0.51, the flow
is under-resolved on that grid, so the LES model switches on and the numbers should be read
as indicative. From a Reynolds number of 500 000 the walls then take the friction of the
[law of the wall](models/lattice-wall-law.md); in a case, *Wall treatment* in the physics can
say otherwise.

## Example: 20 mm ball in water

```sh
./target/release/fluidcraft tunnel examples/demo/sphere.stl --scale 0.02 --speed 0.05 \
    --nu 1e-6 --rho 1000 --cells 16 --out results/tunnel_sphere_re1000
```

![Wake behind a sphere at Re = 1000](../results/tunnel_sphere_re1000/speed_xy.png)

This is Re = 1000 on 16 cells per diameter, far coarser than the flow needs, so the LES model
switches on. The run is stable and the wake looks right, but C_D comes out at 0.75, while
standard correlations give about 0.44. At Reynolds numbers like this one the LES mode is
qualitative only: see the turbulent test in [VALIDATION.md](../VALIDATION.md#6-turbulent-flow-square-cylinder-at-re--22-000-not-validated-yet).

## Meshes for the finite-volume solver

The automated mesh has prism layers around the part (or, with the fluid inside the parts, on the
walls of their hollows: [Internal flow](models/internal-flow.md) has its sizes). Its sizes follow the part, and each says
why it has its value (`mesh.plan`). The mesh's panel lists them all, each **Auto** or **set by
you** with **Reset**, as STAR-CCM+'s default controls do; type a value of your own in the box:

| Row | Automatic | Yours to set |
|---|---|---|
| Mesher | Trimmed (hexahedra) | **Polyhedra**, **Tetrahedra** or **Advancing layers** (sharp edges) |
| Base size | a fifth of the part's length | in metres; every other size follows it. The largest cells come out that large or a little smaller, to fill the domain a whole number of times |
| Surface cell size | the base size halved four times (6.25 %), and more on a [thin part](#parts-that-are-thin-for-their-length) | in mm, or **% of base**, which follows the base size |
| Curvature refinement | off; 12 on a thin part | points per circle, 4 to 200 (36 is common), or 0 for off |
| Gap refinement | off; inside the parts 8 (4 at Draft, 16 at Final) | cells across a narrow gap, 1 to 50 (2 or more is usual), or 0 for off |
| Minimum surface size | an eighth of the surface cell size; a quarter where a thin part gets finer cells by itself | in mm or % of base: the finest cell the two refinements make |
| Wake refinement | on: finer cells behind the parts | **Off** for none |
| Wake direction | the flow direction, along the axis nearest to it (+X in a wind tunnel) | +X, −X, +Y, −Y, +Z or −Z |
| Wake length | 2 part lengths past the parts | in part lengths, up to 100 |
| Spread angle | 0°: a box as wide as the parts | 0° to 60° on each side |
| Wake cell size | the base size halved twice (25 %) | in m, or % of base |
| Growth rate | 1.2 (four cells of each size before it doubles) | 1.05 to 2 |
| Prism layers | as many as fill the total thickness (at most 12, 20 for a resolved wall) | a count; 0 makes none |
| Target y+ | what the wall treatment wants (30 when the layers cannot grow from 1) | any; the first layer follows |
| First layer thickness | from the y+ and a flat plate's skin friction | in mm; the y+ follows |
| Prism layer ratio (stretching) | what fills the total thickness (1.05 to 1.5) | 1 to 2; the layer count follows |
| Prism layer total thickness | up to 0.45 of the surface cell | in mm or % of base; the ratio, else the first layer, follows |

### Parts that are thin for their length

The sizes follow the part's length, so few cells would lie across a part that is thin for it: one through a wing 6 m
long and 1 m wide, where a car has ten. The mesh then hardly has the nose the air turns round, and the lift and the drag
are wrong, however well the run settles. FluidCraft looks at the parts' mean thickness, twice their volume over their
surface, and where it is little for their length

* halves the surface cells more than four times, until two or three lie across the mean thickness at Standard. It stops
  where the parts would get more cells than a cube as long as they are;
* gives them finer cells where they curve, as at the nose of a wing (12 points per circle).

That wing at 8.2° in a wind of 47 m/s gets 1470 N of drag on 86 000 cells that go by its length, and the run settles. A
wind tunnel gave 260 N, and 4950 N of lift. On the 362 000 cells that Standard gives it, it gets 300 and 5370 N. The drag
of a wing asks for more cells still: run it at Final too, and the numbers under the run say
[how far the mesh decides it](#a-run-from-start-to-answer).

Where too few cells lie across all the same, at Draft, with a size of your own or on a large thin plate, the advice says
so before you run and offers the size it needs. It says nothing of a sign, a tube or another part that stands across the
flow. Its drag comes from the pressure on its front and the wake behind it, and hardly changes with the cells across its
thickness: a tube 48 mm thick and 1 m long has a drag coefficient of 0.86 at Draft and 0.82 at Standard.

A plate or a blade that is thinner than a cell is still whole in the mesh. A layer of cells goes out for it, and the walls
on either side of that layer are drawn onto its two sides. What is thin both ways, as a mast or a wire is, is left out
where the cells are about twice as large as it is thick. The mesh says where that is and which cell size puts it in, and
refuses a part that would be gone altogether. The polyhedral and tetrahedral meshers and the lattice leave thin plates
out too, and say so. The advancing layer mesher keeps them.

### The room around a part

An inlet lets the air in at the same speed all over, also right before a part, where the air would have slowed down. The
sides leave less room to go past it. Both raise the drag of a blunt part when they are close: with 2 part lengths to the
inlet and to the sides, a cube on the ground had 37 % too much and a disc across the wind 18 %. An automated mesh
therefore gives each part the room its front asks for, so that a blunt part has at most 6 % too much. In part lengths:

| Part | To the inlet (−X) | To the sides |
|---|---|---|
| A wing along the wind | 2 | 2 |
| A car on the road, 4 × 1.8 × 1.4 m | 2.9 | 2 |
| A disc across the wind | 6 | 3.1 |
| A cube in the air | 5.5 | 3.1 |
| A cube on the ground | 8 | 4.3 |

The outlet is 6 part lengths behind every part, and the **Domain** rows of the region show the lengths. A part on the
ground needs more room than one in the air, since the air goes round it on three sides instead of four. When you set the
domain yourself, the advice says how much too high the drag of a blunt part comes out in it, and offers the room it
needs. A streamlined part, as a wing or a sports car, is held up much less.

The lattice Boltzmann solver's own tunnel is narrower, because its cells are all of one size at first: 2 frontal sizes to
the inlet and 1.5 to the sides. A cube in the air had 30 % more drag in it than in the room of the table, and the advice
says so there too. A larger domain costs few cells when only those round the part are fine (**Local refinement**).

**Mesher** picks the kind of cells (STAR-CCM+'s Trimmer, Polyhedral, Tetrahedral and Advancing
Layer meshers). The first three start from the same octree of cubes, refined by the same sizes. **Trimmed** (the
default) makes hexahedra: the fastest per cell.
**Polyhedra** make a cell round every corner and every centre of the octree's cubes (about 2.3
times as many cells as the trimmed mesh at the same sizes), mostly of 14 faces, so each has 14
neighbours instead of 6; they cost more per cell. **Tetrahedra** cut the octree's lattice into 12
to every cube and are the most robust round difficult shapes. Both put their points on the part's
surface, so there is no snapping (a polyhedral cell at the wall has one wall face), and the cut can
leave a few small cells on the wall that the quality check reports. Both build the tetrahedra
first, so they stop at fewer cells than the trimmed mesh's 20 million: about 19 million
tetrahedra or 3.5 million polyhedra (`cell_limit` in the plan says which). Prism layers stand
on the walls of all of them. On a tetrahedral or polyhedral mesh they are made the way STAR-CCM+
makes them: the part's surface is inflated by the thickness of the stack, the mesh is cut against
the inflated surface, and the stack is extruded from there back to the part (on a tetrahedral
wall over its triangles, on a polyhedral one over its wall polygons), so a stack has its whole
thickness wherever the surface can be inflated by it. Where a stack cannot stand (a sharp edge
the cut chamfers, a feature thinner than a few cells) the wall face has no layers, and the
mesh's warnings say how many. A part that is not closed, or touches another part or a side of
the domain, or would have more than 3 % of its wall faces bare, gets its layers grown into the
cut mesh instead, where a polyhedral wall cell (the dual of one wall point) is thin and the
stack is thinned to fit; the warnings say why, and on how many wall faces the stack carries
under half the planned thickness. Agents set the choice with `value.set`
field `mesher` (`"trimmed"`, `"tet"`, `"polyhedral"` or `"advancing_layers"`); in the case file it
is `controls.mesher`.

**Advancing layers** is the one to pick for a part with sharp edges: a box, a building, a wing with a
sharp trailing edge, a car made of blocks. It works the other way round. First it lays even
triangles on the part, with every sharp edge and corner as an edge and a corner of the mesh. Then the
prism layers grow out from there. Round every edge that turns outwards by more than 50° they go like a
fan, round a corner like a cap, and they fill inward edges and corners too, so the first layer has the
thickness you asked for all the way round. Where a fan starts, its innermost cells would be needles, so
they are joined into one cell along the edge and one at the corner. Polyhedra take the room that is
left, as fine as the other sizes ask for. Those on the last layer are two to three times as high as it,
so the layers pass gently into the cells outside. It has about 1.2 to 2 times as many cells as a trimmed
mesh with the same sizes, and a run costs more per cell. Good to know:

* Parts that run into each other or stand on each other, such as a cabin on a body or a roof on a
  house, are joined into one surface first. Each keeps its own name and forces.
* Under a wheel that rests on the ground the room for the flow goes down to nothing. The part is
  taken to go straight down to the ground from where it is half a surface cell above it.
* Where another wall is close ahead, as between a wheel and the body, the cells get smaller, down to an
  eighth, and the layers take a third of the way to that wall. The layer on the wall keeps its
  thickness as long as there is room for it, and those above it grow more slowly. The warnings say so
  when many are thin.
* At the bottom of a groove of less than about 40° there is no room for layers. They come down to nothing
  there, as evenly as the walls close in.
* A nose or an edge line that turns by more than 60° within one cell gets smaller cells too, down to a
  quarter. Those round the tip of a cone come down to an eighth, and the cone ends where it is about half
  a cell wide.
* A face narrower than an eighth of a cell between two sharp edges, such as a small chamfer or the blunt
  trailing edge of a wing, becomes one edge, and two corners closer than 3 % of a cell become one corner.
  To keep them, ask for smaller cells there.
* On a round part the corners of the wall lie on the part itself, so its volume and its
  curvature are closer to the real ones than the triangles alone would give.
* A surface with holes, or parts that touch only along a line or at a point, cannot be meshed this way.
  The polyhedral mesher takes over, and the mesh's warnings say why.

**Curvature refinement** (STAR-CCM+'s Surface Curvature, Fluent's curvature size function) and
**gap refinement** (Surface Proximity, Fluent's proximity) give finer surface cells where the
part needs them, found from its STL triangles: a tight radius gets a circle's circumference over
the points per circle, a narrow gap between two surfaces its width over the cells per gap (edges
sharper than 60° are corners and are left to the snapping). Both stay between the minimum surface
size and the surface cell size, and both are off until you set them, so existing meshes do not
change. Agents set `curvature`, `proximity` and `min_surface_size` with `value.set`.

**Where prism layers stop.** The layers stand on the snapped wall. The snapping puts wall points
on the part's sharp edges (where its surface turns by more than 40°) and corners, so an edge is a
ridge of the wall and not a chamfer, and slides the other wall points along the surface until the
wall faces are even. Where a stack would fold, or leave a cell beside it above 70°
non-orthogonality (a sharp edge, a thin part, a skewed wall cell), the stack is made thinner at
those wall faces, down to a 128th of its height, so the faces round them keep their layers. A wall
face that still fails with the thinnest stack, or whose stack leans just as much when it is thinner,
goes without layers, and its neighbours' stacks end at it. On a part like the Rudolph demo that is
about one wall face in a hundred: the knife-sharp wedges where two parts meet or overlap, and the
faces where the part's surface is dirty. After a dozen tries or more the mesh keeps the best of them,
though a few cells beside the layers are above 70° there, 85° at most. The mesh's warnings say so,
and how many wall faces have no layers and on how many the stack is under half the planned
thickness. A smaller surface size gives more even wall faces, and a cleaner part (no overlapping or
intersecting pieces, no slivers or sharp wedges) gives fewer bare ones.

The **wake refinement** (STAR-CCM+'s Wake Refinement, Fluent's body of influence behind the body)
reaches from the middle of the parts along its direction to its length past them, as wide as the
parts plus a tenth of their length all round; with a spread angle it widens as it goes, as a
stack of boxes each as wide as the wake at its far end. Its cells are the wake cell size. While
the mesh is selected, the geometry scene shows it see-through, so you see where it goes before
meshing. Agents set it with `value.set` fields `wake` (`"on"` or `"off"`), `wake_direction`
(`"+x"` … `"-z"`), `wake_length` (part lengths) and `wake_spread` (degrees); `mesh.plan` returns
it under `wake`, with the boxes it is made of.

What you leave automatic is chosen around what you set, and the plan's warnings say when the
settings cannot all be met (a total thickness that your first layer, stretching and count cannot
make, layers thicker than half the surface cell). Agents and scripts set the same values with
`value.set` on node `meshes/<mesh name>` (`"5 %"` gives a share of the base size, `"0.2 mm"` a
length), read them with `value.list` or `value.explain`, and hand them back with `value.reset`;
in the case file they are the mesh's `controls`. A case written before them opens with all of
them automatic, and meshes as it did.

**Generate mesh** (right-click a mesh, the Mesh menu or the ribbon's Mesh tab; `mesh.make` for agents)
makes a mesh now and keeps it with the case, as
STAR-CCM+ keeps the volume mesh in the simulation and Fluent in the case file: runs use it instead
of meshing again while it is up to date, and the run's Output says so. When something it was made
from changes (a mesh setting, the part, the flow the automated mesh is sized for), it is out of
date: the mesh node gets a warning sign whose hover text names the change ("base size changed:
0.250 m → 0.200 m"), as does `mesh.status`, and the next run meshes first and says why. The
mesh's panel shows the generated mesh's cells, faces and points, whether it is up to date, and
its quality checks. **Clear generated mesh** (`mesh.clear`) forgets it, and undo brings it
back. The mesh is stored in FluidCraft's own file format in the folder `<case name>.meshes` next
to the case file: right away when the case has a file, else when you save it; saving also drops
the files of meshes the case no longer keeps. `mesh.generate` makes a mesh only to check it or
write it for ParaView or OpenFOAM, without keeping it. Every mesh is made one way, whoever asks:
runs, Generate mesh and the mesh scene show the same cells and the same surface names.

**Meshing progress and Cancel.** A mesh is made in the background. While it is, the status bar
shows the stage the mesher is at (planning, reading a mesh file, refining, snapping, adding prism
layers, checking) and how far it has got ("Meshing Auto: snapping 60 %"), with **Cancel**,
which stops it within about a second: nothing is kept and the case does not change. A run that
needs the same mesh waits for it instead of meshing twice. The mesh a run made stays in memory: the
next run of the same settings starts on it, and the mesh scene shows it. The automated mesher stops
with an error rather than make more than 20 million cells (the **Cell limit** row of the mesh's panel; in
the warning colour when the cells planned come near it, and `mesh.plan` gives `planned_cells`,
`cell_limit` and `cell_limit_text`); a larger base size or larger refinement sizes keep a mesh
under it. Agents call `mesh.make` with `wait_s`: the answer comes after at most that many
seconds, and while the mesh is still being made it says where the mesher is (`state`
`"meshing"`, `stage`, `percent`, `text`); calling `mesh.make` again waits on and keeps it,
`mesh.status` shows it under `meshing`, and `mesh.cancel` stops it. Without `wait_s`, `mesh.make`
waits until the mesh is made, and so does a script.

**Check mesh** (right-click a mesh, the Mesh menu, or the button in its panel; `mesh.check` for
agents) checks any mesh, imported, block, automated or sea, as STAR-CCM+'s Mesh Diagnostics and
Fluent's Check and Report Quality do. The mesh is made or read the way a run gets it (the
generated mesh when it is up to date) and not kept, and every number comes back with its verdict
and the limit it is judged by:

| Check | Good |
|---|---|
| Cells, faces, points | (counts) |
| Domain extents X, Y, Z | how far the mesh reaches; a size far off the part usually means the wrong unit |
| Smallest and largest cell volume, cells with no volume | above 0 m³, none |
| Max and mean non-orthogonality, faces above 70° | below 70°, none |
| Bad cells (a face above 70°, or no volume) | none |
| Max skewness | at most 0.5 |
| Min volume change (a cell's volume over its largest neighbour's) | above 0.01 |
| Max aspect ratio (the largest over the smallest centre-to-face and centre-to-corner distance; a cube has 1.73) | at most 10000 |

An automated mesh adds its wall and prism layer checks, and every mesh lists its surfaces with
their face counts. The answer fills the **Quality** section of the mesh's panel, and one line
goes to the Output ("mesh "Imported mesh": 1.24 M cells, extents X 36.0 m, Y 17.8 m, Z 17.4 m;
1 check to look at: max non-orthogonality 78.1° (good: below 70°)"). A lattice is laid out by
its solver at each run: its check gives its grids, the finest cell size, the cells of all levels
and the memory the solver needs. When the generated mesh a run would use fails a check, the run's
preflight says so as a warning, naming each failing check and its limit.

An automated mesh gives that warning only for what can stop or spoil a run: cells with no volume or
turned faces, faces between cells above 70°, a wall that did not reach the part's surface, and prism
layers under half their planned thickness on more than a tenth of the walls. Skewness, volume
change, aspect ratio, the last prism layer and boundary faces above 70° are past their limits at
edges and in the thin layers at the walls of nearly every part, and the runs come out well. The
mesh's panel then says **Fit to run on** above the checks, which keep their verdicts and limits,
and agents get `fit_to_run` beside `quality_ok`.

**Inspecting a volume jump in 0.13.** In the mesh scene, select **Colour by > Volume
change > Histogram and worst volume pair**. The histogram counts cells across the whole
mesh. Choose **Inspect pair in 3D** to see both neighbours and their shared face.
**Back to mesh** returns to the previous view.

**Experimental mesh generation.** Save a copy of your case first. For a trimmed automated
mesh, **Adaptive mesh quality** is off by default. Turn it on next to the mesher choice
and generate the mesh again. The advisor can suggest this option. You decide when to
regenerate. Inspect the wall coverage and **Last layer to the cell above**. Compare
convergence and your target quantity, such as drag, at the same time step and end time.
To go back, turn the option off and regenerate. The research branch's automatic pressure
damping and solver-guided prism edits are excluded from this version.

**Finding the bad cells.** The Quality section lists the **Worst cells** of each quality number
(the five with the largest non-orthogonality, skewness and aspect ratio, the smallest volume
change and cell volume) with the X, Y and Z of their centres, and the Output says where the worst
failing cell is ("Non-orthogonality: 12 cells above 70°, the worst 78.1° at X 1.2340 m, Y 0.5000
m, Z 0.2000 m"); agents get them from `mesh.check` as `worst_cells` (`worst` sets how many, 0 for
none). To see them, open the mesh in a mesh scene: **Colour by** colours the cells by their type
or by one of these numbers, with a colour bar on which the check's limit is marked (sizes and
ratios that span powers of ten on a log scale), and hovering a cell gives its value. **Show bad
cells** draws only the cells that fail, solid over a see-through mesh: the check's bad cells (a
face above 70°, or no volume), or with a number picked in Colour by, the cells failing that
number's limit. In 3D they are drawn as whole cells, the worst 20 000 at most. The numbers are
also fields of every field scene (Non-orthogonality, Skewness, Volume change, Aspect ratio and
Cell volume), so a **Threshold cells** displayer on them shows the bad cells in a field scene, as
a threshold on a mesh field function does in STAR-CCM+. Before any run a field scene shows the
finite-volume solver's generated mesh with these fields (generate the mesh first); `scene.render`
does the same for agents, making the mesh when it is not generated.

**Playing the solution history.** A run saves its fields now and then (Solver, Save fields) and
when it ends. Over every field scene and velocity plane a **time bar** shows the saved states of
the run, when there are several: **|<**, **<**, **Play** / **Pause**, **>** and **>|** step and play, the slider goes to
any state, **Loop** starts again after the last, and the speed is in states per second. All field
scenes follow the same state, and its step and time are the drawing's (the picture's title shows
them; a steady run has iterations and no time). **Close** (**Live** while the run goes) closes the state and shows the run's own fields again; it is the same state File >
Saved states… opens, read-only, and changes nothing in the case. The bar says which run the state is of. Without one open, the scenes show the case's own newest run, also when a parameter study has made others after it. `scene.show_state {state}` (a
number, or first, last, next, previous; or `step`) does it for agents. **Tools > Export animation…**
(`scene.animate {scene, from, to, every, fps, width, height, path}`) draws a scene at the saved
steps you pick and writes numbered pictures `frame_0001.png`, … into a folder and, when ffmpeg is
found on the PATH (or FLUIDCRAFT_FFMPEG), `animation.mp4`; without ffmpeg only the pictures are
written, and the window or command says so with the ffmpeg line to run later. Each picture's colour
range follows its own state unless the scene's displayer has a fixed range: set one for a steady
colour bar through the video.

**Reference values of a saved state.** The pressure coefficient, the total pressure coefficient, the
skin friction coefficient and the acoustic power level of a saved state divide by the reference
values its run used (density, speed, pressure, viscosity, length and area): a fields file keeps
its own, and a run keeps them in its `run.json` for its restart files. A state that has none of its
own, a restart file of a run from before they were kept or a `.vtu` file of a program, takes the
open case's, as a live snapshot of that case takes them; the Output says so, and `results.open` and
`scene.show_state` give the sentence as `reference_note`. With no case either they are made up (air
at 1 m/s, 1 m, 1 m²), and it says that. A restart file of a single-phase finite-volume run keeps
its pressure over the density, and the state shows it in Pa with the density of the run's reference
values (the fluid's material density).

**Import mesh file** (the Mesh menu, or right-click Meshes; `mesh.import` for agents) reads a volume mesh made
elsewhere: a Gmsh `.msh` file (2.2 or 4.1, ASCII) or an OpenFOAM case or `polyMesh` folder. The
window shows what the file holds while you pick the **Mesh unit** its coordinates are in (m, cm,
mm, µm, in or ft; STAR-CCM+'s Scale Mesh, Fluent's "Mesh Was Created In"): its cells, its domain
extents along X, Y and Z in that unit and in metres, and its surfaces. When the size does not fit
the part or the flow it says so, with the unit that would ("the domain is 3200 m long: is the
unit mm?") and a button to use it. A 2D Gmsh mesh is extruded one cell thick along Z with empty
front and back faces: its **2D thickness** is 10 mm unless you set it. Import adds the mesh
through the command layer, so Ctrl+Z takes it out again. The mesh's panel keeps the file, the
unit and the 2D thickness, and changes them with `value.set` on node `meshes/<name>` (fields
`file`, `unit`, `thickness_2d`); a generated mesh goes out of date when they change ("mesh unit
changed: mm → m"). A case file written before units reads its meshes as metres, 10 mm thick.

Each **mesh surface** (a Gmsh physical group or an OpenFOAM patch) needs a boundary for a run.
On import each gets one of the first region, named after it, its type guessed from its name:

| The surface's name has | Its boundary |
|---|---|
| "inlet", "inflow", or the word "in" | inlet: the flow comes in normal to it, at the tunnel's speed |
| "outlet", "outflow", "exit", or the word "out" | outlet at 0 Pa |
| "symmetry", or the word "sym" (or the file calls it a symmetry plane) | symmetry plane |
| "slip" | slip wall |
| anything else (or the file calls it a wall) | no-slip wall |

A surface a boundary takes already, named after it or listing it in its Surfaces, keeps that
boundary; the empty front and back of a 2D mesh need none. The imported mesh's panel lists its
**Mesh surfaces** with their faces, the boundary each goes to (click its name to select it) and
that boundary's type, which you can change right there. Rename a boundary as you like: it keeps
its surface. A boundary's Surfaces list the imported meshes' surfaces too, to tick. When a
surface of the mesh a run would use has no boundary (you deleted it, or the mesh was read from
another file), the case check says so as an error before the run, with a fix that adds its
boundary, and the panel shows **Add boundary** next to it.

**NACA airfoil, 2D** (right-click Meshes > New mesh, or Ctrl+K `naca`; `mesh.airfoil` for agents)
makes such a mesh around a NACA four-digit section and gives it to the solver, with the flow at the
Reynolds number and angle of attack you ask for. **Points around** is how fine it is: 240 points
round the section make about 74 000 cells, twice as many about 266 000. They lie closest at the nose,
where the wall turns fastest, and at the trailing edge. The drag of a thin section still depends on how
many there are; [Tutorial 2](tutorials/02-wing-section-2d.md) shows by how much.

**Another angle of attack needs no new mesh.** Type it at the inlet (**Angle of attack**): the flow
turns, the section and its mesh stay, and the drag and the lift turn with the flow. Right-click the
number and pick **Try several values…** for a [parameter study](#a-parameter-study) of it: the lift and
the drag over the angle, every run on the same mesh.

**The boundaries follow the mesh.** The wind tunnel's boundaries are on the sides of the domain
FluidCraft makes, which an imported mesh does not have. While the solver runs on an imported mesh
the tree greys them as *not used*, and the tunnel's inlet is put aside, with its settings, when
the mesh has an inlet of its own. Pick the automated mesh again and the tunnel's inlet is back, at
the speed the case has now, while the imported mesh's is put aside. The Output says what moved.
Delete an imported mesh and the boundaries on its surfaces alone go with it. For a new version of a
mesh, import that one first and delete the old one afterwards: boundaries go by the names of the
surfaces, so they keep their settings.

**Reports follow the mesh too.** On an imported mesh a force or a moment is taken on that mesh's
walls, by the names they have in the file, and a pressure drop goes from its inlets to its outlets
unless you name others.

**On a 2D mesh the flow is in X and Y**, and the reports of a new case turn with it: *Drag force*
and *Drag coefficient* are along the flow that comes in, *Lift force* and *Lift coefficient* square
to it (along Y when the flow comes in along X), also after you turn the flow, and *Side force*, out
of the plane, is zero. On a mesh in space the lift is along Z again. A report you gave another
direction stays as it is.

A mesh imported from a file holds the geometry itself, so a finite-volume case on one runs
without a part: Run and Jobs > Run this case in the background need a part only when the
solver's mesh is made around one (a lattice, an automated or a block mesh), and their hover text
says so.

**Refinement zones** give a sphere, a box or a cylinder cells of their own size, where the flow
needs finer cells than the part's surface and wake get: the tip of a nose, a gap, a jet, a
propeller (STAR-CCM+ calls them volumetric controls, Fluent bodies of influence). They are nodes
in a **Refinement zones** folder under the automated mesh in the tree. **New refinement zone**
(right-click the mesh or the folder, or the button in the mesh's panel) puts a ball at the part
and selects it; its panel sets the shape (Sphere, Box or Cylinder, switched in the same place),
its centre or corners along X, Y and Z, its radius and length along its axis, and the cell size
inside. F2 renames a zone, Ctrl+D duplicates it in the same place and Delete removes it. While a zone is selected the geometry scene and
the mesh scenes draw it see-through, and a mesh scene's section cuts it, so you see where it acts
before and after meshing. The cells come out at the base size halved until they are at most that
size, and the panel shows the size they get and about how many; outside the zone they grow back
to the base size at the growth rate. A cylinder is refined as a cylinder, not as the box around
it, so a tilted one gets no more cells than it needs. Agents use `mesh.zone.add`, `mesh.zone.set`
and `mesh.zone.delete` (shapes in metres, or only their kind for one at the part); in a case file
the zones are the mesh's `zones`, and `mesh.plan` lists the cell size and about how many cells
each zone makes:

```json
{"name": "Nose", "shape": {"type": "sphere", "centre": [-1.2, 0.0, 1.595], "radius": 0.155}, "size": 0.008}
```

**Physics zones ask for refinement too.** A propeller disk, a fan, a rotating frame or a tree needs finer
cells than the far field, so a physics zone's panel has **Refine the mesh here**. **Auto** gives
the zone's shape cells by what it does: an eighth of the base size in a propeller disk, a fan or
an actuator line, a quarter in a rotating frame or in vegetation, and none in a porous medium or a
net, which act through their volume or at their sides. **Off** makes no finer cells, and **Cell size** takes a
size of your own. The automated mesh lists these refinements greyed under its Refinement zones as
"from physics zone <name>"; click one to go to its zone, where it is set. The refinement is the
zone's own shape, so it follows the zone when you move or resize it. In a case file it is the
zone's `refine`: left out for Auto, `"off"`, or `{"size": 0.02}` in metres; `mesh.plan` lists the
cell size each one makes under `physics_zones`.

**Surface controls** give some surfaces of the parts settings of their own, as STAR-CCM+'s
surface controls (Custom Controls) and Fluent's local face sizing do: a cell size of their own,
finer on a leading edge or coarser on a flat side, or no prism layers where the boundary layer
does not matter. They are nodes under the automated mesh in the tree, in its **Surface controls**
folder: right-click it (or the mesh) for **New surface control**, then tick the surfaces it is
for in its panel and choose its **Cell size** (the mesh's, or its own in mm or as a share of the
base size, which follows it) and its **Prism layers** (as the mesh has them, or off). F2 renames
a control and Delete removes it. The other surfaces keep the mesh's surface cell size and prism
layers; where two controls cover a surface, the later one counts. The plan warns when a control
covers no surface, asks for cells no finer than the base size, or makes the cells too thin for
the prism layers. Agents use `mesh.control.add`, `mesh.control.set` and `mesh.control.delete`
with the surface names `mesh.plan` lists under `surfaces` (`"Wing/*"` covers every surface of
part Wing); in the case file they are the mesh's `controls.surfaces`:

```json
{"name": "Fin", "surfaces": ["Fin/*"], "size": {"percent_of_base": 3.125}, "prism_layers": "off"}
```

The `fluidcraft-mesh` crate also reads and checks polyhedral meshes made elsewhere:

```sh
./target/release/fluidcraft mesh check my_mesh.msh --vtu my_mesh.vtu        # Gmsh 2.2 or 4.1, ASCII
./target/release/fluidcraft mesh check case/constant/polyMesh                 # OpenFOAM
./target/release/fluidcraft mesh block 20 10 10 --shape poly --distort 0.2 --vtu block.vtu
```

It prints the cell count, cell shapes, non-orthogonality, skewness, closedness and the patches,
and can write the mesh for ParaView (`--vtu`) or OpenFOAM (`--foam`). Gmsh physical group names
become patch names; 2D Gmsh meshes are extruded one cell deep with an `empty` front and back.

## Layout

```
studio/          FluidCraft Studio, the desktop app (egui + wgpu)
api/             fluidcraft-api: the session and command layer shared by Studio and agents
advisor/         fluidcraft-advisor: the best-practice rules, accepted deviations, validity ladder
mcp/             fluidcraft-mcp: the MCP server for AI agents
src/main.rs      the `fluidcraft` command-line tool
src/lattice.rs   D3Q19 constants and equilibrium
src/geometry.rs  grid, shapes, STL mesh voxelisation and wall distances
src/stl.rs       STL I/O, icosphere generator
src/solver.rs    the LBM solver (CPU)
src/lbm.wgsl     the same solver as a GPU compute shader
src/gpu.rs       GPU backend (wgpu): upload, time steps, force read-out
src/sim.rs       runs any case on CPU or GPU (--gpu)
src/output.rs    PNG and VTK output
src/validate.rs  benchmark cases
src/tunnel.rs    wind tunnel for arbitrary STL parts
src/case.rs      a case as named objects (meshes, solver, stopping criteria, reports, plots,
                 scenes), its case file, and the edits the simulation tree makes
mesh/            fluidcraft-mesh: polyhedral FV meshes (block meshes, Gmsh and OpenFOAM
                 import, VTK and OpenFOAM export, quality checks)
fv/              fluidcraft-fv: fields, gradients, Laplacian and convection operators,
                 LDU matrices, PCG and BiCGStab (verified with manufactured solutions)
case/            fluidcraft-case: contracts shared by the solvers and meshers (units, auto
                 values, case issues, checkpoints)
motion/          fluidcraft-motion: rigid-body motion and the 6-DOF integrator
overset/         fluidcraft-overset: overset (chimera) meshes
waves/           fluidcraft-waves: wave theories for numerical wave tanks
particles/       fluidcraft-particles: Lagrangian particle tracking
acoustics/       fluidcraft-acoustics: far-field noise (Ffowcs Williams-Hawkings, Curle)
fsi/             fluidcraft-fsi: fluid-structure interaction
report/          fluidcraft-report: HTML reports and parameter studies
post/            fluidcraft-post: post-processing (snapshots, derived fields, sections)
xtask/           developer tasks: validation suite and quality gates (`cargo xtask`)
```

See [ROADMAP.md](../ROADMAP.md) for the plan towards a full CFD platform.

## Licence

GNU Affero General Public License v3.0 or later ([LICENSE](../LICENSE)). A commercial licence is
available on request: contact@fluidcraft.io. All code is written from scratch (clean-room), so
that it can be offered under more than one licence; see [CONTRIBUTING.md](../CONTRIBUTING.md).
