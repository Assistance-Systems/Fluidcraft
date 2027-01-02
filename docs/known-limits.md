<a href="../README.md"><img src="../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Known limits of this alpha

FluidCraft is an alpha. This page lists limits that you are likely to meet, so that you do not
have to find them by trial. Each one is checked against the code or the docs of this repository.

## Importing geometry (parts)

* Parts: STL (text or binary), 3MF and STEP. STEP files are read through SolidCraft, which must
  be installed. OBJ, IGES and other CAD formats are not read: export the part as STL or 3MF.
* An STL file has no unit. Studio guesses one from the size and shows it; check it.
* On import FluidCraft counts the open edges of an STL surface and says "Surface has N open edges".
  It does not repair the surface. Both solvers find the inside by the winding number, which holds
  with cracks, small holes, doubled triangles, triangles that face the wrong way and shells that
  overlap. A larger hole is closed by a rough surface across it, not by the shape that is missing,
  so repair the surface in your CAD program or mesh tool first where the shape there matters. A
  surface that is mostly open, or a sheet without thickness, has no inside.

## Importing a volume mesh

* Gmsh `.msh` in text format 2.2 or 4.1, and OpenFOAM `polyMesh` folders. Nothing else.
* Fluent meshes, CGNS, STAR-CCM+ files and binary Gmsh files are recognised and refused with a
  message. Convert them with Gmsh or meshio, or let FluidCraft mesh the geometry itself.

## Meshing

* **Adaptive mesh quality** is experimental and off by default. It applies to trimmed
  automated meshes only. Regenerate after changing it. It can add cells and take longer.
  Inspect the worst volume pair and wall coverage, then compare results at matched time
  steps. [Sphere, wedge and plate tests](mesh-topology-transient.md) show where weak
  transitions remain. Studio does not apply the experimental Rust core operations on its own.

* The automatic mesh fills a box around your part (a virtual wind tunnel), or the
  [inside of the part](models/internal-flow.md): a pipe, a duct, a valve or a tank. The inside is meshed
  with trimmed hexahedra only, without adaptive quality. An opening needs a flat face around it, or a
  flat free edge in a sheet, to get its lid.
* The automatic mesh has a thin blade whole, with both its sides, but its cells do not follow the
  blade: they are as long as they are wide, and there are few of them round the nose and the trailing edge.
  The ship propeller P4119, from one STL at *Standard* (647 000 cells), gets 3 % less thrust and
  5 % more torque than was measured, and away from the design point nobody has compared it. On grids that
  follow the blades the torque is within 1 %. Import such a mesh for a propeller, a fan or a turbine
  where a few per cent count, or let an actuator disk or line stand in for the blades. [How fine it must
  be](models/rotating-frames.md#how-fine-a-rotors-grid-must-be) has numbers.
* The automatic mesher stops above 20 million cells. The mesh's cell estimate says when the plan
  comes near the limit; a larger base size keeps it under.
* The cells and the time shown before a finite-volume run are estimates until the mesh is made. The
  cells were within 25 % on the ten parts they were measured on (Draft and Standard), nearly always too
  many, and 44 % too many on one with many small pieces. The time follows the speed of the last such run on
  this computer, and a rough figure before the first of them.
* A part, or a piece of one, that is thinner than the cells around it both ways (a mast, an aerial, a
  wire) is not in the mesh. The mesh and the lattice say so: a part that is gone altogether is
  refused, and a piece that is gone is a warning with the place, its thickness and the cell size that
  puts it in. A plate or a blade as thin is in the automated mesh of trimmed hexahedra, with both its
  sides. The lattice and the polyhedral and tetrahedral meshers leave it out as well, and say so. The
  advancing layer mesher keeps both.
* Prism layers: where a layer would fold or lean too far (sharp corners, twisted snapped faces),
  the layers are removed from those wall faces, up to a quarter of the wall faces by default. On a
  wing with square tips that is up to four faces, where its tail meets the tips.
  Inviscid flow gets no prism layers, since it has no boundary layer.
* The advancing layer mesher (the Mesher row of an automated mesh) keeps sharp edges and its layers whole
  round them, but it needs a closed surface: a part with holes, or parts that touch only along a
  line or at a point, go to the polyhedral mesher with a warning. It takes the ground under a wheel
  as part of the wheel where the gap is under half a surface cell. Where two walls meet in a groove
  of less than about 40°, the layers come down to nothing at its bottom, and a few cells are slanted
  where it ends at another sharp edge, as when blocks run askew through each other: of 73 test shapes
  of about 100 000 cells, 9 (six of them blocks askew through each other, the others a block with a
  narrow groove, two boxes and a truck) had 1 to 12 faces more than 90° off orthogonal, and the others
  none. The mesh's warnings count such cells. In a gap of a cell or less the first layer is thinner
  than asked for on up to 13 % of the wall, and where walls stand close or meet inward the cells above
  the last layer can be more than five times as high as it. The tip of a cone is cut off where it is
  about half a surface cell wide, and a needle with a tip of less than about 12° often goes to the
  polyhedral mesher. It does not mesh the inside of parts, and
  like the polyhedral mesher it stops near 3.5 million cells.
* The tetrahedral and polyhedral meshers (the Mesher row of an automated mesh; trimmed is the
  default) make their prism layers the way STAR-CCM+ does: the part's surface is inflated by the
  thickness of the stack, the mesh is cut against the inflated surface, and the stack is
  extruded from there back to the part, so a stack has its whole thickness wherever the surface
  can be inflated by it. On the Rudolph part (14 layers, 17 mm in all) 99.8 % of the 23 590
  tetrahedral wall faces and 98.5 % of the 11 318 polyhedral ones have a stack (95 % and 80 % of
  those over half the planned thickness; the thin ones lie where another surface or the other
  side of a thin part is close, and where a stack tapers into a wall face without one). A wall
  face a stack cannot stand under (a sharp edge the cut chamfers, a feature thinner than a few
  cells) is left without layers, and the mesh's warnings say how many. A part that is not
  closed, or that touches another part or a side of the domain, or has sharp edges all over (more
  than 3 % of its wall faces would be bare), gets its layers grown into the cut mesh instead: the
  wall cell of a polyhedral mesh is the dual of one wall point and thin, so the stack is thinned
  to fit (on the Rudolph part 98 % of the polyhedral wall faces carry under half the planned
  thickness that way, 61 % of the tetrahedral ones), and the warnings say why the other way was
  not used. The layers make a polyhedral mesh slower than a tetrahedral one only when they are
  grown into the cut mesh (321 s on the Rudolph part, 26 rebuilds of the layer cells); made the
  STAR way it is 73 s, against 51 s for tetrahedra. At the same sizes polyhedra make
  about 2.3 times the cells of a trimmed mesh and tetrahedra about 12 times, and they stop at
  fewer cells than the trimmed mesh's 20 million (about 3.5 million polyhedra, 19 million
  tetrahedra: both build the tetrahedra first). A run on polyhedra takes no extra pressure
  pass, steady or in time (with it the sphere diverged in both), and a steady run on polyhedra
  or tetrahedra relaxes the pressure by 0.7 instead of 1.0 (at 1.0 a coarse polyhedral sphere
  diverged and a tetrahedral one swung to 32 times the free stream before it settled; the trimmed
  mesh without prism layers diverges at 1.0 too, converges at 0.8, and keeps 1.0 until the
  steady validation cases have been run with the change: set Pressure under-relaxation to 0.8
  there if a run diverges). A run on tetrahedra, steady or in time, keeps the convection gradient
  limited throughout (unlimited, a disturbance grew upstream of the sphere after about 300
  iterations). One case is measured on how their accuracy compares with the trimmed mesh, the
  laminar sphere at Re 100 in a box 5 diameters wide: every mesher converged at every root cell
  size tried, and none was clearly more accurate per cell (drag coefficients 1.11 to 1.15 on
  trimmed meshes, 1.13 to 1.17 on polyhedral and 1.14 to 1.16 on tetrahedral ones, with the
  prism layers; 1.087 in the literature for a sphere in unbounded flow). Their run times are not
  compared yet. Where two parts, or a part and a side of the domain, touch along a line or at a
  point, the polyhedral mesher makes a cell on each side of it, and the stacks stay away from
  parts that touch.

## Solvers and packages

* **Run on** offers Auto, GPU and CPU. The output identifies fallbacks. For the default
  finite-volume GPU path, check for 64-bit shader floats and enough device memory.
  Eligible cases include laminar, k-ω SST, Spalart–Allmaras, realizable k-ε and selected
  LES and DES configurations. Support for one variant does not extend to the whole family.
* The free-surface GPU path supports fixed bodies with laminar flow or k-ω SST. Moving
  meshes, waves and surface tension still require the CPU. Compressible GPU cases have
  separate restrictions. The pressure-based ideal gas solver has no shock capturing.
  Use the density-based solver for shocks and check validation for your flow regime.
* What turns runs on the processor: the graphics card's solver has no rotating zones, no turning walls
  and no rotational periodic sides, so *Auto* takes the CPU for such a case and says so.
* Where the zone of a frozen rotor ends in air that hardly moves, a steady run on slanted cells or on cells that
  grow quickly can keep a slow swirl of its own at the zone's edge, up to 7 % of the edge's speed. (Up to 0.14.0 it was
  15 % and more, on plain boxes too, and some runs were lost.) A run in time has none.
* A sector between [rotational periodic sides](models/periodic-and-interfaces.md#limitations) gives what
  the whole machine gives, but for a few models: the six stresses of the Reynolds stress model and the
  directions of discrete ordinates are not turned from one side to the other, and particles, a liquid
  film and radiation from surface to surface do not go across. Up to 0.13.0 more was not turned, the
  force of a rotating zone among it, and one blade's sector of a wind turbine gave 5 % more power than
  all three blades on the same cells when it had 19 288 of them, and 0.5 % more when it had 69 648
  ([VALIDATION.md](../VALIDATION.md#rotating-parts)). Run a sector from 0.13.0 again if its grid is coarse.
* Round a sharp edge the drag depends on cells far smaller than those of an automated mesh, since a thin layer
  of slow air at the wall decides where the stream leaves it. A turbulent stream up a ramp 1 m high, on cells of
  0.125 m, pushes on it with 12 % too little force at 30°, 4 to 6 % too much at 45° and 60°, 12 to 16 % too much at 75°
  and 85°, and 9 % too much at 20°, against cells that resolve that layer (0.02 mm at the wall and 0.2 mm along it).
  On cells half as long it is within 2 % from 45° to 85°. Down a ramp of 35° or 55° the force is right within 1 %. It is
  11 % too low down one of 25° and 22 % too high down one of 80°, where cells half as long have 8 %. Up to 0.14.0 the
  ramps up of 30° and 45° had 28 and 42 % too little. A plate square to the stream is within 1 % with 16 cells in its
  height, and has 4 % too little with eight.
* Something round has too much drag on coarse cells. A ball 1 m wide in a wind of 17 m/s, with cells of 0.1 m on it
  (40 608 in all), has a drag coefficient of 0.26, and 0.18 with cells of 0.04 m (141 752). Up to 0.14.0 it had 0.16 on the
  coarse ones: errors in the flow along its wall stirred the slow air there, and the stream left the ball later. Compare
  two meshes.
* Tetrahedra more than about a hundred times as wide as they are high can lose a run. Layers along a wall that are made of
  tetrahedra alone may be that flat. Use a mesh with layers of prisms there, as FluidCraft's own meshers make them.
  At an outlet, small disturbances can still grow by 1 to 3 % an iteration on tetrahedra five to ten times as wide along it as
  they are deep. Most of those die out at the standard relaxation of the velocity, 0.6, where they grow at 0.3 and 0.8.
* An outlet that takes a share of the flow (a flow split) can lose a run where tetrahedra or prisms lie flat against it,
  five times as wide as they are deep or more. Use a pressure outlet there, or cells of an even shape. Up to 0.14.0 a flow
  split lost runs on tetrahedra of every shape.
* Fluids a hundred times as heavy as each other, cell by cell (a cloud of dust that breaks up in air, a gas that mixes with
  a far heavier one), are followed in time on every usual cell. Small disturbances still grow in tetrahedra far out of shape
  where one fluid is a thousand times as heavy as the other and friction is strong (up to 90 times in twenty steps; 0.14.0
  lost such a run in less than forty). Take shorter time steps or a mesh of boxes if a run like that gets restless.
* A gas in a vessel that is shut tight keeps its mass in a run in time: its pressure rises when it is warmed or more is blown
  in. Reports and pictures do not show that rise, and what it warms the gas by is left out, so air warms by 1 °C where
  it should warm by 1.4 °C. A steady run has no mass to go by and keeps the pressure at its reference.
* [Actuator lines](models/actuator-line.md) give a rotor too much power as long as the cells are
  large beside its blades. The force is spread over two cells, and the tip vortices it leaves slow
  the air at the tips too little: 18 % too much for a model wind turbine at its design point with 8
  cells along the radius and 10 % with 16, and 40 and 23 % when it turns a third faster. There is no
  correction for that yet. A [disk on its blade elements](models/propeller-disk.md#blade-elements)
  is 5 % over at both: take the power from the disk, and the lines for the wake as it turns.
* A steady run smooths the pressure from cell to cell, the more the larger the cells are and the nearer
  the momentum relaxation is to 1, and more than a run in time does. On coarse grids that moves a
  rotor's numbers by some per cent. The turbine of a stirred tank, standing still in a rotating zone,
  has a power number of 4.45 in a steady run on 51 000 cells and 4.62 when it is stepped in time, and
  4.97 and 5.09 on 147 000. In 0.13.0 the fan FAN-01 takes 350 W on 45 000 cells with the solver's own
  relaxation of 0.6 and 339 W with 0.75, and 336 and 332 W on 120 000. Keep the relaxation as it is when
  you compare runs, and compare a sliding mesh with a frozen rotor that is stepped in time too.
* The turbine of a [tank without baffles](../VALIDATION.md#rotating-parts-a-tank-without-baffles) gives off more
  torque in a run than the tank takes up, where the two should be equal: 5 to 13 % on the grids of the
  validation case, and half as much again on a coarse one (up to 0.14.0, which left out a half of the turbulent
  stress, 17 to 23 %). Go by the torque on the tank's wall, which is 7 to 17 % over the measured one.
* A grid that needs more memory than the computer has left, page file included, is refused before it
  is made, with the size that fits; one that fits only with the disk's help gets a warning, since it
  is many times slower. The estimate is 3.4 to 6.6 kB a cell for the pressure-based solver and 2.0 to
  5.1 kB for the density-based one, from steady k-ω SST runs: many species or scalars take more.
  macOS has no page file of a fixed size: the free space of the startup disk counts there.
* Boundary values that follow a [function](models/boundary-functions.md) of the position and time are
  for the pressure-based finite-volume solver. One that changes with time runs on the CPU, and so do
  total pressures and scalars. The other solvers take one value for each boundary, and the case check
  says so.
* [Trees and other vegetation](models/vegetation.md) act in the pressure-based finite-volume solver, on the
  CPU, and in the lattice Boltzmann solver, on the CPU and the GPU. The density-based solver leaves them
  out, and the advisor says so. The sun shines through the crowns, the vapour the leaves give off is not
  followed, and the leaves do not fold in a strong wind.
* The [lattice Boltzmann solver](models/lattice-zones.md) takes porous media, plants, fans and propeller disks.
  It leaves out nets, rotating zones, actuator lines and propeller disks on blade elements, and the case
  check says so before a run.
* [Smoke, gas and heat](models/lattice-gas.md) on the lattice leave out radiation, heat inside solids, reactions
  and droplets. With an ideal gas what is light or heavy has its own lift and inertia, down to a quarter of the
  density of the surroundings. Helium, hydrogen and flames of more than 900 °C start a little too slowly
  close to where they come out. With the Boussinesq model all of it has the inertia of the surroundings.
* The plume over a [fire on the lattice](models/lattice-gas.md#fires) draws in too little air where the air is still. With eight
  to ten cells to D* it is between 7 % too cold and 49 % too warm, and rises between 18 % too slowly and 28 % too fast, over
  a gas burner ([validation](../validation/lbm-fire-mccaffrey-plume/README.md)), so its smoke is too thick right over the fire.
* [Finer cells round a part](models/lattice-refinement.md) on the lattice are boxes inside each other, not cells
  that follow its surface, and a run with them saves nothing to go on from. With fewer than eight of the
  largest cells across the part its drag is about half a per cent off. Just inside a box a wind over rough
  ground is up to 40 % too strong in the lowest of the finer cells and 7 % too weak in the third and fourth, and
  right further in.
* The [law of the wall](models/lattice-wall-law.md) on the lattice has the friction between walls and in pipes
  right, and brings the drag of a car-like body from more than twice the measured one to 10 % below it. The parts
  of that drag are not right, and its lift is 43 % too low on 32 cells. With a slant of 35° at its back the air
  should leave it and take the lift away; on 32 cells it does not, and the lift coefficient is 0.33 where 0.004
  is measured. On fewer than 32 cells the air stays on a round body too long: a sphere at a Reynolds number of
  1 million has a third of its drag on 16.
* In the streets round a tower, on cells of an eighth of the low houses' height, the lattice's mean wind at the
  height of people is a quarter too weak beside the tower and a third behind it
  ([validation](../validation/lbm-wind-tower/README.md)).
* Beside sides with a given velocity, which `fluidcraft tunnel` has when it runs without a case, the lattice has
  a layer that damps sound, and that layer raises the drag of a part by 3 to 5 %. A new case has slip walls
  there and no such layer.
* A study of the [wind comfort round buildings](models/wind-comfort.md) has the wind over flat ground: no hills, and
  no upstream buildings beyond those in the model. It counts the gusts with Lawson LDDC, and with the other standards
  when you ask for it. Behind a tall building the steady finite-volume solver has about half of them.
* The macOS packages are built by the release workflow, are not notarised and are less tested than
  the Windows one; treat them as untested. Windows x64 is the main platform; Linux is less tested.

## Validation

* Not every model is validated. [VALIDATION.md](../VALIDATION.md) lists the status of each case.
  Do not base safety or design-approval decisions on FluidCraft results.
* On a car with a slanted tail of about 25° to 35°, small things decide whether the flow stays on the slant,
  and the lift follows from that. Look at the lift and at the flow over the slant, not only at the drag, and
  compare two meshes. At 25° the Standard mesh gives 6 % too much drag and 10 % too much lift. At 35° it gives
  21 % too much drag, and a lift of 0.24 where the wind tunnel had next to none; cells half the size take that
  to 8 % and 0.14. So the two slants come in the wrong order by drag. A slant of 12.5°, which should
  have a fifth less drag than one of 25°, has the same on the Standard mesh, and 5 % less on cells half the size.
  [The Ahmed body](../validation/fv-ahmed-body/README.md) has the numbers.
* The mesh the program makes for a wing section is a quick one. Its lift is within 3 % up to 15°, and its drag is
  too high: by 7 % at no angle, 18 % at 8° and 40 % at 15°. More points hardly help. With the wind at an
  angle a circle further out does, which the command `mesh.airfoil` can make (`radius_chords`).
  [The case](../validation/fv-naca0012-lift/README.md) has the curve.
* A long wing has its lift within 2 % on the Standard mesh, and too much drag: 34 % at 4°, 15 % at 8° and 7 % at
  12°. On *Draft* the drag is 75 % too high at 8°. [The case](../validation/fv-rectangular-wing/README.md) has the numbers.
* The suction on a flat roof comes out far too weak in a steady run: by 37 % on the
  [6 m cube at Silsoe](../validation/fv-silsoe-cube/README.md) with k-ω SST, and finer cells do not help. Do not
  size a roof by it.
