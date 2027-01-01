<a href="README.md"><img src="site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Changelog

All notable changes to FluidCraft are listed here. Versions follow
[semantic versioning](https://semver.org); before 1.0, a minor version may change the case file
format or the command layer. The Windows package carries the newest version's notes as
`WHATS_NEW.txt`.

## [Unreleased]

From one answer to a choice: runs side by side, studies of any number in the case, and automatic meshes whose first answer holds.

### Added
- **What a change did.** After the next run the answer says beside each number how far it is from the run before, and what you changed in between: "Speed 10 → 20 m/s". A newer version of FluidCraft is named there too, since the same case can answer a little differently in it. When the set-up has changed since the last run it says what is different now, and whether an earlier run had just that set-up. Agents get the same from `run.status`, `results.list` and `version.diff`.
- **Results > Runs, the runs of the case side by side.** Each has a line with what it answered, how far that is from the run before it and what was changed. From there you look at its flow, take its set-up back, or measure all the others against it, as when several versions of a part are held against the first. A run beside another design's says to run both at *Final* before one of them is picked, since larger cells can turn two designs round.
- **The table of runs has the reports you pick, also those you add later.** **Columns** has a checkbox for each report. When you add a report after the runs, or move a point, the table says so, and a button reads it from the flow that each steady run ended with. No run is made again. The columns are kept with the case and what was read with the run, and agents give `results.list` the `reports` they want.
- **How far the mesh decides the answer, from the runs you make anyway.** A Draft and a Standard run of the same set-up differ only in their cells, so FluidCraft now says how far a finer mesh may still move the answer, and with a Final more surely, in whatever order you run them. With three that agree a case reaches *Verified* on the validity ladder, which no case of the finite-volume solver could before.
- **Study > Parameter study fits the cases you make.** It varied six settings of the lattice Boltzmann solver, and four of them did nothing in a new case. Now it takes the speed, how a part is turned, placed or sized, its file, the case's parameters, the fidelity and any other number that the run reads. It says which runs the case has already and what the rest take before any of them starts, and shows what they gave in a table and a chart. Each is an ordinary run of the case, with its flow and its set-up a click away. When you change something else in the case afterwards, the table and its page say what, since their values are of the case as it was. Agents find that under `changed_since` in `study.status`.
- **A range of values with its step.** `0.5..3 step 0.5` in a study is 0.5, 1, 1.5 and so on to 3, and `72..36 km/h step 18` counts down. `0.5..3 / 6`, for six values evenly apart, still works.
- **More time for the runs of a study that had not settled.** A value that still changed when its run ended has a star in the table. **Run it twice as long** lets those runs go on to twice the iterations and keeps the others. Agents find what to set under `next` in `study.status`.
- **Go on with a run another day.** In a case you open again, the advice to run longer has its button too, and it goes on from where the run left off. **Continue** asks how much longer when the run has met its stopping criterion. Before, that made a run that ended at once, unless you raised the criterion first. Agents give `run.resume` the `steps` to go on for.
- **A run that goes on has its history.** A run made with **Continue** had only the values since it went on, so its curves began in the middle and its answer was judged over the last few iterations. Now it takes the values and residuals of the run before it along, and stands as one run from the start of the flow. After a change of the part, the flow, the models or the mesh its curves begin where it went on. **Continue** also says when the answer had settled already, instead of making a run that ends after an iteration.
- **A study goes on where its runs left off.** Stop a parameter study, or lose the power in the middle of it, and **Run the study** made the run that was going from the start again. Now it goes on with it from the last state it saved. The runs that get more time go on as well: 500 iterations and then 1000 took the time of 1500. A run that you let go on yourself until it settled is taken as it is. The plan says which runs go on and from where, for agents as `goes_on_from`.
- **A wind comfort study says why its directions are to be run again.** After a change of the case the window said only how many directions were left, also for a case opened weeks later. Now it says what was changed since they were run, and that what they found counts again if that is set back. Agents find it as `changed_since` in `wind_comfort.plan` and `wind_comfort.status`.
- **An answer that is not to be used says so.** A run can come to its end with a flow that is wrong somewhere, most often in cells too coarse or too thin for it round a sharp edge, while its drag stands still. The solver found that out before too, but only the Output window had it. Now the box above the tree says **Do not use this answer** in red, and the advice says where the flow is wrong and what to do. So do the values in the tree, the table of runs, the top of the report page and what an agent reads (`report.get`, `run.status`, `advice.list`). Later runs are compared with the last sound one, and a parameter study leaves such values out. In a trial with a mirror housing the drag was 1.71 N, where a mesh that fits it better gives 0.56 N. A flow that leaves with more energy than it came in with is told too, such as water that gains pressure in a pipe with no pump in it.
- **A study says when it is over.** The notice in the corner of the window that tells when a run has ended, and the taskbar button that asks for attention when you work in another program, now come for a parameter study and a study of the wind comfort too. The notice has the lowest and the highest answer and leads to the table.
- **New case has a card for *Wind on a building*.** Give it the building, the wind speed ten metres up, where the wind comes from and what the ground around it is like. The building stands on the ground in a wind that grows with height as in the open, in a domain as large as the guidelines for wind on buildings ask for, with the force, the moment that tips it over, and the highest pressure and the strongest suction on its walls as its answers. Agents use the template `wind_on_building`.
- **Try the wind from every side.** The inlet of a case with a wind profile has *Wind from*, in degrees clockwise from north or as you read it on a compass, and a parameter study starts with the four sides of the building. FluidCraft turns the building with all that is on the site: the other parts, the trees and screens, the finer zones of the mesh, the points you read and the point a moment is about. The room round it follows how wide it stands in the wind, and what was changed is told in one line: "Wind from the west → the south-west". Agents use `case.set` `wind_from`.
- **Try a wing section at several angles.** Type the *Angle of attack* at the inlet of a section's case, or vary it in a parameter study for the curves of lift and drag over the angle. One mesh serves them all, and the drag and the lift turn with the flow. Agents use `case.set` `angle_of_attack`.
- **New case has a card for *Cooling a hot part*.** Give it the part, what it is made of, the heat it makes and the fluid that comes past it. The case has the heat, how hot the part gets as its answer with a plot of it, the temperature on its surface as its first picture, and a run that goes on until that temperature has settled. Agents use the template `hot_part`.
- **How far a hot part is over the flow that comes in**, and what that makes for each watt, stands with how hot it gets: "32.4 °C over the flow that comes in (3.24 °C/W)", as in a heat sink's data sheet.
- **A hot part's radiation is told.** A run does not take the heat that a solid radiates from it, so a part that makes heat comes out too hot, and the guide called that a little. The advice now says how hot the part would be with a black surface, before the run and after it. An aluminium block of 20 × 20 × 4 mm with 20 W in air at 3 m/s was at 405 °C in its run, and would be at about 290 °C painted black. Bare metal stays near the run's temperature.
- **Fins that stand across the stream are told before the run, with a button that turns the part.** A part comes out of CAD turned any way, and the stream of a new case goes along X. A heat sink with 12 fins and 20 W was 17.7 °C warmer than the air with its fins across the stream, and 10.5 °C with them along it.
- **How the flow divides between several ways out.** A pipe with a branch or a manifold starts with a report of how much goes through each opening, beside the pressure that the flow loses, and the answer says how it divides: "5 % leaves through Opening 2 and 95 % through Opening 3". The region's panel has the number of each opening beside its boundary.
- **A flow inside a part can be given as how much comes in.** A pump or a data sheet says litres a minute, and *Flow inside a part* asked for a speed alone, so you had to divide by the area of the bore yourself. `120 L/min`, `7 m³/h` or `2 kg/s` goes in the box of the speed now; the inlet brings that much, and the Output says what speed it makes. The panel of an inlet into a part tells the other of the two as well: under a speed the flow, under a flow the speed. Agents give `flow` (m³/s) or `mass_flow` (kg/s) to `template.apply` in place of `speed`, and `region.inside` lists what each inlet brings.
- **How hot a part gets for each amount of heat.** A parameter study could vary the speed of the air, and nothing of the part that it cools. The heat that a hot part makes stands beside the speed now, and its thermal conductivity with its other numbers. Both can follow a parameter of the case too.
- **The report says what was simulated.** Someone who was sent the page could read how hot the chip gets, but not that it makes 10 W, what it is made of, how warm the air is or where it comes in. *Set-up* now starts with the parts and their size, the cells of the mesh and how large the domain is, and has a table each for what the physics takes into account, what every boundary does, and the solids with how they pass heat to each other. Porous and rotating zones, bodies that move, injectors and the rest are there when the case has them. *Settings and their source* has the turbulence model, what comes in with the flow, the materials, the sizes of an automated mesh, the order of the solver's schemes and what you have set for it too, each with the rule it was chosen by. *Export settings summary…* and `report.summary` begin with the same tables.
- **Flows in the unit you read them in.** *Settings > Units* has a choice for volume flows (L/s, L/min, m³/h, ft³/min, gpm) and for mass flows (g/s, kg/h, t/h, lb/s). They were always in m³/s and kg/s.
- **Several buildings in one file get a load each.** A file of three buildings is one surface, and the forces were those on all of them. *Best practice* offered to cut a surface at its sharp edges, which makes one of every wall. Where a part is in separate pieces, as buildings are, or often the wheels of a car, it offers **Split apart** now, and after that a button gives the load on each surface besides the total.
- **A long wing is the fifth validation case for what most people try first**, and all five are run on the meshes of this version. The drag of a disc, of cubes and of half a ball with its flat side to the wind is 1 to 6 % over the measured one, the lift of the wing section within 3 % up to 15° and that of the long wing within 10 %. Other numbers miss: the suction on the building's roof is 41 % too weak, the car with a slant of 25° gets 30 % too little lift and 11 % too little drag, and the wings get 5 to 40 % too much drag, the long one 5 % at most with cells half the size.
- **A setting to try when a steady run breaks down at crushed prism layers: Thin-layer pressure gradient (`thin_layer_gradient`, 0 or 1, off by default).** Where the stack of layers at a sharp edge ends under a much larger cell, both cells of a face where one takes less than a tenth of the way between the centres then take the pressure gradient from the sum over their faces. The wings and cars that 0.14.0 lost there hold without it now (*A run holds where the layers at a wall are squeezed together round an edge*, under *Fixed*). **Off by default because it gives clearly wrong drag on smooth bodies with layers:** a sphere with 8 layers gets Cd 0.055 against 0.126 on 41 000 cells, and 0.033 against 0.259 on 142 000. CPU only: a run with it on stays on the CPU and says why.
- **A stability gate before every release** (`cargo run --release -p fluidcraft-api --example stability_gate`, [docs/stability-gate.md](docs/stability-gate.md)). Typical shapes (sphere, cube, thin plate, cylinder, wing, a car-like body on a moving road) on coarse to fine automated meshes, with and without prism layers, each run for at least 150 steps, because 0.14.0's break-down on cars with layers only showed after step 55 to 90. A case fails on a run error, a drag that is not a number, a drag coefficient outside its band or a drag still moving at the end; known failures are listed as such and do not stop the gate. A wing with a blunt trailing edge is in it too, to tell blunt from sharp edges.
- **Stop a run, change the turbulence model and continue (as in STAR-CCM+).** `run.resume` (Continue in Studio, `--resume`) with a different turbulence model than the restart file's no longer refuses: velocity and pressure carry over, and the new model's fields are estimated from the old model's: k, ω, ε and ν̃ are taken over or converted (ω = ε/(β* k), ε = β* k ω, ν̃ from ν_t through f_v1), with a wall-distance estimate where the old model only had an eddy viscosity (laminar, LES); the intermittency and the stresses of a Reynolds stress model start from their start values. The run says what it estimated. It also takes a steady RANS run to a transient DES or LES one, the usual way of initialising a scale-resolving run. A switch can still diverge (it often does not): continue from the restart file before it again with the other model. Single-phase finite-volume runs; free-surface runs take the fields of the same names and start the rest. Tests in `api/tests/restart.rs`.
- **A transient compressible run starts gently by itself at high Mach.** A uniform start at Mach 10 diverged after about a hundred second-order steps, at any CFL, as soon as the shapes were more than a cylinder. A transient run on the density-based solver now stays at first order for half a flow-through of the domain (its largest extent over the free-stream speed) at Mach 5 and above, shorter from Mach 2 to 5, none below: nothing to set. On a Mach 10 channel of twelve random shapes (138 000 cells) the run went negative after 91 steps before, and now goes through. Test `a_mach_10_transient_start_is_stable_by_itself`.
- **3D dam break against a box (MARIN, Kleefsman et al. 2005; SPHERIC test 2) as a validation case, `vof-kleefsman-dambreak` (partial).** `fv/examples/dambreak_box.rs` builds the tank, the released water column and the box on an octree mesh and writes the water heights at four probes and the pressure at the eight sensors on the box; the measurements (MARIN's, from the SPHERIC test case) are in the case's `reference.csv`. On 80, 50 and 30 mm cells (the 30 mm run, 974 000 cells, on the GPU with the new `--gpu` option) the water reaches the probes within 0.01 s of the measurement, the reservoir level is right to 0.01 m and the lowest front sensor reaches 62 % (80 mm) and 97 % (50 mm) of the measured 9.9 kPa, the higher front sensors 40 to 65 % and the top sensors the measured 0.8 to 0.9 kPa (sensors read only from faces on their own side of the box; the 30 mm numbers in the case README predate that fix). Why the highest front sensor stays at about 40 % is not found. Test `vof_kleefsman` (standard tier), plot script `scripts/plot_kleefsman_dambreak.py`.
- **Smoke, gas and heat in the lattice Boltzmann solver.** The exhaust of a ship over its helideck, a leak between
  buildings, a stack in a wind with gusts, warm air under a ceiling: the lattice now follows them in time. Passive
  scalars, heat, gas mixtures and release zones are set up in the same panels and with the same commands as for the
  finite volumes, which were the only ones to have them. An inlet or an outlet on the part itself works too, so a
  stack lets out its smoke and a vent draws the air in. What is warm or light rises, what is cold or heavy sinks, and the
  leaves of trees cool the air. Nothing is lost on the way: in a closed room there is as much at the end as at the
  start, and in a wind all of what is let out comes out again within 0.04 %. The heat between a warm wall and a cold one is
  within 1.5 % of the known values, in a square room and in a cube at Rayleigh numbers of 10 000 and 100 000
  (`lbm-heated-cavity`). In the wind over a field of grass the gas from a leak is 3.8 m up on the mean 100 m away, where
  3.9 m was measured, with 9 to 39 % more gas than measured in the lower 10 m (`lbm-prairie-grass`). On the processor and the
  graphics card, and with finer cells round the part. A probe follows any of it while the run goes on. The fluid has one
  viscosity and one conductivity there, warm or cold, and the check says so of a material whose properties follow the
  temperature. See [Smoke, gas and heat on the lattice](docs/models/lattice-gas.md).
- **Fires in the lattice Boltzmann solver.** Where does the smoke go when a container burns behind the house, and how far can
  one see at the door while the gusts throw it about? A fire that you set up as for the finite volumes, in a volume or over a
  surface of the part, now burns on the lattice too, at the rate that its curve has over time. The run follows its heat, its
  soot, its CO and CO₂ and what is left of the oxygen, and shows the temperature and the visibility. The share of the heat
  that goes away as radiation leaves the run, and the advice says so for a large fire. With an ideal gas what is hot or light is
  also as quick as it is light, down to a quarter of the density of the air: a plume swings and breaks up, and a jet of light
  gas leaves its mouth with its real speed. Where a plume rises, the turbulence model counts only what the shear has over its
  own mean in time (the shear-improved Smagorinsky model), and so does not take the smooth edge of the plume for eddies. A plume
  in still air draws in too little air yet: over a gas burner of 57.5 kW it is between 7 % too cold and 49 % too warm, and rises
  between 18 % too slowly and 28 % too fast, 1 to 2.6 m up (`lbm-fire-mccaffrey-plume`). See [Fires on the
  lattice](docs/models/lattice-gas.md#fires).
- **Still air in one step.** A fire in the open on a calm day, a warm machine, gas that leaks: they need no wind, but a new
  case is a wind tunnel, and an inlet at 0 m/s was an error with no way on. **Let the air stand still**, on the region's menu
  and as the button beside that error, opens the sides of the domain, gives it room for the flames and a floor under what
  stands on the ground, lets the air start at rest and gives the run a time in seconds in place of passes of the wind. The
  run then says how warm it is and how fast the air rises over the fire, and not the force on the part. Agents:
  `case.still_air`. The advice on fires finds a domain that is still closed as a wind tunnel's is, and, in a wind too, one
  that is lower than the flames, with a button that makes it higher. What comes in through the open sides comes from rest, on
  the lattice and in the finite volumes.

- **More parts that turn, against measurements.** A turbine of three blade rows joined by two mixing planes (`fv-utrc-turbine-stage`, measured for
  NASA): at three flows, on 238 000 cells, the force round the axis on each row is within 5 % of the measurement, and the air behind the rows
  within 4 % in speed and 1.5° in direction. The stirred tank (`fv-stirred-tank-rushton`) now also has a turbine that really turns past the
  baffles, on a sliding mesh: on the finer grid its power is 2.5 % under the measurement. NTNU's model wind turbine also runs without its
  blades in the grid, with the section's measured lift and drag: as a disk on its blade elements (`fv-blade-ntnu-bt1`: power +5 % and thrust +1 %
  at the design point) and as three turning lines of force (`fv-line-ntnu-bt1`: +10 and −7 %). A tank without baffles (`vof-stirred-tank-vortex`,
  measured in Palermo) takes up 4 to 11 % more power than measured at four speeds with the curvature correction; without it its turbine
  takes 2.4 times the measured power. The disk, the tank with baffles, the propeller, the fan and the wind turbine are run again with the
  solver of 0.14.0, and every number of the rotors' tables is a test that `cargo xtask validate` can run.
- **The curvature correction runs with a free surface.** k-ω SST, Spalart–Allmaras and DES take it in the free-surface solver as they do for one
  fluid, in the frames of rotating zones too: tick *Curvature correction* under the turbulence model, or `curvature_correction.set`. Before, the
  run went without it and the check said so. The factor is a field of the run, and the advisor suggests it where something turns the water.
- **One run of a validation case at a time.** `cargo xtask validate fv-fan-fan01:sector-four-grids` runs that run and no other, whatever its tier. GitHub's **Validation** workflow takes the same names, and its log now ends with what every run printed, so the numbers of a case that is a cargo test can be read there.
- **Tutorial 3: water through a pipe bend.** It is the first tutorial on a flow inside a part, made from the example on the start page: run it, check the pressure drop by hand, look at the flow, try three speeds in one go, and see how far the cells still decide the answer. It says what a bend costs in the straight pipe after it, too, which a part drawn without that pipe leaves out ([docs/tutorials/03-pipe-bend.md](docs/tutorials/03-pipe-bend.md)).
- **Tutorial 4: how much air a heat sink needs.** The first tutorial on heat, made from the example on the start page: a chip on a board with a heat sink on it. Run it, check how hot the chip gets by hand, see which way the heat goes and where it is held back, try three speeds of the air in one go, and see what the size of the cells does to it ([docs/tutorials/04-heat-sink.md](docs/tutorials/04-heat-sink.md)).
- **How long the next run takes, from the one before it.** A steady run was told to take from the first iteration that can end it to the last one it may do, "15 min to 2.5 h on the CPU" for the pipe bend at Final, also when the case had just made that run in half an hour. Once a run of the case has settled on about as many cells, its iterations count: "about 30 min on the CPU, like run 5". It stands in the box above the tree, in the list of fidelities, in *Before you run* and in what `run.preflight` answers, and the mouse on it still tells the most it can take. The time told for a study counts the same way.
- **The links in the help window work.** In *Help > User guide* and the tutorials they were plain words, so "see Parameters" left you to find that section yourself. A click now opens the section or the lesson in the window, **Back** returns to what you read before, and other documents open in your browser. Where a page has a picture, the window says what it shows.
- **A hot part where nothing blows.** *Cooling a hot part* takes 0 m/s now. The part's own warmth then sets the air in motion: it comes in from rest through the sides and the floor of an open box, rises past the part and leaves through the top. A plate of 15 × 15 cm with 10 W gets to 57 °C in a room at 20 °C, as by hand. In a case of your own, **Let the air stand still** in the region's menu does that to the box. With outlets on all sides, which was the way to do it, the air that came back in got its speed for nothing, so a stream of its own grew and blew the heat away: the same plate came out at 24 to 52 °C, by the size of the box. The advice says so now, with a button that puts it right. It says too when a stream is so slow that what is warm rises by itself, also in a case without gravity, and switching buoyancy on brings gravity with it.
- **One opening of a part is changed on its own.** Both ways out of a pipe with a branch lie in one boundary, so *Type* made inlets of both, and the case could not run. Right-click an opening in the view, and its own type stands first; the region's panel has a list for each opening. The others stay as they are. Agents give `boundary.type` the `surface`.
- **How warm the flow leaves.** With heat on and the fluid inside a part, a case has the report *Outlet temperature*, one for each outlet where there are several, with its plot and a picture of the temperature through the middle of the part, and the answer gives it beside the pressure drop. They follow when you change an opening or switch heat off, and one that you have changed yourself stays.
- **How much flows, when you give a pressure.** Where an inlet has a total pressure, what goes through is the answer: *Volume flow*, or *Mass flow* of a gas that compresses. The run goes on until that has settled, and it stands before the pressure drop.
- **Heat with nothing that is warmer or colder is told before the run.** Where every inlet, wall and solid has the temperature that the flow starts with, and nothing makes heat, the run answers nothing about heat. The advice says so, with a button that switches it off.


### Changed
- **Draft, Standard and Final have the cells they promise.** The largest cells of an automated mesh fill the domain a whole number of times. Where they came out a little larger than the base size, all finer ones were halved once more: a mesh could have four times the cells asked for, and lose them again when the part became a little larger. A mirror housing had 143 000 cells at Draft and 157 000 at Standard, and its drag at Draft moved by 17 % when it was made 4 % higher. The cells are now as large as asked for or a little smaller, and hardly change from one version of a part to the next: that housing has 79 000 at Draft and 292 000 at Standard, and over five heights from 0.74 to 1.14 of its own the drag at Draft rises without jumps. To make up for the cells that came by accident, the base size at Standard is a fifth of the part's length, where it was a quarter. Answers on automated meshes move, and a mesh with a base size of your own is coarser now if it had more cells than you asked for: make the size smaller to get those back.
- **A long wing, a blade or another thin part gets cells that go by its thickness.** The automatic cells went by the part's length alone, and one lay across a wing 6 m long and 1 m wide. 0.14.0 loses its flow after 28 iterations. The surface cells of a thin part are now halved until two or three lie across its mean thickness, and are finer where it curves, and the wall layers of a wing go all the way to its trailing edge. The wing gets 300 N of drag and 5370 N of lift at Standard, on 362 000 cells instead of 86 000, where 260 and 4950 N were measured. Where there are too few all the same, at Draft, with a size of your own or on a large thin plate, the advice says so and offers the size it needs. *Curvature refinement* and *Gap refinement* can be switched off with 0.
- **A blunt part gets more room around it, and its drag comes out lower.** An automated mesh had 2 part lengths to the inlet and to the sides whatever the part. That raised the drag of a cube on the ground by 37 % and of a disc across the wind by 18 %, mostly because the inlet stood so close: it lets the air in at full speed all over, also where the part would have slowed it. The inlet and the sides now stand as far out as the part's front asks for, so that the drag comes out at most 6 % too high: 8 part lengths before a cube on the ground and 4.3 beside it, 2.9 and 2 round a car, and 2 round a wing as before. The cube gets 14 % more cells at Standard, the car hardly any. A domain you have set keeps its size, and so does the lattice Boltzmann tunnel. The guide has a table under *The room around a part*.
- **The advice on a small domain says how much too high the drag comes out**, and counts how far the inlet is from the part, not only how much of the flow's way it fills. It said "a few per cent" where a cube had 37 % too much, and offers the room the part needs. It is told of the lattice Boltzmann solver's own tunnel as well, where a cube had 30 % more drag than in a wide one.
- **A mesh that is fit to run on says so.** After *Generate mesh* the box above the tree said "Against best practice" and asked for a look at a few checks on every part tried, a ball and tutorial 1's car among them. What failed was how even the mesh is at edges and in the thin layers at the walls, and such meshes run to a settled answer. The box now asks for a look at an automated mesh only when something in it can stop or spoil a run. Every check stands in the mesh's panel with its limit as before, under the line *Fit to run on*, and agents get `fit_to_run` beside `quality_ok`. An imported mesh and a block are judged as before.
- **What the mesh scene writes over the mesh can be read.** How many cells are in view, that small ones are drawn as dark areas, the colour bar and the axes stood in light grey on light cells. They have a plate behind them now.
- **The mesh of a wing section has its points where the wall turns fastest**, round the nose, and the drag is better for the same number of cells: 0.0085 for a NACA 0012 at Reynolds number 6 million, before 0.0101, where NASA's programs give 0.0081. A section you have made already keeps its mesh.
- **A run that was cut short has to have stood still for longer to be called settled.** By its last fifth alone, a run stopped after 60 iterations could be: the drag of a wing section rested for a dozen iterations at 0.0117 and ends at 0.0091. A steady run that you stop, or that comes to its number of iterations, is now judged over at least its last 100 iterations, as its stopping criterion judges it, or over its second half.
- **A run made for how hot a part gets goes on until that temperature has settled.** It ended when the drag had, which comes first: for a heat sink in a slow wind after 271 iterations, with the temperature still on its way. The criterion follows the answer: it moves to the temperature when a part makes heat and the case reports how hot it gets, and back to the drag when not. One you have set yourself stays. A criterion named after its report gets the report's new name when you rename that.
- **The answer also says when a value swings, and when it is about zero**: a side force that is next to nothing beside the drag reads "about zero" and is not called unsettled. And when the value a run was made for has settled while a force beside it swings by less than a fifth of the drag, or the drag itself in a run made for how hot a part gets, the advice says so and leaves the answer as it is. It said that the flow never settles, right after "Settled".
- **In a case you open again, a report you add has its value at once**, as it has after a run. It comes from the fields the run saved: at points, in cells and on derived parts.
- **The number of cells a mesh will have is told more closely**: within 25 % on ten parts measured, at Draft and Standard. The finer cells that curves ask for count with how far they reach, which on a ship propeller is half of the mesh.
- **The number of cells inside a part counts the walls beside a narrow gap and round a small opening**, which get the finer cells too. A butterfly valve was said to get 159 000 cells at Draft and got 356 000, so its run took more than twice as long as FluidCraft had said. On four parts at Draft and Standard the number is now within 15 %.
- **An inlet into a part keeps its flow when it gives it another way.** Made a mass flow or a volume flow inlet, it started at 0.1 kg/s or 0.001 m³/s whatever it had brought. It starts with the flow that its speed made now, and as a velocity inlet with the speed that its flow made.
- **The wall y+ after a run goes by the area of the wall.** It counted cells. On a lorry it said that 11 % of the wall was above y+ 300 and asked for a thinner first layer, but that was 0.5 % of the wall: where the layers of one wall end at another, each of them has a thin strip of it. The lowest and the highest y+ leave out such strips too: they are those of 98 % of the wall.
- **The section from above goes through the part.** For a car on the ground it went through the middle of the domain, in the air over the car. So it did in the live pictures of a lattice run and in those the command line writes.
- **Studio keeps to the units you prefer in more places**: what was changed between two runs ("Speed 72 → 90 km/h"), the speed that *Undo* takes back, the numbers of the New case window, lengths in the scene editor, the size of a part, areas, and where in a picture the pointer is.
- **Plots are easier to read.** The grid lines are faint; they were as dark as the curves. Each axis has round numbers all along it, as in the report; an axis from 0.0091 to 0.0100 had a single one. Every number says where it stands, here and in the report: 0.01125 was written 0.0113, and every number on an axis near the pressure of the air was 1.01e5. A second axis has round numbers at the same lines. The name of the only curve no longer lies over the end of it where the axis says it already, the names of several lie in a corner that no curve goes through, and the values over a plot have their unit: "52.44 °C, mean of last quarter 52.37 °C". From the eleventh curve on, which have the colours of the first ones again, they are dashed: the lift of a car had the same line as its drag when the drag on eight surfaces stood between them.
- **A report carries the name of its case**, such as "Simulation report: chip-cooling". With several parts it was only called "Simulation report". Long numbers of cells and iterations are in groups of three digits. In a Norwegian report the solver, the stopping criteria, why the run ended and how an uncertainty was worked out are in Norwegian too.
- **The advice on a thin last prism layer says what helps.** On most trimmed meshes the step from the last layer to the next cell is larger than the check asks for. The advice was to refine the cells there, and smaller cells make the step larger: on a pipe bend the last layer was at worst 0.12, 0.09 and 0.07 of the next cell at *Draft*, *Standard* and *Final*. It names a larger prism ratio now, which gave 0.13 at *Standard*.
- The example *Cooling a chip* on the start page has the cells that FluidCraft picks, as a case of your own has. It had some set by hand, so its fidelity read *Custom*.
- **Advice, warnings and the questions before a run are in the units you prefer.** They were in metres, m/s and kelvin whatever you had picked in *Settings > Units*, so a first layer of 0.05 mm read 5e-5 m to somebody who works in millimetres. The help in the panels, the names in the tree and the summaries of the case follow too. Numbers in commands and case files are SI as before.
- **All cells inside a part halve from one fidelity to the next, those of its narrow gaps too.** A gap had eight cells across at all three. So a box of electronics was planned with 1.64 million cells at Draft and 1.73 million at Standard, and a Draft told nothing sooner. It is 4, 8 and 16 across now: 0.5, 1.7 and 5.8 million. Standard is as it was.
- **The first picture of a flow inside a part is the section that its openings lie in.** It went by the longest side of the part, so a pipe with its branch standing up was cut across the branch.

### Fixed

- **A fire's CO is told apart from CO that the air carries.** Where a mixture has CO of its own, both it and the fire's own
  were shown as *CO concentration*, and a probe or a report asked for that name read the carried gas alone: it could show zero
  in smoke full of CO. The fire's own is *Fire CO concentration* there, as its CO₂ already was, and in both solvers.
- **A box in the middle of a lattice tunnel is alike on both sides in the cells too.** With the sides of the tunnel at some
  distances from it, its own sides lay right on a row of cells: the row was in the box on one side and not on the other, and
  the flow round it leaned to one. A part in the middle has whole cells on each side now.
- **Air that stands still is not pushed by the open sides of a lattice run.** Where no wind blows, the air came in through an open
  side as if it had blown along outside too, and the pressure beside the side was wrong where air streamed along it. Nothing else
  holds the air of a room that is open all round: the smoke over a burner was drawn to one side and blown away after eleven
  seconds. What comes in now comes out of still air, straight in, at the pressure that takes. A draught dies out as it should, and
  no layer along the sides holds the slow air back. See [Still air and open
  sides](docs/models/lattice-gas.md#still-air-and-open-sides).

- **A frozen rotor takes the mesh that a sliding one takes.** When the rotor is meshed apart and joined to the rest with a mesh interface, a
  steady run stopped at a seam of coarse facets ("side A covers it 1.002 times; the two sides of an interface must cover the same surface"),
  while a sliding run took the same mesh. So the frozen rotor that a sliding run should start from could not be run. Both now cut the
  two sides against each other along the seam's own round surface.
- **Two blade rows that meet at a mixing plane get the same flow when their blades are twisted.** A mixing plane divides the flow of a passage by
  the part of the circle that the passage covers. Where the sides between the passages lean or bend with the blades, that part came out too
  large, so the rotor of a turbine that NASA has published measurements of got 7 % more air than the row ahead of it, and the run said that
  nothing was lost. Now the part is the angle between the two sides on circles about the axis, however they lean, and every row gets the same
  flow. Passages with straight sides are as before.
- **Flow that comes back through a mixing plane no longer runs away.** Behind the tips of a rotor some of the flow may come back through the
  plane to the next row. It met the pressure behind the plane there whatever its speed, so nothing held it back: in the same turbine, at its
  largest flow, it grew from 2 % of the flow to 39 % in 35 iterations, and the run was lost. Now it has taken its speed from that pressure, and
  comes in only as fast as a lower pressure inside draws it. Rows that nothing comes back into are as before.
- **A momentum predictor in a free-surface run with a rotating zone has the whole force of the frame.** It had the centrifugal force without the
  Coriolis force, so still water in a frame that turns ran at 3 % of the rim's speed, and a stirrer in long time steps took a quarter too much
  power. Only programs that use the library and switch `Settings::momentum_predictor` on meet this: no case does.
- **A propeller disk on its blade elements loses lift at the tips as Glauert meant it.** Prandtl's factor multiplied the whole force there. That
  kept the direction of the disk's flow and lost the drag, so a wind turbine took too much power: NTNU's model turbine 8 % at its design point,
  17 % at a third more speed and 43 % at two thirds more. Now the blades near the tips meet more of what their own lift induces, and it is
  5, 6 and 27 %, with the thrust at the design point within 1 %. Disks without a tip loss, with Shen's, and actuator lines are as before.
- **The turbulence keeps pace with the flow in runs with a free surface and with two fluids.** Both solvers solve the turbulence model's equations
  once in a time step, but kept the under-relaxation that a steady run repeats its way out of, so only 70 % of every step's change went in, and
  turbulence built up and died out 30 % too slowly. In still water it stood 9 % too high after four of its own turnover times; now it follows the
  exact decay. A flow that comes to rest ends where it did. Flows that change in time move: waves that break, sloshing, plumes that rise. The
  runs on a graphics card had the same fault and have the same correction.
- **Water beside a curved wall keeps its speed in runs with a free surface.** A wall that turns the flow presses on the cells beside it, and
  the solver gave them about half of that push. So the water beside a shaft, in a bend or round a hull drifted off the wall and took the speed
  of its neighbours: in a whirl round a shaft that should stand still, the ring of cells at the shaft lost 30 % of its speed in a twentieth of a
  second. Now the flow through a cell's faces says how fast it goes across the wall, and the whirl keeps its speed within about 1 %. Water in a
  closed box that is pushed sideways stays at rest in it. Every run with a free surface moves a little, on the graphics card too: the resistance
  of a towed hull by 0.5 %, the force on a wedge that hits the water by up to 3 %.
- **A sliding mesh turns the water in it, with a free surface.** Before each step the solver took away the pressure that has to turn the water
  along with the mesh. In a full tank whose inner part slides, the pressure in that part rose by a fifth to a quarter of what it should in the
  first step, and by 77 to 128 % of it after 40 steps. Now it is within 2 % from the first step on. (Runs with one fluid never had this.)
- **A mesh that rolls or pitches with a body takes its water along.** With a free surface, where the whole mesh or a body's own overset mesh turns
  with the body, the flow of the step before the last stayed on the faces as they had been. Water in a full box that turned by 57° with its whole
  mesh came 1.3 m/s out of step with the box, and cells held up to 38 % too much or too little of it. Now it stays within 1.4 mm/s. The faster a
  body turned, the more it met; bodies that only rise and sink never did.
- **On a graphics card the lattice solver gives the forces that the processor gives.** When the card needs more than about a tenth of a second for the steps that a value is the mean of, as on a fine grid or a slow card, they are run in pieces. 0.14.0 took two parts of the force from the last piece alone: what the law of the wall changes, and what a moving wall pushes with. After 400 steps the wing of the start page had a drag of 227 N on a slow card, where it has 182 N. Runs on the processor were right.
- **A part that you turn half round in its file is meshed again.** A car stands the wrong way, so you turn it by 180° in CAD and save it to the same file: FluidCraft took it for the part it had. The next run used the old mesh and gave the old answer, for a car that still drove backwards, and nothing said so. A study of the wind comfort did the same for two of its directions when *Y axis points to* was set the other way round. A mesh that an older FluidCraft made is made once more, and says why.
- **The wake of a ball, a mast or a box swings again in a lattice Boltzmann run.** 0.14.0 lays the lattice evenly about the part. A part that is the same on both sides then kept an even wake through the whole of a Draft run, where 0.13.0 had it swing: *Wind past a ball* on the start page showed no vortices, and its drag was too low for the developed flow. A real wind is never quite even, so a new case starts with a weak swirl round the part, 2 % of the wind's speed, and the ball's wake is swinging after 10 diameters. *Start disturbance* among the initial conditions sets it, and 0 turns it off. A case you have saved runs as it did.
- **On a computer without a graphics card a lattice run goes to the processor.** The driver may offer a card that it imitates there (llvmpipe, Microsoft Basic Render Driver), and FluidCraft took it, though it is slower: 43 seconds for the first 400 steps of the wing on the start page, against 18 on the processor. It says so before the run, and `--gpu` still takes it.
- **Gusts on the lattice run on a graphics card that Windows drives through DirectX 12.** Such a run stopped before its first step: one line of the card's program was one that DirectX's compiler does not take. A card with a Vulkan driver gets Vulkan and was not hit.
- **The two lattice examples on the start page show their vortices.** From 0.14.0 the friction on a wall in fast air follows the law of the wall, so the ball in 10 m/s had the narrow wake of a turbulent layer. It has 3 m/s now, where a ball has the wide wake its pictures show, and the vortices behind the wing are drawn from a weaker swirl on.
- **The pipe bend on the start page loses pressure.** *Water through a pipe bend* gave a pressure drop of −188 Pa and called it settled, though water cannot gain pressure in a pipe. The example had cell sizes of its own, 2.5 mm at the wall round 6 mm in the middle, and where cells of two sizes meet in a passage the pressure pushes the water on. It has the cells FluidCraft picks now, and loses 131.5 Pa. Until the solver itself is corrected, give *Base size* and *Surface size* the same value for a flow inside a part, or leave both to FluidCraft. The chip beside it, *Cooling a chip*, runs with the model that keeps the air along the board laminar, and until the whole flow stands still.
- **A case that a command makes from a template ends when its answer stands still.** A steady run after `template.apply` went on for its 2000 iterations, where the same case from Studio's *New case* ends after 300 to 400: only a case whose fidelity had been set watched the drag or the pressure drop.
- **Walls with fine cells are not asked for finer ones.** With all the first cells inside the viscous sublayer, as in a small pipe, the advice still called them less precise than a fine layer mesh.
- **A mesh written for OpenFOAM can be read.** The surfaces of a part are called "Part/Opening 1" and the like, and a name there is one word, so a mesh with such a surface could be read neither by OpenFOAM nor by FluidCraft. They are written as `Part_Opening_1` now, *Export mesh* and `mesh.export` say which, and FluidCraft gives them their own names again when it reads the file.
- **A heat sink keeps its fins.** A part that conducts heat had cells of one size inside, twice the fluid's, and a fin thinner than those was there only where a cell happened to have its middle in it. In a chip's heat sink with six fins two of them could be missing, their heat was taken from the fins beside them, and nothing said so. The cells are now made less across what is thin, whichever way it stands, so that a fin or a bent sheet keeps two layers of them. With a **Conduction cell size** of your own that is too large for a fin, the run's notes say how much of the surface has no cells behind it, and where.
- **A turbulence model that a command names is the one the run gets.** `solver.set` with k-ω SST in a new case took it for no choice at all: at a low Reynolds number the run got the transition model instead, and the reply said k-ω SST. The model is now kept, a model the command leaves out is the one the case has, and the reply names the one the run gets.
- **The advice for a closed tank asks you to stop when the torque stands still.** It asked for the pressure drop between the openings, which a tank without openings has no value for, so that a run with that criterion never ended by itself.
- **A run made for the drag does not end while the lift is on its way.** The drag of a car with a steep rear stood still for 100 iterations at 0.43, the run called it settled and ended, and the lift was falling all the while; let go on, the drag came to between 0.33 and 0.38. A steady run now waits until the lift and the side force stand still too, each within 4 times what the drag may vary, as a share of the whole force, or 2 times while it keeps rising or falling. An answer from a run that ended before that says so: "Not settled: it stands still, but the force along Z moved by 6.0 % of the whole force over the last fifth of the run."
- **A long run that ended because its answer had settled is not called unsettled.** It was judged over its last fifth, so a run of 850 iterations whose drag had stood still for the last 100, which is what ends it, read "Not settled: it still moved by 1.9 %". One that still creeps is judged over the last fifth as before.
- **The drag of one wheel no longer sends you to a run in time.** With *Per surface* on, a wheel that swung by 2 N of a car's 758 N was enough for "The flow never settles into one state", and a mirror that still moved for "The answer is not final yet". The advice now goes by the total, and the table of values says how each surface stands.
- **A wake that swings no longer has the advice take the answer back.** After the ball on the start page the box above the tree gave the drag as a mean, and right under it said "The answer is not final yet. Run longer." It was the lift and the side force, which are nothing in the long run and had swung too few times to show it. Where the mean of the drag stays, the advice now says so, names the force whose mean does not yet, and is no warning.
- **A coarse first mesh no longer decides how far to trust an answer.** Where the answers on three meshes swung, such as 402, 321 and 332 Pa for the pressure drop of a pipe bend, the numerical uncertainty was one and a half times their whole range: 37 %. It now goes by the two finer meshes, which gives 5 %, and by the range only where they come no closer to each other.
- **Temperatures are right in °C and °F.** With one of these as the preferred unit, a report on a temperature showed the number in kelvin with "°C" after it: 325.6 °C for a part of 52.5 °C. That went for the answer, the plots, the tables, the HTML report and what agents were told. How far a temperature has moved is told in steps of the unit too: "it moved by 0.11 °C".
- **A report on a field in % or mg/m³ has the size it should.** A mean relative humidity of 45 % read 4500 %. So it was with the PPD, the draught rate and a field or an expression of yours in %, and the smoke density came out a million times too high.
- **Pictures are read in the unit you prefer.** The colour bar and the value under the pointer were in SI whatever you had picked in *Settings > Units*, so a picture said 325 K beside an answer of 52 °C. A displayer has a **Display unit** as well, for one of its own, and a fixed colour range takes its numbers in that unit and starts from what the bar spans.
- **A run holds where the layers at a wall are squeezed together round an edge**, such as the corner of a roof that meets the wind. Air went through the sides of the thin cells there at hundreds of metres a second, and a house with the wind from 202.5° was lost after 13 iterations. Water that comes at 0.6 m/s went past the sharp edge of a thin plate at 2.7 m/s, and now goes at 1.5. A wing with a sharp trailing edge on 325 000 cells was lost after 32 iterations, and a car on 1.4 million after 19: on the same meshes both hold now. Most automated meshes of a part with sharp edges have such layers, so their answers move a little: the drag of a wing by 1.4 % and that of a car by 0.5 %. A mesh without such layers gives the same numbers as before.
- **A smooth part gets whole wall faces, and so does the ridge of a roof.** Where a step of the mesh lay along the surface its corners could end on one line. The wall got faces twenty times as long as wide there, and the wall layers on them were crushed. A mirror housing had 24 of them on a coarse mesh: the air went past them at 100 m/s in a wind of 30, and the run was lost. Such corners now share the space round them. A fine mesh of the housing has all its wall layers and is made in less than half the time. The meshes of a car, a wing and a cube, whose edges are sharp, are the same as before.
- **A flat side of a part has wall cells of the size asked for wherever it stands.** About one side in four had cells twice as large: it lay just past the side of a cell, so the fine cells that held it went out with the part, and the coarse ones beside them became its wall. Meshes of eleven parts have 0 to 11 % more cells with that corrected. A test car with a slanted rear had a drag of 0.32 or 0.37 and a lift of 0.20 or 0.39, by the size of the cells. Now it has 0.32 or 0.33, and 0.22 or 0.20.
- **No cell is squashed flat onto the wall beside the edge of a thin blade.** A cell in a notch of the mesh's steps, or in a shallow hollow, can have the wall on four of its sides. They became one face, and the cell was left with three. Such cells are no longer part of the mesh. A ship propeller read from one file, with everything automatic, was lost in 0.13.0. It holds now, with 3 % less thrust and 5 % more torque than was measured.
- **What you set back to how it was at first stays so.** A mesh could not be taken out of a mesh scene, the last text or clip plane of a scene could not be deleted, *Mirror at symmetry boundaries* could not be switched off, and a limit on a report could not go from *Above* back to *Below*: the field jumped back, with the reason in the Output window only. Agents: `object.patch` takes null for a setting's default, also when that is the only change.
- A stopping criterion on a report takes its limit in the report's own unit in Studio. A limit of 85 on a temperature meant 85 K, whatever the report was shown in.
- After you pick other units, the answer, the tree and the open tabs follow at once. They kept the old ones until the next change.
- The unit after a number is the one the number is in. With mm, km/h, °C or feet as your units, the rows of X, Y and Z and some other fields wrote m, m/s, Pa or K after it all the same, so a point at 80 mm read "80 m".
- A small number in the advice is written out: 0.05 m/s and 0.0025, where it said 5.00e-2 m/s and 2.50e-3. Powers of ten are kept for what is smaller than a thousandth.
- **The runs you make before a case is first saved stay with it.** They were lost from it when it got its file.
- Two cases saved in one folder no longer show each other's newest run, nor open or export it when you name no run.
- **A parameter study writes the right unit after its results.** A report shown in °C or kN had K or N after its number in the study's table and page. A `unit` that an agent gives with the numbers to try counts as well: 36 with "km/h" was run as 36 m/s.
- **After a parameter study a case shows its own run again.** Opened later, it had the answer, the pictures and the saved states of the study's last run, which was made with another set-up.
- **A report on a plane that has moved since the run gives the value where the plane is now**, also in a case you open again. There it gave the value from the old place, with nothing to say so. A run keeps what each of its values was taken on.
- **The report on a case whose folder was moved or copied finds its parts.** It ended with the error that a part could not be made, because a run remembers where its files lay. *File > Compare with a case…* with the copy that a run keeps called the same files changed. And when the file of a part holds another shape now than the run had, the report says so.
- **The report on a free surface has both of its fluids.** It gave the density and the viscosity of air as the fluid's, whatever the liquid was.
- **A run with LES or DES is called that.** The report, and the text on the solver in Studio's tree, named the turbulence model that the case had before, such as k-ω SST.
- **Layers are measured also where parts touch.** When a part covers a surface of another, as a heat sink does the top of a chip, the run said "Could not verify complete prism columns with positive cap and core heights", and nothing was wrong.
- **The input hash of a report is of all the files its parts are read from.** With several parts it was of the case alone, so two pages about different shapes could carry the same.
- **A small force that has settled says what its movement is a share of.** The side force on a body in a straight wind read "it moved by 0.1 %" while its numbers went from 2e-6 to 1e-5 N. The share is of the largest force, and the text now names it.
- A parameter study of a case that has not been saved keeps its runs with the case, not in the folder the program was started from, and what a study gave goes away with its case when you open another.
- **The page of a study of load cases names the case that is worst for the goals you gave a bad end.** Every other goal had a say too, so a side force of nothing but round-off could decide which case governs the design. The other goals have their lowest and highest value on the page, not a worst and a best.
- Studio reads "0,5 1,5" in a study's values as two numbers with a decimal comma.
- A page that an agent asks for without a path (a report, a study, the wind comfort) is beside the case's runs also before the case is saved, and the answer gives its whole path. It went to a folder `out` where the program was started.
- A side of the domain that follows a parameter does so also while the domain is automatic, and a mesh's smallest surface size can follow one.
- **A mesh is made again when you ask for finer cells where the part curves.** With *Curvature refinement*, *Gap refinement* or *Minimum surface size* switched on or changed after the mesh was made, FluidCraft called the mesh up to date, and the run went on without the finer cells. The number of cells told beforehand counts them now as well.
- **Blades and plates thinner than the cells have no holes.** Where a blade was thinner than the cells round it, the automated mesh had cells that went straight through it, or left the blade out. A quarter of the blades of a ship propeller was open at 0.8 to 0.9 of the radius at Standard, and 60 % of them nearest the tips. A stirred tank of 270 mm lost four of its six blades and all four baffles, 2.7 mm thick, without a word. Such a part now has a wall on both its sides wherever it goes through a cell. With only a tenth of the outer blade open the propeller's torque still came out 17 % over the measured one; without holes it is 5 %. What is thin both ways, a wire or a mast, is still left out where it is thinner than the cells. The mesh says so now also for what stands inside a part, for a piece of a larger part and for a part of any size, with the cell size that puts it in.
- **The wall layers of a propeller or a stirrer go by how fast its tips go.** They were planned for the stream alone, and for 1 m/s in a closed tank. The blades of a ship propeller go through the water at 9.6 m/s in a stream of 2.5, so their layers came out several times too thick for the wall treatment they were made for.
- **A second wing section leaves the first one's mesh as it was.** In a saved case both were written to one file, so the mesh of the first angle of attack became that of the second, without a word.
- The mesh of a wing section goes with the case when you save it. It stayed in the computer's temporary folder, and once that had been emptied the case could not be run again.
- **The drag of a wing section turns with the flow when you turn the flow at its inlet.** The field for the angle there tilted the flow out of the plane of the 2D mesh. Turned in that plane by hand, the drag stayed along the chord and was told wrong, without a word. A case saved like that says so now, and one click puts it right.
- **A wind tunnel says that its walls turn a tilted flow back.** With an *Angle of attack* of 8° at the inlet a wing had a lift of 0.8 N, where the same wing turned 8° has 107 N, and nothing told you. The case check does now, and its button turns the part instead.
- A **Stop** that comes just as a run ends by itself leaves its solution, so you can still look at it and go on from it. It was lost, most easily on a large mesh, whose last files take some seconds to write.
- On Windows a run that has ended does not go on standing as running because its own file was read just then. Windows does not replace a file that somebody has open, and Studio reads that one all through a run. FluidCraft tries again now, as it does with case files.
- File > Saved states lists each moment of a run once, with all you can do with it. The end of a run stood there twice, as the fields you look at and as what a run goes on from, and a steady run was told in seconds, which it does not have.
- The New case window keeps its place while you fill it in, and Enter in a field makes the case. It moved when a file had been read and when you picked another card, so a click could miss its button.
- The time bar knows at once when a run has ended, and says which run the state on show is of. It could go on saying that new states would come. It is not there when a run has only one saved state, which the scenes show anyway.
- **Every point of a plot is in view when the plot is not of a run.** The vertical range left out the first tenth of any plot, as it does for the start of a run. So the peak of the suction at the nose of a wing section, the lowest values of a histogram and the first value of a parameter study could lie outside the picture.
- A boundary on an imported mesh, such as a wing section's, is offered the surfaces of that mesh. The list had the sides of the wind tunnel too, which are not on it.
- A picture that names a boundary or a part as the tree does ("Part surface") shows it. It was empty unless it had the mesh's own names of the surfaces.
- **Looking at a scene no longer changes the case.** A scene with a wall in a colour of its own had the last digit of that colour moved when it was opened, so a case that was only looked at had a step to undo and asked to be saved.
- A run that an older FluidCraft saved, and that this one cannot go on with since it meshes the case differently, says so. It said only that the checkpoint was for another mesh.
- A run that cannot go on because the mesh was changed in between says so at once, with what was changed and how to give the case that run's set-up back. It made the new mesh first, which can take minutes, and then said only that the checkpoint was for another one.
- **The time left of a run that goes on from an earlier one is right.** It was worked out from the iterations of both, and said 44 seconds with eight minutes to go.
- **What lies behind a surface no longer shows through it as dots.** In saved pictures, reports and the pictures an agent asks for, small triangles were drawn nearer the eye than they are, by metres where the room around the part is wide. The lower part of a tree showed through a section above it, and the wind behind a house through its roof.
- The filter over the tree is empty when you open or make another case. It kept the words from the case before, which hid most of the new one.
- The title over a long explanation of a property is whole. It was cut in half.
- **A study of the wind comfort says which directions another version of FluidCraft ran.** They stay with the study when you update, and *Run them again* runs them with the version you have. The page says it too, and so do `wind_comfort.status` and `wind_comfort.results`.
- **A case opened again is judged by its last run.** It stands on the validity ladder where the run left it, *Valid simulation* or *Verified* when its checks passed, the advice speaks of what the run showed, and a Draft offers the run at Standard. It read *Ready to run*, beside the answer of a run that had ended.
- The examples open from a copy in your Documents folder on Linux in other languages too, where it has another name (*Dokumenter*). The copies went to the folder for temporary files, and the results of a case never saved to the folder Studio was started in. Without such a folder both go to your home folder.
- **A setting that is only switched on is told as a change.** What was changed between two runs left out gusts and the correction for curvature when they were switched on as they come, so two runs with different answers looked like the same case.
- On Windows a mesh, a saved flow and the copy of unsaved work wait for their place when a virus scanner or a backup program has the old file open. The new one was given up at once, with an error.
- A STEP file on a computer without SolidCraft: the message says that the part can be saved as STL or 3MF in the CAD program instead. It only asked for SolidCraft.
- The map of the wind comfort has the size its window has room for. On a small screen its lower part and the key to its colours were out of sight.
- A force that is nothing beside the drag, as the lift of a ball in a symmetric flow, reads 0 N. It read -5.315e-7 N. Exported values are as the solver gave them.
- A plot over an angle has its marks at parts of a turn, such as every 45° or 90°. They stood at 50°, 100° and 150°.
- A line of text on a small picture stays off the colour bars.
- *Clear* empties the Output window. The line of the latest run stayed in it.
- **A pressure drop starts at every kind of inlet.** With a mass flow, a volume flow or a total pressure at the inlet of a pipe or a pump the report had no value, and the case was said to have no inlets. An outflow is an outlet for it too.
- **A mesh too large for the computer's memory is told before the run starts.** *Final* on a large part can take 100 GB, and with the finite-volume solver that was found out only when the mesh had been made. The box above the tree and the check before a run now say what the run takes and what the computer has left, with a button for the fidelity that fits, and a run that cannot fit does not start.
- **An inlet with a mass flow, a volume flow or a total pressure has a turbulence of its own**, and so has a free stream. Only a velocity inlet had the fields for it, so air from a fan or water from a pump always came in with an intensity of 1 % and a viscosity ratio of 10. Now you set the intensity and the viscosity ratio or the length scale there too.
- **A study of a case whose inlet gives a flow varies the flow.** It put the inlet's speed first, which changes nothing there, so every run gave the same answer. The flow stands first now, and `speed` is refused there with the name of the number to vary.
- **A flow through an inlet into a part makes the case's speed.** The speed that coefficients are taken at, the time the flow takes through the domain and the advice on the time step stayed at what the inlet had before it gave a flow.
- **Numbers that stood without a unit have one.** The heat flux or the temperature of a wall, the temperature the flow starts with, the height and the roughness of a wind profile, the thickness of a thin wall and more were bare numbers in a parameter study, and some of them in the list of what was changed since a run. A study's window takes a temperature in °C now, as its own box does. An expression of another kind, such as watts for a heat flux, is refused with what is expected there.
- **A study says beforehand which of its values do not fit in the memory.** A value that asks for a very fine mesh, or *Final* on a large part, was found out when its turn came, after hours with the others. Now the study says it before it starts, and what fits only with the help of the disk has a warning.
- **A report on a boundary has its value too in a case you open again**: the force on one surface, its pressure and its friction, the flow through an outlet, the pressure drop from one boundary to another. A run now keeps what the flow has on its boundaries when it ends. Before, such a report had to wait for a new run, and for runs made with earlier versions it still does.
- **A report you add after a parameter study has its values without new runs.** **Add it to the table** in the Study tab, or `study.start` once more, reads them from the flow that each steady run ended with. A point that you moved since, or a formula that you changed, is told there and read again in the same way. Before, every run of the study was made again.
- **A fidelity is what it says, also where a cell size was set by hand.** With a surface cell size in millimetres, *Draft*, *Standard* and *Final* had the same cells on the walls, and after two of them the box said that a finer mesh would hardly move the answer. A mesh with a base, surface, wake or minimum size of your own reads *Custom* now. Picking a fidelity takes FluidCraft's sizes and says which of yours went, and runs with the same cells on the walls no longer count as a comparison of meshes.
- A fidelity sets the step limit that ends the run. In a case with two it set the one that did not, and the run ended after 400 iterations where *Final* had promised 2000.
- The explanation of a fidelity says what the run of your case goes on until: how hot a chip gets, the pressure lost in a pipe. It named the drag whatever the case was for.
- **The geometry view starts at the part.** An example opened on a large empty box with something tiny in it, since the view held all of the wind tunnel. Now it starts at the part and what stands beside it, such as the trees before a house, with an arrow in front of it the way the flow goes. **Fit** shows the entire tunnel.
- In a 3D view close to a part that is small in its tunnel, lines behind the part shone through it: the edges of the tunnel, and those of a mesh on its far side.
- A long line of text on a picture is broken in two rather than drawn too small to read, and one in a narrow 3D view is no longer cut off at both ends.
- An agent that gives a number with a unit to a command that takes the number alone is told what it is: "in SI units 12 mm is 0.012 m". `object.patch` takes the plain name of a setting ("base_size" as well as "/base_size") and several of them in one map, and it reads a unit for a setting that has not been given before.
- A command that names something the case does not have says what you may have meant, or which there are: `no report named "drag force"; did you mean "Drag force"?`. It only said that there was none.
- An agent that asks a run to go on after its answer has settled is told what it settled by and which number asks for more: `"Drag coefficient" stays within 0.5 % over 100 iterations`, and `object.patch` with `/tolerance`. The place of the number was left open.
- **A small part on rough ground gets the k-ω SST model, not the transition model.** The automatic choice took the transition model for a road sign or a shed in the wind, and FluidCraft then warned against it, since that model knows nothing of what roughness does to the air near a wall. The advice no longer sends you from the one to the other and back.
- **Thin sheets, fins and slender bars keep their edges in an automated mesh.** Where a part is about one cell thick its two edges run side by side, and points of the wall went to the wrong one or stayed between them. A road sign of 4 mm steel had bites up to 4 cm deep in its rim, and its run was lost within 3 steps at Draft. Each side of the part now keeps to its own edge: the sign's run settles, at 135 N in a wind of 10 m/s, and a coarse mesh of a heat sink has 99 % of its surface where it had 95 %.
- **A run that loses the flow says where.** The error asked you to check the mesh "near this point" and never named the point. It has the place where the flow goes fastest now, as in "the flow diverged: its speed reached 1.5e6 m/s at (0.060, -1.200, 2.000) m".
- An agent that sets up a case from a template is told how the part stands in the stream, and which openings the fluid comes in and leaves through. A sign standing edge on to the wind, or a tee with the water going in at the wrong end, showed only in the pictures of the finished run.
- An agent puts the flow round the parts again with the domain `{"fluid": "around"}`, as it puts it inside them with `{"fluid": "inside"}`. It was told that `x_min` was missing.
- A steady run no longer says that it ignores a stop after three flow-throughs, which only a run in time has and nobody had set.
- The advice on wind that is slower near the ground says that the same wind at every height is right for a car or a train in still air, and keeps quiet over a road that moves with the air. A truck was offered the wind at sea.
- How long a part takes to follow the temperature of the air goes by the part itself, not by the box round it. A heat sink with thin fins was said to need 33 minutes, and it needs 4.
- **Runs on a car with a prism stack pinched shut no longer diverge, as they did in 0.14.0 (DrivAer, simplified, 293 k cells: it 42; 0.13.x ran 150).** The rule for the centres of thin cells (0.14.0) moved the centre of a cell with only three faces a sixth of its size, and that one cell sent the run to 1e6 m/s. Cells with fewer than four faces keep the pyramids' centroid again.
- **An LES counts the thin cells at walls for its Courant number.** The largest Courant number a run in time shows, its advice afterwards and adaptive time steps left out the cells at walls (those closer than their own longest edge). That is right for RANS, where the flow goes along thin wall cells, but a wall-resolved LES has its eddies there, and a mesh with finer streamwise cells at the wall than away from it could run above Courant 1 there unnoticed. The automatic LES time step already used every cell; now the reported and adaptive Courant number does too. DES keeps the rule (its attached layers are RANS).
- **The box above the tree says why a run failed, not only where.** An error that begins with the name of a boundary, a part or a file was cut at that name, so the box and the table of a study read "boundary Inlet" alone. They have what is wrong with it now.
- What was changed between two runs has its unit for the heat of a solid and a material's thermal expansion as well: "Heat source of solid "Chip" 20 → 30 W". It had the numbers alone.
- A finite-volume run that fails before its first step, for instance while its mesh is made, is listed with its own solver by `results.get` and `results.list`. It was said to be a lattice run (`lbm`).
- **A report lights up what it is taken on.** Select *Flow through Opening 2* in the tree, and the geometry shows that opening; for the pressure drop it shows the openings the pressure is taken between, and for a mean of another report what that one is taken on. The whole part lit up, which does not tell which opening is number 2.
- **A command in the help window is shown as it is written.** The window took a bracket in a command for a link's and left it out, as in `study.start {"parameters": [{…}]}` of tutorial 2, and the command failed when copied from there. The same went for two commands in the user guide.
- **The temperature of a part that makes heat no longer lags behind the flow.** A steady run solved the fluid and the solids in turns, so a part came only a little closer to its temperature in each iteration, least of all where the cells at its walls are thin. The processor in a box of electronics read 79 °C when its Draft ended, on its way to more than 100 °C. Solved as one system it follows the flow from the first iteration. What had settled before is the same: the chip on the start page still gives 49 °C at Draft.
- **A small part that makes heat and stands on another no longer gets half a million cells inside it.** They went by the finest faces of the flow's mesh on it, those along its foot. A chip of 30 × 30 × 10 mm had 704 512 cells inside it, and has 1 125 now, so that an iteration of the box of electronics takes about 2 seconds for 6 to 7.
- **An inlet that gives a flow rate or a total pressure says how warm the flow comes in.** The field for it was missing in the panel, and the temperature could only be given by an agent.
- **What leaves through an opening with a total pressure takes its heat and its gases along.** The fluid goes both ways there, as through the open sides of a box in still air. What left was counted as warm as the fluid outside, and as clean, so the warmth of a part and the gas of a leak piled up in the last cells before the opening. And a fire or a flame may have such an opening as its only way out: the run was refused for want of an outlet.
- **The Mach number before a run is that of the narrowest opening, and of a gas.** Air at 3 bar into a nozzle was told as Mach 8.25, the speed that a liquid would get, and is told as 1.28. A flow that leaves through a narrower opening than it comes in by was told by the speed at the inlet.
- **The warning that wall layers are thin no longer counts those in cells that the mesh made finer by itself.** There the layers are as thin as the cells ask for, and nothing is wrong with them.

## [0.14.0] – 2026-12-29

From a part to an answer in fewer steps, on the finite-volume solver that Studio's new cases use.

### Added
- **Advancing layers, a mesher for parts with sharp edges.** A fourth choice in the automated mesh's row "Mesher" (`value.set` field `mesher`, `"advancing_layers"`), after the advancing layer mesher of STAR-CCM+. It lays even triangles on the part, with every sharp edge as an edge of the mesh, grows the prism layers out from them and fills the rest with polyhedra. The layers go like a fan round every edge and like a cap round every corner, and fill inward corners, so the first layer is as thick as asked for all the way round. No needle cells where a fan starts, and the cells on the last layer are two to three times as high as it. Where walls stand close the cells get smaller and the layer on the wall keeps its thickness as long as there is room. At the bottom of a groove of less than 40° the layers come down to nothing. Parts that overlap or stand on each other are joined first; a surface with holes goes to the polyhedral mesher with a warning. A box that stands askew, whose run on the trimmed mesh is lost after 84 iterations, runs through, and a wing's drag coefficient comes to rest at 0.228, where the trimmed mesh gives 0.254 and meshes of five times the cells 0.19.
- **Fidelity sizes finite-volume runs too.** Draft, Standard and Final set the cell sizes of an automated mesh and when a steady run stops: when the drag stays within 1, 0.5 or 0.2 % over 100 iterations, after 500 iterations at most for a Draft. Before, the choice was there for the lattice only, and a steady run went on to 2000 iterations unless its residuals fell below 1e-5. A new wind tunnel starts at Draft. A mesh with a base size of your own reads *Custom* and keeps it. An imported mesh or a block mesh has the cells it was given, and a steady run on it goes on as long as at Final. (STAR-CCM+: base size and stopping criteria; Fluent: mesh sizing and number of iterations.)
- **What a finite-volume run costs, before you press Run.** Cells, memory, time and device stand beside the fidelity, in the list of fidelities and in *Before you run*: "about 73 k cells, 45 s to 2 min on the CPU". The time runs from the first iteration at which the answer can have settled to the most it may take, on the speed of the last such run on this computer (a rough figure before the first), which Studio remembers. When a run stays on the CPU although its mesh is large enough for the graphics card, it says why. On a mesh of your own, which has no fidelity, the cost stands there alone.
- **The answer above the simulation tree.** The box shows the drag so far while a run goes, and when it ends the drag coefficient, the force and whether they have settled ("Settled: it moved by 0.2 % over the last fifth of the run"). After a Draft it offers **Run at Standard**, with what that costs. Each report has its value after its name in the tree, and *Report values* has a column that says how each stood at the end of the run. A change to the set-up after a run is told there too, and why a run failed.
- **A run says how far its mesh has come**, and **Stop** works while the mesh is made. The mesh stays in memory, so the next run of the same mesh starts at once.
- **New case takes 3MF and STEP files as well as STL**, and shows how large the part becomes in the unit you pick before the case is made. A part that cannot be read is told there.
- **How hot a part gets, in one click.** Right-click a solid that conducts heat and pick **Report its highest temperature**. When the solid makes heat, as a chip does, that temperature leads the answer of the run, before the drag, and the advice before a run offers the report when there is none.
- **A report added after a run has its value at once.** A finite-volume run keeps the flow it ended with, and a probe, the flow through a plane or the force on one of the surfaces is read from it as soon as you add the report. Before, the run had to go on for it, and a report on a plane made after the run had to wait for a new run.
- **Points around** in the *NACA airfoil* window sets how fine the mesh of a wing section is. Its drag needs a fine mesh, and only an agent could ask for one. The section comes with a *Lift coefficient* and its plot beside the drag's.
- Agents: `run.preflight` and `case.level` give the cost of a finite-volume run (`estimate`, `levels`, `time`), `run.status` gives `meshing` and `answer`, reports give `trend` and `moves`, and `template.apply` and `geometry.import` take 3MF and STEP files.
- **The flow inside your parts: pipes, ducts, valves, manifolds and tanks.** Set a region's **Where the
  fluid is** to *Inside the parts* and FluidCraft finds the openings of the part as it is drawn, wall
  thickness and all, puts a flat lid on each, makes one the inlet and the others outlets, and meshes
  the hollow with trimmed hexahedra and prism layers. Parts that meet share their fluid, a closed part
  in it is a body the flow goes around, and a part that is the volume of the fluid already is taken as
  it is. The sizes of the mesh, the first layer and the advice go by the hydraulic diameter and the
  speed at the narrowest opening, the reports by the pressure drop, and a pipe's own wall can conduct
  heat. The region's panel lists the openings, the geometry scene shows the fluid with an arrow at each,
  and agents have `region.set` with the domain `{"fluid": "inside"}`, `region.inside` and
  `part.surface.close_openings`. The friction in a laminar pipe is within 0.2 % of 64/Re, straight or
  askew to the mesh, and in a turbulent one at a Reynolds number of 100 000 within 2.5 % of the measured
  one (`fv-pipe-inside-part`). See [Internal flow](docs/models/internal-flow.md).
- **New case and the start page have a card for it, *Flow inside a part*.** Give it the pipe, the duct,
  the valve or the tank, the speed at the inlet and the fluid: the case is ready to run, with its lids,
  inlet and outlets in place, the pressure drop as the answer and a first picture that follows the
  bend. Agents start it with `template.apply` and the template `internal_flow`.
- **Laminar or turbulent by the pipe's own Reynolds number.** With the fluid inside the parts the
  automatic turbulence model is laminar below a Reynolds number of 2300 at the narrowest opening and
  k-ω SST above it, and advice (`bp.physics.passage_regime`) says when a model you picked does not fit.
- **Boundary values as functions of position and time.** Right-click a boundary's number and pick
  **Given as > Function (x, y, z, t)**: `2 * value * (1 - (2 * radius / width)^2)` is the developed flow
  of a round pipe, `value * (1 + 0.5 * sin(2 * pi * 1 Hz * t))` a pulsating one, `t < 1 s ? value : 0 *
  value` one that stops. For the speed, flow rate and total pressure of an inlet, the pressure of an
  outlet, the temperature or heat flux of a wall and the passive scalars, in the pressure-based solver.
  Units are checked as you type, a set of examples is one click away, and `radius`, `edge` and `width`
  measure the opening wherever it lies. Agents have `boundary.function`. Pulsating flow between two
  plates (Womersley's) comes within 0.7 % of the exact one, and a swinging wall temperature within 0.3 %
  (`fv-boundary-functions`). See [Boundary values as functions](docs/models/boundary-functions.md).
- **Conditions in expressions.** An expression of the parameters, a parameter and a function choose between
  values: `U_inf > 20 m/s ? 2 mm : 5 mm`, with `< <= > >= == !=`, `&&`, `||` and `!`.
- **Heat between solids that touch, with the resistance of the joint.** Make two parts that lie against each
  other solids, and heat crosses from the one to the other where they touch: a chip, the paste and the heat
  sink on it, a pipe in its insulation, a board in its case. FluidCraft finds where that is, face by face, on
  meshes that need not match. A solid's panel has **Contact with other solids** with *One piece*, *Contact
  resistance*, *Layer between them* (a paste or an air gap, by its thickness and conductivity) and *No heat
  crosses*; agents have `solid.contact`. The run ends with the heat each solid gives the others, its hottest
  temperature and the step in temperature across each joint, and advice (`bp.cht.perfect_contact`) says when
  two parts touch without a contact given. Resistances in series come out exact (`fv-cht-contact`). See
  [Conjugate heat transfer](docs/models/conjugate-heat-transfer.md#solids-that-touch).
- **Trees, hedges, forests and reeds in the wind.** **+ Add to the set-up** > **Physics zones** > **New zone** >
  **Tree**, **Hedge** or **Forest or shelter belt**, and pick the plant. Nothing is meshed: the leaves hold the wind back,
  turn part of its work into turbulence (in the k-ε and k-ω models) and can cool the air. Six kinds of plant bring a leaf
  area density and a drag coefficient from published measurements, which you can set yourself, along with the
  leaves over the height and the constants of the turbulence. A crown keeps its leaf area on a coarse mesh,
  because each cell takes the leaves of the part of it that the crown covers. The run reports the force on each
  tree and the speed among its leaves, plants work in free-surface runs too (reeds, kelp), and advice
  (`bp.vegetation.*`) speaks up about too few cells, too little room around the trees, a solver or a turbulence
  model that leaves them out and numbers that do not fit a plant. The wind in a deep forest comes within 0.14 % of the exact solution
  (`fv-vegetation-canopy`). See [Trees and other vegetation in the wind](docs/models/vegetation.md).
- **Trees, filters, fans and propellers in the lattice Boltzmann solver, on the graphics card too.** A lattice run
  blew through a case's physics zones as if they were not there. Now plants and porous media hold its flow back,
  and fans and propeller disks push it, with the settings, the curves and the figures at the end of the run that
  the finite volumes have. A hedge or a filter thinner than a cell keeps all of its resistance, zones may lie
  across grids of different spacing, a saved run goes on with the push its fans had, and a run gives the same numbers
  every time, however busy the computer is. A filter takes its pressure drop within 0.001 % in an exact flow and 0.05 %
  in the tunnel, a fan runs on its curve within 0.5 %, and the graphics card gives the processor's flow
  (`lbm-zones-media`, `lbm-zones-disks`). The case check says which zones the lattice still leaves out: nets, rotating
  zones, actuator lines and propeller disks on blade elements.
  See [Zones in the lattice Boltzmann solver](docs/models/lattice-zones.md).
- **Wind comfort for people on foot round buildings.** How much of the time does it blow too hard to walk, stand or sit
  there? **New case** > **Wind comfort round buildings** takes a map file or a model of the buildings, the land round
  them and a file from a weather station (seklima.met.no, KNMI, Open-Meteo or any CSV file). FluidCraft gives the
  tunnel the room, the ground, the wind and the cells that the guidelines of the Architectural Institute of Japan and
  of COST Action 732 ask for, and runs the wind from every direction, one after the other. **Tools** > **Wind
  comfort…** draws the ground in the classes of NEN 8100, Lawson or the City of London, marks where the wind is
  dangerous, and writes a page to hand over, in English or Norwegian. The criteria of the City of London count the
  gusts of a place beside its mean wind, and so does a study that goes by them; with the other two you choose. Another
  weather station or standard needs no new run, and a study goes on where it was stopped. Agents have `wind_comfort.*`
  and the template `wind_comfort`. Round a tower among low blocks in a wind tunnel the mean wind over 105 places came
  out as measured, and 8 % over it with finer cells; a single place is often a quarter off (`fv-wind-tower`). See
  [Wind comfort](docs/models/wind-comfort.md), also for what it leaves out.
- **Gusts in the wind of the lattice Boltzmann solver, and ground that holds it back.** Over land the wind swings by a
  tenth to a third of its speed, and that decides how far the wake of a building reaches. Tick **Gusts come in with the
  wind** on an inlet with an atmospheric wind (`gusts` of `boundary.wind`), and the wind comes in with the swings and
  the stress of the land in front of the tunnel, while a ground with a roughness length takes off it what that land
  does. Over flat land it stays as it came in: the mean within 6 % at every height on cells of 5 and of 2 m, and within
  7 % from 1.5 m up over a suburb on cells of 0.6 m (`lbm-wind-over-land`). On the processor and on the graphics card, and
  with your own strength and length of the gusts. A tunnel that is made ready for a study of the wind comfort on a
  lattice has them. See [A wind with gusts](docs/models/gusts.md).
- **Finer cells down to the ground in the lattice Boltzmann solver.** With local refinement on, a part that stands on the
  ground was refused, so a car or a building needed small cells in the whole tunnel. Now the boxes of finer cells stand on
  the ground, a wall or a mirror of the tunnel with the part, also when they follow the flow, on the processor and on the
  graphics card. A block on the ground gets the drag it has with small cells everywhere within 0.6 %, with a quarter of the
  cells. **Room round the part** says how far they reach round it: round a low, wide part, such as a town, less than the
  half part length that they always had spares many cells high over the roofs. A study of the wind comfort on a lattice has
  them where people walk. See [Finer cells round the part](docs/models/lattice-refinement.md).
- **The law of the wall in the lattice Boltzmann solver: the right friction on large cells.** On a car, a ship or a building
  the layer of slow air beside the wall is far thinner than a cell of the lattice, and walls that simply hold the air took
  up to twice the friction they should. The air left the body too soon, and the drag came out at more than twice the
  measured one. Now the walls take the friction that has been measured for such a layer. It is on by itself where the
  lattice cannot resolve the flow and the Reynolds number is 500 000 or more, and **Wall treatment** in the physics decides
  it otherwise. The mean speed between two walls is within 4 % on eight cells from the wall to the middle, where it was
  21 to 28 % off, also when the walls lie at a slant to the cells, and in a pipe within 3 % (`lbm-wall-law`). The Ahmed body,
  a simplified car, has a drag coefficient of 0.27 on 32 cells, where 0.30 is measured and 0.72 came out before. In the
  streets round a tower among low blocks the mean wind is 19 % weaker than the measured one, where it was 27 %, and it
  swings 22 % too little, where it was 41 %; beside the tower it is still a quarter too weak and behind it a third
  (`lbm-wind-tower`). At a sharp edge the stream leaves the part along the side that it came by. On the processor and
  the graphics card, with finer cells round the part and on walls that move. See
  [The law of the wall](docs/models/lattice-wall-law.md).
- **Rough walls in the lattice Boltzmann solver.** How rough a wall is was for the finite volumes only, but for the ground
  under a gusty wind. Now the lattice's walls feel it where they take the friction of the law of the wall: a painted hull, a
  worn surface, hills with the roughness length of their land. In a pipe with sand on its wall the mean speed is 2 to
  4 % below Nikuradse's measurements. Where the walls hold the fluid the run says that they are as smooth, and the advisor
  offers the law. On the processor and the graphics card. See [Wall roughness](docs/models/wall-roughness.md#in-the-lattice-boltzmann-solver).
- **Walls that move in the lattice Boltzmann solver: the road under a car, its wheels, a belt, a drum.** **Wall moves** on
  a wall was for the finite volumes only, and a lattice run with it was refused. Now the lattice slides a wall and turns
  one about its own axis, on the processor and on the graphics card, also where finer cells stand on it, and the forces
  on such a wall are there with the others. A belt shears the fluid as the exact solution says, a cylinder that turns in
  another has its torque within 0.2 %, and the lid of a cavity at a Reynolds number of 100 stirs it within 0.5 % of its
  speed of the published table (`lbm-moving-walls`). A wall that goes more than twice as fast as the wind makes the
  run's steps shorter. Rotating zones still need the finite volumes.
- **Buildings from a map in the finite-volume solver too.** It refused them, because buildings on a map share walls and
  overlap. The mesher now takes what they fill together. Before, only the lattice solver ran them.
- **Boxes at a slant.** A physics zone, a zone of finer cells and a derived part can be a **Turned box**: a hedge along
  a street that runs at an angle, or a net across it. The mesher refines along the box's own sides.
- **Physics zones in the 3D views.** The geometry scene draws the trees, fans, propellers, porous media and
  rotating frames in outline; click one to select it. Right-click a zone > **Show in scene** puts its shape,
  see-through, into a picture of the flow, and the scene editor lists the zones beside the derived parts.
  `scene.add_displayer` and the `highlight` of `scene.render` take them by name.
- **Physics zones in a wind tunnel, from Studio.** **+ Add to the set-up** offers porous media, fans, propellers,
  nets and trees for a wind tunnel with a finite-volume solver too. Before, that took a command.
- **A condition for the outside of a solid** (**Where nothing touches it**, `solid.outside`): convection, a
  temperature or a heat flux wherever neither the fluid nor another solid touches it, such as the outer side
  of a pipe with the flow inside it. Without one no heat crosses there, as before.
- **Three more examples on the start page.** Water through a pipe bend, with the profile of a long pipe at its
  inlet, a house behind trees in the wind, and a chip with a heat sink on a circuit board. Each has its pictures
  set up and runs on the CPU in a few minutes.
- **Four validation cases for what most people try first**, set up as the tutorials do it, on the mesh the
  program picks by itself: a car (the Ahmed body), simple shapes, a building in real wind (the 6 m cube at
  Silsoe) and a wing section. In 0.13.0 the drag of the car is within 2 % of the wind tunnel, and that of
  shapes with sharp edges within 7 % when they have room around them. Other numbers miss: the suction on the
  building's roof is 42 % too weak, and the section stalls five degrees too early.
  [VALIDATION.md](VALIDATION.md) has them all, and [known limits](docs/known-limits.md) what to look out for.
- **Twenty-one validation cases that only ran now have an answer**, against an exact solution or published
  numbers: liquid films (three), ice on a cold wall, radiation through a slab and in a cavity, gases that
  diffuse into one another, the periodic channel, the sliding mesh, the mesh interface, the mixing plane, a
  stirred reactor, the temperature of a flame, the properties of air, the age of the air in a room, sand
  that settles, wind over land, where the sun stands, what a flat roof takes from it, the friction in a pipe, and a
  propeller disk in open flow.
- **Parts that turn, against measurements.** Five validation cases with grids and tests of their own: a disk in a closed casing (Daily and Nece), a stirred tank with a Rushton turbine, the ship propeller DTMB P4119, the axial fan FAN-01 and NTNU's model wind turbine T1, all with a rotating zone (frozen rotor) or turning walls and k-ω SST. At the design points the propeller's thrust is 3 % under the measurement and its torque 0.4 % over, the wind turbine's power is on it and its thrust 3 % under, and the fan's pressure rise is −19 to +23 % and its power +1 to +8 % off over its curve (+7 % and +1 % at the design flow, and +9 % and +1 % on a grid three times as fine). The disk's torque is −1.3 to +7.2 % off at Re 1e6 to 1e7, and the stirred tank's power number +3 % to −15 % as its blades get thinner. The curvature correction, which the advisor suggests for what turns, is tried on all five as well: with it the fan's pressure rise at the design flow is 2 instead of 7 % over the measurement on 120 000 cells, and 1 instead of 9 % on 355 000, and the thin blades of the tank 13 instead of 15 % under, and the disk, the propeller and the turbine stay as they are. See [VALIDATION.md](VALIDATION.md#rotating-parts) and, for how many cells such a grid takes, [rotating frames](docs/models/rotating-frames.md#how-fine-a-rotors-grid-must-be).

### Changed
- Two solid parts that touch now pass heat as if they were one piece. Before, no heat crossed between them. For the
  old result give the pair the contact *No heat crosses*.
- **Run after a finished run asks what you want**: the same case at the next fidelity, more iterations, or to start over. Before, it gave an error about the stopping criterion. Where the forces still changed at the end, the box above the tree says "Run longer" with a button beside it that goes on from there.
- **The cells a mesh will have are estimated from the mesher's own grid**: within 30 % on the six parts measured, at Draft and Standard. On a slender part the old estimate was seven times too low.
- **A temperature has settled when it moves by less than 1 % of how far it has gone**, not of its value in kelvin, and it is told in degrees: "Not settled: it still moved by 0.93 K". By the value, a chip that warms up by 32 K had settled with 1.6 K to go.
- The advice after a run agrees with its answer. A Draft that has settled is sent on to Standard and not told off for its residuals, a small side force that still moves does not hold back a settled drag, and a run you stop during its start-up is not judged at all.
- The advice on the cells at the wall says which way they are wrong ("too thick for the wall treatment. Make the first prism layer thinner"), not "thinner or thicker". On a mesh with its prism layers switched off, the run no longer asks to make thinner what is not there: one piece of advice asks for the layers back, and once you have given a reason it is quiet.
- **The HTML report says what Studio says, and starts with it.** The value the run was made for comes first, with whether it has settled in Studio's words, then the pictures, and a line at the top leads to the errors and warnings. A steady run counts iterations; the page gave it a simulated time and a peak it does not have ("300 iterations" was "5 min 00 s"). The number of cells is there for every finite-volume run, the stopping criterion says what it asked for ("Steps: 300 iterations"), and advice you set aside stands with its reason. The label at its top is *Rough answer* or *Not verified*: it said "Draft" about a run at Final too.
- A lattice run has at least 100 points in its plots, however fast the graphics card is. A short one was a handful of points, too few to tell whether its answer had settled.
- **A run opens on a picture with the part in it**: the case's own first picture, as the examples have, else a section through the part. For a car on the ground that is the section from the side. The one from above, which a run always opened on, lies in the air over the car. A picture or a plot of the run that is already in front stays there.
- A run that has ended by itself reads "iteration 250", not "250 / 500 (50 %)", and has the number of its result folder everywhere in Studio.
- Text fields, lists and buttons have an edge in light mode, where a field was white on white.
- **Import STL…** is now called **Import part…**, as it takes 3MF and STEP files too.
- **Forces from a lattice run at a Reynolds number of 500 000 or more change**, most of all the drag of round and
  streamlined parts, since the walls take the friction of the law of the wall there. Set **Wall treatment** to *Low y+* for
  the walls it had before.
- **The sides of a lattice tunnel lie where the domain has them**, whatever the size of the cells. A wall or an open side
  lay half a cell inside it, and a mirror half a cell outside it. Forces change a little with that: a sphere with 16 cells
  across it has a drag coefficient of 1.279 where it had 1.276.
- The layer that damps sound at the open sides of a lattice tunnel is as deep and as strong with local refinement as
  without it. It was deeper the larger the cells were there.
- Boxes that follow the flow go by what a cell has more than half the cells at its height, and by the cells they can reach.
  A wind that is sheared all the way up drew them out over the whole ground.

### Fixed
- **A box keeps its edges in the finite-volume mesh, and each of its sides its own faces.** So does every part whose
  sides have names of their own: a box or a cylinder made in FluidCraft, a STEP or 3MF part with named faces, buildings
  from a map. The mesh followed the sharp edges inside one surface only and cut off those between two, by up to a cell,
  and a strip along an edge could count as the side round the corner: on a coarse mesh the area of a roof was up to 11 %
  off, and the force on it with it. Now the points between two sides all go onto the edge they share, so the box in the
  mesh is the box itself, and the end of a pipe is round. The same box from an STL file, which is one surface, had its
  edges all along. Forces on such parts change a little.
- **A wind over land keeps its speed through the inlet of the lattice Boltzmann solver.** The air of the lowest cells lost
  up to 40 % of its speed on the first few cells down the tunnel, so the wind on a low building was too weak. That solver
  takes a rough ground as a mirror, and across the mirror the inlet let in the speed on the ground itself, which is none.
  Now what comes in at an inlet is what the lattice carries on, also where the speed changes along it. The lowest cells
  keep their speed within 2 %, and a flow that comes in at one speed is the same as before.
- **The edges of the finer boxes in the lattice Boltzmann solver no longer hold the flow back.** Between the large cells the
  flow was drawn with straight lines where it curves. A channel lost 4 to 6 % of its speed to a box in the middle of it, and
  vortices that die away were 8 to 10 % off. Now the curve goes along, with what each of the collisions has in a cell beside
  it, and what goes into a box comes out of it as it was: the channel is as without the box, and the vortices are within
  0.7 %. Forces from runs with local refinement change with that: a sphere in a stream has the drag of small cells everywhere
  within 0.1 % with one box, and was 0.6 % off.
- **What a run with local refinement costs is told as it is.** The time and the memory before **Run**, the cells in the
  report and Studio's mesh panel were those of a whole tunnel in the smallest cells: many times too many.
- A part between two mirrors of a lattice tunnel, which goes from the one to the other, had a gap of one cell at one end.
- **A part that stands on a mirror of a lattice tunnel**, such as a house on a ground without friction or half a car, has
  round it the flow that the whole of it would have. At the foot some of its wall was taken to be half a cell off, wherever it
  was. For half a cube, nine cells wide, the drag was 0.1 to 0.2 % off for that and the lift coefficient up to 0.04.
- **A part placed in a frame is shown, measured and meshed where the frame puts it.** The 3D view, the scenes, the part's
  size, the cells, the memory and the time before **Run**, and a mesh generated before the run left the frame out: with the
  part 5 m away in its frame, all of these had it at the middle of the case. The run itself had it in its place, but for a
  lattice run from the command line, which also turned an inlet's direction in a frame wrong. A frame can now be made before
  the first part.
- **Air in a gap one cell wide comes to rest in a lattice run.** Two walls a cell apart threw it to and fro at every step
  and nothing slowed it down. Under a wheel that rolls on the road it could grow until the run broke. This is for runs with
  the lattice's turbulence model, which all large Reynolds numbers have.
- The line for a thin wall at the end of a run gives the wall's own mean temperature. It gave the fluid's.
- The *Mesh* scene of a new case shows the mesh its runs use, and after a run the one the run made, without **Generate mesh**. It showed the lattice, which only the other solver uses.
- A new case no longer shows the saved states of another case's runs in the time bar: cases that are not saved yet share an output folder.
- **Generate mesh** right after **Cancel** makes the mesh. It joined the one that was being cancelled, and ended with it.
- "Run failed" no longer stands in the corner of the window while the next run goes.
- **A run that fails opens the solver's numerics at the value its error asks to change.** They opened a few rows past the momentum's under-relaxation, also when it was the temperature that diverged, and not at all when it was the turbulence.
- Every value is in sight in the property panels at the width Studio starts with. That width is now up to 330 points instead of 290 where the window has it, room for the names of a new case's models. Many ended outside the panel: those beside a long label, such as "Quadratic constitutive relation (QCR)", the last ones of a row with several fields, and most of the mesh's quality table, which was almost four times as wide as the panel. What has no room beside the rest now goes on below it, a long choice takes two lines, and an empty field shows the whole of what applies instead.
- **A case that an agent opens shows the solution it was saved with**, as one you open yourself does, and so does a case recovered after a crash. Its scenes said "Run the case" until the next run.
- The saved states of a steady run are told by their iteration, "iteration 448". The time bar, the list of saved states and the output window said "step 448, t = 448.0000 s", about a run that has no time, and an XY plot of them had "step 448" for a name. How often it saves its fields or a picture is set in iterations too, with no choice of simulated time.
- A row of a property panel that takes several lines no longer lies over the row below it. The cell size under *Refine the mesh here* in a physics zone and the last of a region's boundaries were hidden that way. A box's size in *Parts* has its unit once, not twice ("0.2 m m").
- The report on how long a run took, or how much memory, is not told that it "has not settled" and needs a longer run.
- **Pictures no longer show speeds that no cell has.** In a cell squeezed thin at a wall, the value at its corners could end far outside those around it. The first picture of a car in a wind of 30 m/s had a scale up to 6200 m/s, and so was one flat blue, while no cell was above 39. Probes, streamlines and exported tables near walls used the same values. y⁺ on a surface now stays within what the cells there have; it could read three times too high. In a fin or a plate one cell thick, the two faces were drawn as if the value changed much between them: a heat sink whose metal differed by 0.25 K from cell to cell had spots 7 K off. `grad(...)` in a field function was as wrong there.
- **A report on a solid or on the whole region is one the case knows.** Asked how hot a chip gets, or for the mean speed in the wind tunnel, Studio said "the case has no boundary, derived part or mesh surface called …", also about the reports its own *Volume* menu makes. A solid that conducts heat can now be picked under *Regions and parts*, and *Mass* takes the density of its material, not the fluid's. The reports and histograms follow a region or a solid that gets another name, and with a free surface they have values too.
- A case you open for the first time, or make anew, starts with a view of its parts. The plots and quick pictures that were open for the case before stayed as tabs, with nothing in them.
- The cards on the start page go on below where the window ends, three examples to a row where the window has room for them. All the examples stood in one row, and those that had no room were out of sight. **New case…** and **Open case…** now stand above them, in sight however many examples there are, and so do the cases you used last and work recovered after a crash, which were at the bottom of the page.
- A line of text on a picture no longer lies over the title when the picture is saved, nor under the colour bar on the screen. It goes below the title and above the bar, and a light panel behind it makes it readable over a part, as in saved pictures.
- What a run says about the first cells at the wall goes by the parts, not by the road under them. A moving road has cells as large as the air around it and no layer to make thinner, and it alone could give a car's run "make the first prism layer thinner".
- **A report on a plane you move follows it.** It kept the values from where the plane was when the run started, also when the run went on. Undo brings back the plane and its values from there. A report on a field function you change follows that too.
- A point probe or a force on named surfaces that you add while a run goes is kept with the run. When the case was opened again, it had no values.
- **A misspelled setting in a command is an error, which says where it stands and what you may have meant.** Agents and scripts had no word of it: 147 of the 318 commands left out a setting they did not know, and all of them did inside a mesh, a boundary, a report or another object, so the case was not the one asked for. Case files open as before.
- **An agent can switch a setting of an object off again.** `object.patch` said "is not a setting of this mesh" about one that goes back to its default, and could not reach a setting in a group whose settings are all at theirs.
- **An agent finds the Studio window that is left when you close the newest of two.** It went on with a case of its own, without a window, while yours stood still.
- **Hold the body fixed** works. It is the button for a body that is free to move in a case with more than two fluids, and it failed with "missing field `body`".
- **`--help` after a command shows that command's options.** `fluidcraft validate sphere --help` started the calculation instead, `fluidcraft run case.fluidcraft.toml --help` the run, and `fluidcraft tunnel --help` looked for a part of that name. The help on `tunnel` now has the units of its options too.
- **The inlet follows the mesh.** A wind tunnel lost its inlet when you imported a mesh, and when you went back to the automated mesh the case had none: nothing said so, and no air came in. The inlet of the mesh that is not in use is now put aside with its settings and comes back with its mesh, at the speed the case has then, and the Output says so. Boundaries on the sides of another mesh read *(not used)* in the tree. In a case that has lost its inlet this way, the check on the open side offers to make it an inlet again; it offered a slip wall.
- **Reports go by the mesh you run on.** With a mesh of your own the list of surfaces for a force report offers that mesh's walls. It offered only the part's surfaces, which such a mesh does not have, and ticking one gave no value and no warning. A pressure drop goes from that mesh's inlet to its outlet. It never had a value there, because the wind tunnel's outlet, which is not in use, was counted too. The check says so when a report is taken on a boundary the mesh in use does not have.
- **Drag and lift are in the plane of a 2D mesh.** *Lift force* was along Z, out of the plane, and so always 0. On a 2D mesh the case's own reports are along the flow that comes in and square to it, also for a flow at an angle, and in space they are along X and Z as before. A report you gave another direction keeps it. A coefficient there says that it divides by chord × thickness; it said the frontal area, which is another number.
- A case on a mesh of your own no longer asks for a part. The tree and the *Geometry* view say that none is needed, and **Show the mesh** opens it.
- The advice on a 2D mesh asks which wall is the body only when a coefficient divides by its size. The three reference cases opened with that warning, and nothing in them could put it right.
- **A mesh you delete takes its boundaries with it.** They stayed on surfaces that nothing had, and the case could not run until you had deleted them one by one. The error about such a surface now has a button.
- **A wing section opens on the wing.** The mesh and the pictures of a body that is tiny in its domain, such as a section in the middle of a circle 200 chords across, showed a disc of one colour. They start at the body; **Fit** shows it all, and **Fit part** goes back.
- The tutorial on the wing section follows Studio as it is, with the numbers its run gives. It compared them with 0.00828, which is NASA's for a variant of the turbulence model; for the one that runs it is 0.0081.
- On Linux, Studio no longer crashes at start when the keyboard library `libxkbcommon-x11` is
  missing. It names the library and the command that installs it.
- **A failed save keeps the old case file in a folder that takes no new files too.** There FluidCraft writes into the file itself, and a full disk
  left half a case. What the file held is now put back when the write fails. If a lost network folder makes that impossible, the message says that
  the file is damaged.
- **A Mac says when a mesh is too large for its memory.** On macOS FluidCraft could not see how much memory is left, so a run that did not fit
  filled the disk with swap files until the system stopped it. It now warns there, or refuses the run, as it does on Windows and Linux.
- **A lattice run gives the same numbers however busy the computer is.** How often it sampled its forces, and the steps at which it saved fields and
  pictures, followed the clock, so the mean drag of two identical runs differed a little. Both now follow the steps. A run that is stopped and goes
  on from its restart file gives them too: the file holds the sample that was under way.
- **Two runs at once share the computer.** On four cores each took up to 17 times as long as it does alone, since threads that waited kept the
  cores from the other run. Now it is about twice as long.
- **Air beside very hot corners stays within the temperatures round it.** With second-order convection a few cells at the edge of a hot block came
  out far too cold: at 1500 W in 293 K air down to 109 K with constant properties, 264 K with laws. The convection of temperature, gas shares and
  other scalars now keeps its second order where they are smooth, and gives no value outside those of the cells round it. Temperatures and
  shares move a little where they change fast from cell to cell.
- **Heat and friction are right at walls much hotter or colder than a gas or a liquid that changes with the temperature.** With a turbulence
  model, air along a wall at 600 to 700 K got a reported heat up to 28 % wrong, a friction 31 to 68 % wrong, and twice its own conduction in
  thin cells. Water and oil whose viscosity follows the temperature took up 25 % too little heat from a hotter wall and gave a colder one up to
  72 % too much; they are now within 12 % of Gnielinski's correlation. With 30 K between the wall and the air the reported heat moves by 1.3 %.
- **A run that is stopped and resumed gives what it would have given without the stop.** It did not with flames, property laws, compressible gas,
  detached eddies, radiation (P-1), the curvature correction, a propeller disk on its curve, a periodic drive, a drying film and parts that bend
  with the flow: what those keep from step to step was missing from the restart file. The first steps after it could be far off.
- **A resumed run keeps its particles.** Those in the flow used to be gone, with their contacts, the wear and the force on the flow. A restart file
  from before this version has none, and the run says so.
- **A resumed run that chooses its time step itself goes on with the step it had come to**, not with the one it began with.
- **A report over the whole flow works in a free-surface run by the region's name.** It said there that no region had that name, and the check
  warned of it in every case. A renamed region or solid takes its volume reports and histograms with it.
- **The foot of a part stands where the part meets the ground in an automated mesh**, and so does the outline of half a part against a symmetry
  plane. The points there stayed on the steps of the mesh, up to half a cell off, so the walls leaned over the lowest cells.
- **The wall layers round a building are no longer crushed at the ground** where fine and coarse cells meet on its wall. A point half way up a
  coarse cell went for the building's lower edge, and stopped a tenth of a cell above the ground.
- **The same part gets the same wall layers every time.** On a part with very fine triangles the layers of the polyhedral and the tetrahedral
  mesher came out slightly different from one time to the next.
- **The air along a wall no longer jumps where the wall layers get thinner or thicker.** The centre of a thin cell was worked out in two ways, and
  where two neighbours got one each a false step in pressure came between them: in a nozzle the speed along the wall went from 130 to 147 m/s
  from one cell to the next, and the run never came to rest. All cells of such layers follow one rule now. The drag moves on automated meshes
  with wall layers: a car's is 3 % lower, that of a ball at a high Reynolds number 4 % lower, and a wing's the same.
- **An even stream through flat triangles or tetrahedra is no longer lost.** They were taken for the cells of a wall layer, with their centres in
  the middle of their faces, and a little noise then fed itself. A stream of 4 m/s was lost in iteration 28 through triangles four times as long
  as high in a plane mesh 1 m deep, as those of other programs often are, and in iteration 3 through triangles 32 times as long as high. Quads
  and triangles side by side, uneven quads and flat tetrahedra did the same. Now only a cell with a second wide face over its first counts as one
  of a layer. The noise dies out on cells of every shape up to 32 times as long as high.
- **A slice of a machine gives what the whole machine gives.** In a slice of a fan or a stirrer whose two sides are a rotational periodic pair,
  the cells at one side take the velocity, its slopes and the stresses of the cells at the other, turned by the angle between them. Some were not
  turned. Beside the pair of a small test ring the shear on the walls was then 1.8 % off, the velocity through a frozen rotor 2.3 % and its
  pressure 6.7 %, how fast sand sinks through water 12 %, the viscosity of a liquid that thins 3.7 %, the curvature correction of
  Spalart–Allmaras 49 %, and the coefficient of the dynamic subgrid model four times its largest value. Slice and ring agree to seven digits now,
  with every turbulence model but the Reynolds stress model, which the check warns of. Radiation between surfaces and along directions, films and
  particles do not follow such a pair rightly yet.
- **Laminar runs in time no longer blow up on the default mesh of a part.** Round a car, a wing, a cube or a slanted plate they were lost
  in the first steps: beside a bend in the wall a thin cell carried the steep change across the wall layers along the wall to the next cell. A run
  with detached eddies round a slanted plate, and one with water over it, were lost in the same way. Such a cell now gives the next one no more
  than the flow round it has.
- **A run in time takes the time step that the flow asks for.** On the default mesh of a part it went by the thinnest cell at the wall, though the
  flow goes along those cells and not through them: a wing in 10 m/s got steps of 0.35 µs, some 3000 times shorter than it needs. It gets 1.1 ms
  now, and is just as steady. Single cells much smaller than those round them no longer count either. Adaptive time steps, the Courant number in
  Studio's status bar, the warning about a time step of your own and the advice after a run go by the same cells. And where the flow comes in
  along Y or Z, the length of the cells that way counts, also in a run that starts at rest.
- **Forces settle faster in runs in time.** The drag of a wing that starts at once in 10 m/s was −376 to −41 N in the first eleven steps, since the
  flow through the cells' faces lost a part of itself in every step, however short. It swings between 83 and −29 N there now, and has settled
  at 16 N after 40 steps. And where wall layers are crushed to some micrometres a little noise in a closed room grew until the run was lost. It
  dies out now.
- **Small eddies keep more of their energy in large eddy simulation.** The solver took more of it the longer the time step was: a vortex of
  eight cells lost 8 to 13 % in two turns with the steps such a run takes. It loses 3 to 5 % now. A mesh that is too coarse for its eddies shows
  that more clearly than before, since more energy is left in the smallest of them.
- **Free-surface runs reckon with cells that slant.** The solver did as if every face stood square to the line between the cells on its two sides.
  On a mesh that slants by 11° on average the speed under water came out 10 % wrong. It is 0.3 % now, on a straight mesh 0.2 %. Over a steep ridge
  with thin wall layers water at 1 m/s went up to 78 m/s, or the run was lost.
- **A trace of air in water, or of water in air, sets nothing in motion.** On cells that slant, as little as 1e-10 of the other fluid gave the cell
  beside it the whole weight of water in air as a force, and still water along a slanted wall began to swirl with several centimetres a second.
- **One folded cell in an imported mesh no longer spoils a run.** It drove still water to 2.5 m/s and the water round bubbles to 147 m/s.
- **A body that gains or loses speed in water feels the right force on overset meshes.** A cylinder pushed from rest under water felt 32 N/m the
  wrong way, where the water holds it back with 73 N/m. One that falls into water now keeps within 0.3 % of the speed it has when the whole
  mesh goes with it, before within 2.2 %. The meshes' pressure is solved as one, so what happens on one is felt on the other in the same step.
- **The force on a body that moves in water no longer jumps when the time step changes.** With steps that get shorter and longer, as a run
  chooses them itself, it went from 76 to 435 N/m and then to −117 N/m where 73 N/m is right.
- **Walls that are not part of a moving body stand still.** When the whole mesh went with a body through a water surface, the floor and the sides
  of the tank went too and drew the water along, at up to half a metre a second, and a wedge that should float kept sinking.
- **A launched boat starts with its mesh where the launch leaves it.** On an imported mesh, on blocks and on a sea mesh drawn along the level boat,
  the whole mesh turned 58° bow down within the first time step, through a sea at rest and at a Courant number of 23 to 70. It stands there from the
  start now. A drop on the sea mesh as it comes, drawn for the launch, is as before.
- **A wind tunnel that gets a free surface says when it fills with water or runs dry.** It was "ready to run", though the run started with air
  everywhere, the inlet let water in over its whole height and the outlet let it run out. The check before the run says each of them now, with a
  change that makes the tunnel a towing tank. For that a velocity inlet has a **water level** (`boundary.water_level`): water below it, air above,
  and the run starts with the stream in it.
- **Wave damping lets a stream pass.** The zone at an open side brought the water to rest, also where a stream ran through it, and the water piled up
  in front: in a tank with a current of 2 m/s there was 18 % more of it after 20 s. The zone keeps the stream's speed now, and the amount of water
  stays the same.
- **A free-surface run says what its solver finds wrong on the mesh.** A water level above or below a whole open side, sides that waves come back from
  and damping zones of too few cells were found when a run was set up and told to nobody. They are notes of the run now.
- **Thick liquids with a free surface flow at the right speed.** At the time steps a run chooses itself most of the friction in a liquid like
  honey came too late: the front of a block 100 mm long that is let go had moved 25 mm after 0.15 s, where 55 mm is right. It moves 55 mm now,
  and the pressure on the floor is right too. Waves on such a liquid kept a frequency up to 23 % too low on fine meshes, now 1 % off. Water
  and air are solved as before.
- **Bubbles, drops and particles in a thick liquid move at the right speed.** In glycerol a cloud of bubbles rose a third too short a way in its
  first second. It is within 2 % now, and so is oil that rises and sand that sinks in it.
- **What lies still stays still in runs with bubbles, drops or particles.** Settled sand kept moving at 0.12 to 0.14 m/s (3 mm/s now), oil at
  rest on water moved faster and faster, and gas that gathered under a ceiling stopped the run with "the Eulerian solution diverged". In a
  deep column the speed of the water went up and down by up to 20 mm/s from cell to cell. It is smooth now.
- **Slow and thick flow beside a symmetry plane or a slip wall is right.** The friction of a flow towards such a plane was given to the flow
  along it too, so the speed across the stream was 17 times further off than now at a Reynolds number of 20, and 38 times at 1. Fast flow
  hardly changes.
- **Dust, sand and bubbles in a mixture move at the right speed.** The fluid's speed jumped where the amount of particles did. In a straight tube at
  1 m/s it came out at 0.1 to 1.9 m/s with 0.1 % sand in air, the run was lost with 20 %, and sand in water gave 2 to 15 % off. It is within 0.3 %
  now. With short time steps bubbles in water went up to 128 m/s where 0.13 m/s is right, sand that falls in air up to 148 m/s, and up to 60 % of
  the sand was gone. All of it stays now, and steps of 1 and of 20 ms give nearly the same answer. A cloud of fine dust 22 times as heavy as air
  began to fall at 57 to 842 m/s. It is within 5 % of theory now.
- **What bubbles displace leaves a closed tank at the water's surface.** All of it left through a single cell in a corner of the floor, at 0.19 m/s
  in a tank that is aerated. That corner is at rest now.
- **Dust that turbulence holds up is spread as it should be.** With 0.1 % dust in the air of a room there was three times too much at the top and
  half of what is right at the floor. Both are within 8 % of the exact solution now.
- **A closed outlet is a wall.** An outlet that prevents backflow let nothing in, but the pressure outside went on pushing the fluid behind it away.
  Hot air that should stand still under the closed top of a chimney moved at 25 m/s, and air in a channel with 2.4 Pa outside a closed opening was
  lost. So was a gas in time, once the pressure outside was about 0.3 bar above that inside. The closed faces have the pressure of the fluid behind
  them now, and open when it is stronger than the one outside: a tube that is filled with air opens after 67.5 ms, in theory 67.2 ms. A run whose
  only outlet closed, because the flow began the wrong way, is no longer lost either.
- **What comes in is as warm as its inlet says.** The density-based solver let gas in through an inlet or a total-pressure inlet at the temperature
  of the physics: 300 K at Mach 2.02 where the case says 400 K, which is Mach 1.75. And the temperature given with a total pressure was not used by
  the other solvers.
- **The wall layers of an automated mesh fit water and other liquids of the library.** Unless the case had its own copy of the liquid, the layers
  were made for air, about ten times too thick in water. A structure that bends or stands on springs stopped the run in such a liquid. Both use the
  liquid's own values now.
- **What a run leaves out is said before it starts.** About 50 settings did nothing in one solver or another, and nothing said so: a wind profile,
  the heat of a wall or the drag of a zone in a solver that has none of them, the turbulence of an inlet in a large eddy simulation, a free body
  where the solver holds it still. Others stopped the run after the check had said "ready to run". The check names each now, with a change that
  takes it away or moves the case to a solver that has it. A test tries 160 settings in 15 kinds of runs: each has to change the answer or be named.
- **The check says which of a material's laws of the temperature a run uses.** Bubbles in water kept a viscosity that follows the temperature
  constant without a word, and the advice on properties kept constant offered just that law. For an ideal gas, which takes only the law of the
  viscosity, the check pointed to a solver that leaves the others out as well.
- **Suggested changes no longer undo each other.** Seven pairs of them went in circles: for an ideal gas with cavitation one took the heat away and
  the next put it back, since such a gas needs it. And for a dye or a fire beside bubbles the change on offer took the bubbles away.
- **A block mesh says that the part is not in it.** It is an empty box, so a car in it had a drag of zero, and the advice only said that the mesh is
  coarse.
- **A surface that the mesh does not have is named before the run.** Structures, periodic sides, couplings between meshes, thin walls and sources of
  particles on such a surface stopped the run after "ready to run", a boat fell through the water, and a sound source was silent.
- **Named surfaces of an imported mesh can carry bodies, structures, thin walls, periodic sides, couplings, sound sources and pasted boundaries.**
  They were refused, or missing from the lists in Studio, though the solvers find them.
- **One fluid that starts from calm water starts at rest.** The run stopped, since calm water needs a free surface. The check says so now, with a
  change to the start.
- **A flame or a cloud that crosses a cell within one time step no longer pushes the gas there.** The pressure of a flame moves by up to 0.3 %.
- **A lattice run that ends at a limit of yours names it.** Where the limit was met between two samples it said "step limit" instead.
- **An even flow through an empty channel no longer stops with "the flow diverged".** Where there is nothing left to correct, the pressure solver
  divided nought by nought. It took an even flow on even cells to get there: 2 of 102 channels, one in its fourth time step.
- **A long run on the graphics card lets the desktop through.** What the card is to do went there in pieces that grew with the mesh: a whole solve
  for the pressure, and 200 steps of the lattice solver, which is seconds of work on a grid of 50 million cells. The same card draws the desktop,
  and Windows starts its driver anew after two seconds without an answer. A piece is about 25 ms of work on a fast card now, and the answers are
  the same to the last digit.
- **`fluidcraft-mcp` ends without a crash while a run is on the graphics card.** Under WSL it went down as its client left, since the graphics driver
  was gone before the run had given the card its memory back. It waits for the run's last step now, and so does Studio when its window is closed.
  The answers were right, but the run's folder did not say how the run had ended.
- **Two programs that save the same file at the same moment no longer get in each other's way.** That can be two windows, or an agent beside
  Studio. A file is written beside its place and then moved there, and both wrote into the same one: the second got "No such file or directory",
  and for a moment half a file could stand there. It went for cases, tables, restart files, jobs and your own material library. And of two
  materials saved to the library at once, one could be lost. The second program waits for the first one there now. Windows moves no file to a
  place that another program has open: a save goes on trying for about two seconds there, not half a second.

## [0.13.0] – 2026-12-25

### Available in this alpha

- Switch between **Model**, **Inspect** and **Focus** in Studio. The camera keeps its framing
  when you resize a view or change projection. Opening a property for editing brings its panel back.
- Inspect mesh quality before a run. In the mesh scene, choose **Colour by → Volume change →
  Histogram and worst volume pair**, then **Inspect pair in 3D**. Check the actual spacing
  from the last prism layer to the next cell in the mesh report.
- The finite-volume solver reduces CPU work in matrix sweeps, gradients and face fluxes.
  Gmsh imports can reorder cells for better memory locality, so cell IDs may change.
- The Windows installer and portable ZIP contain the same tools. Studio can check for
  updates. See the model-specific GPU additions and restrictions below.

### Experimental and opt-in

- **Adaptive mesh quality** is off by default for trimmed automated meshes. To try it,
  keep a copy of your case, turn it on and regenerate. Compare cell count, wall coverage,
  convergence and the quantity you care about on both meshes. A smaller volume jump alone
  does not show that a force or a pressure drop is more accurate.
- Core point balancing and subdivision require explicit Rust calls. Studio does not apply
  them during a normal run. See the [geometry and time-step checks](docs/mesh-topology-transient.md).
- Solver-guided changes to individual prism transitions and automatic damping of an
  oscillating pressure correction remain research experiments outside this release.

### Added
- **Windows installer.** Releases now carry `fluidcraft-<version>-windows-x64-setup.exe` next to the zip: it installs FluidCraft for your user only (no administrator rights) with Start-menu entries and an uninstaller, and is signed like the programs. The zip stays as the portable version.
- **Studio tells you when a newer version is out.** At start it asks GitHub for the latest release (a plain request for a public page, with no data about you or your cases) and shows a note with Download, Later and Skip this version. Settings > Appearance > Updates switches it off and has Check now; Ctrl+K has Check for updates. The request uses the system `curl`, so no HTTP library was added.
- **The pressure-based solver can let a gas compress (all-Mach solver, step 1).** Set the physics' **Density** to *Ideal gas*
  and the finite-volume solver runs air from Mach 0 to about 0.8: the density follows the absolute pressure and the
  temperature, the energy equation carries the pressure work and the heat of friction, and the pressure equation takes the
  density's response to the pressure (SIMPLEC, with a pseudo-time term for steady runs; no pressure pin in time). Laminar flow
  and k-ω SST, steady and transient; velocity inlets with a temperature, pressure outlets, walls with a temperature or a heat
  flux. It has no shock capturing: the advisor warns from Mach 0.7 and offers the density-based solver, and offers the ideal gas
  to a constant-density run at Mach 0.3 to 0.7. What needs a density of its own (gravity, radiation, scalars, mixtures, fires,
  multiphase, non-Newtonian fluids, solids, zones, periodic pairs and interfaces, the turbulence models other than laminar and
  k-ω SST) and the boundaries it does not take (flow-rate, total-pressure and free-stream inlets) are refused with the reason and
  a one-click way out. Scenes get Density, Absolute pressure, Mach number, Total temperature, Total pressure and Viscosity. It
  runs on the GPU too: one ideal gas with a constant, Sutherland or power-law viscosity, steady or transient (Euler and BDF2),
  laminar or with k-ω SST with any wall treatment (the temperature's law of the wall of Kader is on the device), the temperature given as a value or a zero gradient (the pressure equation of a gas is not
  symmetric, so the device solves it by BiCGStab, and so the temperature's equation, where Jacobi sweeps take over when BiCGStab loses
  the thread on the nearly triangular matrix of a long duct); anything else goes to the CPU with the reason, and a run can move between the
  two at any step. On an RTX 4070 Ti it is 7 to 28 times faster than the CPU's 32 threads in 64-bit numbers (steady heated ducts of 16 000 to 131 000 cells, laminar and with k-ω SST) and 13 to 29 times in time (BDF2 steps). On a software Vulkan device the fields agree with the CPU to 10⁻¹¹ in 64-bit numbers and 3·10⁻⁴ in 32-bit
  numbers (use 64-bit numbers for sound waves: 3·10⁻³; the wall law on a mesh stretched a thousand to one: 10⁻³); see `fv/tests/gpu_gas_pb.rs`. Checked in `fv/tests/compressible_pb.rs`, `compressible_pb_sst.rs` and
  `compressible_case.rs` against Rayleigh flow, the closed tube's period and the Stokes–Kirchhoff absorption, Couette heating,
  an isentropic nozzle, a laminar plate at Mach 0.05 to 0.8, k-ω SST turbulent plates at Mach 0.2, 0.5 and 0.8 (1.0 % from
  the Turbulence Modeling Resource at Mach 0.2, 2.7 to 3.1 % below van Driest II), and the incompressible solver at low Mach
  number (the DFG cylinder to 10⁻⁶, its vortex street to 4·10⁻⁵ at Mach 0.004; at Mach 0.06 and 0.2 the forces rise as the
  square of the Mach number); six validation cases `fv-gas-*` hold the references and the numbers; see
  [docs/models/compressible-pressure-based.md](docs/models/compressible-pressure-based.md).
- **Free-surface (VOF) runs go to the GPU from Studio, scripts and MCP** when the body stays fixed. The same Run on row
  (Auto, GPU, CPU) now covers the free-surface solver: its steps run on the device that `kcs --gpu` used (7–10 times faster
  on the 4070 Ti), with laminar flow and k-ω SST, and the host's fields are read back at the end of each step. A case with a
  body that moves the mesh (the lifeboat drop), an overset or sliding mesh, wave inlets or forcing zones, heat, surface
  tension, several fluids, cavitation, physics zones, rotation or periodic faces runs on the CPU, and the run's device names
  why. On lavapipe a fixed sea with a current agrees with the CPU to 2e-8 after eight steps
  (`fv/tests/gpu_vof_run.rs`).
- **The realizable k-ε model runs on the GPU.** The model of the pressure-based finite-volume solver (Shih et al. 1995 with the two-layer wall treatment: Wolfstein's near-wall lengths blended with Jongen's λ,
  the realizable C_μ from the invariants of the strain and rotation, the production of the wall law in the cells next to walls) is on the device, steady and transient (Euler and BDF2, a changed time step, the
  round trip between the host and the device), with the three wall treatments of the CPU (low y+, all y+, wall functions). `GpuKe` (`fv/src/gpu/ke.rs`, `ke.wgsl`) is a sibling of `GpuTurbulence` and `GpuSa`
  and shares their wall-state, gradient and freezing kernels; unlike k-ω SST the ε equation is made from the k just solved (the blend, ε of the near-wall layer and the held wall cells follow from it), so the update
  has two solves in turn, each with the assembly of what follows in its submissions. The shaders write their own 64-bit `acos` and `cos` (for C_μ) and `expm1`. Studio and the MCP server get it through *Run on*
  automatically (a case with realizable k-ε and at least 50 000 cells now picks the GPU; the output names what keeps a case on the CPU). Still on the CPU, named in the output: the standard, RNG and
  elliptic-blending k-ε models, Wilcox's k-ω, realizable k-ε with a non-Newtonian fluid, the curvature correction, QCR, rough walls, and the free-surface and two-fluid solvers.
  Measured on the software device (lavapipe, no card), against the CPU with both sides' linear solves taken to the same tight tolerance: the iteration histories and fields (U, p, flux, k, ε, the blend λ) of the flat plate
  of the NASA TMR (all three treatments, first cell at y+ 1, 5 and 30; the TMR free stream with k at its floor), a three-dimensional half channel, a quarter duct with corner cells and a moving floor, the
  backward-facing step, transient steps (Euler, BDF2, a changed time step) and the round trips between the host and the device agree in 64-bit numbers to 2e-9 in the residuals and 1e-9 in k, ε and
  λ at the worst (8e-9 in λ in the TMR free stream; mostly 1e-11 and better); ν_t = C_μ k²/ε, the ratio of two fields that differ by many decades, to 1.2e-8 (the CPU's own ν_t moves by 3e-5
  when its ε solve is taken from 1e-18 to 1e-15, so ν_t is held to a looser bound than k and ε); the steady states of the plate to 2e-5. In 32-bit numbers U agrees to 2e-4, p to 2e-3, k, ε and λ to 3e-3 and ν_t
  to 1.1e-3 with the k and ε solves taken to 1e-12 (at a normalised residual of 1e-7 the 32-bit ε solve stops after two iterations with 26 % error in the cells of small ε). Through the commands
  (`api/tests/fv_gpu_run.rs`, a ball in a block of cells, 40 steady iterations and 8 transient steps) the probes of the device and the CPU agree to 3e-6 of the largest probe in the steady run and 2e-8 in the transient one.
  The CPU's ε solve of this model (`solve_blended`) now takes the controls `with_transport_controls` sets, like its other equations (the same values by default).
- **Spalart–Allmaras runs on the GPU.** The model of the pressure-based finite-volume solver (SA-noft2: one equation for ν̃, production and destruction with f_w, the c_b2 diffusion term, ν_t = ν̃ f_v1)
  is on the device, steady and transient (Euler and BDF2, a changed time step, the round trip between the host and the device), with the three wall treatments of the CPU (low y+, all y+, wall functions)
  and the model's own law of the wall (Φ in closed form from logarithms and arctangents, which the shaders write from the 64-bit operations they have), the cells next to walls held at ν̃ = κ u_τ d, the model's harmonic
  face value of ν + ν_t in the momentum equations and the wall treatment's viscosity on wall faces. `GpuSa` (`fv/src/gpu/sa.rs`, `sa.wgsl`) is a sibling of `GpuTurbulence` and shares its wall-state, gradient
  and freezing kernels; Studio and the MCP server get it through *Run on* automatically (a case with Spalart–Allmaras and at least 50 000 cells now picks the GPU; the output names what keeps a case on the CPU).
  Still on the CPU, named in the output: SA-DES, -DDES and -IDDES, Spalart–Allmaras with a non-Newtonian fluid, the curvature correction, QCR, rough walls, and the free-surface and two-fluid solvers.
  Measured on the software device (lavapipe, no card), against the CPU with both sides' linear solves taken to the same tight tolerance: the iteration histories and fields (U, p, flux, ν̃, ν_t) of the flat
  plate of the NASA TMR (all three treatments, first cell at y+ 1, 5 and 30), a three-dimensional half channel, a quarter duct with corner cells (two wall faces) and a moving floor, the backward-facing step,
  transient steps (Euler, BDF2, a changed time step) and the round trips between the host and the device agree in 64-bit numbers to 2.6e-9 in the residuals and 8.1e-10 in every field at the worst
  (mostly 1e-11 and better); the steady states of the plate to 2e-7 in ν̃. In 32-bit numbers U agrees to 9e-4, p to 2.2e-3 (transient steps at Courant numbers of 25) and ν̃ and ν_t to 5e-4 on the plate; on the first five
  iterations of the step, a violent start, ν̃ and ν_t are 3.9e-3 and 6.3e-3 off (the test allows 1e-2 there, ν_t = ν̃ f_v1 passing on the error of ν̃ up to threefold). Through the commands (`api/tests/fv_gpu_run.rs`,
  a ball in a block of cells, 40 steady iterations and 8 transient steps) the probes of the device and the CPU agree to 3e-6 of the largest probe (4e-5 for the pressure probe alone). Also: the shaders' 64-bit `log` is now exact for arguments beyond 1e±30 (it was off where f_w's argument falls below 1e-30, which gave 1e-7 errors in the first iteration of a case).
- **Turbulent compressible flow: k-ω SST in the density-based solver, wall-resolved.** The density-based solver (shocks captured) ran inviscid and laminar flow; under **Flow** in the
  solver's panel (and `physics.set` with `turbulence: k_omega_sst`) it now also runs Menter's k-ω SST (2003): the eddy viscosity adds to the viscosity in the stress, and c_p μ_t/Pr_t (Pr_t = 0.9)
  to the heat conduction; ρk and ρω are carried with the flow's mass flux (first order, so never negative) and stepped with the flow's Runge–Kutta stages, the destruction terms implicit. Walls
  are resolved to the bottom (k = 0, Menter's ω in the wall cells): **no wall functions**, so the first cell must be at y⁺ of about 1 (at most 2), which the automated mesh now sizes its prism layers
  for whatever the wall treatment says; the advisor (`bp.mesh.wall_y_plus`, `bp.mesh.planned_y_plus`) and a new last line of the run check against y⁺ 2 for this solver, `bp.physics.laminar_at_high_re`
  offers k-ω SST as its fix, and `bp.physics.constant_viscosity_compressible` covers it too. The inlet and free-stream turbulence is the intensity and viscosity ratio of the pressure-based solver
  (1 % and 10 by default). Scenes get **Turbulent kinetic energy**, **Specific dissipation rate**, **Turbulent viscosity**, **Turbulent viscosity ratio**, **Wall distance** and **Wall y+** (cells and wall faces);
  a restart file carries ρk, ρω and the eddy viscosity the next time step is sized with, so a restart goes on bit for bit. The case check `physics.density_based_turbulence` now lets k-ω SST through (its fix
  gives k-ω SST, the other models are still refused); switching a case to the density-based solver still makes the flow inviscid, and k-ω SST is picked afterwards. New page
  [docs/models/compressible-sst.md](docs/models/compressible-sst.md); the user guide's supersonic chapter and the texts of the Studio, the command layer and the report say it.
  Checks (four new cases in `VALIDATION.md`): the exact decay of k and ω in time (a closed box: within 0.12 % of ω = ω₀/(1 + β₂ω₀t), k = k₀(1 + β₂ω₀t)^(−β*/β₂) at Courant 0.8, half of
  that at 0.4) and along a stream (first order in the cell size: worst 6.3 % at 20 cells, 4.0 % at 40, also through the case), a Mach 2 plate through the case solver (friction 3.8 times the laminar
  one, y⁺ on the plate, restart bit for bit), and the **supersonic flat plates of the NASA Turbulence Modeling Resource (2DZPH)** at Mach 2 and 5 against van Driest II and the Resource's CFL3D
  (SST-Vm): with the first cell at y⁺ about 1 the skin friction is 4.7 to 5.2 % below CFL3D's on all three plates (the same at Mach 2 and 5 and for wall temperatures of 1.7 to 5.5 times the
  free stream's, u⁺ 3 to 4 % high), 1.8 % below with the first cell a quarter as high (y⁺ 0.25, u⁺ 1.1 to 1.3 % high); the pressure-based solver's SST, which has the same wall cells, shows
  the same dependence on the first cell (4.3 % low at y⁺ 1, 2.2 % at 0.25). Status partial.
  It has no transition model, no ⅔ρk terms and no compressibility correction (as the "m" variants of the Turbulence Modeling Resource).
- **The density-based solver runs on the GPU: inviscid, laminar and k-ω SST flow, steady and in time.** The explicit solver for compressible flow (HLLC, HLLE, Rusanov and
  AUSM+-up with their shock switch, the three limiters, hexahedral, tetrahedral and polyhedral meshes, slip, no-slip, held-temperature, heat-flux and sliding walls, free-stream,
  outflow, pressure-outlet and stagnation-inlet boundaries, ρk and ρω, the global time step) is on the device (`GpuGas`, `fv/src/gpu/gas.rs` and `gas.wgsl`): an iteration or a time
  step is one submission and one read-back of a few numbers, the state stays on the card, and the forces and wall reports come from the pressure, shear and heat flux of the wall
  faces, the only numbers read back each step. **Run on** (Auto, GPU, CPU) is now a row of the density-based solver in Studio, the command layer and the MCP server: Auto takes
  the GPU from 50 000 cells. The numbers are 64-bit (a card without 64-bit shader floats, or a software adapter, keeps the CPU unless you pick GPU); a case the device cannot take
  (a viscosity law other than constant, Sutherland's or a power law, or an array too big for one buffer of the card) runs on the CPU and the output says why. Scenes, probes, volume
  reports and restart files read the whole state; a restart file written on the GPU goes on on either device, and a run that loses the device goes on on the CPU from the state it
  had. Measured on the software device (lavapipe) against the CPU in 64-bit numbers: the fields agree to at most 3.6e-14 after 20 to 120 iterations (a ramp, the four flux schemes,
  a duct, Couette flow, the laminar plate with three wall heat conditions and three viscosity laws, tetrahedral and polyhedral meshes, Sod's tube in time; 1.4e-11 with k-ω SST,
  0 for the decay of k and ω), the wall loads to 2.7e-14, the case solver's fields and the forces of 40 steps to 2.2e-14, and a ball in a tunnel through the commands (inviscid,
  laminar, k-ω SST) to within 1e-8. On an RTX 4070 Ti (Direct3D 12 through WSL2) against the best of 4, 8, 16 and 32 threads of an i9-13900F the Mach 2 plate takes 3 to 9 times
  less per iteration on 20 000 to 320 000 cells (k-ω SST: 5.8 ms on 80 000 cells against 41, 15.5 ms on 320 000 against 145, 15.9 ms on a 3D grid of 262 144 cells against 136;
  4 to 7 times for laminar and inviscid flow; taking the forces every step adds 4 to 9 % at 320 000 cells and 10 to 30 % at 80 000), and the plate of the NASA Turbulence Modeling Resource at Mach 2
  (20 000 iterations) runs in 51 s against 138 s, its skin friction equal to 2e-13. One array of the mesh must fit into one buffer that the driver lets a shader bind: 128 MiB
  through WSL2's Direct3D 12 layer, about 0.6 million cells in 2D and 0.8 million in 3D in 64-bit numbers (the 1600 × 800 plate stays on the CPU, named). Test files
  `fv/tests/gpu_gas.rs` and `api/tests/fv_gpu_run.rs`, benchmark `gpu_gas_bench`; the tables are in `VALIDATION.md` (Compressible flow on the GPU).
- **The Eulerian two-fluid model on the GPU path is measured on a real graphics card.** On an NVIDIA GeForce RTX 4070 Ti (12 GB) through Direct3D 12 and Mesa's Dozen Vulkan layer in WSL2,
  a step of the bubble column of `gpu_eulerian_bench` at 524 288 cells takes 0.73 to 1.02 s in 64-bit numbers, 0.54 to 0.83 s with the mixed pressure solve and 0.22 to 0.28 s in 32-bit
  numbers (laminar, k-ω SST, ten size classes that break up and coalesce, heat, gas that expands), and 1.7 to 2.4 s (64-bit) at 1.47 million cells: **9 to 13 times faster than the CPU's 32
  threads in 64-bit numbers, 11 to 16 times with the mixed solve and 28 to 42 times in 32-bit numbers** (against the CPU's second step: the first one, which carries the set-up of the solvers and the starting projection,
  costs 35 to 78 percent more). 32-bit numbers are 2.9 to 3.5 times faster than 64-bit ones, the mixed solve 1.2 to 1.35 times; the pressure solve is 75 to 95 percent of a step; the fields agree
  with the CPU's after 2 steps to 4.2e-11 in the volume fraction and 2.7e-10 in the continuous velocity at the worst in 64-bit and mixed numbers, 1.2e-5 and 1.2e-4 in 32-bit ones; the
  card showed at most 4.7 GB of its 12 at 0.5 million cells and 8.6 GB at 1.47 million (3.4 GB of it the desktop's). The tables are in `docs/models/eulerian-multiphase.md` ("Speed on a
  card"), `VALIDATION.md` and the documentation of the `gpu` module; other cards and a native Windows driver are not measured.
  The nine test files `gpu_eulerian*.rs` were run on the card as well: 118 tests in seven files passed, and three 32-bit assertions of `gpu_eulerian_pop.rs` and `gpu_eulerian_popsrc.rs` failed because they
  had taken the software device's rounding for granted (the same pressure iterations with and without the population, 37 against 36 on the card; the host's 32-bit arithmetic within a factor of three of the device, 3.08 in one cell). The tests now
  count the dispatches step by step in the steps whose solves were the same in both cases and allow a factor of ten; they pass on the software device and on the card (run again on 2026-12-19: 18 and 25 tests, none skipped).
- **A detached-eddy simulation in the channel benchmark, and the DES in a pressure-driven periodic channel tested on the device.**
  `gpu_les_bench --des sst-des|sst-ddes|sst-iddes` (and the Spalart–Allmaras ones, on the CPU with `--cpu-run`) runs the Re_τ = 395 channel with a DES in
  place of the LES (the hybrid convection a DES selects, an initial turbulence of 5 % and a viscosity ratio of 10 for the RANS model), and the benchmark
  now compares the device's eddy viscosity with the CPU's for a DES too. A new test in `fv/tests/gpu_des.rs` steps SST-DES, DDES and IDDES in a small
  channel of that case (periodic in x and z, driven by a pressure drop, the first cell at y⁺ = 0.8) on the device and on the CPU: in 64-bit numbers
  velocity 4e-13, pressure 3e-12, k 3e-10 and the blending 3e-13 after four steps. In 32-bit numbers it agrees to 1e-4 and better with the first cell at
  y⁺ = 3 or coarser, but **with a wall-resolved first cell the SST model's k is 2.5 % of its largest value off the CPU's after the first step and
  16 % after four** (the flow is within 1e-5 either way); the cause is not found, and a wall-resolved DES should run in 64-bit numbers. The `--profile` of
  a DES run on the device also prints, layer by layer, where the model is in its LES mode in the state at the end (the share of the volume in the LES region,
  the hybrid scheme's upwind weight, the shielding function, the eddy viscosity over the molecular one), and `--intensity` and `--ratio` set the turbulence the
  RANS model starts from. See [LES and DES](docs/models/les-des.md).
- **A free-surface benchmark with numbers for the scale-resolving models: the dam break of Martin & Moyce with DES, DDES, IDDES, LES, SAS and interface damping on.**
  New validation case `vof-dam-break-scale-resolving` and test `fv/tests/vof_dam_break_scale.rs`: the column of `vof-dam-break` (16 cells per width) run with SST-DES,
  SST-DDES, SST-IDDES, LES (WALE, Smagorinsky), SST-SAS and SST-IDDES with the damping (B = 10 and 10000), the surge front and the residual column height compared with the
  record as the laminar test does. The front is within 4.4 to 4.9 % of the record with a model on (4.1 % without), the column height within 0.022 to 0.035 of the
  initial height, the largest eddy viscosity in the water 27 to 67 times the water's, the water volume kept to 1e-14. The front hardly depends on the model, so the case is
  *partial*: a check that a model does no harm to a measured free-surface flow, not of its turbulence (the benchmarks where the turbulence decides have no open table). The
  wave-10 table in `VALIDATION.md` moves the free-surface models from not met to met, partial. See [free-surface scale-resolving models](docs/models/free-surface-des.md).
- **The wall-resolved channel with the detached-eddy models, against the DNS: new validation case `fv-des-channel-retau395`.** The Re_τ = 395 channel of the LES case (48 × 64 × 48 cells, a constant pressure gradient,
  64-bit numbers on the 4070 Ti, 50 time units, the statistics of the last 25, one realisation each) run with SST-DDES, SST-IDDES and the original SST-DES, with a quick CPU test of the three on a small channel
  (`fv/tests/des_channel_retau395.rs`: the momentum balance within 1 %, the weights in 0 to 1, the layer next to the wall in RANS mode). Each model does what its design says, and none gives the DNS.
  **SST-DDES stays a RANS model** (bulk velocity 17.86 against the DNS's 17.54, +1.8 %, mean velocity within 4.1 %, no resolved fluctuations: its shielding function keeps the model's own viscosity), so the run checks the RANS branch and not the LES branch (started with a viscosity ratio of 0.1 and a larger disturbance it ends in the same solution, +1.7 %).
  **SST-IDDES goes into LES mode with a log-layer mismatch** (bulk velocity +10.1 % and still falling at t = 50, mean velocity up to +16.2 % at y⁺ 100, resolved −u′v′ within 3.3 % of the DNS's from y⁺ 100;
  the end-of-run table shows a RANS layer to y⁺ 23, the hand-over to LES between y⁺ 25 and 60, and the resolved, modelled and viscous stresses adding up to the stress the momentum balance asks within 3.5 %).
  **The original SST-DES turns to LES from y⁺ 35 and grows its eddies only after t = 30** (modelled-stress depletion until then: bulk velocity +25.5 % and still falling at t = 50, mean velocity up to +51.6 %, and a flow that overshoots instead of settling).
  Run again with the bounded central part of before the change, the SST-DES keeps no resolved fluctuation at all (bulk velocity +59.8 %) and the SST-IDDES is 1.6 points further off in bulk velocity (+11.7 %); the README of the case has both comparisons. The case is *partial*; the wave-10 table in `VALIDATION.md` has its row, and `docs/models/les-des.md` its reading. Not done: a start from a developed turbulent field, a second grid, a CPU run (about 23 hours), and the separated flow of `fv-ddes-backstep`.
- **`gpu_twophase_bench --des sst-des|sst-ddes|sst-iddes`: the free-surface step with a detached-eddy simulation, timed on the card.** The bench (the dam-break tank in 2D or 3D, the KCS
  pattern) took the plain SST model only; with `--des` the tank runs with the DES variant and its hybrid convection scheme on the CPU and on the device, so that the speed of the
  free-surface scale-resolving step is measured next to the agreement (on the software device the difference from the CPU is that of plain SST in the same box: 5e-6 with the
  production controls, 1e-8 with `--tight`). Measured on a 4070 Ti (WSL2, Mesa's Dozen layer; the cube tank, 5 steps): SST-IDDES takes 1 950 ms on the CPU's 32 threads and 98 ms on the card at
  97 336 cells (20 times; mixed precision 87 ms, 32-bit 92 ms) and 3 945 ms against 428 ms at 1 000 000 cells (9.2 times; 358 and 308 ms), the same as plain SST: a DES adds nothing to the
  step that shows, and the pressure solve is 80 to 90 % of it. `gpu_les_bench --des sst-ddes` on the 48 × 64 × 48 channel: 322 ms a step on the card (the CPU's mean of two steps 5.3 s).
- **`gpu_leak_probe`, a probe of which GPU operation makes the host memory grow.** On the WSL path (Mesa's dzn driver) the channel run grows by about 1.2 MB of resident memory
  per step; the example repeats one operation at a time and prints the growth per repetition (the growth is linear in the number of dispatches, about 48 bytes for each dispatch with its set-pipeline and set-bind-group, however they are split into passes,
  command buffers and submissions, and nothing for the first one of a command buffer; read-backs, buffer writes, map and unmap and object creation do not grow). `cargo run --release -p fluidcraft-fv --features gpu --example gpu_leak_probe -- --list`.

### Changed
- **Each finite-volume iteration costs less, with results unchanged to the last bit.** The mesh now keeps what the
  least-squares gradients, the diffusion terms and the matrix-vector product used to recompute every time (the factored
  gradient matrices, the face weights and geometry, each cell's neighbours), a 2D run no longer assembles the unused third
  momentum equation, and the hottest 3-vector sums are written out. The lid-driven cavity 64 x 64 at Re 1000 on one thread
  went from 28 s to about 15 s with the same 2427 iterations.
- **An imported Gmsh mesh is renumbered when its cell order scatters neighbours.** The cells are put in reverse
  Cuthill–McKee order (neighbours get close numbers, so the solver's reads stay in the cache) when that at least halves the
  mean distance between neighbours' numbers; FluidCraft's own meshes already come in a local order and are left alone. The
  DFG cylinder's Gmsh mesh went from a mean distance of 1 547 cells to 94 and ran about 13 % faster on one thread in the
  cloud. Results on such a mesh change in the last digits, as with any other cell order.
- **The pressure solver's AMG smoother reads its matrix rows in the order it sweeps them.** Each level keeps a copy of
  its rows sorted by Gauss–Seidel colour, so a sweep walks the memory front to back instead of jumping between cells; the
  results are identical to the last bit. On the 256² cavity the smoother's cache misses fell by about a third.
- **Each finite-volume iteration does less work, results unchanged to the last bit.** The three velocity gradients are
  made in one pass over the faces, the face fluxes of the pressure step and the k-ω SST model's cell loops run on the
  solver's thread team, and the dense factorisation of the multigrid's coarsest level is done row by row in blocks of four
  rows (the same sums in the same order, twice as fast: 4.9 instead of 9.8 ms for 500 rows).
- **The finite-volume solver's CPU threads wait less.** The hot loops (matrix products, the conjugate-gradient and BiCGStab
  vector work, the multigrid cycle and its set-up, gradients, matrix assembly) now run on a fixed team of threads per run that
  stays awake between loops, instead of handing every loop to the general thread pool. Each thread takes the same block of
  cells every time, and sums are added in the same order as before, so results are unchanged to the last bit on any number of
  threads. On an i9-13900F (WSL), a lid-driven cavity per iteration on 8 threads: 128 × 128 31.0 → 8.7 ms, 256 × 256
  71.9 → 30.1 ms, 512 × 512 232 → 154 ms; more threads are no longer slower than fewer, and the best time against one thread went
  from 1.2/1.5/1.9 to 1.6/2.1/2.4 times. So a run whose CPU threads are automatic now takes one thread below 8 192 cells, 4 at
  8 192 and 8 from 16 384 (one more for each doubling past 4 million cells), at most all of them.
- **The finite-volume solver is faster on small and mid-sized meshes.** Automatic pressure solving takes algebraic multigrid
  from 4 000 cells (it took it from 200 000): per iteration it costs 0.7 of DIC at 4 000 cells and a quarter at 65 000.
  A run whose CPU threads are automatic takes one thread below 65 536 cells and one more for each
  doubling (2 at 65 536 cells, 4 at 262 144, 6 at a million), at most all of them: on a small mesh, waking 32 threads for every
  loop made a 4 096-cell cavity 30 times slower than one thread, and on 262 144 cells 4 threads beat 8 by a quarter.
- **A diverged run stops at once.** The linear solvers stop on a residual that is no longer a number instead of running all
  their iterations, and so does a time step's loop of outer iterations.
- **Folded cells no longer blow up the first time step.** A face whose neighbouring cell centre lies behind it (a folded or
  overlapping cell) gave a negative diffusion coefficient; the diffusion terms now keep it positive. Such a mesh is still wrong:
  the mesh check reports it, and making it again is the cure.
- **k-ω SST takes the cell mean of its ω sources next to walls: the skin friction on a resolved wall was 4 to 5 % low and is now within about 1 % of the references.**
  The production and the destruction of ω were taken at the cell centre, but in the viscous sublayer ω = 6ν/(β₁y²), and the mean of the destruction over the second cell of
  a mesh that grows by 12 % per cell is about 1.5 times its centre value, so the solution made up for it with an ω 20 to 30 % too high in the buffer layer and a ν_t too low.
  Both sources now carry the mean of ω² over the cell's extent in the wall distance, divided by its value at the centre (exact for ω ∝ 1/y² and for ω ∝ 1/y, so the log layer's balance is kept; 1 in wall cells and
  in cells whose centre is not strictly inside the range of the cell's faces, so that rounding in a tie of two wall distances cannot change the choice). The pressure-based
  solver and the density-based solver share it, on the CPU and on the GPU (`turb.wgsl`, `gas.wgsl`). C_f at x = 0.97 on NASA's TMR plate against TMR's 0.0027174: −0.37 % with the
  first cell at y⁺ 1 (was −4.3 %), −0.05 % at y⁺ 0.25 (−2.2 %), −0.04 % at y⁺ 0.05 (−0.8 %), −1.05 % at y⁺ 2 (−5.1 %); the density-based plates at Mach 2 and 5 are within 0.7 % of the
  Resource's CFL3D at every station (they were 4.7 to 5.2 % low at y⁺ 1); on the backward-facing step C_f is within 0.4 % of CFL3D ahead of the step (was 6 % low) and the
  reattachment is 0.04 to 0.09 H shorter, x_r/H 6.36 (coarse) and 6.40 (fine) against the experiment's 6.26 ± 0.10 and CFL3D's 6.54. The Stanton number of the heated plate rose with
  the friction and lies +3.4 to +9.5 % above Kays & Crawford's correlation with a resolved wall (it was −0.5 to +5.7 %), as far from Reynolds' analogy as before; the correlation
  rests on a 1/5-power friction law that is 3 to 5 % below TMR's C_f. The heated channel's friction with a resolved wall is Dean's within 1 % (it was 4.5 to 5.1 % low; with the wall
  function 4.2 and 8.5 % high, was 3.1 and 7.2 %), and the heated-water comparison with the direct numerical simulation of Modesti & Ceci moved from +7.9 % to +8.7 % (the band is 10 %). `fv-flat-plate-sst` and `ns-sst-flat-plate-2dzph` are validated now; the backward-facing step and the heated plate
  keep their status. **Runs with k-ω SST change** wherever cells touch a wall (hull, DES and SAS runs included; not measured there; on the 30-row plate with wall functions or all y⁺ C_f moved
  by 1.7 points); the fingerprints of the SST runs in the guard tests were taken again and the limits of the SST plate, backstep and heated-plate tests were set to the new measurements.
  The Wilcox k-ω, Reynolds-stress and EARSM models keep their sources at the cell centre (a follow-up). `cargo xtask check` was not run for this change. See [VALIDATION.md](VALIDATION.md).
- **The central part of the DES blend is plain central differencing too.** The hybrid scheme of detached-eddy simulation (Travin et al. 2000) blends central
  differencing with linear upwind by the upwind weight σ of the model, and its central part was the bounded central scheme that LES had until 0.12.0 (its changelog entry says the DES blend was left open): it
  goes to upwind at every local extremum of the velocity and so damps resolved eddies by the speed of the mean flow wherever σ is small. Plain central differencing
  replaces it on the CPU (`ops::convection_hybrid` and across rotational periodic pairs), in the free-surface solver and on the device (`k_conv_hybrid`, `k_conv_split`);
  SAS keeps the bounded scheme. Measured with the exact moving vortex of the new test `fv/tests/des_translating_vortex.rs` (SST-DDES in a periodic box that
  starts with a turbulence of viscosity ratio 10, so σ is 0.25 on average: 0 in the vortex cores, 1 at the saddles): carried along at ten times its own speed the
  vortex keeps 0.425 of the exact energy with the new blend and 0.075 with the old one (plain central differencing with the same model 0.852, the bounded scheme
  0.114); at rest 0.799 against 0.729 (central 0.851). What stays below plain central differencing is the blend's own upwind part. **Runs of a DES change.** The
  fingerprints of the three DES runs in `local_viscosity_unchanged` and the DES runs in `turbulence_zoo_case` and `vof_turbulence_unchanged` were taken again
  (the others kept theirs). The DES backstep (`fv-ddes-backstep`) that shows what it does in a shear layer is not run yet. See [LES and DES](docs/models/les-des.md).

### Fixed
- **A car or another blunt part on the default mesh no longer diverges.** Where the prism layers were crushed against the wall (at a
  wheel arch, a sharp edge, a step in the surface) a thin prism lay next to a cell hundreds of times larger, and the pressure
  between them was taken half from each. A simple car with the wind tunnel's own settings had a drag coefficient of 360 000 after the
  first iteration and of 10¹⁵⁰ when the run gave up; it now runs steadily.
  Faces between such cells take each side for the share of the way it covers, the pressure at the walls follows every pressure solve on
  meshes that have them, and the flow a run starts from no longer keeps the wall values from before it was made. On the CPU and the GPU.
  Results on meshes without crushed layers are the same to the last bit.
- **Turbulence is solved to the end on automated meshes.** The turbulence equations could stop being solved after some tens of iterations,
  in every cell and without a word: their residuals fell to about 10⁻¹⁴ and stayed there. One cell with next to no turbulence left was
  enough, because its row in the equations grew to 10¹⁶ times the others. For a simple car of 105 000 cells the drag coefficient with k-ω SST
  was 0.708 and is now 0.744, and the lift was under half of what it is now. Every turbulence model could be hit, and with standard k-ε,
  RNG k-ε and EARSM the run diverged. Runs that had the fault get other results now, and so can the Reynolds-stress model on any mesh, where
  the same rule kept shear stresses from changing sign. On the CPU and the GPU.
- **Air no longer disappears in skewed cells.** On automated meshes the pressure equation was solved with one correction for the skew of a
  cell and the flow corrected with another, so a strongly skewed cell lost or made air: round a simple car up to 95 % of what came into it.
  With heat it showed as air of 10 K beside a heated car, in a wind of 293 K. The flow now closes in every cell as far as the pressure
  equation is solved, and what the solve leaves no longer cools or heats the air. On the CPU and the GPU. Results on meshes without such
  cells are the same to the last bit.
- **The drag of a building, a vehicle or another part that stands on the ground is no longer far too high** where its thin wall layers end
  on the ground. Where they met it at a slant, as they do when the mesh lets the wall slope over the lowest cells, the wall law read the
  wind on the ground from outside those cells, at up to 1600 m/s in a wind of 8 m/s, and made turbulence to match. And the lowest cell of
  each layer, 2 mm from the part, took its turbulence from the ground 0.1 m under it, which is a hundred times too much. A block of
  8 × 12 × 6 m on rough ground had a drag coefficient below −1500, which means nothing. It has 0.67 now, with the thin layers and without
  them. A cell on two walls takes its turbulence from the nearest, with every model, on the CPU and the GPU. The same holds where the layers
  end on any other side of the wind tunnel, and where crushed layers end on a heated part: a car had surface temperatures from −460 000 to
  1 400 000 K. All other runs give what they gave.
- **A lifeboat that drops into calm water meets a sea at rest.** In calm water the whole sea region goes with the boat, and its floor went along
  and drew the water down ahead of the hull. The run gave no warning, and the loads were wrong through the whole dive: far too small in the impact
  and far too high after it. An 8 m boat of 14 t dropped from 4 m felt 8 kN after 0.1 s where 70 kN is right and 41 kN after 0.3 s where 150 to
  166 kN is right, then 876 kN at the worst where 270 kN is right. Where the whole sea goes with the boat, a floor without friction now stands for
  deep water and is open to the calm sea, as the sides are. Cases saved before come out right when they are run again. Runs with an overset mesh,
  the choice for waves, did not have this fault.
- **A turbulence equation without a solution stops the run.** The run went on without its turbulence and gave an answer, with no warning. A
  simple car with Spalart–Allmaras on the default mesh did so: a few crushed cells at its corners had a wall distance of zero, because the
  equation that gives the distance can come out below zero there. They now get the length of the way to the wall, and the car has a drag
  coefficient of 0.68, where k-ω SST gives 0.65. Without any wall the distance is no longer solved for, which took 7 s for 16 000 cells.
- **Standard and RNG k-ε start without runaway turbulence.** Their dissipation followed the turbulence one iteration late, so where a run
  starts the eddy viscosity could grow to 10⁹ times the viscosity of the air, with jets of 1178 m/s round a car in a wind of 30 m/s. The
  dissipation now goes with the turbulence it belongs to. Flows that had settled are the same (speeds within 2·10⁻⁵, both models come to
  rest where they kept moving in the last digits), and RNG k-ε on a flat plate settles in 328 iterations where it took 468.
- **Standard and RNG k-ε come to rest round a body.** Nothing held their eddy viscosity back where the strain is strong, and on the automated
  mesh single cells came to 5·10⁷ times the viscosity of the air. The drag coefficient of a wing went between 0.29 and 1.14 for 400
  iterations and never came to rest. The eddy viscosity now stays below k/(√3 S), as in the elliptic-blending k-ε: with more, a normal
  stress of the model could be negative (Durbin 1996). The wing settles at 0.254, as with k-ω SST. Both models make less turbulence where a
  stream runs into a body: the friction of a flat plate comes out 0.6 to 0.8 % lower. Flames change more where eddy dissipation sets the
  rate, since it follows the turbulence: a small methane jet with standard k-ε gives 6.4 kW where it gave 10.4 kW before. The other
  turbulence models give 4.9 to 7.8 kW there. Run such cases again.
- **Walls and sharp edges between the lines of the automated mesh get whole cells.** Where the cells change size along a flat wall, both ends of
  the step between them could be given the same place on it. The cells there came out a millionth the size of the ones beside them, the prism
  layers round them were crushed, and a plain building that stood half a cell off the lines diverged. Sharp edges as far off the lines were cut
  off in places. Such points now share the wall between them, and a box gets all its edges wherever it stands. On the default mesh of a simple
  car the smallest cell is 13 times larger, and 2004 of the 7567 wall faces have thin layers where 3973 had; a wing keeps its trailing edge,
  where 4 % of its chord was cut off. Automated meshes of parts with flat walls or sharp edges differ a little from before, and so do their
  results; round parts get the mesh they had.
- **Parts that overlap are one solid, and a surface with a hole still holds.** The inside was found by counting how many surfaces a ray
  meets, so it was hollow where two solids overlap, and on the lattice a box that lacked its front had no drag at all. Both solvers now ask
  how often the surface winds round a point: on the lattice a cube without its front has the drag of the whole cube, and one without its back
  or its top is within 1 % of it.
- **A part too thin for the mesh is told.** A plate thinner than a cell was left out, and the run went on without it. A part that is gone
  altogether stops the mesh, and a piece that is gone is a warning with where it is, how thick it is and the cell size that puts it in.
- **A grid too large for the computer is refused before it is made.** It ended the program, with every open case. The message says how
  much memory it takes, how much is left and what fits, for the lattice, the mesher and both finite-volume solvers.
- **An internal error ends the run it happened in, not the program.** A fault in a run, a command, a picture, a mesh job or one of
  Studio's background jobs comes back as an error with where in the source it was, the case is put back as it was before the command, and the
  other runs go on. Studio still writes its crash file. On a graphics card that runs out of memory the lattice goes on with the CPU.
- **A run that cannot be right stops, or says so.** A flow that reached speeds no flow has went on for tens of iterations, until its numbers were
  infinite, and a free-surface run whose velocities were no numbers any more did not notice at all. Both now stop at once with the place. A
  temperature that is no number stops the run too, a run that ends with temperatures below 0 K says where, and so does a steady
  flow that holds more energy than comes in with it.
- **Results that could not be written are told.** On a full disk the run went on in silence and its folder lacked samples, fields or restart
  files. The run now says what is missing and why, a mooring's tension record ends at the first row it could not write, and Studio says when the
  copies for recovery cannot be kept. A run that goes on from an earlier restart file, because the latest one is damaged, names the damaged one.
- **A failed save keeps the old case file.** Saving wrote straight into the file, so a full disk or a lost network folder left half a case that no
  longer opened. The case, the copies of its tables and your material library are written beside the file and moved over it once they are whole.
- **Damaged mesh and STL files are refused instead of ending the program.** Gmsh and OpenFOAM files whose counts do not fit their lines, and
  STL files that are cut short or have corners that are no numbers, now get an error that names the line, the triangle or the file.
- **Refinement that would miss the part is refused.** The refinement boxes of the lattice
  Boltzmann solver stay clear of the domain's sides, the floor included, and only the finest has
  the part in it. A part on the floor, such as buildings on their ground, lay under it: the run
  went on with no drag and the wind as if nothing stood there. Preflight and the run now say so.
- **Physics zones stay in a wind tunnel when its speed, fluid or part changes.** Porous media, fans, propellers and nets that a
  command had put there vanished without a word, and the run went on without them.
- **A run starts at the wind tunnel's speed** also when you picked the turbulence model or the fluid first, gave the physics a name of
  your own, or changed the fluid and the speed in one command. The starting velocity stayed at the speed before the change, 10 m/s in a
  new case, so water at 1 m/s started ten times too fast, which can make a run diverge. A starting velocity you set yourself stays.
- **A case file no longer names the folder it was made in** when its part lies beside it. It gave the part's full path in
  `[[setup.parts]]`, so a case you passed on told where on your computer it had been.
- **Pictures of a part that conducts heat are no longer flecked.** The part's surface was drawn twice in the same place, from the air's
  side and from its own: now once, in the colours of the solid where it has the field (the temperature), and of the fluid where it does
  not (the pressure). Streamlines seeded on such a part all start in the fluid.
- **A restart of a transient run with the density-based solver continues with the right Runge–Kutta step count.** The checkpoint stored the number of time steps the run had taken
  where the solver's count of Runge–Kutta steps belongs, so a restarted transient run (and a transient case read from a checkpoint) started its count from the wrong number and was not the run it
  continued. The checkpoint now carries both (older checkpoints are read as before). The new test `a_transient_case_runs_the_sod_shock_tube_through_the_solver_contract`
  (Sod's shock tube through the case solver: density L1 error 0.0052, the plateaus within 0.02 %, mass conserved to 4·10⁻¹⁵) checks the restart bit for bit.
- **Reports below one that is split by surface keep their own numbers.** With *a value for each surface* ticked on a force over two surfaces or more, every report below it in the list had another one's numbers in the HTML report, the CSV file of their history (`export.forces`), `report.history`, parameter studies and grid uncertainty: the lift of two balls was 1.6e-6 N, the drag of the first ball, where it is -4.7e-8 N. A run from the command line ended with no number for them, or another one's. The Report values table and the plots in Studio were right.
- **A wind tunnel you gave another name still follows its speed and its parts.** After its region *Tunnel* was renamed, a new speed (`case.set`, a parameter, a study) never reached the inlet: a finite-volume run went on at the old speed, and its drag coefficient was worked out with the new one. A part added after it was not on the parts' wall, and one deleted stayed there.
- **A building in a wind profile gets the k-ω SST model, not a transition model.** FluidCraft's own choice of turbulence model, and its advice on yours, took the 1 % turbulence of a smooth stream, which a wind profile does not use: the wind over open land has 11 %. The transition model also asked for a much finer mesh at the walls. A case whose model you picked keeps it.
- **An agent that picks the CPU or the GPU keeps the case's solver.** `case.set {device}` on a finite-volume case, as new cases are, changed its solver to the lattice Boltzmann one without a word.

## [0.12.0] – 2026-12-19

### Added
- **The finite-volume RANS solver runs on the GPU from Studio, scripts and MCP.** The solver's "Run on" row
  (`value.set` / `value.reset` on `solvers/solver`, field `device`; Studio: the ribbon and the solver's properties, node
  action "Run on") is **Auto**, **GPU** or **CPU** for the pressure-based solver. Auto takes the GPU when the case runs on it
  and has at least 50 000 cells, else the CPU as before. A case the GPU cannot take (what the device does not have is
  named: Spalart–Allmaras and the other RANS models than k-ω SST, buoyancy and heat, moving walls, solids, overset,
  free surface, …), a computer without a GPU or with one without 64-bit floats, or a mesh that does not fit its memory
  runs on the CPU, and the run's device says so ("CPU (GPU not used: …)"). On the GPU the iterations of every step run on
  the device and the host's fields are read back at the end of each step, so scenes, reports, forces, restart files and
  the stopping criteria work as on the CPU. Single precision (mixed) puts the pressure solve's multigrid cycle in 32-bit
  numbers. Laminar, k-ω SST (all three wall treatments), and the LES and DES models of the device are on it, steady
  and in time. On the software GPU of the test machine (lavapipe) the probes of a steady and a transient SST run agree
  with the CPU to 1e-6 (relative to the largest probe); `api/tests/fv_gpu_run.rs`.
- **2D mode and a NACA airfoil.** `mesh.airfoil` (Studio: Meshes > **NACA airfoil, 2D…**, the command palette) makes a 2D
  O-grid of quadrilaterals around a NACA four-digit section (`fluidcraft_mesh::airfoil`: the original formula's trailing edge, 0.25 % of the
  chord thick, or with `sharp` NASA's Turbulence Modeling Resource edge, which an O-grid skews; first cell from y+ and the Reynolds number, growth capped at the
  width of the cells round the wall; no cell above 70° non-orthogonality), writes it as a Gmsh file next to the case, imports
  it and makes the finite-volume solver run on it with the inlet at the Reynolds number and the angle of attack. **A 2D mesh
  knows its reference values**: the body is the walls shorter than half the domain along X (each imported surface now keeps its
  reach, `x_extent`), the reference length is its chord and the reference area chord × thickness, so Cd, Cl and Cm are those of
  the section for any thickness and need no reference area by hand (`Case::two_d`). Three advisor rules for a 2D case:
  `bp.mesh.two_d_chord` (no body found), `bp.physics.two_d_scale_resolving` (LES or DES with one cell along Z) and
  `bp.physics.two_d_unsteady` (a transient 2D wake above Reynolds number 190).
- **An imported mesh just works.** `mesh.import` now makes the finite-volume solver take the mesh (steady k-omega SST if the case
  was a lattice one), so no dummy part is needed; each surface already got a boundary of the same name, and a name with
  `farfield` or `freestream` now gets a pressure outlet. In the boundary panel **slip is a setting of a wall** (a checkbox)
  instead of a type of its own.

- **Polyhedral and tetrahedral meshers for the automated mesh.** A new row "Mesher" (case field
  `controls.mesher`, `value.set` field `mesher`, glossary entry, Studio: the mesh's panel) picks the kind of cells:
  **Trimmed** hexahedra (as before, the default), **Polyhedra** (mostly 14 faces, each cell with 14 neighbours instead of 6)
  or **Tetrahedra**. All start from the octree's refinement. The octree's cubes become a lattice of tetrahedra
  (`fluidcraft_mesh::octree::bcc_lattice`: a node at each cube's centre, a bipyramid over each shared face), the part is cut
  out of it the way an isosurface is cut out of a field (`fluidcraft_mesh::tetmesh`: the surface's crossings of the lattice
  edges become nodes, nodes close to the surface move along their edge onto it, and the few flat tetrahedra that remain are
  straightened by the existing point optimiser), and a polyhedral mesh is the dual of that
  (`fluidcraft_mesh::polyhedral::dual`; a wall cell has one wall face, a polygon through the midpoints and centroids of the
  surface triangles round its point, as in STAR-CCM+). Their points lie on the part, so there is no snapping. On the Rudolph part
  (surface cells 37 mm): trimmed 95 k cells in 26 s, polyhedra 215 k cells (13.6 faces each) in about 25 s with 2 cells above
  70°, tetrahedra 1.2 M cells in about 18 s with none. **Prism layers stand on their walls** like on the trimmed mesh, made the way
  STAR-CCM+ makes them (the next entry); where that cannot be done they are grown into the cut mesh (`layers::add_layers_with`,
  over the triangles of a tetrahedral wall and over the wall polygons of a polyhedral one; a stack that would add a bad cell
  is tried again with fewer layers), where a polyhedral wall cell, the dual of one wall point, is thin and the stack is thinned to fit. The planned-cell estimate follows the number of cells each kind makes (2.3 polyhedra or 12.5 tetrahedra to a cube
  of the octree), and so does the cell limit: both build the tetrahedra first, so they stop at about 19 million
  tetrahedra or 3.5 million polyhedra, against the trimmed mesh's 20 million. The mesher says so when every cell is inside a
  part or no cell touches any (a size in the wrong unit), when one part is missing from the mesh, when a part's wall has
  an unlikely area, and when the warping turned tetrahedra inside out.
  Fixed on the way: a large octree neighbour across a face came in two pieces and made 104 flat tetrahedra in the lattice.
  Parts that cross or rest on a side of the domain (a half model on its symmetry plane, a box on the floor) are cut cleanly
  there: nodes in a side move along it onto the part, and the nodes of a face lying flat on the side count as inside. A half
  ball had 61 cells above 70° and a skewness of 15, and now none and 1.2; a box on the floor had a footprint 15 % too small
  (tests in `mesh/tests/cut_meshers.rs`: a box on the floor, a half ball, a pipe through the domain, a thin plate, parts that
  touch at a point or along a line, a box standing on an edge of the floor, an open surface, degenerate triangles, any unit).
- **Prism layers on tetrahedral and polyhedral meshes are made the way STAR-CCM+ makes them.** The layers used to be grown into a mesh
  already cut against the part, so the wall cell had to give them room, and a polyhedral wall cell (the dual of one wall point) is
  thin: on the Rudolph part 98 % of the polyhedral wall faces carried under half the planned thickness (61 % of the tetrahedral ones).
  Now the part's surface is inflated by the thickness of the stack (`fluidcraft_mesh::offset_layers::inflate`: along the vertex normals,
  by 0.4 of the distance to another surface ahead, with a depth that changes by under half a length along any edge and the folds
  taken out), the mesh is cut against the inflated surface, and the stack is extruded from the mesh's wall faces back to the part
  (`offset_layers::extrude`; the prisms join the mesh at the faces they stand on, so nothing is merged or rebuilt). A wall face no
  stack can stand under (a sharp edge the cut chamfered, a feature thinner than a few cells) is left without layers; the cut is made
  again with the inflation capped round those faces, so that they lie on the part and the stacks next to them end gently (two rounds),
  and prisms that come out above 70° non-orthogonality are built again with their wall points left where the cut put them, or left
  out. The mesh is taken when at most 3 % of the wall faces are bare and no cell above 70° is added to the cut mesh's own; otherwise
  (a part that is not closed, or touches another part or a side of the domain, or has sharp edges all over) the layers are grown into
  the cut mesh as before, and the warnings say why. On the Rudolph part (14 layers, first layer 36 µm, 17 mm in all): tetrahedra 1.59 M
  cells in 51 s (the old way 1.51 M in 47 s), no cell above 70°, a stack under 99.8 % of the 23 590 wall faces, 95 % of those over half the
  planned thickness (the old way: 61 % under half); polyhedra 376 k cells in 73 s (the old way 321 s, 26 rebuilds of the layer cells), 4
  cells above 70° (the cut mesh's own: none added), a stack under 98.5 % of the 11 318 wall faces, 80 % of those over half the planned
  thickness (the old way: 98 % under half). A ball gets a stack of 28 mm under every wall face of both meshers, where the old way thinned 824 points of the tetrahedral
  one. `FC_NO_OFFSET=1` in the environment makes the layers the old way, to compare; `FC_DBG_LEAN=1` prints what each round did.
  Tests: `mesh/tests/offset_layers.rs` (a ball under tetrahedra and polyhedra, an open surface, normals either way, a narrow gap, a cap,
  faces left bare, kept points) and `fv/src/auto_mesh.rs` (a ball under both meshers).
- **A benchmark of the Eulerian two-fluid model on the GPU path, and the final wording of what the device refuses.** The new example
  `gpu_eulerian_bench` (`cargo run --release -p fluidcraft-fv --features gpu --example gpu_eulerian_bench`) steps a three-dimensional bubble column (cells of
  10 mm, 64 x 64 x 128 by default and 96 x 96 x 160 for 1.5 M cells, a sparger in the middle of the floor, a degassing surface or, with `--gas`, a pressure
  outlet) on the CPU and on the device in 64-bit numbers, with the mixed-precision pressure solve (`--mixed`) and in 32-bit numbers (`--f32`), laminar or with
  `--sst`, `--classes N` (with `--kernels turbulent` for break-up and coalescence), `--heat` and `--gas`. For each row it prints the set-up, the first step and the
  mean, minimum and maximum of the timed steps in cell-steps per second, the differences of the volume fraction, both velocities and the pressure from the CPU's
  after the same steps, what a step costs the host (submissions, read-backs, dispatches), the pressure iterations, the device memory the library can name and the
  largest buffer against the binding limit; `--profile` adds the phases of a step and the kernels that move the most bytes, `--run T` a run with the hold-up, the
  ledger and the Courant number, and a case the device does not take is printed in full and the next row is tried. **Run on a software Vulkan device only, so
  the speed on a real graphics card is not measured** (the times there mean nothing): on 16 x 16 x 32 cells every option agrees with the CPU's after 2 steps to
  1.5e-11 at the worst in 64-bit and mixed numbers (the continuous phase's velocity, with SST) and to 1.0e-5 in 32-bit ones, and on 524 288 cells laminar to
  2.8e-11, with 1.59 kB of device buffers a cell. **The refusals of `GpuTwoFluid::new` are reworded in plain words:** each says what the case has and, in brackets, the
  setting to change and what to put there, what stays on the CPU by design says "stays on the CPU" (periodic faces or interfaces, every turbulence model but k-ω
  SST, its curvature correction and quadratic constitutive relation, rough walls), the limits are named with the limit (64 size classes, 40 with break-up or
  coalescence, a mesh whose face vectors do not fit one 128 MiB buffer: about 1.8 M cells in 64-bit numbers), and no text mentions a work package; a device that
  is out of memory while the case is built answers with an error instead of a panic of the graphics library. The CPU's results are unchanged, bit for bit.
  The section "On the GPU" of the model document (`docs/models/eulerian-multiphase.md`) is rewritten for the user: what runs on the device, what does not and
  why, which precision suits which case, what a step costs the host and how to measure the speed; the numbers of each test stay in `VALIDATION.md` and in the
  documentation of the `gpu` module. The Studio and the case runner do not have a switch to run on the GPU: the device solver is the library's
  (`fluidcraft-fv` with the `gpu` feature).
- **The Eulerian two-fluid model on the GPU path runs gas that expands.** `GpuTwoFluid` now takes cases with *Gas expansion*: the dispersed gas as an ideal
  gas whose density follows the absolute pressure (and, with heat, the phase's own temperature), its mass carried in every sub-step of the volume fraction's
  transport with the dispersed volume flux, the dilatation and the compressibility in the pressure equation (the source and the implicit response of each
  correction), the bubbles' diameter that follows the density (class by class with a population balance) in the forces and their Eötvös numbers, the
  pressure level held in the cell highest against gravity where no outlet holds it, and the level flux of a degassing surface with the expansion in it,
  all with the CPU's formulas and the CPU's order of a step. The gas's state (density, mass, dilatation, compressibility, the pressure the density was
  taken at, the flag that says it has started, and the ledger of its mass) is taken by `load` and handed over by `to_host`, bit for bit in 64-bit numbers
  (so the output field "Density of the dispersed phase" is filled from a device run), and `gas_mass` and `gas_mass_imbalance` are the CPU's.
  `TwoFluid::gpu_blockers()` no longer names the gas expansion; the turbulence models and options the device does not have, more classes than it
  carries, a table of thermal conditions that does not fit and periodic faces or interfaces still send the run to the CPU, named. **The gas adds no
  submission and no read-back to a step**, with or without heat, SST and the size classes, in either precision (7 and 7 laminar, 8 and 8 with SST or heat,
  9 and 9 with both; the first step 13 to 15, as without the gas), 9 dispatches and one buffer copy (11 dispatches with eight classes: 264 against 255 a
  step on the test column of 6 x 16 cells, 408 against 399 with SST), and no kernel binds more than the 13 arrays the solver's widest ones do.
  **Gas that expands is on the device in 64-bit numbers, with the mixed-precision pressure solve, and in 32-bit numbers where the case has no heat;
  with heat it is refused in 32-bit numbers for the heat's reason** (the table of the precisions in `docs/models/eulerian-multiphase.md` has the
  measurements: in 32-bit numbers the gas's mass is kept to 4.6e-8 of itself in the runs and 6.3e-8 in the deep column of 150 s, the flux of the gas
  against the pressure ratio is the CPU's own, 1.3788 against 1.3871 at 10 m and 2.1799 against 2.2474 at 18 m, the fields of runs of 30 to 40 steps agree to
  2.9e-4 and the deep column's velocities, step by step against the CPU, to 7.2e-4).
  On a software Vulkan device in 64-bit numbers the start of the gas and its update on 576 cells (pressures from -2e4 to 5e5 Pa, temperatures from 270 to
  420 K, 85 cells at the volume fraction's clamp, 83 empty) agree with the CPU's to the last bit in every field, and the transport of its mass over 5184
  cells to the last bit in the mass and to 4.2e-16 in what crossed the boundaries; from the CPU's state one step of a column 6 m deep (the gas expands by
  1.6 from the floor to the top) agrees to the last bit in the volume fraction, the density, the mass, the dilatation and the compressibility and to 2.8e-13
  in the pressure (2.5e-13 at the worst), 3.2e-11 in the velocities and 7.5e-11 in the fluxes (the two sides' linear solves stop at a residual of 1e-12), with a pressure outlet, a
  closed top held in its top cell, a degassing surface, heat, a population balance and the SST model (the CPU's own pressure without the gas's terms ends
  7 to 9 percent away); runs of 20 to 40 steps on the CPU's time steps agree to 7.9e-13 in the volume fraction and 2.5e-11 in the fields (closed top, the
  hold-up equal to 10 digits), 1.2e-13 and 2.7e-11 (degassing surface), 4.3e-13 and 9.8e-11 K (heat), 7.5e-13, 6.8e-13 in the classes and 1.4e-10 K (SST,
  the turbulent population and heat), with the same sub-steps in every step. The CPU's deep column (20 m, bubbles of 4 mm, 150 s in 158 steps) has on the
  device the CPU's flux ratios (1.3788 against 1.3871 at 10 m and 2.1798 against 2.2474 at 18 m) and the gas mass kept to 4.5e-16 of itself; step by step
  against the CPU the sub-steps are the same in all 158 steps and the difference of the volume fraction grows from 5.5e-16 after the first step to 9.9e-9 (the
  liquid's velocity 3.2e-6 at the end), which is the plume's amplification of the differences between the two sides' pressure solves (the CPU's own run with
  its solves stopped at 1e-12 and at 1e-17 differs from itself by as much, and both sides stopped at 1e-17 end 30 times closer). The CPU's results are unchanged, bit for bit (`TwoFluid::init_gas`, `gas_update`, `gas_advect`, `pair_at` and `population_step`
  are public and hidden, for the tests). Tests in `fv/tests/gpu_eulerian_gas.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is
  not measured yet. See [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path runs the heat between the phases.** `GpuTwoFluid` now takes cases with the energy equation: the
  temperatures of both phases and the heat they exchange (W/m^3) are on the device, taken by `load` and handed over by `to_host` (so the fields
  of the case's output that come from them are filled from a device run). `TwoFluid::gpu_blockers()` no longer names the heat; it names a table
  of thermal conditions that does not hold one for each patch of the case, a condition with a number the device cannot take (not finite, a
  negative heat transfer coefficient) and heat properties that are not positive finite numbers, and gas expansion and periodic faces still send
  the run to the CPU, named. After the transport and the population balance's sources, each phase's temperature equation is assembled with the
  CPU's formulas (the time term of the heat content, implicit upwind convection with the phase's volume flux of the transport, conduction with
  the continuous phase's conductivity plus the eddy part, the dispersed phase's eddy part where the case sets it, the five thermal conditions
  of the patches: adiabatic, a wall's temperature, heat flux and convection, and the inlets' temperatures), the two are solved side by side
  (BiCGStab to the CPU's normalised residual of 1e-12) and the exchange of Ranz and Marshall, or of a constant Nusselt number, follows in every
  cell with the cell's Sauter diameter, exact over the step. The population balance's sources are the first dispatches of the heat's submission,
  so they run once and ahead of the heat, as on the CPU. A step with heat costs one submission and one read-back more than one without: 8 and 8
  (9 and 9 with k-ω SST) against 7 and 7 (8 and 8), also with a population balance, and about 300 dispatches more in the test column of 6 x 16
  cells (559 against 255 a step); `phase_times()` has the heat as its own share (41 to 47 percent of a laminar step on the software device).
  **In 32-bit numbers heat is refused by name** (`GpuTwoFluid::new` and `from_device`): the temperatures sit near 300 K, where a 32-bit number is
  3e-5 K apart from the next, and a heated column drifts from the CPU's by 4.6e-4 K in 20 steps and 1.3e-3 K in 60, its heat balance off by
  2.3e-4 of the heat that came in after 20 steps (the decision asked for 1e-3 K and 1e-4), so 64-bit numbers and the mixed-precision pressure
  solve take it. The CPU's results are unchanged, bit for bit (`TwoFluid::heat_step` is public and hidden, for the tests). On a software Vulkan
  device in 64-bit numbers the exchange alone agrees with the CPU's formulas on 28800 cells to 1.2e-14 of the cell's temperature difference
  and uniform sand in water relaxes with Ranz and Marshall's time constant to 1.4e-13 (the device's run is the CPU's to 0.0 K); from the CPU's
  state one heat stage of a closed laminar column agrees to 9.1e-13 K in the temperatures and 2.5e-14 in the heat, each thermal condition of a wall
  (a temperature, a heat flux of either sign, convection, the four sides with one each) to 8.5e-13 K, an inlet with a pressure outlet to 1.2e-11 K,
  sand through an inlet to 2.4e-10 K (which is the host's own linear solve: with its tolerance at 1e-16 on both sides 2.8e-13 K), the k-ω SST
  column to 4.1e-12 K, a mesh of 4900 cells (every kernel in many workgroups) to 2.6e-11 K, and the population balance's sources ahead of the heat to
  1.7e-13 K, where the other order ends 6.4 K away; flowing columns
  of 6 x 16 cells over 30 steps agree to 2.8e-10 K in the temperatures, 7.0e-12 in the heat and 1.1e-12 in the fields (laminar, wall temperature and
  heat flux, constant kernels of the population balance), 9.6e-11 K, 9.3e-12 and 3.6e-13 (k-ω SST, convection wall, the turbulent kernels) and
  1.7e-10 K (the mixed-precision pressure solve, 20 steps), and the heat balance (the phases' stored heat against what the walls and inlets
  brought) closes to 1e-12 of the heat that moved. Tests in `fv/tests/gpu_eulerian_heat.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The speed on
  a real card is not measured yet. See [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path runs the break-up and coalescence of the population balance.** `GpuTwoFluid` now takes
  cases whose population balance has Luo and Svendsen's or the constant break-up and Prince and Blanch's or the constant coalescence
  (2 to 40 classes, the case file's own range): once in a step, after the transport of the classes and before the first pressure correction,
  one kernel per cell computes the dissipation rate from the SST model's k and eddy viscosity (the floor `dissipation_floor` alone in a laminar
  run), the coalescence rate of every pair of classes and the break-up rate of every class at the quadrature's ten daughter sizes, runs the
  CPU's adaptive inner loop (steps of a fifth of the fastest loss time, at most 400, the fixed-pivot distribution of the new bubbles read from
  a table the host makes once) and scales the classes to the cell's volume fraction, and the Sauter diameters are made again for the step's
  forces. A flag makes the sources run once in a step even when a refused multigrid solve runs the first correction's assembly again.
  `TwoFluid::gpu_blockers()` no longer names the four kernels; it names more than 64 classes and, with a kernel, more than 40. A step still
  costs 7 submissions and 7 read-backs, and 8 and 8 with k-ω SST, in both precisions (the sources ride on the first correction's first
  submission); they add `3 + g` dispatches, g the groups of eight classes (5 with ten classes). The CPU's results are unchanged, bit for
  bit (`PopBal::cell_sources` is public and hidden, for the tests). On a software Vulkan device in 64-bit numbers the kernel agrees with
  `PopBal::sources` cell by cell, for random classes at dissipation rates of 1e-4 to 50 W/kg, volume fractions of 1e-9 to 0.4 and steps of
  0.1 ms to 1 s, to 7.6e-16 (Prince and Blanch), 3.0e-15 (Luo and Svendsen) and 1.3e-14 (both, with a floor and a volume scale of the
  bubbles) of the cell's volume fraction and bit for bit for the constant kernels, also where the inner loop runs out its 400 steps (up to
  30558 asked); from the state of the CPU's SST column after 8 steps one step of the sources gives the classes to 1.6e-16 and the dissipation
  rate to the last bit; Smoluchowski's constant coalescence and McCoy and Madras's constant break-up run on the device with the CPU's classes
  to the last bit (the number of bubbles 0.17 and 1.55 percent from the exact solutions, the scheme's own departure); the SST column
  with both kernels (30 steps) agrees to 1.4e-11 in the fields, 4.1e-13 in the volume fraction, 3.0e-13 in the classes and 4.6e-14 in the Sauter
  diameter, and the same case without the sources ends 5e-2 to 5e-1 away in the classes. In 32-bit numbers (allowed) the column agrees to 7.9e-6
  in the fields and 2.6e-7 in the classes (20 steps) and the sources from a CPU state to 1.4e-7; in 27648 cell-by-cell results 26 (14 cells) are
  1e-4 to 2.4e-3 off, all of them cells in which the CPU's own inner loop runs out its 400 steps, where its own 32-bit arithmetic is as far
  off. Tests in `fv/tests/gpu_eulerian_popsrc.rs`, `fv/tests/gpu_eulerian_pop.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real
  card is not measured yet. See [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path carries the size classes of a population balance and uses the Sauter diameter in every
  interphase force.** `GpuTwoFluid` now runs cases with a population balance whose break-up and coalescence are both `none` (a case file
  takes 2 to 40 size classes, the device up to 64): the classes are carried with the dispersed volume flux in the sub-stepped transport
  exactly as the CPU does (the face value each class gets is the CPU's, the classes are scaled back to the cell's volume fraction after each
  sub-step), each cell's Sauter mean diameter is set once per step after the transport and is the diameter the drag, the lift, the
  lubrication, the bubble-induced viscosity and the dispersion read, the inlets take their own class shares, and the device keeps the
  classes in chunks of eight per cell. `to_host` hands over the class fractions and the Sauter diameters, `load` takes them (a state whose
  class count or class diameters differ from the device's is refused by name), and the Sauter diameter and the interfacial area density in
  the field output follow from them. `TwoFluid::gpu_blockers()` no longer names a population balance without kernels; the break-up (Luo and
  Svendsen's, a constant frequency), the coalescence (Prince and Blanch's, a constant rate) and more than 64 classes are named one by one,
  and gas expansion, heat between the phases and periodic faces still send the run to the CPU, named. A step still costs 7 submissions and
  7 read-backs, and 8 and 8 with k-ω SST, in both precisions; the population adds only dispatches (three per chunk of classes and planned
  sub-step, one per chunk for the diameter: 20 more in the test column of 8 x 32 cells with ten classes, 752 against 732 laminar and 894
  against 874 with SST in 64-bit numbers, 462 against 442 and 606 against 586 in 32-bit ones) and about 2 to 4 % of a step's time on a
  software Vulkan device. The CPU's results are unchanged, bit for bit. On that device in 64-bit numbers the transport stage on a stirred
  swarm (clipping at a full cell included) gives the CPU's volume fraction, every class and the Sauter diameter to the last bit for 2, 8,
  9, 17 and 64 classes and the same number of sub-steps (up to 108), and the classes add up to the cell's volume fraction to 6.7e-16.
  Runs against the CPU's own time steps agree to the following: bubble columns of 8 x 32 cells with ten classes (30 steps) to 1.0e-10 in
  the fields, 6.2e-13 in the volume fraction, 2.2e-13 in the classes, 4.6e-14 in the Sauter diameter and 2.8e-11 in the ledger (with the
  mixed-precision pressure solve over 20 steps 6.4e-11, 3.6e-13 and 3.7e-14 in the fields, the classes and the diameter); a k-ω SST column
  with Tomiyama's lift, Antal's lubrication and Lopez de Bertodano's dispersion (20 steps) to 9.6e-12 in the fields, 6.2e-12 in the
  turbulence, 3.6e-13 in the classes and 3.6e-14 in the diameter; a distorted three-dimensional box under a tilted gravity (12 steps) to
  1.8e-12 in the fields and 1.4e-13 in the classes. The population moves the device's own volume fraction by 9.2e-2 in the columns, 0.13 in
  the SST column and 6.1e-2 in the box, so the agreement shows that it is at work, and a population whose volume sits in one class of the
  phase's own diameter reproduces the run without a population to 4.4e-13. In 32-bit numbers the columns agree to 9.7e-5 in the fields,
  6.7e-7 in the volume fraction, 4.1e-7 in the classes and 1.9e-7 in the diameter. A state with a population goes to the host, round
  trips unchanged in both precisions, and the CPU goes on from it to 2e-13. Tests in `fv/tests/gpu_eulerian_pop.rs` and
  `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is not measured yet. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path runs in 32-bit numbers and with the mixed-precision pressure solve, falls back when its
  multigrid solve fails, and costs the host a submission less per step.** `GpuTwoFluid` no longer refuses `Precision::F32` or
  `DeviceMethod::PcgAmgMixed` (64-bit state, the multigrid cycle in 32-bit numbers as the preconditioner of a 64-bit conjugate-gradient
  solve): every kernel, pack, control block, ledger sum and test helper runs in both precisions, and `GpuTwoFluidOptions` (its default is
  what the solver did before) chooses the pressure method, the pressure's stopping rule and the iterations the first choice gets. The
  pressure's rule is the CPU's absolute 1e-12 in 64-bit numbers and an absolute 1e-7 in 32-bit ones: a rule relative to the initial residual
  leaves packed sand 9 % away from the CPU's result where the absolute one is 0.08 % away, and tighter absolute rules are reachable (the
  residual a 32-bit conjugate-gradient solve reports is its recurrence's, which keeps falling) but cost 45 % (1e-9) and 110 % (1e-12) more
  iterations and are not reliably better (3.0e-4 and 2.0e-3 away against 7.9e-4); the turbulence's solves keep a floor of 1e-7 in 32-bit
  numbers, and a rule that cannot stop a solve is refused by name. A pressure solve that fails goes down a ladder (multigrid-preconditioned
  CG, Jacobi-preconditioned CG from the pressure it left, BiCGStab), a multigrid set-up that is refused hands the rest of the run to CG, a
  step whose last rung fails completes and is flagged, and `GpuTwoFluid::pressure_report()` counts per step the solves, their iterations, the
  rungs gone down, the solves left unconverged, the builds of the multigrid structure and the worst residual; `phase_times()` times the
  transport, the assembly, the pressure solve, the correction and the turbulence of a step run with `profile` set. A step costs 7
  submissions and 7 read-backs, and 8 and 8 with k-ω SST, in both precisions (one fewer of each than before; the first step costs 14 to 16),
  because each corrector's solve is now sized by the iterations that corrector needed the step before; the turbulence's submission stays
  apart, since its solves need the last correction in the same submission and that correction runs again after every block of the pressure
  solve. The CPU's results are unchanged, bit for bit. On a software Vulkan device the 32-bit solver agrees with the CPU's 64-bit run to
  5.2e-6 (a uniform swarm, 40 steps), 2.1e-4 (settling sand, 100 steps), 3.6e-4 and 7.7e-4 (a degassing and an outlet column, 60 steps),
  2.5e-6 (lift and lubrication), 5.1e-4 (an unstable plume, whose difference grows tenfold in 20 steps), 3.8e-5 (a k-ω SST column) and
  7.9e-4 (a packed bed of 400 cells with volume fractions past 0.6, 150 steps), the hold-up and the volumes to 7.1e-8 and the ledger to 1.5e-7
  (the tests' bound is 1e-5); the mixed solve gives the 64-bit multigrid solve's pressure to 1.3e-13 and 20-step runs agree with the CPU to
  4.2e-11 in the fields and 1.4e-13 in the ledger. The multigrid structure is built once in bubble columns and in packed sand, in both
  precisions (the face coefficient of the packed bed's pressure equation varies by a factor of 2.1 in 150 steps, not by the 1e3 to 1e6 the
  design feared: the drag couples the phases), and again in most steps in cells twice as tall as wide, where a coupling of 0.25 sits on
  the aggregation's strength threshold of 0.25 (a threshold of 0.15 builds once; the run agrees with the CPU to 1.6e-10 all the same).
  Which precision each class of case may use is in [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md) and in the `gpu`
  module's documentation. Tests in `fv/tests/gpu_eulerian_f32.rs`, `fv/tests/gpu_eulerian.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The
  speed on a real card is not measured yet.
- **The Eulerian two-fluid model on the GPU path takes k-ω SST turbulence of the liquid, the bubble-induced viscosity and the turbulent
  dispersion.** `GpuTwoFluid` now runs cases with the k-ω SST model of the continuous phase (the code of the single-phase solver on the
  device, advanced after the last pressure correction as the CPU does, with the wall treatment's viscosity on no-slip walls), Sato's
  bubble-induced viscosity, the turbulent dispersion of Burns and of Lopez de Bertodano (a diffusion of the volume fraction that enters the
  sub-stepped transport and the rate that decides how many sub-steps a step takes, so the device takes the CPU's number) and the liquid's
  eddy viscosity in the dispersed phase; `to_host` hands over the eddy viscosity, k, ω, the wall state and the bubble-induced viscosity,
  and `load` takes a state with turbulence. `TwoFluid::gpu_blockers()` no longer names SST turbulence, bubble-induced turbulence,
  turbulent dispersion or the eddy viscosity in the dispersed phase; the other turbulence models (the k-ε family, Wilcox's k-ω, the
  detached-eddy and large-eddy variants), the curvature correction, the quadratic constitutive relation, rough walls, the population
  balance, heat between the phases, gas expansion and periodic faces still send the run to the CPU, named. A turbulent step costs one
  submission and one read-back more than a laminar one. The CPU's results are unchanged, bit for bit. On a software Vulkan device in
  64-bit the dispersion's diffusivity is the CPU's formula to the last bit (192 cells, volume fractions from 0 to 1, slips up to 20 m/s),
  the transport with it takes the CPU's number of sub-steps (up to 149) and equals its fractions to the last bit, the viscosities and
  operators assembled from a common state are the CPU's to the last bit, one pressure correction agrees to 7.5e-12 and one turbulence
  update to 4.5e-13; the turbulent bubble column of the CPU's test (8 x 32 cells, a sparger, an outlet, 40 steps) agrees to 6.3e-13 in the
  volume fraction, 4.3e-12 in the eddy viscosity, 1.1e-15 in the hold-up and 3.3e-13 in the ledger with the CPU's number of sub-steps in
  every step (with the production stopping rule of the turbulence's solves, a tenth of the initial residual, on both sides: 8.6e-8 in the
  volume fraction and 2.4e-5 in the eddy viscosity); Lopez de Bertodano's dispersion, the lift force with the turbulence and a distorted
  three-dimensional box agree as closely (at most 8.7e-12 in the eddy viscosity), and each model moves the CPU's own volume fraction by 7.7e-5 or more over 30 steps, thousands
  of times the tolerance of the comparison, so the agreement shows it is on the device. Tests in `fv/tests/gpu_eulerian_turb.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is not measured yet.
  See [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path takes the lift force and the wall lubrication, and controls its own time step.**
  `GpuTwoFluid` now runs cases with the lift force (none, a constant coefficient, or Tomiyama's, which changes sign with the bubble's
  size) and Antal's wall lubrication, and `max_dt()` and `courant(dt)` are the CPU's, read off the device: after a step they cost no
  read-back of their own, because the Courant number of the fluxes comes back with the numbers the step reads anyway (everything the step
  reports now comes from that one read-back). `TwoFluid::gpu_blockers()` no longer names the lift force and the wall lubrication; any turbulence model,
  bubble-induced turbulence, turbulent dispersion, the population balance, heat between the phases, gas expansion and periodic faces still
  send the run to the CPU, named. The CPU's results are unchanged, bit for bit. On a software Vulkan device in 64-bit the lift coefficient
  of the three models agrees with the CPU to 1.7e-15 relative (2941 values); the assembly of a corrector from a swirling flow (twelve
  combinations of virtual mass, lift model and lubrication, walls, no walls, a distorted three-dimensional box under a tilted gravity) to
  3.9e-15 of the largest entry and one pressure correction to 3e-12; the bubble column of the drift-flux test (bubbles of 6 mm with both forces
  on) over 100 steps to 3.6e-12 in the fields, its hold-up to 8e-15, every field of the output list to 2.7e-12; the same column over 6 s on
  the device alone, with its own time-step control, holds up 7.0 % and 8.5 % less gas than Zuber and Findlay's relation with Ishii's
  constants (the CPU test allows 12 %) and equals the CPU's run to 1.2e-13; `max_dt` is the CPU's to the last bit on a state at rest with an
  inlet, a developed column and a state with large fluxes on the empty faces. Tests in `fv/tests/gpu_eulerian_forces.rs` and
  `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is not measured yet. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model on the GPU path takes inlets, pressure outlets and degassing surfaces.** `GpuTwoFluid` now runs cases
  with inlet patches (each phase's velocity and the fraction coming in), pressure outlets (what flows back in carries the patch's fraction)
  and degassing surfaces (the gas leaves, the liquid's level swells and settles), alone or together, and keeps the ledger of what crosses
  the boundaries on the device (`ledger`, `volumes`, `holdup`, `imbalance`; `to_host` hands over the ledger and the level flux of the
  degassing surface). `TwoFluid::gpu_blockers()` no longer names those three; lift, wall lubrication, any turbulence model, bubble-induced
  turbulence, turbulent dispersion, the population balance, heat between the phases, gas expansion and periodic faces still send the run
  to the CPU, named. The CPU's results are unchanged, bit for bit. On a software Vulkan device in 64-bit the bubble column of the CPU's test
  (8 x 32 cells, a sparger, a degassing top, 60 steps) agrees with the CPU to 5.6e-10 in the fields, its hold-up to 8e-16 and the six
  entries of its ledger to 1.2e-14 of what crossed, and each phase's volume is what the ledger says to 3e-15; the same column open
  through a pressure outlet agrees to 5.2e-10, settling sand under an outlet that the water enters as well as leaves to 7e-11, a distorted
  three-dimensional box with a sparger, a degassing side and an outlet to 2.2e-12 (closed at the top 5.7e-12), a column of 2000 cells to
  1.5e-10; the transport from a state whose boundary fluxes go both ways has the CPU's sub-steps and fractions to the last bit and its
  ledger to 1.3e-14, and the five sums that make the level flux of the degassing surface agree to 2e-16. Tests in
  `fv/tests/gpu_eulerian_open.rs` and `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is not measured yet. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **The Eulerian two-fluid model has a first slice on the GPU path.** Built with the `gpu` feature, the finite-volume solver can take
  a closed box of laminar bubbly or particle-laden flow to the graphics card (`GpuTwoFluid`): the volume-fraction transport with its
  sub-steps, the momentum of both phases, the partial elimination of drag, the pressure equation with three correctors and the first
  step's projection, with the five drag laws and their packing limit, virtual mass with its convective parts, and the pinned pressure
  of a closed domain, all on 64-bit numbers. What the device does not have yet is named in plain words by `TwoFluid::gpu_blockers()` and
  the run goes to the CPU: inlet, outlet and degassing patches, lift, wall lubrication, any turbulence model, bubble-induced turbulence,
  turbulent dispersion, the population balance, heat between the phases, gas expansion, periodic faces; 32-bit numbers and the
  mixed-precision pressure solve are refused too. The CPU's results are unchanged, bit for bit. On a software Vulkan device the device
  agrees with the CPU to 1.8e-15 in the drag laws (16016 values), to the last bit in the volume fraction's transport from a common state,
  to 1e-15 of the largest entry in the assembled operators and pressure matrix, to 9e-13 over 40 steps of a bubble swarm and to 1.1e-10
  over 100 steps of settling sand, and a swarm rises at the drag law's slip as on the CPU; tests in `fv/tests/gpu_eulerian.rs` and
  `fv/tests/eulerian_gpu_blockers.rs`. The speed on a real card is not measured yet. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).

### Changed
- **New cases start on the finite-volume solver.** A wind-tunnel case from the template, Studio's start-up case and its empty
  "New case" run on the pressure-based finite-volume solver (k-omega SST, automated mesh) instead of lattice Boltzmann, the
  method best established in engineering. The lattice method is one pick away under Solver. `Case::default` and the
  command `case.new` are unchanged.
- **The mesh builder is about three times faster.** Every prism-layer try rebuilds the whole layered
  mesh, and 90 % of a try was `build()`, the step that matches the faces of the cells and sorts them
  into owner, neighbour and boundary lists. It now hashes and sorts the faces and runs the passes on all
  cores: on the Rudolph and sleigh demo a build takes 2 s where it took 6 s, and the layer step 76 s
  where it took 159 s (under the same load). The mesh is the same: faces, owner, neighbour and boundary
  lists are identical, and the points differ in the sixteenth digit in 45 of a million where the old
  code summed in hash order. Six tests build meshes of hexahedra, prisms, polygon-capped cylinders,
  non-convex cells and honeycombs with the new and the old code and compare them.
- **Large-eddy simulation convects momentum with plain central differencing instead of the bounded central scheme.** The bounded scheme (a Gamma-type
  limiter that turns to upwind at every local extremum of the velocity) adds a viscosity of about |U|Δx/2 there, and U is the whole velocity through
  the face, not the fluctuation: with a mean flow ten to twenty-five times the eddies (a channel, a wake) that is hundreds of times the molecular
  viscosity where the WALE model's eddy viscosity is one to three times it, so the scheme and not the model set the dissipation, and it changed when
  the same turbulence was seen from a moving frame. It was the reason the coarse LES of the channel at Re_τ = 395 ran 38 % too fast on the CPU and on
  the GPU alike. Measured: a coarse 24 × 32 × 24 channel (WALE, 20 time units of statistics, CPU) gave a bulk velocity of 29.65 u_τ with the bounded
  scheme (+69 % over the DNS's 17.54, the near-wall cycle broken) and 19.25 (+9.8 %) with plain central differencing; a 32 × 48 × 32 channel gave 17.78 (+1.3 %) with it, and the full-size 48 × 64 × 48 channel on a 4070 Ti (64-bit, 25 time units of statistics) gave 17.07 (−2.7 %), the mean velocity within 4.1 % and the shear stress within 3.5 % from y⁺ 15 to 300, the streamwise fluctuations 11 to 20 % high and the wall-normal ones 14 to 28 % low in the buffer layer (the case `fv-les-channel-retau395` is now partial, not not-validated); and the new exact test
  `fv/tests/les_translating_vortex.rs` (a two-dimensional Taylor–Green vortex of 8 cells per wavelength, at rest and carried along at ten times its own
  speed) keeps 0.972 and 0.972 of the exact energy with central differencing and 0.815 and 0.131 with the bounded scheme. `scale_resolving::convection`
  gives `Convection::Central` for LES (CPU, GPU and the free-surface solver; the device kernels were already there); SAS keeps the bounded central scheme
  and DES its blend, whose central part still uses the bounded weight (open, written under the limitations of `docs/models/les-des.md`). **Runs of an LES
  change**, and plain central differencing does not dissipate by itself: on a grid too coarse for the model the energy piles up at the cut-off. On the 32³
  box of `fv-les-decaying-isotropic` (decaying turbulence of Comte-Bellot and Corrsin) the shells next to the cut-off hold 1.5 to 2.7 times the measured
  energy, the resolved energy decays about 15 % too fast between the stations, and the bounds of the case were moved out (shells 1–3 from 10 % to 40 %, 1–8
  from 15 % to 30 %, all shells from 20 % to 35 %, the decay from 6 % to 25 %), with the numbers of both schemes in its README. At 64³ WALE piles up less
  but still holds 1.1 to 1.8 times the measured energy next to its cut-off and decays 23 % too fast, and Smagorinsky (C_s 0.17) is within 22 % in every shell and
  decays 14 % too fast; the status stays partial.
  The fingerprints of the LES runs in `local_viscosity_unchanged`, `turbulence_zoo_case` and `vof_turbulence_unchanged` were taken again (the others,
  SAS, DES and the RANS models among them, kept theirs); the case file has no setting for the scheme (a model's property), and
  `flow.settings.convection` takes any of them in the Rust API. See [LES and DES](docs/models/les-des.md).

### Fixed
- **`gpu_les_bench --constant 0` did not switch the subgrid model off.** The case layer drops a constant of 0 and the model keeps its own (C_w 0.325),
  so a run meant to show the convection scheme alone still had the model's dissipation. The option now stops with a message unless the constant is above
  0 (1e-6 leaves the scheme alone), and the header of the run prints the convection scheme that the model selects.
- **The polyhedral mesher makes cells where parts touch along a line or at a point.** It stopped there ("touch along a line"). The
  tetrahedra round a point of such a surface fall into pieces that share only the point or an edge, and the dual now makes a cell for
  each piece (`polyhedral::split_cells`; the first keeps the point's number), a dual face between the cells of every ring or chain of
  tetrahedra round an edge, and wall polygons that follow the chain of tetrahedra the cell is made of, not the sheet. Two balls that touch
  at a point, two boxes that touch along an edge and a box standing on an edge of the floor get closed polyhedra (`mesh/tests/cut_meshers.rs`).
- **The smoothing of the tetrahedra that become polyhedra takes them by their centroids.** The optimiser's change below took the centre
  of every cell from the mesh's own rule, which puts a flat tetrahedron's centre where its faces' centres are, while a polyhedral mesh has
  its points at the tetrahedra's centroids: on the Rudolph part (no layers, 215 311 cells) the polyhedral mesh went from 5 cells above 70°
  (73.9° at the worst) to 53 (88.5°). `optimise::improve_with(.., TetCentre::Centroid)`, used by the polyhedral mesher only, gives 2 (71.2°);
  `improve`, the tetrahedral mesher and the layers keep the mesh's rule.
- **The mesh optimiser no longer makes a layered mesh worse.** The pass that straightens the worst faces after the prism
  layers (and the tetrahedral mesher's smoothing) worked out each cell's centre and volume with a pyramid formula of its
  own, while the mesh itself has taken the centre of a thin cell where its faces are, and its exact volume, since the layer
  work of #31. What the pass improved was not the mesh the flow solver sees, and over thin warped layers it left that mesh
  worse than it found it. Found by the PC check of the KCS hull (coarse grid, 7 layers, `kcs --mesh-only`): after the
  optimiser 556 cells above 70° and 87.6° at the worst, against 2 and 73.1° before #31. The pass now takes every cell
  from the mesh's own rule (`geom::cell_centre_volume`, one rule for both), and makes each trial face once instead of
  over and over. On the Rudolph part and the sleigh with 7 layers (first layer 1.2 mm, ratio 1.3, up to 89°): 655 cells
  above 70° and skewness 19.5 after the layers; after the old pass 12 278 cells, 114° and skewness 22.3 (195 s); after
  the new one 198 cells, 82.5° and skewness 3.9 (16 s). With 14 layers of 33 µm and ratio 1.46: 1 130 cells and skewness
  30.4 after the layers; after the old pass 25 844, 96° and 60.8 (608 s); after the new one 596, 84.4° and 4.0 (38 s).
  Tests in `mesh/src/optimise.rs`: the optimiser's cell centres and volumes are the mesh's, bit for bit, on thin
  tapered layers where the pyramids are wrong; what `improve` reports is what the mesh it returns has.
- **Meshes of polyhedra and tetrahedra no longer diverge or swing in the flow solver.** Three rules in `FvSolver::new`, found by
  running the Re 100 sphere on the new meshers (`api/tests/mesher_sphere_fv.rs`); numerics you set yourself still win. (1) *No
  extra pressure pass on polyhedra.* The sphere diverged within 8 iterations on the polyhedral mesher's mesh although its worst
  face was only 57° off orthogonal: the second pressure solve of an iteration made the explicit non-orthogonal correction outgrow
  the orthogonal part, at the thin wall cells next to tall ones. A run on a mesh with more than 8 faces to a cell on average
  (`FvMesh::faces_per_cell`) now takes no extra pressure pass when "Mesh correction passes" is automatic (the outer iterations
  converge the correction; the limited correction holds it too); started from uniform flow in time the same sphere diverged
  within 6 steps, at a step of 20 s and of 5 s, and runs without the pass. (2) *Pressure relaxation 0.7 in a steady run on
  polyhedra or tetrahedra* (SIMPLEC's 1.0 before): at 1.0 the iteration sits on the edge of stability there. The sphere on a
  coarse polyhedral mesh (root cell 1.4 m, 36 k cells, worst face 61°; the root cells 1.2, 1.3, 1.45, 1.5, 1.6 and 2.0 ran)
  diverged within 70 iterations, with first-order convection too, and on tetrahedra (191 k cells) a disturbance from the inlet
  grew to 32 times the free stream before it died away; at 0.9 and below both converge. The drag's path is the same to four
  digits at 1.0, 0.8 and 0.5 on the meshes that converge at all (the pressure follows the velocity, which the momentum
  relaxation sets the pace of), so the answer and the iterations it takes stay. A run in time keeps 1.0. (3) *Tetrahedra keep
  the convection gradient limited for the whole run*, steady or in time. Released from the limiter after the robust start, a
  disturbance grew upstream of the sphere at the edge of the refinement after about 300 iterations (3 U at 450 and rising, the
  drag falling 3 % with it; in time after about 130 steps), where the limited run holds for 700 iterations and settles; polyhedra
  and hexahedra ran 700 iterations and 300 steps without the limiter. The steady run now ends on C_D 1.137 on 87 k polyhedra
  and 1.143 on 184 k tetrahedra (they take about 400 iterations to settle), against the literature's 1.087 (the mesh and the domain's blockage account for part of the
  difference). Hexahedral meshes run as before. Not changed here: the trimmed mesh without prism layers
  (`controls.no_prism_layers`) diverges at a pressure relaxation of 1.0 the same way at Re 100 (within 30 iterations on 36 k
  cells) and converges at 0.8; its automatic value stays 1.0 until the steady validation cases have been run with the change
  (set "Pressure under-relaxation" to 0.8 for such a run).
- **Prince and Blanch's coalescence efficiency in the population balance was the square root of what the paper gives.** The efficiency of two
  bubbles meeting in turbulence is exp(−t/τ), t the time the liquid film between them needs to drain and τ the time they stay in contact
  (Prince & Blanch 1990; the model's documentation always said so); the code took exp(−√(t/τ)). A pair of 4 mm bubbles at
  1 W/kg merged 19 % less often than published, and pairs that need longer to drain than they stay in contact merged more often, up to
  four times at a ratio of 3. Runs with the default coalescence kernel (`prince_blanch`) change; the constant kernels, the break-up and
  every other model do not, and no validated case depends on it (the pipe bubble-size case is not run yet). A new test
  (`eulerian_pb_efficiency`) checks the pair rate of eight (dissipation rate, bubble size, scale, factor, film) cases against the formulas
  written out, to 1e-6, and that it can tell the two forms apart. The device solver's kernel had copied the old form and has the fix too.
- **A wall the snapping left right at the angle limit got no prism layers.** The sleigh alone, meshed
  by itself, got no layers at all (an hour of retries, then "NO PRISM LAYERS"): one core face stood at
  69.9997° after snapping, and the tail of the push of a stack thinned to a 128th of its height moved it
  to 70.12°, which no thinning of the wall cures. A push under 0.3 % of the length of the edge it moves
  along is now dropped, so the core stays where it was. The sleigh alone gets its layers (158 of 39 127
  wall faces stay bare, no cell above 70°); the Rudolph and sleigh demo is unchanged.
- **The automated mesher grows prism layers on a snapped wall where it used to give up.** On the
  Rudolph and sleigh demo (10 m/s, y⁺ 1, 14 layers) it made no layers at all ("NO PRISM LAYERS");
  it now makes all 14 on 99 % of the wall faces, and on a Mach 3.5 variant (a first layer of
  0.4 µm, 20 layers) on 99 % where 53 % had layers before. It adds no cell above 70°
  non-orthogonality and warns how many wall faces stay bare. Causes, each found by measuring the
  mesh: the centre of a thin prism over a warped wall face was computed from one plane per face and
  landed behind the face, and even the volume centroid of such a cell lies far off the surface
  (a cell thinner than a tenth of its width now has its centre at the middle of its faces and,
  with a warped face, its volume from the triangles of that face; thick cells and the thin cells
  of structured meshes keep what they had); a stepped wall snapped onto a shallow surface had sliver
  faces that layers cannot stand on (the snapped wall points now slide along the surface until the
  faces are even); and a few failing faces made the whole stack thinner or dropped it (the stacks
  are now thinned only at the wall faces whose prisms would fold or leave a cell above 70°, down to
  a 128th of their height, and only a face that still fails there goes bare; the growth direction
  at a sharp edge turns toward the middle of the surrounding normals; parts of the wall that touch
  along an edge get points of their own). The snapping also puts wall points on the part's sharp
  edges and corners, so an edge is a ridge of the wall and not a chamfer (`FC_FEATURE_ANGLE=0`
  turns it off). The wall faces that stay bare sit at knife-sharp wedges and on overlapping or
  skewed parts of the surface, where no prism of any thickness stands. The mesh's checks now count
  the wall faces whose stack is under half the planned thickness, not the thinnest point. See
  [the user guide](docs/user-guide.md#meshes-for-the-finite-volume-solver).

## [0.11.1] – 2026-12-18

### Fixed
- **Start-page examples open at Draft fidelity.** The ball and the wing opened with 64 cells across the part (about 34 million cells,
  "Custom" fidelity, hours on a PC without a strong GPU) under a card that said "Ready to run". They now open at the Draft level (16 cells across the
  part, 2 flow-throughs; a few minutes), and their card says so and how to get the finer picture. A test in `start_examples` opens each and checks the level and a cell count under 3 million.
- **Linux and macOS packages hold the examples and the documentation.** The tar.gz, the AppImage and the macOS tar.gz had only the programs, so Studio's
  start page showed no examples; they now ship `examples/` and `documentation/` where Studio looks (new search paths for an AppImage and a macOS app), and
  a README.txt for Linux and one for macOS (`scripts/package-unix-extras.sh`).
- The sphere example reads its STL in centimetres, so Studio no longer asks for its unit first; the Windows README.txt and WHATS_NEW.txt point at the start page's example cards.
### Fixed (Studio)
- An internal error now shows a message box before Studio closes, and says where the crash file is.
- Help: first steps, website and questions (GitHub Discussions) added; Render test moved to Tools.
- A case that was never saved writes its results to Documents/FluidCraft/Untitled/out, not to the folder Studio was started from.
- The Best practice, User guide and Report a problem windows open below the ribbon.
- The scenes a case has prepared are listed in the Next box, one click opens them.
- The ribbon tab "View" is called "Scene"; "Gases and density: constant density" shows as a normal row; File > New case starts at the first set-up tab; the New case dialog says what it does not offer.
- **Importing a Fluent, CGNS, STAR-CCM+ or binary Gmsh mesh** now says what the file is and what to do, instead of "no $MeshFormat section". An STL import counts open and non-manifold edges and reports them in the import result and Studio's import dialog ("Surface is closed" / "Surface has N open edges: the mesher may leak"). The dialog lists the supported formats, and the OBJ message says to export STL or 3MF. New page `docs/known-limits.md`.

### Added
- **`fluidcraft-mcp --toolset core`** lists about 35 tools for the basic loop instead of more than 300, for agent clients with a tool limit; `command_call {command, params}` reaches every other command and `command_search {query}` finds one. `fluidcraft-mcp --version` prints the version.
- **Plots are found by a unique prefix or their only report's name** (`plot_render {name: "Drag coefficient"}` finds "Drag coefficient monitor").
- **Full viscous stress at the free surface (option, off by default).** The free-surface solver's momentum
  equation takes the viscous force as ∇·(μ∇u) and leaves out ∇·(μ(∇u)ᵀ), which is zero where μ is uniform but, where μ jumps at the
  interface, is half of the normal viscous stress that damps a wave: a small standing wave on a viscous liquid decayed
  36.6 % too slowly at 32 cells per wavelength (−2.2 % at 16, −47.1 % at 64). The option "Full viscous stress at the interface" (case field
  `full_viscous_stress`, command `full_viscous_stress.set`, Studio: Physics > Phases, glossary entry, case check
  `physics.full_viscous_stress_unused`, advisor rule `bp.vof_viscous_damping.wave` for waves with a wave Reynolds number ω/(νk²) of 1000 or
  less) adds the term explicitly from the faces between cells of different viscosity
  (`fluidcraft_fv::vof::inter::Settings::full_viscous_stress`): decay rate −2.2 % and frequency +0.17 % at 32 cells per wavelength
  (−14.3 % at 64, −9.2 % with the velocity-pressure coupling converged, +31 % at 16 where the boundary layer is not resolved); validation case
  `vof-standing-wave-viscous-decay` is now *partial* (the agreement at 32 cells is helped by the interface-capturing scheme's own damping, about 14 % of the exact
  rate for that wave; the term alone falls about 16 % short there and 23 % at 64 cells, why is not found). A first explicit cell-centred form overshot (+28.9 %) because of wide gradients across the jump of μ.
  Off, every run is bit for bit what it was; on, the run is refused by the GPU solver by name and goes to the CPU. See
  [docs/models/free-surface-viscous-stress.md](docs/models/free-surface-viscous-stress.md).
- **Scale-resolving turbulence runs on the GPU path.** Built with the `gpu` feature, the finite-volume
  solver now takes the LES channel and the SST-based DES cases to the graphics card, as it does k-ω
  SST: periodic pairs of a translation (with the drive by a fixed pressure gradient), the LES
  models WALE and Smagorinsky, the bounded central convection of momentum, and SST-DES, SST-DDES
  and SST-IDDES with the hybrid convection, in single-phase runs and under a free surface (with the
  low-dissipation convection of the interface solver). The time statistics are gathered from the
  device's fields by the CPU's own code (`GpuSimple::add_statistics`). What the device does not
  have is refused by name and the run stays on the CPU: the dynamic Smagorinsky model (its test
  filter), DES on Spalart–Allmaras, SST-SAS, rotational pairs and mesh interfaces, drives that hold
  the bulk velocity, LES and interface damping under a free surface. The CPU's results are
  unchanged. On a software Vulkan device with 64-bit numbers the device agrees with the CPU to
  1e-11 or better after five steps of the quick LES channel and the DES channel, and to 1e-9 on the
  closed sloshing box (tests `gpu_les`, `gpu_des`); the speed on a real card is measured with
  `cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench`. See
  [docs/models/les-des.md](docs/models/les-des.md).
- **Non-Newtonian fluids run on the GPU path.** Built with the `gpu` feature, the finite-volume solver now takes a
  fluid whose viscosity follows the shear rate to the graphics card, laminar and with k-ω SST (all wall
  treatments), SST-DES, -DDES, -IDDES, WALE and Smagorinsky: each outer iteration the card computes the strain rate
  from its own velocity gradients, the viscosity of each cell from any of the seven laws (with the yield-stress
  regularisation, the bounds and the relaxation in the logarithm), the viscosity of each face and of each no-slip
  wall as the CPU does, and the force (∇u)ᵀ·∇ν; the turbulence models take the viscosity of each cell and wall
  face there too. What stays on the CPU is named by the run (a viscosity or other property that follows the
  temperature, which needs the energy equation, and the test switch that holds the turbulence model at the
  reference viscosity). The CPU's results are unchanged, bit for bit. On a software Vulkan device with 64-bit
  numbers the card's iterations equal the CPU's to 1e-11 (laminar channels and cavities) and 1e-13 to 1e-10
  (turbulence models), and the validation channels `fv-power-law-channel` and `fv-bingham-channel` run to
  convergence on the card to the same errors as on the CPU (velocity 0.92 %, 0.47 % and 0.31 %, pressure
  gradient +0.33 %, +0.24 % and −0.68 %); tests in `fv/tests/gpu_non_newtonian.rs`. See
  [docs/models/non-newtonian.md](docs/models/non-newtonian.md) and
  [docs/models/turbulence-local-viscosity.md](docs/models/turbulence-local-viscosity.md).
- **The density-based (compressible) solver runs in time.** Set the physics to transient (or pick
  "transient" in Solver > Time, the solver menu, `physics_set {time: transient}` or
  `solver_set {method: fv_density, time: transient}`): each time step advances the flow by the
  physics' time step, time-accurate (SSP-RK3), sub-cycled at the largest stable step of the explicit
  scheme. Without a time step of yours the run takes the stable one. Restart files carry the time.
  Before, the run was refused with "steady flow only".

### Fixed
- **Advisor, first impressions.** A new default lattice case is no longer flagged orange "against best practice": at the
  Draft level the note that the quick solver's forces are indicative, not validated, is a tip in calm words, with a one-click
  "Switch to the finite-volume solver" (a finer lattice stays a warning). The "Before you run" window no longer shows that
  warning twice. An imported volume mesh no longer gets the false "sides in no boundary" warning. A finite-volume wall y+ a
  little past the log layer on the all-y+ treatment (median up to 100) is a tip, not a warning. One new tip,
  `bp.physics.unvalidated_models`, names the models in use that VALIDATION.md lists as not validated yet. The advice list puts
  warnings before tips, and the "split it into surfaces" tip is filed under Mesh.
- **Clearer messages.** A diverged lattice run says what to do (a finer Fidelity level, a lower speed, or the finite-volume
  solver) and offers the switch as a fix; opening a case from a newer version says where to get the update; a part
  read at a scale that is no unit says where to click to pick its unit.
- **The command line rejects an unknown option** (`fluidcraft tunnel part.stl --cell 64` no longer runs the default grid in silence): `error: unknown option --cell`, exit code 2. `fluidcraft --help` starts with example commands.
- **`fluidcraft-mcp` names an unknown option** before its usage, and `--connect` with a port where no Studio listens says so in plain words. **`fluidcraft-studio --version` and `--help`** print and exit without a window; with no display Studio says so plainly.
- **Documentation.** A first-run tutorial that needs no file of your own (`docs/tutorials/00-first-run.md`), a FAQ (`docs/faq.md`),
  a "What you need" table with a memory rule of thumb, and downloads for Linux and macOS on the README and the web site. The texts
  now say that the finite-volume solver runs on the CPU in the packages, and count the validation cases by status.

## [0.11.0] – 2026-12-17

### Added
- **Best-practice advisor in plain words.** Every one of the 247 rules now has a short everyday-language
  explanation that is shown first; the technical message, reason and source sit under "Technical
  detail". The advisor window opens with a "Start here" box (the one most important thing, with its fix
  button) and a one-line introduction to each category. `advice.list` gives `plain` and `main_problem`,
  `advice.rules` gives `plain` per rule.
- **The Windows programs are code-signed.** The Release workflow signs `fluidcraft.exe`,
  `fluidcraft-studio.exe`, `fluidcraft-mcp.exe` and the other programs of the Windows package with
  Azure Artifact Signing and a trusted timestamp; the publisher is ASSISTANCE SYSTEMS AS. SmartScreen
  builds its trust in a file from the downloads it sees, so it can still warn about a new file for
  a while. Version 0.10.0 was not signed. The setup is in
  [packaging/README.md](packaging/README.md#code-signing-windows).
- **The turbulence models take each cell's own molecular viscosity.** Where the viscosity varies
  from cell to cell (a temperature law, a non-Newtonian law, or a gas whose density varies), every
  turbulence model and the wall treatment now use the cell's ν = μ/ρ (and each wall face's) instead
  of the reference state's single value: SST and the k-ω family, Spalart–Allmaras, the k-ε family,
  elliptic-blending k-ε, EARSM, Reynolds stress, γ and γ-Re_θ, LES damping and DES shielding. Inlet
  turbulence takes the inlet's own viscosity. Water heated at a wall now lowers the turbulent wall
  friction by a factor 0.751, as Petukhov's correction gives (0.794 with the reference viscosity),
  and a shear-thinning fluid's friction moves from far below to near Dodge & Metzner's correlation.
  Free-surface runs with heat now take each phase's μ(T), k(T) and c_p(T) laws. Runs in which
  nothing varies the viscosity are bit for bit unchanged; turbulent runs with a variable-density
  gas change slightly. See
  [docs/models/turbulence-local-viscosity.md](docs/models/turbulence-local-viscosity.md).
- **Free-surface runs use the turbulence model the physics picks, and DES, LES and SAS run with a
  free surface.** A free-surface run from a case (Studio, MCP or a case file) now runs the physics'
  turbulence model: before, the case path never switched the model on, so such runs were laminar
  whatever the physics said (the free-fall lifeboat template's k-ω SST included; the KCS example
  and the packaged reference cases set their model themselves and are not affected). A case-driven
  SST run gives the same bits as the same run with the model switched on by hand. New with a free
  surface: DES, DDES and IDDES on SST and Spalart–Allmaras, LES (WALE, Smagorinsky) and SST-SAS,
  with low-dissipation momentum convection away from the surface (bounded central for LES and SAS,
  the hybrid blend for DES) and the bounded upwind-biased scheme where the surface cuts a cell
  (0.01 < α < 0.99); optional *interface damping* of turbulence (an ω source at the interface,
  factor B = 10 by default, STAR-CCM+ and Fluent's turbulence damping) for the SST family; QCR and
  Kato–Launder production; and time statistics (mean and rms velocity, mean pressure, mean and rms
  water fraction) that survive a restart. Models the free-surface solver does not take (Reynolds
  stress, EARSM, elliptic blending, transition) are now a case error instead of a silent laminar
  run. Command `free_surface_turbulence.set` (interface damping); Studio rows on the turbulence
  panel; advisor rules `bp.vof_scale.courant` and `bp.vof_damping.stratified`. See
  [docs/models/free-surface-des.md](docs/models/free-surface-des.md).
- **Eulerian multiphase: bubble size classes, heat between the phases and gas that expands.** The
  dispersed phase can carry *bubble size classes* (a population balance with 10 classes by default,
  d/4 to 4d, sharing the phase's velocity): turbulent break-up (Luo & Svendsen 1996) and
  coalescence (Prince & Blanch 1990) move volume between classes with Kumar & Ramkrishna's fixed
  pivot, so the gas volume is kept to round-off, and each cell's Sauter mean diameter drives drag,
  lift, virtual mass, turbulent dispersion, wall lubrication and bubble-induced turbulence. *Heat
  transfer between the phases* gives each phase its own temperature, exchanged with the
  Ranz–Marshall Nusselt number (or a constant one), with wall and inlet temperatures. *Gas
  expansion* makes the dispersed gas an ideal gas at the local pressure, so bubbles grow as they
  rise (deep subsea releases), with the gas mass conserved. In tests a closed box keeps its gas
  volume to 1e-12 while coalescence grows d32 from 3.07 to 5.43 mm, heated particles relax with the
  exact Ranz–Marshall time constant, and a 20 m column's gas flux grows with height within 3 % of
  Boyle's law. Commands `eulerian.population`, `eulerian.heat`, `eulerian.expansion`; Studio rows
  on the Eulerian node and per-phase temperature and bubble size on inlets; fields *Sauter mean
  diameter*, *Interfacial area density*, *Density* and *Temperature* of each phase, *Interphase
  heat transfer*; advisor rules `bp.eulerian.single_size_bubbles`, `bp.eulerian.gas_expansion`,
  `bp.eulerian.coarse_classes`. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **Dynamic mooring lines (lumped mass), clump weights and buoys.** A mooring line can now be
  *Dynamic (lumped mass)*: the line is split into segments with lumped masses, tension-only axial
  spring–dampers, Morison drag and added mass in the water (normal and tangential coefficients,
  chain and wire defaults with their sources), seabed contact with smoothed Coulomb friction, and
  the water's velocity from the waves and a current. It is integrated with RK4 at its own stable
  step inside each coupling iteration, starts from the quasi-static catenary and settles before the
  flow starts, keeps its state in restart files, and computes snap loads instead of flagging them.
  Clump weights and buoys sit along a dynamic line. In tests its static shape is within 0.1 % of
  the elastic catenary, a taut string vibrates at 0.7919 Hz against the exact 0.7906 Hz, and the
  OC4 DeepCwind surge decay period is 87.4 s (87.1 s quasi-static). mooring.csv gains a tension
  rise rate per dynamic line at the end. Commands `body.mooring_make_dynamic`,
  `body.mooring_clump_add`, `body.mooring_clump_remove`; Studio rows, a clump panel and a plot of
  the starting line shapes; checks `mooring.dynamic_*` and advisor rules `bp.mooring.dynamic_*`.
  See [docs/models/mooring.md](docs/models/mooring.md).
- **A finite-element solid for fluid–structure interaction (large deflection).** A new structural
  model, *Solid (finite elements)*, next to the beam, modal model and spring mount: a block of
  27-node hexahedra (Q2, which does not lock in bending) in a total Lagrangian formulation with St.
  Venant–Kirchhoff or compressible neo-Hookean material, solved by Newton's method with an energy
  line search on a skyline LDLᵀ factorisation; load stepping for steady coupling and generalized-α
  time stepping (ρ∞ = 1 by default, energy-conserving) for transient coupling; clamped sides, plane
  strain for 2-D cases, gravity, Rayleigh damping, the lowest natural frequencies at rest, the flag
  tip as the monitor point and an exact restart. Wet faces take the fluid's loads through the
  solid's shape functions (or the nearest node). Turek & Hron's flag (CSM1) deflects (−7.08, −65.5)
  mm on 16 × 2 elements and (−7.17, −66.00) mm on 32 × 4 against the benchmark's (−7.188, −66.10)
  mm; CSM2 and CSM3 agree as closely, and a cantilever follows the elastica within 0.3 %. Case key
  `{"model": "solid", ...}` through `fsi.add`/`fsi.set`; Studio *Solid (finite elements, large
  deflection)* in the FSI menu; set-up checks `fsi.solid_*` and advisor rules
  `bp.fsi.low_density_ratio` (IQN-ILS for light structures) and `bp.fsi.solid_incompressible`.
  Turek & Hron's FSI2 and FSI3 no longer need an external solver. See
  [docs/models/fsi.md](docs/models/fsi.md).
- **Settings in one place.** File > Settings…, Tools > Settings…, the cog at the top right or
  Ctrl+, open one window with a page per kind and a search line: Appearance (theme, description
  strip, Output panel), 3D views and mouse (mouse style, layout, linked cameras), Units and
  Keyboard. Tools > Units…, Tools > Options… and Help > Keyboard shortcuts open it at their page.
- **Examples on the start page.** "Try an example" shows a card with a picture for each folder
  under `examples\` next to the program that holds an `example.txt` (title on the first line, a
  one-line description on the second). Clicking one opens a copy in `Documents\FluidCraft
  examples`, so the run's results go somewhere writable and your changes are kept. The Windows
  package carries three: Santa and Rudolph at Mach 3.5, the wake of a ball (the new
  `start_examples` example generates it and the next), and the tip vortices of a 3 m wing at 10°.
  Each has scenes set up: streamlines, a Q-criterion isosurface, a plane through the flow.
- **Report a problem.** Help > Report a problem builds a bug report you can read, copy, save or
  open as a prefilled GitHub issue. If Studio crashes, the crash is saved on your computer and
  offered the next time Studio starts. Nothing is sent by itself; home folder and user name are
  replaced by `~` and `<user>`.
- **Scenes like STAR-CCM+.** Scalar, Vector, Streamline and Mesh scenes: the part and the field are
  picked in the scene's panel, and ready-made views are in a submenu. Dragging a derived part onto
  a scene adds a displayer for it; dragging it onto the Scenes folder makes a new scene. In the
  scene editor, a Parts list has a tick for each wall and derived part, and each ticked part has
  its own displayer.
- **Smooth geometry for isosurfaces.** An isosurface, or a derived part's isosurface (a vortex
  surface, for example), can be drawn smoothed (Taubin smoothing; the boundary stays fixed).
- **The advisor looks at how forces are reported per part.** It notices a part that is one surface
  (`bp.reports.split_parts`), which cannot give a force per surface, and a load report that takes
  the whole body only (`bp.reports.per_surface`). Tutorial 1,
  [a car in the wind tunnel and the drag on each part](docs/tutorials/01-car-drag-per-part.md),
  walks through it.
- **Time stepping on the GPU (experimental).** `GpuSimple` now takes a `Simple` case with
  `start_transient` and steps it on the device as `Simple::step` does: Euler or BDF2, outer
  iterations to a residual tolerance, `set_dt`, `begin_step` and `end_step`, the old and old-old
  levels of the velocity, the face fluxes and (with k-ω SST) k and ω as device buffers, the time
  term in the momentum and turbulence matrices, the transient Rhie–Chow correction of the flux of
  HbyA with the old fluxes, and the Courant number of the step's report as a reduction on the
  device. An outer iteration costs the host what a steady one does (5 submissions and 5 waits on a
  laminar cavity), a step one submission more; the k and ω equations are now solved side by side in
  one submission (a turbulent iteration went from 9.3 submissions and 7.3 waits to 7.0 and 6.7).
  `GpuSimple::to_host` and `load` carry the old levels, fluxes and time, so a run goes from the
  device to the CPU and back, or from the CPU to the device at any step. Boundary values that follow
  time (`follow_time`) and moving meshes are still refused by name (`Simple::gpu_blockers`). The
  steps, reports and fields of a lid-driven cavity from rest (2D and 3D), a channel, the DFG
  cylinder on its coarse mesh and a turbulent flat plate and half channel agree with the CPU's to
  1e-8 in 64-bit numbers (1e-3 in 32-bit; every linear solve taken to the same tight tolerance), an
  impulsively started Couette flow follows its series solution (BDF2 within 1.2e-4, Euler within
  4.4e-3) and the two schemes converge at their orders (1.0 and 2.3). Checked on a software
  Vulkan device; speed is not yet measured on a real GPU. Example:
  `gpu_simple_bench --transient --steps 5 --dt 0.05`.
- **Free-surface (VOF) phase-fraction transport on the GPU (experimental).** `GpuAlpha` (feature `gpu`
  of `fluidcraft-fv`) is `vof::alpha` on the device: `advance`, `advance_substeps` and
  `advance_divergent` (the HRIC, CICSAM or upwind face value, Zalesak's flux limiter that keeps α in
  [0, 1] and the water volume conserved to round-off, the CPU's sub-cycling and its `AlphaStats`), the
  cell and the free-surface Courant numbers (two-pass reductions, one scalar read back), the cells at
  the free surface, and `GpuMixture` for the mixture density and viscosity (and the mass flux) from α.
  The flux is a face array and α a `GpuField` on the device. The number of sub-steps is decided on the
  device from the Courant number and every sub-step does nothing when it is not needed, so a flow
  step's whole sub-cycle is one submission and one read-back (of the statistics), and a caller with its
  own plan appends the transport to it (`plan_advance`) without any. Checked against the CPU on
  hexahedra, graded and skewed hexahedra, tetrahedra, polyhedra and triangles with Zalesak's slotted
  disk, Rider and Kothe's single vortex and a translating step with inflow, 20 to 24 steps with
  sub-stepping: 1e-12 in 64-bit numbers, 1e-4 in 32-bit; checked on a software Vulkan device, speed is not
  yet measured on a real GPU. Not on the device: the multi-fluid transport and the Lee and cavitation
  mass-transfer sources around α. Example: `gpu_alpha_bench`.
- **Level gravity flux of the free-surface step on the GPU (experimental).** `GpuLevelGravity` (feature
  `gpu` of `fluidcraft-fv`) is the CPU's `TwoPhase::level_gravity_flux` on the device, the part of the
  VOF step that was a hot spot of large meshes (`cut_level`, `cell_points`): for every cell at the
  free surface the local level of the horizontal plane that holds the water of the cell and of its
  neighbours above and below (regula falsi with the Illinois step on the water volume, every cell
  clipped exactly by the plane, on hexahedra, tetrahedra, prisms and polyhedra), then the gravity
  flux of the two cells' hydrostatic potentials on every face. Two kernels (one thread per cell
  with the cut cells gathered into the first threads of each workgroup, one thread per face, no
  atomics), encoded into the caller's command encoder or appended to a plan: no submission and no
  read-back of its own. A cell whose group has more than 32 distinct cells is refused by naming
  it. Checked against the CPU on flat, tilted, curved and slotted surfaces and noisy fields over
  uniform, graded, skewed and rotated hexahedra, tetrahedra, polyhedra and prisms, with gravity
  along an axis and tilted: 3e-15 of the largest face flux in 64-bit numbers and 5e-7 in 32-bit
  numbers; a flat surface gives every cut cell its plane's height (1e-14 of a cell height) and
  the balanced flux of that plane. Checked on a software Vulkan device; speed is not yet measured on
  a real GPU. `TwoPhase::level_gravity_flux` is public. Example: `gpu_levelgrav_bench`.
- **Two-phase free-surface time step on the GPU (experimental).** `GpuTwoPhase` (feature `gpu` of
  `fluidcraft-fv`) is `TwoPhase::step` on the device: the α transport with the BDF2-extrapolated flux, the
  mixture, the conservative momentum equations with Euler or variable-step BDF2, the optional momentum predictor,
  the PISO pressure correctors on p_rgh (CG with the multigrid cycle on the device, non-orthogonal correctors,
  atmosphere and hydrostatic-outlet patches), outer iterations with relaxation and the k-ω SST model. A time
  step is one submission and one read-back for α and one or two per pressure solve (the assembly and the
  correction share the solve's submissions); the state goes from the CPU to the device and back at any step
  (`load`, `to_host`, with BDF2's previous level and the mass-error monitor). What the device does not have is
  refused by name (`TwoPhase::gpu_blockers`): a moving mesh, overset, cavitation, heat, more than two fluids,
  zones, surface tension, rotation, forcing zones, wave inlets, other turbulence models, and level
  gravity until its device module is wired in (`GravityFlux`). `Settings::corrector_rel_tol` and
  `predictor_rel_tol` are the 0.01 the CPU step had built in (same defaults), so two implementations can be
  compared at one tight tolerance. Checked against the CPU step by step on a software Vulkan device: still
  water, the hydrostatic column, a hydrostatic outlet with slip walls, dam breaks (Euler, BDF2, a changing step,
  predictor, correctors, outer iterations, α sub-steps), distorted hexahedra and polyhedra, standing waves, a
  channel with an inlet level, a 3D dam break and the SST model on a flat plate and under a free surface: 1e-10
  and better in 64-bit numbers, 1e-3 in 32-bit (a few percent in the air of surface cells in violent flows);
  speed is not yet measured on a real GPU. Example: `gpu_twophase_bench`.
- **A towing-tank run on the GPU (experimental).** `GpuTwoPhase` now has what the `kcs` example asks of the
  solver every step: damping zones (the CPU's implicit sink toward a target velocity) and a frame acceleration in
  the momentum equations, `set_patch_velocity` (the inlet ramp, a queued write of the patch's face values),
  `set_damping_target` and `set_frame_acceleration`, and the numbers a step loop reads: the Courant numbers of the
  next step (`courant`), `stable_dt`, `auto_alpha_substeps`, the maximum speed, `mass_error` and `water_volume`, and
  the force on named wall patches, pressure and viscous parts (`set_force_patches`, `wall_force_parts`; the CPU's
  `wall_tractions` on the device, summed by two reduction kernels). The force and the Courant numbers are computed
  inside the step's submissions and come back with the solver's scalars that the step reads anyway: they cost no
  submission and no read-back of their own. `to_host` is needed only to write files. `kcs --fixed --gpu` (or
  `--gpu-f32`) runs the free-surface hull case with every step on the device and prints the CPU run's history; a
  case the device cannot take falls back to the CPU with the list `gpu_blockers()` gives. Checked against the CPU
  step by step on a software Vulkan device in a small tank with a submerged body, an inlet ramp, damping zones
  and level gravity, on hexahedra, polyhedra and prism layers, Euler and BDF2, with and without the SST model
  (fields, report, hull force and Courant numbers: 1e-9 and better in 64-bit numbers; the SST turbulence
  fields differ by up to 3e-6 relative on thin prism layers). The example also ran end to end on a synthetic
  hull of 146 000 cells on the software device (6 steps, `--gpu` and `--gpu-f32`, a restart and a `--resume`): C_T
  and C_F agree with the CPU run's to 6e-5 in 64-bit numbers. The speed on a real GPU is not yet measured, and the
  KCS hull file itself was not run on the device.
- **Where the time of the GPU's pressure solve goes, and two optional ways to cut dispatches (experimental).** The example
  `gpu_amg_profile` times each kernel of one AMG-PCG iteration (64-bit and mixed-precision solves, a box with a
  coefficient jump or a KCS-like octree mesh with prism layers): dispatches, time and the model's bytes per kernel and level,
  the sum against the whole iteration replayed, the cost of an empty dispatch, on the GPU's timestamp queries where the
  adapter has them (`GpuContext::new_profiling`). Two new settings of `AmgSettings`, both off by default and ignored by the CPU:
  `smoother = Smoother::Chebyshev { degree, ratio, fuse_prolong }` smooths the levels above the fused coarse part with a Chebyshev
  polynomial of degree 1 to 4 in `D⁻¹A` (one dispatch a degree, no colours: `2 d + 2` dispatches a level, 3 for degree 1, against
  `2 c + 2` for `c` colours of Gauss–Seidel), and `fuse_convert` puts the mixed solve's conversion up, the copy of the old `z` and the
  flexible CG's dot products into one kernel (two dispatches and a vector copy fewer, the same numbers). Both reach the 64-bit
  tolerance and the same answer to 1e-10 as the default on the pressure matrices of the tests; the iterations, dispatches and model's bytes
  of an iteration are in the `gpu` module's documentation (a 1.73 M cell box: Chebyshev 1 takes 24 dispatches an iteration against 67
  and 1.16 times the iterations). Counted on a software Vulkan device (`gpu_smoother`) and timed on an RTX 4070 Ti (Mesa dzn): on a KCS-like mesh of 1.2 M cells the mixed solve with Chebyshev 1 and `fuse_convert` takes 321 ms against 572 ms with Gauss–Seidel (22 against 104 dispatches an iteration, 126 against 120 iterations); on the KCS coarse grid (1.72 M cells, hull locked, `kcs --gpu --gpu-mixed`) a step is 323 ms with Chebyshev 2 and `fuse_convert` (`KCS_GPU_SMOOTHER=cheb2 KCS_GPU_FUSE_CONVERT=1`) against 408 ms with Gauss–Seidel; the cycle's other settings of `kcs` (`KCS_GPU_MAX_COARSE`, `KCS_GPU_CYCLE`) did not help there (a coarsest level of 512 and the W cycle were slower).
- **Mixed-precision pressure solve on the GPU (experimental).** `DeviceMethod::PcgAmgMixed` (feature `gpu` of
  `fluidcraft-fv`) solves a pressure matrix on the device by CG in 64-bit numbers (matrix, solution, residual,
  recurrences and stopping rule as before) preconditioned by the multigrid cycle in 32-bit numbers, on a 32-bit copy of the
  matrix and a 32-bit hierarchy that reuse the device, the mesh buffers and the structure logic of `PcgAmg`; the
  residual is scaled by its norm on the way into the cycle, so the units of the equation do not matter, and the CG is the
  flexible one. The solves reach the 64-bit tolerances (1e-12 and tighter) and agree with the 64-bit cycle's to 1e-10, in
  the same number of iterations within a few (at most 1.14 times, on 800:1 free-surface matrices), with the same
  submissions and read-backs per solve, step and iteration. The hierarchy takes 0.54 to 0.76 of the memory of the
  64-bit one (0.65 to 0.95 with the 32-bit copy of the matrix) and the model of the bytes a cycle moves is 0.6 of the
  64-bit cycle's; three dispatches per iteration are added for the conversions and the flexible recurrence. It is chosen
  with `GpuTwoPhaseOptions::pressure` and `GpuSimpleOptions::pressure` (`DeviceMethod::amg(true)`), `--mixed` of
  `gpu_solve_bench`, `gpu_twophase_bench` and `gpu_simple_bench`, and `--gpu-mixed` of the `kcs` example (the `--gpu` run
  with the 32-bit cycle; `--mixed` there is still the CPU's); the default stays the 64-bit cycle. Checked against the CPU and
  the 64-bit cycle on a software Vulkan device (`gpu_mixed`, and the dam break, standing wave, channel, level-gravity and
  cavity tests of `gpu_twophase` and `gpu_simple` in their 64-bit tolerances) and, end to end, by six steps of `kcs --fixed
  --gpu` and `--gpu-mixed` on a synthetic box hull with the coarse grid (1.72 M cells; C_T of the sixth step differs by
  2e-4, the pressure iterations per step are the same within one). Whether it is faster than the 64-bit cycle on a real
  GPU is not yet measured, and the KCS hull itself was not run with it.
- **Fewer bytes in the non-pressure phases of the GPU two-phase step (experimental).** `GpuTwoPhase` counted and cut the
  assembly of its step outside the pressure solves. `gpu::kernel_stats()` gives the dispatches of every kernel name and a
  byte model (`FvDevice::traffic`); `gpu_twophase_bench --kernels` prints them by phase with a table of the kernels
  (replay time and rate against the model, `--reps`), and `--case kcs` makes a mesh of the towing-tank pattern (octree,
  prism layers, SST, level gravity). On that pattern at 38 011 cells the plans of a step went from 308 to 255 dispatches
  and from 1369 to 1105 MiB of modelled traffic (the tank with SST: 274 to 221 and 325 to 256 MiB; the 3D tank without a
  model: 165 to 151 and 219 to 203 MiB): the device keeps the inverse of every cell's least-squares matrix
  (`FvDevice::lsq_kept`, on in 64-bit numbers; `refresh_geometry` makes it again for a changed mesh) instead of making it
  in each of 19 gradients; the turbulence model's second gradient is made only for the cells with a boundary face; the
  pressure matrix's coefficients are assembled once per outer iteration instead of for each of its 6 solves; the source of
  k and ω that the boundary faces make is made without two matrices; the force reconstruction keeps its inverse. The
  answers are the CPU's to the existing tests' tolerances and the bench's difference from the CPU is unchanged (7.3e-9
  on the pattern, 1.9e-8 on the tank with SST). The submissions per step, the multigrid solves' two reads each
  and the heavy level-gravity kernel are not changed. Checked on a software Vulkan device; on the RTX 4070 Ti the KCS coarse grid step went from 511 to 408 ms
  (same C_T to 0.2 %).

### Changed
- **Free-surface runs from a case run the physics' turbulence model.** Before, the case path left the
  model off, so free-surface runs from Studio, MCP and case files were laminar even with k-ω SST
  chosen (the free-fall lifeboat template); they now run the model and give different results.
  A model the free-surface solver does not take is a case error. See
  [docs/models/free-surface-des.md](docs/models/free-surface-des.md).
- **Turbulent runs whose gas density varies (gas mixtures, reacting flow) change slightly**: the
  turbulence models take each cell's μ/ρ instead of the reference viscosity. See
  [docs/models/turbulence-local-viscosity.md](docs/models/turbulence-local-viscosity.md).
- **The tree shows the physics models a case runs.** Phases, time, turbulence, gravity and initial
  conditions always; heat, particles, gases, films and the rest once they are on.
  "+ Turn on a model" under them lists those that are off. A model with a problem, the selected one
  and every model while the tree filter is on still show.
- The "Next:" box above the tree shows the first clause of a long message, the whole message on
  hover, and a click on it selects the node it is about.
- The tree and the properties stop at a share of the window, so a long line in a panel no longer
  squeezes the 3D view. Solver folds are named *Numerics*, *Linear solvers (expert)* and
  *Multigrid (expert)*. The Solve tab says "Step runs N". Render test moved to Help; Create HTML
  report is in File only.
- The free-fall lifeboat template is no longer offered in the New case dialog or on the start page.
  It is still there for `template.apply`, agents and case files made from it.
- **The tree hides empty optional folders.** Solids, Bodies, Panels, Frames, FSI, Far-field noise,
  Plots, Field functions, Derived parts, Parameters, Tables and a region's Physics zones and
  Periodic pairs stay out of the tree while they are empty; "+ Add to the set-up" lists them.
- **Mesh section:** cells too small for their edges to be drawn are drawn as dark areas instead of
  being left out.
- **The mesher retries failed prism layers with fewer layers.** When no thickness of the full stack
  made valid cells, the layer step gave up and left the wall without layers, with only a quiet
  warning. It now retries with two thirds of the layers, down to 2, keeps the layers only where
  they add no bad cells, and warns in capitals when nothing fits.

### Fixed
- A case just opened (or a new empty case) showed as unsaved, because Studio filled in its
  automatic precision after opening it; it also left a recovery file behind.
- Debug builds showed a red "internal: a panel changed the case without a command" line on the
  start page.
- **Continue says why a refined lattice cannot be continued.** A refined lattice run saves no
  restart files, so Continue (`run.resume`) and the ribbon button fell back on the newest restart
  file of an earlier run, which is for another grid, and failed with "the checkpoint does not fit
  this case". A refined case now gets a clear message and a greyed button.

## [0.10.0] – 2026-12-14 (first public alpha)

### Added
- **Finite-volume linear solvers on the GPU (experimental).** The `gpu` feature of
  `fluidcraft-fv` puts the LDU matrix and its Krylov solvers on a wgpu device: a matrix product by
  gather over each cell's faces (no atomics), dot products by two-pass reductions, and
  CG and BiCGStab whose scalars and stopping rule live on the device, in 32- or 64-bit numbers
  (64-bit where the device has `SHADER_F64`). CG takes the Jacobi preconditioner or the
  aggregation multigrid cycle: the hierarchy is the CPU's (set-up, caching and Galerkin sums stay
  on the CPU), and the V, W or F cycle (multicolour Gauss–Seidel sweeps, restriction by summing
  over aggregates, prolongation, a dense coarsest solve) runs on the device in the same command
  buffer as the iterations, with no read-back between levels; its iteration counts are the CPU
  AMG-PCG's and its answers agree to 1e-10 in 64-bit numbers (about 1e-6 in 32). Hierarchy levels
  and meshes larger than one storage binding are cut into chunks. `solve::SymSolver::Gpu` makes
  `solve::pcg` use it (AMG from `AmgSettings::auto_min_cells` unknowns, Jacobi below) and fall
  back to the CPU on any error or without a device; `Auto` never picks it. Checked against the
  CPU solvers on a software Vulkan device; speed is not yet measured on a real GPU.
  Example: `gpu_solve_bench`.
- **Finite-volume operators and scalar transport on the GPU (experimental).** The same `gpu`
  feature now also assembles the equations on the device: `FvDevice` has the cell gradients (least
  squares, Green–Gauss, Barth–Jespersen and the limited gradient), linear face interpolation and
  face fluxes, the divergence, the Laplacian with the non-orthogonal correction and its face
  fluxes (`laplacian_flux`), the convection matrix for every `Convection` scheme (upwind, central,
  bounded central, linear-upwind, limited linear, hybrid), and the time (Euler, BDF2), source and
  relaxation terms. Fields (`GpuField`), boundary conditions (fixed value, zero gradient, fixed
  gradient, empty), the geometry and the matrix (`DeviceMatrix`) stay on the device between
  kernels. A face kernel writes each face's own entries and a per-cell gather adds the shares of
  a cell's faces in increasing face order (no float atomics), with the CPU's arithmetic;
  `Work::solve_device` solves a device matrix with PCG or BiCGStab without a host round trip.
  `Transport` is a scalar transport equation, steady or transient, that runs entirely on the
  device and reads back only the solver's convergence scalars. The tests (`gpu_ops`) compare every
  operator and a 20-step transient with the CPU on a structured, a graded and skewed, a
  tetrahedral and a polyhedral mesh, to 1e-10 in 64-bit and 1e-4 in 32-bit numbers. Not on the
  device: periodic, rotational and non-conformal faces (refused with an error) and the
  moving-mesh time term. Checked on a software Vulkan device; speed is not yet measured on a real GPU.
  Example: `gpu_transport_bench`.
- **SIMPLEC flow iteration on the GPU (experimental).** `GpuSimple` (feature `gpu` of
  `fluidcraft-fv`) takes a steady, incompressible `Simple` case and iterates it on the
  device: the momentum matrices (convection with any scheme and the limited gradient, diffusion
  with the non-orthogonal correction, under-relaxation, the pressure gradient), BiCGStab for
  each component, HbyA and the SIMPLEC coefficient, the face flux with the gradient-corrected
  Rhie–Chow interpolation, the pressure equation with its correctors, the corrected flux and
  velocity, and the continuity residual (a two-pass sum on the device). Velocity, pressure and
  flux stay on the device; an iteration reads back only the solvers' convergence scalars and the
  residuals. Inlet profiles, no-slip and moving walls, pressure outlets, symmetry planes, empty
  patches and zero-gradient boundaries are on the device; a case with anything else (moving
  walls that follow the mesh, total-pressure inlets, flow splits, backflow prevention, a
  transient run, a turbulence model other than k-ω SST, scalars, buoyancy, sources, overset constraints, non-Newtonian
  viscosity, variable density, periodic faces, ...) is refused with an error that names it
  (`Simple::gpu_blockers`), and runs on the CPU. The pressure equation is solved by the
  aggregation multigrid on matrices that are *made on the device*: the structure (aggregation,
  colouring, sum lists) comes from a read-back copy of the first matrix with the CPU's set-up and
  its rule for building it again, and kernels fill the values of every level each solve
  (`DeviceMethod::PcgAmg`, `FvDevice::solve`). In 64-bit numbers the iteration histories and
  fields agree with the CPU's iteration to about 1e-10 when both take their linear solves to the
  same tolerance (1e-3 in 32-bit), on cavities in 2D and 3D, channels of hexahedra, polyhedra,
  prisms and distorted cells, a duct with symmetry planes and a backward-facing step, and both
  reach the same steady state. Checked on a software Vulkan device; speed is not yet measured
  on a real GPU. Example: `gpu_simple_bench`.
- **Fewer round trips in the GPU's finite-volume solvers (experimental).** A SIMPLEC iteration on
  the device (`GpuSimple`) took 39 submissions and 14 waits for the host on a 12³ cavity, and a
  CG iteration with the multigrid cycle 21 dispatches (62 on 20³); it is now 5 submissions and 5
  waits and 9 (15) dispatches, with the same answers (`gpu_latency`, and the existing GPU tests
  unchanged). The scalar steps of CG and BiCGStab are fused into the reductions' last passes
  (bit for bit the same numbers; 14 dispatches an iteration became 8, 25 became 14); the coarse
  levels of the multigrid cycle (up to 2048 unknowns, `Fuse`) run as the steps of one dispatch of
  one workgroup; the start of a solve (initial residual, converged at the start?) is decided on
  the device, in the submission of the first block of iterations, whose length is predicted from
  the solve before; the three momentum solves, the assembly of their matrices and the work after
  them go in one submission with one read-back (`FvDevice::solve_with`). The V cycle is now the
  GPU's default with a coarsest level of 128 unknowns (`AmgSettings::gpu()`; it takes more
  iterations than W but fewer dispatches in all but the smallest meshes; W and F stay selectable,
  the CPU's default is unchanged). `gpu::stats()` counts submissions, waits, passes, dispatches
  and buffer writes of a thread; `gpu_simple_bench` and `gpu_solve_bench` take `--unfused` to
  show the counts without the fusions. Not done: the coarsest matrix's inverse on the device (one
  wait per pressure solve) and a precomputed inverse for the least-squares gradient. Checked on a
  software Vulkan device; speed on a real GPU is not yet measured.
- **k-ω SST on the GPU (experimental).** `GpuSimple` now takes a `Simple` case with the k-ω SST
  model (`enable_sst`, `enable_turbulence`) and runs the turbulence on the device too:
  `GpuTurbulence` has the velocity gradients and strain, the wall state of every wall face (friction
  velocity from the sublayer or Spalding's law, y+, the wall viscosity), the near-wall values of ω
  and k, the blending functions and cross diffusion, the limited production, the k and ω equations
  (device convection and Laplacian operators, the CPU's source linearisation, under-relaxation, the
  cells next to walls frozen at their ω) solved by BiCGStab, the eddy viscosity, and the `ν + ν_t`
  of the next iteration's momentum faces. The three wall treatments (low-y+, all-y+, wall
  functions) are on the device, with the inlet and wall values of k and ω of the case; the wall
  distance is the CPU's, uploaded once. A 64-bit shader has no `exp`, `log` or `tanh`, so the
  kernels carry their own. The residuals of `iterate` include k and ω. Other models (Spalart–Allmaras,
  the k-ε family, Wilcox k-ω, LES, EARSM, Reynolds stress), SST's transition, DES and SAS variants,
  the curvature correction, QCR and rough walls are refused by name (`Simple::gpu_blockers`).
  Turbulent flat plates (low-y+, all-y+, wall functions), a half channel in 3D and the
  backward-facing step iterate like the CPU to 1e-10 in 64-bit numbers (a few 1e-3 in 32-bit on
  boundary layer meshes) and reach the same steady state; the CPU's turbulence solves can be taken
  to a tight tolerance for such comparisons (`turbulence::with_transport_controls`). Checked on a
  software Vulkan device; speed is not yet measured on a real GPU. Example:
  `gpu_simple_bench --case sst-plate`.
- **Atmospheric wind in the lattice Boltzmann solver.** An inlet's wind profile (`boundary.wind`)
  now gives the log law on the inlet and in the starting field, on the CPU and the GPU; before,
  the whole inlet took the speed at the reference height. A profile whose speed high up would
  take the lattice too fast lowers the lattice speed, and the time step with it. The profile
  holds over a long way in: there is no damping layer at a wind inlet (its viscosity put the wind
  near the ground a third off), and a rough or slip ground under the wind takes no friction off
  it. A smooth no-slip ground still slows it, and the advisor offers the roughness.
- **Buildings from map data.** `geometry.import_buildings` makes an OpenStreetMap area (an
  Overpass `out geom` reply or GeoJSON, fetched by you) into building solids: heights from the
  tags, courtyards as holes, building parts for their outlines, a crop rectangle, and a wind
  direction that turns the model so the wind runs along +X. The lattice Boltzmann solver runs
  them, also where they overlap. See `docs/parts.md`. OpenStreetMap data is © OpenStreetMap
  contributors (ODbL).
- **The DEM cases are run, with numbers.** Single impacts match Hertz within 0.01 % and a 3D silo
  of 55 000 spheres drains with Beverloo constants inside the literature's range (both *partial*);
  the angle of repose still waits for the paper's data; and the fluidised bed is **not validated**:
  it fluidises at 3.0 times Ergun's velocity, mostly because the flow equations carry no volume
  fraction.
  See Limitations in `docs/models/dem.md`.
- **Three reference projects you can open in Studio and run.** `examples/reference-cases/` holds
  plane Poiseuille flow, the lid-driven cavity at Re 100 and the DFG cylinder at Re 20 (2D-1) as
  complete finite-volume projects: the case file, the mesh, the inlet data, the reports, plots and
  field scenes, and the comparison profile where there is one (`tables/reference.csv`), in one
  folder with a README and an `expected.csv` of acceptance values. **File > Open case**, then
  **Run**: no CAD import, mesh generator or GPU is needed, and each run stops at the residual
  limit. `cargo test --release -p fluidcraft-api --test reference_projects` copies each project,
  opens and runs it through the command layer Studio uses, and checks its reports against
  `expected.csv`. The Windows package has the three folders under `examples\reference-cases\`,
  with their guide as `PROJECTS.md`.
- **The Windows quick tests return an exit status and can run unattended.** `tests\Quick test
  (CPU).bat` and `Quick test (GPU).bat` end with exit status 0 when every run passed and 1 when
  one failed, also when `fluidcraft.exe` is missing, so a script can check the package. A run that
  crashed (a negative exit code, such as an access violation) counts as failed, and a failed run
  is no longer hidden by a later one that passes. `--no-pause` leaves out the final "press any
  key" wait; the details are in `tests\quick-test.log`.
- **Scene starters for the Mach number and schlieren.** With the density-based solver, **New scene >
  Field scene** offers a section coloured by the Mach number and a schlieren section (the density
  gradient in grey, where shocks and expansion fans show as bright lines), placed through the part
  like the velocity section. Other solvers do not offer them, as they have no such fields.
- **The MCP server guides an AI agent through best practice.** Its instructions now put the
  best-practice advisor into the typical workflow: `advice_list` after the setup and before
  `run_start` (apply each fix or ask the person; accept a deliberate deviation only with
  `advice_accept` and a reason), and again after the run for its checks (residuals, settled forces,
  wall y+); then tell the person where the case stands on the validity ladder and what the next
  step is, and say plainly when a result is outside what FluidCraft has validated. Three MCP
  prompts, which clients show as slash commands (Claude Code: `/mcp__fluidcraft__wind_tunnel`),
  carry this out. `wind_tunnel` (`part`, the path to an STL, 3MF or STEP file; optional `speed` in
  m/s and `fluid`) sets up a wind-tunnel case, checks it with the advisor, explains each choice
  and each piece of advice, runs coarse first, reads the forces and says how far the result can be
  trusted.
  `check_case` reviews the open case and applies fixes only when you agree. `explain_results` reads
  the reports and plots and the run checks, and explains the results and their limits. See
  [AI agents (MCP)](docs/user-guide.md#ai-agents-mcp).
- **The MCP server's tool list is small enough for clients that put every tool definition in the
  model's context.** The full list of 310 tools was about 1 059 000 characters (roughly 265 000
  tokens, at about 4 characters per token), most of it the definitions of nested objects that the
  schema of every tool repeats (`physics_add` alone was about 128 000). A client that loads every
  tool at the start of a conversation could not fit it in many models' context. `tools/list` now
  carries compact input schemas, about 279 000 characters in all (about 110 000 of them
  descriptions): every parameter keeps its name, type, description and default, short choices keep
  their values, and a big object is shown as an object with no properties and
  `Full schema: tool_schema {tool: "…"}` at the end of its description. The new tool
  `tool_schema {tool}` gives the full JSON Schema of one tool, with its `$defs`, headless and with
  `--connect`, and the server's instructions send an agent there before it fills in such a parameter.
  `fluidcraft-mcp --full-schemas` sends the full schemas in the list as before, and `--tools` still
  prints them. See [AI agents (MCP)](docs/user-guide.md#ai-agents-mcp).
- **A guide for AI agents, a comparison with other CFD programs, and a new website.**
  `docs/ai-agents.md` says how to connect Claude Code, Claude Desktop, Codex, Cursor, VS Code and
  other MCP clients to `fluidcraft-mcp`, what a first session looks like, and how an agent uses the
  advisor's ladder to follow best practice. `docs/comparison.md` sets FluidCraft beside OpenFOAM,
  SimScale, Ansys Fluent and Simcenter STAR-CCM+, with sources, including where the others are
  stronger. `cargo xtask docs` writes both as pages of the documentation
  (`ai-agents.html`, `comparison.html`), with links in the navigation and on the start page, and
  links to either Markdown file from other pages go to its page. `site/index.html`, the page on
  fluidcraft.io, now leads with the agent and the advisor, and has the features, the comparison,
  the validation table and how FluidCraft was built.
- **Prism layers under a free surface (finite-volume solver).** On a mesh with rough cells the
  two-phase solver limits the velocity gradient its convection extrapolates with
  (`Settings::gradient_limiter`: `Auto`, `Always` or `Off`; `Auto` limits on rough meshes only),
  because the unlimited extrapolation overshoots in thin prism cells. The layer builder pushes the
  core mesh back over 3 cells (`FC_LAYER_PUSH`) to make room for the stack, and leaves the wall
  faces whose prisms fold, and wall edges shared by more than two wall faces, without layers
  instead of dropping all layers (`LayerReport::unlayered_faces`; `LayerSpec::max_lean_deg` can
  also retract leaning prisms: the automated mesh keeps it at 90, so it retracts none). A new pass,
  `fluidcraft_mesh::optimise`, moves points of the worst cells after the layers to lower the worst
  non-orthogonality; the `kcs` example runs it. The KCS hull case is not validated yet.
- **The command line tells you how to use it.** `fluidcraft --help` (also `-h` and `help`) prints the
  usage on stdout and exits 0; with no arguments it prints the usage on stderr and exits 2; with an
  unknown command, a `validate` without a known case, a `mesh` without a known subcommand or a
  command without its file, it says what is wrong (`error: unknown command "x"`) followed by the
  usage, on stderr, and exits 2. The usage now says what the tool is, which commands
  take `--gpu`, `--cumulant` and `--double` and what each device rule is (`--gpu` forces the GPU; `run`
  and `study` take the GPU from the case's `[solver]` when the build has it), that `run` and `study` run
  lattice Boltzmann cases only, and the exit codes (0 done, 1 the work failed, 2 wrong usage; a
  study exits 0 when at least one design point ran, and records the ones that failed in the status
  column of `study.csv`).
- **Alpha sub-stepping for free-surface runs (finite-volume solver).** The water surface can move in N bounded,
  conservative sub-steps of one flow step (`Settings::alpha_substeps`, or automatically up to
  `max_alpha_substeps` in the physics' adaptive time stepping): the flow Courant number then sets the
  time step and the free-surface Courant limit applies per sub-step, with the mass flux of the
  momentum equation taken as the mean over the sub-steps. Default 1 changes nothing. The `kcs`
  example takes `--alpha-substeps N|auto` and `--max-courant`. After the idea of the implicit
  multi-step VOF of STAR-CCM+ (Siemens blog, "VOF simulation speed-up with implicit multistep").
- **Best-practice advice on the Courant number.** Before a transient finite-volume run the advisor
  estimates the Courant number of a time step you fixed (fastest speed times time step over the
  smallest cell of the planned mesh) and warns above 1 (above 0.5 at a free surface, where the
  volume fraction's transport is explicit), and warns when you raised the largest Courant number of
  adaptive time steps above what one or two inner iterations a step tolerate; fixes hand the time
  step back to FluidCraft or lower the limit. After a run it says where the Courant number was
  largest (position, share of cells above 1) and, for a run that failed with a high Courant number,
  names it as the likely cause and offers to halve the time step and Courant limit. A free-surface
  run also shows its Courant number at the surface (status bar, `run.status`
  `interface_courant`).
- **Faster runs on CPUs with performance and efficiency cores.** Automatic CPU threads now mean one thread per performance core, pinned to it (the solver is memory-bandwidth bound: KCS 1.65 M cells on a 24-core desktop processor 17.7 s/step against 23 s with all threads); other CPUs use all cores as before. `FLUIDCRAFT_ALL_CORES=1` or `RAYON_NUM_THREADS` switches it off; the KCS and wedge examples do the same, and the KCS reference case runs with `--mixed`.
- **Reference cases to run yourself (Windows package).** `examples\reference-cases\` holds ten
  published benchmarks, each in a folder with .bat files and a README (what it is, the reference
  value, rough runtime): the KCS hull in a towing tank (Tokyo 2015 Case 2.1; the hull IGES is
  downloaded by the user), the 3D TalTech wedge drop, the dam break, the 2D wedge drop test, the
  flat plate, the backward-facing step, the lid-driven cavity, the DFG cylinder at Re 20 and
  100, the heated cavity and the T3A transition plate. They run the `kcs` and `taltech_wedge`
  examples and the finite-volume test programs, which print the comparison and end with "test
  result: ok". The tests that read data files at run time (DFG mesh, TalTech drops) fall back
  to the file of the same name in the working folder.
- **Material properties that follow the temperature, and the transport of gas mixtures
  (finite-volume solver).** A material's density, viscosity, conductivity and specific heat can
  each take a method: constant, Sutherland's law, a power law, kinetic theory (Chapman–Enskog
  viscosity, Eucken conductivity), a constant Prandtl number, NASA polynomials for c_p, a reference
  correlation (air: Lemmon & Jacobsen 2004; water: Kell 1975, IAPWS 2008 and 2011; water vapour),
  or #224's polynomial and table; each published method names its source and the temperatures it
  holds for. The pressure-based solver takes μ(T) into the momentum equation and the wall shear,
  λ(T) into the energy equation and the thermal wall laws, and c_p(T) with an enthalpy-conserving
  correction, at every outer iteration, steady or transient; fields *Dynamic viscosity*, *Thermal
  conductivity*, *Specific heat (local)* and *Prandtl number*. Gas mixtures get their viscosity by
  Wilke's rule, their conductivity by Mathur, Tondon & Saxena and c_p from each gas, with
  mixture-averaged diffusion from kinetic theory (or one Lewis or Schmidt number) and the enthalpy
  that diffusion carries (`species.transport`); the one-step methane flame now runs at 0.15 to 0.19
  m/s instead of 0.085 (measured about 0.37). The material library has 8 temperature-dependent
  entries (air, water, water vapour, nitrogen, oxygen, carbon dioxide, methane, hydrogen). Studio's
  material panel picks a method for each property and shows its source; set-up checks with fixes
  and advisor rules `bp.properties.constant_over_range`, `bp.properties.law_range`,
  `bp.species.single_lewis_hydrogen` and `bp.reactions.constant_transport`. Runs without methods
  are unchanged bit for bit; the turbulence models still use the laminar viscosity at the reference
  temperature. See [docs/models/material-properties.md](docs/models/material-properties.md).
- **Liquid wall films: heat, evaporation and icing (finite-volume solver).** A liquid film can now
  carry its own temperature, moved with the film and conducted in series to the wall (held
  temperature, heat flux or adiabatic) and to the gas with the wall treatment's heat transfer
  coefficient; droplets and edge feeds bring their heat, and the heat budget closes to round-off.
  *Film evaporation* evaporates or condenses the film by the Chilton–Colburn analogy with its
  latent heat; with water vapour (H2O) in a gas mixture a transient run is two-way (the gas gains
  what the film loses), otherwise the air's humidity is set and a run note says so. *Film icing*
  freezes the film by Messinger's (1953) balance per wall face with the ice's conduction into the
  wall (Myers 2001): glaze at the freezing point with runback, rime below it, melting on a warm
  wall, with kinetic heating, and sea spray whose brine lowers the freezing point and is partly
  trapped in the ice (the salt kept). A steady run gives the ice after an icing time from the
  settled rate. Fields *Film surface temperature*, *Film evaporation rate*, *Ice thickness*, *Ice
  mass per area* and *Freezing fraction*, run notes with each wall's film heat and the heat budget,
  commands `film.heat`, `film.evaporation` and `film.icing`, rows on the Studio *Liquid film* node,
  set-up checks with fixes and advisor rules `bp.film.icing_no_water` and `bp.film.ice_thickness`.
  Ice does not change the mesh yet. See [docs/models/film-icing.md](docs/models/film-icing.md).
- **Eulerian multiphase: the two-fluid model (finite-volume solver).** A continuous fluid and a
  dispersed phase (bubbles of a gas, drops of a material, or solid particles of a given density,
  with a diameter), each with its own volume fraction and velocity and one shared pressure, for
  bubble columns, gas plumes from subsea leaks, aeration, slurries and settling beds (STAR-CCM+
  "Eulerian Multiphase", Fluent "Eulerian"). The transient solver moves the volume fractions
  conservatively (each phase's volume kept to round-off, 0 ≤ α ≤ 1 without clipping), couples drag
  and virtual mass by partial elimination and solves an α-weighted pressure equation. Interphase
  forces are picked from the phase kinds and say why, or set by hand: drag (Schiller–Naumann,
  Ishii–Zuber, Tomiyama, Wen–Yu, Gidaspow), lift (Tomiyama 2002, with its sign change for large
  bubbles), virtual mass, turbulent dispersion (Burns, Lopez de Bertodano), wall lubrication
  (Antal) and bubble-induced turbulence (Sato); the continuous phase uses k-ε or k-ω SST. Inlets
  set each phase's fraction and velocity, and a *degassing* top lets the gas out of a bubble
  column. Fields *Volume fraction*, *Velocity* of each phase, *Slip velocity*, *Interphase drag
  force*; run notes with gas hold-up and each phase's mass balance; commands `eulerian.set`,
  `eulerian.phase`, `eulerian.interaction` and `boundary.eulerian`; a Studio *Eulerian multiphase*
  node; set-up checks with fixes and advisor rules `bp.eulerian.*`. One dispersed phase of one
  size, constant densities, no heat yet. See
  [docs/models/eulerian-multiphase.md](docs/models/eulerian-multiphase.md).
- **A surface dragged onto a boundary is refused while it is in a boundary of another region**: the no-drop hint names the region and boundary. The tree's keys (arrows, Home, End, Enter, F2, Delete, Ctrl+C, Ctrl+V, Ctrl+D) are in the keymap with their places and now have a test.
- **Right-click a number > Given as: Number, Expression or Table (time).** A velocity inlet's speed and a temperature wall's temperature of the finite-volume solver can follow a table of the case (Tools > Tables) with a time column and a value column, linear between rows and held at the ends; a run in time takes the value of the time each step ends at, a steady run the value at time 0 (the case check says so). The number's place shows the table and its two columns, with Number to stop following it. A number that cannot follow a table shows the entry greyed with the reason. `boundary.table {region, name, quantity, table}`, and `boundary.set` / `boundary.thermal` take `{"table": {...}}` in place of the number; an expression and a table replace one another.
- **Profiles from tables**: a velocity inlet's velocity (`boundary.profile` with a `table`), a wall's temperature (`boundary.temperature_profile`) and an inlet's turbulence (`boundary.turbulence_profile`: the intensity, or k and omega or epsilon) can come from the X, Y, Z and value columns of a file table or an extracted table (an outlet's velocities mapped onto an inlet), with the profile's Nearest or Inverse-distance method; a missing column or a table without rows is refused with the reason.
- **The user guide's table of what each node can do** is made from the menus, and a test fails when it differs.
- **Setup objects duplicate right after the original and can move, like the case's own.** `setup.duplicate {kind, name, region?}` puts the copy next to the original, named "<name> copy"; `setup.move {kind, name, region?, by}` moves a material, physics, region, boundary, zone, body or any other setup object in its list. The tree's Duplicate (Ctrl+D) uses them, and a setup **part** and a **region** can be duplicated now (a copied boundary or region starts with no surfaces); Move earlier and Move later are in the menu of every setup node.
- **File > Import settings from a case…** brings physics, materials, boundaries, mesh settings, the solver, stopping criteria, reports, plots, scenes and derived parts from another case file into the open one, matched by name, with check boxes for the folders and a preview ("Inlet -> Inlet", "Hull -> no match, skipped"). One undo step. `case.import_settings {path, include, match}` and `case.import_settings_preview`.
- **Paste values (Ctrl+Shift+V, right-click > Paste values)** puts the settings of a copied object onto the selected object or objects of the same kind and leaves names, surfaces, parts and links alone, as one undo step. It is greyed with the reason when the copy is of another kind. `clipboard.paste_values {clip, onto: [paths]}`.
- **A field function has a Name row in its properties panel**, and its expression and unit are changed through `object.patch`, like any other object.
- **`object.patch {kind, name, path, value}`** changes one setting of a mesh, stopping criterion, report, plot, scene, field function, derived part or table by its JSON pointer in what `object.get` gives (`changes` for several settings as one step). It is checked as `object.set` checks the whole object, takes a unit ("2 min") or an expression of parameters ("${U_inf} * 2", which the number then follows) where a number's unit is known, and refuses a wrong pointer with the reason. Stopping criteria, reports, plots, scenes, derived parts, field functions and tables can be changed while a run goes; a mesh waits until it stops.
- **Right-click a physics > Models…** opens one window with every model group (phases, time, turbulence, wall treatment, gravity, density): the chosen model, the other choices greyed with their reason and automatic ones marked auto. Time, turbulence, wall treatment and gravity are picked there (`physics.set`); phases and density are changed in the physics' properties. Agents: `physics.choices`.
- **Freeze equations**: untick Solve on the solver's Flow, Turbulence or Energy to leave that equation unsolved while the others go on, e.g. converge the heat on a frozen flow (velocity and pressure stay bit for bit as they were). `value.set` on `solvers/solver`, field `frozen`; at least one equation stays solved. A case with nothing frozen runs exactly as before.
- **Job queue rows do more**: Tools > Jobs has Show log (the job's output in a window, kept as the job runs), Run again (the same case and settings as a new job), Earlier and Later for queued jobs and a Threads column. Agents: `job.log {id, lines}`, `job.move {id, position}`, `job.rerun {id}`; `job.list` gives each queued job's `position`.
- **The HTML report has a Run section**: the mesh (cells and its check), the numerics with each value marked yours or automatic, iterations or time steps, total and per-iteration wall time, peak memory ("not measured" when the case has no system report for it), what ended the run (stopping criterion, stopped by hand or diverged) and how many orders of magnitude each residual fell. English and Norwegian.
- **Record and play macros from Tools > Macro.** Start recording, Pause/Resume and Stop and save… write the commands you did (a `.fcj` file, one command per line with a `#` comment saying what each did, the paused stretches left out); Play… and Recent macros (ten) run one a few lines per frame, with "Playing line 12 of 40" and Cancel in the status bar, a red Recording chip with Stop while recording, a Macro filter in the Output window that lists recorded lines as they are added, and a failing line that stops the play with its line and reason and Continue or Stop. Agents: `journal.save` takes `since`, `paused` and `comments`, `journal.get` gives `last_seq`.
- Plots can be left out of the HTML report like scenes: the Create HTML report window lists them with check boxes (a plot's `in_report`, on by default, kept with the case only when off). The report also draws the case's histogram plots now, and a reopened case reports its plots and residuals from its newest stored run.
- **Histogram plot** (Plots > New plot > Histogram, or `plot.add {type: "histogram", field, parts, bins, min, max, weighting, cumulative, run, step}`): how a field's values spread, sorted into bins and drawn as steps. Taken on regions and box, sphere, cylinder or threshold derived parts it sorts their cells (weighted by count or volume), on boundaries, mesh surfaces and derived surfaces their faces (count, area or mass flow); it reads the flow as it is or a saved step of a run, and `plot.data` gives the bins (edges, weights, what fell outside the range). Cumulative adds the bins up. Old case files open as they were.
- **Plots of reports take a sampling, a running mean and a line for each surface.** *Sample every* N samples or so many seconds and *Start at* a step or time (`sampling` of the plot, `object.set`); *Show running mean* draws each report's mean over a window as a dashed line in its colour (`show_mean`); *Show each surface* adds a line for each surface of a report with *Per surface*. A long run's curves keep about 2000 points, the lowest and highest of each stretch (Studio kept 8000). The Report values table lists the surfaces under their report with each share in %.
- **The residual plot's panel ticks its equations** (`equations` of the plot, all when left out) and its label lists the ones drawn; the run keeps all of them.
- **More built-in fields:** *Total pressure coefficient*, *Skin friction coefficient* (X, Y, Z and magnitude, in the cells next to the walls of finite-volume runs, from a new cell field *Wall shear stress*), *Distance from X axis*, *Y axis* and *Z axis*, and *Step number*; each with a plain description in the field lists.
- **More kinds of report** (finite-volume solver; the lattice gives the total force and the system reports only, and says so). *Probe* takes any field, a built-in, a derived one or a field function, in any unit, at a point or on a point derived part (*Follows part*); more than 8 probes work (the old 8 slots stay for old cases), and *Probe set from file…* (New report > Point probe, or `report.probe_set {name, path, field?}`) makes one probe per row of an x, y, z file as one undo step. *Volume* reports (New report > Volume; volume average, mass average, volume or mass integral, minimum, maximum, volume, mass) over regions and box, sphere, cylinder or threshold derived parts, each cell counted once. Force and moment reports take a *Part of the force* (total, pressure or shear), and *Centre of pressure* (New report > Centre of pressure) gives where on a plane X, Y or Z the force acts. *Per surface* gives a value for each surface under the report ("Drag force: Hull/Deck"), which tables, plots and runs list beside the total. *System* reports (New report > System) record the cell count, the time of a step, the elapsed time, the memory and the million cell updates per second. Commands `report.add` (kinds `volume`, `centre_of_pressure`, `system`, `probe` with `field` and `at_part`; fields `part` and `per_surface`) and `report.probe_set`. Old case files open as they were.
- **Part surfaces can be renamed, split and combined** (Geometry > Parts > a part > Surfaces; right-click a surface): *Rename* (F2), *Split by angle…* (89 degrees to start with, with a *Preview* that counts the pieces), *Split apart* (the pieces that touch no other) and *Combine with*. They are kept on the part and replayed when its file is imported again, and boundaries, bodies, reports, panels, noise sources and mesh surface controls on the surface follow. Commands `part.surface.rename`, `part.surface.split`, `part.surface.combine`, `part.surface.preview`. The case's one STL part becomes a part of its own on the first of them.
- **Feature angle and feature curves of a part** (automatic 30 degrees, with the usual Reset): `part.feature_angle` sets it, `part.feature_curves` lists the sharp edges and open edges as lines. Pick a part in the tree and its feature curves are drawn in the Geometry view; pick a surface and it is drawn see-through. *Split by angle* can take the part's feature angle.
- **Material library.** The Materials folder's right-click *Add from library…* opens a search
  box over about twenty fluids (air at 0, 15, 20, 25 and 40 °C, water at 4, 20, 40 and 80 °C,
  sea water, glycerol, engine oil, ethanol, CO₂, helium, hydrogen, nitrogen, R134a liquid), each
  with the temperature its values hold at and its published source, plus the built-in materials
  and your own. *Save to library* on a material keeps it in a file in your config folder
  (`FLUIDCRAFT_MATERIAL_LIBRARY` overrides it) for every later case. Commands
  `material.library.list {search}`, `.add {name, as}`, `.save {material}`, `.delete {name}`.
- **Property methods.** Density, viscosity, thermal conductivity and specific heat of a material
  can be a constant (as before), Sutherland's law (viscosity), a *Polynomial in T* or a *Table in
  T*, picked in the material's panel when a physics has heat (`laws` of `material.set`). The
  finite-volume solvers that read a temperature-dependent viscosity (compressible, ideal-gas
  density) follow it. A polynomial or table with no coefficients or points, or a bad temperature
  range, is refused. Old cases are unchanged.

### Changed

- **Two measured data sets are no longer shipped.** The station tables of the ERCOFTAC T3
  plates (licensed for non-commercial use) and of KCS in head waves (Tokyo 2015 Case 2.10, no
  stated terms) are replaced by a few cited values; the case READMEs say where to get the data.
- **The repository is `github.com/Assistance-Systems/fluidcraft`.** It moved from a personal
  account; GitHub redirects the old address. The macOS bundle id is `io.fluidcraft.studio`.
- **Free-surface results from before this version are not comparable when the physics had a
  turbulence model.** Any free-surface run built from a case with k-ω SST (the lifeboat template,
  a hull in a sea) ran laminar before; it now has the eddy viscosity, so drag, forces, the wake
  and the free surface differ. Laminar physics gives the same numbers as before, and so do the
  wedge drop, TalTech wedge and dam break cases, which build the solver directly and stay
  laminar. A restart file written before this version has no turbulence fields: a run resumed
  from one starts the model from its start values, which is a one-off jump.
- **The free-surface solver runs laminar flow or k-ω SST only.** Every other turbulence model on
  a physics with a free surface is an error. LES is new among them: it had no rule and was built
  laminar, so a free-surface or cavitation case that starts from the wind tunnel template (which
  is LES) now fails its check until its physics is laminar or k-ω SST. The rule
  `physics.free_surface_turbulence` (fix: *Use k-ω SST*) covers LES, Spalart–Allmaras, the
  standard, RNG and realizable k-ε, Wilcox k-ω, the elliptic-blending k-ε, the γ and γ-Reθ
  transition models and inviscid flow, all of which were built laminar before. DES, SST-SAS,
  the EARSM and the SSG/LRR Reynolds stress model already had rules of their own
  (`physics.des_free_surface`, `physics.sas_free_surface`,
  `physics.reynolds_stress_free_surface`), whose messages now read "laminar flow or k-ω SST". The
  turbulence picker greys the other models out with the reason, and the finite-volume builder
  refuses them too (it used to build them laminar). The physics' wall treatment is passed to the
  run, wall functions included; the flat-plate tests cover all y+ and low y+, and wall functions
  have a smoke test only, no reference. Curvature correction, QCR and the other k-ω SST options
  of the single-phase solver are not part of this.
- **An overset sea stays laminar for now.** The wall distance is not measured across the meshes
  yet, so a free-surface run on an overset body mesh is laminar whatever the physics says; the
  case check warns (rule `physics.free_surface_overset_turbulence`, fix: *Set laminar*) and the
  run says so as a warning in its summary line.
- **A value the command line cannot read is an error, not a panic or a silent change.** `--n abc` ends
  with `error: bad value for --n: abc` and exit code 2 instead of a panic, and so does a count of 0
  (`--cells 0`, `validate sphere --n 0`: a grid of no cells) and a `validate cylinder --n` that is not a
  multiple of 10 (the channel's width must be a whole number of cells; the library panicked). Numbers
  that are readable but make no sense for the case, such as a `--width` of 0, are still left to the
  run. An option that needs a value and is the last argument, or is followed by another option, says so
  (`error: --n needs a value`; `--save`, `--vtu`, `--foam`, `--out`, `--thickness`, `--size` and
  `--max-error` too: they were passed over before, with the default, no output file or the next option
  taken as the file name). `--refine` takes `off`, `auto` or 1 to 4 (it took anything), `mesh block
  --shape` takes `hex`, `tet` or `poly` (anything was hex) and `validate cylinder --case` takes 1 or 2
  (anything else was 2); the cell counts and `--size` of `mesh block` must be numbers (they became 10
  and 1 when they were not), and `--size 2,2` no longer panics. `--init` and `--refine-follow` already
  refused a wrong choice, now with the same wording as the rest. `--resume` may still stand alone, and so
  may `--refine-follow`, now also before another option (it took that option as its value before).
  Runs that fail stay at exit code 1, and `--gpu` on a validation with no usable GPU
  says so and exits 1 (it was a panic). Only `validate` makes the `results` folder in the working
  folder now; the other commands no longer do.
- **The GPU gives way to the CPU in `run` and `study`.** When the case asks for the GPU (`[solver]`
  `gpu`, on by default) and the GPU cannot be used (no adapter, a grid larger than the adapter's
  buffers allow), the run says `warning: the GPU could not be used (the reason); running on the CPU`
  and goes on on the CPU, as Studio does, instead of failing. A run with a simplified initialisation run
  does both on the same device: when the GPU fails after the initialisation run, that run is made again
  on the CPU. A case that cannot be set up on any device (a refinement that does not fit in the
  tunnel) gives its own error at once, not a warning about the GPU and a second try. `--gpu` still
  means the GPU or an error.
- **`fluidcraft run` and `fluidcraft study` refuse a case with a finite-volume solver** at once, with the
  solver named and the ways on: open the case in Studio, run it headless with the MCP server, or
  switch the solver to lattice Boltzmann in Studio or with the MCP server's `solver.set` (both also
  pick a lattice mesh; changing only the method in the case file leaves a mesh that does not suit
  it). They used to run the lattice Boltzmann solver on it (or stop with
  an error about its mesh).
- **Faster free-surface step, identical results.** The local water level of cut cells (gravity flux of the level-surface term) no longer allocates a list per cell (the threads queued on the memory allocator) and is shared out over the cut cells only; the surface-layer mask of the non-orthogonal correction is made once per step. Every number is bit for bit the same.
- **Free-surface runs: walls that turn with a rotating zone now turn.** Before, the free-surface
  solver held them still; free-surface cases with turning walls now give different results. See
  [docs/models/free-surface-rotation.md](docs/models/free-surface-rotation.md).
- **No up, down, upstream or downstream in Studio text.** A region's domain takes `minus_x`, `plus_x`, `minus_y`, `plus_y`, `minus_z`, `plus_z` (the old `x_min`…, `upstream`, `downstream`, `sides`, `above`, `below` still work); mooring and solar rows use z, elevation and zenith. A test scans Studio's strings for such words.
- **Every edit of a field in a properties panel is a command.** Drag a number or type in a field of a stopping criterion, report, plot, scene, mesh or derived part and, when you let go, it is made as one `object.patch` command: one journal line, one undo step with a readable label ("set passes of stopping criterion \"Flow-throughs\" to 3"), replayed by `script.run` and seen by an agent that watches. The edit still shows while you drag.
- Fidelity is for the lattice Boltzmann solver only: the picker and the summary row are hidden for finite-volume runs, whose size is the mesh base size and the stopping criteria, and `case.level` says so.
- A text annotation's position is given as **Width fraction** and **Height fraction** of the
  picture (from its first pixel, as before: 0 to 1), with no "down" in the words.
- The scene editor's light setting for the glint on surfaces turned to the light is called
  *shine* (it was *glint*, explained as a highlight), so that *highlight* means only what is
  selected. Case files keep it as `lighting.highlight`.
- **Run in Studio goes on with the solution of the run that has ended** instead of starting a new
  run; **Start over** (beside Stop) starts afresh. `run.start` still starts a new run.
- **A number is dragged by its unit.** A number box is for typing; drag the unit beside it to
  change the number with the mouse (Shift: finer). A number typed out of range is refused with
  the range in words; it was cut to fit. A part's placement shows each number by X, Y and Z.
- **A new part turns and scales about its centre**, not the origin of its file or shape:
  `parts.add` with a turn turns it in place. `pivot: origin` in its placement does it the old
  way; parts saved before keep the origin.
- A value FluidCraft sets (grey *Auto*) or you set (blue *set by you*) can be kept or handed
  back from its right-click menu, on the number and on the word beside it: *Keep this value*
  makes FluidCraft's value yours (`value.set`), *Reset to automatic* hands yours back
  (`value.reset`). On the setup panels' automatic values, an automated mesh's sizes, a region's
  domain sides (one side set makes all six yours, Reset sizes them again), a coefficient's
  reference area, length, speed and density, and the settings of stopping criteria FluidCraft
  suggests (Stop when converged's tolerance, window and start, residual limits, inner
  iterations: *Auto* while they are the suggestion, Reset puts it back). Hover the word for why
  the value is what it is. `value.list` lists them all (nodes `regions/<name>`,
  `reports/<name>`, `stopping/<name>`), and the tree's *Set by you* filter finds them.
- **The lattice Boltzmann solver runs a wind tunnel's boundaries as they are set up.** It had
  fixed faces (a velocity inlet, a pressure outlet and free-stream sides) whatever the boundaries
  said. Now each of the six sides is what its boundary is: an inlet holds its velocity, an outlet
  its pressure, a slip wall or a symmetry plane is a mirror, a wall is a no-slip wall. The
  template's tunnel sides are slip walls, as the finite-volume solver already ran them, so lattice
  runs of a wind tunnel now have mirror sides instead of free-stream ones: in a small tunnel
  (blockage over 3 %) the drag comes out a little higher than before. Types the lattice solver
  does not have (a calm sea, a wave inlet, a compressible free stream, an inlet or outlet on a
  part) stop the run at the boundary, with a fix (rule `lbm.boundary_unsupported`).
- **The tunnel's speed is its inlet's.** Set the speed on the inlet boundary and the tunnel's
  speed (and the Reynolds number) follows; set it with `case.set` and the inlet follows, also an
  inlet you changed otherwise (its direction stays yours).
- **The wind tunnel's fluid is its physics' material.** Both solvers take its density and
  viscosity from the material in the setup (Materials > Air); the lattice Boltzmann solver used
  the tunnel's own `nu` and `rho`, so a material you changed only reached the finite-volume
  solver. Change the material or pick another one (`material.set`, `physics.set`, Studio) and the
  tunnel, the Reynolds number and the lattice follow. `case.set` `fluid` picks a library material
  (`air`, `water`, `sea_water`) for the physics; its `nu` and `rho` change the material. **A new
  case's air is the library's: 1.225 kg/m³ and 1.789e-5 Pa·s (ν = 1.46e-5 m²/s), instead of
  1.2 kg/m³ and ν = 1.5e-5 m²/s**, so forces come out 2 % higher and the Reynolds number 2.7 %
  higher; a new case's water is the library's 998.2 kg/m³ and 1.002e-3 Pa·s, and the template
  also offers sea water. Cases saved before open with the fluid they ran with. The report's
  settings and `case.get` name the material. Bindings of the tunnel's `rho` or `nu` still work
  and move the material; new bindings go on the material. The command-line program defaults to
  the library's air.
- **A side of the region that no boundary takes is a no-slip wall**, in both solvers, as a part's
  surface no boundary takes is; the case check says so (rule `boundary.side_open`, a warning)
  with a fix: add the sides to the boundary of the region's other walls, or else make them slip
  walls, as a wind tunnel's sides are. The finite-volume solver stopped there at run time.
- **Changing a boundary's type keeps sensible values.** Changed back to a type it had, a
  boundary gets the values it had then (an inlet its speed and direction, an outlet its
  pressure). A new inlet starts at the speed and direction of another inlet of the region, else
  the physics' initial velocity, else the tunnel's speed (it was 1 m/s along +X), and comes in
  through the sides of the domain it covers (normal to them when the direction it takes would
  not). The status bar says where the values came from. A wind profile goes when its inlet
  becomes another type. Agents: `boundary.type {region, name, type}`, which returns the same
  note in `changes`.
- **A rename follows everywhere.** Renaming a part, a boundary or a region (F2 in the tree,
  `setup.rename`, `parts.rename`) also renames it in the scenes that draw its surfaces, the
  reports on them (a boundary by its name, as an imported mesh names its surfaces), the parameter
  study's variables, the automated meshes' surface controls, the numbers bound to parameters and
  the accepted deviations at it, and in the setup in what names a boundary (a fire's burner,
  particles released from it, its own erosion settings) or a part's surfaces (far-field noise
  sources, particle injectors). Each rename is one undo step. `setup.rename` renames a wind
  tunnel's part too (it was refused); both commands go through the same rename.
- **A region's domain has a free length for each side, named by its axis:** `x_min`, `x_max`,
  `y_min`, `y_max`, `z_min` and `z_max`, in part lengths or metres (`unit`). They were
  `upstream`, `downstream`, `sides` (both Y), `above` and `below`; case files and commands with
  those still work. A part length is the largest size of the parts' box, the same for both
  solvers. The region's panel has the six lengths (−X to +Z), the unit and *Ground at the part's
  lowest point* (`z_min` = 0). **Both solvers take a domain you set**: the lattice Boltzmann
  tunnel was always 2 frontal sizes towards −X, 5 towards +X and 1.5 to the other sides, and
  stays so while the domain is automatic (`automatic`, as a new wind tunnel has it), when the
  finite-volume mesh keeps its 2, 6 and 2 part lengths. A block mesh is the box of the domain
  too, and a generated block or automated mesh is out of date once you change the domain. A case
  saved with a domain of its own now runs it on the lattice Boltzmann solver as well.
  The advisor's domain checks name the sides by axis, their fixes give the new lengths, and they
  check a lattice tunnel you size.
- **The wind tunnel's tree has the setup's Materials, Physics and Regions,** as every case has, with
  the same menus and panels: the material, the physics' models (time, turbulence, gravity,
  initial conditions) and the region with its domain and boundaries. The fixed *Wind tunnel*,
  *Fluid*, *Flow model*, *Turbulence* and *Initial conditions* nodes are gone, and with them
  their panels, which changed the case directly with one undo step per frame. The lattice
  Boltzmann start (free stream, precursor, at rest) is in the physics' initial conditions, offered
  only when the lattice Boltzmann solver runs; the collision model stays on the solver. A wind
  tunnel with materials of your own, or another material for its physics, stays in this tree.
- A wind tunnel with boundaries of your own stays in the wind tunnel's tree (it switched to the
  general setup tree).
- **FlowCraft is now FluidCraft.** Programs are `fluidcraft`, `fluidcraft-studio` and <!-- rename-keep -->
  `fluidcraft-mcp`; crates are `fluidcraft-*`; case files are saved as `*.fluidcraft.toml` with the
  version key `fluidcraft_case`. Case files from FlowCraft (`*.flowcraft.toml`, `flowcraft_case`) <!-- rename-keep -->
  still open. Environment variables are now `FLUIDCRAFT_*` (for example `FLUIDCRAFT_BLENDER`).
  Studio keeps its control files, jobs and autosaves under a `FluidCraft` folder, so autosaves
  from FlowCraft are not offered for recovery. <!-- rename-keep -->
- **The Windows package is in English.** `README.txt` and `WHATS_NEW.txt` replace `LES_MEG.txt`
  and `NYTT.txt`, and the folders are `examples\`, `validation\`, `tests\` and `documentation\`
  (were `eksempler\`, `validering\`, `tester\` and `dokumentasjon\`). The generated pages are
  `user-guide.html` and `validation\report.html`; the website serves them under `/docs/`.
- The README, VALIDATION.md and the website give every reference case a status (validated,
  partial, not yet) and say where FluidCraft misses. The README says that FluidCraft is written
  by AI coding agents directed by one engineer, and that its results are not for safety-critical
  work. Studio, the glossary and the preflight no longer call the cumulant model accurate at high
  Reynolds numbers: turbulent lattice Boltzmann is not validated yet.
- **"Compressible gas" says that it is not active yet.** No solver reads this free-surface
  setting: the air is incompressible whether it is on or off. A case that has it on now gets a
  warning with a fix that switches it off (`physics.compressible_gas_inactive`; like every case
  check, it cannot be accepted away), the glossary and the hover text say so, and the lifeboat
  template no longer switches it on. Results do not change.
- Studio's Flow model row calls the lattice Boltzmann method incompressible (it said "weakly
  compressible"): its lattice runs at Mach 0.09 whatever the speed.
- **The automated mesh makes no prism layers for inviscid flow** (the density-based solver), which
  has no boundary layer: their thin cells only slowed the run down. Layers you ask for are still
  made. The advice on a block mesh says that it smears the shock waves in inviscid flow.
- **Finite-volume runs report and check the turbulence residuals.** Every turbulence equation
  reports its residual under the model's variable name (`k` and `omega`, `k` and `epsilon`,
  `nu_tilde` for Spalart–Allmaras, `intermittency` with the transition model): in the residual
  plot, in `run.status` and in the steady convergence check. **Steady runs that stopped early
  because the flow residuals alone were below the limit may now run longer**, until the
  turbulence residuals are below it too. The residual monitor lists the equations the solver
  solves (it said "continuity and momentum" whatever the solver).
- **Steady runs count iterations and ignore time limits.** A physical-time or flow-through
  criterion no longer applies to a steady finite-volume run: the tree shows it as "(not used)"
  and the case check gives a tip (`stopping.not_applicable`). A steady run with no maximum steps
  or wall-clock limit stops after 2000 iterations, a safety limit the case check now warns about
  with a fix that adds maximum steps (`stopping.no_limit`); the run says so when it starts. A run
  that stops at its residual limit gives that criterion's name as the reason ("Residual limit"
  where it said "converged (residuals below 1e-05)").
- **Plots of a steady run count iterations.** A new monitor plot of a steady finite-volume case
  (Plot of one report, Plot of all reports, Empty monitor plot, Create monitor plot) plots against
  the iteration; it took a "physical time" that was the iteration count. Studio, the plot pictures
  and data of `plot.render` and `plot.export`, and the HTML report label the horizontal axis of a
  steady run's monitor and residual plots *Iteration*, and a plot's panel says so instead of
  offering physical time. Plots of runs in time are unchanged.
- **The residual plot speaks the solver's language.** Before the first residuals it says when
  they come (the lattice after about 32 steps, a finite-volume run from its first iteration or
  time step: it said "about 32 steps" for every solver), its hover text explains a finite-volume
  run's scaled residuals and what they tell in a steady run and in a run in time, and a steady
  run's residual limits are drawn across it as dashed lines. A click on a name in its legend hides
  or shows that curve.
- **Studio's status bar tells how a finite-volume run goes, as STAR-CCM+ and Fluent do.** A
  steady run shows *iteration 512 / 2000*, the wall-clock time per iteration and the memory its
  process holds (it showed a step count, a simulated time that was the iteration count, and
  MLUPS, a lattice Boltzmann speed); a run in time shows its time steps, the simulated time, the
  largest Courant number of the latest time step (the mean on hover), its inner iterations, the
  time per time step and the memory. Lattice Boltzmann runs keep their MLUPS. `run.status` gives
  the same: `seconds_per_step`, `memory_bytes` (Linux and Windows) and `steps_are`
  ("iterations" or "time steps"), and a steady run's `simulated_time_s` is now null. Glossary:
  *Iteration*, *Time per iteration*; *Memory* says what the status bar shows.
- **A finite-volume run in time picks its time step from its mesh.** Without a time step of
  yours it took 1 ms whatever the mesh and the speed. It now takes Courant number 1 on the cell
  smallest along the flow at the fastest inflow (an LES or DES keeps its own rule: Courant number
  ½ or 1 on its smallest resolved cell, a sliding mesh turns its rotor 1° a step; with far-field
  noise no longer than 20 time steps a period of its highest frequency), and keeps that value as
  the physics' automatic time step with the cell size, the speed and the Courant number it came
  from, so `value.explain` and the physics panel show what the run used (a case with neither an
  inflow nor a starting velocity still takes 1 ms, and the run says so). **Runs in time without a
  time step of yours take different steps than before, and their results change accordingly.**
- **A finite-volume case on an imported mesh runs without a part.** Studio's Run button, Jobs >
  Run this case in the background, `job.submit` and `study.start` need a part only when the
  solver's mesh is made around one (a lattice, an automated or a block mesh); their hover text and
  `case.check`'s `next_step` (and `run.preflight`'s new `missing`) say what is missing and why.
- **One way to make a mesh.** Runs, `mesh.generate` and Studio's mesh scenes make a mesh the
  same way, so a mesh scene shows the surface names the solver binds. `mesh.generate` makes any
  polyhedral mesh (block and imported ones too, and a lifeboat's sea mesh), lists its surfaces,
  faces and points, and takes an up-to-date generated mesh as it is instead of meshing again.
- **The Mach 3 cylinder's validation mesh has no corner on the stagnation line.** Its outer
  boundary (3 + 3.5 |sin θ|) bent every row of cells there, so the bow shock crossed the cells at
  an angle where the stagnation streamline passes through it. On the smooth mesh the stagnation
  pressure is within 0.6 % of the pitot value with every flux (was 1–5 % high) and the
  temperature within 0.2 %; the stand-off stays 7.5 % beyond Billig's correlation. The solver did
  not change.
- **A cylinder refinement zone is refined as a cylinder**, not over the box around it, so a long
  tilted cylinder no longer fills its bounding box with fine cells. A generated mesh with a
  cylinder zone is out of date ("refinement zones changed") and is made again.
- **Propeller disks, fans, actuator lines and rotating frames get finer cells in the automated
  mesh** without a refinement zone added by hand: their physics zone's new **Refine the mesh
  here** is Auto, which gives the zone's shape cells of an eighth of the base size (a quarter in a
  rotating frame). They got the far-field cells before. A generated mesh of such a case is out of
  date ("refinement from physics zones is new") and is made again; set the zone's Refine the mesh
  here to Off for the mesh as it was. Porous media and nets get no refinement unless you give one.
- **File > Export forces (CSV) is now Export reports (CSV)**, and writes what `export.forces`
  writes: every report of the case besides the force along X, Y and Z, one row per sample. It went
  around the command layer and wrote only the force and the drag coefficient. The columns of
  `export.forces` and `report.history` are headed with their units, as in "Drag force [N]",
  "time [s]" and "Fx [N]" (they were `time_s`, `Fx_N` and the bare report name).
- **A plot of reports in different units gets a second axis.** A report whose unit differs from
  the first report's (a coefficient beside a force) is drawn against a second vertical axis with
  its own range and title, in Studio, in the HTML report and in plot pictures; it was drawn on the
  force's scale, flat at the bottom. Axis titles come with their units ("Drag force [N]") and the
  horizontal axis is "Physical time [s]", "Step" or, for a steady run, "Iteration" (the HTML
  report said "time [s]" and "step").
  A plot with one series has no legend in the HTML report.
- **`case.open` lets go of the ended run of the case that was open**, as `case.new` does, so the
  plots, report values and exports of the case it opens read that case's own runs, not the other
  case's (a run that is still going is left going).

### Added
- **Algebraic multigrid for the pressure equation (finite-volume solver).** The pressure solves
  of the finite-volume solvers (SIMPLEC, free surface) can precondition their conjugate gradients
  with an aggregation multigrid cycle instead of the diagonal incomplete Cholesky. On a 1.64
  million cell box of 4:1 flat cells with a 1000-fold jump in the coefficient the solve to 1e-12
  takes 54 iterations instead of 2800; the iteration count stays about the same when the mesh is
  refined, where DIC's grows with the number of cells along the box. The cycle is a fixed
  symmetric operator (multicolour symmetric Gauss-Seidel, V, W or F cycles, Galerkin coarse
  matrices by summation, a dense Cholesky solve on the coarsest level), the smoothing runs in
  parallel and gives the same numbers on any number of threads, and the aggregation is kept from
  step to step (only the coarse matrices are summed again). It works in single precision too (the
  32-bit inner solves of mixed precision use a 32-bit copy). `Auto`, the default, takes AMG from
  200 000 cells upwards and keeps DIC below; `solve::set_sym_solver` and `solve::set_amg_settings`
  choose per thread, `kcs --solver auto|dic|amg` on the command line. The free-surface solver
  counts the linear iterations of its pressure solves and whether one ran out of iterations; the
  KCS example prints them per step and adds two columns at the end of `history.csv`.
- **Pressure solver setting (finite-volume solver).** The case has a *Pressure solver*
  (`linear_solver`: Automatic, DIC or AMG; STAR-CCM+ and Fluent: algebraic multigrid) and the
  multigrid's cycle (V, W or F), pre- and post-sweeps and the cell count the automatic choice takes
  AMG from (default 200 000). `value.explain` answers why: "AMG because the mesh has N cells, at
  least 200000"; `value.set` / `value.reset` on `solvers/solver` take `linear_solver`, `amg_cycle`,
  `amg_pre_sweeps`, `amg_post_sweeps` and `amg_min_cells`, the same path for Studio and the MCP
  server, and a run applies them on its own thread. In Studio: *Pressure solver* in the Solver
  panel, with the cycle and sweeps under *Pressure solver (advanced)*. Case files without them
  read as automatic. The advisor rule `bp.mesh.pressure_solver` warns when DIC is forced on a mesh
  of a million cells or more and notes AMG forced on a mesh below 50 000 cells. The glossary
  explains AMG and DIC.
- **γ-Re_θ transition and elliptic-blending k-ε (finite-volume solver).** Two more turbulence
  models. *k-ω SST with γ-Re_θ transition* (Langtry & Menter 2009) adds the intermittency γ and the
  transported onset Reynolds number to SST, with the 2009 correlations and separation-induced
  transition; the inlet's onset Reynolds number follows its turbulence intensity, and it runs at
  low or all y+ (wall functions are refused with the reason). *Elliptic-blending k-ε* (Billard &
  Laurence 2012) solves k, ε, the reduced wall-normal stress φ and the blending factor α, always at
  low y+. New fields *Intermittency*, *Transition onset Reynolds number*, *Effective
  intermittency*, *Reduced wall-normal stress* and *Elliptic blending factor*; both models are in
  Studio's turbulence list with STAR-CCM+ and Fluent names in the tooltips, and the advisor has
  `bp.boundary.transition_inlet_decay`, `bp.physics.transition_moving_frame`,
  `bp.physics.ebke_rough_wall` and `bp.boundary.ebke_free_stream`. On T3A the transition starts
  within 1 % of the measured place; the elliptic-blending model meets the channel at Re_τ 395 and
  590 but its skin friction climbs with the Reynolds number (19 % above SST on the TMR plate),
  which the docs say. See
  [docs/models/gamma-re-theta-transition.md](docs/models/gamma-re-theta-transition.md) and
  [docs/models/elliptic-blending-k-epsilon.md](docs/models/elliptic-blending-k-epsilon.md).
- **Rotating zones in free-surface runs (finite-volume VOF solver).** Frozen-rotor frames and
  sliding meshes now run with a free surface. A frozen rotor solves the absolute velocity with the
  mixture's density and moves the volume fraction, momentum, turbulence and heat with the relative
  flux inside the zone, so every fluid is conserved through the zone's surface; its centrifugal
  force is balanced with gravity as one potential and its Coriolis force is a face force, so still
  water in a bladeless frame stays still. A sliding zone turns its cells each step and glues the
  interface again, with the swept volumes as the mesh flux, so the volume fraction crosses the
  interface conserved and bounded. Run notes give each zone's liquid share and each rotor's torque
  and shaft power split into liquid and gas; a *Relative velocity* field is written; the run warns
  when the surface reaches a frozen rotor or a sliding interface, when a sliding zone turns more
  than 2° a step and when the Courant number at the interface passes 1. Studio says on the zone how
  its treatment handles the surface, and the advisor has `bp.physics.frozen_rotor_free_surface`,
  `bp.physics.sliding_free_surface` and `bp.time.sliding_courant`. A rotating zone is refused on a
  mesh that moves with a free body (`zone.rotating_moving_mesh`). See
  [docs/models/free-surface-rotation.md](docs/models/free-surface-rotation.md).
- **Liquid wall films fed by spray (finite-volume solver).** Chosen no-slip walls can carry a thin
  liquid film on its own surface mesh, made from the walls' faces and edges (folds and corners
  included). Its thickness and mean velocity come from lubrication theory, driven by gravity along
  the wall, the film's own hydrostatic pressure, the gas's pressure gradient and the gas's wall
  shear; the update is conservative and never makes the film negative, so it spreads and dries out,
  and its mass is accounted to round-off (what was there, what was fed and deposited, what is on
  the walls, what left at open edges and what splashed away). Liquid can be fed in at an edge, and
  spray feeds the film through a new particle wall condition *Film* (automatic on film walls), with
  optional Bai & Gosman (1995) regimes that stick, rebound, spread or splash the droplets. Fields
  *Film thickness*, *Film velocity*, *Film mass per area*, *Film deposition rate* and *Film
  temperature*, run notes with each wall's film and the mass budget, checkpoints that keep the
  film, commands `film.set` and `boundary.film`, a Studio *Liquid film* node and rows on walls,
  set-up checks with fixes and advisor rules `bp.film.*`. The film does not act back on the gas
  yet. See [docs/models/wall-film.md](docs/models/wall-film.md).
- **The solver has children in the tree**: *Time stepping*, *Flow*, *Turbulence* and *Energy*, made from the
  models the run uses (turbulence with a RANS model, energy with heat). Each holds its numerics, as a
  panel and in `node.actions` (`solvers/solver/<time_stepping|flow|turbulence|energy>`); the values are
  still set with `value.set` on `solvers/solver`.
- **Courant number as a saved field and two reports** (*Maximum Courant number*, *Mean Courant
  number*; `courant_max`, `courant_mean`) for every finite-volume run in time; a stopping criterion
  may watch them, and the sample table and stored runs carry them.
- **Pre-run checks** warn when the mesh is out of date (it will be made first, about N s; fix:
  `mesh.make`) and when a fixed time step gives a Courant number above 5 (1 for LES and DES; fix:
  *Adaptive (Courant)*), through `case.check`, `run.preflight` and Studio's start.
- **A diverged finite-volume run offers a one-click fix** (a lower Momentum under-relaxation, a
  halved time step, or the Rusanov flux for supersonic flow); `run.status` gives `error_fix`.
- **CPU threads** as a solver value (automatic: all the cores; `value.set` field `threads`) and
  `threads` on `job.submit`; **Run on** (`device`) is a value of the lattice solver too.
- **Expert linear-solver values**: Pressure and Momentum tolerance and maximum iterations
  (`value.set` on `solvers/solver`), in an Expert fold of the Solver panel.
- `run.stop` takes `wait_s` (0 returns at once); Studio's Run, Step, Stop and Initialize buttons
  go through the command layer.
- Glossary entries for Run on, CPU threads, Generate mesh and Continue.
- **Export the flow field of any saved state, and every saved step as a ParaView time series.**
  File > Export flow field… writes the run in memory, the saved state opened, or any saved state of
  any run (pick the run and the step; the latest by default), also when no run is in memory, as a
  reopened case has none. *Every saved step* writes one file per step in a folder and a `.pvd`
  file that ParaView plays as a time series. The Saved states list has *Export for ParaView…* on
  every row. `export.vtk` takes `run`, `step` (a number, `"latest"` or `"all"`), and `file` and
  `folder` as `results.open` takes them; with nothing named it writes the saved state opened, else
  the run in memory, else the latest saved state.
- **Derived fields, field functions and derived parts go to ParaView too.** The export window
  has a check box per field: the solver's, derived fields (vorticity, Q-criterion, pressure
  coefficient, …) and your field functions, computed before they are written. *Include derived
  parts* writes each derived part as a `.vtp` file beside the flow field (sections, isosurfaces
  and thresholds as surfaces, line probes as lines, point probes as points) with the same fields
  at its points; *Include the scenes' streamlines* writes the streamlines of the field scenes as
  lines; *Surfaces also as STL* writes an isosurface, for example, for CAD. `export.vtk` takes
  `fields`, `parts` (a derived part, or `"Scene/Displayer"` for a scene's streamlines) and `stl`;
  with a time series each step's parts are blocks of that moment in the `.pvd` file.
- **Extracted tables: the values of several fields on a part, as CSV.** Right-click a boundary or
  a derived part > *Extract values to table* makes a table (Tools > Tables) of the pressure and the
  velocity's X, Y and Z there and opens it: a row per face centre, cell centre or vertex with its X,
  Y and Z, and a column per field, headed with its unit. Its panel picks the parts, the fields
  (derived fields and field functions too), where the values are and the solution (the one shown,
  or a run's saved step); the tab has *Extract*, *Copy* (for a spreadsheet), *Export CSV…* and
  *Export every saved step…* (one numbered file per step). New commands `table.extract` and
  `table.export`; tables are added with `table.add` and changed with `object.set`, kept in the case
  file as `[[tables]]`, follow renamed boundaries, derived parts and field functions, and can be
  changed while a run goes. They sit in Tools > Tables beside the file tables of measurements
  (*New extracted table* next to *Import CSV…*), and the case file keeps what one reads under
  `extract`: `table.add` with `{"name": "Hull values", "extract": {"parts": ["Hull"], "fields":
  [{"name": "Pressure"}]}}`. A file table opens as a tab of its rows too, with *Reload file*,
  *Copy* and *Export CSV…*.
- **Pictures while the case runs.** A field scene's panel has *Save a picture every* so many
  steps or seconds of simulated time, with the size in pixels: the run saves a PNG of the scene,
  drawn from the fields of that step with the scene's stored view, as
  `runs/NNN/pictures/<scene>/<step>.png`, and lists the pictures in its manifest (`pictures`).
  They are drawn beside the solver, which does not wait for them, and the setting may change while
  the case runs. Agents set a field scene's `hardcopy` (`every`, `unit`, `width`, `height`) with
  `object.set`. (STAR-CCM+: a scene's hardcopy update; Fluent: a solution animation.)
- **The HTML report shows the field scenes.** Each field scene and velocity plane is drawn in the
  report as `scene.render` draws it, 1600 × 900 pixels, from the run's saved fields at its latest
  saved step or the one picked, for any solver; the velocity planes were pictures of a lattice
  run still in memory only. *Create HTML report…* opens a window first that ticks the scenes the
  report draws (a scene's `in_report`, kept with the case), the step, the title and the language.
  `report.html` takes `step` and answers with the scenes it drew.
- **Live annotations.** A text on a field scene takes `{time}`, `{step}`, `{run}`, `{case}`,
  `{report:Name}` and `{report:Name:.3}` (a report's value in its display unit, with digits
  after the colon) and shows them for the moment drawn, in Studio, in `scene.render` and in
  saved pictures: the GPU and the CPU draw the same text. The scene editor's **Insert** menu puts
  a placeholder in the text, and **Show time and step** is on for new field scenes. Old scenes
  keep their texts as written.
- **Picture size, text scale, transparent background and Copy picture.** *Save picture…* in a
  field scene's view asks for the size (screen, 1920 x 1080, 3840 x 2160 or your own), a text
  scale and a transparent background, and **Copy picture** puts the same picture on the
  clipboard. The scene keeps the last choice (`FieldScene.picture`). `scene.render` takes
  `text_scale` and `transparent`.
- **Clip planes.** A field scene takes up to six clip planes (`FieldScene.clip`: point, normal,
  on or off) that hide what lies on the side the normal points to, for surfaces, sections,
  isosurfaces and lines alike, in Studio and in pictures. A displayer's **Clipped** check box
  (on) lets one stay whole. The editor's *Add clip plane* offers X, Y and Z; the view's
  **Clipping** toggle shows the scene whole for a moment (not saved).
- **Named views.** *Views* above a field scene keeps how it is seen under a name for the whole
  case (`Case.views`; `view.add`, `view.rename`, `view.delete`); picking one sets the scene's
  view. **Copy view** and **Paste view** (right-click on the scene) move a view between scenes
  and cases as text; **Link views** turns the open scenes together (this window only).
  `scene.render` takes `view`: the name of a named view.
- **Mirror.** A displayer's *Mirror* draws it reflected in a plane (`Displayer.mirror`), a
  scene's **Mirror at symmetry boundaries** draws every displayer reflected in the planes of the
  set-up's symmetry boundaries, so a half model shows whole, and *Mirror about Y = 0* is one
  click.
- **Colour bars.** A bar can lie along X or Y, be placed anywhere by fractions of the picture,
  have its own label count and a number format (automatic, fixed digits, scientific). A
  **Custom colour map** is read from a CSV file (a row per colour: value, red, green, blue) in
  the colour scale's panel and kept in the case.
- **Displayers are nodes of the tree.** A field scene lists its displayers under it
  (`scenes/<scene>/displayers/<n>`), each with an eye that shows or hides it (one undo step,
  `object.set` of the scene), the same right-click menu as every node, and its properties in the
  scene's editor.
- **Drag and drop in the tree.** Drop a report on a plot to show it there (on the Plots folder
  for a new plot) or on the Stopping criteria for a *Stop when converged*; a table of
  measurements on a plot to draw each of its columns against the first beside the reports; a
  part, or one of a part's surfaces, on a boundary to put it there (taking it from the boundary that had it); an
  object on another of its folder to put it in that one's place. Several selected nodes go
  together. The row that takes the drop is framed with what it does beside the pointer; where it
  cannot go, a no-drop pointer and the reason. Each drop is one undo step and one journal entry.
  Files held over the window say whether they will be imported as a part or opened as a case.
  `object.move` moves further than one place (`by` 3: three places later), the others closing up.
- **Keyboard shortcuts in one table.** *Help > Keyboard shortcuts* lists every key of Studio,
  where it works (anywhere, outside fields, on the selected node, in the tree, in a 3D view) and
  what it does, from the same table the keys themselves and the menus' key texts come from, so a
  menu never names another key than the one that works (⌘ on a Mac). **Ctrl+S** pressed while
  typing in a field lets the field take what was typed first, then saves, so the file has it.
  Keys now need just their own modifiers: Ctrl+Shift+N is not New case, and Shift+F2 not Rename.
  Alt+Left and Alt+Right (Back and Forward through the selections) are in the table too.
- **History.** *Edit > History…* lists the steps Undo and Redo go through, newest first, in plain
  words with who made them (you, an agent or a script) and when; a click on one goes back, or
  forward, to just after it in one move, and the last row, Start, goes back to before them all.
  While a run goes, the steps it cannot take as it goes are greyed. The *Journal* tab lists every
  command of the session, those that failed or changed nothing too, and saves the ones that worked
  as a macro (*Save as macro…*) that *Play macro…* runs again, here or on another case. Agents:
  `case.history`, and `case.undo {steps}` and `case.redo {steps}` go several steps at once.
- **A folder as a table.** *Show as table* on a region's Boundaries, Reports, Stopping criteria or
  Meshes (or a double-click on the folder) opens a tab with a row per object and a column per main
  setting: a boundary's type, surfaces, speed, pressure and temperature; a report's kind, surfaces,
  direction and latest value; a stopping criterion's switch, what it watches and its limit; a
  mesh's kind, size, cells and whether the solver uses it. Numbers are typed there as in the
  properties panel, each edit one undo step; a column pasted from a spreadsheet sets the rows from
  the cell you clicked down, as one step. A click on a heading sorts by it, a double-click on a
  name selects the object in the tree, and *Copy as CSV* puts the table on the clipboard. Agents:
  `folder.table {path, csv}` gives the same table, with the setting each cell sets.
- **Surface statistic reports (finite-volume solver).** Reports > New report > Surface statistic
  takes the area average, mass flow average, integral, minimum, maximum, standard deviation or
  uniformity index of any field, or the mass flow, volume flow or area, over boundaries and
  derived parts you tick in its panel (a plane across a duct gives the flow through it). Mass flows
  are positive out of the fluid, so an inlet's is negative. Finite-volume runs compute them at
  every sample, from the solver's own values on the boundary faces; they plot, stop runs and
  export like other reports, and a run keeps them in `reports.csv`, a column per report, read back
  with the run. The lattice Boltzmann solver has no values on boundary faces: the case check and
  the report's panel say these reports need the finite-volume solver. Display units now include
  kg/s, kg/h, m³/s, m³/h, L/s and L/min. Pasted into another case, such a report keeps the
  boundaries and derived parts that case has and the paste lists the others. `report.add` with
  `{"type": "surface", "statistic": "mass_flow", "parts": ["Inlet"]}`.
- **Pressure drop report.** Reports > New report > Pressure drop: the total (or static) pressure
  averaged over the inlets minus that over the outlets, by mass flow (or by area); pick other
  boundaries in its panel. `report.add` with `{"type": "pressure_drop"}`.
- **Statistic reports and Average over.** Right-click a report > Create statistic (or Reports >
  New report > Statistic) makes a report of its mean, standard deviation, minimum, maximum, RMS
  or sum over a window of samples: all of them, the last N samples, the last T seconds, or from
  a step or a time on, picked in its panel. At every sample it is the statistic of the window that
  ends there, so it plots as a running mean (or maximum, …) beside the report, and stopping
  criteria, parameter studies and the HTML report take it like any report. **Average over** in any
  report's panel makes its own values such a running mean (Fluent: Average Over), and the Report
  values table then gives its mean, minimum and maximum over that window instead of the last
  quarter of the run. Renaming the report renames it in its statistics; a statistic of itself,
  through others or not, is refused with the loop named. `report.add` with `{"type":
  "statistic", "of": "Drag force", "statistic": "mean", "window": {"last_time": 2.0}}`, or
  `"average_over": {"last_samples": 100}` on any report.
- **Expression reports.** Reports > New report > Expression works a value out at every sample
  from other reports and the parameters: `${Lift force} / ${Drag force}`, or `${Pressure drop} /
  (0.5 * rho * U_inf^2)`, with numbers with units, functions, and the sample's `Time` and `Step`.
  Its unit comes from what it uses (units are checked, so a force cannot be added to a pressure);
  the panel's box completes report and parameter names with Tab and shows the value at the last
  sample, or what is wrong in red with the name put right to click. It plots, stops runs and goes
  into the HTML report and parameter studies like any report. Renaming a report or a parameter
  renames it in the expression, a parameter an expression uses cannot be deleted, and a name the
  case does not have, units that do not fit or a loop are refused with where and why. `report.add`
  with `{"type": "expression", "expression": "${Drag force} / ${Lift force}"}`.
- **XY plots.** Right-click a line probe > Plot along line, or Plots > New plot > XY plot: a plot of
  fields on line probes, section planes and other derived surfaces, and boundaries, against the
  distance along the line or X, Y or Z, such as the velocity profile across a wake or the pressure
  along a section of a hull (STAR-CCM+: XY Plot; Fluent: Solution XY Plot). Its panel ticks the
  parts, the fields (any component of a vector) and the horizontal axis; a series is drawn for
  each field on each part. Points on a surface are its vertices, in order along the horizontal
  axis, and a surface plotted against distance is plotted against X, which the plot says. It shows
  the flow as it is (or, in a case opened again, the latest saved fields), or the saved steps of
  the run ticked under Saved steps, a series each, to see a profile develop. It has the plot tab
  of any plot: Save picture, Export data, Copy data, Data table, axes and series styles. Renaming
  a derived part, boundary, region or field function renames it in the plot, the case check names
  parts the case lacks,
  and a pasted XY plot keeps the parts the case it goes into has. `plot.add` with `{"type": "xy",
  "parts": ["Wake line"], "x": "distance", "fields": ["Velocity"]}`, and `plot.data` gives the
  points of any plot, series by series with their units.
- **Runs keep their residuals.** A run writes every iteration's (or time step's) residuals to
  `residuals.csv` in its folder, as the solver scales them, over their largest of the first 5
  and not normalised, so the residual plot of a stored run draws them again after the case is
  opened again, in whichever normalisation the plot is set to, and so does the HTML report of a
  stored run (it drew an empty residual plot before). Both solvers; `results.get` says whether a
  run kept them (`residuals`). A run continued from a restart file (`run.resume`) divides by the
  earlier run's first 5, so its normalised curves go on where they were instead of starting again
  at about 1. A run from before 0.10 kept none, and its residual plot stays empty.
- **A case opened again shows its latest run.** Its monitor plots, residual plot and Report values
  (and the value in a report's panel) show the newest run in its output folder, read back from
  the run's folder, until the case runs again, as STAR-CCM+ and Fluent show a saved simulation's
  monitors; each plot says which run it is ("Run 3, finished 2 h ago"), and so does the Report
  values tab. Reports are worked out from the stored samples with their definitions as they are
  now. Saving a plot's picture or data reads the same run. A run that another program is still
  writing to the folder is followed as it grows. Agents: `report.get`, `report.history`,
  `report.export` and `export.forces` take `run` (a stored run of `results.list`) and otherwise
  read the session's run or, in a case opened again, its newest stored run, and say which in
  `from_run`; `report.compute`, `plot.data`, `plot.render` and `plot.export` read it too. Clearing
  a run's solution (`run.clear`) starts the plots again rather than going back to a stored run.
- **Preferred units for the whole workbench.** Tools > Units… shows lengths, speeds, areas,
  masses, temperatures, forces, pressures and angles in the units you prefer, as a unit system
  (SI; SI with mm, km/h, °C, kN; US with ft, kn, °F, lbf, psi) or one unit per kind, in every
  number box, report value, plot axis, probe readout and the HTML report. Right-click a number >
  *Show speeds in* changes one kind; *Use these units for this case* saves them in the case.
  Stored values, the journal and agents stay SI. Agents: `units.get` and `units.set` (a
  preference: no undo step).
- **Two views side by side.** Right-click a tab for *Show side by side*, *Show stacked*, *Close
  others* and *Close all*; **View > Layout** has Single, Two side by side, Two stacked and Four, and
  **View > Reset layout** goes back to one view (also in the search as *Split view*). **Link
  cameras** makes two scenes turn, pan and zoom together. The layout is view state kept per case.
- **A case reopens as you left it**: its open tabs, the active tab, the selected node, the open
  folders of the tree and its layout come back (objects that are gone are skipped). Kept on your
  computer, not in the case file.
- **Expand all / Collapse all** in the tree: on every folder's menu and in the View menu; the open
  folders are remembered per case.
- **Back and Forward through your selections** (the last 50): Alt+Left and Alt+Right, the mouse's
  back and forward buttons, the < and > on the toolbar, and the View menu.
- **Settings summary as plain text.** `report.summary` (read-only; `format` `md` or `json`, optional
  `path`) lists every setting of the case with where it came from, the objects of the setup and the
  automatic values, so it diffs well in git and pastes into an e-mail. Studio: File > Export
  settings summary….
- **The Output window can be filtered and copied.** Chips All / Problems / Agent / Macro, Clear
  (the log itself is kept), Copy all, a time stamp on each line (time since Studio started), right-click >
  Copy line, and a line of an agent's command that made or changed an object selects its node when clicked.
- **Double-click and Enter do the node's default action on every node:** views open, an object takes
  you to its first number field, and a node with nothing to type in opens its glossary entry.
- **Recent cases can be pinned** (right-click on the start page or in File > Open recent): a pinned
  case stays on top and does not drop off. Hover shows the full path and when the file was last saved.
  Ctrl+K offers "Open recent: <name>".
- **Description strip** under the properties (View > Description): the glossary text of the field
  under the mouse or being typed in, with the STAR-CCM+ and Fluent names. The part panel's rows and
  the X, Y and Z before a number explain themselves on hover, and the directions are written X, Y, Z.
- **Icons in the tree.** A small monochrome icon for each kind of node, a different one for each boundary
  type (inlet, outlet, wall, slip wall, symmetry, free stream, sea), a dot for "changed by you" and a ring
  for "not up to date" (a mesh older than its settings; this replaces the warning sign the font lacked).
- **Mouse style** FluidCraft / STAR-CCM+ / Fluent (Tools > Options…, kept between sessions): in the
  last two the middle button zooms. Ctrl+left-drag rolls the 3D view in every style, **Save view** keeps
  the view and **R** comes back to it (to the fitted view when none is saved).
- **More settings.** An automated mesh's growth rate and prism layer numbers (target y+, first layer,
  layer ratio, total thickness) sit behind a "More settings" row, open or closed as you left it; one
  you have set yourself stays shown, and Ctrl+K still finds each of them and opens the row.
- **Compare with a case.** File > Compare with a case… lists what differs between the open case and
  another case file, setting by setting (what only one has, and every value that differs), and each row
  has **Take this value**, which puts the other case's value into the open case: one undo step, in the
  journal. Agents use `case.diff {path}` (read only, the engine of `version.diff`) and `case.take {path, change}`.
- **Groups in folders.** Right-click a report, plot, scene, stopping criterion, derived part or boundary >
  **Move to group** (or **New group…**) puts it in a sub-folder of its folder, **Ungroup** takes it out; a
  group's own menu renames it or ungroups everything in it. A group only organises the tree: names, paths
  and runs stay as they are, and old cases open as they were. Agents use `object.group` and `setup.group`.
- **Play the solution history in the scenes and export it as an animation.** A bar over every
  field scene steps back and forward through the states a run saved, plays and pauses them
  (loop, speed) and goes back to Live; all field scenes follow, and the drawing's step and time
  follow the state shown. **File > Export animation** draws a scene at the saved steps you pick
  (from, to, every) as numbered PNG pictures and, when ffmpeg is on the PATH, an MP4; without
  ffmpeg it writes the pictures and says so. `scene.show_state` and `scene.animate` do both for
  agents.
- **File tables: measurements from a CSV file, plotted against results.** *Tools > Tables >
  Import CSV* (`table.import {path, name?}`) reads a comma, semicolon, tab or space separated file
  whose first line names the columns, and takes a unit from a name such as `X [m]` or `Force (N)`.
  A copy is kept in `tables/` next to the case file, so the case stays portable; old case files
  open as before. *Reload file* (`table.reload`) reads it again, `table.get` gives the rows,
  `table.set_unit` corrects a unit. A plot draws a column pair of a table beside its reports
  (`monitor.table_series`; the table's right-click *Show in plot*, or *Measurements* in the plot's
  panel), so towing-tank or wind-tunnel data shares the axes with the run.
- **EnSight Gold export** (`export.ensight {path, run?, steps?, fields?}`, File > Export flow field (EnSight)): writes the .case file, a geometry file (a part per mesh zone) and a file per variable (scalar or vector per cell), with a time set when several saved states of a stored run are written.
- **Reacting flow: global reactions in a gas mixture (finite-volume solver).** A physics' gas
  mixture can burn through global reactions: library mechanisms `methane_1step`, `methane_2step`
  (with CO), `propane_1step` (Westbrook & Dryer 1981) and `hydrogen_1step` (Marinov, Westbrook &
  Pitz 1996), or reactions of your own written as equations and balanced from the formulas, with
  Arrhenius rates, orders and reverse rates. Rates come from finite-rate chemistry, eddy
  dissipation (Magnussen & Hjertager) or the slower of the two, picked from the turbulence model
  until you choose. The heat of reaction comes from NASA 7-coefficient thermodynamic data (GRI-Mech
  3.0, checked against NIST-JANAF) and goes into the energy equation with the mixture's own c_p(T,
  Y); a steady run treats each cell as a stirred reactor with its transport, a transient run reacts
  each cell after the step's transport and conserves elements and enthalpy exactly. Ignition zones
  (box, ball or cylinder) light a burner, and a cut-off temperature and temperature limits keep a
  run safe. Fields *Heat release rate*, *Reaction rate*, *Mixture fraction* and *Equivalence
  ratio*, run notes with the heat released and the fuel burned, commands `reactions.preset`,
  `reactions.set`, `reactions.rate`, `reactions.ignition` and `reactions.ignition_remove`, a Studio
  *Reactions* node with its panel, set-up checks with fixes and advisor rules `bp.reactions.*`. A
  one-step methane flame burns 2325 K against 2327 K, but its burning velocity is still too low (no
  temperature-dependent transport yet). See [docs/models/combustion.md](docs/models/combustion.md).
- Outlets as in STAR-CCM+ and Fluent: a pressure outlet has **Backflow** (normal, or prevent, which closes the faces where the flow would come in; `boundary.backflow`) and an optional **Target mass flow** (kg/s; its pressure is adjusted each iteration until the flow reaches it, and the run log reports the adjusted pressure and how many faces the flow comes back in through; `boundary.target_mass_flow`); the new boundary type **Flow-split outlet** (outflow, `boundary.type` outflow with a `split` fraction) takes its share of the inflow with zero-gradient velocity in the finite-volume solver (the density-based solver maps it to its outflow, the lattice Boltzmann solver reports it as not supported); the case check wants the splits of several outflows to add up to 1 and warns when an outflow is mixed with a pressure outlet; glossary entries Backflow, Target mass flow and Flow-split outlet
- **Thermal walls: convection to surroundings and thin walls (finite-volume solver).** A wall's
  *Heat* choice has *Convection to surroundings*, with a heat transfer coefficient and an
  ambient temperature (heat flux = h (T ambient - T wall), the wall temperature that of the fluid
  next to it, solved implicitly). *Thin wall* (thickness and conductivity) adds t/k in series with
  a convection or temperature condition: 1/h_eff = 1/h + t/k. `boundary.thermal` takes
  `{"type": "convection", "htc", "ambient"}`; the new `boundary.thin_wall` sets the layer. The
  density-based and free-surface solvers refuse convection with a message. Old cases open unchanged.
- **Reference pressure for every physics.** The physics panel has a *Reference values* group with
  the reference pressure (automatic 101 325 Pa, with Reset) beside gravity: the absolute pressure
  that every gauge pressure you enter or read is relative to. The ideal gas uses the same value
  (a file that set it in the ideal gas keeps it); `physics.set` takes `reference_pressure` and
  `value.set` / `value.reset` work on it. Glossary: *Reference values*, *Reference pressure*
  (Fluent: Operating Pressure), *Gauge pressure*, *Absolute pressure*.
- **Curvature and gap refinement in the automated mesh** (STAR-CCM+'s Surface Curvature and
  Surface Proximity, Fluent's curvature and proximity size functions): points per circle and
  cells per gap give small radii and thin gaps finer surface cells, estimated from the part's
  triangles and kept above a new **minimum surface size**. Off by default, so existing meshes do
  not change; set in the mesh's properties or with `value.set` (`curvature`, `proximity`,
  `min_surface_size`).
- **Export mesh for any mesh**: `mesh.export {mesh, path, format: vtu | openfoam}` writes an
  automated, block, imported or kept mesh, and a mesh's right-click has *Export mesh* with a save
  dialog (it was only there for a generated mesh).
- **Local coordinate systems: cylindrical frames and directions in a frame.** A frame (Frames in
  the setup tree) is Cartesian or cylindrical (`kind`; files without it stay Cartesian): *New
  Cartesian frame* and *New cylindrical frame*. A velocity inlet's direction (`boundary.direction_frame`,
  the *Direction in frame* row of its panel) and a wind tunnel part's placement (`placement.frame`
  of `parts.add` / `parts.set`) can name a frame, "Lab" (the global axes) by default; the run uses
  the resolved global directions, and a frame's rename follows. Field pickers list *Velocity: radial /
  tangential / axial in <frame>* for a cylindrical frame and *Velocity: X / Y / Z in <frame>* for a
  Cartesian one (every vector field); field functions get `r`, `theta` (about the global Z axis),
  `radial(v, "Frame")`, `tangential`, `axial`, `in_frame(v, "Frame")`, `r_in("Frame")` and
  `theta_in("Frame")`.
- **What you select in the tree is highlighted in the geometry scene, in every case**, in the
  pick colour: a boundary's surfaces of the parts and its sides of the domain, a part's surfaces,
  a region's domain (its edges) with the surfaces of the parts in it, the surfaces a force report,
  a body, a periodic pair, a mesh interface or a surface control is on, and a derived part's
  shape. The derived parts with a shape of their own (plane sections cut to the domain, boxes,
  spheres, cylinders, sample grids, lines and points) are drawn over the geometry scene as thin
  outlines, the selected one filled. Nodes selected together (Ctrl+click in the tree) are
  highlighted together. It was the wind tunnel's region and boundaries only, and a boundary on
  one surface of a part lit the whole part.
- **Pick in the geometry scene.** A click on a surface (without dragging) selects what it belongs
  to in the tree, which opens and scrolls to it: a surface of a part selects the boundary that
  takes it (the part when none does), a side of the domain its boundary, a derived part itself.
  Hovering shows what the mouse is on (*Inlet (velocity inlet), −X*, *Hull/deck: wall*), and a
  right-click opens that node's menu; Ctrl+click adds it to the nodes selected together (or takes
  it away), as in the tree. Picking stays smooth on parts of millions of triangles: the
  triangles are put in a bounding volume hierarchy once per part, on a thread of its own.
- **Hover probe in field scenes.** Press *Probe* above a field scene (or hold Ctrl) and hover a
  surface: the label beside the mouse reads the field it is coloured by there, as drawn, with the
  point and what it lies on (*Pressure: −312.4 Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)*),
  with or without a graphics card. A click pins the value as a marker that reads again as the run
  goes; right-click it for *Create point probe report* or *Create point part* there.
  `scene.pick {scene, x_px, y_px, width, height}` gives agents the same reading at a pixel of the
  picture `scene.render` makes: the point, part, displayer, field, unit and value, and the words.
- **What you select shows in the field scenes too.** A boundary, part, region, derived part or
  report selected in the tree is tinted see-through in the pick colour over every open field
  scene, so the field still shows under it, and outlined where it ends; with or without a
  graphics card. Hovering a surface in a boundary's or a report's list of surfaces highlights
  that surface in the 3D views. `scene.render` takes `highlight` (boundaries, parts, regions,
  derived parts or surfaces by name) to draw the same in its picture.
- **Show in scene.** Right-click any boundary, part or derived part > *Show in scene* > *New
  scene*, or the name of a field scene to add a surfaces displayer of it there, coloured like the
  scene's first displayer; the scene opens with the displayer chosen. In a derived part's menu
  it replaces *Show in a new scene*. Agents: `scene.add_displayer {scene, parts, color_by?, name?}`.
- **Broadband noise sources and solar loads (finite-volume solver).** From a converged steady RANS
  run, *Broadband noise sources* estimate where the noise comes from: Proudman's acoustic power of
  the turbulence per volume (with an optional compressibility correction) and a boundary-layer
  (Curle-type) surface acoustic power on the walls, as W/m³, W/m² and dB, with the totals in
  reports; the estimates rank noise regions and are not absolute levels, and the advisor says so.
  *Solar load* puts the sun on the model: its position from a date, a clock time and a place (50
  cities, or a latitude and longitude, or a direction you give), the ASHRAE clear sky or your own
  direct and diffuse values, rays traced over the walls with the model's own shadows, glazing that
  lets light through, and the share of sky and ground each wall sees; the absorbed heat goes into
  the energy equation next to each wall, and a transient run moves the sun with its time. Fields
  *Solar heat flux* and *Sunlit*, run notes with the sun's position and the absorbed power, and
  `solar.position` answers where the sun is without a run. Commands `broadband_noise.set`,
  `broadband_noise.estimate`, `broadband_noise.totals`, `solar.set`, `boundary.solar`,
  `solar.position` and `solar.cities`; Studio nodes *Broadband noise sources* and *Solar load* with
  their panels, and solar absorptivity and transmissivity on walls; set-up checks with fixes;
  advisor rules `bp.broadband.*` and `bp.solar.*`. See
  [docs/models/broadband-noise.md](docs/models/broadband-noise.md) and
  [docs/models/solar-loads.md](docs/models/solar-loads.md).
- **Reynolds stress models (finite-volume solver).** The explicit algebraic Reynolds stress model
  *EARSM k-ω (anisotropic)* of Hellsten (2005) with the anisotropy of Wallin & Johansson (2000):
  anisotropic Reynolds stresses at two-equation cost, so it gives the secondary flows in duct
  corners and responds to curvature and rotation, with all three wall treatments. And the *Reynolds
  stress (SSG/LRR-ω)* transport model of Eisfeld, Rumsey & Togiti (2016), marked experimental: six
  stress equations and ω, SSG pressure–strain away from walls and LRR near them, realizability
  limits, for meshes resolved to the wall (y⁺ ≈ 1). Both put their stress into the momentum
  equation with an implicit part for stability; fields for the six Reynolds stresses and EARSM's
  C_μ; runs with the earlier models are unchanged bit for bit. Chosen through `physics.set`
  (`k_omega_earsm`, `ssg_lrr_rsm`) and the Studio turbulence list, with STAR-CCM+ and Fluent names
  in the tooltips; set-up checks for free surfaces, wall functions, rotational periodic pairs and
  rotating frames; advisor rules `bp.physics.rsm_wall_y_plus` and `bp.physics.earsm_corners`. See
  [docs/models/reynolds-stress-models.md](docs/models/reynolds-stress-models.md).
- **Particles that collide: the discrete element method (DEM).** The particle model has a DEM
  option in which every particle is a sphere that collides with the others and with the walls: soft
  spheres (Cundall & Strack) with Hertz normal force and damping from the restitution coefficient,
  a Mindlin tangential spring capped by Coulomb friction, rolling friction and spin. Contact
  materials (Young's modulus, Poisson's ratio, restitution, sliding and rolling friction; presets
  for glass, steel, alumina, aluminium and a soft material) for all particles, one injector or one
  wall. The walls are the mesh's own boundary faces; open boundaries let spheres out, symmetry
  planes mirror them. A *Fill a box (packed bed)* injector places spheres without overlap and can
  let them settle before the run. The DEM step is set from the smallest sphere's Rayleigh time and
  sub-steps inside each flow step; coupling to the flow is one-way, two-way (drag with Di Felice's
  voidage correction, buoyancy, pressure-gradient force and lift) or dry. Run notes with contacts,
  coordination number, kinetic energy, the largest overlap and the force on each wall, a dem.csv
  history and a *Particle volume fraction* field. The fluid's volume fraction does not enter the
  flow equations yet. Commands `particles.set` (with `dem`), `injector.set`/`injector.add` (fill
  boxes and materials) and `boundary.dem`; Studio rows on the particle panel, injectors and wall
  boundaries; set-up checks with fixes; advisor rules `bp.dem.time_step`, `.substeps`, `.rolling`,
  `.coupling`, `.voidage`, `.overlap`, `.wall_passes` and `.cell_size`. See
  [docs/models/dem.md](docs/models/dem.md).
- **Heat, evaporation and condensation in free-surface runs.** A two-fluid free-surface (VOF)
  physics can switch heat on: a temperature equation with the fluids' own heat capacity and
  conductivity (a laminate average in the cells the surface cuts), carried by the same face fluxes
  as the volume fraction so energy is kept to round-off, wall temperature or heat flux (adiabatic
  by default), inlet temperatures, and optional Boussinesq buoyancy inside each fluid. With the Lee
  model a liquid evaporates into its own vapour and the vapour condenses: saturation temperature
  (constant, Clausius–Clapeyron or a table), latent heat and coefficients that are set from the
  mesh unless you set them; water and steam at 1 atm (IAPWS) are the automatic pair. Mass and
  energy are kept to round-off, the run notes say how many kilograms evaporated and condensed, and
  fields show the temperature, the wall heat flux and the mass transfer rate. Wall boiling is not
  modelled, and the advisor says so when a wall is hot enough to boil. Command `evaporation.set`
  (heat through `energy.set` and `boundary.thermal` as in single-phase runs); the *Heat* row and an
  *Evaporation and condensation* tick with its settings on free-surface physics in Studio; set-up
  checks with fixes; advisor rules `bp.lee.coefficient`, `bp.lee.wall_boiling` and
  `bp.lee.time_step`. See
  [docs/models/free-surface-heat-and-evaporation.md](docs/models/free-surface-heat-and-evaporation.md).
- **3D models over the flow, for show.** A field scene can draw a detailed 3D model from a file
  on top of the results: *Add… > 3D model from a file (display only)* in the scene editor, or a
  displayer `{"type": "model", "path": …}` through the commands and the MCP server. The model
  takes no part in the simulation, so it can be far more detailed than the geometry the solver
  saw. Wavefront OBJ files keep their materials' colours (`Kd`, and `Ke` for a glow), STL files
  take the displayer's colour; it can be scaled, turned and moved into place. Render in Blender
  gives each material its own Blender material, so a glow (`Ke`) really shines. The Santa case
  (`santa_case` example) now writes `santa_model.obj`: Santa, his sleigh and Rudolph with eyes,
  harness and bells, reins, gold trim, beard, belt, presents and a glowing nose, drawn over the
  Mach number, temperature and schlieren scenes and in a new *Shock waves in 3D* scene.
- **Run goes on with the solution in memory, and Step runs a few steps**, as in STAR-CCM+. A run
  that has ended (finished or stopped) keeps its solution in memory; Run continues it from its
  latest iteration or time step until the stopping criteria are met, in the same result folder.
  Maximum steps counts every step of the run, so raise it to run on (Run says which criterion is
  met already). **Step** beside Run runs a set number of iterations or time steps whatever the
  criteria say (the count box beside it, 1 unless you set more, kept with the case); on a case
  without a solution it initialises it first. **Start over** clears the solution and runs from
  the initial conditions. After a change to the setup, solver, mesh, part or flow the solution no
  longer fits the case and Run and Step start a new run. New commands `run.more` (`steps`) and
  `run.step` (`n`); the Step count is the solver value `step_size` (`value.set` on
  `solvers/solver`); `run.status` gives `can_go_on` and `went_on_from_step`.
- **Initialize** (before Run on the toolbar) sets the solution up from the initial conditions
  without running it, as STAR-CCM+'s Initialize Solution, so the start can be looked at in the
  scenes; Run and Step go on from it as the same run. New command `run.initialize`.
- **Start from** under Initial conditions (finite-volume runs): *Potential flow* (automatic for
  steady runs, as they started before) or *Uniform velocity* (automatic in time), an automatic
  value of the physics with its rule (`value.set` on `physics/<name>`, field `start`).
- **A Solution menu** beside the Mesh menu, as in STAR-CCM+: Initialize, Run (Ctrl+R), Step
  (Ctrl+T, with its count), Stop, Start over, Clear solution… and Jobs…. The shortcuts work
  outside text fields, and the menu and the toolbar's hover texts name them; when no run can
  start they say why in the status bar. The command palette finds Initialize, Step, Start over
  and Clear solution… too.
- **Clear solution… asks first and can keep the flow**, as STAR-CCM+'s Clear Solution: *Fields*
  clears the flow in memory with its history (the next run starts from the initial conditions),
  *History* alone clears what the plots and monitors show while Run goes on with the flow. The
  run's folder on disk stays. It was a button that cleared at once and only in the window; now
  it is the command `run.clear` (`fields`, `history`), so agents can do it too.
- **Numerics (optional) on the Solver** of finite-volume runs, as the under-relaxation factors on
  STAR-CCM+'s solver nodes and Fluent's Solution Controls: Momentum, Pressure, Turbulence and
  Energy under-relaxation, Mesh correction passes and Robust start iterations. Each shows the
  solver's own value as *Auto* with its rule until you set it, which locks it (*Reset* hands it
  back); a row the run does not use (turbulence without a RANS model, energy in time) is greyed
  with the reason, and the pressure-velocity coupling (SIMPLEC steady, PIMPLE in time) is shown.
  Cases that set none run with the same numbers as before; the case file keeps only what you set,
  and the run's notes list it. They are solver values (`value.set` / `value.reset` on
  `solvers/solver`, fields `momentum_relaxation`, `pressure_relaxation`, `turbulence_relaxation`,
  `energy_relaxation`, `mesh_correction_passes`, `start_iterations`). A steady run that diverges
  names the Momentum under-relaxation row and its value, and Studio opens it.
- **Convection and time discretization in Numerics (optional)**, as STAR-CCM+'s Convection and
  Temporal Discretization and Fluent's Spatial Discretization and Transient Formulation:
  *Momentum convection* and *Turbulence convection* are *First order (robust)* (upwind) or
  *Second order (accurate)*, *Time discretization* of a run in time *First order (Euler
  implicit)* or *Second order (BDF2)*. Automatic is second order, as the solver has always run;
  fields `momentum_convection`, `turbulence_convection` and `time_order` (`first`, `second`).
- **Numerics changed while a case runs take effect from its next iteration** (a run in time:
  its next time step), as in STAR-CCM+, and a run that waits with its solution takes them when
  Run or Step goes on; the output window says from which iteration and what. They are ordinary
  `value.set` / `value.reset` commands (undo takes them back the same way, also while the case
  runs), whose answer says when the run takes them (`takes_effect`). Their numbers and the Step
  count on the toolbar are typed in the number field the setup panels use (a value outside the
  solver's range is refused in words; right-click keeps the automatic value as yours or hands it
  back).
- **More stopping criteria on a report**, as STAR-CCM+'s monitor criteria and Fluent's
  convergence conditions: *Report below / above a value* (`report_limit`: Minimum and Maximum),
  *Report standard deviation* over its last samples (`standard_deviation`, relative to the mean
  or in the report's unit) and *Report relative change* from sample to sample (`relative_change`),
  each checked from an iteration or time on. A report's right-click menu adds them on that
  report (*More stopping criteria*, beside *Stop when converged*). While a case runs the tree
  ticks (✓) every criterion it meets, and `run.status` lists them (`criteria_met`). The Stopping
  criteria folder's menu has **Enable all** and **Disable all** (`stopping.enable_all`, one undo
  step), greyed with the reason when every criterion is on or off already.
- **Residual normalisation on the residual plot**, as STAR-CCM+'s Normalization of a residual
  monitor and Fluent's Normalize: *Solver* (the default, as before: each residual as the solver
  scales it), *First 5 iterations* (each equation divided by its largest value over the run's
  first 5 iterations, so the curves start at about 1) or *Off* (not normalised: the lattice
  Boltzmann solver's root-mean-square change per step; the finite-volume solver's residuals are
  scaled as it measures them). A steady run's *Residual limit* reads the residuals as the case's
  residual plot shows them, also when it changes while the run goes, and so do the iteration
  table and `run.status`, so the numbers you see are the numbers that stop the run; existing
  cases stop at the same iteration as before. New command `monitor.normalisation` (`name`,
  `normalisation`: `solver`, `first_5`, `off`); the limit's panel says which plot it reads.
- **An iteration table in the Output window**, as STAR-CCM+ and Fluent print one: while a
  finite-volume run goes, a row of its residuals about once a second (iteration, or time step
  and time), under a header naming the equations. Agents read the same output with the new
  read-only command `run.log` (`since`: only the lines after an earlier answer's `next`), with
  the run's notes and how it ended.
- **More RANS and scale-resolving turbulence models (finite-volume solver).** Standard k-ε (Launder
  & Spalding, two-layer all y+ or wall functions) and RNG k-ε (Yakhot et al. 1992, with the R term)
  beside the realizable model; SST-SAS (Menter & Egorov 2010), a transient model that resolves
  eddies where the flow breaks up by itself and stays SST elsewhere; the quadratic constitutive
  relation QCR (Spalart 2000; QCR2000, QCR2013, QCR2013-V) for Spalart–Allmaras, SST and their DES
  and SAS forms, which gives the secondary flows in the corners of ducts and at junctions; and
  Kato–Launder production for k-ε near stagnation points. Runs with the earlier models are
  unchanged bit for bit. Commands `qcr.set` and `kato_launder.set` (the models through
  `physics.set`); Studio rows under the turbulence model, greyed out with the reason where a run
  would not apply them; set-up checks; advisor rules `bp.physics.ke_stagnation`,
  `bp.physics.qcr_corners` and `bp.sas.instability`. See
  [docs/models/turbulence-models.md](docs/models/turbulence-models.md).
- **Mooring lines on moving bodies.** A free body can hang on catenary lines (a quasi-static
  elastic catenary with the part on the seabed and optional seabed friction), springs (with
  damping, optionally pulling only, like a rope) and taut lines. Every coupling iteration each
  line's force at its fairlead and its moment about the centre of gravity join the fluid loads, in
  finite-volume and free-surface runs. Before a run the body panel shows each line's pretension,
  the offset curve in surge, sway and heave, the stiffness and the periods of the body on its
  lines; a run writes mooring.csv (tension, anchor tension, fairlead motion, length on the seabed,
  slack and taut) and notes each line's largest tension against its minimum breaking load. A new
  catenary defaults to the OC4 chain (NREL/TP-5000-60601), 12 % longer than the distance between
  its ends. Commands `body.mooring_add`, `body.mooring_set`, `body.mooring_remove` and
  `body.mooring_curve`; Studio rows and a *Mooring lines* node on the body; set-up checks with
  fixes; advisor rules `bp.mooring.solver`, `.time_step`, `.mbl` (DNV-OS-E301 safety factors),
  `.snap` and `.quasi_static`. See [docs/models/mooring.md](docs/models/mooring.md).
- **Physics zones and surface tension in free-surface (VOF) runs.** Porous zones, nets, propeller
  disks (also blade-element disks) and fans now act in free-surface runs: a porous zone or net
  resists each fluid with its own density and viscosity, a propeller disk pushes only the liquid
  (the part above the water gives no thrust) and a fan the fluid that fills it; fields *Zone
  resistance*, *Propeller force* and *Fan force*, a report line per zone, and a warning when the
  water level cuts a disk or fan. Rotating zones and actuator lines are refused there, with a
  propeller disk as the fix. Surface tension (continuum surface force with balanced-force face
  fluxes and a smoothed curvature) with a static contact angle per wall, an automatic coefficient
  for water and sea water under air, the capillary time step in the automatic time step, and fields
  *Interface curvature* and *Surface tension force*. Commands `surface_tension.set` and
  `boundary.contact_angle` (coefficients with units such as 72.8 mN/m); Studio rows on the Phases
  panel and the wall boundaries; set-up checks with fixes; advisor rules
  `bp.free_surface.zone_crossing`, `bp.surface_tension.needed`, `.negligible`, `.cells` and
  `.time_step`. See [docs/models/surface-tension.md](docs/models/surface-tension.md).
- **Mixture (drift-flux) model of a dispersed phase (finite-volume solver).** One dispersed phase
  of bubbles (a gas from the library), droplets (a material) or solid particles (a density) of one
  diameter rides in the fluid with a slip velocity of its own: drag (Schiller–Naumann, Ishii–Zuber
  for distorted bubbles, or a terminal velocity you give) against buoyancy, hindered settling with
  an automatic Richardson–Zaki exponent, a packing limit, a mixture viscosity and turbulent
  dispersion. The fraction starts uniform or in layers and boxes, comes in through inlets or
  injections (in a zone or through a boundary, by mass or volume flow) and leaves at degassing
  surfaces; the density follows α ρ_d + (1 − α) ρ_c. Fields *Dispersed volume fraction*, *Slip
  velocity*, *Dispersed phase velocity*, *Mixture density* and *Mixture viscosity*; run notes
  balance what came in, left, degassed and stayed. Commands `mixture.set`, `boundary.dispersed`,
  `injection.set` and `injection.remove`; Studio rows on the Phases panel, a *Dispersed phase* node
  and boundary rows; set-up checks with fixes (also refusing fires, and a warning at mixing
  planes); advisor rules `bp.mixture.stokes_number`, `.fraction_range`, `.distorted_bubbles`,
  `.degassing`, `.transient_plume`, `.gravity_off` and `.solver`. See
  [docs/models/mixture.md](docs/models/mixture.md).
- **Mixing planes between blade rows (finite-volume solver).** A mesh interface between a rotating
  and a stationary row can be a *mixing plane* for steady runs of pumps, fans, compressors and
  turbines: the upstream side is averaged in bands round the circumference (mass- or
  area-weighted), each band's mass flow passes exactly (scaled by the pitch ratio), with the
  velocity along the plane, the swirl, turbulence, temperature and scalars, and the downstream band
  pressure goes back upstream. The bands follow the geometry (radial, axial or conical), their
  count is automatic, and the run notes give the mass imbalance, the total pressures and the mixing
  loss. Command `interface.mixing_plane` (null glues the interface again), Studio rows in the
  interface panel and a *Mixing plane bands* scene, set-up checks with fixes, advisor rules
  `bp.physics.mixing_plane_interaction`, `bp.mesh.mixing_plane_bands`,
  `bp.mesh.mixing_plane_position` and `bp.run.mixing_plane_imbalance`. See
  [docs/models/mixing-plane.md](docs/models/mixing-plane.md).
- **A boundary's type picker greys out the types its region's physics cannot use,** with the
  reason: a calm sea needs free-surface physics, a wave inlet waves, a free stream an ideal gas.
  Agents get the same list from the new read-only command `boundary.choices` (`region`), as
  `physics.choices` does for a physics.
- **A velocity inlet's velocity is given as its speed and direction, its components, or normal to
  the boundary** (`given`: `speed_and_direction`, the default, `components` or `normal`), as
  *Velocity given as* on its panel. The direction has a button for each way along an axis (+X to
  −Z), and the angle of attack (about Y) and the yaw angle (about Z) write it. Normal to the
  boundary, the finite-volume solver lets the flow in along each face's own normal into the
  domain (also round a curved surface), and the lattice Boltzmann tunnel along its face's. The
  check reports an inlet that points out of the domain (`boundary.inlet_outward`) or has no
  direction (`boundary.inlet_direction`), with a fix that lets the flow in normal to the
  boundary. Case files without `given` read as before.
- **Ventilation and indoor climate results (finite-volume solver).** A physics can work out the
  local mean age of air (with the nominal time constant, air changes per hour, the local air change
  index, the air change effectiveness of ASHRAE 129 and the air exchange efficiency), the
  contaminant removal effectiveness of a gas, thermal comfort (PMV and PPD per ISO 7730, the
  draught rate, the operative and mean radiant temperatures, the latter from the radiation model or
  the walls) and humidity (relative humidity, dew point, humidity ratio, a *Dew point margin* on
  the walls for condensation risk), over the whole region, a room's occupied zone or a box.
  Commands `ventilation.set`, `comfort.set` and `occupied_zone.set`, read-only `comfort.presets`
  and `comfort.evaluate`; a *Ventilation and comfort* node in Studio with activity and clothing
  presets and ready-made scenes at seated head height; set-up checks with fixes; advisor rules
  `bp.ventilation.buoyancy`, `bp.ventilation.occupied_zone`, `bp.ventilation.heated_walls`,
  `bp.ventilation.age_developing`, `bp.ventilation.ignored_by_lbm` and `bp.comfort.validity`. See
  [docs/models/ventilation-and-comfort.md](docs/models/ventilation-and-comfort.md).
- **Erosion, droplet breakup and evaporation for Lagrangian particles.** Particles that hit a wall
  can erode it (DNV-RP-O501 by default, Oka or Finnie, with Grant–Tabakoff rebound as an option),
  with *Erosion rate* and *Wall thinning rate* (mm/year) on the walls and the mass loss, peak rate
  and mean impact speed and angle per wall; material presets for steel, stainless steel 316,
  titanium and two GRP types. Liquid droplets can break up (TAB or KH-RT, mass kept exactly) and
  heat up and evaporate (Ranz–Marshall with the Abramzon–Sirignano film model, water by
  Wagner–Pruss, other liquids by Antoine), giving their heat to the energy equation and their
  vapour to a passive scalar. Cell fields *Sauter mean diameter* and *Evaporation rate*; tracks
  coloured by droplet temperature or Weber number. Command `boundary.erosion`, rows in Studio's
  particle and wall panels, set-up checks with fixes, advisor rules `bp.erosion.*`, `bp.droplets.*`
  and `bp.evaporation.gas`. See [docs/models/particles.md](docs/models/particles.md).
- **Fire as a source of heat and smoke (finite-volume solver).** A physics can hold fires without
  combustion chemistry: a box, cylinder, sphere or a burner on a wall (flame height from
  Heskestad's correlation), a heat release rate that is constant, a t-squared growth (slow, medium,
  fast, ultra-fast per NFPA 92) or a table, a radiative fraction that goes into P-1 or DOM
  radiation, and a fuel from 12 presets whose soot, CO and other products enter as one lumped gas
  with an exact mass balance. Fields for scenes: *Visibility*, *Smoke density*, *Extinction
  coefficient*, *Soot mass fraction*, CO, CO₂ and O₂, *Heat release rate per volume* and the
  *Fractional effective dose*; run notes with the heat released, D* and D*/dx, the lowest
  visibility and the smoke layer height (Janssens–Tran). Commands `fire.set` and `fire.remove`; a
  *Fires* node in Studio with ready-made temperature and visibility scenes; set-up checks with
  fixes; advisor rules `bp.fire.resolution`, `bp.fire.heat`, `bp.fire.gravity`,
  `bp.fire.radiation`, `bp.fire.transient`, `bp.fire.opening_pressure` and
  `bp.fire.ignored_by_lbm`. See [docs/models/fire.md](docs/models/fire.md).
- **Wall roughness (finite-volume solver).** A no-slip wall can be rough: an equivalent sand-grain
  height (Nikuradse's law with the Cebeci–Bradshaw or Colebrook transitional blend and a roughness
  constant) or, for the ground under a wind, a roughness length z₀. The rough law of the wall, with
  a virtual wall origin, works in k-ω SST, Spalart–Allmaras, Wilcox's k-ω and realizable k-ε, with
  a *Roughness Reynolds number* (k_s+) wall field and an end-of-run note. Command
  `boundary.roughness` (null for smooth); a Studio row in the boundary panel; advisor rules
  `bp.physics.roughness_solver`, `bp.physics.roughness_low_y_plus`, `bp.mesh.roughness_first_cell`,
  `bp.boundary.ground_roughness` and `bp.physics.hull_roughness` (the ITTC roughness allowance
  counted twice). See [docs/models/wall-roughness.md](docs/models/wall-roughness.md).
- **Curvature correction for SST and Spalart–Allmaras (finite-volume solver).** The RANS model's
  production can follow the rotation and curvature of the streamlines (SA-RC, Shur et al. 2000;
  SST-CC, Smirnov & Menter 2009, also with transition and DES), with the frame rotation of rotating
  zones, a strength (C_scale) and a *Curvature correction factor* field; runs without it stay bit
  for bit unchanged. Command `curvature_correction.set`; a tick box and strength in Studio's
  turbulence section; set-up checks for the strength and for physics where it does nothing; advisor
  rule `bp.physics.curvature_correction` (rotating zones, turning walls, disks with torque,
  rotational periodic pairs). See
  [docs/models/curvature-correction.md](docs/models/curvature-correction.md).
- **Blade-element rotors and actuator lines (finite-volume solver).** A propeller disk can take its
  thrust and torque from its blade sections (disk mode *Blade element*: chord, twist and polars
  along the radius, Prandtl or Shen tip loss and hub loss, the flow's own induction), with J, K_T,
  K_Q and η₀ for a propeller or λ, C_T and C_P for a turbine and a spanwise table after the run. An
  *Actuator line* zone turns the blades as lines of forces every time step (transient runs; a
  Gaussian spread of 2 cells by default, an automatic time step that moves the tips at most one
  cell, the force field in scenes, loads per step and averaged over the last revolution). Presets
  for the NREL 5-MW and NTNU Blind test 1 turbines (`zone.blade_preset`, the polars still to type
  in); Studio blade tables; advisor rules `bp.blade.cells`, `bp.blade.polar_default`,
  `bp.blade.polar_range`, `bp.line.cells`, `bp.line.time_step`, `bp.line.width` and
  `bp.line.points`. See [docs/models/actuator-line.md](docs/models/actuator-line.md) and
  [docs/models/propeller-disk.md](docs/models/propeller-disk.md).
- **Solidification and melting (finite-volume solver).** A material can melt and solidify
  (enthalpy–porosity: solidus, liquidus and latent heat, a Carman–Kozeny sink that holds the solid
  still, natural convection in the melt), with *Liquid fraction* and *Solid fraction* fields, the
  melted or frozen mass after the run and exact restarts. Command `material.phase_change`; Studio
  rows in the material panel and melt-front scenes; set-up checks (energy on, transient, constant
  density) with fixes; advisor rules for the time step, the mesh, the mushy-zone constant and
  buoyancy (`bp.phase_change.*`). See
  [docs/models/solidification-melting.md](docs/models/solidification-melting.md).
- **Sliding meshes for rotor–stator runs (finite-volume solver).** A rotating zone can turn its
  cells in time (rotor motion *Sliding mesh*: "Rigid body motion" in STAR-CCM+, "Mesh motion" in
  Fluent): every time step the rotor's mesh turns and is joined to the stator again along the mesh
  interfaces around it, so blade passing and rotor–stator interaction are resolved. The turning
  walls move at Ω×r, the fluxes keep the space conservation law, and forces and torque are recorded
  every step. The automatic time step turns the rotor 1° per step, the time statistics start after
  5 revolutions, a run can start from a frozen-rotor solution (`run.resume`) and restarts go on bit
  for bit. Set-up checks with fixes for steady physics, a missing interface, a second sliding zone,
  frozen rotors, periodic pairs, overset meshes, radiation and FSI next to it; advisor rules
  `bp.mesh.sliding_interface`, `bp.time.sliding_step` (0.5–2° per step, ITTC 2014),
  `bp.run.sliding_revolutions` and `bp.physics.sliding_start`. See
  [docs/models/rotating-frames.md](docs/models/rotating-frames.md).
- **Gas mixtures and variable density (finite-volume solver).** A physics can carry several gases
  that mix without reacting: a carrier gas (air by default) and others with transported mass
  fractions, molecular diffusivities from Fuller's correlation (or your own) and turbulent
  diffusion with Sc_t = 0.7; a gas library (air, N₂, O₂, CO₂, H₂, He, CH₄, NH₃, water vapour,
  propane) and gases of your own. The density is constant, Boussinesq (temperature and composition
  in the gravity term), an ideal-gas mixture at low Mach number (any density ratio: hydrogen
  rising, CO₂ or propane slumping) or a polynomial of temperature. Inlets bring mass fractions and
  can take a mass flow (a leak is an inlet at a mass flow of the gas); *release zones* put a gas in
  at a mass flow inside the domain, as a puff or continuously. Fields: mass and mole fractions, ppm
  and vol-%, density, mixture viscosity, and for flammable gases the fraction of the lower
  flammability limit and the flammable cloud (its volume integral is the flammable cloud volume).
  Commands `density.set`, `species.set`, `species.add`, `species.remove`, `release.set`,
  `release.remove`, `boundary.species`, `boundary.mass_flow`; Studio *Gases and density* under the
  physics; advisor rules for the Boussinesq limit (`bp.species.boussinesq_limit`), buoyancy and
  gravity left off (`bp.species.buoyancy_off`, `bp.species.gravity_off`), heavy gas near the ground
  (`bp.species.heavy_gas_ground`), the turbulent Schmidt number (`bp.species.schmidt`), release
  zone resolution (`bp.species.release_resolution`), a puff in a steady run
  (`bp.species.puff_steady`) and the lattice Boltzmann method ignoring gases
  (`bp.species.ignored_by_lbm`). See
  [docs/models/species-and-variable-density.md](docs/models/species-and-variable-density.md).
- **Cavitation (VOF solver).** A liquid boils where its absolute pressure falls below its vapour
  pressure and condenses where it recovers: the physics becomes the liquid and *Water vapour* on
  the volume-of-fluid solver, with the Schnerr–Sauer, Zwart–Gerber–Belamri, Kunz or Merkle
  mass-transfer model. The absolute pressure comes from a reference pressure at gauge zero (with
  the hydrostatic part when gravity is on); the vapour pressure, reference speed and length are
  automatic (built-in water at 20 °C and sea water at 15 °C, IAPWS and Nayar et al. 2016) and can
  be set. Studio shows the cavitation number σ; runs give *Vapour fraction*, *Mass transfer rate*
  and *Absolute pressure* fields and the vapour volume every step; restarts carry the model's
  state. Command `cavitation.set`, a liquid's `vapour_pressure` on `material.set`; set-up checks
  `cavitation.*` with fixes; advisor rules for the regime from σ (`bp.cavitation.regime`), the
  reference pressure (`bp.cavitation.reference_pressure`), hydrostatics
  (`bp.cavitation.hydrostatics`), the mesh (`bp.cavitation.mesh`), time scales
  (`bp.cavitation.time_scales`) and the empirical models' constants
  (`bp.cavitation.empirical_constants`). See
  [docs/models/cavitation.md](docs/models/cavitation.md).
- **More fluids on a free surface (VOF with three or more phases).** Immiscible fluids between the
  liquid and the gas, each with its own volume fraction (oil on water under air, fresh water on sea
  water, a three-fluid dam break), the fractions summing to one in every cell, each fluid's volume
  kept. Each fluid starts in a layer between two heights or in a box. Command `multiphase.set`;
  Studio *More fluids* under the physics with the fluids heaviest first; checks `multiphase.*`;
  advisor rules for the cells across a layer (`bp.multiphase.interface_resolution`), the density
  ratio (`bp.multiphase.density_ratio`) and the reduced gravity at an interface
  (`bp.multiphase.reduced_gravity`). See
  [docs/models/multiphase-vof.md](docs/models/multiphase-vof.md).
- **Propeller disks and fans (finite-volume solver).** A *propeller disk* zone (the virtual disk /
  body-force propeller of other codes) pushes and swirls the flow in a disk-shaped zone with a
  given thrust and torque, or reads them every iteration from the propeller's open-water curve (KT,
  KQ against J) at the advance speed it sees, with the load across the radius uniform or of optimum
  type (Hough–Ordway), turning either way; a *fan* zone drives the flow through a duct with the
  pressure rise of its fan curve at the volume flow it passes. Neither needs a mesh of the blades
  or a moving mesh. The run shows the *Propeller force* and *Fan force* fields and reports each
  disk's thrust, torque and advance speed, with a rotation rate also J, KT, KQ, efficiency and
  power (and each fan's volume flow and pressure rise) at the end, with a warning when a disk is
  too coarse or a fan runs beyond its curve. Studio: *New zone > Propeller disk* and *New zone >
  Fan*, curve tables with a KP505 (KCS) preset; commands `zone.add` and `zone.set`; advisor rules
  for cells across the disk (`bp.disk.cells`), the advance ratio against the curve
  (`bp.disk.advance_ratio`) and a heavily loaded disk beyond momentum theory
  (`bp.disk.momentum_theory`). See [docs/models/propeller-disk.md](docs/models/propeller-disk.md).
- **Far-field noise: Ffowcs Williams–Hawkings and Curle (finite-volume solver).** A transient run
  records the flow on *source surfaces* (the part's walls, or a permeable sphere, cylinder or box
  round the part and its wake) and carries their sound to *receivers* (points, lines, arcs,
  spheres) with the Ffowcs Williams–Hawkings equation (formulation 1A, walls may move) or Curle's
  compact dipole, with the wind tunnel's stream as convection. Results: pressure signals with their
  thickness and loading parts, narrow-band spectra, third octaves, dB(A) and the overall level,
  with the frequency resolution and the limits of what the mesh and the time step resolve; for
  steady RANS runs the Proudman and Curle surface acoustic power fields show where broadband noise
  comes from. An automatic time step also resolves the highest frequency of interest. Commands
  `acoustics.set`, `acoustics.source`, `acoustics.receiver`, `acoustics.around_part` (sources and a
  directivity arc sized from the part), `acoustics.compute`, `acoustics.spectrum`,
  `acoustics.signal`; *Far-field noise* in both Studio trees, with each microphone's levels,
  spectrum and signal shown below its settings; advisor rules for the solver and a transient run
  (`bp.acoustics.solver`, `bp.acoustics.transient`), the highest frequency
  (`bp.acoustics.max_frequency`), time step and recording interval against it
  (`bp.acoustics.time_step`, `bp.acoustics.sampling`), cells per wavelength at the sources
  (`bp.acoustics.cells_per_wavelength`), record length for the spectrum
  (`bp.acoustics.record_length`) and a compact body for Curle (`bp.acoustics.compactness`). See
  [docs/models/acoustics.md](docs/models/acoustics.md).
- **Lagrangian particles (finite-volume solver).** Droplets, dust, sand, glass beads or bubbles
  carried by the computed flow: *Particles* in a physics switches the model on, *Injectors* (point,
  cone-shaped spray or surface, with one size, a uniform spread of sizes or a Rosin–Rammler
  distribution) release parcels, and each boundary rebounds, sticks or lets them escape. Drag
  (Schiller–Naumann, Morsi–Alexander or Stokes), gravity and buoyancy, optional pressure gradient,
  virtual mass and Saffman lift; turbulent dispersion by a discrete random walk; one-way or two-way
  coupling (particle source in cell). Steady runs track the parcels through the converged flow,
  transient runs move them with every time step. Results: *Particle tracks* in scenes coloured by
  velocity, diameter or residence time, the fates per boundary with residence times, Stokes numbers
  and settling speeds per injector, `particles.json` with each saved solution. Commands
  `particles.set`, `injector.add`, `injector.set`, `boundary.particles`, `particles.track` (track
  through a finished or saved solution) and `particles.fates`; advisor rules for the volume
  fraction against the coupling (`bp.particles.volume_fraction`), the time step against the
  particles' relaxation time (`bp.particles.time_step`), too few parcels
  (`bp.particles.few_parcels`) and Stokes drag beyond creeping flow (`bp.particles.stokes_drag`).
  See [docs/models/particles.md](docs/models/particles.md).
- **Fluid–structure interaction (FSI) (finite-volume solver).** An *FSI coupling* carries a
  structure on wall surfaces of the flow: a flag behind a cylinder, a fin, a panel, a cylinder on
  springs. The fluid's pressure and friction load the structure, the structure deforms, and the
  walls and the mesh around them follow by radial-basis-function mesh morphing with the space
  conservation law kept. Structures: a linear Euler–Bernoulli beam (cantilever, clamped or pinned
  ends), a modal model from a mode file, a rigid body on springs, or an external structural solver
  over FluidCraft's FSI protocol (a process, or a TCP connection). Coupling explicit or implicit,
  with constant, Aitken or IQN-ILS acceleration; steady or transient. The run writes `fsi.csv`
  (coupling iterations, residual, monitor-point displacement, forces, smallest cell volume), plots
  the coupling residual and shows a *Mesh displacement* field. Commands `fsi.add` and `fsi.set`;
  the FSI folder in Studio's tree (and *Couple to a structure (FSI)* on a wind tunnel's part).
  Advisor rules for explicit coupling of a light structure (`bp.fsi.added_mass_explicit`), time
  steps per period of the structure (`bp.fsi.steps_per_period`), morphing that squeezed or folded
  cells (`bp.fsi.morphing_limit`) and steps that ended before the coupling converged
  (`bp.fsi.coupling_unconverged`). See [docs/models/fsi.md](docs/models/fsi.md).
- **Conjugate heat transfer: solids that conduct heat (finite-volume solver).** The inside of a
  closed part becomes a *Solid* that conducts heat, meshed for conduction on its own and coupled to
  the flow's energy equation on every surface it shares with the fluid (made for you); a *Thin
  wall* on wall surfaces conducts through a given thickness and stores heat in time. Each solid has
  a material from a library of common solids (or your own values), a heat source (W/m³ or a total
  in W), a starting temperature and, for its outer surfaces, a temperature, a heat flux, convection
  to surroundings (h, T∞) or adiabatic. Runs steady or transient; the solids' temperatures are
  fields for scenes and the run reports each solid's heat flow into the fluid and its mean
  temperature. Commands `solid.add`, `solid.set`, `solid.material`, `solid.heat_source`,
  `solid.boundary`; advisor rules for the Biot number (`bp.cht.biot`), wall functions at the
  interface (`bp.cht.interface_wall_law`), the solids' time scales in transient runs
  (`bp.cht.time_scales`) and material values out of range (`bp.cht.material_values`). See
  [docs/models/conjugate-heat-transfer.md](docs/models/conjugate-heat-transfer.md).
- **Rotating zones (frozen rotor) and turning walls (finite-volume solver).** A *Rotating* physics
  zone turns at a given rpm about its axis (from the zone's cylinder or set): the flow inside is
  solved in the rotor's frame (multiple reference frames, frozen rotor) with the absolute velocity,
  so pumps, fans, mixers and stirred tanks run steady. Walls can turn with a rotating zone or about
  an axis of their own (*Wall motion*), with the wall shear taken relative to the turning wall. The
  run reports each rotor's torque, shaft power and moment coefficient, and a *Relative velocity*
  field; command `boundary.motion` and a torque report (`report.add` of type moment). Run warnings
  for a still wall inside a zone that is not round, a turning wall that is not round, and a blade
  cut by the zone; advisor rules for the zone's shape and axis, rotor walls left still, frozen
  rotor in transient runs and solvers that do not turn the parts. Sliding mesh is refused with a
  fix back to frozen rotor for now. See
  [docs/models/rotating-frames.md](docs/models/rotating-frames.md).
- **Porous zones and nets (finite-volume solver).** Two new kinds of physics zone hold the flow
  back without resolving what does it. A *porous medium* (packed bed, filter, heat-exchanger core,
  perforated plate) has a viscous and an inertial resistance per principal direction (the
  Darcy–Forchheimer law in Fluent's form; STAR-CCM+'s coefficients convert), given directly, from
  Ergun's correlation for a bed of particles, or fitted to measured pressure drops. A *net or
  screen* (aquaculture nets, screens thinner than any cell) takes its solidity, twine diameter and
  mesh bar length, with Løland's screen model or a Reynolds-dependent one after Kristiansen &
  Faltinsen (2012), across a channel or in open water. New field *Zone resistance*; the run reports
  each zone's pressure drop and force; Studio zone panels with *Net cage (fish farm)* and *Net
  panel* templates; advisor rules for the solver, cells across a zone, the pressure drop per cell,
  the screen model's range, resistances in the wrong units and very resistive zones in steady runs.
  See [docs/models/porous-and-nets.md](docs/models/porous-and-nets.md).
- **Adaptive time steps (finite-volume runs in time).** A physics' *Time stepping* is Fixed or
  *Adaptive (Courant)*: after each step the time step is scaled so that the largest and the mean
  Courant number come to their targets (2 and 0.5), growing at most 1.2 times a step and
  shrinking at once, within a smallest and largest time step you may set. Set it in the physics
  panel or with `value.set` on `time_stepping` (`"adaptive"`, or some of its values such as
  `{"target_max_courant": 1}`). A free surface steps adaptively by itself as before; adaptive
  settings you choose give it its largest Courant number, largest time step and growth. `run.status`
  gives the time step and the largest and mean Courant number of the latest step, and stops
  giving MLUPS (a lattice speed) for finite-volume runs. Glossary: *Adaptive time step*.
- **Periodic pairs and mesh interfaces (finite-volume solver).** Join two surfaces of a region so
  that they carry no boundary condition: a *periodic pair* makes side B the shifted or turned copy
  of side A (channels, pipes, one hill of a row, one blade passage), and a *mesh interface* joins
  surfaces that touch but whose faces do not match (parts meshed apart, refined blocks). Joined
  faces become ordinary internal faces, so every equation couples across them implicitly, steady or
  transient, laminar, RANS, LES or DES. A translational pair can drive the flow with a bulk
  velocity, a mass flow or a pressure drop per metre; the run reports the bulk velocity and the
  pressure gradient it found. Across a rotational pair the velocity turns with the period. Commands
  `periodic.add`, `periodic.set`, `interface.add` and `interface.set`; Studio nodes with side
  pickers; advisor rules for a periodic flow nothing drives, a solver that does not join them and a
  sector angle that does not go into 360°. Groundwork for sliding meshes (rotor–stator) is in the
  solver for developers. See
  [docs/models/periodic-and-interfaces.md](docs/models/periodic-and-interfaces.md).
- **Thermal radiation (finite-volume solver).** Switch on *Radiation* in a physics' heat settings
  and pick the model: P-1, discrete ordinates (S4, S6, S8; any polyhedral mesh) or
  surface-to-surface (view factors by ray casting, for a clear gas). The medium has an absorption
  and a scattering coefficient and a refractive index; walls are grey and diffuse with an
  emissivity (black by default), and inlets and outlets a radiation temperature. Radiation heats or
  cools the gas through the energy equation, adds to the wall heat flux, and insulated walls
  balance conduction against radiation. New fields *Incident radiation*, *Radiative heat source*
  and *Radiative heat flux*; commands `radiation.set` and `boundary.radiation`; advisor rules that
  ask for radiation where it carries the heat (and off where it does not), and warn about P-1 in
  thin gas, ray effects, false scattering and hot walls left black. Restarts are exact. See
  [docs/models/radiation.md](docs/models/radiation.md).
- **Large-eddy and detached-eddy simulation (finite-volume solver).** Pick *LES* or *DES
  (hybrid RANS-LES)* as the physics' turbulence model. LES has the WALE (default), Smagorinsky
  (with van Driest damping) and dynamic Smagorinsky subgrid models; DES comes as SST-DES, DDES
  and IDDES, or Spalart–Allmaras DDES and IDDES. LES convects momentum with bounded central
  differencing and DES with a hybrid central/upwind scheme; the automatic time step follows the
  Courant number. Time statistics (mean, RMS, resolved Reynolds stresses and turbulent kinetic
  energy) start by themselves after two flow-through times and carry on exactly after a restart,
  and uniform inlets can add synthetic inflow turbulence (synthetic eddy method). New command
  `scale_resolving.set`; advisor rules for the Courant number, wall resolution, the grey area and
  the averaging time. Not validated yet: four reference cases are set up (VALIDATION.md); see
  [docs/models/les-des.md](docs/models/les-des.md).
- **Non-Newtonian fluids (finite-volume solver).** A material can take a viscosity law instead of
  a constant viscosity: power law, Carreau, Carreau–Yasuda, Cross, Herschel–Bulkley, Bingham or
  Casson (yield stresses regularised after Papanastasiou). The viscosity follows the shear rate
  cell by cell and face by face, with automatic lowest and highest viscosities that say where
  they come from; Studio's material panel picks the law and plots the viscosity against the
  shear rate. The library gains blood (Carreau), a xanthan gum solution (Cross), drilling mud
  (Herschel–Bulkley) and fresh concrete (Bingham), each with its source. New command
  `material.non_newtonian`, scene fields *Viscosity* and *Shear rate*, and advisor rules for the
  Reynolds number (Metzner–Reed), wall functions, the yield-stress regularisation and viscosity
  held at its bounds. Newtonian runs are unchanged. See
  [docs/models/non-newtonian.md](docs/models/non-newtonian.md).
- **The rules a steady finite-volume run stops at are stopping criteria you can see**, as in
  STAR-CCM+: switching a case to a steady finite-volume solver gives it **Residual limit** (every
  residual below 1e-5, the rule the run used without showing it) and, when nothing limits the
  run yet, **Maximum steps** (2000 iterations). Change them, add more or delete them like any
  criterion; switching back to the lattice solver takes them away again unless you changed them.
  A residual limit can watch some equations only (tick them in its panel, or give `equations`).
  New stopping criterion > **Residuals below…** in Studio; over MCP `stopping.add` with
  `{"criterion": {"type": "residual", "below": 1e-5}}`, and a criterion added without a name takes
  its kind's. Case files from before keep running as they did: opening one adds these two
  criteria where its runs used them, and the Output says so.
- **The inner iterations of a finite-volume run in time are stopping criteria you can see**, as
  in STAR-CCM+: a transient finite-volume case gets **Maximum inner iterations** (20) and **Inner
  residuals below** (1e-5), the rules that ended each time step without showing them. A time step
  is iterated until the residuals of momentum, pressure and the transported variables are below
  the limit, or until it has taken the maximum; then the run goes on to the next time step. They
  end time steps, never the run (so they have no Or/And). Change, switch off or delete them like
  any criterion: without an inner residual limit every time step takes the maximum. New stopping
  criterion > **Maximum inner iterations** or **Inner residuals below…** in Studio; over MCP
  `stopping.add` with `{"criterion": {"type": "max_inner_iterations", "iterations": 10}}` or
  `{"type": "inner_residuals", "below": 1e-4}`. `run.status` gives the inner iterations of the
  latest time step, the maximum and how many time steps took it; the advisor warns when every
  time step of a run ended at the maximum with its residuals above the limit
  (`bp.convergence.inner_iterations`), with a fix that makes the time steps adapt to the Courant
  number. Case files from before keep running as they did: opening one adds the two criteria.
  Glossary: *Inner iteration*.
- **A wind tunnel's boundaries are yours to set up, as in STAR-CCM+.** In Studio's tree,
  right-click a boundary under Regions > Boundaries to change its **Type**, **Rename** it (F2),
  **Split by surface** (one boundary per side or part surface, each with the same settings) or
  **Combine with** another, **Duplicate** or **Delete** it; **New boundary** on the folder adds one.
  Its panel sets its values (an inlet's speed and direction, an outlet's pressure, heat) and ticks
  the surfaces it covers, and the 3D view shows the sides of the tunnel it covers. Agents have the
  same: `boundary.split`, `boundary.merge`, `boundary.set`, `boundary.add`, `setup.rename`.
- **Copy conditions** from one boundary to others (right-click a boundary > *Copy conditions
  to…*, tick the boundaries in the dialog, or All): they get its type and values (inlet
  turbulence, mass flow, heat, radiation, scalars, gases, wind profile, wave damping, wall
  roughness, motion and contact angle, and the dispersed phase's condition too) and keep their
  names and surfaces, in one undo step, as STAR-CCM+'s
  copy and paste of boundary conditions and Fluent's *Copy…* do. A boundary changed back to its
  own type later gets its own values again. Agents: `boundary.copy_conditions {region, from, to:
  [names]}` (`boundary.copy`, its first name, still runs).
- **Turn a part about its centre, and 90° buttons.** A part's placement turns and scales it
  about its centre now, so it turns in place, or about the origin of its file or shape
  (*Turn about* in its panel, which says the order: scaled, then turned about X, then Y, then
  Z, then moved). *90° about X*, *Y* and *Z* turn it a quarter through that point after the
  turns it has, as STAR-CCM+'s *Transform > Rotate* does. New parts take the centre; a part
  saved before keeps turning about the origin, so cases run as they did. The case's one STL
  part has the same placement, in either tree; placed, it becomes a part of its own. A
  lifeboat's hull stays where its file puts it: its body's mass properties are in the file's
  coordinates. Agents: `part.set {name, placement: {translate, rotate, scale, pivot: centre |
  origin}}`; `parts.add` and `parts.set` take a placement's `pivot` too.
- **Initial conditions: from the inlets, as expressions of x, y, z, with a pressure and a
  turbulence, and per region.** The physics' *Initial conditions* offer *From the inlets* (the
  first inlet's flow everywhere, a wind profile's speed at each height; at rest without an inlet,
  which the case check says with a fix) and *Expressions of x, y, z* (each velocity component an
  expression of the position with units, `10 m/s * z / 2 m`), besides a uniform velocity and
  calm water; an *Initial pressure* (Pa) and an *Initial turbulence* (as the first inlet's, as
  before, or an intensity and viscosity ratio of its own). A region's panel gives it a start of
  its own in place of its physics'. Both finite-volume solvers start so. Agents: `physics.set`
  `initial` `{type: from_inlets}` or `{type: field, velocity: [x, y, z]}`; `initial.set
  {physics, initial, pressure, turbulence: {intensity, viscosity_ratio}, turbulence_from_inlet}`;
  `region.initial {region, initial}` (null: its physics' start).
- **Import several files at once, a unit each.** *Import part* opens a dialog with the STL, 3MF
  and STEP files picked: each STL file starts in the unit guessed from its size (mm above 20 of
  its units, else m), which you change per file, with the size it makes shown before you import.
  Each file becomes a part, or each solid of an STL file one (*One part per solid*, named after
  the solid); one STL file still takes the place of the case's part. Parts may be in µm and ft
  too, and a setup-tree case made from the wind tunnel changes its STL part's unit in the part's
  panel. Agents: `geometry.import {files: [{path, unit}], parts: per_file | per_solid}`, `unit`
  `um` and `ft`; a discrete part's `solid` takes one solid of an STL file. Face names stored in a
  STEP file are not kept yet: SolidCraft names the faces it reads.
- **New region, and Assign to region.** Right-click Regions > *New region* adds a region with the
  first region's physics and an automatic domain, whose six sides are one no-slip wall boundary,
  *Domain sides*, to change or split. Right-click a part (or Geometry > Parts) > *Assign to
  region…* picks parts and a region, an existing one or a new one, and whether they get one
  boundary for each surface (named after the part and the surface) or one for all, as
  STAR-CCM+'s *Assign Parts to Regions* does. The surfaces leave the boundaries they were in (one
  left with none goes) and keep their conditions in the new boundaries, else they are no-slip
  walls; one undo step. A region's panel lists its parts. The solvers run the first region only
  so far: another region is checked and says so (rule `region.not_run`), and a part's surface
  in boundaries of two regions is an error. Agents: `region.add {name, physics}`, `parts.assign
  {parts, region, boundaries: per_surface | one}`.
- **Parameters and expressions.** Tools > Parameters at the end of Studio's tree holds named
  values with units (`U_inf = 36 km/h`, or `q = 0.5 * 1.2 kg/m^3 * U_inf^2` from others), with
  their value, description and what uses them in the panel. A small ƒx beside a number makes it
  follow an expression of the parameters (`${U_inf} * cos(alpha)`): the inlet speed and fluid,
  boundary values, starting velocity, gravity, time step, materials, bodies and stopping criteria.
  Units are checked through the arithmetic; misspelt names, loops and units that do not fit are
  named with what to write instead, and a number whose expression stops working blocks the run
  until it is put right. A new value is one undo step with every number that follows it; renaming
  a parameter renames it in the expressions. Commands `parameter.add`, `parameter.set`,
  `parameter.list`, `value.bind` and `value.unbind`; the case file keeps `[[parameters]]` and
  `[[bindings]]` (STAR-CCM+: global parameters; Fluent: named expressions, input parameters).
- **More units to type: power, imperial, pressure, viscosity and moles.** Numbers and parameters
  take W, kW, MW, kJ, MJ, lbf, lb, psi, atm, bar, mbar, hPa, GPa, cP, St, cSt, yd, mi and °F (with
  its offset, as °C); `mol` and `kmol` are a sixth kind of unit, so `kg/mol` is a molar mass.
  Units take brackets and `·` or `*` below the line (`J/(kg·K)`, `W/(m²·K)`). `1,000` is refused
  with what to type instead (a comma is a decimal mark here), and a unit typed in the wrong case
  says which one was meant.
- **One number field everywhere.** The number boxes of the setup panels, derived parts, a part's
  placement, mesh sizes and every X, Y, Z row take a number in the unit shown, with any unit of
  its kind (`36 km/h`, `2 in`, `68 °F`), or an expression of the parameters, which makes the
  number follow them. What a text comes to shows while typing and on hover (`= 16.67 m/s`); a
  text that does not fit stays red with the reason in words ("a length was typed, a speed is
  expected (in m/s)"), and a number out of range is refused with the range in words. Enter, Tab
  or a click elsewhere sets it; Esc puts the old one back (STAR-CCM+: property values with units
  and expressions; Fluent: input fields with units and expressions). A side of a region's domain
  given in part lengths takes a length too (`3 m` for parts 1.5 m long is 2 part lengths), and an
  inlet's angle of attack and yaw angle take any unit of an angle (`0.1 rad`).
- **ƒx on derived parts, a part's placement and mesh sizes.** A derived part's shape (origin,
  normal, centre, radius, corners, ends), where a wind tunnel's part is, how it is turned and its
  scale, and an automated mesh's sizes can follow parameters; a size FluidCraft chooses starts at
  the value it has now. The ƒx box says what an expression comes to in the field's own unit.
  Agents: `value.bind` with node `derived_parts/<part>` (`shape.radius`, `shape.origin.2`),
  `geometry/parts/<part>` (`placement.translate.0`, `placement.rotate.2`, an angle, `placement.scale`)
  or `meshes/<mesh>` with a size's name as `value.set` takes it (`surface_size`). A renamed part
  keeps its bound numbers.
- **Parameters and the step in field functions.** A field function reads the case's parameters
  as numbers in SI units, `$Velocity[0] / U_inf` or `${U_inf}` (where a field has the same name,
  `${U_inf}` is the field), and `n` is the solution's step (the time step, or the iteration of a
  steady run) beside `t`. A parameter's unit carries through: `$Velocity[0] / U_inf` has none,
  `$Pressure - p_inf` is in Pa. A new value of a parameter redraws the scenes that use it
  (STAR-CCM+: parameters in field functions; Fluent: named expressions in custom field functions).
- A unit written on a field function that its expression does not give is named in the field
  picker's tooltip: "written in N, the expression gives Pa", or of another size, "written in kPa,
  the expression gives Pa (1 kPa = 1000 Pa)".
- **Physics zones.** A region can hold physics zones: a porous medium, a propeller disk or a
  rotating frame over a sphere, box or the new cylinder shape. Studio lists them under each
  region's *Physics zones* (right-click *New zone*), and the command layer adds and changes them
  with `zone.add` and `zone.set`. The finite-volume solver takes the force of a zone as a momentum
  source (`fluidcraft_fv::sources`); the models that fill them in follow in the next changes.
- **Laminar compressible flow: friction and wall heat.** The density-based solver can now run
  the laminar Navier–Stokes equations: pick *Laminar (Navier–Stokes)* under **Flow** in its
  panel (or set the physics' turbulence to laminar). Viscosity and heat conduction come from the
  material, and walls hold the gas: each takes a temperature, a heat flux into the gas, or none
  (adiabatic, the default). Forces add friction, and scenes and reports get **Wall shear
  stress**, **Wall heat flux** and **Wall temperature**. The automated mesh gives the walls prism
  layers from y⁺ = 1, sized from the free stream's own density and viscosity. Checked against
  Couette flow heated by friction (exact: shear and heat flux to the printed digits) and the
  laminar flat plate at Mach 2 (compressible similarity solution: skin friction and recovery
  temperature within 0.2 %; VALIDATION.md, "Compressible: laminar flow"). There is no turbulence
  model on this solver yet; a run report says the run is laminar and what that means.
- **Heat flux at a stagnation point, checked.** A new validation case,
  `ns-stagnation-heat-cylinder`, puts the laminar density-based solver at the nose of a cylinder
  at Mach 3.5 (Rudolph's nose in the Santa example) against the stagnation-point similarity
  solution: HLLC within 0.3 % (0.5 % on a finer mesh), HLLE 14 % high because it smears the
  thermal boundary layer. The advisor now warns when a laminar compressible run uses HLLE or
  Rusanov (`bp.physics.laminar_gas_flux`) and offers HLLC; the glossary and the user guide say
  why. A body ten times as large does not settle at its stagnation point yet (the heat flux
  wanders by ±3 %); VALIDATION.md describes it.
- **Sutherland's law in materials.** A material can let its viscosity rise with temperature
  (μ₀ at T₀ and Sutherland's constant S), set in the material's panel. The built-in air has it
  (S = 110.4 K through 1.789·10⁻⁵ Pa·s at 15 °C), and so has the air the wind-tunnel template
  makes; files without it read as before (constant viscosity).
- **Advice for laminar compressible flow.** `bp.physics.constant_viscosity_compressible` warns
  when a laminar compressible run keeps a gas's viscosity constant from about Mach 0.8, where the
  gas by the walls gets hot enough to change it by a tenth or more, and offers Sutherland's law
  for air. On the density-based solver, `bp.physics.laminar_at_high_re` keeps its warning but
  offers no turbulence model, since that solver has none yet. A turbulence model or a transient
  physics on the density-based solver is now a case error with a fix
  (`physics.density_based_turbulence`, `physics.density_based_transient`) instead of a failed
  run. Glossary entries: *Sutherland's law*, *Wall heat flux*, *Wall temperature*, *Adiabatic
  wall*.
- **A density-based compressible solver, first part.** `fluidcraft_fv::compressible` solves the
  Euler equations of an ideal gas (mass, momentum and energy together, as STAR-CCM+'s coupled
  solver and Fluent's density-based one do) on any finite-volume mesh: HLLC (default), HLLE,
  Rusanov and AUSM+-up fluxes, second order with least-squares gradients and the
  Venkatakrishnan or Barth–Jespersen limiter, three-stage Runge–Kutta, and local time steps for
  steady runs. Patches take a free stream, a supersonic outflow, a pressure outlet, a stagnation
  inlet or a slip wall. Every flux keeps the total enthalpy, so stagnation temperatures come out
  right, and HLLC and AUSM+-up switch to HLLE at strong shocks, so blunt bodies get no carbuncle.
  `fluidcraft_case::gas` has the gas relations it rests on: ideal and stiffened gas, Sutherland's
  viscosity, isentropic flow, normal and oblique shocks, Prandtl–Meyer expansion and an exact
  Riemann solver. Checked against the Sod shock tube, an oblique shock on a ramp at Mach 2 and the
  bow shock on a cylinder at Mach 3 (VALIDATION.md, "Compressible flow"). It is inviscid and runs
  steady flow; cases reach it as the next entry says.
- **Supersonic cases in Studio, case files and the MCP server.** *Switch solver > Finite volume,
  density based* runs a case on the density-based solver. A physics now has a *Density* choice,
  *Constant (incompressible)* or *Ideal gas (compressible)*, with the gas's molar mass and a
  reference pressure (101 325 Pa) that pressures are given against, as in STAR-CCM+; γ comes from
  the material's c_p (case files: `equation_of_state = { type = "ideal_gas" }`). New are the flow
  regime *Inviscid*, the boundary *Free stream* (Mach number, direction, pressure and static
  temperature; `type = "free_stream"`) and the flux choice in the solver's panel
  (`method = "fv_density"`, `flux = "hllc"`, `"hlle"`, `"ausm_plus_up"` or `"rusanov"`).
  Switching to the solver makes the physics an inviscid, steady ideal gas; switching back makes
  the density constant again. Inlets become free streams at their speed, outlets let the flow out
  whether it is supersonic or not, and walls and symmetry planes are slip walls. Runs show the Mach
  number, temperature, total temperature, total pressure, density and a schlieren field;
  *Pressure* and forces are relative to the reference pressure, *Absolute pressure* is not. On
  this solver the advisor no longer warns that the density is constant; it warns below Mach 0.3
  instead, where a pressure-based solver does better (`bp.physics.density_based_at_low_mach`),
  and the report says that the run is inviscid, so its forces are pressure forces alone. The user
  guide has a section on supersonic flow, and the glossary explains the new words.
- **Why Rudolph's nose is red: Santa's sleigh at Mach 3.5.** The example `santa`
  (`cargo run --release -p fluidcraft-fv --example santa`) builds Santa, his sleigh and Rudolph
  from simple shapes, meshes half of the scene with the octree mesher and computes the shock
  waves at Mach 3.5 and −10 °C. Air brought to rest in front of a body heats up by V²/(2 c_p), so
  the air at the tip of the nose reaches about 635 °C, past the 525 °C at which things start to
  glow red. `scripts/plot_santa.py` draws the Mach number, temperature and a schlieren picture.
  The shapes come from `fluidcraft_mesh::implicit`, which turns signed distance functions into
  closed STL surfaces (marching tetrahedra).
- **The Santa case, to run in Studio.** The example `santa_case`
  (`cargo run --release -p fluidcraft-api --example santa_case -- --out santa`) sets up the same
  team as a case through the command layer and writes it with its geometry: open
  `santa.fluidcraft.toml` in Studio and press Run (about 380 000 cells, with a refinement zone of
  fine cells around the nose). It has scenes of the Mach number, the temperature and a schlieren
  picture on the plane through the team and of Rudolph's surface temperature, and a point and a
  line at his nose to read the temperature on. The file names its geometry relative to itself, so
  the folder can be moved.
- **The advisor finds far sides that reflect shock waves** (`bp.boundary.reflecting_sides`): from
  Mach 0.7 on the density-based solver, a wall or symmetry plane on the domain's sides gets a
  warning, with a fix that makes it a free stream. The wind tunnel's slip sides are such walls.
- **Refinement zones in the automated mesh** (volumetric controls in STAR-CCM+, bodies of
  influence in Fluent): a ball or a box with cells of its own size, where the flow needs finer
  cells than the part's surface and wake get. In Studio's mesh panel, **Add refinement zone**
  puts a ball at the part to move and size; in a case file or for agents they are the mesh's
  `zones`, and `mesh.plan` lists the cell size each makes (the base size halved until it is at
  most the size asked). A zone that cannot make cells stops the run with the reason
  (`mesh.zone_invalid`); one outside the domain or no finer than the base size gets a warning.
- **Fill mode for field scenes: smooth or cell values.** A displayer coloured by a field has a
  new *Fill* row (STAR-CCM+: the scalar displayer's fill mode). *Smooth*, the default and what
  scenes always showed, carries the cell values to the cell corners and blends them across each
  triangle. *Cell values* colours each piece of a cell flat in that cell's own value, exactly what
  the solver holds, so the cells show. It works on sections, surfaces, isosurfaces, thresholds
  and derived parts, on lattice and polyhedral meshes; contour lines still follow the smooth
  field. In case files and commands it is `fill = "cell_values"` on the colour scale.
- **A warning when the flow is too fast for an incompressible solver.** The lattice Boltzmann
  and pressure-based solvers keep the density constant. The advisor now gives the Mach number from
  the case's speed and fluid (a gas is taken as air at 15 °C, where sound travels at 340 m/s): from
  Mach 0.3 it warns that density changes of about M²/2 are left out, so forces and pressures are a
  first look (`bp.physics.compressibility`), and from Mach 0.7 that shock waves can form and these
  solvers cannot show them, so the result is not the real flow (`bp.physics.shock_waves`). For the
  lattice Boltzmann method it adds that the lattice runs at Mach 0.09 whatever the speed, so the
  result is the incompressible flow. Liquids get no Mach warning, nor does a case without an
  inlet (a drop). `case.get` gives `derived.mach`, `derived.mach_regime` and `derived.mach_note`,
  the HTML report and the command line warn too, and the glossary explains "Mach number".
- **A warning when heat or scalars are set up on the lattice Boltzmann method.** It computes
  the flow alone, so temperature, buoyancy and passive scalars were ignored without a word. The
  advisor now says so (`bp.heat.ignored_by_lbm`) and offers the finite-volume method as a fix (a
  steady run with FluidCraft's choice of turbulence model); the command line warns too.
- **The body's motion is recorded.** A finite-volume run that moves a free body writes one line
  per time step to `body.csv` in its run folder (a run continued from a restart file carries the
  motion before it over).
- **Hull panel pressures from a run.** A free-surface finite-volume run records the pressure on
  the case's hull panels (`panels`, which the lifeboat template makes) after every time step. At
  the first step it lays the panels out as boxes in the body's own coordinates, so they do not
  depend on the mesh: about the panel size (0.25 m by default) along the hull and in height, port
  and starboard apart, at most 5000 for a case. `panels.csv` in the run folder gets each panel's
  area-averaged pressure and wetted area, and `panels.json` describes the panels. A run continued
  from a restart file carries the earlier pressures over. The HTML report lists the panels with
  the highest peaks (peak, its time, 10–90 % rise time, wetted area then), for information, and
  warns when the worst panel's pressure rises within fewer than three time steps, the panel holds
  fewer than four mesh faces, or the record misses part of the run; `report.html` returns them as
  `panels`.
- **Parts in the Studio tree.** Geometry > Parts lists a wind-tunnel case's parts. Its menu
  adds a box, a sphere, a cylinder, an STL, 3MF or STEP file, or a SolidCraft design, and a
  part's panel sets its sizes, file and unit, or design parameters, and its position, rotation
  and scale, and lists its named surfaces. Parts can be renamed (reports on their surfaces
  follow), duplicated and deleted, and every change can be undone. Agents have the same as
  `parts.list`, `parts.add`, `parts.set`, `parts.rename` and `parts.delete`. A part's value
  (`Ball/radius`, `Wing/param.chord`) is an input of Tools > Parameter study and of
  `study.plan` / `study.start`, and each variant makes its parts again. Once a case has parts,
  Import part adds a file as one more part.
- **Forces per part of a wind tunnel made of parts.** The setup of a case with
  `[[tunnel.parts]]` has a part for each of them, with its named surfaces, all in the parts'
  wall, and follows them when a part is added, renamed or deleted (a wall you changed keeps your
  change and takes the new surfaces), or when a part's file names its pieces otherwise (at the
  next command, and when the case is opened or a run starts). Every surface of a part keeps a
  boundary: a wall you deleted comes back for the surfaces no boundary takes. The finite-volume
  automated mesh makes every surface of every part its own patch and meshes each part as a solid
  of its own, so a force or moment report can take one part (`"Sting/*"`) or some of its
  surfaces, and the reports on the parts add up to the force on all of them. A case file saved
  before takes its parts into its setup when it is read. The solids of an STL part that share a
  name are one surface, and spaces and `/` in a solid's name become `_`. The setup's parts of
  such a case are renamed, added and deleted with the `parts.*` commands, also once a boundary of
  your own shows the case in Studio's setup tree, which then lists the parts as well. The first
  `parts.add` keeps an STL part under the name its setup gives it, and reports on its one surface
  follow the surface's new name. A value you locked in an object the template made stays when the
  parts change.
- **STEP files as parts.** A part's file can be a STEP file (`.step` or `.stp`), which
  SolidCraft reads, so it needs SolidCraft installed:
  `source = { type = "discrete", file = "bracket.step" }` in the case file, the same source in
  `parts.add`, Add part > STL, 3MF or STEP file in Studio, or a STEP file dropped on Studio's
  window or given when Studio starts. Each CAD face is a named surface, numbered as SolidCraft
  imports the file. A 3MF file or a SolidCraft design dropped on the window comes in as a part
  too (in a wind tunnel case, and not while a run is going).
- Forces and moments on named surfaces: a force or moment report (or its coefficient) takes
  `surfaces`, such as `["Mast/*"]`, and measures only those surfaces of the part, so the drag of
  the wing and of the mast can be followed apart. The finite-volume solver gives them, free-surface
  runs included, and so does the lattice Boltzmann solver (see the bullet on forces per named
  surface with the lattice solver, below). Studio's report panel ticks the part's surfaces or
  takes a pattern; samples.csv, the HTML report, plots and stopping criteria use them like any
  report, and renaming a part renames it in them.
- Validation cases `fv-cylinder-2d1` (quick tier) and `fv-cylinder-2d2` (standard tier): the
  finite-volume solver on the DFG cylinder benchmarks at Re = 20 and 100, on the checked-in
  coarse mesh. They were example runs before; the README and VALIDATION.md give the remeasured
  numbers.
- `THIRD_PARTY_LICENSES.txt` in every package, generated by `cargo xtask licenses`.
- Help → About FluidCraft in Studio: version, licence, commercial licence, trademarks.
- **Undo says what it takes back, and works during a run.** Studio's new Edit menu, the Undo
  button's hover and the output window name each step in plain words ("Undo: delete report
  "Drag"", "Undo: set inlet speed to 30 m/s"), and `case.undo` and `case.redo` give agents the
  same words. While a case runs, steps on stopping criteria, reports, plots, scenes, derived parts
  or field functions can be undone and redone; any other step waits until the run stops, and
  Ctrl+Z says so in the status bar instead of doing nothing.
- **File > Save a copy…** writes the case to another file and goes on working on its own file
  (`case.save` with `"copy": true` for agents). Ctrl+Shift+S is Save case as…. The window title
  shows the case's folder, and the case's name over the tree shows its whole path on hover.
- **A notice when a run or a background job ends.** A finished or failed run or job brings up a
  notice in the corner of Studio's window with Open results and Show log, and the taskbar button
  asks for attention when Studio is not the window in front. A run you stop yourself gives none.
- **F1 explains what is under the mouse.** Over a field's name or a node of the tree, or while
  typing in a field, F1 opens the Glossary at that word; otherwise at the selected node, as Help >
  What is this? does. Glossary entries the user guide says more about have Read more, which opens
  the guide at that section inside Studio (Help > User guide opens all of it); `help.glossary`
  gives agents the section as `guide`.
- **One menu for every node of the tree.** Every node's right-click menu has the same order: its
  default action (Open or Edit, in bold), New …, Rename (F2), Duplicate (Ctrl+D), Copy (Ctrl+C),
  Paste (Ctrl+V), Delete (Del), what is special to the node, and What is this? (F1). What a node
  cannot do stays in the menu, greyed, with the reason on hover ("Built-in material: duplicate it
  to change it"), and its key says the reason in the status bar instead of doing nothing. The
  keys work on every node (Enter does its default action), the Edit menu has Copy, Paste,
  Duplicate, Rename and Delete for the selected node, and the search (Ctrl+K) finds what its menu
  offers. Menus say "Move earlier" and "Move later" (they said "Move up" and "Move down"). The
  read-only command `node.actions {path}` gives agents the same list, with each entry's command
  and parameters, so they see exactly what the menu offers.
- **Copy and paste of objects.** Copy (Ctrl+C) puts the selected object of the tree on the system
  clipboard as text (`fluidcraft-clip/1` and the object); Paste (Ctrl+V) adds it to this case or
  another, named anew when the name is taken, a boundary or zone into the region pasted on, as
  one step that one undo takes back. What it refers to and the case lacks (surfaces, reports,
  meshes) is left out and listed in the output window. Commands `clipboard.copy {paths}` and
  `clipboard.paste {clip, region}`.
- **Find in the tree.** A filter line above the tree (Ctrl+F, or Edit > Find in the tree) shows
  only the nodes with the words typed in it, with the folders they are in; it also knows what
  STAR-CCM+ and Fluent call things ("velocity inlet" finds the inlet, "under-relaxation" the
  solver, whose Numerics hold it). Chips keep only the nodes
  with a problem, with a value set by you, or with unsaved changes. Esc or × clears it, and the
  folders come back as they were. The tree takes the keyboard after a click or Enter: the arrow
  keys move through it and open and close nodes such as a region (with Ctrl, all that is in
  one), Home and End go to the first and last node, and a letter goes to the next node starting
  with it. The search (Ctrl+K) now also finds derived parts and surface controls.
- **Select several nodes and set what they share.** Ctrl+click adds a node to the selection or
  takes it away, Shift+click picks the nodes of one folder from the last one clicked, Ctrl+A every
  node of the selected node's folder, and Esc or a plain click one node again; the status bar says
  what is selected ("3 boundaries selected"). When they are of one kind, the properties panel
  shows the settings they share (no-slip walls under a solar load: their solar absorptivity and
  transmissivity too): a field whose values differ is empty and says "varies" with the values on
  hover, and what you type there goes to all of them. Their menu (right-click on one of them, or
  the keys) deletes, duplicates or copies them all (refinement zones of a mesh are deleted and
  duplicated together too), switches stopping criteria on or off, gives boundaries one type,
  combines boundaries of one region or gives them the conditions of a boundary you pick (*Copy
  conditions from*), and assigns several parts to a region (*Assign to region…* with them all
  picked); Rename stays one at a time. Each is one step that one Undo takes back. Agents:
  `case.batch {commands}` runs several commands as one undo step and one journal entry, all or
  nothing (when a step fails the case is as before, and the error says which step), and
  `node.actions {paths}` gives the menu of several nodes.
- `fluidcraft --version`.
- Contributor documents: CONTRIBUTING, CODE_OF_CONDUCT, SECURITY, a contributor licence
  agreement, issue and pull request templates.
- When an AI agent adds a plot or a scene to the case Studio shows, Studio opens it as a tab, so
  you watch it appear.
- New screenshots in the README and the user guide.
- The wing study example (`examples/parts/wing_study.fluidcraft.toml`) comes with its SolidCraft
  design, `wing.sc`: a straight wing with a rounded section 12 % of the chord thick and the
  parameters `span` and `chord`. With SolidCraft installed, `fluidcraft study` runs it as it is:
  six design points (two chords, three angles), each under a minute on a desktop GPU.
- **Forces per named surface with the lattice Boltzmann solver.** A force or moment report on
  named surfaces (`Wing/top`, `Ball/*`), or its coefficient, has a value with the lattice
  solver too, on the CPU and the GPU and on refined grids, under the same surface names as the
  finite-volume solver. The surfaces add up to the force on the whole part (on the wing study's
  wing, to within 4e-7 of it on the GPU). A value is the average over the steps of a sample and
  uses gauge pressure. Put the reports in the case before the run starts. A report that names a
  `domain/…` surface has no value with the lattice solver, and the case check says so. Runs
  without such reports compute as before.

- **Frontal area report, and reference values you can see and set.** A new report type,
  **Frontal area**, gives the projected area of the part, or of chosen surfaces, along X, Y or Z
  (m²), from the geometry and without a run (Reports > New report > Frontal area;
  `report.add {"report": {"type": "frontal_area", "normal": [1, 0, 0], ...}}`). Force and moment
  coefficients show the reference area they divide by, "Reference area 0.785 m² (frontal area
  along X)", and take it from the part (automatic, as before), a value, or a Frontal area report
  (`"reference_area": {"report": "Frontal area X"}`); their own reference speed and density are
  optional (`reference_speed`, `reference_density`; the inlet's and the fluid's otherwise). Every
  change goes through `report.add` and `object.set`, one undo step each. `report.get` and
  `run.status` give the reference values each coefficient used and where each came from. Case
  files with a reference area as a number read as before. A coefficient whose area report is gone
  gets a warning with a fix (rule `report.reference_area_report`).

- **Field functions in the tree, through the command layer, and between cases.** A Field
  functions folder in the simulation tree lists them (right-click: New, Open editor, Copy
  expression, Rename, Delete; on the folder Import and Export field functions). A function's panel
  sets its expression and unit, says what it gives and lists what uses it (Used by: scenes,
  derived parts, other field functions). The editor window's add, delete, rename and expression
  changes now go through commands, so each is one undo step and in the journal (they changed the
  case directly). New commands `field_function.set` (expression, unit), `field_function.delete`,
  `field_function.export {path, names?}` and `field_function.import {path}` (TOML; a name the
  case has already is renamed, and the imported functions follow it). A function in use cannot be
  deleted: `field_function.delete` and `object.delete` name what uses it.

- **Report values: every report's numbers in one table.** Double-click the Reports folder (or
  right-click it > Show values, View > Report values, or Search > "Show report values") for a tab
  with a row per report: its latest value, the mean, minimum and maximum over the last quarter of
  the run, unit, number of samples, where the values come from ("run 3", or "geometry" for a
  Frontal area, which has its value before any run) and the reference values a coefficient
  divides by. It updates as the run goes. **Copy** puts the table on the clipboard tab-separated,
  so it pastes into a spreadsheet as rows and columns; **Export CSV** writes it to a file.
  Right-click a report > **Show value** prints "Drag force = 12.31 N (run 3, step 4000)" to the
  Output panel. `report.get` returns the same table (under `table`, and by name under `reports`
  with `min_last_quarter`, `max_last_quarter`, `samples` and `source` added) and works before a
  run; the new read-only `report.compute {names?, run?, step?}` computes reports on request, from
  the session's run, from a stored run (`run`, its number in `results.list`) or at an earlier
  `step`, with a line per report in words; `report.export {path}` writes the table as CSV. The
  report's panel, the plots and the table show the same numbers (four significant digits; the
  full value on hover). The mean, minimum and maximum leave out samples without a value.

- **Display units for reports.** A report's panel has a **Display unit** (its SI unit, a unit of
  the same kind from a list, or one typed in): a force in kN, a moment in kN m, a pressure in bar,
  a speed in km/h or kn, an area in cm². Its values are shown, plotted and exported in it: the
  Report values tab, Show value, the plots and their data, `report.get`, `report.compute`,
  `export.forces`, `report.history` and the HTML report. The values are kept in SI, so it changes
  no result. Agents give `display_unit` to `report.add` or `object.set`; a unit of another kind
  ("m/s" for a force) or one FluidCraft does not know is refused, and in a case file it is a
  warning with a fix (rule `report.display_unit`) while the values show in SI. Parameter studies
  and stopping criteria stay in SI.
- **Plots as pictures and data.** A plot tab's toolbar has **Save picture** (PNG or SVG),
  **Export data (CSV)** and **Copy data** (tab-separated, so it pastes into a spreadsheet; a column
  for time or step and one per series, headed with their units as in "Drag force [N]"); right-click
  the plot > **Show data table** opens the numbers in a window. New commands: the read-only
  `plot.render {name, width?, height?, run?}` returns the plot as a PNG picture (1200 × 600 when
  no size is given) with its axes, series, number of points and latest values, so an agent can look
  at a plot; `plot.export {name, path, format?, width?, height?, run?}` writes it as CSV, PNG or
  SVG (from the file's extension when no format is given). With `run` both draw a stored run of
  the output folder (its number in `results.list`). Studio, the pictures and the HTML report draw
  a plot the same way.
- **A plot's style: title, axes and lines.** A plot's panel has an **Axes** section (the plot's
  title; for the horizontal, first and second axis: title, log scale, a locked range, reversed,
  and how numbers are written: automatic, fixed decimals or powers of ten; on the horizontal axis
  a sliding window that shows only the last part of the run) and a **Series** section (per report:
  axis, colour, line width, dashed, markers, shown). Right-click a plot > **Lock this range**
  (keeps the range you zoomed to), **Log scale** and **Show the last 1000 steps**. The style is
  stored in the case file with the plot (a plot without one draws as before), is set with
  `object.set` on the monitor (one undo step) and follows a renamed report. The HTML report's
  plots use it. A range that cannot be drawn (minimum not below maximum, a log axis locked at zero
  or below), a colour that is not #rrggbb or a line width outside 0.5–10 is a warning on the plot
  (rule `plot.style`), and the plot draws as if it were not set.
- **Generated meshes are kept with the case.** `mesh.make` (Generate mesh) makes a mesh
  object's mesh now and keeps it: runs use it instead of meshing again while it is up to date, and
  the run's output says so ("uses the generated mesh … without meshing again"). When a setting,
  the part or the flow it was made from changes, the next run meshes first and says why
  ("meshing first: the generated mesh "Automated mesh" is out of date (base size changed: 0.250 m
  → 0.200 m)"). `mesh.clear` (Clear generated mesh) forgets it; both are journaled and can be
  undone. The mesh is stored in FluidCraft's own file format (`.fcmesh`) in the folder
  `<case name>.meshes` next to the case file: right away when the case has a file, else when it is
  saved; saving drops the files of meshes the case no longer keeps. Jobs find the mesh too.
- **Import a volume mesh with its unit and a 2D thickness.** Import mesh file opens a window that
  shows what the Gmsh or OpenFOAM mesh holds while you pick the unit its coordinates are in (m,
  cm, mm, µm, in or ft: STAR-CCM+'s Scale Mesh, Fluent's "Mesh Was Created In"): its cells, its domain
  extents along X, Y and Z in that unit and in metres, its surfaces, and a warning when the size
  does not fit the part or the flow, with the unit that would ("the domain is 3200 m long: is the
  unit mm?") and a button to use it. A 2D Gmsh mesh is made as thick as you set (10 mm unless you
  do). The import goes through the new command `mesh.import` (`path`, `unit`, `thickness_2d`,
  `name`), so it can be undone and agents do the same; it returns the extents, the surfaces and
  the warnings. The imported mesh's panel changes the file, the unit and the 2D thickness through
  `value.set` on node `meshes/<name>` (fields `file`, `unit`, `thickness_2d`), where Browse… used
  to change the file directly; a generated mesh goes out of date when they change. Case files
  without a unit read their meshes as metres, 10 mm thick, as before. Parts can be in feet too.
- **An imported mesh's surfaces get boundaries.** On import, each surface of the mesh gets a
  boundary of the first region named after it, its type guessed from its name: an inlet
  ("inlet", "inflow", "in"; the flow comes in normal to it at the tunnel's speed), an outlet
  ("outlet", "outflow", "exit", "out"), a symmetry plane ("symmetry", "sym"), else a wall (a slip
  wall with "slip" in its name). A surface a boundary takes already (named after it, or listing
  it in its Surfaces) keeps that boundary, and the empty front and back of a 2D mesh get none. The
  imported mesh's panel lists its surfaces with their faces, the boundary each goes to (click to
  select it) and its type, which changes there through `boundary.set`; a surface without one has
  **Add boundary**. A renamed boundary keeps its surface, and a boundary's Surfaces list the
  imported meshes' surfaces to tick. `mesh.import` returns the mapping (`boundaries`: surface,
  boundary, type, added) and undo takes those boundaries out with the mesh. A surface of the mesh
  a run would use that no boundary takes is an error of the case check (`mesh.surface_unmapped`)
  with a one-click fix that adds its boundary, where the run used to stop with "mesh surface …
  has no boundary condition". Reading the mesh from another file (`value.set` field `file`) gives
  its new surfaces boundaries too, and Generate mesh refreshes the surfaces of a mesh imported
  before.
- **Check mesh, for any mesh** (STAR-CCM+'s Mesh Diagnostics, Fluent's Check and Report
  Quality). Right-click a mesh, **Check mesh**: an imported, block, automated or sea mesh is made
  or read the way a run gets it and every quality number comes back with its verdict and the limit
  it is judged by: cells, faces and points, the domain extents along X, Y and Z, the smallest and
  largest cell volume, cells with no volume, max and mean non-orthogonality and the faces above
  70°, bad cells, max skewness, and two new checks, **min volume change** (a cell's volume over its
  largest neighbour's, good above 0.01) and **max aspect ratio** (good up to 10000), with the
  mesh's surfaces and their face counts. The answer fills a Quality section of the mesh's panel
  (with a limit column, as the generated mesh's checks now have too) and a line of the Output ("2
  checks to look at: …"). A lattice gives its grids, finest cell size, cells and memory. Agents
  use the read-only command `mesh.check` (`mesh`). A generated mesh the run would use that fails a
  check shows in the run's preflight as a warning (`mesh.quality`) naming each failing check and
  its limit.
- **Meshes in Studio's tree show their cells and whether they are up to date.** Each mesh shows
  "· 1.24 M cells" after its name, or in grey the cells it will have before it is generated
  (exact for a block or a lattice, "about" for an automated mesh), and a warning sign when its
  generated mesh is out of date, whose hover text names what changed. Right-click a mesh for
  **Generate mesh**, **Clear generated mesh**, **Show in a new scene** and **Export mesh** (for
  ParaView or as an OpenFOAM polyMesh folder); a new **Mesh** menu has the same for the selected
  mesh, or the solver's, and Import mesh file. Search (Ctrl+K) finds Clear generated mesh and
  Import mesh file too. The mesh's panel shows the generated mesh's cells, faces and points,
  whether it is up to date, and its quality checks (for every mesh type, not only automated
  ones). A mesh scene shows an up-to-date generated mesh as it opens, without meshing again.
- `mesh.status`: whether a mesh is generated and up to date (and if not, what changed), its
  cells, faces and points, or before meshing the cells it will have (exact for a block or a
  lattice, about for an automated mesh), its quality checks, when it was made and where it is
  stored.
- **Every size of the automated mesh is yours to set, as STAR-CCM+'s default controls.** Besides
  the base size and the prism layer count: the surface and wake cell sizes (in metres, or as a
  percent of the base size that follows it), the growth rate, the target y+ or the first layer
  thickness, the prism layer stretching and the layers' total thickness (in metres or as a percent
  of the base size). All stay automatic until you set one, and what you leave automatic follows
  what you set: set the stretching and the layer count follows, set the total thickness and the
  ratio (else the first layer) makes it; 0 prism layers makes none. In Studio the automated
  mesh's panel lists them as value rows with **Auto** or **set by you** and **Reset**, and a
  "% of base" switch for the sizes that can follow the base size; agents use `value.list`,
  `value.explain`, `value.set` and `value.reset` on node `meshes/<mesh name>`, and `mesh.plan`
  lists the new total thickness and how each size was given. The plan warns when the settings
  cannot all be met, and a case check (`mesh.controls_invalid`) catches values typed into a case
  file that cannot make a mesh. Cases written before open with them all automatic and mesh as
  they did.
- **Surface controls: some surfaces of the parts get a cell size of their own, or no prism
  layers**, as STAR-CCM+'s surface controls and Fluent's local face sizing. They are nodes in a
  **Surface controls** folder under the automated mesh (**New surface control**, F2 renames,
  Delete removes); a control's panel ticks the surfaces it is for and sets their cell size (the
  mesh's, or its own in mm or as a percent of the base size) and prism layers (as the mesh, or
  off). Agents use `mesh.control.add`, `mesh.control.set` and `mesh.control.delete`, and
  `mesh.plan` lists each surface with the cell size and layers it gets. A generated mesh is out
  of date when a control changes what a surface gets ("cell size on Ball/Surface changed").
- **The automated mesh's wake refinement is yours to set** (STAR-CCM+'s Wake Refinement, Fluent's
  body of influence). The automated mesh's panel has rows for it: **Wake refinement** On or Off,
  **Wake direction** +X, −X, +Y, −Y, +Z or −Z (automatic: the flow direction, along the axis
  nearest to it), **Wake length** in part lengths past the parts (automatic: 2), **Spread angle**,
  how much it widens on each side (automatic: 0°, a box; up to 60°, made of a stack of boxes each
  as wide as the wake at its far end), and the wake cell size as before. While the mesh is
  selected the geometry scene shows the wake refinement see-through. Agents use `value.set` on
  node `meshes/<mesh name>` with fields `wake` ("on"/"off"), `wake_direction` ("+x" … "-z"),
  `wake_length` and `wake_spread` (degrees); `mesh.plan` returns them under `wake` with its boxes.
  Left automatic it is the box it always was, so generated meshes stay up to date; in a case whose
  flow comes along another axis than +X the automatic wake now goes that way, behind the parts.
- **Refinement zones are objects in the tree** (STAR-CCM+'s volumetric controls, Fluent's bodies
  of influence). Each automated mesh has a **Refinement zones** folder: **New refinement zone**
  (right-click the mesh or the folder, or the button in the mesh's panel) puts a ball at the
  parts and selects it, and a zone's panel sets its shape (sphere, box or cylinder, switched in
  the same place), its centre or corners along X, Y and Z, its radius and length, and the cell
  size inside, with the size its cells get and about how many. F2 renames, Ctrl+D duplicates (in
  the same place) and Delete removes a zone, and undo takes back each change; Find (Ctrl+F) finds
  zones by name. While a zone is selected the geometry scene and the mesh
  scenes draw it see-through; a mesh scene's section cuts it. Agents use `mesh.zone.add` (`mesh`,
  `name`, `shape` in metres or only its kind, `size`), `mesh.zone.set` (`name`, `rename`,
  `shape`, `size`) and `mesh.zone.delete`. A zone that cannot make cells is reported on its own
  node.
- **Show bad cells.** A mesh scene has **Colour by**: the cell type as before, or a quality number
  of each cell (non-orthogonality, skewness, volume change, aspect ratio, cell volume) with a
  colour bar marking the mesh check's limit; hover a cell for its value. **Show bad cells** draws
  the cells that fail the check (with a quality number picked, those failing its limit) solid over
  a see-through mesh, in 3D as whole cells, the worst first, and says how many there are. The same
  numbers are fields of every field scene (Non-orthogonality, Skewness, Volume change, Aspect
  ratio, besides Cell volume), so Colour by and Threshold cells work on them, also before a run:
  a field scene then shows the generated mesh of the finite-volume solver (`scene.render` makes it
  when it is not generated). **Check mesh** lists the worst cells of each number with the X, Y and
  Z of their centres in the mesh's panel, and the Output says where the worst failing cell is;
  `mesh.check` returns them as `worst_cells` (how many with `worst`, 5 when left out).
- **Meshing progress and Cancel.** Meshes are made in the background: the status bar shows the
  mesher's stage (planning, reading, refining, snapping, adding prism layers, checking) and how
  far through it it is ("Meshing Auto: snapping 60 %") with a **Cancel** that stops it within
  about a second, keeping nothing; the mesh scene waiting for it says the same. A run that needs
  the mesh being made waits for it instead of meshing it a second time. The mesh's panel shows
  the mesher's **Cell limit** (20 million cells, which it never said before), in the warning
  colour when the cells planned come near it; `mesh.plan` gives `planned_cells`, `cell_limit` and
  `cell_limit_text`, and `mesh.status` `cell_limit`. Agents: `mesh.make` takes `wait_s` and,
  while the mesh is still being made, answers with where the mesher is (`state`, `stage`,
  `percent`, `text`); `mesh.status` shows it under `meshing`, and the new `mesh.cancel` stops it.
  Over Studio's control port the wait happens off the window, so it keeps drawing. A mesh too
  large now says "the mesh would have more than 20 million cells, the mesher's limit: a larger
  base size or larger refinement sizes keep it under" instead of pointing at a limit you could
  not change.
- **Physics zones ask the mesh for refinement** (in STAR-CCM+ a volumetric control on the
  region's shape, in Fluent a body of influence). A physics zone's panel has **Refine the mesh
  here**: **Auto** refines the zone's shape by what the zone does (an eighth of the base size in a
  propeller disk, a fan or an actuator line, a quarter in a rotating frame, none in a porous
  medium or a net) and shows the cell size it gives, **Off** makes no finer cells, and **Cell
  size** takes a size of your own (the base size halved until it fits). The refinement is the
  zone's own shape, so it moves with the zone. The automated mesh lists it greyed under its
  **Refinement zones** as "from physics zone <name>" (click it to go to the zone), and the mesh's
  panel shows it beside its own zones with the cells it makes. Agents set the zone's `refine`
  with `zone.add` and `zone.set` ("auto", "off" or {"size": m}; a size of 0 or less is refused);
  `mesh.plan` lists `physics_zones` with each one's cell size, whether it is automatic and why.
- **Mass flow inlet and Volume flow inlet** boundary types (`boundary.type` `mass_flow_inlet`,
  `volume_flow_inlet`; kg/s and m³/s): the finite-volume solver turns the flow rate into one
  uniform velocity from the density and the inlet's area, normal to the faces or along a
  direction you give; one that points out of the domain is refused. The lattice Boltzmann solver
  says it has no such inlet.
- **Total-pressure (stagnation) inlet** boundary type (`total_pressure_inlet`: total pressure,
  optional direction and total temperature): the density-based solver uses its stagnation inlet;
  the pressure-based solver sets the face pressure to the total pressure less the dynamic
  pressure of the velocity there, under-relaxed, so a duct driven by total pressure at the inlet
  and static pressure at the outlet takes the Bernoulli speed. Glossary: *Total-pressure inlet*
  (Stagnation inlet, pressure inlet).
- **Inlet velocity from a profile file** (`boundary.profile`): a CSV with the columns x, y, z, u,
  v, w; each face takes the nearest point or the inverse-distance mean of the four nearest. The
  inlet's panel has *Profile from file* with a file picker; the path is saved relative to the
  case file when the file lies beside it, and a missing or malformed file is an error in the
  case check before the run, naming the line.
- **Walls that slide, and a moving ground.** A no-slip wall's panel has **Wall moves**: *Fixed*,
  *Slides* (a velocity X, Y and Z, m/s: a belt, a lid, a moving floor; only the part along the
  wall counts), *Rotates about an axis* or *Rotates with a rotating zone*. A wind tunnel's −Z face
  (split *Tunnel sides* per surface) has the shortcut **Moving ground at the free-stream speed**.
  Finite-volume runs drag the fluid along (lid-driven cavity checked against Ghia et al.), the
  density-based solver slides flat walls, and the lattice Boltzmann solver says "not yet" in the
  case check. Command `boundary.motion` takes `{"type": "slides", "velocity": [x, y, z]}`.
- **A slip wall is told apart from a symmetry plane.** Both give no flow through and no shear, but
  for heat and passive scalars a slip wall is a wall (adiabatic unless you give it a temperature,
  a flux or a scalar value) and a symmetry plane is a mirror: a heat or scalar condition on it is
  ignored, and the case check says so (rule `boundary.thermal_symmetry`). Glossary entries *Moving
  wall*, *Moving ground*, *Slip wall* and *Symmetry* explain it.

### Fixed
- **A lattice Boltzmann run that blows up has failed.** When the forces stopped being finite, the
  run went on and ended as finished, in the app and on the command line. It now stops with
  *the flow diverged*.
- **`"prism_layers": 0` in `mesh.add` gives a mesh with no prism layers.** It gave the automatic
  number; leave the field out for that.
- **`case.set` refuses `init` on a finite-volume case**, and says how to start the flow at rest
  there. It was accepted and had no effect.
- **A saved state dropped by the keep limit takes its particles file with it.**
- **Studio's banner for recovered work stays a few rows high.** It had a line for every
  interrupted session and could cover half the window. It now shows the three newest, the rest
  behind *Show all* in a list that scrolls, and *Discard all…* asks before throwing them away.
  On Windows, `recovery.list` with many entries also asks once which processes still run,
  not once per entry.
- **`scene.animate` draws the particles of saved states.** It said "this solution has no
  particles" where `scene.render` of one step drew them: only some ways of reading a saved
  solution also read the particle file beside it. Now they all do, the Blender export among them.
- **Finite-volume runs follow `RAYON_NUM_THREADS`.** Linux and macOS runs took every core
  whatever the variable said, which on a small case is much slower than a few threads. A thread
  count set in the case still goes first, and the thread row of the solver says where its number
  comes from.
- **A DEM `fill` that settles no longer drains through the openings before the run.** A silo
  with an open orifice placed 2,200 spheres and started with 195. The openings are now walls
  while the particles settle, and openings again when the run starts; the run's note says so.
- **Lattice Boltzmann: each part added with `parts.add` can be picked by its name** in a
  surfaces displayer, a highlight and Show in scene ("No surface "Body" in this solution"
  before). "Part" still picks all of them, unless one of them has that name.
- **Lattice Boltzmann: forces on a body cut by a face of the domain.** A side force of -1.28 N
  on a cylinder spanning a thin tunnel was the absolute pressure of the fluid pushing on the one
  open end. The force is now counted in gauge pressure, as the forces per surface and the GPU
  already did; a body wholly inside the tunnel is unchanged apart from rounding.
- **A picture of a steady run says "iteration 2000"**, not "step 2000, 2000.000 s": titles,
  "Show time and step", the `{time}` placeholder, Studio's caption and the Blender overlay.
  Results saved by an earlier version still say a time.
- **A horizontal colour bar's panel holds its whole title and its end numbers,** which stuck out
  and could not be read on a light picture.
- **The advisor no longer says "Tunnel sides" reflects shock waves on an imported mesh** that
  has no surfaces there.
- **The flow no longer goes wrong at the edges of a packed bed or a spray.** With two-way coupled
  particles (parcels or DEM spheres) the cell velocities round a jump in the particles' force could
  be far from the flow through the faces: in the fluidised-bed validation case the cells at the
  bed's two ends had 0.4 to 0.6 of the superficial velocity, which the spheres then felt. The
  force now goes through the cells' faces, where the pressure equation balances it, so those
  cells have the velocity continuity gives. The pressure on an inlet face or wall next to the
  particles now includes the half cell of force in front of it. In variable-density runs the force
  is no longer multiplied by the local density over the reference density, so the fluid loses the
  momentum the particles gain.
- **A saved case keeps the paths inside its folder relative.** Save wrote only an inlet's profile
  file relative to the case file. The mesh file, the output folder, the tunnel's STL file and parts,
  the STL files of derived parts, the 3D models of scenes and the mode files of FSI structures
  stayed the absolute paths they had when the case was opened, so a case saved in Studio and then
  moved or copied to another folder still pointed at the old one (the reference projects among
  them). Each path that opening a case takes from the case file's folder is now written relative
  to it, with `/` so that a case saved on Windows also opens on Linux and macOS, when it lies
  inside that folder. A path outside the folder stays as it is, and the case in memory keeps its
  paths. Cases saved before keep their absolute paths until you save them again.
- **The advisor's blockage ratio takes the part's projected area, not its bounding box.** A ball
  in the default lattice tunnel blocked 6.2 % of the cross-section by its bounding box and 4.9 %
  by its disc; the rule `bp.domain.blockage` now uses the frontal area the drag coefficient
  divides by (the bounding box only when the part cannot be read), and so does the domain its fix
  widens to on a finite-volume case. Parts that fill their bounding box, such as a block, are
  unchanged.
- **The run estimate counts the threads the lattice solver will use.** It counted the computer's
  threads, so with `RAYON_NUM_THREADS` set (or a smaller pool) it said "CPU: 32 threads" for a run
  on 8 and estimated the time too short. It now takes the solver's thread pool, as the run's own
  status line does.
- **Free-surface runs built from a case ran laminar whatever the physics said.** The turbulence
  model of a physics with a free surface (k-ω SST in the lifeboat template, a hull in a sea) was
  never switched on in the free-surface solver: the run had no turbulent viscosity, no k and no
  wall y+, and its name did not say a model was on. Now `fluidcraft_fv::vof::case::free_surface_run`
  switches on k-ω SST with the physics' wall treatment, the kinematic viscosity of the liquid, and
  each inlet's own turbulence (the physics' initial turbulence, else the first inlet's, else 1 %
  and ν_t/ν = 10 start the field); the eddy viscosity is in the momentum equation as ρ_mix ν_t.
  The run's fields list Turbulent viscosity and Turbulent kinetic energy (also in the scenes'
  field list before the run starts), the walls' y+ is a boundary field (Wall y+), and the solver's
  name says the model. A moving-body run's outer iterations take the turbulence back with the rest
  of the snapshot (k, ω, ν_t and the wall state), so the model advances once per time step. Laminar
  physics is built exactly as before, bit for bit (the golden hash of fv/tests/vof_unchanged.rs is
  the same). A mesh without a no-slip wall (nothing to measure the wall distance from) stays
  laminar and says so as a warning in the run's summary line, as an overset sea does. With heat,
  a no-slip wall conducts with the eddy viscosity of the wall law (ν_w − ν, the one in the
  wall's momentum flux, none with the low-y+ treatment), not the wall cell's own ν_t, which in
  the log layer carries the wall heat flux many times too high: the wall heat flux, the energy
  balance and the wall temperature of a given heat flux follow it (a constant turbulent Prandtl
  number; the single-phase solver uses Kader's law). *Wall y+* is the wall law's on the wall
  faces the liquid wets and NaN where the gas is: the law takes the liquid's viscosity, so a
  dry hull's y+ means nothing, and the y+ note at the end of the run counts the wetted faces. On
  an automated sea mesh, which has no prism layers on the hull, that note says so (and what to
  read from such a run) instead of asking for a thinner first layer.
- **A case file with reports of its own and no plots gets no plots of reports it does not have.** The
  standard plots (drag coefficient, forces) stayed whatever the file's reports were, and the check
  warned `plot "…" shows report "…", which does not exist` (rule `plot.report_missing`). Each standard
  plot now keeps the reports the file has, one left with none is left out and the residual plot stays;
  plots a file gives are kept as written.
- Studio draws ✓, ⚠, →, ↑, ↓, ✕, ⌘, ≪, ∇, ⟨ ⟩, ⁿ and the other signs its text uses instead of
  empty boxes: egui's fonts lack them (its optional emoji fonts would add only ⚠ and ⌘), so a
  72 KB subset of DejaVu Sans with arrows, mathematical operators, super- and subscripts, check
  marks and crosses fills in after them; text that drew before looks the same. Its licence is in
  THIRD_PARTY_LICENSES.txt. A test fails when Studio's code or the user guide uses a sign with
  no glyph.
- **Reports added while a finite-volume run goes get values.** A point probe, a force on named
  surfaces or a surface statistic added (or changed) while the run went read nothing for the
  rest of the run, without a word; the run now samples it from its next iteration or time step
  on, also when it goes on after it had ended (Run, Step), and its curves in the plots start
  there. Until then the report's panel, the plot and the Report values tab say "starts at the
  next sample"; what the running solver cannot take as it goes (a force on named surfaces in a
  lattice Boltzmann run that started without any, a surface statistic on a derived part made
  since the run started) says "takes effect when the run restarts or resumes". `report.get` and
  `run.status` give the same as `pending`, and `plot.render` gives where a late curve
  `starts_at`. A converged criterion on such a report waits until it has values over its whole
  window: it could stop the run on the few samples it had.
- What Studio copies reaches the system clipboard, so it pastes into other programs and other
  Studio windows: objects of the tree, a field's name in the field functions window, a saved
  state's `--resume` argument. Studio was built without the system clipboard, and a copy pasted
  only inside the same window.
- A time step you set on a free-surface physics was not used: the run took its automatic first
  step and kept it. It now takes yours, fixed (choose adaptive time steps to have it vary). A
  physical-time or flow-through limit of a run whose time step varies (a free surface) stopped
  after as many steps as the first time step gave; it now stops at that simulated time.
- A steady finite-volume run with a physical-time criterion (left from a lattice or transient
  setup) stopped after as many iterations as the criterion had seconds, often one; a
  flow-through criterion silently lifted its 2000-iteration limit. Steady runs ignore both now.
- **"Stop when converged" works on steady finite-volume runs.** The tree gave it the lattice's
  window (half a flow-through, a fraction of a second), which a steady run read as a fraction of
  an iteration, so it stopped the run within the first iterations; and a finite-volume run
  sampled its reports only every few hundred iterations on a small mesh, so a window compared
  two or three samples. A convergence criterion now says what its window counts (`basis`:
  seconds or iterations): on a steady run it is judged over iterations, by default within 0.2 %
  over 100 iterations from iteration 200, the same default in the tree, the advice and
  `stopping.add` (which fills in a window or tolerance left out); on a finite-volume run in time
  over half a flow-through of its own domain (not the lattice's). Finite-volume runs sample every
  iteration or time step, so plots and criteria see each one, and their report forces cost one
  gradient pass per sample instead of one per report. The case check warns when a window holds
  fewer than 10 samples, with a fix (`stopping.window_short`). Switching a case to steady gives
  its convergence criteria in seconds the steady default; an older steady case's criteria, whose
  "seconds" were iterations, say iterations when it opens.
- A rotation rate kept in rpm (a rotating zone's, a rotating wall's) was shown and typed as if it
  were in rad/s: 100 rpm showed as 954.9 rpm, and 100 typed was kept as 10.5 rpm.
- Section planes in field scenes seen face on showed white rectangles and specks where cells
  were missing. The view's near and far planes came out a hair apart for a flat cut, so round-off
  put parts of it in front of the near plane, which clipped them away.
- A log colour scale showed zero as grey, like the negative values it has no place for: zero
  now takes the lowest colour, as values below the range do. Schlieren pictures on a log scale
  had grey blotches wherever the density did not change.
- Annotations wider than the picture ran off its edge: they now shrink to fit, and sit on a soft
  panel of the background colour so they read over dark fields.
- The schlieren colour bar's unit, kg/m⁴, showed a box for the ⁴: the pictures' font has it now.
- A free-surface run with an overset body mesh that moves through the water surface stirred up
  the water beside the body with the default second-order time steps: in a test, a patch sliding
  through still water at 0.2 m/s made currents of 3.9 m/s. After a body mesh hands cells over,
  the α step now first balances the earlier step's fluxes on the cells solved now.
- On Windows, Studio no longer flashes a console window when it rebuilds a SolidCraft part or
  reads a STEP file, starts the job runner, looks for work left by other sessions, opens a file
  or a folder, or opens a result in Blender: the programs it starts get no console window.
- One drag of a number field in Studio made an undo step for every frame that changed the value
  (some 60 for a one-second drag), and could push older steps out of the 200-step history. A
  drag is now one undo step, and so is a burst of typing in one field.
- Deleting something while a case ran said "(Ctrl+Z to undo)", though Ctrl+Z then did nothing
  until the run stopped. The message now says whether undo waits for the run.
- A report whose name has a comma, such as Studio's point probes ("Probe, speed"), split its
  samples.csv header cell in two, so a stored run (the HTML report, studies) read no value for
  it and the wrong column for every report after it. Such names are now quoted in the header,
  and a name with a bracket in it ("Lift [wing]") is found too.
- Lattice Boltzmann runs showed tens of thousands of MLUPS now and then, and the next chunks
  then grew so long that the run went quiet for seconds (no plots, late answers to agents) and
  the run-time estimate of later runs was off. The speed is now measured over the last two
  seconds of the run, and chunks grow at most twofold at a time. The finite-volume solver's MLUPS
  counts the steps a chunk actually did.
- `cargo xtask validate` looked for the solver of the lattice Boltzmann cases in
  `<workspace>/target`, so those cases failed when `CARGO_TARGET_DIR` pointed elsewhere. It now
  looks where cargo built it.
- A shape part with a zero or negative size, or a part placed with a zero scale or a value that
  is not a number, made a part without volume. Making the part now fails with an error that
  names it.
- Studio kept showing a mesh made before a part of the case changed: the mesh did not count as
  out of date. A changed part now asks for a new mesh.
- Opening a case file that names its part by a path relative to its folder made the wind
  tunnel's objects again, so a value you had locked in one of them (`value.set`) went back to
  automatic: the path, taken from the case file's folder, counted as a new part.
- A value you locked in an object the wind tunnel's template made (with `value.set`, such as the
  inlet's turbulence intensity or length scale, or the time step) went back to automatic when a
  new speed, fluid or STL file made the template's objects again. It now stays, and the values it
  implies follow it; what you did not lock still follows the new settings.
- `case.set` answered with the setup as it was before the change (the inlet at the old speed).
  It now answers with the setup as the new settings make it, and names in `setup_conflicts` what
  did not follow them: an object you changed yourself, or a value you locked that could not be
  kept.
- A finite-volume run stopped with "mesh surface … has no boundary condition" when a part's
  surface was in no boundary, though the case check says such a surface is treated as a wall.
  It is now a no-slip wall, as the check says, in free-surface runs too.
- A case file dropped on Studio's window opened at once, and the open case's unsaved changes
  were lost without a word. Studio now asks whether to save them first, as File > Open case
  does.
- Studio's start page showed nothing when a case could not be opened (Open case…, a recent
  case or a file dropped on the window): the error went to the Output panel, which the page
  hides. The page now shows it under its title.
- Studio's Heat and scalars row in the setup tree showed none of its issues (a material without
  thermal data, buoyancy without gravity): they sit one level down, on the physics' energy. It
  shows them now, with the advice about heat.
- File > Import STL… (and Import part in the command palette) could change the part while a
  run was going. Studio now refuses that until the run stops, as the toolbar's Import part
  already did.

- **Finite-volume coefficients divide by the part's frontal area, as the lattice solver's do.**
  Force and moment coefficients of finite-volume runs took the bounding box's rectangle across
  the flow (Y × Z) as their reference area instead of the part's shadow along X. For a sphere
  that rectangle is 27 % larger than the circle, so its drag, lift and moment coefficients came
  out at 0.785 of the lattice solver's, 21 % low; they now come out 27 % higher than before and
  agree. A box facing X is unchanged, and so are coefficients with a reference area of their own.
  One function now gives the reference area and length to both solvers, the Frontal area report
  and Studio's panels.
- **Reports of ended runs use the reference values the run used.** A run keeps its reference
  density, speed, area and length (and the values of Frontal area reports) in its `run.json`, and
  the HTML report and studies read them back. Before, the area was worked back from the drag
  coefficient column and the reference length taken as the square root of the area, so moment
  coefficients without a reference length of their own differed from Studio's: by 13 % for a
  sphere on the lattice solver, 41 % for a 10 m × 5 m frontal box on the finite-volume solver.
  Runs from before 0.10 are read as before.
- FluidCraft keeps one connection to the GPU drivers per process instead of opening and closing one
  for every run and GPU check. This should prevent a lock-up seen in the test suite on Windows with
  an NVIDIA driver when GPU devices were opened on several threads at once; the fix has not yet been
  confirmed on that machine.
- **Pressure coefficients and total pressure measured from the free stream (density-based
  solver).** The solver's *Total pressure* was absolute while its *Pressure* is gauge, so the
  *Total pressure coefficient* was off by the reference pressure over the dynamic pressure: 2.79
  at Mach 2 where 2.44 is right (+0.36; +2.2 at Mach 0.8). *Total pressure* is gauge now, like
  *Pressure*, and a new field *Absolute total pressure* gives the absolute value, for the total
  pressure recovery across a shock (p₀₂/p₀₁). A run whose free stream is at a non-zero gauge
  pressure (high altitude) now reads 0 for the *Pressure coefficient* in the undisturbed stream,
  and `p_ref` in field functions is that pressure. Lattice Boltzmann, pressure-based and
  free-surface runs are unchanged, and no solver state changes: forces, residuals and restarts
  are the same. The glossary and the user guide say which models read the reference pressure.
- **Scalars, gas mixtures and cavitation fields can be picked before a run.** Pickers, probes,
  surface and volume reports, exports and field functions knew a physics' passive scalars, the
  fields of its gas mixture (mass fraction, mole fraction, ppm, vol-%, specific heat, fraction of
  LFL, flammable cloud, and the density of an ideal gas) and its cavitation fields (vapour
  fraction, mass transfer rate, absolute pressure) only once a run had made them, and a probe or
  a surface or volume report on a scalar or a gas field was refused with "the case has no field",
  also after the run. They are listed from the case now, and the density-based solver's *Absolute
  total pressure* with them. A test runs each kind of case and checks that every field listed
  before the run is the one the run writes.
- **Alpha sub-steps are a setting of the free-surface time stepping.** The sub-steps of the water
  surface (see *Alpha sub-stepping for free-surface runs* above) could be set only by someone who
  knew the key: the physics' Time stepping had no row for them and the `value.set` text did not
  name them. A free-surface physics has an *Alpha sub-steps* row now (a whole number; 1, the
  default, is none), `value.set` on `time_stepping` takes `{"max_alpha_substeps": 8}` (8.0 too) and
  keeps the other values of the free surface's time stepping, and the glossary and the user guide say
  how it works: the most sub-steps a flow step may take, for a plain two-phase run. The interface
  scheme, the gradient limiter, the pressure tolerances and the other free-surface numerics are
  not case settings yet.
- **A saved state opens with the reference values of its run.** A restart file or a `.vtu` file
  opened from File > Saved states…, the time bar, `results.open`, `scene.show_state`,
  `scene.animate` or an export had made-up reference values (air at 1 m/s: 1.2 kg/m³, 0 Pa,
  1.5e-5 m²/s, 1 m and 1 m²), so the *Pressure coefficient*, *Total pressure coefficient*,
  *Skin friction coefficient*, the acoustic power level and `p_ref` and the other reference values
  in field functions divided by them. A water run at 2 m/s opened from its `.vtu` files showed a
  pressure coefficient about 3300 times too large (998 · 4 / 1.2). A saved state now opens with the
  density, speed, area and length its run kept in `run.json`, and with the pressure and viscosity
  that runs keep there from now on. What the run did not keep (a run from before, a program's
  `.vtu` file) comes from the open case, as a live snapshot of that case takes it, and the Output
  says so; only with no case either are the values made up, and it says that too. A fields file
  kept its own reference values all along and is unchanged. The restart file of a single-phase
  finite-volume run also opened with its pressure over the density (the file keeps p / ρ, and the
  state called that Pa); it now shows Pa, as the live fields do, with the density of the run's
  reference values.
- **The case check says what the finite-volume run would refuse.** A case could pass the check
  and the run then stop at its start with a message: the wrong way round for an agent (through
  MCP) or a user who asks the check first. With the density-based solver, conducting solids,
  periodic pairs or mesh interfaces, and particles gave no error (the advisor only warned about
  the pairs, and said the run "leaves them out or stops"), and neither did an FSI coupling with
  the Eulerian multiphase model. Conducting solids with the Eulerian model were red, but only
  through `solid.needs_energy` and `eulerian.energy`, whose fixes undid each other and neither of
  which named the solids. Each now has an error with a fix: `solid.density_based`,
  `periodic.density_based` and `particles.density_based` (fix: the pressure-based finite-volume
  solver; the hint gives the other way out), and `solid.eulerian` and `fsi.eulerian` (fix: switch
  the Eulerian model off). The other refusals at the start of the run were covered already, by
  `solid.free_surface`, `fsi.solver`, `fsi.free_surface` and `particles.free_surface`. A new test
  builds each case, asks the check, hands the same case to the run builder and takes the fix.
- **A free-surface run writes Wall y+ as a cell field too.** The free-surface solver gave the walls'
  y+ only on the wall faces, so a scene could not colour the hull by it, and the advisor's check
  of the wall y+ after a run (`bp.mesh.wall_y_plus`), which reads the cell field, never saw it
  for a ship case: an agent that asked `advice_list` after a run of the KCS hull with prism
  layers got no word on the first layer's y+. Each wall cell now holds the largest y+ of its wall
  faces the liquid wets, and every other cell (a hull cell that is dry all over too) holds NaN;
  the scenes offer the field before the run starts, and the post-run y+ advice covers ship cases
  (on the automated sea mesh, which has no prism layers on the hull, it says so instead of asking
  for a thinner first layer, as the note at the end of the run does). The boundary field and that
  note are as they were, and the results do not change.
- **Advice after a run through MCP has the checks of the finished run.** The advisor's checks
  that read the fields a run ended with (the wall y+ against the wall treatment, the laminar share
  of a transition run, the age of the air, the resolved Courant number, a non-Newtonian fluid at
  its viscosity bounds) had them only in a session with live scenes, that is in Studio. The MCP
  server's headless session and the command line kept none, so `advice_list` after a run left
  those checks out without a word. Every run now hands its final fields to the session.
- **The MCP server forgives an agent's usual slips and says where it stands.** A dogfood run (an
  agent driving the server over stdio as Claude Desktop does) found where agents lose time. The
  advisor's fixes name a command with a dot (`case.level`) and the server answered `no tool`: the dot
  now counts as the underscore, and a name that is no tool names the closest ones (`case_levl`: did
  you mean `case_level`?), also from `tool_schema`. A parameter error (`invalid type: string
  "freestream", expected struct InitOpts`) ends with `see tool_schema {tool: "case_set"} for the full
  schema`, after the tag and values of a tagged enum, or the fields of a struct, when the message
  names it (also for a step of `case_batch`); a nested object or array sent as a string of JSON is
  taken as the object or array it spells (also in the steps of a batch). A client may start the headless server in a folder it cannot write to (Claude Desktop on
  macOS: `/`), where the first `run_start` failed with `Permission denied` and relative paths went
  somewhere unexpected: the server now moves to `FluidCraft` in the home folder, says so on stderr,
  and `session_info` reports the `working_folder`. The instructions and prompts told the agent to
  poll `run_status {wait_s: 30}`, which returns at the first news (agents called it hundreds of
  times, 3.6k characters each): they now say `{wait_s: 50, until_end: true}`, which waits for the
  end of the run for up to 50 s, inside the 60 s many clients give a call. The instructions also
  carry a short validated range (the prompts sent the agent to `VALIDATION.md`, which Claude Desktop
  cannot read), how to colour a density-based run's scenes (Mach number, schlieren with a fixed
  range), that `derived` describes the lattice (`mesh_plan` has the finite-volume cells against their limit)
  and that paths should be absolute. The compact tool schemas no longer point to `tool_schema` for
  an enum they show in full.
- **The advisor no longer gives a false sense of safety.** A recorded agent session ran a 1 mm
  sphere in air at 20 m/s on the lattice (Reynolds number about 1370, 16 and 24 cells across): the
  lattice switched its Smagorinsky large-eddy model on to stay stable, the drag coefficient came
  out 0.66 to 0.70 against about 0.4, and the advisor still said "Ready to run" and then "Valid
  simulation". A new warning, `bp.mesh.lattice_under_resolved`, now fires exactly where the case's
  `derived.les` says the lattice switched the model on: forces are indicative only, with the
  validation's numbers (a sphere at Re 1000 on 16 cells per diameter: 0.75 against about 0.44), so
  the case stays "Against best practice" until it is resolved or accepted with a reason. The
  `bp.mesh.lattice_resolution` text said a sphere is 5.8 % off at 12 cells and 2.9 % at 20, which
  are Re 100 numbers; it now says so and that a higher Reynolds number needs more cells. Four more
  corrections, each from the same sessions. A force or moment about zero (the lift of a symmetric
  body, 1e-6 N beside a drag of 1e-4 N) could never be "settled" because it was judged against its
  own mean (drifts of 142 % and 379 % for a lift of 0.009 N beside a drag of 225 N); it is now
  judged against the largest force or moment of its kind in the case, and the message says so.
  The shock-wave warning (the lattice at Mach 2) said to use the density-based solver but gave no
  fix; it now has one, "Use the density-based solver". `advice.accept` took anything: a misspelt
  rule got "errors must be fixed", and a wrong node (`meshes/lattice` for `meshes/Lattice`) or
  advice that was not firing was accepted without a word and then did nothing. It now checks that
  the rule exists (and offers the closest rule ids if not), that it is not an error, and that it
  fires at that node now (and lists the nodes where it does if not). And the checks of a finished
  run no longer disappear when you only go on with it: new stopping criteria, more flow-throughs
  and `run.more` keep them, while a change of the physics, mesh, solver, reports or flow takes
  them away as before, and the verdict's next step then says that the case changed since the run
  and to run it again, where it used to say to run the case.
- **Six dead ends of the command layer now say why and how out.** A run of the MCP server found
  them. A part that could not be made (its file gone, SolidCraft not installed) is
  an error on the part (`geometry/parts/Wing`, rule `part.not_made`; a warning when the run uses
  an imported mesh and needs no part), so `case_get`, `case_check` (the geometry folder, the
  next step) and the verdict say why the case has no geometry, and `run.start` makes the part
  again once its cause is fixed; the same for the file of an imported STL part. Before, only a
  note of `case_open` did. `derived` no longer shows lattice cells, memory, LES switch and time step for a finite-volume
  case (`mesh.plan` has its cells); `reynolds` and `mach` stay. A results folder, case file or
  part file that cannot be used is named by its absolute path, and the folder error says
  `case.set {"out": "<an absolute folder>"}`. `run.more {"steps": N}` runs the steps also when the
  run ended at a stopping criterion, as `run.step` does; without steps the error names the
  commands that go on (`case.set {"flow_throughs": …}` for the flow-throughs, `object.patch` for
  the others) instead of "change it". The schema of `case_set.cells` says 8 to 1024, as the
  command does. `case.set {"fluid": …}` with the fluid the case has no longer marks the physics
  as changed by you, so a later speed still reaches it, and the conflict message names the
  command that sets the object.

## [0.9.2] – 2026-12-01

Studio scenes: contour lines, background colour, text overlays, lighting presets and 3D arrows.
Force reports pick their direction as ±X, ±Y, ±Z or any vector. Render in Blender (Cycles
pictures and videos of field scenes).

## [0.9.1] – 2026-12-01

Studio uses X, Y and Z for every position and direction. Derived parts: rows of parallel planes,
sample grids, thresholds, several isosurface values, line probes along an axis. Camera position
by value, editable 3D velocity planes, streamline step settings, line widths, colour-bar titles.

## Before 0.9.1 (2026-11-27 to 2026-11-30)

Internal test builds, summarised:

- **Solvers:** GPU lattice Boltzmann (D3Q19 TRT, D3Q27 cumulant, static and dynamic local
  refinement, double precision); finite-volume SIMPLEC/PIMPLE with k-ω SST, Spalart–Allmaras,
  realizable k-ε and Wilcox k-ω, all-y+, low-y+ and wall-function treatments, γ transition model and
  automatic turbulence-model choice; VOF free surface, wave forcing zones; energy equation, passive
  scalars and Boussinesq buoyancy.
- **Meshes and motion:** block meshes, Gmsh and OpenFOAM import, automated mesh with prism layers,
  IGES import; 6-DOF motion, overset meshes and morphing meshes.
- **Studio:** simulation-tree workbench, live scenes and monitor plots, derived parts and
  constrained streamlines, best-practice advisor and validity ladder, restart files, autosave and
  resume, parameter studies and HTML reports.
- **Agents:** MCP server sharing Studio's command layer.
- **Validation:** `cargo xtask validate` with documented cases from Poiseuille flow and the DFG
  cylinders to NASA TMR, ERCOFTAC T3A, de Vahl Davis and free-surface reference cases.
