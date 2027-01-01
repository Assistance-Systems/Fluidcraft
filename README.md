<div align="center">

# ![FluidCraft](site/assets/fluidcraft.svg)

**Open-source CFD that is easy to get started with: your AI agent can set it up for you.**

A desktop CFD workbench with lattice Boltzmann and finite-volume solvers, written in Rust,
checked against published benchmarks, and guided by a best-practice advisor.
Made by [Thomas Bjørnson Larsen](https://github.com/ThomasBLarsen) with AI.
Connect Claude, Codex or Cursor over MCP and ask in plain words; it imports the part, sets up
the case, runs it and reads the result, while the advisor checks every step.

[![Download: Windows, Linux, macOS](https://img.shields.io/badge/download-Windows%20%7C%20Linux%20%7C%20macOS-0078D6)](https://github.com/Assistance-Systems/Fluidcraft/releases/latest)
[![Docs](https://img.shields.io/badge/docs-fluidcraft.io-2b7489)](https://fluidcraft.io)
[![Status: alpha](https://img.shields.io/badge/status-alpha-orange)](#status)
[![Licence: AGPL-3.0-or-later](https://img.shields.io/badge/licence-AGPL--3.0--or--later-blue)](LICENSE)
[![Good first issues](https://img.shields.io/github/issues/Assistance-Systems/fluidcraft/good%20first%20issue?label=good%20first%20issues)](https://github.com/Assistance-Systems/fluidcraft/labels/good%20first%20issue)

![A sphere in the virtual wind tunnel, rendered in Blender from a FluidCraft run](docs/images/ball-tunnel.jpg)

</div>

## Try it in five minutes

1. Download the package for your system from the [latest release](https://github.com/Assistance-Systems/Fluidcraft/releases/latest) (Windows installer or ZIP, Linux AppImage, macOS build) and start `fluidcraft-studio`.
2. On the start page click **Wind past a ball**, then press **Run**. The **Before you run** window says how many cells, how much memory and about how long it takes on your machine.
3. Read the drag coefficient in the box above the tree and the advisor's verdict. Treat it as a first look on a coarse grid: compare it with a textbook value for a sphere at the same Reynolds number and expect a difference. The [first-run tutorial](docs/tutorials/00-first-run.md) walks through it.

Windows is the most tested platform. Linux and macOS packages are built on every release but have had much less testing, so tell us what breaks: [open an issue](https://github.com/Assistance-Systems/fluidcraft/issues/new/choose).

## What it is

FluidCraft is a computational fluid dynamics (CFD) program for engineers who want numbers you
can check without first spending a month learning the tool. You import a part, pick a fluid and a
speed, and press Run. The setup is checked against published CFD guidelines before and after the
run, and the solvers come with documented validation cases you can rerun yourself, including
the ones that do not match the published data yet.

* **FluidCraft Studio**, a desktop workbench with a simulation tree, live scenes and monitor plots.
* **Two solvers.** New cases use finite-volume RANS with an automated mesh. The finite-volume
  solver supports steady and transient RANS with k-ω SST, Spalart–Allmaras, realizable k-ε and
  Wilcox k-ω, plus γ transition, VOF free surface, energy and buoyancy. The lattice Boltzmann
  solver runs on the GPU or CPU with TRT and cumulant collision and local refinement. It takes
  trees, filters, fans and propeller disks in the flow, and carries smoke, gases and heat.
* **Around your parts or inside them.** The automated mesh fills the space around a car or a
  building, or the hollows of a pipe, a valve or a tank. Boundary values can be functions of
  position and time, solids that touch pass heat to each other, and trees and hedges can stand
  in the wind.
* **Model validation.** LES and DES have partial validation. See [docs/models](docs/models/)
  and [VALIDATION.md](VALIDATION.md) for the status of these and other models, including Reynolds
  stress models, combustion, radiation, conjugate heat transfer, particles and fluid–structure
  interaction.
* **A best-practice advisor** that warns when a setup goes against published guidance (ITTC,
  ERCOFTAC, NASA TMR, …), explains why, and offers a fix. It is rule-based and runs locally.
* **AI agents welcome:** an [MCP](https://modelcontextprotocol.io) server lets Claude, Codex,
  Cursor and other agents set up, run and read simulations through the same commands as the GUI,
  with the advisor checking the setup and the run ([how to connect one](docs/ai-agents.md)).
* **Reports and pictures:** HTML reports, parameter studies, ParaView (VTK) export and
  photo-realistic renders in Blender (installed separately).

## About

FluidCraft is an open-source CFD workbench made by **Thomas Bjørnson Larsen**, an engineer, together
with AI coding agents (Claude Code): the agents wrote the code, and he set the direction, chose what
to build and reviewed the results. It is made by Assistance Systems AS and released as free
software under the AGPL. Its sister program is
[SolidCraft](https://solidcraft.io), an open-source CAD program: a SolidCraft design can be the part
you run a simulation on.

**The two solvers.**

* The **lattice Boltzmann** solver is built for the GPU (Vulkan, Metal or DirectX 12, so NVIDIA,
  AMD, Intel and Apple cards) and also runs on the CPU. It needs no meshing step and refines the
  grid locally around the part.
* The **finite-volume** solver supports RANS turbulence, free surface, heat and buoyancy, and
  a density-based solver for supersonic flow. Version 0.13 extends GPU support to eligible
  Spalart–Allmaras, realizable k-ε, fixed-body free-surface and compressible cases.
  See [known limits](docs/known-limits.md) for device and model restrictions.
  In Studio, **Run on** offers Auto, GPU and CPU. Auto selects the GPU for eligible meshes with
  at least 50,000 cells. Cases the GPU cannot run fall back to the CPU and report why.
* Both share one app, one case file and one validation suite. Today a single fluid run uses one of them.

**Multi-domain.** FluidCraft is built to couple solvers from different fields of physics in one
simulation. Built today, validation still to be run: fluid–structure interaction, conjugate heat
transfer, particles carried by the flow, and moving bodies (6-DOF, overset and morphing meshes; not
validated for free-fall drops or hull resistance yet). Coupling a lattice
Boltzmann and a finite-volume solver in one simulation is an aim, not built yet. The
[model pages](docs/models/) and [VALIDATION.md](VALIDATION.md) say what exists and what is checked.

**Where it is going.** More physics and validation first, then broader finite-volume GPU support,
several GPUs in one machine, and clusters. See [ROADMAP.md](ROADMAP.md).

## What's new in 0.14.0

* **Fidelity and the cost before Run.** Draft, Standard and Final set the cell sizes of an
  automated finite-volume mesh and when a steady run stops. Before you press Run, Studio shows the
  cells, memory, time and device. After the run, the answer stands above the simulation tree: the
  drag, the force and whether they have settled, with a button to run again at the next fidelity.
* **The flow inside your parts.** Pipes, ducts, valves, manifolds and tanks: set a region's
  "Where the fluid is" to "Inside the parts", or use the new **Flow inside a part** card, which makes
  a case that is ready to run with the pressure drop as its answer.
* **More physics in the lattice solver.** Trees, hedges and forests, wind comfort round buildings,
  gusts, and walls that take the friction of the law of the wall, rough or moving (the road under a
  car, its wheels, a belt). Boundary values can be functions of position and time, and solids that
  touch pass heat to each other.
* **Advancing layers**, a mesher for parts with sharp edges, as a fourth choice in the automated
  mesh's *Mesher* row. It is new: compare a result such as drag with the standard mesh.
* **Sturdier runs.** Runs that were lost, or gave wrong answers without a word, in cases ordinary
  use meets are corrected (see the release notes). **If you come from 0.13.0 or earlier, run
  finite-volume cases again, and lattice cases above a Reynolds number of 500 000.**
* **More validation against measurements:** a car, simple shapes, a building, a wing section, and
  parts that turn (a disk, a stirred tank, a propeller, a fan and a turbine).
* **On Linux,** Studio names a missing keyboard library and the command that installs it, instead of
  crashing at start.

The [release notes](https://github.com/Assistance-Systems/fluidcraft/releases/tag/v0.14.0) list every correction.
The [changelog](CHANGELOG.md) has the rest.

## Status

**Alpha.** FluidCraft works end to end, but it is young: expect rough edges, missing features
and changes to the case file format. Bug reports are very welcome.

**What has been checked.** The [catalogue](validation/README.md) lists 257 cases. Of these, 79 are
verified against exact or manufactured solutions, 27 are validated against published data,
47 are partial matches and 104 await validation or miss their targets.
[VALIDATION.md](VALIDATION.md) reports the results and the misses.

**Written by AI: do not trust it, test it.** The code was written by AI agents directed by one
engineer. Most of it has not been read line by line by a human. Every validation case can be
rerun with one command from source, `cargo xtask validate` (a few minutes; see below). More under
[How it is built](#how-it-is-built), and in the [FAQ](docs/faq.md).

How far the results can be trusted depends on the physics. Laminar flow, natural convection
and turbulent heat transfer on plates and in channels are validated against published
benchmarks. The turbulence models are partly validated: on the flat plate they match NASA's
results with the first cell at y⁺ ≈ 1 or in the log layer, but separated, transitional and
buoyant turbulent flows still miss parts of the measurements. Turbulent lattice Boltzmann (LES)
has the friction right between walls and in pipes, and the drag of a car-like body, but not its
lift. Ship resistance is not validated yet, and the free-fall drop only partly. The table below
and [VALIDATION.md](VALIDATION.md) say where FluidCraft misses, and by how much. The lattice
Boltzmann solver and the pressure-based finite-volume solver with a constant density are
incompressible: above about Mach 0.3 (100 m/s in air) their results leave out density changes
and, from about Mach 0.7, shock waves, and the advisor warns. The pressure-based solver can let
air compress (an ideal gas, with heat, up to about Mach 0.8, laminar or k-ω SST; partly
validated). For supersonic flow, the density-based solver treats air as an ideal gas
and captures shock waves. It runs steady or in time, and is inviscid, laminar or turbulent: laminar runs give friction
and wall heat flux, and k-ω SST (wall-resolved, the first cell at y+ of about 1, no wall functions) gives turbulent
boundary layers. Turbulent supersonic flat plates at Mach 2 and 5 (NASA TMR) are validated; other
turbulent supersonic flow is not. Up to 0.13.0, a turbulence model gave wrong heat and friction at
walls much hotter or colder than an ideal gas, or than a fluid whose viscosity follows the
temperature; 0.14.0 corrects it (see the
[release notes](https://github.com/Assistance-Systems/fluidcraft/releases/tag/v0.14.0)).

**Not for safety-critical work.** Do not base safety, design-approval or certification decisions
on FluidCraft results. The free-fall drop is not validated, so take its slamming pressures as a
first look only.

Windows x64 is the main platform today. Linux and macOS are packaged by the release workflow
but less tested; macOS is untested, and feedback is wanted.

## Checked against published data

Three complete [reference projects](examples/reference-cases/README.md) are ready to open in
Studio: plane Poiseuille flow, the Re = 100 lid-driven cavity, and the Re = 20 DFG cylinder.
Each includes its mesh, setup, reports, plots and comparison values. Open its
`case.fluidcraft.toml` and press Run; the same files are exercised by the API regression tests.

Each row is a published benchmark. The cases are in [validation/](validation/README.md), and
`cargo xtask validate` reruns them; a few of the numbers below come from finer grids or from
examples, which VALIDATION.md names. [VALIDATION.md](VALIDATION.md) has the sources, grids,
tolerances and every miss.

**Validated**: within the case's tolerance of the reference. **Partial**: some quantities match;
the row says which do not. **Not yet**: it runs, but misses the reference. **Example runs**:
checked in an example, not yet a case that `cargo xtask validate` reruns.

| Case | Solver | Result | Status |
|---|---|---|---|
| Cylinder, Re = 20 (DFG 2D-1) | LBM | C_D −0.01 %, C_L +0.33 % at 40 cells per diameter (Δp −1.5 %) | Validated |
| Cylinder, Re = 100 (DFG 2D-2) | LBM | Strouhal number inside the benchmark band; peak C_D +1.1 %, peak C_L +1.8 % | Validated |
| Sphere, Re = 100 | LBM | C_D +2.9 % at 20 cells per diameter, against a correlation good to a few percent | Validated |
| Cylinder, Re = 20 (DFG 2D-1) | FV | C_D −0.01 % and Δp +0.14 % on the coarse mesh the suite reruns; C_L within 3 % on the finer meshes of the example | Validated |
| Cylinder, Re = 100 (DFG 2D-2) | FV | Peak C_D +0.03 %, Strouhal number −2.3 %, peak C_L −3.5 % on the coarse mesh the suite reruns; on the example's finer mesh peak C_D and Strouhal inside the band, peak C_L 1.2 % below it | Validated |
| Lid-driven cavity, Re = 100 (Ghia et al.) | FV | Centreline velocity within 0.005 | Validated |
| Turbulent flat plate (NASA TMR), four turbulence models | FV RANS | C_f within 3.4 % of NASA's codes with the first cell at y⁺ ≈ 1 or in the log layer (k-ω SST within 1.5 %); up to 8 % off in the buffer layer (y⁺ 3–10) | k-ω SST validated, three models partial |
| Backward-facing step, Re_H = 36 000 (NASA TMR) | FV RANS, SST | Reattachment 1.6–2.2 % past the experiment (NASA's CFL3D with the same model: 4.5 %), 0.15–0.18 H short of CFL3D's; C_f within 4 % of CFL3D | Partial |
| Transition, ERCOFTAC T3A | FV RANS, γ model | Transition ends at Re_x 2.6e5 (measured 2.7e5) but starts 13 % late; the low-turbulence T3A− misses | Partial |
| Ahmed body (a simple car), slants of 25° and 35° | FV RANS, SST, automated mesh | Drag −11 % and +2.5 % on the mesh the program picks by itself. Lift at 25° −30 %. With half the base size and the wind tunnel's still ground −2.8 % and −5.9 % there. Hardly any lift at 35°, as measured | Partial |
| Simple shapes in the wind (Hoerner): disc, half balls, cone, cubes | FV RANS, SST, automated mesh | Drag 1 to 6 % too high for the disc, the cubes and the half ball with its flat side first, +19 % for the cone and −27 % for the half ball with its round side first | Partial |
| Wind on the 6 m cube at Silsoe | FV RANS, SST, automated mesh | Front +8.0 %; the suction on the roof 41 % too weak and on the back 34 % | Partial |
| Rectangular wing, span 6 chords, NACA 0012, Re = 3.2 million (NACA, 1931) | FV RANS, SST, automated mesh | Lift +8.4 % and drag +13 % at 8°, +10 % and +31 % at 4°. With half the base size +3.9 % and +5.3 %, +0.7 % and −0.5 % | Partial |
| Wing section NACA 0012, Re = 6 million (Ladson) | FV RANS, SST | Lift within 3 % up to 15°. Drag +5.1 % at 0°, +17 % at 10° and +40 % at 15° | Partial |
| Natural convection, Ra 10³–10⁶ (de Vahl Davis) | FV, energy | Mean Nusselt number within 0.4 % on the finest grids (the suite reruns Ra 10³–10⁵) | Validated |
| Turbulent heat transfer: heated plate (Kays & Crawford), heated channel (Gnielinski, Dean) | FV RANS, energy | Stanton number +3 to +7 % (resolved) and +1 to +3 % (wall function) up to the correlation's range, Nusselt number within 6 % of Gnielinski, friction factor −1 to +8.5 % of Dean; the references are textbook correlations, good to about 5–10 % | Validated |
| Turbulent buoyant plume (Shabbir & George) | FV RANS, buoyancy | Self-similar, but 14–22 % too narrow | Partial |
| Ship propeller P4119; model wind turbine NTNU T1 (blades in the grid) | FV RANS, SST, rotating zone, a grid of its own | At the design points: propeller thrust −2 %, torque +1 %; turbine power 0 %, thrust −3 %. Weaker away from them: the propeller's thrust −10 % at J = 0.89, the turbine's power −5 % at its slow end and −21 % at its fast one | Partial |
| Axial fan FAN-01; stirred tank with a Rushton turbine | FV RANS, SST, rotating zone (the tank also with a sliding mesh), a grid of its own | Fan: shaft power +1 to +8 %, pressure rise 8 % too high at the design flow and up to 21 % off away from it. Tank: power number +3, −4 and −15 % for thick, middle and thin blades, and +2, −6 and −7 % on a finer grid; −2 % for the middle ones turning past the baffles (sliding mesh) | Partial |
| Paddle that stirs thick to thinner liquids, in a tank without baffles (formulas made from measurements: Kamei et al.; Hiraoka et al.) | FV, laminar, rotating zone on half the tank | Power number between the two formulas in the thickest liquid (−11 and +4 %), −11 % at Re 10, +6 % at Re 100 | Partial |
| The same wind turbine without its blades in the grid: a disk on its blade elements, three turning lines of force | FV RANS, SST | Disk: power +5 % and thrust +1 % at the design point, +3 and −4 % at its slow end, +27 and +13 % at its fast one, on 181 000 cells. Lines: power +18 % on 68 000 cells and +10 % on 346 000 at the design point | Partial |
| Savonius wind turbine (Sandia; Ferrari et al.) | FV, k-ω SST, sliding mesh in time | Power +0.3, +0.7 and +8 % at three speeds (measured); torque in two dimensions within 1.3 % of the calculation | Partial |
| Turbine of three blade rows (UTRC, measured for NASA) | FV RANS, SST, rotating zone and two mixing planes, a grid of its own | Force round the axis on the three rows −4, +4 and +2 % at the design flow; the pressures round their airfoils 0.25 or less off on average, of a range of 5 to 7 | Partial |
| Cylinder that turns in a stream (Mittal & Kumar; Padrino & Joseph); wheel that rolls along the ground (Terrington et al.) | FV, laminar, walls that turn and slide | Cylinder: lift within 0.3 % and torque within 1.6 % at three and four times the stream's speed. Wheel: means of drag, lift and moment within 0.2 % where it sheds vortices, two dimensions; as wide as high, drag +2 and moment +5 % | Validated |
| Elliptic cylinders that turn in a stream (Lua et al.; Gupta et al.) | FV, laminar, sliding mesh in time | Drag and lift within 2.6 % of both calculations | Validated |
| Taylor's vortices between a shaft and its casing (Jones; Moser et al.; Marcus) | FV, laminar, a wall that turns, rotational periodic slice | Speed of the rings within 0.4 % (1.6 % just above the threshold), torque within 0.2 % | Validated |
| Disk turning in a closed casing (Daily & Nece) | FV RANS, SST | Torque −1 to +7 % at Re 10⁶–10⁷, four gaps | Validated |
| Supersonic flow: shock tube (Sod), oblique shock at Mach 2, bow shock on a cylinder at Mach 3 (Billig) | FV, density-based | Exact shock relations within 0.02 %; stagnation pressure within 0.6 % and temperature within 0.2 %; stand-off of the bow shock 7.5 % beyond Billig's correlation | Partial |
| Dam break (Martin & Moyce) | FV, VOF | Water front within 4 % over the first four column widths, and at most 8 % ahead over fourteen (time origin fitted, as in the paper) | Validated |
| Wedge water entry, 30° (Zhao & Faltinsen) | FV, VOF | Peak pressure within 5 % and force within 3 % on three grids | Validated |
| Wedge drop tests (Zhao, Faltinsen & Aarsnes; TalTech 3D wedge) | FV, VOF, motion | Force and keel pressure rise with the measured shape and timing, but peaks are too high (1.4 to 1.5 times the measured force in the 2D drop) | Partial |
| Single impacts (Chung & Ooi, Tests 1–2) | DEM | Contact time, largest overlap and force within 0.01 % of Hertz for four materials; the paper's Tests 3–8 not run as it sets them | Partial |
| Silo discharge (Beverloo) | DEM | 55 125 spheres: fitted C = 0.591 and k = 1.83, inside the literature's range; flow rates 7–19 % below the central curve | Partial |
| Fluidised bed (Ergun; Wen & Yu) | FV with DEM | Fluidises at 3.0 times Ergun's velocity, because the flow equations carry no volume fraction yet; momentum conserved to 0.2 % | Not yet |
| Square cylinder, Re = 22 000 | LBM, LES | C_D −11 %, Strouhal +20 % on 10 cells per side | Not yet |
| KCS hull resistance (Tokyo 2015 Case 2.1) | FV, VOF | In progress | Not yet |

## How it is built

FluidCraft is written by AI coding agents (Claude Code) working under the direction of one
engineer. Work started on 27 November 2026. Changes were pull requests from agent sessions, merged
by the maintainer after the quality gates and the quick validation tier had passed
([validation/README.md](validation/README.md)). The agents write the solvers, the app, the tests
and the validation cases. This repository starts at the first public alpha: the history of the
first two weeks stayed in a private repository, so the history here begins at version 0.10.0.

So do not take the code's word for it: rerun the validation (`cargo xtask validate`) and compare
with the published data yourself. Where FluidCraft misses, [VALIDATION.md](VALIDATION.md) says
by how much.

## Download and quick start

Get the package for your system from the
[latest release](https://github.com/Assistance-Systems/Fluidcraft/releases/latest).
Choose the Windows x64 installer or portable ZIP, the Linux x86-64 AppImage or `tar.gz`,
or the macOS build for Apple silicon or Intel (untested). No compilation is needed.

**What you need**

| | |
|---|---|
| Windows | Windows 10 or 11, 64-bit; a DirectX 12 or Vulkan graphics card for the GPU solver |
| Linux | x86-64, with a Vulkan driver (Mesa or the NVIDIA driver) for the GPU solver, and `libxkbcommon-x11` |
| macOS | Apple silicon or Intel (Metal); untested |
| No GPU | It runs on the CPU, more slowly |
| Memory, lattice Boltzmann | Studio's estimate is 160 bytes per cell (TRT, single precision; 224 with cumulant collision). By that estimate alone about 50 million cells fit in 8 GB of graphics memory and about 100 million in 16 GB (about 35 and 70 million with cumulant collision). Approximate: the system and display need memory too, and the driver limits one buffer, which typically caps a grid at a few tens of millions of cells. *Before you run* says whether a grid fits |
| Memory, finite volume | Studio's estimate is 5 kB per cell: about 1.5 million cells in 8 GB. Measured on the CPU only, on meshes of 42 000 to 1 million cells; graphics cards are not measured systematically yet. *Before you run* says what a case needs |

**Windows**

1. Run `fluidcraft-<version>-windows-x64-setup.exe` (installs for your user only, no administrator
   rights, with Start-menu entries), or unzip `fluidcraft-<version>-windows-x64.zip` anywhere and run
   `fluidcraft-studio.exe`.
2. Check the installer or program under **Properties → Digital Signatures**. The expected
   publisher for a signed Windows release is **ASSISTANCE SYSTEMS AS**.
3. Start Studio and click the example **Wind past a ball** on the start page, then press **Run**:
   the velocity field and the drag update live. The [first-run tutorial](docs/tutorials/00-first-run.md)
   walks through it in ten minutes. For your own part, choose **New case** and give it an STL, 3MF or
   STEP file: **Wind tunnel** for the flow around it, **Flow inside a part** for a pipe, a duct, a
   valve or a tank, **Wind on a building**, **Wind comfort round buildings** for the wind in the streets of
   a map or a model, or **Cooling a hot part**.
4. To check the installation, run one of the `Quick test` files in the `tests\` folder. The
   `validation\` folder reruns published benchmarks, and `documentation\` holds the user guide.

**Linux:** make the AppImage executable and run it, or unpack the `tar.gz`. **macOS:** unpack the
build for your Mac. It is not notarised yet: try to open the app, then allow it under System
Settings > Privacy & Security > Open Anyway. Or see [Building from source](#building-from-source).

## Screenshots

Studio starts in light mode and remembers your choice under View → Theme.
Use Workspace to switch between Model, Inspect and Focus.

![The wing example in Studio's Model workspace with the part framed in the geometry view](docs/images/studio-workspace.png)

The dark-theme pictures show the example *Wind past a ball* at Draft fidelity on four CPU cores,
so the numbers are indicative.

![From the start page to the wake of a ball in FluidCraft Studio, sped up](docs/images/sphere-run.gif)

![The finished run in Studio: the speed on a plane through the ball and its wake, the answer above the simulation tree, and the results ribbon](docs/images/studio-run-dark.png)

| | |
|---|---|
| ![Vortices in the wake of the ball: a Q-criterion isosurface coloured by speed](docs/images/studio-vortices-dark.png) | ![A monitor plot of the drag coefficient](docs/images/studio-drag-plot-dark.png) |

The start page has ready-to-run examples (supersonic flow around Santa and Rudolph, the wake of a
ball, the tip vortices of a wing, water through a pipe bend, a house behind trees, a chip with a heat
sink), each with its pictures already set up, and a new case starts from a template:

![Studio's start page: six examples with a picture each, the tutorials, and a card for each kind of new case](docs/images/studio-start-page-dark.png)

Before a run, Studio says what it will do and how long it should take, and checks the setup:

![The Before you run dialog: fidelity, grid, memory, device and time, and advice that forces from the quick lattice solver are indicative at this speed, with a button that switches to the finite-volume solver](docs/images/studio-before-you-run-dark.png)

## AI agents (MCP)

<p align="center"><img src="docs/images/agent-chat.png" width="560" alt="A recorded chat with an AI agent, shortened: it imports a ball, sets up a case, the FluidCraft advisor says the grid is too coarse and gives a fix, the agent applies it, runs the case and reports a drag coefficient 9 % above the textbook value."></p>

<p align="center"><sub>A recorded session, shortened. The tool calls and the advisor's answers are FluidCraft's own output; the agent's first and last lines were written by a script.</sub></p>

When Studio is open, the agent drives that window. Here a script plays the agent over MCP. It
imports a ball from an STL file, sets the speed, asks the advisor and what a run costs, runs the case
at Draft fidelity and reads the drag. That took a minute on four CPU cores; the film is sped up:

![An agent imports a ball, sets up the case, runs it in Studio and reads the drag, with each command shown under Output, Agent](docs/images/agent-in-studio.gif)

`fluidcraft-mcp`, in every package, is a [Model Context Protocol](https://modelcontextprotocol.io)
server. Connect Claude Code, Claude Desktop, Codex, Cursor, VS Code or another MCP client to it
and ask in plain words: *"What is the drag on this bracket at 30 m/s?"* When Studio is open the
agent drives that window, so you watch it import the part, set up the case and run it, and you
can take over at any point. Without Studio it runs headless.

The agent does not need to know CFD best practice by heart: it asks the advisor, which checks the
setup and the run against published guidance, gives the reason and the source for each point
and a fix as a command, and places the case on a ladder from *Cannot run* to *Verified*.

```sh
claude mcp add fluidcraft -- /path/to/fluidcraft-mcp
```

[docs/ai-agents.md](docs/ai-agents.md) shows how to connect each client, what a first session
looks like and how the advisor loop works. The [user guide](docs/user-guide.md#ai-agents-mcp)
has the full list of tools.

## How it compares

[docs/comparison.md](docs/comparison.md) sets FluidCraft beside OpenFOAM, SimScale, Ansys Fluent
and Simcenter STAR-CCM+, with sources. In short: the established programs have
far more validated physics, decades of industrial use, cluster scale and support you can call,
and several now connect to AI agents over MCP too. FluidCraft is a young alpha; what it adds is
that it is free and open, that the advisor's rules are open and cite their sources, and that
anyone can rerun its validation from source.

**Measured against OpenFOAM.** On three classic 2D cases (lid cavity, backward step, DFG cylinder) FluidCraft
gives about the same answers as OpenFOAM, but is still 1.05 to 1.8 times slower on one core, and OpenFOAM
scales better over several processes. Numbers and caveats: [docs/openfoam-benchmark.md](docs/openfoam-benchmark.md).

## Documentation

The documentation lives in this repository, next to the code, so it is reviewed and versioned
with every change. It is also published at [fluidcraft.io](https://fluidcraft.io).

| Start here | |
|---|---|
| [First run in 10 minutes](docs/tutorials/00-first-run.md) | Nothing to prepare: open an example, run it, read the result |
| [User guide](docs/user-guide.md) | Studio, the simulation tree, the case file, the command line, meshes |
| [AI agents (MCP)](docs/ai-agents.md) | Connect Claude, Codex or Cursor and how the advisor loop works |
| [Physics models](docs/models/) | One page per model: what it does, how to set it up, limits |
| [Parts and SolidCraft](docs/parts.md) | Geometry, named surfaces, parametric parts |
| [Validation](VALIDATION.md) | Every benchmark, how it was run and where FluidCraft misses |
| [Comparison](docs/comparison.md) | FluidCraft beside OpenFOAM, SimScale, Fluent and STAR-CCM+ |
| [FAQ](docs/faq.md) | Short, honest answers: AI-written code, licence, platforms, privacy |
| [Roadmap](ROADMAP.md) and [changelog](CHANGELOG.md) | Where it is heading and what changed |

## Building from source

You need a recent stable [Rust toolchain](https://rustup.rs).

```sh
cargo run --release -p fluidcraft-studio        # the desktop app
cargo build --release --features gpu            # the command-line solver with GPU support
cargo xtask validate --tier quick               # the quick validation suite (minutes)
```

The [user guide](docs/user-guide.md) covers the simulation tree, the case file, the command line
and the advisor. [ROADMAP.md](ROADMAP.md) shows where the project is heading.

## Contributing

Contributions are welcome: bug reports, validation cases, documentation and code. Start with
[CONTRIBUTING.md](CONTRIBUTING.md) and the issues labelled
[good first issue](https://github.com/Assistance-Systems/fluidcraft/labels/good%20first%20issue).
Please follow the [code of conduct](CODE_OF_CONDUCT.md), and report security problems as
described in [SECURITY.md](SECURITY.md).

## Getting help

* **Questions and show-and-tell:** [GitHub Discussions](https://github.com/Assistance-Systems/Fluidcraft/discussions).
* **Bugs:** [GitHub Issues](https://github.com/Assistance-Systems/Fluidcraft/issues), or Studio's
  *Help > Report a problem*, which builds a report you read and send yourself.
* **Common questions:** the [FAQ](docs/faq.md).

No source code is taken from OpenFOAM or other CFD codes, not even translated: methods come
from papers, textbooks and public documents, which are cited. The rule is the same for people
and for AI agents (see [CONTRIBUTING.md](CONTRIBUTING.md)).

## Support the project

FluidCraft is free and open. If it saves you time, you can [buy me a coffee on Ko-fi](https://ko-fi.com/thomasblarsen), or help with a Claude subscription, which is what builds most of it. A commercial licence for companies is available on request: contact@fluidcraft.io.

## Licence

FluidCraft is free software under the
[GNU Affero General Public License v3.0 or later](LICENSE). You may use, study, change and share
it; if you distribute it, or offer it to others over a network, you must share your changes under
the same licence.

**Commercial licence.** If the AGPL does not fit your use, for example to embed FluidCraft in a
closed-source product, a commercial licence is available on request:
contact@fluidcraft.io.

Third-party components keep their own licences; they are listed in `THIRD_PARTY_LICENSES.txt`
in every package.

## Trademarks

FluidCraft is not affiliated with, endorsed by or sponsored by Siemens, Ansys, OpenCFD, the
OpenFOAM Foundation, SimScale or any other CFD vendor. Simcenter STAR-CCM+ is a trademark of Siemens. Ansys Fluent is a trademark of
Ansys, Inc. OpenFOAM is a trademark of OpenCFD Ltd. SimScale is a trademark of SimScale GmbH.
Claude is a trademark of Anthropic. Other names are trademarks of their respective owners. They are mentioned only to describe compatibility and familiar terminology.

## Acknowledgements

The TalTech wedge drop data are from Tallinn University of Technology (Data in Brief, CC BY 4.0).
Benchmark references are listed per case in [validation/references.md](validation/references.md).
