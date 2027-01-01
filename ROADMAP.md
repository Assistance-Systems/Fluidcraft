<a href="README.md"><img src="site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# FluidCraft roadmap

The long-term goal is an open-source CFD platform that could one day stand next to STAR-CCM+ and
Ansys Fluent. Today it is an alpha with much less validated physics. The aim: the clearest user
interface we can build, ready-made packages for Windows, macOS and Linux, GPU speed, and a public
validation suite so anyone can check that the results are right.

## Architecture

| Layer | Choice | Why |
|---|---|---|
| Language | Rust throughout | One language for solver and UI, memory-safe, compiles to native code for all three OSes and to WebAssembly |
| Solver core | `fluidcraft` library crate | Used by the desktop app, the command-line tool and a future SolidCraft plugin alike |
| GPU | wgpu compute shaders (Vulkan, Metal, DX12) | One kernel for NVIDIA, AMD, Intel and Apple GPUs, no CUDA lock-in |
| Desktop app | `fluidcraft-studio`, egui + wgpu | The app and the solver can share the GPU, so results can be shown live while the run goes on |
| Case files | TOML (`*.fluidcraft.toml`), versioned | Human-readable, diff-able, runnable headless: `fluidcraft run` for lattice Boltzmann cases, the MCP server for the others |
| Results | VTK for ParaView today; own format later | Works with existing post-processing tools from day one |
| Meshing | LBM: Cartesian grid built automatically from STL, with local refinement. FV: face-based polyhedral meshes (`fluidcraft-mesh`) from the built-in octree mesher with prism layers, Gmsh or OpenFOAM | No meshing step for LBM users; the FV solver accepts any cell shape |
| Distribution | GitHub Actions builds release packages for Windows, macOS (Apple silicon and Intel) and Linux when started by hand | Users never compile anything; no build runs automatically |
| Licence | AGPL-3.0-or-later; a commercial licence on request | Keeps derivatives open; the commercial licence covers closed-source use |

## Phases

1. **Platform skeleton (done).** Workspace split into solver library, CLI and desktop app.
   FluidCraft Studio: import STL, set up a wind tunnel, run on GPU or CPU, live views and drag
   plot, save and open cases, export VTK and CSV. Release packages for all three OSes.
2. **Turbulence (in progress).** Done: cumulant collision on D3Q27, static and dynamic local grid
   refinement, and the law of the wall, validated on turbulent flow between walls and in a pipe.
   Open: turbulent validation on bodies, the square cylinder at Re = 22 000, the Ahmed body and
   the NACA 0012 lift curve (the finite-volume solver runs the last two).
3. **Validation suite (done, growing).** Every benchmark as a documented, runnable case with
   reference data, set-up, grid study and tolerances (`validation/`, `cargo xtask validate`),
   reported in VALIDATION.md together with the cases that do not match yet. It runs locally,
   and on GitHub when started by hand.
4. **Post-processing and workflow (mostly done).** Done: 3D scenes with slices, isosurfaces and
   streamlines, force and moment reports, parameter studies, HTML reports and Blender renders,
   and STEP files as parts (read through SolidCraft). Open: a live link to SolidCraft.
5. **More physics (in progress).** Done: energy equation and buoyancy, free surface (VOF) and waves,
   6-DOF motion with overset and morphing meshes, hull panel pressures from a run, the flow inside
   pipes, ducts and tanks, boundary values that vary with place and time, heat between solids that
   touch, and trees and hedges in the wind, which stand with fans, propeller disks and porous media
   in the lattice Boltzmann solver too. Built, with validation cases set up but not run yet:
   conjugate heat transfer and fluid–structure interaction with a large-deflection elastic solid,
   rotating zones, sliding meshes and mixing planes, propeller and blade-element disks, actuator
   lines and fans, porous zones, radiation and solar loads, gas mixtures, reactions and fires,
   temperature-dependent and non-Newtonian viscosity (also in the turbulence models), cavitation and
   heat in the free surface, the mixture and Eulerian multiphase models with bubble sizes and heat
   between the phases, particles, spray, colliding spheres and wall films with icing, noise, static
   and dynamic mooring lines, LES and DES with a free surface and more turbulence models
   ([docs/models](docs/models/)). Open: running those validation cases, and validating the free-fall
   drop and ship resistance.
6. **Scale-out (started).** The finite-volume solver is being moved onto the GPU (linear solvers and
   operators done, a first transient free-surface step in review). Next: the rest of the solver,
   then several GPUs in one machine, then MPI across machines with domain decomposition.
7. **Finite-volume solver (done, being validated).** An incompressible, pressure-based solver
   (SIMPLEC and PIMPLE) on polyhedral meshes with k-ω SST, Spalart–Allmaras, realizable k-ε and
   Wilcox k-ω, γ transition, VOF, energy and buoyancy, and an octree mesher with prism layers
   that reads STL and 3MF with named faces. It shares the app, case files and validation suite
   with the LBM solver. The turbulence models are partly validated (VALIDATION.md).
8. **Compressible flow (in progress).** Done: a density-based solver for an ideal gas (HLLC,
   HLLE, AUSM+-up and Rusanov fluxes) that captures shock waves, checked against the Sod shock
   tube, an oblique shock and a cylinder's bow shock, and run from case files in Studio and the
   MCP server, with the Santa case to try it in Studio; laminar flow with friction and wall heat
   transfer (Sutherland's law), checked against Couette flow, a flat plate at Mach 2 and the
   heat flux at the stagnation point of a cylinder at Mach 3.5. A pressure-based solver for all
   Mach numbers is under way: its first step (an ideal gas from Mach 0 to about 0.8, with heat,
   laminar or k-ω SST, steady or in time) is built; shock capturing is the second step. Open:
   a stagnation point that settles on large blunt bodies, real gases, a compressible air cushion
   for the free surface, and domain size advice for supersonic flow.

9. **Structures and other simulation tools (idea, not started).** A finite-element solver for
   structures, so that fluid–structure interaction does not depend on simple structural models,
   and other simulation tools that fit the same workbench. Not planned in detail; the order
   follows what users ask for.

## Known limits today

* Turbulent lattice Boltzmann (LES) is validated between walls and in a pipe only, not on bodies:
  treat its forces at high Reynolds numbers as indicative (VALIDATION.md, section 6).
* The RANS models are partly validated: separated, transitional and buoyant flows miss parts of
  the measurements, and with the first cell in the buffer layer (y⁺ 3–10) the wall friction can
  be off by up to 8 %.
* The lattice Boltzmann solver and the pressure-based solver with a constant density are
  incompressible. Above Mach 0.3 (about 100 m/s in air) their results leave density changes out,
  and from about Mach 0.7 they miss shock waves; the advisor warns. The pressure-based solver can
  let the gas compress (an ideal gas with heat, up to about Mach 0.8, laminar or k-ω SST, without
  shock capturing; partly validated). The density-based solver captures shock waves, and runs
  inviscid, laminar or k-ω SST flow (the turbulence model is wall-resolved, with no wall
  functions, and validated on supersonic flat plates only). The lattice Boltzmann method
  ignores heat and passive scalars (use the finite-volume method for them), and the
  free-surface setting "Compressible gas" is not active yet.
* The free-fall drop and ship resistance are not validated yet. The hull panel pressures a run
  reports are for information only: slamming is not validated (in the wedge drop test the peak
  force is about twice the measurement).
* One GPU buffer holds all populations of a grid, which caps the grid size per GPU (the cap
  depends on the driver; typically a few tens of millions of cells).
* The density-based (compressible) solver ([supersonic flow](docs/user-guide.md#supersonic-flow))
  computes in double precision only. A case that asks for single or mixed precision runs in
  double precision and shows a warning; the other precisions come in a later version.
* The lattice Boltzmann solver cannot continue a run with a refined grid from a restart file
  (`fluidcraft run --resume`): it refuses the restart.
* The lattice Boltzmann solver has [porous media, plants, fans and propeller disks](docs/models/lattice-zones.md).
  It leaves out nets, rotating zones, actuator lines and propeller disks on blade elements, and the
  case check says so before a run.
* The lattice Boltzmann solver refuses boundaries it does not have: total-pressure inlets and, on
  the sides of the tunnel, flow-rate (mass or volume) inlets, flow-split outlets, free streams of
  a compressible gas, and the sea boundaries (calm sea and wave inlet). A part's surface can be a
  no-slip wall, an [inlet or an outlet with a mass flow](docs/models/lattice-gas.md), but not an
  outlet at a pressure, a slip wall or a symmetry plane. Use the finite-volume solver for these
  ([simulation tree](docs/user-guide.md#the-simulation-tree)).
* The free-surface solver runs laminar flow, k-ω SST, Spalart–Allmaras, the k-ε and k-ω models,
  LES, DES and SST-SAS (the case check refuses the rest). k-ω SST there is switched on from the case since this version, with
  the walls of the mesh; before it every free-surface run built from a case was laminar, so
  earlier results are not comparable. It is not validated with a free surface, and an overset sea
  and a mesh without a no-slip wall stay laminar (the run says so).
* The automated sea mesh of a ship or lifeboat case puts no prism layers on the hull, so the
  friction on the hull is under-predicted (with a RANS model, the advisor warns about it): read
  pressure loads, motions and waves from such a run, not friction. The ordinary automated mesh
  of a part does have prism layers (see
  [meshes for the finite-volume solver](docs/user-guide.md#meshes-for-the-finite-volume-solver)),
  and so does the hull of the `kcs` example, which builds its own mesh.
* Free-surface (VOF) runs refuse several combinations of models, and the case check says
  which. The Limitations of many model pages list them, for example:
  [more fluids](docs/models/multiphase-vof.md#limitations),
  [heat and evaporation](docs/models/free-surface-heat-and-evaporation.md#limitations),
  [rotating zones](docs/models/free-surface-rotation.md#limitations),
  [turbulence models](docs/models/turbulence-models.md#limitations),
  [LES and DES](docs/models/les-des.md#limitations),
  [Reynolds stress models](docs/models/reynolds-stress-models.md#limitations),
  [Eulerian multiphase](docs/models/eulerian-multiphase.md#limitations),
  [mixture](docs/models/mixture.md#limitations),
  [conjugate heat transfer](docs/models/conjugate-heat-transfer.md#limitations),
  [liquid films](docs/models/wall-film.md#limitations),
  [gas mixtures](docs/models/species-and-variable-density.md#limitations) and
  [particles](docs/models/particles.md#limitations).
* `fluidcraft run` on the command line runs lattice Boltzmann cases only. Finite-volume and
  density-based cases run from Studio or through the MCP server, which runs without a window
  when Studio is not open (see [AI agents (MCP)](docs/user-guide.md#ai-agents-mcp)).
* Windows is the main platform; Linux and macOS are less tested.

## SolidCraft

Geometry keeps its source, so it can be made again with other values (see
[docs/parts.md](docs/parts.md)). There are three kinds of part: parametric SolidCraft designs,
discrete files (STL, 3MF, or STEP read through SolidCraft) whose placement can still change, and
simple shapes. Every part gives named surfaces, from the face names SolidCraft gives (persistent
for designs), 3MF face tags or STL solid names, and boundary conditions and reports bind to
those names.

* **Done:** parametric parts rebuilt by SolidCraft's `solidcraft-cli` in the background,
  3MF face tags, parameter studies from the command line (`fluidcraft study`), parts in the
  Studio tree and for agents (`parts.*`), whose values Tools > Parameter study and
  `study.start` can vary, forces per part and per named surface of a wind tunnel's parts (with
  the finite-volume solver, and with the lattice Boltzmann solver on the CPU and the GPU), and
  STEP files as parts, which SolidCraft reads.
* **Next:** a live link to a running SolidCraft window (its control port), so a changed
  dimension reruns at once.
* **Later, maybe:** SolidCraft's modeller as a tab in Studio. Both are egui + wgpu.
  SolidCraft plugins are sandboxed WebAssembly without threads or GPU access, so they can only
  carry a small "send to FluidCraft" button, not the solver.
