# Known limits of this alpha

FluidCraft is an alpha. This page lists limits that you are likely to meet, so that you do not
have to find them by trial. Each one is checked against the code or the docs of this repository.

## Importing geometry (parts)

* Parts: STL (text or binary), 3MF and STEP. STEP files are read through SolidCraft, which must
  be installed. OBJ, IGES and other CAD formats are not read: export the part as STL or 3MF.
* An STL file has no unit. Studio guesses one from the size and shows it; check it.
* On import FluidCraft counts the open edges of an STL surface and says "Surface has N open edges".
  It does not repair the surface. Repair it in your CAD program or mesh tool first, or the mesher
  may leak.

## Importing a volume mesh

* Gmsh `.msh` in text format 2.2 or 4.1, and OpenFOAM `polyMesh` folders. Nothing else.
* Fluent meshes, CGNS, STAR-CCM+ files and binary Gmsh files are recognised and refused with a
  message. Convert them with Gmsh or meshio, or let FluidCraft mesh the geometry itself.

## Meshing

* The automatic mesh is a box domain (a virtual wind tunnel) around your part: external flow is
  automatic. FluidCraft does not mesh the fluid inside a pipe, duct or vessel from its walls. For
  internal flow, import a volume mesh or use a block mesh.
* The automatic mesher stops above 20 million cells. The mesh's cell estimate says when the plan
  comes near the limit; a larger base size keeps it under.
* Prism layers: where a layer would fold or lean too far (sharp corners, twisted snapped faces),
  the layers are removed from those wall faces, up to a quarter of the wall faces by default.
  Inviscid flow gets no prism layers, since it has no boundary layer.
* The tetrahedral and polyhedral meshers (the Mesher row of an automated mesh; trimmed is the
  default) grow prism layers on their walls, but their wall cells take them less well than the
  trimmed mesh's. A polyhedral wall cell is the dual of one wall point and thin, so its stack is
  thinned to fit: on the Rudolph part 98 % of the wall faces carry under half the planned
  thickness (a first layer thinner than planned) and 43 of 10 221 carry none; tetrahedral wall
  cells take them better (every one of 20 386 wall faces has its layers, 61 % of them under half
  the planned thickness). The mesh's warnings and the quality rows say how many. The layers
  make the polyhedral mesh slow on a part like that: 470 s, against 85 s for tetrahedra (26
  rebuilds of the layer cells at 17 s). At the same sizes polyhedra make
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
  compared yet. The polyhedral mesher stops where two parts, or a part and a side of the domain,
  touch along a line (it says where; the tetrahedral and the trimmed mesher make that mesh).

## Solvers and packages

* The finite-volume solver runs on the CPU in the downloadable packages. Its GPU path (linear
  solvers and some physics) is experimental and is only in builds from source with the `gpu`
  feature of `fluidcraft-fv`. The lattice Boltzmann solver runs on the GPU in the packages.
* The macOS packages are built by the release workflow, are not notarised and are less tested than
  the Windows one; treat them as untested. Windows x64 is the main platform; Linux is less tested.

## Validation

* Not every model is validated. [VALIDATION.md](../VALIDATION.md) lists the status of each case.
  Do not base safety or design-approval decisions on FluidCraft results.
