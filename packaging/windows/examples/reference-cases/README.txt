Reference cases you can run yourself
====================================

Complete projects you can open in Studio (File -> Open case, then Run):
  fv-poiseuille\case.fluidcraft.toml      laminar channel: velocity and pressure drop
  fv-cavity-re100\case.fluidcraft.toml    moving-lid cavity against Ghia et al.
  fv-cylinder-2d1\case.fluidcraft.toml     cylinder Re 20: drag against DFG
Their meshes and input data are included. Read PROJECTS.md and each folder's README.md
for the setup, expected results and limitations.

Standalone benchmark programs:
Each folder is one published benchmark: double-click a .bat file to run it, and compare the
printed numbers with the reference in the folder's README.txt. The programs are in programs\.
Cases marked "test" are FluidCraft's own automatic checks with the comparison printed: they end
with "test result: ok" when the result is within the tolerance.

  Folder                   What                                      Reference          Time
  kcs-hull-resistance      KCS ship hull towed in calm water         C_T 3.711e-3       1-2 days
  taltech-wedge-3d         3D wedge slamming into water (lifeboat)   measured P1-P8     30 min
  dam-break                water column collapse (test)              Martin & Moyce     10 s
  wedge-drop-2d            30 deg wedge drop, slamming force (test)  MARINTEK           1-8 min
  flat-plate               turbulent plate, SST (test)               C_f 2.717e-3       40 s
  backward-facing-step     separation and reattachment (test)        x_r/H 6.26         3.5 min
  lid-driven-cavity        laminar box flow, Re 100 (test)           Ghia et al.        2 min
  cylinder-in-a-channel    DFG cylinder, Re 20 and 100 (test)        C_D 5.58 / 3.22    5 s / 2 min
  heated-cavity            natural convection (test)                 Nu 1.118-4.519     15 s
  transition-t3a           laminar-turbulent transition (test)       ERCOFTAC T3A       30 s

Cases you open in Studio (File -> Open case...)
  ..\sphere\sphere.fluidcraft.toml       sphere in a wind tunnel (lattice Boltzmann)
  ..\ellipsoid\                          ellipsoid with and without refinement
  ..\santa\santa.fluidcraft.toml         Santa and Rudolph at Mach 3.5
  The KCS hull cannot be set up in Studio yet: Studio's free-surface inlet has no water level
  and the hull release, so it runs from the .bat files here.

More validation: ..\..\validation\ (lattice Boltzmann cases with their own .bat files) and the
validation pages in ..\..\documentation\.

Times were measured on a 32-thread desktop PC (the KCS run time is estimated). Long runs start at below-normal priority.
FluidCraft is alpha software; the README in each folder says how far each case is validated.
