KCS hull resistance in calm water (Tokyo 2015 CFD workshop, Case 2.1)
=====================================================================

What it is
  The KRISO Container Ship model (scale 1:31.6, Lpp 7.2786 m, draft 0.3418 m) towed at
  2.196 m/s (Froude number 0.26) in calm water, free to heave and pitch. A numerical towing
  tank: the hull stays in place and the water flows past it. Half the hull with the centre
  plane as a symmetry plane, k-omega SST, free surface (VOF), 6-DOF heave and pitch.

Reference (towing-tank measurement, KRISO)
  Total resistance coefficient  C_T = 3.711e-3
  Sinkage                       -13.94 mm
  Trim                          -0.169 deg
  Workshop CFD results were typically within 1-2 % of C_T on 1-7 million cells.

Before the first run: the hull lines
  The hull geometry has no stated terms of use, so it is not shipped with FluidCraft.
  Download KCS_hull_SVA.zip from https://t2015.nmri.go.jp/kcs_gc.html and put the zip (or the
  KCS_hull_SVA.igs inside it) in this folder. The .bat files unpack it when needed.

How to run
  1 Check the mesh.bat              builds the coarse mesh (1.65 million cells) and stops.
                                    About two minutes. The mesh is in out\ (open the .vtu files in
                                    ParaView).
  2 Run the hull (coarse grid).bat  the full run: 0.5 s ramp to towing speed with the hull
                                    locked, released at t = 4 s, to t = 20 s of model time.
  3 Continue the run.bat            continues from the newest saved state in out\.

Runtime
  About 10-14 s per time step with the hull locked and 18-27 s free, on a 32-thread PC
  (Ryzen/Intel desktop class); 20 s of model time is several thousand steps, so one to two
  days. The run saves its state every 15 minutes and can always be continued.
  On a CPU with performance and efficiency cores (Intel 12th generation and later) the run
  uses one thread per performance core, pinned to it, which is faster than all threads.
  Set FLUIDCRAFT_ALL_CORES=1 to use every core instead.

What to look at
  The console prints every step: t, C_T against the measured value with the deviation in %,
  C_F, sinkage, trim and the water balance. out\history.csv has the same per step; plot C_T
  against t and average it after the hull has settled (the last 5 s or so).
  out\fields_*.vtu every 5 s of model time (velocity, pressure, water fraction): open them in
  ParaView and show the water fraction 0.5 iso-surface for the wave pattern.

Known limitations (see the validation page kcs-resistance)
  - The hull mesh has prism layers (on by default), sized for y+ of about 50 at the centre of the
    first layer (about 1.6 mm thick). The console prints "prism layers planned: ..." and then
    the result. If the mesher cannot build them, it prints "no prism layers: ..." and the run
    goes on without them; then y+ is above 1000 and the friction C_F is low. The console of
    "1 Check the mesh.bat" shows which of the two you got.
  - Some hull faces get no layers: faces that point mostly up or down from 8 cm below the
    waterline upward (such as the stern overhang), all faces more than 6 cm above the waterline,
    and wall faces where the prisms would fold or lean too far.
  - The coarse grid's free-surface band is coarse at the bow; the bow wave and with it C_T
    suffer. A finer band around the bow is in progress.
  - An earlier coarse run (free3) settled about 45 % below the measured C_T at t = 14 s.
  FluidCraft is alpha software: this case is not validated yet.
