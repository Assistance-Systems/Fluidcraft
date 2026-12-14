Wedge drop test (Zhao, Faltinsen & Aarsnes 1996, MARINTEK)
==========================================================

What it is
  A 30 deg wedge, 0.5 m wide, falls into calm water at 6.15 m/s and slows down as it enters.
  2D half model on a mesh that moves with the measured speed; the flow leaves the knuckle as a
  jet. The step from a wedge at constant speed to a lifeboat.

Reference (measured)
  Vertical force on the 0.2 m measuring section, 0-25 ms after the keel touches the water.
  FluidCraft (validation page vof-wedge-drop, status partial): the force during the impact
  phase is about 1.25 x the measured one (2D run against a 3D rig), the peak about 2 x once
  the flow reaches the knuckle; independent of the mesh.

How to run
  1 Drop test force (quick).bat                   about 40 seconds.
  2 Drop test force (3 grids).bat                 about 8 minutes on 4 cores.
  3 Wedge at constant speed, peak pressure.bat    the constant-speed wedge (similarity
                                                   solution of Dobrovol'skaya): a minute or two.
