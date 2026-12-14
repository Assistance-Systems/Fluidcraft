Backward-facing step (Driver & Seegmiller 1985)
===============================================

What it is
  A turbulent boundary layer separates at a sharp step, reattaches on the floor and recovers.
  2D, k-omega SST. Tests the turbulence model on separated flow.

Reference (measured)
  Reattachment length x_r/H = 6.26 +- 0.10; skin friction, pressure and velocity profiles
  at x/H = -4, 1, 4, 6, 10. Also compared with NASA TMR's CFL3D SST results.

How to run
  1 SST (coarse, 12 000 cells).bat      about 3.5 minutes.
  2 SST (fine, about an hour).bat       about 6 300 iterations.

What to look at
  The printed reattachment length and the table of checks against the experiment and CFL3D.
