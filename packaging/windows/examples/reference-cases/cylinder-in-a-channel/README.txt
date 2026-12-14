Cylinder in a channel (DFG benchmark, Schafer & Turek 1996)
===========================================================

What it is
  A cylinder (D = 0.1 m) in a 2.2 x 0.41 m channel with a parabolic inflow. 2D, laminar.
  Re = 20 is steady; Re = 100 sheds vortices. Mesh: dfg_h010.msh in this folder (2 808 cells).

Reference (numerical benchmark, FEATFLOW finest level)
  Re 20:   C_D = 5.5795, delta p = 0.11752.   FluidCraft: C_D -0.01 %, delta p +0.14 %.
  Re 100:  max C_D = 3.2200, max C_L = 0.9859, Strouhal 0.30188.
           FluidCraft: C_D +0.03 %, C_L -3.5 %, St -2.3 % (coarse mesh).

How to run
  1 Steady, Re 20 (DFG 2D-1).bat           about 5 seconds.
  2 Vortex shedding, Re 100 (DFG 2D-2).bat about 2 minutes (800 time steps).
