Dam break (Martin & Moyce 1952)
===============================

What it is
  A water column a wide and 2a high (a = 0.05715 m) collapses onto a dry floor. 2D, free
  surface (VOF), laminar. The first step of the lifeboat ladder: a fast, breaking free surface
  driven by gravity alone.

Reference (measured, Martin & Moyce 1952, Tables 2 and 6)
  The surge front Z = x/a against T = t sqrt(2g/a), up to Z = 14, and the height of the
  remaining column at the wall. FluidCraft's result: the front within about 5 % (16 cells per
  a), the column height within 0.07 of the initial height.

How to run
  1 Quick check.bat                  about 10 seconds. Prints the largest deviation of the front
                                     from the measurement and checks it is below 5 %.
  2 Full comparison (3 grids).bat    three grids to the last measured point: some minutes.
                                     Writes the front and height histories as CSV to results\.

What to look at
  The lines "largest Z deviation from Martin & Moyce" and "Z = ... at T = ..." in the output.
