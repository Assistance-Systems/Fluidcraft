Bypass transition on a flat plate (ERCOFTAC T3A)
================================================

What it is
  A flat plate under 3 % free-stream turbulence: the boundary layer starts laminar and turns
  turbulent part-way along. Tests the transition models.

Reference (measured, Roach & Brierley 1992)
  Transition between Re_x of about 1.35e5 (lowest C_f) and 2.7e5 (fully turbulent).
  FluidCraft:
  - gamma model: start +13 %, end -4 %; turbulent C_f within -2 to +3 %.
  - gamma-Re_theta model: start -0.7 %, end +7.4 % (not validated yet).

How to run
  1 SST with gamma transition.bat          about 30 seconds.
  2 SST with gamma-Re_theta transition.bat about 10 seconds.
  Both print the computed start and end of transition beside the measured ones; the first also
  prints C_f against the laminar (Blasius) and turbulent laws.
