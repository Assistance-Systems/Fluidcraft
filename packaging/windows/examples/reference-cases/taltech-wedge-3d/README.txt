TalTech wedge free-fall slamming, 3D
====================================

What it is
  The 1.5 m long, 0.94 m wide aluminium wedge of the TalTech drop tests (open data, CC BY 4.0,
  doi 10.48726/j0mys-2dr75) hitting calm water. Its deadrise grows from 20 deg at one end to
  30 deg at the other, with a chine and vertical sides like a lifeboat's bottom. Half the wedge
  (centre plane as symmetry plane) on an octree mesh that moves with it. The step between the
  2D wedge drop and the free-fall lifeboat.

Reference (measured, drop m1_H100: 55 kg from 1 m, about 3.8 m/s at impact)
  Pressure at sensors P1-P8 on two sections (run_m1_H100.csv in this folder) and the drop
  speed. Earlier FluidCraft results (validation page vof-taltech-wedge):
  - with the measured speed: impulse about 200 N s against 135 N s from 55 kg x speed change;
    the drop rig probably moves about 25 kg more mass than the 55 kg stated.
  - free fall with 55 kg: peak force 7.3 kN against 6.1 kN measured (coarse grid).
  - outer sensors (P3/P4, P7/P8) peak at 40-60 ms in the test.

How to run
  1 Measured drop speed (coarse).bat     25 mm cells (97 000 cells) to 60 ms: about 30 minutes.
  2 Free fall 55 kg (coarse).bat         the same, falling freely: about 30 minutes.
  3 Measured drop speed (fine, slow).bat 12.5 mm cells to 30 ms: several hours (about 18 s
                                         per step on a 32-thread PC).
  Other drops: change --run to any run_*.csv in this folder (m1 = 55 kg, m2 = 82.5 kg,
  H025-H200 = drop height in cm), and --free 82.5 for m2.

What to look at
  out\history_<run>_h<mm>.csv: every step t, drop speed, keel depth, pressure at P1-P8 (kPa)
  and the vertical force (N). Compare with run_<run>.csv (time from impact, speed, P1-P8).

Known issue
  On the coarse grid with the measured speed, the force and the pressures jump from step to
  step after about 13 ms (a pressure oscillation, being looked into). The free-fall run (2)
  was smooth in earlier runs.
