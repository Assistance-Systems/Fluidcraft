# NTNU Blind test 1 turbine on its blade elements, Krogstad & Eriksen 2013 (`fv-blade-ntnu-bt1`)

## Purpose
A model wind turbine with published blade geometry and measured performance and wake, run as a
propeller disk on its blade elements (STAR-CCM+'s Virtual Disk with the Blade Element Method,
Fluent's Virtual Blade Model, the generalized actuator disk of the wind-energy literature). It
checks the sections' loads from the S826 polar, the tip loss, the turbine's coefficients (tip
speed ratio, C_P, C_T) and the mean wake the disk sheds, without meshing the blades.

## Reference
Experiment: Krogstad, P.-Å. & Eriksen, P. E. (2013), "Blind test" calculations of the
performance and wake development for a model wind turbine, Renewable Energy 50, 325–333,
doi:10.1016/j.renene.2012.06.044 (measured C_P and C_T against tip speed ratio, and wake
traverses, with the predictions of the workshop's participants). Rotor and tunnel: Krogstad,
P.-Å., Eriksen, P. E. & Melheim, J. A. (2011), "Blind test" Workshop: Calculations for a model
wind turbine, NTNU and Gexcon AS, 30 March 2011 (the invitation: S826 coordinates in its
Table 2, chord and twist at 30 radii in its Table 3, tunnel heights in its Table 1).
reference.csv: still to be digitised (the paper's performance curves).

## Set-up
Rotor: three blades, D = 0.894 m, NREL S826 section from r = 0.055 m to the tip, a root
cylinder inside r = 0.049 m; nacelle 90 mm across (hub radius 0.045 m); FluidCraft's
preset `ntnu_blind_test_1` (`zone.blade_preset`, or the Studio button) types Table 3 in. The
S826 polar at the rotor's Reynolds number (tip chord Re 1.036·10⁵ at the design point) is not
in the invitation, which refers to Somers (2005) for full-scale Reynolds numbers and to XFOIL
for the model's; type a polar at about 10⁵ (measured or computed) before running. Flow: air at
10 m/s, 0.3 % turbulence, tip speed ratios 3, 6 (design, 1282 rpm) and 10. Tunnel: 2.71 m
wide, 1.80–1.85 m high; rotor plane 3.66 m from the entrance, centre 0.817 m above the floor.
Mesh: a refinement zone around the disk with at least 20 cells along the radius (advisor
`bp.blade.cells`). k-ω SST, steady.

## Results
Not run yet. The quick tier runs the blade-element disk smoke test (`fv/tests/blade_element.rs`).

## Tolerances
Targets in tolerances.toml (not checked until the reference is digitised): C_P within 0.05 and
C_T within 0.08 of the measurements from tip speed ratio 3 to 10, about the spread of the
blade-element predictions at the workshop near the design point.

## Known limitations
No tower or nacelle (they slow the wake's centre and the measured C_T includes the rotor only
in part); the polar's Reynolds-number dependence along the blade is not modelled; the disk
averages the blades over a revolution, so the tip vortices and the wake's blade-passing
structure are absent (see `fv-line-ntnu-bt1` for the actuator line).

## How to run
`cargo xtask validate fv-blade-ntnu-bt1` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Krogstad, P.-Å. & Eriksen, P. E. (2013), Renewable Energy 50, 325–333.
* Krogstad, P.-Å., Eriksen, P. E. & Melheim, J. A. (2011), "Blind test" Workshop: Calculations
  for a model wind turbine, NTNU / Gexcon AS.
* Somers, D. M. (2005), The S825 and S826 airfoils, NREL/SR-500-36344.
* Sørensen, J. N. & Myken, A. (1992), Journal of Wind Engineering and Industrial
  Aerodynamics 39, 139–149; Mikkelsen, R. (2003), PhD thesis, DTU (the actuator disc).
