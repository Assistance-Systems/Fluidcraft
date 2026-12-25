# Lift curve and drag of the section NACA 0012 (`fv-naca0012-lift`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The lift curve of a wing section, from no lift to near the stall, on the mesh the program makes for a section by itself
([tutorial 2](../../docs/tutorials/02-wing-section-2d.md)). It checks the wall layer down to y⁺ 1, the far field and how the solver
handles a boundary layer that is close to leaving the wall.

## Reference
* C. L. Ladson (1988), Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic
  Characteristics of the NACA 0012 Airfoil Section, [NASA TM 4074](https://ntrs.nasa.gov/citations/19880019495), Table IX:
  Mach 0.15, a Reynolds number of 5.95 million, transition fixed near the nose with No. 80-W grit. The table is in
  `reference_ladson.csv`. NASA's Turbulence Modeling Resource recommends this experiment for models without transition.

Kind: experiment, in NASA's Low-Turbulence Pressure Tunnel. The same table with finer grit (No. 120, Table XI) differs by up
to 0.02 in lift and 0.0005 in drag, which says how well the values are known.

What the model itself can give is on NASA's [page for this section with k-ω SST](https://tmbwg.github.io/turbmodels/naca0012_val_sst.html):
three codes on 230 000 cells with a sharp trailing edge have a drag of 0.0081 at 0°, 0.0124 to 0.0125 at 10° and 0.0219 to
0.0228 at 15°, and a lift of 1.077 to 1.084 at 10° and 1.507 to 1.511 at 15°.

## Set-up
* `mesh.airfoil` with the section 0012, a Reynolds number of 6 million and the angle of attack, everything else left alone: a
  chord of 1 m, 240 points around the section with its blunt trailing edge, the first cells at y⁺ 1, a circle with a radius
  of 100 chords, 73 746 cells. The wind turns with the angle and the section stands still.
* k-ω SST, steady, second order, fully turbulent. The air has a constant density; at Mach 0.15 that costs lift about 1 %.
* Lift and drag across and along the wind, on the chord. The run ends when the drag has moved no more than 0.0001 and the
  lift no more than 0.002 over 500 iterations, and after 6000 iterations at the latest. The values are the mean over the
  last quarter.

## Results
TABLE

## Tolerances
TOL

## Known limitations
LIMITS

## How to run
`cargo xtask validate fv-naca0012-lift` checks the set-up, `--tier standard` runs 4.04° and `--tier full` the other angles.

## Sources (clean-room)
The report above.
