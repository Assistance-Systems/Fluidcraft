# Lift curve and drag of the section NACA 0012 (`fv-naca0012-lift`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The lift curve of a wing section on the mesh the program makes for a section by itself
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
FluidCraft 0.13.0, each angle on four threads of a processor, 50 minutes for 6000 iterations.

| Angle | Lift | Measured | Difference | Drag | Measured | Difference |
|---|---|---|---|---|---|---|
| 0° | 0.000 | 0.000 | 0.000 | 0.0101 | 0.0081 | +25 % |
| 4.04° | 0.450 | 0.432 | +4.3 % | 0.0097 | 0.0082 | +18 % |
| 8.30° | 0.919 | 0.887 | +3.6 % | 0.0096 | 0.0105 | −8.9 % |
| 10.12° | 1.080 | 1.071 | +0.9 % | 0.0134 | 0.0120 | +12 % |
| 12.12° | 0.88 (0.70 to 1.03) | 1.261 | −30 % | 0.055 (0.035 to 0.084) | 0.0133 | four times |

![Lift and drag, computed and measured](../../results/bodies-in-the-wind/naca0012.png)

**Up to 10° the lift is within 4.3 %.** At 10.12° it is within 1 %, and on what NASA's codes give with the same model (1.077 to
1.084 at 10°).

**At 12° the section stalls, and it should not.** In the tunnel the lift grows until 17°, and NASA's codes give 1.507 to 1.511
at 15° with this model. Here the lift at 12.12° is at 1.23 after 750 iterations, sinks to 0.47 after 3700 as the flow lets go of the
upper side, and is back at 1.03 and rising after 6000. It does not settle, so the table has the range of the last quarter too.

It begins at the nose. After 300 iterations the friction points against the wind from 0.9 to 1.5 % of the chord, just behind the
lowest pressure. That patch reaches to 3.1 % after 1000 iterations and to 8.9 % after 2000. The mesh is coarse there: its faces are
0.4 to 0.9 % of the chord long where the nose has a radius of 1.6 %, so the wall turns 30° at the very tip and 19° at the next corner.
With twice as many points (*Points around* 480 in the *NACA airfoil* window, 266 000 cells) the friction never turns round at the
nose, and after 1600 iterations the lift is 1.26 and the drag 0.016.

**The drag is not to be trusted on this mesh.** It is 12 to 25 % too high at 0°, 4° and 10°, and at 8.30° lower than at 0°, which it
cannot be. The friction is right to 3 % ([tutorial 2](../../docs/tutorials/02-wing-section-2d.md) has the split at 0°). What is
wrong is the drag of the pressure, a small difference between large forces that 240 points around the section are too few to get right.
Twice as many take a third off it at 0°.

## Tolerances
In `api/tests/bodies_in_the_wind.rs`. At 4.04° the lift within 0.03 and the drag within 0.002 of the measured. At 0° the lift within
0.005 and the drag within 0.003, and at 8.30° and 10.12° the lift within 0.05 and the drag within 0.003. No test holds the angles
beyond.

## Known limitations
* The stall at 12°, above; larger angles were not run. Do not take the largest lift of a section from the program's own mesh.
* A 2D run cannot say how a wing stalls: the flow that lets go is three-dimensional.
* One section, one Reynolds number, one turbulence model. The distribution of the pressure has not been compared.

## How to run
`cargo xtask validate fv-naca0012-lift` checks the set-up, `--tier standard` runs 4.04° and `--tier full` 0°, 8.30° and 10.12°.

## Sources (clean-room)
The report above.
