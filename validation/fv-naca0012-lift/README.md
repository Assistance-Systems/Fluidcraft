# Lift curve and drag of the section NACA 0012 (`fv-naca0012-lift`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The lift curve of a wing section on the mesh the program makes for a section by itself ([tutorial
2](../../docs/tutorials/02-wing-section-2d.md)). It checks the wall layer down to y⁺ 1, the far field and how the solver handles a
boundary layer that is close to leaving the wall.

## Reference
* C. L. Ladson (1988), Effects of Independent Variation of Mach and Reynolds Numbers on the Low-Speed Aerodynamic Characteristics
  of the NACA 0012 Airfoil Section, [NASA TM 4074](https://ntrs.nasa.gov/citations/19880019495), Table IX: Mach 0.15, a Reynolds
  number of 5.95 million, transition fixed near the nose with No. 80-W grit. The table is in `reference_ladson.csv`. NASA's
  Turbulence Modeling Resource recommends this experiment for models without transition.

Kind: experiment, in NASA's Low-Turbulence Pressure Tunnel. The same table with finer grit (No. 120, Table XI) differs by up to
0.02 in lift and 0.0005 in drag, which says how well the values are known.

What the model itself can give is on NASA's [page for this section with k-ω
SST](https://tmbwg.github.io/turbmodels/naca0012_val_sst.html): three codes on 230 000 cells with a sharp trailing edge have a
drag of 0.0081 at 0°, 0.0124 to 0.0125 at 10° and 0.0219 to 0.0228 at 15°, and a lift of 1.077 to 1.084 at 10° and 1.507 to 1.511
at 15°.

## Set-up
* `mesh.airfoil` with the section 0012, a Reynolds number of 6 million and the angle of attack, everything else left alone: a
  chord of 1 m, 240 points around the section with its blunt trailing edge, closest at the nose (0.14 % of the chord apart, so
  that the wall turns by 5° from one to the next), the first cells at y⁺ 1, a circle with a radius of 100 chords, 73 746 cells.
  The wind turns with the angle and the section stands still.
* k-ω SST, steady, second order, fully turbulent. The air has a constant density; at Mach 0.15 that costs lift about 1 %.
* Lift and drag across and along the wind, on the chord. The run ends when the drag has moved no more than 0.0001 and the lift no
  more than 0.002 over 500 iterations, and after 6000 iterations at the latest. The values are the mean over the last quarter.

## Results
The code of the version after 0.14.0, on a processor. The angles up to 10.12° were run on 1 January 2027 on GitHub's machines. The
others are of 26 December 2026, before the last corrections of the solver, which gave 10.12° 5 % more drag and 0.5 % more lift.

| Angle | Lift | Measured | Difference | Drag | Measured | Difference |
|---|---|---|---|---|---|---|
| 0° | 0.000 | 0.000 | +0.000 | 0.0086 | 0.0081 | +6.7 % |
| 4.04° | 0.446 | 0.432 | +3.3 % | 0.0094 | 0.0082 | +14 % |
| 8.30° | 0.897 | 0.887 | +1.1 % | 0.0124 | 0.0105 | +18 % |
| 10.12° | 1.077 | 1.071 | +0.6 % | 0.0147 | 0.0120 | +22 % |
| 12.12° | 1.251 | 1.261 | −0.7 % | 0.0173 | 0.0133 | +30 % |
| 14.22° | 1.413 | 1.437 | −1.6 % | 0.0226 | 0.0163 | +39 % |
| 15.26° | 1.480 | 1.513 | −2.2 % | 0.0267 | 0.0190 | +40 % |
| 16.30° | 1.514 | 1.574 | −3.8 % | 0.0337 | 0.0222 | +52 % |

![Lift and drag, computed and measured](../../results/bodies-in-the-wind/naca0012.png)

**The lift is within 3 % up to 15°.** At 10.12° it is 1.077, and NASA's codes have 1.077 to 1.084 at 10° with the same model.

**The section no longer stalls at 12°.** Version 0.13.0 let the flow go there, five degrees too early, and did not settle. Its
points lay 0.4 to 0.9 % of the chord apart at the nose, which has a radius of 1.6 %, so the wall turned 30° at the very tip, and
the friction turned round just behind it first. The same 240 points now lie 0.14 % apart there. At 16.30° it has not stalled
either, and nor had the measured one at 17.13°. That run was stopped after 6000 iterations with the lift still creeping up, so its
row is not quite at rest.

**The drag is too high at every angle**, and more so the higher the angle: by 7 % at 0°, 14 % at 4.04°, 22 % at 10.12° and 40 % at
15.26°. The model has a part in that. NASA's codes have 0.0219 to 0.0228 with it at 15°, 20 to 25 % more than was measured. The
friction is not the cause of the rest: at 0° it is 4 % over that of another program on a mesh of NASA's ([tutorial
2](../../docs/tutorials/02-wing-section-2d.md)). It is the drag of the pressure, a small difference between large forces.

A part of it is how the pressure pushes the air from cell to cell. It pushes through the faces between the cells now, so that one
cell loses what the next one gains, and the pressure on a face lies on the straight line between the values of the two cells.
Round the nose, where the pressure bends most, that makes the suction 2 to 3 % too weak on coarse cells, and the drag larger.
Version 0.14.0 took the slopes of the pressure in the cells. Round a nose they are off the other way, which gave 10.12° a drag of
0.0140, but with them the air got momentum from nowhere, and runs on other meshes were lost by it.

Three things were tried on 26 December 2026, each against the run with the mesh above and the solver of that day:

| Angle | What was changed | Cells | Lift | Drag | Difference | Before |
|---|---|---|---|---|---|---|
| 0° | 480 points around | 266 474 | 0.000 | 0.0084 | +3.4 % | +5.1 % |
| 8.30° | 480 points around | 266 474 | 0.894 | 0.0119 | +14 % | +12 % |
| 15.26° | 480 points around | 266 474 | 1.492 | 0.0263 | +38 % | +40 % |
| 10.12° | circle at 500 chords | 92 544 | 1.074 | 0.0133 | +11 % | +17 % |
| 10.12° | layers that grow by 7 % | 86 760 | 1.059 | 0.0141 | +17 % | +17 % |

The outer circle is the one that helps with the wind at an angle. A section that lifts bends the wind far out, and a circle 100
chords away with the undisturbed wind on it adds to the drag. NASA's own meshes reach [almost 500
chords](https://tmbwg.github.io/turbmodels/naca0012_val.html) out. Twice as many points around the section change its drag by 1 to
2 % and do not mend it. At 15.26° that run was stopped after 6000 iterations with the drag still falling a little, at 0.0257.

## Tolerances
In `api/tests/bodies_in_the_wind.rs`. At 4.04° the lift within 0.03 and the drag within 0.002 of the measured. At 0° the lift
within 0.005 and the drag within 0.003, and at 8.30° and 10.12° the lift within 0.05 and the drag within 0.003. No test holds the
angles beyond.

## Known limitations
* The drag is 7 % to 52 % too high, and more points around the section do not mend it. A circle further out takes off a third of
  it at 10.12° (`radius_chords` in the command `mesh.airfoil`; the window *NACA airfoil* has no field for it).
* A 2D run cannot say how a wing stalls: the flow that lets go is three-dimensional.
* One section, one Reynolds number, one turbulence model. The distribution of the pressure has not been compared.

## How to run
`cargo xtask validate fv-naca0012-lift` checks the set-up, `--tier standard` runs 4.04° and `--tier full` 0°, 8.30° and 10.12°.

## Sources (clean-room)
The report above.
