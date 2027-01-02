# A turbine of three blade rows joined by mixing planes (`fv-utrc-turbine-stage`)

Full write-up: [VALIDATION.md, a turbine of three blade rows](../../VALIDATION.md#rotating-parts-a-turbine-of-three-blade-rows-utrc).

## Purpose
Guide vanes, a rotor and a second row of vanes run steady with **mixing planes** between them
(STAR-CCM+: *Mixing Plane interface*; Fluent: *Mixing Plane model*; CFX: *Stage* interface). Each
row is meshed as one passage between rotational periodic sides, the rotor in a frozen-rotor zone,
and the rows, whose blade counts differ, pass each other their flow averaged round the
circumference in bands from hub to casing. The pressures round the airfoils follow the angle and
the speed that each row is met with, so they show what the planes pass on.

## Reference
The large-scale rotating rig of the United Technologies Research Center (UTRC): a turbine of one and
a half stages, five times the size of an engine's, run in air at a Mach number of up to 0.2. 22 vanes,
28 blades and 28 vanes stand between a hub of 1.219 m and a casing of 1.524 m.

NASA CR-179469 (Dring, Joslyn and Blair 1987) has the numbers:

* the airfoils at the hub, midspan and the tip, tables 1a to 3c (airfoils.csv);
* the pressures round them at midspan at three flows, C_x/U_m = 0.68, 0.78 and 0.96, tables 8a and
  9a: a gap of 50 % of the airfoils' length between the first two rows, no turbulence grid
  (pressures.csv);
* what a five-hole probe found behind each row at midspan, the numbers printed over the curves of
  figures 15 to 17, 21 to 23 and 27 to 29 (between-the-rows.csv).

C_x is the mean speed along the axis and U_m the rotor's speed at midspan. Pressures are given as
(P_T0 − P) / (½ ρ U_m²), with the total pressure ahead of the vanes, so a higher number is a stronger
suction. The force of a row round the axis is integrated from the taps, straight from one to the next,
and given as the change of swirl over U_m that it stands for.

NASA CR-4079 (Dring and others 1987) describes the rig: the gap over the rotor's tips (0.090 inches,
1.5 % of the span, page 29), and a stream ahead of the vanes that is even over the middle 80 % of the
span (page 20) with 0.5 % turbulence.

## Set-up
`fv/tests/turbine_stage.rs`, on hexahedra of its own (`fv/tests/common/passage.rs`):

* One passage of each row, sectors of 360/22, 360/28 and 360/28 degrees, whose sides follow the
  airfoils half a pitch away. They lean and bend from the hub to the casing. The section between hub,
  midspan and tip is a parabola through the three in the tables.
* The rotor and the hub under it turn in a frozen-rotor zone. The casing over it is at rest, and the
  gap of 2.3 mm over its tips has 2, 6 and 8 cells across on the three grids.
* Two mesh interfaces of kind *Mixing plane* midway in the gaps between the rows, bands from the mesh,
  averaged by mass flow.
* Air of constant density at a mean speed of 22.9 m/s, with boundary layers of a tenth of the span on
  hub and casing (a 1/7 power law, assumed). The rotor's speed gives C_x/U_m. Behind the last row the
  pressure rises outwards as measured (table 6).
* k-ω SST, first cells of 0.1, 0.05 and 0.025 mm on the airfoils. Steady, until the mean pressure and the
  force on each row move by less than 0.2 % from one hundred iterations to the next. The numbers are means
  over the last hundred, since the trailing edges shed a little.

## Results
k-ω SST, 237 636 cells, at midspan. "Off by" is the root mean square of the difference at the taps
between 5 and 90 % of an airfoil's length, where the measured pressures range over 5 to 7 at the design
flow; the angle is from the axis, behind the rotor relative to it:

| C_x/U_m | Row | Force round the axis | measured | | Pressures off by | Behind it: speed along the axis | measured | angle | measured |
|---|---|---|---|---|---|---|---|---|---|
| 0.68 | first vanes | 1.66 | 1.71 | −3 % | 0.11 | 0.70 | 0.69 | 66.7° | 67.6° |
|  | rotor | 1.96 | 1.89 | +4 % | 0.20 | 0.75 | 0.76 | −58.1° | −59.7° |
|  | second vanes | 1.65 | 1.68 | −2 % | 0.16 | 0.66 | 0.67 | 65.5° | 66.3° |
| 0.78 (design) | first vanes | 1.91 | 1.98 | −4 % | 0.16 | 0.81 | 0.80 | 66.6° | 67.6° |
|  | rotor | 2.42 | 2.34 | +3 % | 0.26 | 0.86 | 0.89 | −57.8° | −58.3° |
|  | second vanes | 2.06 | 2.05 | +1 % | 0.20 | 0.74 | 0.76 | 65.8° | 66.3° |
| 0.96 | first vanes | 2.35 | 2.43 | −3 % | 0.21 | 0.99 | 0.99 | 66.6° | 67.3° |
|  | rotor | 3.24 | 3.13 | +3 % | 0.52 | 1.06 | 1.09 | −57.3° | −58.4° |
|  | second vanes | 2.70 | 2.72 | 0 % | 0.16 | 0.89 | 0.91 | 66.2° | 66.7° |

The design flow on three grids (first vanes, rotor and second vanes):

| Cells | Force on the three rows | Their pressures off by | Angle behind the rotor |
|---|---|---|---|
| 34 406 | 1.88, 2.40, 2.15 | 0.11, 0.24, 0.20 | −62.2° |
| 237 636 | 1.91, 2.42, 2.06 | 0.16, 0.26, 0.20 | −57.8° |
| 735 616 | 1.91, 2.43, 2.15 | 0.09, 0.26, 0.25 | −58.1° |
| Measured | 1.98, 2.34, 2.05 | | −58.3° |

Behind the rows the air has the speed along the axis that the probe found within 4 % and its direction within
2.0° on 237 636 cells. Behind the rotor at the design flow it is 3 % too slow there and leaves 0.5° too near to
the axis; the finest grid has it within 1 % and 0.2°. The pressures are off in the same places each time:

- The first vanes' suction side is 0.2 to 0.3 too weak behind the throat at the design flow, and 0.1 to 0.2 on
  the finest grid.
- The rotor's suction side is 0.3 to 0.5 too strong between a quarter and 60 % of its length, on the finest grid
  too, and up to 1.1 at the largest flow.
- The second vanes' suction side is 0.2 to 0.5 too strong over the front 60 %. They have not settled on the grid
  either: from the middle one to the finest the force on them rises by 4 %, and the air behind them leaves 2.3°
  nearer the axis.
- On the pressure side the computed suction peaks just ahead of the round trailing edges, by 0.3, 0.4 and 1.0
  more than the taps there show on the finest grid.
- At the nose of the second vanes the suction is 1.4 to 1.5 too weak at the design flow. There it changes by
  more than 1 over a hundredth of the length, and a mixing plane leaves out the rotor's wakes that sweep over
  it.

Every row gets the flow that goes into the first within 0.1 %. This case found two faults of the mixing
planes in 0.13.0. They gave the rotor 6.9 % too much, since a passage's share of the circle came out too
large where its sides lean. And at the largest flow the run could be lost: a little air came back into the
rotor through the plane behind its tips, brought its speed for nothing and drew in more and more, 39 % of
the flow after 165 iterations. Whether that happened depended on the last digits of the start.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Steady flow and averages round the circumference: the wakes that pass from row to row, and the
  pressures that swing with them, are left out by design. A sliding mesh would have them, but needs
  whole rows or blade counts in a simple ratio.
* The boundary layers ahead of the vanes are given as a tenth of the span with a 1/7 power law. The rig's
  own are not tabled.
* The probe stood 0.36 of an airfoil's length behind the rotor, 7 mm behind the mixing plane. Here its
  numbers are compared with the flow just ahead of the plane.
* The pressures round the edges are printed by the test but not held to the measurements: they change by
  as much as 3 over a hundredth of the length at the design flow.

## How to run
`cargo xtask validate fv-utrc-turbine-stage` (the design flow on 34 406
cells, half a minute), `--tier standard` (the design flow on 237 636
cells, about ten minutes on four processors), `--tier full` (the other two flows, and the design flow on
three grids up to 735 616 cells, about an hour and a quarter there).

## Sources (clean-room)
* R. P. Dring, H. D. Joslyn and M. F. Blair, "The Effects of Inlet Turbulence and Rotor/Stator
  Interactions on the Aerodynamics and Heat Transfer of a Large-Scale Rotating Turbine Model, Volume IV:
  Aerodynamic Data Tabulation", NASA CR-179469, 1987,
  <https://ntrs.nasa.gov/api/citations/19880014572/downloads/19880014572.pdf>.
* R. P. Dring, M. F. Blair, H. D. Joslyn, G. D. Power and J. M. Verdon, the same, "Volume I: Final
  Report", NASA CR-4079, 1987, <https://ntrs.nasa.gov/api/citations/19890004385/downloads/19890004385.pdf>.
* J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
  turbomachines", *ASME Journal of Turbomachinery* 114(1), 18–26, 1992 (the mixing plane).
* A. M. Winslow, "Numerical solution of the quasilinear Poisson equation in a nonuniform triangle mesh",
  *Journal of Computational Physics* 1, 149–172, 1966 (the smooth map of the grids).
* docs/models/mixing-plane.md.
