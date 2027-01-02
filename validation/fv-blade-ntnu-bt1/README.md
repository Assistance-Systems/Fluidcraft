# Model wind turbine as a disk on its blade elements (`fv-blade-ntnu-bt1`)

## Purpose
A wind turbine without its blades in the grid: the disk they sweep pushes the air with the force
that the section's lift and drag give at the flow found there (STAR-CCM+'s Virtual Disk with the
Blade Element Method, Fluent's Virtual Blade Model, the generalized actuator disk of the
wind-energy literature). The case checks the sections' loads, the tip loss, the rotor's
coefficients and the tunnel's blockage against a measured turbine. The same turbine with its
blades in the grid is `fv-turbine-ntnu-t1`, and as turning lines of force `fv-line-ntnu-bt1`.

## Reference
J. Bartl and L. Sætran (2017) measured the turbine T1 (three blades of the S826 section,
D = 0.944 m) in the wind tunnel of NTNU in Trondheim, at 11.5 m/s and 0.23 % turbulence among
other streams. At the tip speed ratio 6 the power coefficient is 0.462 (± 3 %) and the thrust
coefficient 0.811 (± 2 %), from the paper's table 3; the rest of the curve is read off its figure
5, within 0.002 (`../fv-turbine-ntnu-t1/power-curve.csv`). The turbine carries the blades of the
"Blind test" workshops, which the case is named after, on a larger hub.

The section's lift and drag are measured too: H. Sarlak and others (2018), tables A2 and A3, at
chord Reynolds numbers from 40 000 to 400 000 and angles from −10 to 25° (`s826-lift.csv`,
`s826-drag.csv`). Nothing in the case is fitted to the rotor.

## Set-up
`fv/tests/rotor_without_blades.rs`: the tunnel's test section (2.71 m wide, 1.81 m high, 11.15 m
long), whose walls slide with the stream, with the hub 0.817 m over the floor and four radii from
the entrance. Cubes of R/12 round the rotor (R/6 to R/20 in the other runs), growing outwards.
Chord and twist of FluidCraft's preset `ntnu_blind_test_1`, 25 mm further out; the round pin at the
root is left out, and the first section goes on to the hub. Every section takes the polar at its own
Reynolds number. Prandtl's tip loss, k-ω SST, steady.

## Results
Power and thrust coefficients on 180 810 cells, in brackets the distance from the measurement:

| Tip speed ratio | C_P | measured | C_T | measured |
|---|---|---|---|---|
| 4.5 | 0.458 (+3 %) | 0.445 | 0.672 (−4 %) | 0.698 |
| 6 | 0.483 (+5 %) | 0.462 | 0.819 (+1 %) | 0.811 |
| 8 | 0.418 (+5 %) | 0.397 | 0.949 (+3 %) | 0.923 |
| 10 | 0.253 (+30 %) | 0.195 | 1.092 (+13 %) | 0.963 |

| Cells at tip speed ratio 6 | Along the radius | C_P | C_T |
|---|---|---|---|
| 31 668 | 6 | 0.488 | 0.821 |
| 67 620 | 8 | 0.465 | 0.806 |
| 257 600 | 14 | 0.472 | 0.812 |
| 625 152 | 20 | 0.471 | 0.811 |
| Measured | | 0.462 ± 3 % | 0.811 ± 2 % |

In a tunnel four times as wide and as high (423 168 cells) C_P and C_T are 0.406 and 0.637 against 0.394 and 0.627 at the ratio 4.5, 0.409 and 0.760 against 0.393 and 0.746 at 6
by the theory of rotors: blade elements in 200 rings that each take their momentum from the stream, with the
same sections and tip loss. At 8 and above the outer rings of that theory stop more than 40 % of the stream, where it does
not hold.

Up to 0.14.0 a disk's force was multiplied by Prandtl's factor. The same runs then gave
0.416 and 0.571 at the ratio 4.5, 0.497 and 0.747 at 6, 0.464 and 0.894 at 8, and 0.279 and 1.033 at 10. Now the
blades near the tips meet more of what their lift induces, as Glauert meant the factor
(docs/models/propeller-disk.md).

## Tolerances
See tolerances.toml.

## Known limitations
* Without tower and nacelle. The measured thrust is that of the rotor, with the tower's and the
  nacelle's drag taken off.
* The section was measured by itself, at rest. On a blade that turns the air near the root is
  carried outwards and stalls later, so a disk gives too little lift where the blade stalls.
* The disk averages the blades over a turn: no tip vortices and nothing that passes with the
  blades.
* Status: partial, for the ratio 10, where the blades would stop most of the stream and lift and drag nearly
  cancel in the power.

## How to run
`cargo xtask validate fv-blade-ntnu-bt1` (the coarse disk, half a minute), `--tier standard` (four
tip speed ratios), `--tier full` (three grids, and the disk in the open against the theory of
rotors). A single run: `cargo xtask validate fv-blade-ntnu-bt1:disk-four-speeds`; `case.toml` has the
names.

## Sources (clean-room)
* J. Bartl and L. Sætran, "Blind test comparison of the performance and wake flow between two
  in-line wind turbines exposed to different turbulent inflow conditions", *Wind Energy Science* 2,
  55–76, 2017, <https://doi.org/10.5194/wes-2-55-2017>.
* H. Sarlak, A. Frère, R. Mikkelsen and J. N. Sørensen, "Experimental Investigation of Static Stall
  Hysteresis and 3-Dimensional Flow Structures for an NREL S826 Wing Section of Finite Span",
  *Energies* 11(6), 1418, 2018, <https://doi.org/10.3390/en11061418> (CC BY).
* P.-Å. Krogstad, P. E. Eriksen and J. A. Melheim, *"Blind test" Workshop: Calculations for a model
  wind turbine*, NTNU and Gexcon AS, 2011 (chord and twist).
* H. Glauert, "Airplane propellers", in W. F. Durand (ed.), *Aerodynamic Theory* IV, division L,
  Springer, 1935 (blade elements and momentum, the tip loss).
* J. N. Sørensen and A. Myken, *Journal of Wind Engineering and Industrial Aerodynamics* 39,
  139–149, 1992; R. Mikkelsen, *Actuator disc methods applied to wind turbines*, PhD thesis, DTU,
  2003 (the actuator disk).
* docs/models/propeller-disk.md.
