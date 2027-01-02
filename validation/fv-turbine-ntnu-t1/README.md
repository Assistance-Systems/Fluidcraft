# Model wind turbine with its blades in the grid (`fv-turbine-ntnu-t1`)

Full write-up: [VALIDATION.md, a model wind turbine](../../VALIDATION.md#rotating-parts-a-model-wind-turbine-with-its-blades-in-the-grid-ntnu-t1).

## Purpose
Power and thrust of a wind turbine from its blades themselves, without a disk or lines of force in
their place (`fv-blade-ntnu-bt1` and `fv-line-ntnu-bt1` are those). It exercises the rotating zone
(frozen rotor), rotational periodic sides and k-ω SST on slender, twisted blades at a chord Reynolds
number of about 1e5, and the power, a small difference between the lift's and the drag's share of
the torque, is a sharp test of both.

## Reference
J. Bartl and L. Sætran (2017) measured the turbine T1 (three blades of the S826 section,
D = 0.944 m) in the wind tunnel of NTNU in Trondheim, at 11.5 m/s and 0.23 % turbulence among
other streams. At the tip speed ratio 6 the power coefficient is 0.462 (± 3 %) and the thrust
coefficient 0.811 (± 2 %), from the paper's table 3; the rest of the curve is read off its figure
5, within 0.002 (power-curve.csv).

## Set-up
`fv/tests/wind_turbine_blades.rs`: one blade's sector of 120° with rotational periodic sides, in a
rotating zone that holds all of the air. The blade has the chord and twist of the rotor of the
"Blind test" workshops, set 25 mm further out on T1's larger hub; the round pin at the root is
left out, and the first section goes on to the hub. The hub runs through the whole domain, and the
outer wall is a cylinder of the tunnel's cross-section, which slides along with the stream, so the
tunnel's blockage of 14 % is in the runs. First cells at y+ about 1, 0.35 R of fine cells on both
sides of the rotor, k-ω SST without transition.

## Results
With the version after 0.14.0, k-ω SST, 155 756 cells:

| Tip speed ratio | C_P | measured | | C_T | measured | |
|---|---|---|---|---|---|---|
| 4.5 | 0.426 | 0.445 | −4 % | 0.637 | 0.698 | −9 % |
| 6 | 0.465 | 0.462 | +1 % | 0.782 | 0.811 | −4 % |
| 8 | 0.391 | 0.397 | −2 % | 0.896 | 0.923 | −3 % |
| 10 | 0.173 | 0.195 | −11 % | 0.942 | 0.963 | −2 % |

The design point on finer and finer grids:

| Cells at tip speed ratio 6 | C_P | C_T |
|---|---|---|
| 19 288 | 0.332 | 0.700 |
| 69 648 | 0.441 | 0.763 |
| 155 756 | 0.465 | 0.782 |
| 304 896 | 0.473 | 0.784 |
| Measured | 0.462 ± 3 % | 0.811 ± 2 % |

There the power is within 1 % of the measurement and the thrust 3 % under it. Away from the design
point the runs are −4 % in power and −9 % in thrust at the ratio 4.5, where the blades begin to
stall, −2 % and −3 % at 8, and −11 % and −2 % at 10. There the curve falls so steeply that the 0.022
missing in C_P is 0.2 in the ratio.

On the coarsest grid the blade has too few cells. 0.14.0 gives 0.372 and 0.734 there, so the version
after it is 11 % further down in power, where the two give the same on 155 756 cells. 0.13.0 gives
0.392 and 0.759, and 5 % of that power comes from what it does not turn between the periodic sides:
all three blades on the same cells, without such sides, give 0.372 and 0.740 with it. With 69 648
cells a blade that was 0.5 and 0.3 %.

[The write-up](../../VALIDATION.md#rotating-parts-a-model-wind-turbine-with-its-blades-in-the-grid-ntnu-t1)
compares these with other programs' runs of the same test.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Without nacelle and tower. The measured thrust is that of the rotor, with the tower's and the
  nacelle's drag taken off.
* The tunnel's rectangle is a circle of the same area.
* k-ω SST takes the boundary layers as turbulent from the nose on. At a chord Reynolds number of
  1e5 a good part of them is laminar, with a bubble where they turn.
* A frozen rotor in an even stream is steady, so the wake is an average that keeps its helix
  only near the blades.

## How to run
`cargo xtask validate fv-turbine-ntnu-t1` (about a minute of processor time), `--tier standard` (four
tip speed ratios on 155 756 cells, and the design point with the curvature correction on 69 648, about
half an hour on four processors), `--tier full` (the design point on four grids, and two ratios with the
correction on 155 756 cells, about half an hour on four processors). A single run: `cargo xtask validate
fv-turbine-ntnu-t1:blade-four-grids`; `case.toml` has the names.

## Sources (clean-room)
* J. Bartl and L. Sætran, "Blind test comparison of the performance and wake flow between two
  in-line wind turbines exposed to different turbulent inflow conditions", *Wind Energy Science* 2,
  55–76, 2017, <https://doi.org/10.5194/wes-2-55-2017>.
* P.-Å. Krogstad, P. E. Eriksen and J. A. Melheim, *"Blind test" Workshop: Calculations for a model
  wind turbine*, NTNU and Gexcon AS, 2011 (chord and twist).
* D. M. Somers, *The S825 and S826 Airfoils*, NREL/SR-500-36344, 2005,
  <https://www.osti.gov/servlets/purl/15011671>.
* docs/models/rotating-frames.md.
