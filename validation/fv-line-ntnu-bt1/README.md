# Model wind turbine as three turning lines of force (`fv-line-ntnu-bt1`)

## Purpose
The wind turbine of `fv-blade-ntnu-bt1` with a line of force for each blade, which turns with the
rotor in time (Sørensen and Shen 2002; Troldborg 2008). It checks what the disk cannot: the loads at
the flow each blade meets, the tip vortices behind them, the time step that FluidCraft picks and the
spreading of the force over the cells.

## Reference
As `fv-blade-ntnu-bt1`: J. Bartl and L. Sætran (2017) for the power and the thrust, H. Sarlak and
others (2018) for the section's lift and drag.

## Set-up
`fv/tests/rotor_without_blades.rs`, in the tunnel of `fv-blade-ntnu-bt1`, with cubes of R/8 round the
rotor, and R/16 in the finer run. Gaussian width of two cells, Prandtl's tip loss, k-ω SST, steps
that take the tips on by one cell, three inner iterations. The coefficients are means over the last
of five to eight turns from a stream that knows nothing of the rotor.

## Results
Power and thrust coefficients over the last turn, in brackets the distance from the measurement:

| Tip speed ratio | Cells | Along the radius | Turns | C_P | measured | C_T | measured |
|---|---|---|---|---|---|---|---|
| 4.5 | 67 620 | 8 | 5 | 0.446 (0 %) | 0.445 | 0.588 (−16 %) | 0.698 |
| 6 | 67 620 | 8 | 6 | 0.545 (+18 %) | 0.462 | 0.773 (−5 %) | 0.811 |
| 8 | 67 620 | 8 | 7 | 0.553 (+39 %) | 0.397 | 0.934 (+1 %) | 0.923 |
| 6 | 346 320 | 16 | 8 | 0.506 (+10 %) | 0.462 | 0.751 (−7 %) | 0.811 |
| 8 | 346 320 | 16 | 8 | 0.488 (+23 %) | 0.397 | 0.903 (−2 %) | 0.923 |

The power is too high, the more so the faster the turbine turns, and comes down as the cells get smaller.

## Tolerances
See tolerances.toml.

## Known limitations
* Without tower and nacelle; rigid, straight blades; the section's lift and drag are those of a
  section at rest.
* The force is spread over two cells, which is several times the chord near the tips. The vortices
  that the lines leave behind them are as wide, so they slow the stream at the tips too little, and
  the power comes out too high (Martínez-Tossas, Churchfield and Meneveau 2017). FluidCraft has no
  correction for the smearing (Meyer Forsting, Pirrung and Ramos-García 2019). Status: partial for that.

## How to run
`cargo xtask validate fv-line-ntnu-bt1` (quick tier: a smoke test, seconds), `--tier standard` (the
design point), `--tier full` (two more tip speed ratios and the finer grid). A single run:
`cargo xtask validate fv-line-ntnu-bt1:lines-67620`; `case.toml` has the names.

## Sources (clean-room)
* J. Bartl and L. Sætran, *Wind Energy Science* 2, 55–76, 2017,
  <https://doi.org/10.5194/wes-2-55-2017>.
* H. Sarlak, A. Frère, R. Mikkelsen and J. N. Sørensen, *Energies* 11(6), 1418, 2018,
  <https://doi.org/10.3390/en11061418>.
* J. N. Sørensen and W. Z. Shen, *Journal of Fluids Engineering* 124(2), 393–399, 2002.
* N. Troldborg, *Actuator line modeling of wind turbine wakes*, PhD thesis, DTU, 2008.
* L. A. Martínez-Tossas, M. J. Churchfield and C. Meneveau, *Wind Energy* 20(6), 1083–1096, 2017.
* A. R. Meyer Forsting, G. R. Pirrung and N. Ramos-García, *Wind Energy Science* 4, 369–383, 2019.
* docs/models/actuator-line.md.
