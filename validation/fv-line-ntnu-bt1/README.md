# NTNU Blind test 1 turbine as an actuator line, Krogstad & Eriksen 2013 (`fv-line-ntnu-bt1`)

## Purpose
The same model wind turbine as `fv-blade-ntnu-bt1`, its blades as actuator lines that turn with
the rotor (Sørensen & Shen 2002; Troldborg 2008). It checks what the disk cannot: the blades'
loading at the flow each blade meets, the tip vortices and the near wake's structure, the
automatic time step and the Gaussian spreading.

## Reference
As `fv-blade-ntnu-bt1`: Krogstad & Eriksen (2013), Renewable Energy 50, 325–333 (measured
performance and wake); Krogstad, Eriksen & Melheim (2011), the workshop's invitation (rotor,
aerofoil and tunnel). reference.csv: still to be digitised.

## Set-up
Rotor from the preset `ntnu_blind_test_1` with an S826 polar at about Re = 10⁵ typed in (see
`fv-blade-ntnu-bt1`). Actuator line: about 30 cells along the radius in a refinement zone
around the rotor and the near wake to x/D = 5 (Troldborg 2008; advisor `bp.line.cells`),
Gaussian width two cells (`bp.line.width`), at least 25 points per blade (`bp.line.points`),
the time step left to FluidCraft (the tips move one cell per step, `bp.line.time_step`). Air at
10 m/s; tip speed ratios 3, 6 and 10. LES (or DES), several revolutions to clear the start,
then averages over at least five.

## Results
Not run yet. The quick tier runs the actuator line smoke test (`fv/tests/blade_element.rs`).

## Tolerances
Targets in tolerances.toml (not checked until the reference is digitised).

## Known limitations
No tower or nacelle; rigid, straight blades; no dynamic stall; Prandtl's tip factor rather than
a smearing correction; with ε set by the mesh rather than the chord the loads near the tip come
out somewhat high (Martínez-Tossas, Churchfield & Meneveau 2017).

## How to run
`cargo xtask validate fv-line-ntnu-bt1` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Krogstad, P.-Å. & Eriksen, P. E. (2013), Renewable Energy 50, 325–333.
* Krogstad, P.-Å., Eriksen, P. E. & Melheim, J. A. (2011), "Blind test" Workshop: Calculations
  for a model wind turbine, NTNU / Gexcon AS.
* Sørensen, J. N. & Shen, W. Z. (2002), Journal of Fluids Engineering 124(2), 393–399.
* Troldborg, N. (2008), Actuator line modeling of wind turbine wakes, PhD thesis, DTU.
* Martínez-Tossas, L. A., Churchfield, M. J. & Meneveau, C. (2017), Wind Energy 20(6),
  1083–1096.
