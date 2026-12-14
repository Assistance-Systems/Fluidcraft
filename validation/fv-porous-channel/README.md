# Darcy and Forchheimer pressure drop of a porous zone in a slip channel (`fv-porous-channel`)

## Purpose
Checks the porous medium model of physics zones ("porous region" in STAR-CCM+, "porous zone"
in Fluent): the Darcy (viscous) and Forchheimer (inertial) resistances as a momentum source in
the finite-volume solver, built from the case through the solver contract, and the zone's
figures in the run's notes (pressure drop in Pa, force in N). Every other porous case builds on
this law, so it must be exact here.

## Reference
Exact solution. In plug flow through a zone that fills the channel's cross-section, the
velocity stays uniform and the pressure falls linearly through the zone by

    dp = (mu/K u + 1/2 rho C2 u^2) L

with the viscous resistance 1/K (1/m^2), the inertial resistance C2 (1/m), the superficial
velocity u and the zone length L. This is Darcy's law (Darcy 1856) with Forchheimer's quadratic
term (Forchheimer 1901), in the form and units of the Ansys Fluent Theory Guide (porous media
conditions). No uncertainty: the values in reference.csv follow from the inputs.

## Set-up
- Channel 1 m long and 0.1 m high, 2D (one cell, 0.1 m deep), 40 x 2 hexahedral cells.
- Porous zone: a box over 0.25 m < x < 0.75 m filling the channel (L = 0.5 m, 20 cells along),
  1/K = 2e4 1/m^2 and C2 = 0.04 1/m in all directions.
- Water, density 1000 kg/m^3, viscosity 1e-3 Pa s; inlet 1 m/s along x, pressure outlet,
  slip walls top and bottom; steady, laminar, SIMPLEC, 300 iterations.
- Each half of the law takes 10 Pa: dp = 20 Pa, force on the zone 0.2 N.

To rebuild it in Studio: a channel region with the inlet, outlet and slip walls above, then
New zone > Porous medium, shaped as the box, with the viscous and inertial resistances typed.

## Results
| Metric | FluidCraft | Exact | Error |
|---|---|---|---|
| Pressure drop | 20.0 Pa | 20 Pa | < 0.03 % at convergence |
| Force on the zone, x | 0.200 N | 0.2 N | < 0.03 % |

Measured with `cargo test -p fluidcraft-fv --test porous` on a development machine.

## Tolerances
The test holds both to 0.5 %: the margin covers the iterations it runs, not the model, which is
exact at convergence.

## Known limitations
The zone's resistance here is mild (each cell takes a fraction of a dynamic pressure). Where
every cell along the flow takes several dynamic pressures, the collocated pressure-velocity
coupling puts velocity wiggles in the cells at the zone's faces and the pressure drop comes out
low by about one cell's share: see [fv-packed-bed-ergun](../fv-packed-bed-ergun/README.md) and the
advisor rule `bp.porous.cell_loss`. Status stays "not-validated" until the harness has run the
case on the reference machine.

## How to run
`cargo xtask validate fv-porous-channel` (quick tier, a few seconds), or
`cargo test -p fluidcraft-fv --test porous a_porous_zone_from_the_case_takes_its_pressure_drop`.

## Sources (clean-room)
- Darcy, H. (1856), Les fontaines publiques de la ville de Dijon, Victor Dalmont, Paris.
- Forchheimer, P. (1901), Wasserbewegung durch Boden, Zeitschrift des Vereines deutscher
  Ingenieure 45, 1782-1788.
- Ansys Fluent Theory Guide, porous media conditions (the viscous and inertial resistance form);
  equations only.
