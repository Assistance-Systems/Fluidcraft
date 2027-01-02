# Pressure drop through a packed bed of spheres against Ergun (1952) (`fv-packed-bed-ergun`)

## Purpose
Checks the "packed bed" source of a porous zone's resistances (Studio: Resistance from > Packed
bed of spheres): FluidCraft works the viscous and inertial resistances out from the particle
diameter and the porosity with Ergun's equation, and the finite-volume solver must then give
Ergun's pressure drop. Packed beds are strongly resistive (each particle diameter of bed takes
tens of dynamic pressures), so the case also shows whether the solver copes with a large jump in
resistance at the bed's faces.

## Reference
Ergun, S. (1952), Fluid flow through packed columns, Chemical Engineering Progress 48(2), 89-94:

    dp/L = 150 mu (1 - eps)^2 u / (eps^3 d^2) + 1.75 rho (1 - eps) u^2 / (eps^3 d)

with the superficial velocity u, particle diameter d and porosity eps, an empirical correlation
of measured pressure drops through packed beds. FluidCraft
uses it as 1/K = 150 (1 - eps)^2 / (eps^3 d^2) and C2 = 3.5 (1 - eps) / (eps^3 d), so this case
first verifies the implementation and the discretisation against the correlation (value in
reference.csv). Validation proper compares with measured beds; Macdonald, El-Sayed, Mow and
Dullien (1979) compiled such data and refitted the constants (180 and 1.8 for smooth particles).
Those data are still to be digitised.

## Set-up
- Channel 1 m long and 0.1 m high, 2D (one cell, 0.1 m deep); 40 x 2 and 160 x 2 cells.
- Bed: a box over 0.25 m < x < 0.75 m filling the channel (L = 0.5 m), spheres of d = 0.05 m at
  porosity 0.4: 1/K = 3.375e5 1/m^2, C2 = 656.25 1/m.
- Water (1000 kg/m^3, 1e-3 Pa s) at 1 m/s superficial; slip walls; steady, laminar, SIMPLEC,
  400 iterations.
- Ergun: dp/L = 337.5 + 328125 Pa/m, dp = 164.2 kPa over the bed. The particle Reynolds number
  rho u d / (mu (1 - eps)) is about 8e4, well above the range packed-bed correlations are
  usually fitted over: the set-up checks the numerics, not the correlation.

To rebuild it in Studio: New zone > Porous medium on the box, Resistance from > Packed bed of
spheres, particle diameter 0.05 m, porosity 0.4.

## Results
| Grid | Cells along the bed | Dynamic pressures per cell | Ergun | Error of the reported pressure drop | Up to 0.14.0 |
|---|---|---|---|---|---|
| n40 | 20 | 16 | 164.2 kPa | -0.00015 % | -6.0 % |
| n160 | 80 | 4 | 164.2 kPa | -0.00015 % | -1.0 % |

Measured with `cargo test -p fluidcraft-fv --test porous -- --nocapture` on a development machine on
2026-12-31. The coefficients themselves equal Ergun's (unit test `an_ergun_bed_uses_its_coefficients` in
fv/src/porous.rs).

Up to 0.14.0 the pressure on the faces between the bed and the free water was taken halfway between
those in the two cells, though all of the resistance is on the bed's side. The velocities in the two or
three cells at each face were off (from 0.59 to 1.39 m/s on the coarse grid), and the pressure drop came
out low by about one cell's share. Now the resistance acts through the cells' faces as the pressure does
(fv/src/simple/resistance.rs).

## Tolerances
The test holds both grids to 0.01 % (tolerances.toml): the margin covers the 400 iterations it runs, not
the scheme, which is exact here at convergence.

## Known limitations
- The faces of the bed follow the cells here. Where a zone's edge is jagged, the speeds in the cells
  beside it are off by some per cent; the pressure drop is not (`fv/tests/stream_through_a_body.rs`).
- Free-surface runs still take the pressure at a zone's faces halfway between the cells: see the
  limitations in [porous zones and nets](../../docs/models/porous-and-nets.md).

## How to run
`cargo xtask validate fv-packed-bed-ergun` (quick tier, a few seconds), or
`cargo test -p fluidcraft-fv --test porous a_packed_bed_takes_ergun_s_pressure_drop`.

## Sources (clean-room)
- Ergun, S. (1952), Fluid flow through packed columns, Chem. Eng. Prog. 48(2), 89-94.
- Macdonald, I. F., El-Sayed, M. S., Mow, K. and Dullien, F. A. L. (1979), Flow through porous
  media: the Ergun equation revisited, Ind. Eng. Chem. Fundam. 18(3), 199-208.
- Mencinger, J. and Zun, I. (2007), On the finite volume discretization of discontinuous body
  force field on collocated grid: application to VOF method, J. Comput. Phys.,
  doi:10.1016/j.jcp.2006.06.021 (the cause of the error up to 0.14.0, concept only).
