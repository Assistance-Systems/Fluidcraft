# Deep bubble plume with expanding gas (`eulerian-subsea-plume-expansion`)

## Purpose
Validation of the Eulerian model's expanding gas in a round bubble plume from a deep release. In a
50 m plume the gas volume grows about six-fold on the way up; the plume's buoyancy, its entrainment
and its surface current follow. Users meet the flow in subsea blowouts and pipeline leaks.

## Reference
Experiment: Milgram, J. H. (1983), Mean flow in round bubble plumes, *J. Fluid Mech.* 133, 345-376
(plume heights 3.66 to 50 m, gas flow rates 0.0002 to 0.59 normal m3/s, from the abstract).
reference.csv holds no experimental numbers yet: the centreline mean water velocity and the plume
width against height are to be digitised from the paper.

Exact for the model (the quick run): for an ideal gas at constant temperature in a steady column the
gas mass flux rho_g j_g is the same at every height and rho_g is proportional to p, so
j_g(z) = j_g(0) p(0)/p(z).

## Set-up
As eulerian-subsea-bubble-plume, with gas expansion on (the diameter given at the standard
atmosphere; it follows the density) and the source's gas flow given as a mass flow through the
inlet (fraction and velocity at the source depth's density).

## Results
None against the experiment yet. The quick run (a 20 m column, 2 x 40 cells, an outlet at the
surface, gas at fraction 0.02 and 0.2 m/s from the floor, laminar): the gas volume flux over its
value at 2 m against the pressure ratio: 1.38 against 1.39 at 10 m and 2.18 against 2.25 at 18 m
(first-order upwind); the gas mass balance closes to 1e-17 kg; bubbles at 18 m are 1.3 times the
size at 2 m, following d proportional to rho^(-1/3).

## Tolerances
See tolerances.toml.

## Known limitations
* One bubble diameter unless the population balance is on; no gas dissolving (a deep release of
  CO2 or methane dissolves on the way up).
* The water surface is flat (no free surface).
* Isothermal gas unless heat between the phases is on (no pressure work).

## How to run
`cargo xtask validate eulerian-subsea-plume-expansion` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Milgram (1983), J. Fluid Mech. 133, 345-376.
* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer.
