# Porous media and plants in the lattice Boltzmann solver (`lbm-zones-media`)

## Purpose
A porous filter and the leaves of a tree hold the flow back in the cells they cover. The lattice
Boltzmann step takes their force from the velocity it changes, so it solves for the two together. This
case checks that step where the flow has an exact solution: with every collision (laminar, large-eddy,
cumulant), on cells the zone covers in part, over the border between grids of different spacing, and
on the graphics card against the processor.

## Reference
Exact solutions, `reference.csv`:

* **Filter.** Air of speed U through a thickness L loses L (D U + E U²) of its pressure over the
  density, with D and E Darcy's and Forchheimer's resistances.
* **Channel filled with a porous medium.** Brinkman's equation ν u″ − (ν/K) u + g = 0 between walls H
  apart: u = (g K/ν) (1 − cosh(y/√K)/cosh(H/(2√K))) (Brinkman 1949).
* **Wind over plants.** With a constant viscosity ν u″ = E u² gives u = 6 ν/(E (y + y₀)²). With an eddy
  viscosity (C_s Δ)² |u′| the wind dies out as U exp(−β y), β = (E/(2 (C_s Δ)²))^⅓, the shape that Inoue
  (1963) gives for a constant mixing length.
* **Fluid at rest that is pushed and held back.** du/dt = g − D u − E u², in time.
* **A push at an angle** on a medium that holds the flow back more across than along: the velocity at
  which push and resistance are equal along each of its directions.

The graphics card is held against the processor.

## Set-up
In lattice units (cells and steps), `tests/lattice_zones.rs`:

* Filter: 48 cells along the flow, U = 0.05, D = 0.002, E = 0.09, from cell 20 to 26 (on the cells'
  faces), 20.3 to 24.9 (between them) and 20.2 to 20.7 (thinner than a cell), and one with D = 0.5,
  E = 10 that takes 40 dynamic pressures in one cell.
* Channel: H²/K = 25, 8, 16 and 32 cells across.
* Wind over plants: 60 cells deep; E = 0.02 without and 6·10⁻⁵ with the eddy viscosity (C_s = 0.17).
* Two grids: a filter 6.8 cells thick with one end on a grid of half the spacing.
* Graphics card: a tree, a slanted filter and a propeller disk through one another, on one, two and
  three grids, in single and double precision.

`tests/tunnel_zones.rs` has the filter in a wind tunnel as a case gives it, in SI units: 0.113 m thick,
D = ν · 15 000 1/m², C₂ = 20 1/m, in air at 2 m/s.

## Results

| Flow | Largest error |
|---|---|
| Filter: pressure drop, force, power over flow; laminar and large-eddy collision | below 0.01 % |
| the same with the cumulant collision, whose fluid is a little denser before the filter | below 1 % |
| Porous channel, 8, 16 and 32 cells across | 0.33 %, 0.087 %, 0.022 % (second order) |
| Wind over plants, constant viscosity | 0.009 % of the wind at the tops |
| Wind over plants, eddy viscosity | 0.12 % |
| Filter on two grids: pressure drop | 0.02 % (laminar), 0.43 % (cumulant, large-eddy) |
| Graphics card against the processor, single precision | 0.0001 % of the stream |
| Filter in the wind tunnel: 9.492 Pa | 9.496 Pa (+0.05 %), 9.520 Pa with the cumulant collision (+0.3 %) |

## Tolerances
In `tolerances.toml`; the tests assert them.

## Known limitations
The graphics card was a software one (lavapipe). A fluid at rest and a uniform flow say nothing about the
eddies that a real filter or crown makes below the size of a cell: the lattice leaves them out.

## How to run
`cargo xtask validate lbm-zones-media` (quick tier, about 2 minutes; add `--gpu` for the graphics card).

## Sources (clean-room)
* Brinkman, H. C. (1949), A calculation of the viscous force exerted by a flowing fluid on a dense swarm
  of particles, Applied Scientific Research A 1, 27–34.
* Guo, Z. & Zhao, T. S. (2002), Lattice Boltzmann model for incompressible flows through porous media,
  Physical Review E 66, 036304.
* Guo, Z., Zheng, C. & Shi, B. (2002), Discrete lattice effects on the forcing term in the lattice
  Boltzmann method, Physical Review E 65, 046308.
* Inoue, E. (1963), On the turbulent structure of airflow within crop canopies, Journal of the
  Meteorological Society of Japan 41, 317–326.
