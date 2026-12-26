# The law of the wall in the lattice Boltzmann solver (`lbm-wall-law`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
On a car or a building the layer of slow air beside a wall is far thinner than a cell of the lattice, and a wall that simply
holds the air takes up to twice the friction it should. This case checks the walls that take the friction of
[the law of the wall](../../docs/models/lattice-wall-law.md) instead: that they take what is measured, whichever way they lie
across the cells, and nothing else.

## Reference
* **Between two walls**: a direct simulation of all the eddies, Lee & Moser (2015), table 1. At a friction Reynolds number of
  1994.8 the bulk Reynolds number is 43 478, so the mean speed is 21.80 u_τ.
* **In a smooth round pipe**: measurements in air of up to 200 atmospheres, McKeon, Zagarola & Smits (2005), as their fit
  1/√λ = 1.930 log₁₀(Re √λ) − 0.537. At a friction Reynolds number of 2000 the mean speed is 20.61 u_τ.
* **In a pipe with sand on its wall**: Nikuradse's (1933) measurements with sand far higher than ν/u_τ, as his fit
  1/√λ = 1.74 + 2 log₁₀(R/k_s). With grains a sixtieth of the radius high the mean speed is 14.98 u_τ. In a smooth pipe with the
  same friction it would be 24.4 u_τ.
* **An even stream along a wall** stays as it is but for the friction (exact).

Kind: another code (direct simulation), experiment, and exact.

## Set-up
* A push that is the same everywhere holds the friction at a friction Reynolds number of 2000, so the mean speed is the
  answer: too much friction makes the flow too slow.
* The channel has flat walls 8 cells from the middle, 32 cells along the stream and 16 across. A cell is 250 times as large as
  ν/u_τ, and the layer that a wall-resolved run has to see is about 5 of them thick.
* The same with walls that rise one cell on two, which are steps in the cells.
* The pipe has a radius of 12 cells and a length of 60, and its middle lies between the cells.
* The rough pipe is the same one with sand a fifth of a cell high. Its friction Reynolds number is 10 000, so the sand is 167
  times ν/u_τ high and the viscosity no longer counts.
* Large-eddy simulation (Smagorinsky, C_s 0.14) with both collisions, in single precision. The walls take the friction of
  Reichardt's law (1951) for the speed two cells out. Rough ones take that of the same law beside a wall that lies as much further
  in as takes the measured amount off the speed (Cebeci & Chang 1978), like the walls of the finite volumes.
* The flow starts with eddies three times as strong and as large as its own. It gets 8 times h/u_τ to make its own, and the
  means are over the next 10.
* Even streams along walls that rise 1 cell on 4, on 2 and on 1, and 5 on 2, going over the steps, along them and askew, for
  200 steps, and one over a floor on which one and two boxes of finer cells stand.
* A ball that turns over a floor that slides and turns, with two blocks behind it, on one, two and three levels of cells: the
  graphics card against the processor. In some of the runs the boxes of finer cells move on the way.

## Results
Measured 2026-12-26 on the processor. The mean speed over u_τ:

| | Right | TRT | Cumulants | Walls that hold the fluid |
|---|---|---|---|---|
| Flat walls, 8 cells to the middle | 21.80 | 21.63 (−0.7 %) | 20.91 (−4.1 %) | TRT 17.15 (−21.3 %), cumulants 15.73 (−27.9 %) |
| Walls that rise one cell on two, 8 cells | 21.80 | 21.86 (+0.3 %) | 21.60 (−0.9 %) | |
| A round pipe, 12 cells to the middle | 20.61 | 20.31 (−1.5 %) | 20.16 (−2.2 %) | |
| The pipe with sand on its wall | 14.98 | 14.76 (−1.5 %) | 14.36 (−4.1 %) | |

A flow that is too slow at the friction it is given has too much friction at its own speed: 1.5 % and 8.7 % too much between
flat walls with TRT and cumulants, where walls that hold the fluid have 62 % and 92 % too much, 3.0 % and 4.5 % in the pipe, and
3.0 % and 8.8 % in the one with sand.
Of what is pushed the walls take 0.98 to 1.02, and the law gives 0.97 to 1.02 for the speed two cells out.

| | Largest | At most |
|---|---|---|
| Even stream along walls at a slant: speed anywhere, against the stream's | 2.0 % | 6 % |
| the same with walls that hold the fluid | 56 to 93 % | |
| Friction velocity along flat walls, against the law's | 0.1 % | 2 % |
| the same along rough ones: sand, and land by its roughness length | 0.7 % | 2 % |
| Even stream over a floor with boxes on it: the cells beside the floor | 9.2 % | 15 % |
| the layers over them | 3.8 % | 7 % |
| across the stream, in one layer | 1.1 % | 3 % |

The graphics card (software Vulkan, lavapipe) against the processor, for a ball over a floor with two blocks on it, on one, two and
three levels of cells, and with boxes that move: in single precision the velocities are within 1.3·10⁻⁵ of the stream and the
forces within 2.0·10⁻⁵ of the largest one, in double precision within 7.7·10⁻⁶ and 6.6·10⁻⁷.

## Tolerances
In `tolerances.toml`; the tests assert them.

## Known limitations
* With 8 cells or fewer from the wall to the middle of a pipe the turbulence dies out: the turbulence model takes too much of
  the eddies that so few cells can hold.
* Nothing here has a layer that slows down against a rising pressure, as at the back of a round body. The law is for a layer in
  balance, and on few cells the flow stays on such a body too long.

## How to run
`cargo xtask validate lbm-wall-law` (quick tier; add `--gpu` for the graphics card), `--tier standard` for the channels and
`--tier full` for the pipe too.

## Sources (clean-room)
* Nikuradse, J. (1933), Strömungsgesetze in rauhen Rohren, *VDI-Forschungsheft* 361.
* Cebeci, T. & Chang, K. C. (1978), Calculation of incompressible rough-wall boundary-layer flows, *AIAA J.* 16(7), 730–735.
* Lee, M. & Moser, R. D. (2015), Direct numerical simulation of turbulent channel flow up to Re_τ ≈ 5200, *J. Fluid Mech.* 774,
  395–415.
* McKeon, B. J., Zagarola, M. V. & Smits, A. J. (2005), A new friction factor relationship for fully developed pipe flow, *J.
  Fluid Mech.* 538, 429–443.
* Reichardt, H. (1951), Vollständige Darstellung der turbulenten Geschwindigkeitsverteilung in glatten Leitungen, *Z. angew.
  Math. Mech.* 31, 208–219.
* Asmuth, H., Janßen, C. F., Olivares-Espinosa, H. & Ivanell, S. (2021), Wall-modeled lattice Boltzmann large-eddy simulation of
  neutral atmospheric boundary layers, *Phys. Fluids* 33, 105111.
* Kawai, S. & Larsson, J. (2012), Wall-modeling in large eddy simulation: length scales, grid resolution, and accuracy, *Phys.
  Fluids* 24, 015105.
