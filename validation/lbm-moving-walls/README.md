# Walls that move in the lattice Boltzmann solver (`lbm-moving-walls`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the walls that slide and turn in the lattice Boltzmann solver, as the ground under a car, its wheels, a belt and a
drum do (*Wall moves*, [rotating walls](../../docs/models/rotating-frames.md)): the flow they drag along, and the force and
the torque they feel from it.

## Reference
Exact solutions, and a published table:

* a belt over a wall at rest, *u = U z / h*, with the force μU/h on each area of it (plane Couette flow);
* a cylinder that turns in a wider one, *u = A r + B / r*, with the torque 4πμω r₁²r₂²/(r₂² − r₁²) per length (Couette 1890);
* the flow a lid stirs in a square cavity at a Reynolds number of 100, on the line through its middle: table I of Ghia, Ghia &
  Shin (1982), who give about 1 % for its accuracy. The same table as in [`fv-cavity-re100`](../fv-cavity-re100/README.md).

Kind: analytical, and another code for the cavity.

## Set-up
Both collisions (TRT and cumulants) in double precision, unless said otherwise.

* The belt is a side of the domain, 10 cells from one at rest, and slides askew to the cells. What it is told of a velocity
  through itself does nothing.
* Two solids whose surfaces lie anywhere between the cells, one of which slides (TRT).
* Radii of 8 and 17 cells, with the axis between the cells.
* The cavity has 64 × 64 cells, and its lid goes a tenth of a cell in a step.
* Two boxes of finer cells inside each other that stand on the wall that moves: under a stream that goes along with it, which
  must stay as even as it was, and under a belt.
* A ball that turns over a floor that slides and turns, in a stream, on one grid and with one and two boxes of finer cells, while
  the walls come up to their speed and after that: the graphics card against the processor.

## Results
Measured 2026-12-25 on the processor:

| | TRT | Cumulants | At most |
|---|---|---|---|
| Belt: velocity, of the belt's | 2.1·10⁻⁸ | 2.1·10⁻⁸ | 2·10⁻⁵ |
| Solid that slides: velocity, of its own | 2.2·10⁻⁸ | | 1·10⁻³ |
| the force on it, against the exact | less than 0.0001 % | | 0.1 % |
| Cylinder that turns: velocity, of its surface's | 0.69 % | 0.74 % | 1 % |
| the torque on it, against the exact | −0.19 % | −0.16 % | 1 % |
| Lid of a cavity: velocity against the table, of the lid's | 0.48 % | | 1 % |
| Stream over a ground that goes along, with boxes | 3.7·10⁻⁸ | 3.6·10⁻⁸ | 1·10⁻⁷ |
| Belt with boxes on it | 8.6·10⁻⁶ | 2.8·10⁻⁵ | 1·10⁻⁴ |

The graphics card (software Vulkan, lavapipe) against the processor, for the ball over the floor on one, two and
three levels of cells: in double precision the velocities are within 1·10⁻⁸ of the stream and the forces within
7·10⁻⁷ of the largest one, in single precision within 3·10⁻⁶ and 1.5·10⁻⁵ (2026-12-25).

## Tolerances
In the table and in `tolerances.toml`; the tests assert them.

## Known limitations
* Only what a wall's motion has along the wall counts. A blade that turns does not push the fluid in front of it: that takes a
  rotating zone, which the finite volumes have.
* These walls hold the flow. Walls that take the friction of the law of the wall, moving or not, are in
  [`lbm-wall-law`](../lbm-wall-law/README.md).
* Nothing here is a measurement.

## How to run
`cargo xtask validate lbm-moving-walls` (quick tier, about a minute; add `--gpu` for the graphics card).

## Sources (clean-room)
* Ladd, A. J. C. (1994), Numerical simulations of particulate suspensions via a discretized Boltzmann equation. Part 1.
  Theoretical foundation, *J. Fluid Mech.* 271, 285–309.
* Bouzidi, M., Firdaouss, M. & Lallemand, P. (2001), Momentum transfer of a Boltzmann-lattice fluid with boundaries, *Phys.
  Fluids* 13, 3452–3459.
* Couette, M. (1890), Études sur le frottement des liquides, *Ann. Chim. Phys.* 21, 433–510.
* Ghia, U., Ghia, K. N. & Shin, C. T. (1982), High-Re solutions for incompressible flow using the Navier-Stokes equations and a
  multigrid method, *J. Comput. Phys.* 48, 387–411.
