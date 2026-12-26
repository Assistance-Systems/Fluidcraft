<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# The law of the wall in the lattice Boltzmann solver

The air right at a car or a building stands still, and a few millimetres out it has most of the stream's speed. A lattice
that covers the whole car cannot have cells that small. On its larger ones a wall that simply holds the air takes far too
much friction from it: 60 to 90 % too much in a channel with eight cells from the wall to the middle. The air beside the wall
gets too slow, leaves the body too soon, and the drag comes out much too high.

But that thin layer is alike beside every wall that is as rough, and it has been measured: the **law of the wall** gives
the friction for the speed the air has a little further out. The lattice's walls take that friction, and no more.

## When it is used

By itself, where both hold:

* the grid is too coarse for the flow, so that the lattice's own turbulence model (Smagorinsky LES) is on, and
* the Reynolds number is 500 000 or more, by the part's largest size across the wind.

At lower Reynolds numbers much of the layer on a smooth part is laminar. It has less friction than the law says, and it
leaves a round part sooner: a sphere has a drag coefficient of 0.4 to 0.5 up to 300 000, and about 0.1 beyond 400 000.
You decide with **Wall treatment** in the physics:

| Wall treatment | On the lattice |
|---|---|
| All y+ (default) | the law from a Reynolds number of 500 000 |
| Wall functions | the law at any Reynolds number, for a layer that a strip or a rough nose has made turbulent |
| Low y+ | never: the walls hold the air |

In Studio: select the physics, and pick **Wall treatment**. As a command:

```json
{"command": "physics.set", "name": "Fluid", "wall_treatment": "wall_functions"}
```

and in the case file:

```toml
[[setup.physics]]
name = "Fluid"
wall_treatment = "wall_functions"
```

What is written before a run, its report and `case_get` (`derived.wall_law`) say whether the walls take the law. It holds
for the parts and for sides of the tunnel that are walls, standing still or moving, on one grid and with
[finer cells round the part](lattice-refinement.md), on the processor and on the graphics card. Where the cells are small
enough to see the layer beside a wall, below about ten times ν/u_τ, that wall holds the air as before.

## How right it is

| | Right | With the law | Walls that hold the air |
|---|---|---|---|
| **Friction** of a turbulent flow between walls, 8 cells to the middle | | 2 to 9 % too much | 62 to 92 % too much |
| between walls that rise one cell on two | | 1 % too little to 2 % too much | |
| in a round pipe, 12 cells to the middle | | 3 to 5 % too much | |
| in a pipe with sand on its wall | | 6 to 9 % too much | |
| **Drag coefficient** of a car-like body (Ahmed, 25°), 32 cells across | 0.299 | 0.27 | 0.72 |
| its lift coefficient | 0.345 | 0.20 | 0.30 |
| of a sphere at a Reynolds number of 1 million, 16 cells across | 0.1 to 0.2 | 0.05 | 0.47 |
| of a cylinder there, 16 cells across | 0.2 to 0.4 | 0.44 | 1.09 |
| of a square column, 8 cells across | 2.0 to 2.2 | 1.7 to 1.8 | 1.7 to 1.9 |
| **Wind in the streets** round a tower, 8 cells along a low block: its mean | | 19 % too little | 27 % too little |
| how much it swings | | 22 % too little | 41 % too little |
| places with a mean within a factor of two | | 95 % | 79 % |

The first of two numbers is with the TRT collision and the last with the cumulants. The flows between walls and in pipes are the
validation case [`lbm-wall-law`](../../validation/lbm-wall-law/README.md), and the car-like body is
[`lbm-ahmed`](../../validation/lbm-ahmed/README.md), which also tells where its drag comes from: the sum is near in part
because errors cancel. The tower is [`lbm-wind-tower`](../../validation/lbm-wind-tower/README.md): with the law the wind comes
closer, a quarter too weak beside the tower and a third behind it, where it was two fifths too weak in both places.

The square column is measured at a Reynolds number of 22 000 (Lyn et al. 1995) and calculated at 1 million. The air leaves such
a column at its edges at any speed, so friction counts for little there.

## How many cells

* **Round a body** 32 cells or more across it. On 16 the air stays on a round body too long, and its drag gets too low.
* **Between two walls or in a pipe** 12 cells or more from the wall to the middle. With 8 the eddies die out in a pipe.

## How it works

The friction comes from Reichardt's law (1951), which holds from the wall itself out through the layers where the speed
goes with the logarithm of the distance:

```
U/u_τ = ln(1 + κy⁺)/κ + 7.8 [1 − exp(−y⁺/11) − (y⁺/11) exp(−0.33y⁺)],    y⁺ = y u_τ/ν,   κ = 0.41
```

The speed U is that of the cell two cells further out, since the first ones have too few eddies to get theirs right (Kawai
& Larsson 2012). The fluid beside the wall gets the friction as a force on it.

Beside a [rough wall](wall-roughness.md) the fluid moves as if a smooth wall lay a little further in (Cebeci & Chang 1978), by
the y₀ that takes as much off the speed as was measured for that roughness: sand, pipes as they are sold, or land with its
roughness length. The finite volumes have the same law. It holds for parts and for sides of the tunnel. The ground under a
wind takes the friction of its land only [with gusts](gusts.md).

The rest of the work is to make the wall take *nothing else*. The lattice's fluid is particles that go from cell to cell,
and those that meet a wall must come back from it. The wall slides along with the fluid beside it at the speed that leaves
none of its momentum behind (after the *inverse momentum exchange* of Asmuth et al. 2021). A wall that is curved or at a
slant is steps in the cells, and a stream along it would push on every step. So the cells beside the wall are joined by
openings, found once before the run: what a stream carries into the steps of one cell comes out of those of its
neighbours, with its momentum. The text at the top of `src/solver/wall_law.rs` has the equations.

At a **sharp edge** a stream does not turn. It leaves the body along the face that it came by, and the next face begins behind
it. So the wall beside an edge lies as the face there that meets the stream the most, or as the mean of the faces where the
edge lies along the stream.

These hold without friction, and are tested in that file:

* An even stream along a wall goes on as it is, at any slant.
* A swirl in a closed shape loses a little of its speed, and never gains any.
* A stream round a ball keeps to the flow of a fluid without viscosity: next to no drag.
* What the walls take is what the fluid loses, in every step.
* A house on a ground without friction, or any half of a body on a mirror, has round it the flow that the whole one has.

## What it does not do

* **Where the flow leaves a smooth body.** The law holds for a layer in balance. Where the pressure rises strongly along
  the wall the layer is not, and the lattice's cells are too large to see it slow down there. Behind sharp edges that
  does not matter, since the flow leaves the body at the edge.
* **Whether the air comes back to a slope behind an edge.** The slant at the back of the car-like body decides it: at 25° the
  air comes back to it, and at 35° it does not and the lift is gone. On 32 cells the air is on the slant in both, so at 35° the
  lift coefficient is 0.36 where 0.004 is measured, and the drag 16 % too high.
* **A layer thinner than two cells.** The law takes the speed 2 to 3 cells out. Where the layer of slow air ends before that,
  as on the front of a body, the friction is that of a thicker layer: too low, by 40 % on the car-like body on 32 cells.
* **Narrow gaps and corners.** Where the fluid is shut in from more sides than two, the walls hold it as they do without the
  law: between walls that face each other a cell apart, in the wedge where a wheel stands on the road, in a corner of three
  walls, and in the cells at the foot of a wall that leans over the ground. The gap under a car or between two buildings needs
  four cells or more for the law to count on both sides of it.
* **Heat.** The lattice solver has none.

## Sources

* J. Nikuradse, "Strömungsgesetze in rauhen Rohren", *VDI-Forschungsheft* 361 (1933)
* T. Cebeci & K. C. Chang, "Calculation of incompressible rough-wall boundary-layer flows", *AIAA J.* 16(7), 730–735
  (1978), [doi 10.2514/3.7571](https://doi.org/10.2514/3.7571)
* H. Reichardt, "Vollständige Darstellung der turbulenten Geschwindigkeitsverteilung in glatten Leitungen", *Z. angew.
  Math. Mech.* 31, 208–219 (1951), [doi 10.1002/zamm.19510310704](https://doi.org/10.1002/zamm.19510310704)
* S. Kawai & J. Larsson, "Wall-modeling in large eddy simulation: length scales, grid resolution, and accuracy", *Phys.
  Fluids* 24, 015105 (2012), [doi 10.1063/1.3678331](https://doi.org/10.1063/1.3678331)
* H. Asmuth, C. F. Janßen, H. Olivares-Espinosa & S. Ivanell, "Wall-modeled lattice Boltzmann large-eddy simulation of
  neutral atmospheric boundary layers", *Phys. Fluids* 33, 105111 (2021),
  [doi 10.1063/5.0065701](https://doi.org/10.1063/5.0065701)
* M. Lee & R. D. Moser, "Direct numerical simulation of turbulent channel flow up to Re_τ ≈ 5200", *J. Fluid Mech.* 774,
  395–415 (2015), [doi 10.1017/jfm.2015.268](https://doi.org/10.1017/jfm.2015.268)
* E. Achenbach, "Experiments on the flow past spheres at very high Reynolds numbers", *J. Fluid Mech.* 54(3), 565–575
  (1972), [doi 10.1017/S0022112072000874](https://doi.org/10.1017/S0022112072000874)
* D. A. Lyn, S. Einav, W. Rodi & J.-H. Park, "A laser-Doppler velocimetry study of ensemble-averaged characteristics of the
  turbulent near wake of a square cylinder", *J. Fluid Mech.* 304, 285–319 (1995),
  [doi 10.1017/S0022112095004435](https://doi.org/10.1017/S0022112095004435)
* The cylinder: five measurements in table 4 of B. Miralles & B. Koobus, "Simulation of the flow past a circular cylinder from
  sub-critical to super-critical Reynolds numbers using an intermittency-based hybrid model" (2023),
  [preprint](https://imag.umontpellier.fr/~koobus/NORMA.d/Delivrables.d/papierJFS.pdf)
