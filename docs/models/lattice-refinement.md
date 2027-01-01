<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Finer cells round the part in the lattice Boltzmann solver

A lattice has cubes of one size. A tunnel is many times as large as the part in it, so with small cells everywhere most of
them are spent on air that hardly changes. With **local refinement** the far field gets large cells, and boxes inside each
other get smaller and smaller ones: each has cells of half the size of those round it, and takes two time steps for each
one of theirs. The part is in the innermost box, where all its forces are taken.

A car or a building stands on the ground, and so do the boxes round it: they reach all the way down.

## Set it up

In Studio: select the lattice's mesh. **Local refinement** has *Off*, *Auto*, and *Fixed levels* where you choose how many.

As a command, and on the command line:

```json
{"command": "case.set", "cells": 48, "refinement": {"mode": "auto"}}
```

```sh
fluidcraft tunnel car.stl --speed 30 --cells 48 --refine auto
```

| Setting | Default | |
|---|---|---|
| `cells` (*Cells across part*) | | The cells across the part **in the innermost box**. Turning refinement on keeps them |
| `mode` | `off` | `auto` halves the cells as many times as leaves 8 or more across the part in the far field, three at most. `fixed` takes `levels` |
| `levels` | 2 | How many boxes there are inside each other, 1 to 4 |
| `margin` (*Room round the part*) | 0.5 | How far the innermost box reaches round the part, in part lengths, and at least eight of its cells. The next one out reaches twice as far |
| `wake` (*Wake length*) | 1.5 | How much further it reaches behind the part, in part lengths. The next one out has twice as much |
| `dynamic` (*Follow the flow*) | off | The boxes are moved and sized while the flow runs, to cover the cells it changes most in |

*Follow the flow* goes by the vorticity or the velocity gradient times the size of the cell, over the speed of the wind, and
refines where that is above the `threshold` (0.05). It is checked every `interval` (0.05) of the time the wind takes through
the tunnel. `max_cells_m` caps the cells, in millions.

## Where the boxes are

* The innermost box has the room you give it round the part, and the wake length more behind it. Each box further out has
  twice as much of both. A part length is the larger of the part's width and height, as for the cells across it.
* Round a wide, low part, such as a town, half a part length is much more air than the part disturbs: most of the cells are
  then high over it. A smaller `margin` gives the same cells to the ground.
* A box that comes near the ground, a wall or a mirror of the tunnel goes all the way to it and stands on it. The plane of
  the ground is the same in all of them, the bottom of the domain.
* From an inlet, an outlet or another side with a given velocity the boxes keep their distance: the damping layer in front of
  it, and two cells.

A part that does not fit in the innermost box, since it reaches to an inlet or an outlet, is refused. What is outside that
box would be neither in the flow nor in the forces.

The wind over land and the boundary layer on a floor are sheared all the way. That says nothing of where the part disturbs
them, so boxes that follow the flow go by what a cell has more than half the cells at the same height.

## The sides of the tunnel

All sides lie where the domain has them, whatever the size of the cells: walls, mirrors, inlets and outlets. A tunnel as wide
as the part, between two mirrors, is filled by it from the one to the other. Where the distances do not go up in whole cells
of the coarsest level, a side is moved by half a cell at most. A part in the middle that is a whole number of cells wide gets as
many whole cells on each side, so that a flow that should be alike on both sides is so in the cells too.

In front of an inlet, an outlet and other sides with a given velocity there is a layer that damps sound, but not [in still
air](lattice-gas.md#still-air-and-open-sides). It is half as deep as the part is across, and at least 8 of its cells; where the
cells are larger, it is as deep and as strong. It is thicker air, so it also holds back what passes along it. With the velocity
given on all four sides, 4 diameters apart, a sphere has 3 % more drag than without the layer at a Reynolds number of 100, and
5 % more at 100 000. That is the tunnel that `fluidcraft tunnel` puts round a part without a case. A new case has mirrors there
(*slip walls*), which have no such layer.

## How many levels

A box of the coarsest cells must still see the part: with fewer than about 8 of them across it, the pressure in front of
the part and the edge of its wake are poorly drawn out there. That is what `auto` keeps to. In a sheared wind over the ground
the air that comes to the part has been carried there by the large cells too: give the lowest ones a height well under
that of the part.

What a box more costs in accuracy, for a sphere at a Reynolds number of 100 with 16 cells across it in the innermost box and
a wake length of 1.5, against the same tunnel in cells of that size:

| Boxes | Cells across the sphere in the far field | Drag with TRT | Drag with cumulants |
|---|---|---|---|
| 1 | 8 | −0.1 % | 0.0 % |
| 2 | 4 | −0.4 % | −0.1 % |

A tunnel in nothing but the large cells of the first line gives 7 % more drag than the small ones do, and 20 % more with the
Smagorinsky model.

The time goes with the number of cells and the steps they take. A box has eight cells for each one it covers and takes two
steps for each of theirs, so nearly all the work is in the innermost one.

## How the boxes join

The outermost layer of a box is filled from the cells outside it before each of its steps, and the cells outside get the
box's flow back once it has caught up with them. Between the two the flow is handed over as density, velocity and strain
rate, and the populations are made again from those (Filippova & Hänel 1998; Dupuis & Chopard 2003), so that viscosity and
turbulence model may differ from the one to the other. In time the layer goes in a straight line from one of the outer
steps to the next.

In space straight lines are not enough. Between eight cells the velocity then bulges less than the flow does, and as the
stress feels the difference over a cell, the edge of a box holds the flow back (Lagrava et al. 2012). The gradients in the
eight cells say how it bulges, without reaching further out (Geier, Greiner & Korvink 2009). A small cell has its centre a
quarter of the way from one large cell to the next, and along an axis it takes

    u = 0.9 u₀ + 0.1 u₁ + h (0.16875 u₀′ − 0.01875 u₁′)

with the value and the gradient of the nearer of the two and of the further one, h apart. There are more weights that give a
flow of the second degree exactly. These are the ones that also hand back what they were given: a large cell under the box,
which gets the flow of its eight small ones in the same way, has its own value again. With ¾ and ¼, which look more natural,
a wave six large cells long loses 4.5 % of its height each time that it goes in and out, as if the air were thicker at the
edge, and so does a wind over the ground: 1 to 7 % in its lowest cells.

A small cell beside the ground is closer to it than any large one. There the large cells beyond the ground are the images of
the nearest ones: in a mirror the flow that is seen in it, and in a wall the curve through its plane, where the velocity is
0, that has the velocity and the gradient of the cell in front of it.

What more there is in the populations of a cell depends on the collision, and a cell at the edge is made as its own collision
would have left it:

* **The two-relaxation-time collision (TRT).** What is odd in its populations relaxes in a time τ₋ of its own (Ginzburg,
  Verhaeghe & d'Humières 2008), a long one where the viscosity is low, so a cell also holds how the momentum flux
  Π = uu − 2νS changes along each of its directions c, and how that changes once more:

      −(τ₋ − 1) w P + (τ − 1)(τ₋ − ½) w c·∇P    with    P = 4.5 (cc − I/3) : (c·∇)Π − 3 c·(∇·Π)

  Both are taken from the same eight cells. Without them the drag of a sphere goes up and down with the size of its box.
* **TRT with the Smagorinsky model** is regularised: of what differs from the equilibrium only the stress goes on from one
  step to the next. Then τ₋ is 1, the first of the two is gone, and of the second one what it adds to the stress is left.
* **Cumulants** take the flow as one that moves along with the cell sees it, where both are as good as nothing. A cell gets
  the populations that the collision itself leaves with that density, velocity and stress, up to the sixth order.

A level whose viscosity is so low that its relaxation time is under 0.52 has the Smagorinsky model also in a run without a
turbulence model. Without it such a run breaks down at the edges.

## How well they join

Flows with a known answer, in cells that would do without the box. The error is the largest anywhere, as a share of the
highest speed, and *alone* is the same grid without a box:

| Flow | Box | TRT | Cumulant |
|---|---|---|---|
| Channel 12 cells deep | in the middle | 0.004 % | 0.35 % |
| | on one wall | 0.003 % | 0.35 % |
| | on both | 0.003 % | 0.34 % |
| | *alone* | 0.0001 % | 0.35 % |
| Vortices 16 cells across that die away | in the middle | 0.2 % | 0.5 % |
| | on the ground | 0.2 % | 0.7 % |
| | on ground and roof | 0.3 % | 0.6 % |
| | *alone* | 0.1 % | 0.5 % |

With straight lines between the cells the edges of the box took 4 to 6 % of the flow in the channel, and the vortices were 8
to 10 % off.

A block on the ground at a Reynolds number of 20, 6 cells high in the box and 3 outside it, against the whole tunnel in cells
as small as the box's, which takes 4.3 times as many:

| Ground | Collision | Drag | Lift, as a share of the drag |
|---|---|---|---|
| slides along | TRT | +0.5 % | +0.8 % |
| holds the air | cumulant | +0.4 % | +0.2 % |
| holds the air | TRT | +0.2 % | +2.6 % |

In the last one the large cells are what costs: alone they give 15 % less drag than the small ones.

The tests are in `tests/refine_ground.rs` and `tests/refine.rs`. A sphere in a stream is in
[`validation/lbm-refinement`](../../validation/lbm-refinement/README.md), and one with boxes that follow the flow in
[`validation/lbm-dynamic-refinement`](../../validation/lbm-dynamic-refinement/README.md).

## What it does not do

* Smaller cells at the ground resolve more of its boundary layer, but not all of it at the Reynolds number of a car or a
  building. What they do not see there is up to the [law of the wall](lattice-wall-law.md).
* A run with boxes saves no restart file, so it cannot be taken up again.
* The boxes are boxes: a long thin part at a slant gets fine cells in the whole box round it.

## Sources

* I. Ginzburg, F. Verhaeghe & D. d'Humières, "Two-relaxation-time lattice Boltzmann scheme: about parametrization, velocity,
  pressure and mixed boundary conditions", *Commun. Comput. Phys.* 3(2), 427–478 (2008),
  [global-sci.com](https://www.global-sci.com/cicp/article/view/5523)
* M. Geier, A. Greiner & J. G. Korvink, "Bubble functions for the lattice Boltzmann method and their application to grid
  refinement", *Eur. Phys. J. Special Topics* 171, 173–179 (2009),
  [doi:10.1140/epjst/e2009-01026-6](https://doi.org/10.1140/epjst/e2009-01026-6)
* D. Lagrava, O. Malaspinas, J. Latt & B. Chopard, "Advances in multi-domain lattice Boltzmann grid refinement",
  *J. Comput. Phys.* 231(14), 4808–4822 (2012), [doi:10.1016/j.jcp.2012.03.015](https://doi.org/10.1016/j.jcp.2012.03.015)
* O. Filippova & D. Hänel, "Grid refinement for lattice-BGK models", *J. Comput. Phys.* 147, 219–228 (1998),
  [doi:10.1006/jcph.1998.6089](https://doi.org/10.1006/jcph.1998.6089)
* A. Dupuis & B. Chopard, "Theory and applications of an alternative lattice Boltzmann grid refinement algorithm",
  *Phys. Rev. E* 67, 066707 (2003), [doi:10.1103/PhysRevE.67.066707](https://doi.org/10.1103/PhysRevE.67.066707)
