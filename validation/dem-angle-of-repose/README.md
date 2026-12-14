# Angle of repose of a heap of glass spheres (Zhou, Xu, Yu & Zulli 2002) (`dem-angle-of-repose`)

## Purpose
The angle of repose, the steepest slope a heap of grains keeps at rest, is the first number
users calibrate a DEM against: it sums up sliding friction, rolling friction and the packing of
the grains. Spheres alone roll off any heap unless something resists their rolling, so the
angle checks the rolling-resistance model as much as the friction. The case compares the heaps
of FluidCraft's DEM with measured and simulated heaps of glass spheres.

**Status: not validated: data to be digitised.** The full case needs the container and the
pouring of the paper, and its angles, which the paper gives in figures. No value has been read
from it yet (the paper could not be opened without a subscription when this was last tried,
December 2026), so no angle is compared. Only the quick run was run: rough spheres filled into
a box settle into a heap.

## Reference
* Zhou, Y.C., Xu, B.H., Yu, A.B. and Zulli, P. (2002). An experimental and numerical study of
  the angle of repose of coarse spheres. Powder Technology 125(1), 45–54.
  Experiments with glass spheres and DEM simulations of them:
  the angle of repose against sliding friction, rolling friction, sphere diameter and the
  thickness of the container. Kind of reference: experiment, with the authors' DEM.
* Zhou, Y.C., Wright, B.D., Yang, R.Y., Xu, B.H. and Yu, A.B. (1999). Rolling friction in the
  dynamic simulation of sandpile formation. Physica A 269(2–4), 536–553: why heaps of spheres
  need rolling friction, and how the angle grows with it.
* Ai, J., Chen, J.-F., Rotter, J.M. and Ooi, J.Y. (2011). Assessment of rolling resistance
  models in discrete element simulations. Powder Technology 206(3), 269–282: the rolling
  resistance model of FluidCraft's DEM (model A, a torque μ_r R* f_n against the rolling).

Data: the measured and simulated angles in the paper's figures, to be digitised with the figure
numbers recorded in reference.csv. The container, sphere sizes, materials and the way the heap
is poured are taken from the paper when the case is set up; none are assumed here.

**What to compare:** the angle of repose against the sliding friction, the rolling friction, the
sphere diameter and the container's thickness, as the paper varies them.

## Set-up (planned)
* Geometry: the paper's container and base, as a mesh whose walls are the container's walls (any
  coarse mesh: the DEM finds contacts on its own grid; cells of three sphere diameters or more,
  advisor rule `bp.dem.cell_size`, if the flow is solved too).
* Physics: Particles → *DEM (colliding spheres)*, *Dry (no drag or buoyancy)*; the *Particle
  contact material* glass with the paper's sliding and rolling friction and restitution; the
  walls' *Wall contact material* from the paper (`boundary.dem` gives a wall its own).
* Injector: the spheres poured from the paper's opening at its rate (a point or surface injector
  with a mass flow), or a fill of the container released at once (*Fill a box*, without
  settling), as the paper does it.
* Run until the heap is at rest (the kinetic energy in `dem.csv` falls to nothing), then fit a
  straight line to the outermost spheres on each side of the heap and average the two angles.

## The quick run: a fill settles into a heap
`a_fill_settles_into_a_heap` (particles/tests/dem.rs): 120 spheres of 8 mm (2500 kg/m³) are
filled into a 60 × 60 × 50 mm box over the middle of a 0.2 × 0.2 m floor and settled under
gravity (*Settle under gravity first*), dry, on a 4 × 4 × 2 mesh. The spheres are soft and rough
(E = 10⁷ Pa, ν = 0.25, restitution 0.3, sliding friction 0.5, rolling friction 0.1), as are the
walls. The run must report that the fill settled, every sphere must be at rest, the highest
centre more than 3 radii up, the spheres within 20 mm of the axis higher on average than those
further out by a quarter radius or more, ten or more spheres above the first layer, and ten or
more outside the box they fell from.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (120 spheres) | a heap at rest, higher in the middle | yes: highest centre 16.8 mm, mean height 7.05 mm within 20 mm of the axis against 4.72 mm further out, 27 spheres above the first layer, 48 outside the box they fell from | qualitative |
| full | angle of repose | not run | data to be digitised |

## Tolerances
Quick run: qualitative checks, as 120 spheres make too small a heap for an angle. Full case
(planned): the angle within 3° of the measured one, about the scatter of measured angles of
repose; to be set from the first runs and the paper's own scatter.

## Known limitations
FluidCraft does not measure the angle of a heap itself yet: fit it to the final positions of the
spheres (*Particle tracks*). The spheres are spheres: real grains' shape is stood in for by the
rolling friction, which has to be calibrated. Walls do not move, so a heap cannot be formed by
lifting a cylinder. The restitution does not depend on the impact speed.

## How to run
`cargo xtask validate dem-angle-of-repose` (quick tier: the quick run above, under a second), or
`cargo test -p fluidcraft-particles --test dem a_fill_settles_into_a_heap`.

## Sources (clean-room)
The papers above, and for the contact law Tsuji, Y., Tanaka, T. and Ishida, T. (1992).
Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal pipe.
Powder Technology 71(3), 239–250. No code of other DEM programs was used.
