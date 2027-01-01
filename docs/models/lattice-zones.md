<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Trees, filters, fans and propellers in the lattice Boltzmann solver

The lattice Boltzmann wind tunnel takes the physics zones that hold the flow back or push it:
[trees and other vegetation](vegetation.md), [porous media](porous-and-nets.md),
[fans and propeller disks](propeller-disk.md). You set them up as for the finite volumes, in the same
panels and with the same commands. They act on the processor and on the graphics card, on one grid and
on refined ones.

This page says what is different from the finite volumes, how many cells the zones need and how they are
checked.

## Which zones

| Zone | In the lattice | What to know |
|---|---|---|
| Porous medium | yes | Darcy's and Forchheimer's resistances along the medium's own directions, from any of the ways to give them |
| Vegetation | yes | The drag of the leaves. The eddies behind a crown are in the flow itself, so the constants that turbulence models have for plants are not used. With [heat in the air](lattice-gas.md) the leaves cool it |
| Fan | yes | Its curve, one fixed pressure rise too |
| Propeller disk, thrust and torque given | yes | With both loads across the radius and with a hub |
| Propeller disk on its open-water curve | yes | The advance speed measured at the disk or on a plane upstream |
| Propeller disk on blade elements | no | |
| Actuator line, net, rotating zone | no | |

A zone the lattice does not take is left out of the flow. The case check says so before the run
(`solver.zone_lattice`, `bp.porous.solver` for a net), and its fix changes to the finite volumes.

## An example

A hedge in front of a house and a fan behind it, in the wind tunnel around the part:

```json
{"command": "zone.add", "region": "Tunnel", "zone": {"name": "Hedge",
 "shape": {"type": "box", "min": [-9, -8, 0], "max": [-8, 8, 2]},
 "model": {"type": "vegetation", "plant": "hedge"}}}
```

```json
{"command": "zone.add", "region": "Tunnel", "zone": {"name": "Fan",
 "shape": {"type": "cylinder", "centre": [12, 0, 1.5], "axis": [1, 0, 0], "radius": 0.6, "length": 0.4},
 "model": {"type": "fan", "curve": [{"flow": 0, "pressure_rise": 60}, {"flow": 20, "pressure_rise": 0}]}}}
```

In Studio: **+ Add to the set-up** > **Physics zones in Tunnel** > **New zone**.

## What a zone does to the flow

Each cell takes the force per unit volume and density

    f = g − (D + E |u|) u

* g is the push of a fan or a propeller disk;
* D = ν/K and E = ½ C₂ are Darcy's and Forchheimer's resistances of a porous medium, tensors when it
  holds the flow back more across than along;
* E = C_d a for plants.

A cell that a zone covers in part takes that part's share. A hedge or a filter thinner than a cell keeps
all of its resistance, and a zone at a slant needs no cells along its faces.

The force goes into the step as a source of Guo, Zheng & Shi (2002), taken after the collision, and in the
cumulant collision as a shift of the velocity that the moments are taken about. The resistances depend on
the velocity they change, so the step solves for it, as Guo & Zhao (2002) do for porous media. That keeps the
scheme second order and stable however strong the resistance is: it can stop the flow and never turn it
round.

### Fans and propellers follow the flow

The push of a fan, and that of a propeller on its open-water curve, depend on the flow through them. The run
looks at that flow each time it has moved half of the smallest disk's radius on, always at the same steps, and what
it finds holds from the next look on. The figures at the end of a run are means of the same looks. So a run gives
the same numbers every time, however busy the computer is and however many steps it takes in one go.

* **Fan.** Where its curve falls, Δp = a − b Q, the part with b goes into the step as a resistance. It answers
  the flow at once, so a steep curve does not make the flow swing.
* **Propeller, speed measured at the disk.** Its thrust is where the open-water curve meets momentum theory
  for the flow through the disk, as in the finite volumes.
* **Propeller, speed measured upstream.** The mean speed over a disk that many diameters ahead.

The thrust of a propeller and the push of a fan with a rising curve move towards their new values over the
time the flow takes for one diameter.

## How fast it runs

The lattice's fluid is slightly compressible, and nothing in it may move faster than about a tenth of a cell in
a step. A slipstream, a fan's jet, or a filter across the whole tunnel can therefore shorten the time step, down
to a tenth of the usual one. The report says so beside **Time step**, and the time the preflight gives counts
it in.

A zone costs next to nothing in itself: only the cells it covers do more work. A tree or a fan beside a part
changed the time of a step by less than the 5 % it varies anyway. With a tree over every cell of the tunnel a
step took 75 % longer on the processor with the two-relaxation-time collision and 14 % longer with the
cumulant one. On the graphics card (one in software) that too stayed within the 5 %.

## How many cells

**Trees and filters.** The pressure drop of a filter does not depend on the cells across it, also when it is
thinner than one. What passes round a crown does: give it four cells or more across, as in the
[finite volumes](vegetation.md#the-mesh) (`bp.vegetation.cells_across`).

**Fans and propellers.** Ten cells or more along the radius (`bp.disk.cells`). With fewer, the disk's edge is
smeared and the flow through it a little slow. The mean speed at a uniformly loaded disk with a thrust
coefficient of 1, against momentum theory:

| Cells along the radius | Off momentum theory |
|---|---|
| 4 | −2.9 % |
| 8 | −2.0 % |

The thrust itself is exact on any grid. How thick the disk is hardly matters: one cell or three give the same.
Use [grid refinement](../user-guide.md#what-the-lattice-boltzmann-solver-does) to put small cells where the zone
is: refinement boxes may end inside a zone.

**Room.** A crown or a disk needs as much room to the tunnel's sides and inlet as in the
[finite volumes](vegetation.md#room-around-them).

## What a run says

At the end of a run the output has a line for each zone, with means over the last quarter of the run, as the
mean drag:

* a porous medium: its pressure drop (the power it takes from the flow over the flow through it), the force on
  it and the flow through it;
* plants: the force of the wind on them and the mean speed among the leaves;
* a fan: the volume flow, the pressure rise, the thrust and the air power;
* a propeller: the thrust, the torque, the speed at the disk and the advance speed and, with a rotation
  rate, J, KT, KQ, the efficiency and the power.

It also says when a fan or a propeller worked beyond its curve, when a disk has few cells, and when an inlet or
outlet is close to a propeller.

A saved run goes on with the push its fans and propellers had.

## What it leaves out

* The heat that a fan's motor and blades give the air.
* Turbulence that a porous medium or the leaves make on scales below the cells. What the cells resolve is in
  the flow.
* Blades: a propeller disk pushes evenly round its axis. For blades that pass one by one use an
  [actuator line](actuator-line.md) in the finite volumes.
* A medium that would let less than about a hundredth of the free stream through is taken a little more open
  than it is, and the run says by how much.
* A cell that has a wall across it takes the force as if it were all fluid.

## How it is checked

Validation cases [`lbm-zones-media`](../../validation/lbm-zones-media/README.md) and
[`lbm-zones-disks`](../../validation/lbm-zones-disks/README.md).

**Against exact flows** (`tests/lattice_zones.rs`), with the laminar, the large-eddy and the cumulant
collision:

| Flow | Largest error |
|---|---|
| A filter of ten cells and one thinner than a cell, straight and off the cells: the pressure drop | 0.001 % |
| A channel filled with a porous medium (Brinkman 1949): the profile with 8, 16 and 32 cells across | 0.33 %, 0.09 %, 0.02 % |
| The wind that dies away below the treetops, U exp(−βy) with an eddy viscosity (Inoue 1963) | 0.12 % |
| A filter that lies on two grids of different spacing: the pressure drop | 0.06 % with the laminar collision, 0.4 % with the cumulant |

**In the wind tunnel** (`tests/tunnel_zones.rs`), as a case gives them:

| Zone | Against | Off |
|---|---|---|
| Filter across a duct, pressure drop | the medium's own law | 0.05 %; 0.3 % with the cumulant collision, whose fluid is a little compressible |
| Hedge, force | the drag of its leaves at the speed among them | below 2 % |
| Propeller with a given thrust, speed at the disk | momentum theory | −1.8 % with 4 cells along the radius |
| Propeller on its curve, thrust | the curve and momentum theory | +2.9 % with the speed at the disk, −1.7 % upstream |
| Fan on a falling, a rising and a very steep curve | the curve | below 0.5 % |

**In both solvers** (`api/tests/zones_in_both_solvers.rs`). The same round crown and the same fan in a channel, on
the same cells. The finite volumes and the lattice share only the laws of the zones, and they come together as the
cells get smaller:

| Apart | Crown six cells across, fan eight | Cells half as large |
|---|---|---|
| Force on the crown | 0.7 % | 0.2 % |
| The wind behind the crown, of the stream | up to 5.7 % | up to 2.3 % |
| The air through the fan | 2.7 % | 0.1 % |
| The fan's pressure rise | 5.5 % | 0.2 % |

**On the graphics card.** A tree, a slanted filter and a propeller disk through one another, on one, two and
three grids, with every collision: the flow is the processor's within 0.0001 % of the stream in single
precision, and closer in double. It was a software graphics card; a real one has not been tried yet.

## References

* Brinkman, H. C. (1949), A calculation of the viscous force exerted by a flowing fluid on a dense swarm of
  particles, Applied Scientific Research A 1, 27–34.
* Guo, Z. & Zhao, T. S. (2002), Lattice Boltzmann model for incompressible flows through porous media,
  Physical Review E 66, 036304.
* Guo, Z., Zheng, C. & Shi, B. (2002), Discrete lattice effects on the forcing term in the lattice Boltzmann
  method, Physical Review E 65, 046308.
* Inoue, E. (1963), On the turbulent structure of airflow within crop canopies, Journal of the Meteorological
  Society of Japan 41, 317–326.
