<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Smoke, gas and heat in the lattice Boltzmann solver

The lattice Boltzmann wind tunnel follows smoke, gases and heat through the air in time: the exhaust of a ship over its
helideck, a leak between buildings, warm air under a ceiling, a stack in a wind with [gusts](gusts.md). You set them up as for
the finite volumes, in the same panels and with the same commands, and they act on the processor and on the graphics card, on
one grid and with [finer cells](lattice-refinement.md) round the part.

This page says what the lattice takes, how it carries it, how many cells that needs and how it is checked. The models
themselves are in [Gas mixtures and variable density](species-and-variable-density.md) and
[Heat transfer](conjugate-heat-transfer.md).

## What it takes

| In the case | In the lattice | What to know |
|---|---|---|
| Passive scalars (`scalar.add`) | yes | With their own diffusivity, a value or a flux at walls and inlets, and an expansion that lifts them |
| Heat (`energy.set`) | yes | Walls with a temperature, a heat flux, the air behind them (convection, thin walls) or none |
| Gas mixtures (`species.add`) | yes | Any number of gases in the one that carries them |
| Release zones (`release.set`) | yes | A box, ball or cylinder that lets out a gas from a time and for a time |
| Inlets and outlets on the part | yes | A stack, an exhaust pipe, a vent or an extract grille: see below |
| Density | constant, Boussinesq, ideal gas, polynomial | As lift: see [below](#light-and-heavy-gases) |
| Leaves that cool the air | yes | **Cooling by the leaves** of a [vegetation zone](vegetation.md), in a run with heat switched on |
| Radiation | no | `bp.radiation.ignored_by_lbm` says so before the run |
| Heat inside solids, reactions, fires, droplets | no | Use the finite volumes |

## An example

A stack 1 m wide and 3 m high lets out smoke in a wind of 4 m/s:

```json
{"command": "parts.add", "name": "Stack", "source": {"type": "cylinder", "radius": 0.5, "length": 3.0, "axis": "z"}}
{"command": "scalar.add", "physics": "Fluid", "scalar": {"name": "Smoke", "unit": "g/m3", "diffusivity": 1e-5}}
{"command": "boundary.split", "region": "Tunnel", "name": "Part surface"}
{"command": "boundary.set", "region": "Tunnel", "name": "Part surface Top",
 "kind": {"type": "inlet", "speed": 4.0, "direction": [0, 0, 1]}}
{"command": "boundary.scalar", "region": "Tunnel", "name": "Part surface Top", "scalar": "Smoke", "value": 2.0}
{"command": "report.add", "report": {"name": "Smoke on the roof", "type": "probe", "at": [2, 0, 2.5], "field": "Smoke"}}
```

In Studio: **+ Add to the set-up** > **Passive scalars**, then the boundary's own panel. What the run carries is in the
pictures and the reports under the same names as in the finite volumes: *Smoke*, *Temperature*, *Methane mole fraction*,
*Lower flammability fraction*.

## How much of it for three seconds

A run in time knows not only the mean but also how bad it gets when the plume swings by. Limits are often given that way: a
helideck should not get air more than 2 °C warmer than the surroundings as a mean over three seconds (CAP 437, 3.10).
Give the report a running mean, and take the most of that from when the plume has come:

```json
{"command": "report.add", "report": {"name": "Over the deck", "type": "probe", "at": [60, 0, 12], "field": "Temperature",
 "average_over": {"last_time": 3}}}
{"command": "report.add", "report": {"name": "Warmest three seconds", "type": "statistic", "of": "Over the deck",
 "statistic": "maximum", "window": {"since_time": 60}}}
```

The most of a longer run is higher, so run for as long as the limit is about, or compare runs of the same length.

## Air that comes out of a surface

A surface of the part that is an **inlet** is a mouth. The lattice lets the air out of it straight from the surface, with the
speed or the mass flow it is given, and with its smoke, gas and temperature. A surface that is an **outlet with a mass flow** draws
that much in. All of what comes out goes on into the stream, and so does its push.

A jet needs about 12 cells across its mouth to have the right width from the start. With fewer the run says so.

## Light and heavy gases

The lattice's fluid has one density, that of the surroundings. What is lighter or heavier gets the lift or the weight that its
own density gives, g(ρ/ρ₀ − 1), and has the inertia of the surroundings.

* **With the Boussinesq model** that is all there is to it.
* **With an ideal gas** the density follows the temperature and the gases, however far it is from that of the surroundings.
  A warm cubic metre has less in it, so the lattice carries H = T₀(1 − T₀/T) for the temperature and Z = X T₀/T for a gas with the
  share X of the volume. The heat and the gas that are let out are then right, and so is their lift.
* **A jet of another density** leaves its mouth with the speed u√(ρ_e/ρ₀), and has the push of the real one. It spreads as that does a
  few widths from the mouth (Thring & Newby 1953).

A gas that is half or twice as heavy as air starts a little too slowly, or too fast, close to where it comes out
(`bp.species.lattice_inertia`). Where that matters, use the finite volumes.

## How small the cells must be

A cloud must be some cells across for the lattice to spread it as the air does.

* **Out of a mouth:** 12 cells across the mouth, as above.
* **From a leak near the ground:** four cells up to the mean height of the gas, at the place where you want to know how much there
  is. The eddies near the ground are about as large as they are high up. The lattice does not have those that are smaller than its
  cells, and larger ones lift the gas too far.

The mean height of gas that leaks out near flat ground, in a wind that is neither cooled nor warmed by it:

| Down the wind of the leak | Short grass (roughness length 6 mm) | Open, flat land (3 cm) | Farmland, scattered houses (10 cm) |
|---|---|---|---|
| 25 m | 1.5 m | 1.9 m | 2.4 m |
| 50 m | 2.4 m | 3.1 m | 4.0 m |
| 100 m | 4.2 m | 5.3 m | 6.7 m |
| 200 m | 7.4 m | 9.3 m | 11.5 m |
| 400 m | 13.2 m | 16.4 m | 19.7 m |

The table is worked out from how the wind grows with the height, u*/κ ln(z/z₀), and how much its eddies mix, κu*z/Sc_t with
Sc_t = 0.7. So 100 m from a leak on a field of grass asks for cells of 1 m, and 25 m from it for cells of 0.4 m.

Over a field of mown grass this has been measured ([`lbm-prairie-grass`](../../validation/lbm-prairie-grass/README.md)). On cells of
1 m the mean height of the gas 100 m from the leak comes out at 3.8 m, where 3.9 m was measured. Up to 10.5 m there is 9 to 39 % more
gas than measured, since the grass had taken up a tenth or so of it, and at the thin top of the plume there is a third too little.
On cells of 2 m there was a quarter too little gas at the ground 75 m from the leak, and up to twice too much between 5 and 11 m.

## How it works

The populations of the lattice say to the last digit how much fluid goes from each cell to the next in a step. What the fluid
carries goes with that: a finite volume whose faces are the links of the lattice.

    ρ'C' = ρC + Σ [ a C_a + 6 D w (C(x − c) − C) ] + S,    a = f(x − c, c) − f(x, −c)

* **What is the same everywhere stays so**, to the last bit, however the walls lie and whatever the flow does. What leaves one
  cell comes into another. Many lattice models give what is carried populations of its own instead. Those know nothing of what
  the flow does at a wall that lies askew to the cells, and a gas can pile up there.
* **Sharp fronts.** C_a is the mean of a curve of the third degree through four cells, held between its neighbours (Sweby 1984,
  Leonard 1991). No value gets larger or smaller than those that were there. At a wall or over the ground no cell lies behind that
  would tell how far a value may go, and it is held between the least and the most that there is anywhere. So what is let out on the
  ground is not lifted from it faster than the air does.
* **Eddies** spread it by ν_t/Sc_t, with the eddy viscosity of the flow's own turbulence model (Sc_t = 0.7, Pr_t = 0.85).
* **Walls.** Nothing goes through one without a condition, however it lies among the cells. (Where a wall is not midway between
  two cells, the lattice finds what comes back from it between what went there and what goes past. That makes or takes a little
  fluid. In a run that carries something the cell gives or gets it back in the same step.) A wall held at a value gives what goes
  across the half cell beside it. Where the walls take the friction of the [law of the wall](lattice-wall-law.md), they give heat
  and gas by the law that goes with it (Kader 1981).

The text at the top of `src/solver/carried.rs` has the equations.

## How fast it runs

A step takes about four times as long with one gas, five with two and six with four, on the processor: every link of every
cell carries each of them. The time that the preflight gives counts that in.

Nothing on the lattice may go faster than about a tenth of a cell in a step. A jet that is much faster than the wind, or the
air that rises over a hot surface, therefore shortens the time step. FluidCraft takes the speed that the middle of a plume has as
far up as its source is wide (Chen & Rodi 1980). The report says so beside **Time step**, and the time the preflight gives counts
that in too.

## What it leaves out

* **Radiation** between walls and in a gas.
* **Heat inside solids.** A part's wall has the condition it is given.
* **Reactions, fires and droplets.** The finite volumes have them.
* **The inertia of a light or heavy gas**, as above.
* A jet that is let out at a slant to its surface comes out straight.
* Beside an inlet the first cell is carried to the first order, which smears a front that runs along it.

## How it is checked

`tests/carried.rs`, on the processor in single and double precision, and with one and two boxes of finer cells:

| What | Off |
|---|---|
| Something that is the same everywhere, past slanted, moving and sliding walls, mouths and boxes that move | nothing, to the last bit |
| All of it in a closed room that is stirred, with a block, or with a slope and a ball in it | nothing but rounding |
| A cloud that goes with the stream, along the cells and across them | its width 3 % too large along the stream |
| A layer on the floor that the air takes along the floor and up a wall | 3 to 4 % of it is elsewhere than it should |
| Heat through a layer at rest between a cold and a warm wall, wherever the walls lie | nothing but rounding |
| The heat between a warm wall and a cold one in a square room, Rayleigh number 10⁴ and 10⁵ (de Vahl Davis 1983) | −0.1 % and +0.2 %; −0.8 % at 10⁴ with the cumulants |
| The same in a cube (Tric, Labrosse & Betrouni 2000) | −0.4 % and +0.3 %; −1.2 % and −1.5 % with the cumulants |
| What a source lets out in a stream, also half in a box of finer cells | 0.04 % |
| A block that draws the stream in on one side and lets it out on the other | it feels no force, and nothing is lost |
| A jet from a mouth in a wall: its flow and its push | +0.8 % and +2 % |

On the graphics card the same flow comes out as on the processor, as near as rounding lets them.
Two cases of the [catalogue](../../validation/README.md) hold it against others: [`lbm-heated-cavity`](../../validation/lbm-heated-cavity/README.md),
the air between a warm and a cold wall, in a square room and in a cube, and
[`lbm-prairie-grass`](../../validation/lbm-prairie-grass/README.md), a leak in the wind over flat land with its gusts.
`api/tests/lattice_gas.rs` lets smoke out of a stack through the commands, and follows it in reports.

## References

* Chen, C. J. & Rodi, W. (1980), *Vertical Turbulent Buoyant Jets: A Review of Experimental Data*, Pergamon Press.
* Civil Aviation Authority (2026), *CAP 437: Standards for offshore helicopter landing areas*, edition 9, amendment 01/2026.
* de Vahl Davis, G. (1983), Natural convection of air in a square cavity: a bench mark numerical solution, International
  Journal for Numerical Methods in Fluids 3, 249–264.
* Kader, B. A. (1981), Temperature and concentration profiles in fully turbulent boundary layers, International Journal of Heat
  and Mass Transfer 24, 1541–1544.
* Leonard, B. P. (1991), The ULTIMATE conservative difference scheme applied to unsteady one-dimensional advection, Computer
  Methods in Applied Mechanics and Engineering 88, 17–74.
* Sweby, P. K. (1984), High resolution schemes using flux limiters for hyperbolic conservation laws, SIAM Journal on Numerical
  Analysis 21, 995–1011.
* Thring, M. W. & Newby, M. P. (1953), Combustion length of enclosed turbulent jet flames, Symposium (International) on
  Combustion 4, 789–796, [doi 10.1016/S0082-0784(53)80103-7](https://doi.org/10.1016/S0082-0784(53)80103-7).
* Tric, E., Labrosse, G. & Betrouni, M. (2000), A first incursion into the 3D structure of natural convection of air in a
  differentially heated cubic cavity, from accurate numerical solutions, International Journal of Heat and Mass Transfer 43,
  4043–4056.
