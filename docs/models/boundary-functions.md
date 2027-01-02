<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Boundary values as functions of position and time

One number for a whole boundary is often not what happens: a developed flow is faster in the middle of
the pipe, a wind grows with the height, a pump pulsates, a heater is warmer at one end. A function takes
the number's place: a formula of the position and the time, written where the number is, with the
number itself in it.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| **Given as > Function (x, y, z, t)** | Method: Field Function | an expression profile, or a UDF (`DEFINE_PROFILE`) |
| `value` | (a parameter of your own) | (a named expression of your own) |
| `radius`, `edge`, `width` | (wall distance and centroid field functions) | (your own geometry) |

## Setting it up

**In Studio.** Right-click the number (an inlet's velocity, an outlet's pressure, a wall's
temperature) and pick **Given as > Function (x, y, z, t)**. A row opens under the number: type the
function, or take one from **Examples**. The row says at once what is wrong with it (a name nobody
knows, units that make no speed) or how it changes (*over the surface*, *in time*). The number stays,
and the function has it as `value`; **×** takes the function off.

**With commands** (the API and the MCP server take the same):

```json
{"command": "boundary.function", "region": "Pipe", "name": "Inlet", "field": "speed",
 "expression": "2 * value * (1 - (2 * radius / width)^2)"}
```

`expression: null` takes it off.

| Field | Boundary | Changes over |
|---|---|---|
| `speed` | velocity inlet | the surface and time |
| `mass_flow_rate`, `volume_flow_rate` | flow-rate inlets | time |
| `total_pressure` | total-pressure inlet | the surface and time |
| `pressure` | pressure outlet | the surface and time |
| `thermal.value` | the temperature or the heat flux of a wall, the temperature of an inlet | the surface and time |
| `scalars.<name>.value` | a passive scalar's value or flux | the surface and time |

## What can be in it

The language is that of the [expressions](../user-guide.md): numbers with units (`2 m/s`, `20 K`),
`+ - * / ^`, brackets, `sqrt exp ln log10 abs sin cos tan asin acos atan atan2 min max pow floor ceil
round`, `pi`, `e`, and the case's parameters as `${Name}`. A function has comparisons and choices
too, `t < 1 s ? value : 0 * value`, with `&&`, `||` and `!`, and these variables:

| Variable | What it is |
|---|---|
| `x`, `y`, `z` | the coordinates, m |
| `t` | the time, s (0 in a steady run) |
| `radius` | the distance from the middle of the surface, m |
| `edge` | the distance from the edge of the surface along its walls, m (from any edge when it meets no wall) |
| `width` | the surface's hydraulic diameter, m: four times its area over the length of that edge; a round opening's diameter, twice the height of a flat channel |
| `value` | the number the function takes the place of |

The units are checked through the arithmetic when you write the function: a speed must come out as a
speed. `z^0.16` has no unit to speak of, so write what the length is measured against:
`(z / 10 m)^0.16`.

| What | Function |
|---|---|
| Developed laminar flow in a round pipe | `2 * value * (1 - (2 * radius / width)^2)` |
| Developed laminar flow between two plates | `1.5 * value * (1 - (1 - 4 * edge / width)^2)` |
| Developed turbulent flow in a pipe (1/7 power) | `1.224 * value * (2 * edge / width)^(1 / 7)` |
| Wind that grows with the height | `value * (max(z, 0 m) / 10 m)^0.16` |
| Pulsating | `value * (1 + 0.5 * sin(2 * pi * 1 Hz * t))` |
| Ramp up over the first second | `value * min(t / 1 s, 1)` |
| On, then off | `t < 1 s ? value : 0 * value` |
| A warmer spot | `value + 20 K * exp(-(radius / 5 cm)^2)` |

In the first three `value` is the mean speed: the parabola's peak is twice its mean in a round pipe
and one and a half times between plates, and the 1/7-power profile's peak is 1.224 times its mean.
`radius` and `width` follow the opening wherever it lies and however it is turned, so the same
function fits every pipe.

## What the number is still for

The number stays what the case goes by: the mesh's first layer, the turbulence of the inlet, the
Reynolds number, the time step and the advice are all worked out from it, and an expression of the
parameters or a parameter study changes it as before. Let it be the mean (or the largest) of what the
function gives. The run's notes say what the function came to:

> the function of speed at Inlet: 0.01463 m/s to 0.1496 m/s over the surface at the start, mean
> 0.1001 m/s

A mean far from the number is a sign of a slip in the function.

## What a run does with it

* The function is worked out at the middle of every face of the boundary. One without `t` is worked
  out once; one with `t` at the end of every time step (the solver is implicit). A steady run uses
  t = 0, and the case check says so.
* **Speed.** Along the inlet's direction, or normal to each face when the velocity is given normal to
  the boundary. A negative speed is flow out through the inlet.
* **Flow rates.** Divided by the area of the inlet, as the number is: one speed all over it.
* **Total pressure.** The pressure of each face is p₀(x, t) − ½ ρ u² at the speed the flow comes in with,
  and p₀(x, t) where it goes out.
* **Heat flux and scalar fluxes.** What goes in at each face, W/m²; the wall's temperature follows
  from the conduction, or the law of the wall, in the cell at it.
* A function that has no value at some face (a root of a negative number, a division by zero) or no
  possible one (a temperature below 0 K) stops the run, before it starts or at the time step where it
  happens, with the place and the time.
* The GPU solver takes functions that do not change with time; one with `t` runs on the CPU, and the
  notes say so.

A function replaces a table in time, a wind profile or a profile over the surface of the same number,
and they replace it.

## How accurate it is

The values at the faces are those of the function to rounding, so the accuracy is that of the solver
around them. The validation case `fv-boundary-functions` and the other tests in
`fv/tests/boundary_functions.rs` measure it on flows with exact solutions:

* **Pulsating flow between two plates** at a Womersley number of 5, driven by a total pressure that
  swings (40 cells across, 100 time steps to the period): the speed within 0.7 % of its swing everywhere,
  in amplitude and phase together, 2.4 % with half the cells and time steps.
* **A wall whose temperature or heat flux swings** over a medium at rest (60 cells, 100 time steps to the
  period): the temperature within 0.3 % of the surface's swing at every depth.
* **Developed laminar flow** given at the inlet of a channel stays as it is, and its pressure falls by
  12 μU/H² for each metre from the first cells on, within 1 %.
* **A frictionless column of fluid that speeds up**, by its inlet's speed, its flow rate or the total
  pressure in front of it: the pressure along it follows ρ L du/dt within 0.5 % (its speed, driven by
  the pressure, within 3 %).

## What it does not do

* The free-surface solver, the Eulerian multiphase solver, the density-based solver and the lattice
  Boltzmann solver take one value for a boundary: the case check says so and offers the number.
* The direction of an inlet, the turbulence it brings, the walls' speeds and the zones' values take no
  function yet. A velocity whose direction changes over the inlet comes from a
  [profile](../user-guide.md) (a table of points).
* A temperature behind a thin wall, the heat of a wall with a liquid film and the pressure of an outlet
  with a target mass flow follow none.
* An inlet with a given speed takes its pressure from the cell behind it. In a flow that speeds up, the
  first cells feel less than the whole fall of the pressure and lag; the flow behind them does not.
* A function sees the position and the time, not the flow: a heat flux that depends on the wall's own
  temperature is a *Convection* condition.

## Sources

* J. R. Womersley, "Method for the calculation of velocity, rate of flow and viscous drag in arteries
  when the pressure gradient is known", *Journal of Physiology* 127, 553–563, 1955.
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, chapter 3 (the developed profiles and
  the flow under an oscillating pressure), and *Fluid Mechanics*, 7th ed., McGraw-Hill, 2011, sec. 6.4
  (the power law of a turbulent pipe).
* H. S. Carslaw & J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford University Press, 1959,
  sec. 2.6 and 2.9 (a surface whose temperature or heat flux swings).
