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
| Fires (`fire.set`) | yes | Their heat, less what goes away as radiation, and their smoke: see [below](#fires) |
| Radiation | no | `bp.radiation.ignored_by_lbm` says so before the run |
| Heat inside solids, reactions, droplets | no | Use the finite volumes |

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

The lattice's own fluid has one density, that of the surroundings. What is lighter or heavier gets the lift or the weight that its
own density gives, g(ρ/ρ₀ − 1).

* **With the Boussinesq model** that is all there is to it. The gas is as slow to set in motion as the surroundings.
* **With an ideal gas** the density follows the temperature and the gases, however far it is from that of the surroundings.
  A warm cubic metre has less in it, so the lattice carries H = T₀(1 − T₀/T) for the temperature and Z = X T₀/T for a gas with the
  share X of the volume. The heat and the gas that are let out are then right, and so is their lift.
* **An ideal gas is also as quick as it is light.** The difference in pressure that sets cold air in motion gives a gas of half
  its density twice the speed, and the gas hands on no more momentum to the air that mixes into it than it has itself. That is why the
  smoke over a fire swells and shrinks, and draws in air. A jet leaves its mouth with its real speed.
* **Gas of less than a quarter of the density of the surroundings** is as quick as one of a quarter: flames of more than 900 °C, and helium
  and hydrogen before air has mixed into them. It has all of its lift, and starts a little too slowly where it comes out
  (`bp.species.lattice_inertia`). A jet of it leaves its mouth with less speed than the real one and more of the gas and the heat, so
  that its push, its gas and its lift are right, and spreads as the real one a few widths from the mouth (Thring & Newby 1953).

## Fires

A [fire](fire.md) burns on the lattice as it does in the finite volumes: in a box, a cylinder or a ball, or over a surface of the
part, at the rate that its curve has over time, and with the soot, the CO and the CO₂ of its fuel. A waste container that burns
in the wind from the corner of a house:

```json
{"command": "fire.set", "physics": "Fluid", "fire": {"name": "Container",
  "shape": {"type": "box", "min": [6, -1, 0], "max": [8, 1, 1.5]},
  "hrr": {"type": "t_squared", "growth": "fast", "peak": 3e6}}}
{"command": "report.add", "report": {"name": "Sight at the door", "type": "probe", "at": [2, 4, 1.7], "field": "Visibility"}}
```

The pictures and the reports have the same fields as those of the finite volumes: *Temperature*, *Visibility*, *Smoke density*,
*CO concentration*, *O2 volume percent*. A run on the lattice is always in time. It shows where the smoke goes from the moment
the fire starts, and how the gusts throw it about.

* **Heat is volume.** A gas that is heated at the pressure of its surroundings grows by Q/(ρ₀c_pT₀) cubic metres in a second,
  however hot it is already. The fire lets out that much in its cells, and it carries T₀ of heat and weighs nothing. The gas so
  gets its heat to the last joule, and has the temperature, the density and the room that belong to it.
* **Radiation goes away.** The share of the heat that a fire gives off as radiation, 35 % unless you say otherwise, leaves the
  run and warms nothing. The radiation from a large fire can heat walls and people far from it: use the finite volumes with
  radiation for that (`bp.fire.radiation`).
* **Cells.** As for the finite volumes, 4 to 16 of them across D*, the fire's characteristic diameter: 6 to 24 cm for 1 MW. The
  run says how many it has when there are fewer than four. Four are few: over the burner below, the plume then swings from side
  to side, and its middle is 36 % too cold 1 m up and less than half as warm as measured 2.2 m up. Take eight or more for numbers.
* **Fires puff, but less than real ones.** Hot gas is as quick as it is light ([above](#light-and-heavy-gases)), so the plume
  over a fire in still air swells and shrinks by itself and draws in air by that. A real one does so from the flames on, about
  1.5/√D times a second over a burner D metres wide. On the lattice the heat comes evenly out of a box and not from thin flames.
  The plume leaves the box with a smooth edge and starts to swell higher up: over a burner of 0.3 m about a metre up, about
  once a second, where three times were seen.
* **The smoke right over a fire in still air is too hot,** since it draws in too little air. Over that burner, with 57.5 kW and
  eight and ten cells to D*, the middle of the plume is between 7 % too cold and 49 % too warm, and rises between 18 % too
  slowly and 28 % too fast, 1 to 2.6
  m up ([`lbm-fire-mccaffrey-plume`](../../validation/lbm-fire-mccaffrey-plume/README.md)). The smoke is thicker there by as
  much.
* **Still air is not quite still.** With no wind at all the plume in the middle of a run would stay alike on all sides until the
  rounding of the numbers has grown, which takes seconds. A real one swings and breaks up at once. So the air stirs a little at the
  start, at 0.4 % of the speed of the plume (2 cm/s over a small burner), in the same way in every run.
* **The flames stand still.** The heat of a burner comes out in a volume that stands upright over it, in the wind too, where a
  real flame leans over ([limitations](fire.md#limitations)).
* **The fire's clock starts with the run**, when the wind has not yet found its way round the part. Let the fire start later with
  a table or the start of its t-squared curve.

The [dose](fire.md#fields) of a person who breathes the smoke is not on the lattice yet.

## Still air and open sides

The sides of a yard with a fire in it, or of the space round a warm machine, are outlets with still air beyond them. What the plume draws in
comes in through them. A new case is a wind tunnel. `case.still_air`, or **Let the air stand still** on the region's menu in Studio,
takes the wind out of it:

```json
{"command": "case.still_air", "ground": true}
```

* The sides that the wind came in through or slid along become open. One that the part stands on or reaches stays what it is, and so do
  walls with friction and symmetry planes. `ground` lets the domain end at the part's lowest point, with a floor there.
* An automatic domain gets lengths for a plume in place of a wake: 1.5 frontal sizes of the part to each side or 2.5 times the size
  D* of the fire, whichever is more, and above it twice that or 2.5 times the height of the flames.
* The air starts at rest.
* The run lasts a time, since there is no wind to count passes of: until a fire burns at its highest and what rises has gone the
  height of the domain twenty times. Give `seconds` for another.
* The speed of the case is for reference only, and becomes a quarter of the speed of what rises. The time steps are then as long as the
  plume lets them be.
* Over a fire the case gets two reports and a plot of them, unless it has reports of the flow already: how warm it is and how fast the
  air rises over the middle of the largest fire, half as high over the tip of the flames as they are high (under a roof, halfway up to
  it), each a mean over the last half of the time that the fire burns at its highest. What the run says when it is done starts with
  the reports of the flow, and not with the force on the part.

Where no wind blows, the lattice lets the air through the open sides like this:

* **The pressure at a side is that of the surroundings**, and as much air goes through as that takes.
* **What comes in has been at rest.** It comes straight in, and its pressure falls by ρu²/2 as it gets its speed (McGrattan et al., NIST SP
  1018). What goes out leaves with the speed it has.
* **No layer damps sound there**, as one does [in a wind](lattice-refinement.md#the-sides-of-the-tunnel). The slow air that a plume draws
  in would have to be pulled through it.

So nothing but the plume pushes the air of the room, and nothing holds it. A draught that is left when the plume has swung to one side dies
out by itself, and slowly: one of 10 cm/s through a room of 2 m has half its speed after 40 seconds.

The finite volumes have no such rule at an outlet. What comes in through one there gets its speed for nothing, and a draught of its own grows
and blows the plume away. So `case.still_air` gives the sides a total pressure of 0 Pa there, which takes what comes in from rest, and lets
the top be an outlet that nothing comes back in through ([an example with
numbers](conjugate-heat-transfer.md#where-nothing-blows)). A gas heavier than the air spreads along the ground and draws the air over it
down after it: where that is all that moves the air, the top has a total pressure of 0 Pa as well. When you change the solver, let the air
stand still once more.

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
* **The eddies of a plume.** Smagorinsky's model lets the eddies that are smaller than the cells slow the air down wherever it slides
  past itself. At the edge of hot gas that rises the air does that all the time, and there are no eddies in it at first. The model
  makes the edge tough all the same, and the plume goes up as a smooth column that draws in too little air. So where a plume rises, over a
  fire or in still air, the run counts only what the strain has over its own mean in time (the shear-improved model of Lévêque et al.
  2007). The mean follows all that swings slower than a quarter of U/L, with the speed U of the plume and the size L of the part
  (Cahuzac et al. 2010). A step takes 8 % longer for it. All other runs have Smagorinsky's model. The report says which under
  **Turbulence**, and `src/solver/eddies.rs` has the equations.
* **Walls.** Nothing goes through one without a condition, however it lies among the cells. (Where a wall is not midway between
  two cells, the lattice finds what comes back from it between what went there and what goes past. That makes or takes a little
  fluid. In a run that carries something the cell gives or gets it back in the same step.) A wall held at a value gives what goes
  across the half cell beside it. Where the walls take the friction of the [law of the wall](lattice-wall-law.md), they give heat
  and gas by the law that goes with it (Kader 1981).
* **Open sides in still air.** What would go out of a cell along a link comes back along it, turned round and with the other sign, and twice
  the even part of the equilibrium at the side with it (*anti-bounce-back*, Ginzburg, Verhaeghe & d'Humières 2008). The side then has the pressure
  it is given, midway between two cells. In air at rest no unrest can grow, however open sides, walls and mirrors meet: neither the sides nor the
  collision ever make Σ f²/w larger. Where a stream goes out, less can come in along a link than goes out along it, and what is off the
  equilibrium comes back in the same proportion. If all of it came back, small waves along the side would grow by up to 4 % a step, and the
  smoke would leave in jets. A side in a wind has the velocity of the last cell outside it, and the pressure beside it is
  wrong by ρ Δx²/Δt times what the stream along it takes in on its way. A wind does not mind. But smoke that rises along such a side in still
  air is drawn to it as to a wall: on cells of 7.5 cm with as much force as lifts the smoke of a burner of 57.5 kW, and the plume was blown over.
* **The quickness of an ideal gas.** Gas of 1/r of the density of the surroundings gets r times the speed from the same push. The
  lattice's own pressure gives it that once, so it gets r − 1 times the slope of the pressure besides, and r times its lift. The
  slope is taken with the lattice's own weights, and the push goes into the flow of momentum with the speed that the gas has
  half-way through it (Kupershtokh, Medvedev & Karpov 2009): without both, light gas is not stable. The cells on the two sides of the
  edge of a finer box take the slope from the same pressure, which is the one that both end the step with. What a cell takes over from
  its neighbours changes its speed by what that weighs, so the momentum stays. Sound goes √r times as fast in the light gas as in the
  surroundings: at a quarter of the density 1.2 cells in a step, close to the most that a step can follow. That is why no gas on the
  lattice is quicker than that.
* **A filter for the shortest sound.** A speed that has the other sign in every next cell, and after every step, is one that the
  lattice does not slow: it makes no stress, and walls send it back as it came. Where light gas streams together over a fire it grows
  by 2 % a step. So a run with an ideal gas takes a part of it away in each step: 5 % of that sound, 0.1 % of a wave eight cells long
  and nothing to speak of from what is longer (a selective filter, Ricot et al. 2009).

The text at the top of `src/solver/carried.rs` has the equations.

## How fast it runs

A step takes about four times as long with one gas, five with two and six with four, on the processor: every link of every
cell carries each of them. Clean air is quicker, and gas in every cell slower. With an ideal gas, which is as quick as it is light,
a step takes about as long as with two gases more. The time that the preflight gives counts that in.

Nothing on the lattice may go faster than about a tenth of a cell in a step. A jet that is much faster than the wind, or the
air that rises over a hot surface, therefore shortens the time step. FluidCraft takes the speed that the middle of a plume has as
far up as its source is wide (Chen & Rodi 1980). The report says so beside **Time step**, and the time the preflight gives counts
that in too.

## What it leaves out

* **Radiation** between walls, in a gas and from a fire.
* **Heat inside solids.** A part's wall has the condition it is given.
* **The room that air takes up when a wall warms it.** Only the heat of a fire makes volume. A wall that gives 1 MW to an ideal gas would
  add 2.8 m³ to it in a second.
* **Reactions and droplets.** The finite volumes have them.
* **Some of the quickness of gas that is very light**, as above.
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
| How fast a ball of an ideal gas starts to rise that has a quarter or half of the density of the surroundings, or to sink with twice that | +3 %, −1 % and +1 % |
| How fast a wave swings between a gas and one over it with half or a quarter of its density | +0.8 % and +2.4 % |
| Light gas at rest over heavy gas in a closed room, for 2000 steps | it moves with less than a thousandth of the speed of a fall |
| Unrest in gas of a quarter of the density with next to no friction, also with a finer box in it, for 1000 steps | it dies out |
| The shortest sound in light gas, between walls, mirrors and with no end | less than 1 % of it is left after 100 steps |

`tests/open_sides.rs`, for the open sides in still air:

| What | Off |
|---|---|
| A draught along a tube that is open at both ends dies out as u₀/(1 + u₀t/2L) | 0.5 % |
| A stream that goes out and in along two open sides, in waves of 32 cells, lives as long as friction lets it | 1 % |
| Unrest of every kind in a room where open sides, walls and mirrors meet in every way | weaker after every step |
| The same in gas of a quarter of the density with next to no friction, for 2000 steps | it dies out |
| The same in a stream that goes out with a tenth of a cell a step and next to no friction | less than a hundredth of it is left after 400 steps |
| A stream five cells wide goes out as it came: the pressure in the last cells, as a share of ½ρu², and what they push it aside | 3 % |

On the graphics card the same flow comes out as on the processor, as near as rounding lets them.
Three cases of the [catalogue](../../validation/README.md) hold it against others: [`lbm-heated-cavity`](../../validation/lbm-heated-cavity/README.md),
the air between a warm and a cold wall, in a square room and in a cube,
[`lbm-prairie-grass`](../../validation/lbm-prairie-grass/README.md), a leak in the wind over flat land with its gusts, and
[`lbm-fire-mccaffrey-plume`](../../validation/lbm-fire-mccaffrey-plume/README.md), the plume over a gas burner in still air.
`api/tests/lattice_gas.rs` lets smoke out of a stack through the commands, and follows it in reports.

The tests of a fire (`src/carried/fires.rs`) hold what it gives to a cubic metre of air against the gas law and against the finite
volumes' own model of the smoke: the temperature, the volume, the soot, the CO, the CO₂ and the oxygen are the same to nine
digits, whatever the course of the fire. `api/tests/lattice_fire.rs` burns a bin through the commands, in the wind and in still air,
where the air has to come in from all four sides.

## References

* Cahuzac, A., Boudet, J., Borgnat, P. & Lévêque, E. (2010), Smoothing algorithms for mean-flow extraction in large-eddy simulation
  of complex turbulent flows, Physics of Fluids 22, 125104.
* Chen, C. J. & Rodi, W. (1980), *Vertical Turbulent Buoyant Jets: A Review of Experimental Data*, Pergamon Press.
* Civil Aviation Authority (2026), *CAP 437: Standards for offshore helicopter landing areas*, edition 9, amendment 01/2026.
* de Vahl Davis, G. (1983), Natural convection of air in a square cavity: a bench mark numerical solution, International
  Journal for Numerical Methods in Fluids 3, 249–264.
* Ginzburg, I., Verhaeghe, F. & d'Humières, D. (2008), Two-relaxation-time lattice Boltzmann scheme: about parametrization, velocity,
  pressure and mixed boundary conditions, [Communications in Computational Physics 3(2),
  427–478](https://global-sci.com/article/81208/two-relaxation-time-lattice-boltzmann-scheme-about-parametrization-velocity-pressure-and-mixed-boundary-conditions).
* Kader, B. A. (1981), Temperature and concentration profiles in fully turbulent boundary layers, International Journal of Heat
  and Mass Transfer 24, 1541–1544.
* Kupershtokh, A. L., Medvedev, D. A. & Karpov, D. I. (2009), On equations of state in a lattice Boltzmann method, Computers &
  Mathematics with Applications 58(5), 965–974.
* Leonard, B. P. (1991), The ULTIMATE conservative difference scheme applied to unsteady one-dimensional advection, Computer
  Methods in Applied Mechanics and Engineering 88, 17–74.
* Lévêque, E., Toschi, F., Shao, L. & Bertoglio, J.-P. (2007), Shear-improved Smagorinsky model for large-eddy simulation of
  wall-bounded turbulent flows, Journal of Fluid Mechanics 570, 491–502.
* McGrattan, K. B., McDermott, R. J., Weinschenk, C. G. & Forney, G. P. (2013), *Fire Dynamics Simulator, Technical Reference Guide*,
  6th ed., [NIST SP 1018](https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.1018e6.pdf), section 4.6.1: the pressure at an
  open side where air comes in from rest.
* Ricot, D., Marié, S., Sagaut, P. & Bailly, C. (2009), Lattice Boltzmann method with selective viscosity filter, Journal of
  Computational Physics 228(12), 4478–4490, [doi 10.1016/j.jcp.2009.03.030](https://doi.org/10.1016/j.jcp.2009.03.030).
* Sweby, P. K. (1984), High resolution schemes using flux limiters for hyperbolic conservation laws, SIAM Journal on Numerical
  Analysis 21, 995–1011.
* Thring, M. W. & Newby, M. P. (1953), Combustion length of enclosed turbulent jet flames, Symposium (International) on
  Combustion 4, 789–796, [doi 10.1016/S0082-0784(53)80103-7](https://doi.org/10.1016/S0082-0784(53)80103-7).
* Tric, E., Labrosse, G. & Betrouni, M. (2000), A first incursion into the 3D structure of natural convection of air in a
  differentially heated cubic cavity, from accurate numerical solutions, International Journal of Heat and Mass Transfer 43,
  4043–4056.
