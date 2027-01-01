<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Conjugate heat transfer: solids that conduct heat

Heat often goes through a solid on its way to or from a flow: a heat sink between a chip and
the air, a pipe wall between hot water and the room, a heated block in a wind tunnel. With
conjugate heat transfer FluidCraft solves heat conduction inside such solids together with the
flow's energy equation, and passes the heat across the surfaces they share: between a solid and
the fluid, and between two solids that touch, such as a chip and the heat sink on it, with the
resistance of the joint between them.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Solid (the inside of a part) | Solid region with a solid continuum (Solid Energy) | Solid cell zone |
| Fluid–solid interface (made for you) | Contact interface | Coupled wall (wall / wall-shadow pair) |
| Contact between two solids (found for you) | Contact interface with a contact resistance | Coupled wall between two solid zones with a wall thickness |
| Thin wall | Shell / thin solid | Shell conduction, wall thickness |
| Heat source | Energy source | Source terms: energy |
| Convection (outer condition) | Convection | Convection (heat transfer coefficient, free stream temperature) |

It runs with the pressure-based finite-volume solver, steady or transient, with the energy
equation switched on (*Physics > Heat and scalars*).

[Tutorial 4](../tutorials/04-heat-sink.md) does it step by step with a chip and its heat sink, from the first run
to how much air it takes.

## Two kinds of solid

* **The inside of a part.** The part must be closed. FluidCraft meshes its inside for
  conduction and couples every surface of the part that has no condition of its own to what
  touches it: the fluid around it and other solid parts ([below](#solids-that-touch)). The other
  surfaces get a condition: a temperature, a heat flux into the solid, convection to
  surroundings (h, T∞) or adiabatic.
* **A thin wall** on wall surfaces of the fluid, given by its thickness: a sheet-metal duct, a
  window, a tank wall. Heat goes *through* the wall, from the fluid to its outside condition,
  and the wall stores heat in time; it is not meshed and heat does not spread *along* it.

Each solid has a material, a heat source (none, W/m³ or a total in W), a starting temperature
(the physics' unless given) and, for a part, a conduction cell size (automatic unless given).
A [parameter study](../user-guide.md#a-parameter-study) can vary its heat and its conductivity, and
they can follow parameters of the case.

The automatic size is twice the fluid's cells on most of the part and at most a quarter of its thinnest
side. Where the part itself is thinner than that, its cells are made less across it, so that a fin
of a heat sink or a bent sheet keeps two layers of them, or one where two would be too many (a solid
has room for about 400 000 cells). With a size of your own that is too large for its thin places
those are left out, and lead no heat: the run's notes then say how much of the surface has no cells
behind it, and where.

## Solids that touch

Make two parts that lie against each other solids, and heat crosses from the one to the other
where they touch. FluidCraft finds where that is when the run starts, face by face, so one
surface may touch several things: the top of a circuit board passes heat to the chip on it and
to the air around the chip. Nothing has to be split or matched by hand, and the two meshes need
not fit each other.

What lies between the two parts decides how easily the heat crosses. Say it in the panel of
either solid under **Contact with other solids**:

| Contact | What it is | Thermal resistance R″ (m²·K/W) |
|---|---|---|
| **One piece** (without a choice of yours) | Soldered, welded, cast in one: no step in temperature | 0 |
| **Contact resistance** | A dry or bolted joint, whose value you know | your value; most measured joints have 5·10⁻⁶ to 5·10⁻⁴ |
| **Layer between them** | Thermal paste, a pad, glue or an air gap, given by its thickness t and conductivity k | t / k |
| **No heat crosses** | They touch, and are insulated from each other | infinite |

Two surfaces pressed together touch only at their highest points, with air in between, so a dry
joint holds back the heat more than people expect: at 1 W/cm² a resistance of 10⁻⁴ m²·K/W is a
step of 1 K, and at the 50 W/cm² of a processor 50 K. The resistance depends on the metals, how
rough they are, how hard they are pressed together and what fills the gaps; take it from a data
sheet or a table (Çengel, §3-2; Incropera & DeWitt, §3.1.4). A 0.1 mm layer of paste of
3 W/(m·K) has 3.3·10⁻⁵ m²·K/W.

Two surfaces count as touching when they face each other no more than a quarter of a cell apart,
so parts drawn with a small gap, and two round parts whose polygons do not match, are found
too. When the gap is large enough to matter the run's notes say how wide it is; give the
contact a layer of air of that thickness (k = 0.026 W/(m·K)) if the gap is real.

**Where nothing touches it.** What touches neither the fluid nor another solid is the solid's
*outside*: the back of a board against the wall of a cabinet, the outer side of a pipe with the
flow inside it. No heat crosses there unless you say otherwise: a temperature, a heat flux or
convection to the surroundings, in the solid's panel under **Where nothing touches it**. A
surface with a condition of its own keeps that, and passes no heat to what touches it.

## Materials

Pick a built-in material or give your own density ρ (kg/m³), specific heat c_p (J/(kg·K))
and conductivity k (W/(m·K)); your values are kept (locked) until you pick a built-in material
again.
Laminates, layered composites and circuit boards conduct differently along their axes: give
three conductivities along x, y and z (*orthotropic*).

| Material | ρ (kg/m³) | c_p (J/(kg·K)) | k (W/(m·K)) | Source |
|---|---|---|---|---|
| Aluminium (pure) | 2702 | 903 | 237 | Incropera & DeWitt, Table A.1, 300 K |
| Copper (pure) | 8933 | 385 | 401 | Incropera & DeWitt, Table A.1, 300 K |
| Steel (plain carbon) | 7832 | 434 | 63.9 | Incropera & DeWitt, Table A.1, 300 K |
| Stainless steel (AISI 304) | 7900 | 477 | 14.9 | Incropera & DeWitt, Table A.1, 300 K |
| Concrete (stone mix) | 2300 | 880 | 1.4 | Incropera & DeWitt, Table A.3, 300 K |
| Glass (plate, soda lime) | 2500 | 750 | 1.4 | Incropera & DeWitt, Table A.3, 300 K |
| PVC (rigid) | 1400 | 1000 | 0.16 | typical values within the NETZSCH polymer database ranges for PVC-U |

Properties are constant: they do not follow the temperature.

## Setting it up

**In Studio.** Right-click a part and pick *Conduct heat inside it*, or right-click *Solids*
and pick *New solid* (the inside of a part, or a thin wall). The solid's panel sets the part
or the wall's thickness, the condition on the outside, the material and its values, the heat
source, the starting temperature, the conduction cell size, for each surface of the part
whether it passes heat to what touches it or has a condition of its own, and the contact with
each of the other solid parts. Every change is a command, so it can be undone and an agent can
make it too.

**With commands** (the API and the MCP server take the same):

```json
{"command": "solid.add", "solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper"}}
{"command": "solid.material", "name": "Chip", "material": "Board", "properties": {"density": 1850, "specific_heat": 1100, "conductivity": 0.8, "orthotropic": [18, 18, 0.8]}}
{"command": "solid.heat_source", "name": "Chip", "heat_source": {"type": "total", "value": 5.0}}
{"command": "solid.boundary", "name": "Chip", "surfaces": ["Chip/bottom"], "condition": {"type": "convection", "coefficient": 10, "ambient": 293.15}}
{"command": "solid.boundary", "name": "Chip", "surfaces": ["Chip/bottom"], "condition": null}
{"command": "solid.contact", "solids": ["Chip", "Heat sink"], "contact": {"type": "layer", "thickness": 1e-4, "conductivity": 3.0}}
{"command": "solid.contact", "solids": ["Heat sink", "Case"], "contact": {"type": "resistance", "value": 1e-4}}
{"command": "solid.outside", "name": "Case", "condition": {"type": "convection", "coefficient": 8, "ambient": 293.15}}
{"command": "solid.add", "solid": {"name": "Duct wall", "shape": {"type": "thin_wall", "surfaces": ["Duct/walls"], "thickness": 0.002, "outside": {"type": "adiabatic"}}, "material": "Steel"}}
{"command": "setup.rename", "kind": "solid", "name": "Chip", "new_name": "CPU"}
```

`solid.set` replaces a whole solid; `setup.delete` with `"kind": "solid"` removes one, and its
contacts with it. A built-in material needs no properties; `"condition": null` couples surfaces
to what touches them again. A contact is `perfect`, `resistance` (`value`), `layer`
(`thickness`, `conductivity`) or `insulated`, and `"contact": null` takes it away, which leaves
the two as one piece. Temperatures are in kelvin.

**In the case file** the solids are in `[setup]`:

```toml
[[setup.solids]]
name = "Chip"
material = "Copper"                              # built in: the library's values
shape = { type = "part", part = "Chip" }
heat_source = { type = "total", value = 5.0 }    # W; or type = "per_volume", W/m³
initial_temperature = 300.0                      # K; left out: the physics' start

[[setup.solids.boundaries]]                      # a surface with a condition of its own
surfaces = ["Chip/pins"]
type = "convection"
coefficient = 10.0                               # W/(m²·K)
ambient = 293.15                                 # K

[[setup.solids]]
name = "Case"
material = "Aluminium"
shape = { type = "part", part = "Case" }
outside = { type = "convection", coefficient = 8.0, ambient = 293.15 }   # where nothing touches it

[[setup.solid_contacts]]                         # without one, touching solids are one piece
solids = ["Chip", "Case"]
type = "layer"                                   # or perfect, resistance (value), insulated
thickness = 1e-4                                 # m
conductivity = 3.0                               # W/(m·K)
```

The case check flags what keeps a solid from running: a part that does not exist, a surface
the part does not have, a surface claimed by two solids, a solid on a moving body, a thin wall
on no surface or with no thickness, properties of zero or less, a steady solid that touches
the fluid nowhere and has no surface that lets heat out, a contact with a solid that does not
exist (`solid.contact_unknown`), given twice (`solid.contact_twice`) or with a resistance,
thickness or conductivity that cannot be (`solid.contact_value`), and solids with the energy equation off
(`solid.needs_energy`), with a free surface (`solid.free_surface`), with the density-based
solver (`solid.density_based`, fix: the pressure-based solver) or with the Eulerian multiphase
model (`solid.eulerian`, fix: switch the model off). Each is an error, so the check reports it
before the run starts and not as a run that stops.

## Where nothing blows

A part in still air is cooled by the air that its own warmth sets in motion. The start *Cooling a hot
part* sets that up when its speed is 0. In a case of your own:

1. Switch **Heat** and **Buoyancy (warm fluid rises)** on in the physics' panel. Buoyancy brings gravity
   with it, along −Z, where the physics has none.
2. Right-click the region and pick **Let the air stand still**, and then **On the ground** or **With air
   on all sides** (`case.still_air`, with `ground` true or false). Air comes in from rest through the
   sides, which have a total pressure of 0 Pa, and through the floor when the part hangs in the air. What
   rises leaves through the top, an outlet that lets nothing back in. Walls and symmetry planes stay. An
   automatic domain gets as much room to each side, and twice that over the part.

The air gets laminar or turbulent by its Rayleigh number: below 10⁹ over the height of what is warm the
run is laminar, above it k-ω SST (`physics.turbulence.rising`). The mesh is finer above the part, where
the plume is, and not behind it.

**Outlets on all sides would not do.** Air that comes back in through an outlet does so at the outlet's
own pressure: it gets its speed for nothing, a stream through the box grows by itself and blows the heat
away. `bp.heat.open_sides` tells it, with a button that opens the box as above. An aluminium plate of 150 ×
150 × 10 mm, on edge in air at 20 °C, with 10 W (steady, laminar, Draft):

| Free room round and under the plate, and over it, in heights of the plate | Outlets on all sides | In from rest, out at the top |
|---|---|---|
| 1, 2 | | 56.7 °C |
| 2, 4 | 24 °C, and falling | 56.7 °C |
| 3, 6 (the start's own) | 51.0 °C | 57.3 °C |
| 6, 12 | 49.8 °C | |

Churchill and Chu's correlation for a vertical plate gives 56 to 57 °C. At Standard it is 56.6 °C. Other parts in
such a box, each at Draft in fluid at 20 °C, against the same authors' correlations:

| Part | How much warmer it gets | By hand |
|---|---|---|
| The plate in water, 100 W (it swings by 0.3 K) | 6.3 K | 6.1 K, vertical plate, laminar |
| A pipe that lies, 48 mm across and 1 m long, 50 W (it swings by 1.5 K) | 49.5 K | 48.5 K, horizontal cylinder |
| A heater 1.8 m high, 1 m wide and 0.1 m deep, 1 kW, turbulent | 43.2 K | 47.2 K, vertical plate at any Rayleigh number |

A part in still air gives off much of its heat by radiation, which a run does not take from a solid yet
(see [Limitations](#limitations)): painted black, the same plate would be at about 37 °C. The advice
`bp.cht.radiation_left_out` says so for your part.

## What is solved

In each solid, transient heat conduction with a uniform heat source q''' (W/m³):

```text
ρ c_p ∂T/∂t = ∇·(K ∇T) + q''',     K = diag(k_x, k_y, k_z)
```

discretised with FluidCraft's finite-volume operators on the solid's own mesh (the same
Laplacian with its non-orthogonal correction and least-squares gradients as the fluid, the
fluid's time scheme: implicit Euler or BDF2) and solved with conjugate gradients. A steady
run solves the solid's steady state and needs no time steps for it.

**Meshing a part's inside.** A regular grid of near-cubic cells covers the part's box; the
cells inside the part are kept and their stepped surface is snapped onto the part's surface,
the way the automated fluid mesh snaps its wall from outside. Boundary faces keep the names
of the part's surfaces. Cells are about twice the fluid's faces on the part (conduction needs
no boundary layer), with at least four across the part's thinnest side and at most 400 000;
give a cell size to choose your own. With the automated fluid mesh the inside is meshed from
the part itself; with a mesh made elsewhere, from that mesh's faces on the part, which must
close up.

**The interface.** The fluid's wall faces and the solid's boundary faces on a shared surface
need not match. Each face is cut into small triangles that give their area to the nearest
face of the other side; done from both sides and averaged, this samples the area-weighted
("supermesh") overlap of the two sides (Farrell & Maddison 2011), which is then balanced so
that every face is covered by just its own area (iterative proportional fitting, Deming &
Stephan 1940): a uniform heat flux stays uniform across the interface. Each overlapping pair
carries

```text
Q = U A (T_solid − T_fluid),     1/U = 1/h_fluid + 1/h_solid
```

from the solid's wall cell to the fluid's, through the two half cells in series: h_solid =
k_n / d on the solid side, h_fluid = ρ c_p Γ_w / d on the fluid side. Γ_w is the fluid's wall
diffusivity: the molecular one where the mesh resolves the viscous sublayer, the one of the
thermal law of the wall (Kader 1981) on coarser meshes, so **the fluid keeps its wall law** at
the interface. This series conductance (Patankar 1980) makes a linear profile through two
materials exact.

**Solids that touch.** Every open face of a solid is cut into the same small triangles, and each
goes to the nearest surface in front of it: the fluid's wall on that surface, or a surface of
another solid that faces it no more than a quarter of a cell away. What finds neither is bare
and gets the solid's outside condition. A pair of faces of two solids carries

```text
Q = U A (T_a − T_b),     1/U = 1/h_a + R″ + 1/h_b
```

the two half cells in series with the resistance R″ of the joint, so the step in temperature
across it is q″ R″ and a linear profile on both sides is exact (Incropera & DeWitt, §3.1.4).
Handing temperatures from one solid to the other and back would converge slowly, as each sees
the other through a half cell and not through the whole of it. So the heat balances of all
solids that touch are put into one symmetric matrix, with the pairs as further faces between
the cells of the one and of the other, and solved together. A steady run whose solids make heat
that cannot get out, through the fluid, a surface or the outside of any of them, is refused
before it starts.

**The coupling.** A steady run solves the fluid's temperature and the solids' as one system in
every outer iteration: the heat balances of the fluid's cells and of the solids', with the pairs
of faces as the links between them. Where the temperature moves the flow (buoyancy, the density of a
gas that expands) the solids go a twentieth of the way to their temperature in an iteration, so that the
flow has time to follow.

In a run in time they take turns. In every outer iteration the fluid is solved first, with the interface
temperatures on its walls; then each solid, with the fluid as its convective surroundings
(the conductance U and the fluid's wall cell temperature, implicit in the solid's own
temperature); then each fluid face's wall temperature is set from the heat its pairs carry.
Both sides see the other through a Robin (mixed) condition with the physical conductance, the
stable choice of the partitioned schemes analysed by Giles (1997) and Verstraete & Scholl
(2016); a pure heat-flux or temperature hand-over can diverge when the two sides' conductances
differ. In both ways every pair's heat leaves one side and enters the other as the same number, so the
heat balance closes to round-off once the iteration has converged.

Turns find the same answer in a steady run, but slowly. With the fluid's wall cells held, a solid only rises
to what drives its heat through the first half cells, so a turn goes the share h/U of the way, with h the heat
transfer coefficient of the whole boundary layer. A chip under a heat sink came e times closer to its
temperature in some 40 iterations. The processor in a box of electronics, whose wall layers are squeezed
thin in the corners, took 540, so a Draft of 500 iterations ended about two thirds of the way.

**Thin walls.** Each wall face has a temperature in the middle of the wall's thickness t,
linked to the fluid through 1/(1/h_fluid + t/(2k)) and to its outside condition through the
other half of the wall, with the heat it stores (ρ c_p t per m²) and makes (q''' t per m²).

## Results

* **Scenes:** each solid is a zone of its own, named after the solid, with its temperature
  ("Temperature", K) and, on its surfaces, "Wall heat flux" (W/m², out of the solid, into the
  fluid on interfaces) and "Wall temperature" (K).
* **Reports:** a *Surface average* on a solid's surface of "Heat flow" gives the heat out of
  the solid there (W; into the fluid on an interface, negative when the fluid heats it),
  "Wall heat flux" (W/m²) or "Wall temperature" (K). For how hot the solid gets, right-click it
  and pick *Report its highest temperature*. For its mean or lowest temperature, take a *Volume*
  report of "Temperature" and pick the solid under *Regions and parts*; *Mass* takes the density
  of the solid's own material.
* **The answer above the simulation tree** leads with the temperature of a solid that makes heat,
  when a report gives it. The temperature has settled when it moves by less than 1 % of how far
  it has gone from the one the flow starts at: 0.3 K for a chip that gets 30 K warmer.
* **Run log:** each solid's residual ("solid Chip") converges with the flow's. The run's notes
  say which solids touch and over which area, and the run ends with a line per solid (the heat
  it gives the fluid and each of the solids it touches, what it makes, its mean and its hottest
  temperature) and a line per contact (the temperature on either side and the step between
  them).
* **Restarts** carry the solids' temperatures (and their previous time levels) too.

## Best-practice advice

The advisor checks these things about solids:

* `bp.cht.perfect_contact`: two solids that lie against each other with no contact given pass
  heat as if they were one piece. Fine for a solder joint; a dry or bolted joint, or one with
  paste, is warmer on the side the heat comes from (Çengel, §3-2; Incropera & DeWitt, §3.1.4).
* `bp.cht.biot`: a solid with a Biot number Bi = h L / k below 0.1 stays within a few per
  cent of one temperature (h from the flow over the body, or from the air that its warmth sets in
  motion, whichever is more; L its volume over its surface):
  its conduction mesh is worth keeping only for the pattern inside it (Incropera & DeWitt,
  §5.1–5.2).
* `bp.cht.interface_wall_law`: wall functions at a fluid–solid interface give the heat from
  a wall law, which the solid's temperature then follows; resolve the wall with y+ ≈ 1 for heat
  transfer numbers (Kader 1981; ERCOFTAC Best Practice Guidelines, Casey & Wintergerste 2000).
* `bp.cht.time_scales`: a solid heats through in about L²/α and follows its surroundings in
  ρ c_p L / h, often minutes to hours; a transient run much shorter ends with the solid still
  near its starting temperature, so for the settled state run steady (Incropera & DeWitt §5.5;
  Verstraete & Scholl 2016).
* `bp.cht.temperature_report`: a solid makes heat, and no report says how hot it gets. The fix
  adds one.
* `bp.cht.radiation_left_out`: a solid that makes heat in a gas also radiates, and a run does not
  take that heat from it (see [Limitations](#limitations)). The advice says how hot the part would
  be with a black surface: the temperature T where h (T − T₀) + φ σ (T⁴ − T₀⁴) is the heat it gives
  off per area, with h from the run, or before it from the flow, T₀ the gas's temperature and φ the
  share of the surface that sees past the part, at most the box round it (Incropera & DeWitt,
  §1.2.3 and Table A.11).
* `bp.cht.material_values`: densities, specific heats or conductivities outside the range of
  real solids, most likely in another unit (Incropera & DeWitt, Appendix A).

## Limitations

* The pressure-based finite-volume solver only: not with a free surface, the density-based
  solver, the lattice Boltzmann method or overset meshes.
* Solids stay where they are: not on bodies that move.
* Constant properties and a uniform heat source.
* A contact resistance is one number for the whole of the surface two solids share, and does not
  follow the temperature or the pressure on the joint. Between a solid and the fluid there is
  none; a layer of paint or scale there is not modelled.
* A thin wall passes heat to the fluid and its outside, not to other solids.
* With thermal radiation on (*Physics > Heat and scalars > Radiation*), the surfaces a solid
  shares with the fluid radiate at the interface temperature, but the radiative heat they
  absorb or give off is not passed on into the solid yet: only the heat conducted from the
  fluid crosses the interface. Heat does not radiate inside a solid. So a part that makes heat
  comes out too hot, by more the hotter it is and the slower the gas: an aluminium block of 20 ×
  20 × 4 mm with 20 W in air at 3 m/s is at 405 °C in its run, and would be at about 290 °C if it
  were painted black. `bp.cht.radiation_left_out` says so.
* A thin wall conducts through its thickness, not along it.
* In a transient run the solids take the fluid's time step; they can take far longer than the
  flow to settle (see `bp.cht.time_scales`).

## Validation

* `fv-cht-composite-wall`: a fluid layer, a solid and convection in series, exact (also the
  unit tests: exact interface temperature on faces that do not match, heat made in a solid
  crossing into the fluid to round-off, a thin wall's resistance in series).
* `fv-cht-contact`: two parts with a layer of paste between them and a lagged pipe with a
  contact resistance, against the exact resistances in series (also the unit tests: parts of
  different sizes and meshes, a chip on a larger board, two bodies that share their heat in
  time, to round-off).
* `fv-cht-lumped-cooling`: a small block cools as exp(−t/τ), exact.
* `fv-cht-luikov-plate`: Luikov's conjugate laminar plate; reference values still to be
  digitised.
* `fv-cht-heated-cylinder`: a heat-generating cylinder in cross flow, exact energy balance and
  centre temperature, Churchill & Bernstein (1977) for the surface; not run yet.

## References

* Çengel, Y.A. (2003), *Heat Transfer: A Practical Approach*, 2nd ed., McGraw-Hill, §3-2 (contact
  resistance).
* Deming, W.E., Stephan, F.F. (1940), "On a least squares adjustment of a sampled frequency
  table when the expected marginal totals are known", *Annals of Mathematical Statistics* 11,
  427–444.
* Farrell, P.E., Maddison, J.R. (2011), "Conservative interpolation between volume meshes by
  local Galerkin projection", *Computer Methods in Applied Mechanics and Engineering* 200,
  89–100 (supermesh overlaps).
* Giles, M.B. (1997), "Stability analysis of numerical interface conditions in fluid–structure
  thermal analysis", *International Journal for Numerical Methods in Fluids* 25, 421–436.
* Incropera, F.P., DeWitt, D.P., Bergman, T.L., Lavine, A.S. (2007), *Fundamentals of Heat
  and Mass Transfer*, 6th ed., Wiley.
* Kader, B.A. (1981), "Temperature and concentration profiles in fully turbulent boundary
  layers", *International Journal of Heat and Mass Transfer* 24, 1541–1544.
* Luikov, A.V. (1974), "Conjugate convective heat transfer problems", *International Journal
  of Heat and Mass Transfer* 17, 257–265.
* Patankar, S.V. (1980), *Numerical Heat Transfer and Fluid Flow*, Hemisphere, §4.2–4.3.
* Verstraete, T., Scholl, S. (2016), "Stability analysis of partitioned methods for predicting
  conjugate heat transfer", *International Journal of Heat and Mass Transfer* 101, 852–869.
* Churchill, S.W., Bernstein, M. (1977), "A correlating equation for forced convection from
  gases and liquids to a circular cylinder in crossflow", *Journal of Heat Transfer* 99,
  300–306.
* Casey, M., Wintergerste, T. (eds.) (2000), *ERCOFTAC Best Practice Guidelines: Industrial
  Computational Fluid Dynamics of Single-Phase Flows*, ERCOFTAC.
