<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Conjugate heat transfer: solids that conduct heat

Heat often goes through a solid on its way to or from a flow: a heat sink between a chip and
the air, a pipe wall between hot water and the room, a heated block in a wind tunnel. With
conjugate heat transfer FluidCraft solves heat conduction inside such solids together with the
flow's energy equation, and passes the heat across the surfaces they share.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Solid (the inside of a part) | Solid region with a solid continuum (Solid Energy) | Solid cell zone |
| Fluid–solid interface (made for you) | Contact interface | Coupled wall (wall / wall-shadow pair) |
| Thin wall | Shell / thin solid | Shell conduction, wall thickness |
| Heat source | Energy source | Source terms: energy |
| Convection (outer condition) | Convection | Convection (heat transfer coefficient, free stream temperature) |

It runs with the pressure-based finite-volume solver, steady or transient, with the energy
equation switched on (*Physics > Heat and scalars*).

## Two kinds of solid

* **The inside of a part.** The part must be closed. FluidCraft meshes its inside for
  conduction and couples every surface of the part that has no condition of its own to the
  fluid around it. The other surfaces get a condition: a temperature, a heat flux into the
  solid, convection to surroundings (h, T∞) or adiabatic.
* **A thin wall** on wall surfaces of the fluid, given by its thickness: a sheet-metal duct, a
  window, a tank wall. Heat goes *through* the wall, from the fluid to its outside condition,
  and the wall stores heat in time; it is not meshed and heat does not spread *along* it.

Each solid has a material, a heat source (none, W/m³ or a total in W), a starting temperature
(the physics' unless given) and, for a part, a conduction cell size (automatic unless given).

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
or the wall's thickness and outside, the material and its values, the heat source, the
starting temperature, the conduction cell size and, for each surface of the part, whether it
passes heat to the fluid or has a condition of its own. Every change is a command, so it can
be undone and an agent can make it too.

**With commands** (the API and the MCP server take the same):

```json
{"command": "solid.add", "solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper"}}
{"command": "solid.material", "name": "Chip", "material": "Board", "properties": {"density": 1850, "specific_heat": 1100, "conductivity": 0.8, "orthotropic": [18, 18, 0.8]}}
{"command": "solid.heat_source", "name": "Chip", "heat_source": {"type": "total", "value": 5.0}}
{"command": "solid.boundary", "name": "Chip", "surfaces": ["Chip/bottom"], "condition": {"type": "convection", "coefficient": 10, "ambient": 293.15}}
{"command": "solid.boundary", "name": "Chip", "surfaces": ["Chip/bottom"], "condition": null}
{"command": "solid.add", "solid": {"name": "Duct wall", "shape": {"type": "thin_wall", "surfaces": ["Duct/walls"], "thickness": 0.002, "outside": {"type": "adiabatic"}}, "material": "Steel"}}
{"command": "setup.rename", "kind": "solid", "name": "Chip", "new_name": "CPU"}
```

`solid.set` replaces a whole solid; `setup.delete` with `"kind": "solid"` removes one. A
built-in material needs no properties; `"condition": null` couples surfaces to the fluid again.
Temperatures are in kelvin.

**In the case file** the solids are in `[setup]`:

```toml
[[setup.solids]]
name = "Chip"
material = "Copper"                              # built in: the library's values
shape = { type = "part", part = "Chip" }
heat_source = { type = "total", value = 5.0 }    # W; or type = "per_volume", W/m³
initial_temperature = 300.0                      # K; left out: the physics' start

[[setup.solids.boundaries]]                      # a surface that does not touch the fluid
surfaces = ["Chip/bottom"]
type = "convection"
coefficient = 10.0                               # W/(m²·K)
ambient = 293.15                                 # K
```

The case check flags what keeps a solid from running: a part that does not exist, a surface
the part does not have, a surface claimed by two solids, a solid on a moving body, a thin wall
on no surface or with no thickness, properties of zero or less, a steady solid that touches
the fluid nowhere and has no surface that lets heat out, and solids with the energy equation off
(`solid.needs_energy`), with a free surface (`solid.free_surface`), with the density-based
solver (`solid.density_based`, fix: the pressure-based solver) or with the Eulerian multiphase
model (`solid.eulerian`, fix: switch the model off). Each is an error, so the check reports it
before the run starts and not as a run that stops.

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

**The coupling.** In every outer iteration the fluid is solved first, with the interface
temperatures on its walls; then each solid, with the fluid as its convective surroundings
(the conductance U and the fluid's wall cell temperature, implicit in the solid's own
temperature); then each fluid face's wall temperature is set from the heat its pairs carry.
Both sides see the other through a Robin (mixed) condition with the physical conductance, the
stable choice of the partitioned schemes analysed by Giles (1997) and Verstraete & Scholl
(2016); a pure heat-flux or temperature hand-over can diverge when the two sides' conductances
differ. Every pair's heat leaves one side and enters the other as the same number, so the
heat balance closes to round-off once the iteration has converged.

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
* **Run log:** each solid's residual ("solid Chip") converges with the flow's, and the run
  ends with a line per solid: the heat it gives the fluid, what it makes and its mean
  temperature.
* **Restarts** carry the solids' temperatures (and their previous time levels) too.

## Best-practice advice

The advisor checks five things about solids:

* `bp.cht.biot`: a solid with a Biot number Bi = h L / k below 0.1 stays within a few per
  cent of one temperature (h from the flow over the body, L its volume over its surface):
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
* `bp.cht.material_values`: densities, specific heats or conductivities outside the range of
  real solids, most likely in another unit (Incropera & DeWitt, Appendix A).

## Limitations

* The pressure-based finite-volume solver only: not with a free surface, the density-based
  solver, the lattice Boltzmann method or overset meshes.
* Solids stay where they are: not on bodies that move.
* Two solids that touch exchange no heat; only fluid–solid surfaces are coupled.
* Constant properties, a uniform heat source, no contact resistance at the interface.
* With thermal radiation on (*Physics > Heat and scalars > Radiation*), the surfaces a solid
  shares with the fluid radiate at the interface temperature, but the radiative heat they
  absorb or give off is not passed on into the solid yet: only the heat conducted from the
  fluid crosses the interface. Heat does not radiate inside a solid.
* A thin wall conducts through its thickness, not along it.
* In a transient run the solids take the fluid's time step; they can take far longer than the
  flow to settle (see `bp.cht.time_scales`).

## Validation

* `fv-cht-composite-wall`: a fluid layer, a solid and convection in series, exact (also the
  unit tests: exact interface temperature on faces that do not match, heat made in a solid
  crossing into the fluid to round-off, a thin wall's resistance in series).
* `fv-cht-lumped-cooling`: a small block cools as exp(−t/τ), exact.
* `fv-cht-luikov-plate`: Luikov's conjugate laminar plate; reference values still to be
  digitised.
* `fv-cht-heated-cylinder`: a heat-generating cylinder in cross flow, exact energy balance and
  centre temperature, Churchill & Bernstein (1977) for the surface; not run yet.

## References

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
