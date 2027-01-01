<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Porous zones and nets

Two kinds of physics zone hold the flow back without resolving what does it: a **porous medium**
(a packed bed, a filter, a heat-exchanger core, a perforated plate; "porous region" in
STAR-CCM+, "porous zone" in Fluent) and a **net or screen** (aquaculture nets and other screens
far thinner than any cell; close to a "porous baffle" in STAR-CCM+). Both are momentum sources
in the pressure-based finite-volume solver, in single-phase and free-surface (VOF) runs, on the
cells whose centres lie inside the zone's shape. Runs without zones are not affected.

In Studio: the region's Zones > New zone > Porous medium, Net cage (fish farm) or Net panel,
then the zone's settings. For agents and case files: the commands `zone.add` and `zone.set`
with `{"region": ..., "zone": {...}}` (examples below).

## Porous medium

### The law
Per principal direction k of the medium the pressure falls by

    -dp/dx_k = mu/K_k u_k + 1/2 rho C2_k |u| u_k

| Setting | Symbol | Unit | Meaning |
|---|---|---|---|
| Viscous resistance | 1/K | 1/m² | Darcy's term (K the permeability); dominates in slow flow |
| Inertial resistance | C2 | 1/m | Forchheimer's term; dominates in fast flow |
| Principal directions | e1, e2 | | the third is e1 x e2; three values of each resistance, one per direction |
| Porosity | eps | | the share of the zone open to the fluid |

u is the **superficial velocity**: the flow rate over the whole cross-section, solid included.
This is the form of the Fluent theory guide, so Fluent's 1/alpha and C2 go in unchanged. The
porosity does not change a steady flow in this form; it enters Ergun's coefficients and the
speed between the grains (u / eps).

**From STAR-CCM+.** STAR-CCM+ writes the same law with dimensional coefficients: the porous
viscous resistance P_v = mu/K in kg/(m³ s) and the porous inertial resistance P_i = 1/2 rho C2
in kg/m⁴. So 1/K = P_v / mu and C2 = 2 P_i / rho. Typed unconverted they make the zone far too
permeable or far too resistive; the advisor flags values that look like it (`bp.porous.units`).

### Where the resistances come from
"Resistance from" in Studio, `fit` in the case:

- **Coefficients as typed** (no `fit`): `viscous` and `inertial`, three values each.
- **Measured pressure drops** (`{"from": "measured", "points": [[u, dp], ...], "thickness": L,
  "transverse": f}`): points of velocity (m/s) and pressure drop (Pa) across a sample L thick.
  FluidCraft fits dp/L = a u + b u² by least squares with a, b >= 0 (two points give the law
  through both, one point a single term) and takes 1/K = a/mu and C2 = 2 b/rho in the region's
  fluid, along e1; the other directions take f times as much (f = 1: isotropic).
- **Packed bed of spheres** (`{"from": "packed_bed", "diameter": d}`): Ergun's equation (1952)
  at the zone's porosity, 1/K = 150 (1 - eps)² / (eps³ d²), C2 = 3.5 (1 - eps) / (eps³ d), the
  same in all directions.

The zone panel shows the resistances used and where they came from.

### How it is solved
The force per unit mass is f = -R u with R = sum_k r_k e_k e_kᵀ and r_k = nu/K_k + 1/2 C2_k |u|.
The largest r_k goes on the matrix diagonal of every velocity component (the SIMPLEC coupling
needs the same diagonal for all three) and the rest explicitly, so the force is exact at
convergence and the iteration stays stable however resistive or anisotropic the medium is. A
medium whose transverse resistance is far above its axial one converges more slowly along its
axis. A free-surface run does it otherwise ([below](#in-a-free-surface-run)).

## Net or screen

### The model
A net is described by its **solidity** Sn, the share of its outline the twines cover: set it,
or let FluidCraft work it out from the twine diameter d and the mesh bar length l (knot to
knot, half the stretched mesh) of a square-mesh net, Sn = 2 d/l - (d/l)². Per unit of net area
the net takes the force

    F/A = 1/2 rho U² (C_D e_D + C_L e_L)

with the drag along the flow and the lift across it, in the plane of the flow and the net's
normal. With theta the angle between the flow and the normal (0: straight through):

    C_D(theta) = 0.04 + (C_D0 - 0.04) cos theta,   C_L(theta) = C_L45 sin 2 theta

| Screen model | C_D0 (normal incidence) | C_L45 |
|---|---|---|
| Løland (1991), the default | 0.33 Sn + 6.54 Sn² - 4.88 Sn³ | -0.05 Sn + 2.3 Sn² - 1.76 Sn³ |
| Reynolds-dependent, after Kristiansen & Faltinsen (2012) | C_d,cyl(Re*) Sn (2 - Sn) / (2 (1 - Sn)²) | Løland's, scaled by the ratio of the drags |

C_d,cyl is the drag of a circular cylinder (a twine) at the twine Reynolds number
Re* = U d / (nu (1 - Sn)), from a fit to measured cylinder drag over 20 to 2·10⁴ (outside, the
nearest end is used). Løland's coefficients were fitted to towing tests of net panels and have no
Reynolds-number dependence; below a twine Reynolds number of about 200 a twine's drag rises
steeply, which the second model has. Towing tests of netting with solidities from 0.15 to 0.32
(SINTEF Ocean and NTNU, 2021) agree with earlier data except for dense nets, whose drag earlier
models may over-estimate.

### Net in open water
The coefficients are measured against the speed far upstream, but a cell in the net sees the
flow already slowed by the net. With "Net in open water" on (the default), FluidCraft scales the
force by 1/(1 - a)², a from actuator-disc momentum theory (4 a (1 - a) = C_D, capped at C_D = 1),
so that the force at the local speed equals the coefficients' force at the free-stream speed.
Turn it off for a net that spans a flume or channel, where the flow cannot go around it.

### Net layer and shapes
The force is spread over a layer of cells, as a force per unit volume F/A / t over the layer's
thickness t:

- **Cage** (a cylinder zone): the net on the cylinder's side, normals radial, and across its
  bottom end ("Net across the bottom", on by default), normals along the axis. The layer is
  "Net layer thickness" thick, or by default three cells of the mesh where the net crosses it.
  The cells inside the net are the cage's inside.
- **Flat panel** (a thin box zone): the net across the box's thinnest side, the box's cells as
  the layer; the force is normalised by the panel's area within the mesh, so the total force is
  the screen formula's whatever the cells cut off. Panels are aligned with the axes: turn the
  inflow to put a panel at an angle.

A sphere cannot hold a net (an error says so).

## What a run reports
Each zone puts a line in the run's notes, in SI units:

- Porous medium: pressure drop (Pa, the power the zone takes over the flow through it), force
  x/y/z (N), flow rate (m³/s).
- Net: drag (along the inflow) and lift (across it), force x/y/z (N), speed through the net
  (% of the inflow speed), speed inside (cages, %), net solidity, cells across the net layer.

The field "Zone resistance" (1/s, the implicit part of the zones' force per unit velocity)
shows in scenes where the zones act.

## In a free-surface run
A porous zone or net acts in a free-surface (VOF) run too, through the surface of the sea or a
tank: a fish-farm cage with its top above the water, a breakwater of rock, a perforated plate
in a sloshing tank. The water and the air in a cell each take the zone's law with their own
density and viscosity, in the share of the cell they hold, and the forces add up:

    F = -(mu_m D + 1/2 rho_m C2 |u|) u,   mu_m = alpha mu_water + (1 - alpha) mu_air,
                                          rho_m = alpha rho_water + (1 - alpha) rho_air

which for a porous medium is exactly its law with the cell's own (mixture) viscosity and
density, as the porous-media law is stated for any fluid (Fluent theory guide, porous media
conditions; Nield & Bejan). The air above the water is held back as the zone holds back a wind,
about a thousandth of the water's force; a net's drag and lift coefficients take each fluid's
twine Reynolds number. The zone's report line gives the forces it puts on both fluids, with the
share of each when it holds both.

The resistance acts on the faces between the cells there, against the flux through each, as the
pressure that has to overcome it does. So a zone takes exactly its pressure drop, on cells of any
shape and with few of them along the flow, and the stream stays even at its ends. A tight zone
does not limit the time step: the new fluxes meet the resistance in the step itself, with the
law as a straight line from the velocities at the start of the step.

The advisor notes a zone that the still water level cuts (`bp.free_surface.zone_crossing`), so
that its force in the air is no surprise.

## Examples

```json
{"command": "zone.add", "params": {"region": "Tunnel", "zone": {
  "name": "Filter",
  "shape": {"type": "box", "min": [0.2, -0.5, -0.5], "max": [0.3, 0.5, 0.5]},
  "model": {"type": "porous", "viscous": [0, 0, 0], "inertial": [0, 0, 0], "porosity": 0.4,
            "fit": {"from": "measured", "points": [[1.0, 120.0], [2.0, 410.0]], "thickness": 0.1}}}}}
```

```json
{"command": "zone.add", "params": {"region": "Sea", "zone": {
  "name": "Cage",
  "shape": {"type": "cylinder", "centre": [0, 0, -7.5], "axis": [0, 0, 1], "radius": 25, "length": 15},
  "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025,
            "screen": "kristiansen_faltinsen", "open_water": true, "bottom": true}}}}
```

## Advice
The best-practice advisor checks porous zones and nets (rule ids in brackets):

- a zone in a run whose solver does not include it: a net in the lattice Boltzmann tunnel, either in
  the density-based solver (`bp.porous.solver`);
- in a free-surface run, a zone through the still water level: each fluid takes its own share
  (`bp.free_surface.zone_crossing`, a note);
- fewer than three cells across a porous zone along the flow, or across a net layer
  (`bp.porous.cells_across`);
- in a run with one fluid, a porous zone whose cells each take more than about two dynamic
  pressures: its pressure drop comes out low by about one cell's share, with velocity wiggles at
  its faces (`bp.porous.cell_loss`);
- a net outside the screen model's range: solidity outside about 0.1 to 0.35, Løland's model
  below a twine Reynolds number of 200 (with a fix to the Reynolds-dependent model), the
  Reynolds-dependent model outside its fit (`bp.porous.screen_range`);
- resistances that look like the wrong units (`bp.porous.units`);
- a very resistive zone in a steady run: check that its pressure drop has settled
  (`bp.porous.steady_convergence`).

## Limitations
- In a run with one fluid, where a porous zone's resistance jumps at its faces, the collocated
  pressure-velocity coupling cannot follow the kink in the pressure: through a packed bed with
  20 cells along it (16 dynamic pressures per cell) the pressure drop comes out 6 % low, with 80
  cells 1 % low. Refine the cells in the zone until each takes less than about two dynamic
  pressures. (A free-surface run has no such loss.)
- Porous media and nets act in single-phase and free-surface (VOF) runs of the pressure-based
  finite-volume solver. Porous media act in the
  [lattice Boltzmann solver](lattice-zones.md) too, nets do not yet, and the density-based solver
  has neither (the advisor warns).
- In a free-surface run the zone does not change how the free surface moves through it (no
  porosity in the volume fraction's transport): the water level inside a rock breakwater moves
  as in open water, held back only by the resistance.
- The open-water correction is momentum theory for a single screen; a cage's rear net sees the
  wake of its front net through the solved flow, not through the correction.
- Net panels are axis-aligned boxes; nets on spheres are not supported; no fish (a porous zone
  inside the cage can stand in for a stocked cage).

## Validation
Cases in `validation/`, all "not validated" yet: fv-porous-channel (exact Darcy and Forchheimer
pressure drops), fv-packed-bed-ergun (Ergun's equation, the gap above), fv-net-panel-angle
(Patursson et al. 2010), fv-net-cage-wake (Patursson 2008), fv-porous-plate (Steiros &
Hultmark 2018).

Free-surface smoke tests (`cargo test -p fluidcraft-fv --test vof_zones`, a few seconds): a
porous slab in a channel full of water takes the single-phase pressure drop, and one through the
free surface takes each fluid's share.

Free-surface runs against what can be worked out (`cargo test -p fluidcraft-fv --release --test
vof_filters`, half a minute):

- A stream of 1 m/s through a filter, weak (each cell takes 0.1 rho u² of the pressure) and tight
  (100 rho u²): the pressure drop is right to 1 part in 100 000 on boxes, prisms, tetrahedra and
  polyhedra. The velocities in the cells are exact too, except on tetrahedra, where the zone ends in
  a zigzag: there they are at most 0.02 m/s off.
- Water that starts through a filter under a given difference in level follows the exact steps to
  0.3 % of the final speed.
- Water that seeps through a dam, from 1 m on one side to 0.4 m on the other: the flow is 0.3 %
  under Dupuit's K (h1² - h2²)/(2 L), which is exact for a dam with upright sides (Charni 1951).

## Sources
- Darcy, H. (1856), Les fontaines publiques de la ville de Dijon, Victor Dalmont, Paris.
- Forchheimer, P. (1901), Wasserbewegung durch Boden, Z. Ver. Dtsch. Ing. 45, 1782-1788.
- Ergun, S. (1952), Fluid flow through packed columns, Chem. Eng. Prog. 48(2), 89-94.
- Charni, I. A. (1951), A rigorous derivation of Dupuit's formula for unconfined seepage with
  seepage surface, Dokl. Akad. Nauk SSSR 79, 937-940 (in Russian).
- Ansys Fluent Theory Guide, porous media conditions; Simcenter STAR-CCM+ documentation, porous
  media (the coefficient conventions).
- Nield, D. A. and Bejan, A. (2017), Convection in Porous Media, 5th ed., Springer, ch. 1 (the
  Darcy and Forchheimer terms with the fluid's own viscosity and density, used per fluid in
  free-surface runs).
- Løland, G. (1991), Current forces on and flow through fish farms, Dr.ing. thesis, Division of
  Marine Hydrodynamics, Norwegian Institute of Technology (NTH), Trondheim; the coefficients as
  quoted by Tylén, O. (2023), FSI modeling of fish nets for offshore aquaculture, Master's thesis
  in Applied Mechanics, Chalmers University of Technology, eq. 2.19.
- Kristiansen, T. and Faltinsen, O. M. (2012), Modelling of current loads on aquaculture net
  cages, J. Fluids Struct. 34, 218-235.
- Martin, T., Kamath, A., Wang, G. and Bihs, H. (2021), Modelling open ocean aquaculture
  structures using CFD and a simulation-based screen force model, MARINE 2021 (solidity, eq. 8).
- Burton, T., Jenkins, N., Sharpe, D. and Bossanyi, E. (2011), Wind Energy Handbook, 2nd ed.,
  Wiley, ch. 3 (actuator-disc momentum theory).
- Hydrodynamic loads on net panels with different solidities (SINTEF Ocean and NTNU, 2021),
  J. Offshore Mech. Arct. Eng. 143(5), doi:10.1115/1.4049723.
- Patursson, Ø., Swift, M. R., Tsukrov, I., Simonsen, K., Baldwin, K., Fredriksson, D. W. and
  Celikkol, B. (2010), Development of a porous media model with application to flow through and
  around a net panel, Ocean Eng. 37(2-3), 314-324; Patursson, Ø. (2008), Flow through and around
  fish farming nets, PhD dissertation, University of New Hampshire.
- Steiros, K. and Hultmark, M. (2018), Drag on flat plates of arbitrary porosity, J. Fluid Mech.
  853, R3.
- Mencinger, J. and Žun, I. (2007), On the finite volume discretization of discontinuous body
  force field on collocated grid: application to VOF method, J. Comput. Phys.,
  doi:10.1016/j.jcp.2006.06.021.
