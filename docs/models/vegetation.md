<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Trees and other vegetation in the wind

Trees, hedges, forests and reeds let the wind through and hold it back at the same time. A physics
zone of the model **Vegetation** gives the volume that their crowns fill, and the leaves act on the
flow there: they slow it down, turn part of its work into turbulence and can cool it. Nothing is
meshed, so a street with thirty trees costs no more cells than the wind behind them needs.

It is what you need for the wind around houses and squares, for shelter belts and hedges, for fumes
that trees hold back in a street, and for reeds and kelp in water.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| **Vegetation** zone | momentum, turbulence and energy sources with a leaf area density of your own | the same, as cell zone sources or UDFs |

## Setting it up

**In Studio.** Under the tree: **+ Add to the set-up** > **Physics zones in** (the region) > **New zone** >
**Tree**, **Hedge** or **Forest or shelter belt**; once there is a zone, right-click the Physics zones folder >
**New zone** for more. A new one stands on the ground in front of the parts in a size of its own (a crown
6 m wide and 7 m high on a trunk of 3 m; a hedge 10 m long, 1 m thick and 2 m high; a forest 50 m by 50 m
and 20 m high), and the next one stands beside it, so one click after another makes a row. Move them and
give them their size in their properties, and pick the **Plant**. The geometry scene draws them all, and a
click on one selects it. To have them in a picture of the wind, right-click one > **Show in scene**.

* A **cylinder** or a **sphere** makes a crown. Leave the open space under it, where only the trunk
  stands, out of the zone.
* A **box** makes a hedge, a shelter belt or a forest, and a row of trees whose crowns touch.

**With commands** (the API and the MCP server take the same):

```json
{"command": "zone.add", "region": "Street", "zone": {"name": "Linden",
 "shape": {"type": "cylinder", "centre": [12, 4, 6.5], "axis": [0, 0, 1], "radius": 3, "length": 7},
 "model": {"type": "vegetation", "plant": "tree"}}}
```

## The plant and its leaves

Two numbers say how strongly plants hold the wind back:

* the **leaf area density** a, the one-sided area of the leaves in each cubic metre of crown, m²/m³:
  the leaf area index (the area over each square metre of ground) divided by the height of the crown;
* the **drag coefficient of the leaves** C_d, in the form in which field studies measure it,
  *without* the ½ of other drag coefficients. Halve one that came with a ½.

The plant gives both until you set your own. Hover **automatic** for where a value is from.

| Plant | a, m²/m³ | C_d | Drag length 1/(C_d a) | From |
|---|---|---|---|---|
| Tree in leaf | 1.0 | 0.2 | 5 m | what most simulations of trees in towns take (Majumdar et al. 2024) |
| Tree without leaves | 0.2 | 0.2 | 25 m | a branch area index of 1.4 over a crown 7 m high; 72 trees had 0.3 to 1.9 (Deak Sjöman et al. 2015) |
| Spruce | 1.0 | 0.2 | 5 m | the spruce forest of Amiro (1990), as Katul et al. (2004) take it |
| Pine forest | 0.17 | 0.17 | 35 m | the jack pine forest of Amiro (1990), as Majumdar et al. (2024) take it |
| Deciduous forest | 0.21 | 0.15 | 32 m | oak and hickory, a leaf area index of 4.9 over 23 m (Baldocchi & Meyers 1988) |
| Hedge | 4.2 | 0.2 | 1.2 m | a pressure loss of 1.67 dynamic pressures per metre (Gromke, Jamarkattel & Ruck 2016) |

Trees differ more than these numbers do, so set your own where you know them. The panel shows what they
come to: the **leaf area index**, which is about 2 to 10 in forests and crops, and the **drag length**.
Little wind comes through plants several drag lengths deep, and plants much thinner than one hardly
slow it.

**Leaves over the height.** A crown on its own is filled *evenly*. A forest counted from the ground up
is densest near the treetops and open below: *as in a forest* takes the shape that Lalić & Mihailović
(2004) give, with the height of the most leaves (a share of the whole height). *From a table* takes a
measured profile. Whatever the shape, the leaf area density is the mean over the height.

## What the plants do to the flow

**Drag.** Per volume of the zone

    F = −ρ C_d a |u| u

so the pressure across plants that fill a channel falls by ρ C_d a u² per metre. The force is implicit:
a crown takes speed out of the wind and never pushes it back, however dense the leaves.

**Turbulence.** The wakes of leaves and branches turn the work of the wind into turbulence, and the
large eddies break up on them:

    S_k = C_d a (β_p |u|³ − β_d |u| k)
    S_ε = C_d a (C_ε4 β_p |u|³ ε/k − C_ε5 β_d |u| ε)

and in the k-ω models the same through ω = ε/(β* k). Several sets of constants are in use:

| Turbulence from the plants | β_p | β_d | C_ε4 | C_ε5 |
|---|---|---|---|---|
| Katul et al. (2004), the default | 1 | 5.1 | 0.9 | 0.9 |
| Liu et al. (1996) | 1 | 4 | 1.5 | 0.6 |
| Green (1992) | 1 | 4 | 1.5 | 1.5 |
| constants of your own, or none (only the drag) | | | | |

The default is the set that gives the friction in the top of a deep forest closest to what is measured
([below](#a-deep-forest)). The standard, RNG and realizable k-ε models, k-ω, k-ω SST (with transition
too) and EARSM take these terms. In other turbulence models the plants only hold the wind back, and
the run's output says so: Spalart–Allmaras has no k to add them to, the Reynolds stress and
elliptic-blending models would need terms of their own, and a large-eddy or detached-eddy simulation
makes the eddies behind the crowns itself.

**Cooling.** Leaves turn water into vapour with heat from the sun and from the air. **Cooling by the
leaves** takes that heat out of the air, in W per cubic metre of the zone, in a run with heat switched
on. Simulations of street trees take 250 to 350 W/m³ (Gromke et al. 2015). The sun gives at most about
1000 W to each square metre of ground, and the panel shows what your setting comes to over the ground.

## The mesh

The mesh does not follow the crowns. Each cell takes the leaves of the part of it that a crown covers,
so a tree keeps its leaf area on any mesh, and a hedge thinner than a cell does too. An automated mesh
gives the zone cells of a quarter of its base size (**Refine the mesh here** changes it).

The wind that turns past a crown and closes behind it still needs cells to do it in. This is the
force on a cylinder of leaves of diameter D whose axis lies across a uniform wind (k-ω SST, Katul's
constants), F/(ρ U² D) per metre, with the crown centred on the cells and moved by 0.37 of a cell:

| Cells across | C_d a D = 1 (an open crown) | moved | C_d a D = 5 (a dense one) | moved |
|---|---|---|---|---|
| 2 | 0.449 | 0.487 | 0.751 | 1.006 |
| 3 | 0.473 | 0.455 | 0.916 | 0.828 |
| 4 | 0.460 | 0.473 | 0.798 | 0.882 |
| 6 | 0.461 | 0.467 | 0.790 | 0.837 |
| 8 | 0.462 | 0.466 | 0.792 | 0.818 |
| 12 | 0.463 | 0.463 | 0.785 | 0.795 |

With four cells across the force is within 3 % of the finest mesh for the open crown and within 12 %
for the dense one. That is what the advisor asks for (`bp.vegetation.cells_across`); a street tree
6 m wide with a = 1 m²/m³ and C_d = 0.2 has C_d a D = 1.2.

## Room around them

Most of the wind that meets a tree or a shelter belt turns aside and passes it. An inlet close in front
holds the wind straight, and sides or a top close by squeeze it, so more of it blows through the leaves
than would in the open. A wind tunnel sizes itself for the parts in it, not for the trees around them.

This is what it does to a shelter belt on the ground, spruces 8 m high, 4 m deep and 28 m wide in a
logarithmic wind of 8 m/s at 10 m, and to a house 6 m high that stands 14 m behind it (k-ω SST),
against a domain with nine heights in front and eight beside and above:

| Room to the inlet, the sides and the top, in heights of the belt | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| Force on the belt | +21 % | +12 % | +7 % | +4 % |
| Drag of the house | +36 % | +17 % | +9 % | +5 % |

With the domain that the wind tunnel makes for the house alone, and the inlet 6 m in front of the trees,
the force is 40 % and the drag 59 % too high. The inlet counts most: two heights to it alone give 14 %
more force, two to the top 6 % and two to the sides 4 %. How far away the outlet is hardly matters. A
single tree does the same with the width of its crown in place of its height: 13 % more force with the
inlet one width in front of it, 3 % at three and 1 % at five.

COST Action 732 asks for five heights before, beside and above a building. The advisor speaks up below
four times the plants' size (their height, or their width across the wind where that is less), and its
fix gives them five (`bp.vegetation.room`).

## What a run reports

Each zone puts a line in the run's notes: the force of the wind on the plants (N, x/y/z), the mean speed
among the leaves (m/s) and, with cooling, the heat they take from the air (W). The field "Zone
resistance" shows in scenes where they act.

In a free-surface run the plants act on the water and on the air, each with its own density: reeds
and kelp in water hold it back about a thousand times as hard as they hold the wind. Cooling is left
out there.

The advisor checks the zones before a run (`bp.vegetation.*`): a solver that leaves them out, too little
room around them, too few cells across a crown, a turbulence model that takes only the drag, more leaves than trees carry, a drag
coefficient that looks like one given with the ½, and more cooling than the sun gives heat for.

## What it leaves out

* The density-based solver does not have vegetation yet. Its runs blow through the zones as if nothing
  stood there, and the advisor says so.
* In the [lattice Boltzmann solver](lattice-zones.md) the eddies behind the crowns are in the flow itself, so
  the settings of the turbulence the plants make do nothing there.
* Finite-volume runs with vegetation are on the processor. The lattice Boltzmann solver has it on the
  graphics card too.
* The leaves have the same drag coefficient in any wind. Real leaves fold and branches bend in a strong
  one, which lowers it: set a lower C_d for a storm.
* No shade: the sun shines through the crowns in the [solar model](solar-loads.md). The vapour the
  leaves give off is not followed, and neither are particles that settle on them.
* The height runs from the zone's lowest point to its highest. A forest on a slope needs several zones.
* Trunks are left out. Put one in as a part if the wind at its foot matters.

## How it is checked

`fv/tests/vegetation.rs`, the validation case
[`fv-vegetation-canopy`](../../validation/fv-vegetation-canopy/README.md).

### A deep forest

In a uniform forest much deeper than its drag length, without a pressure gradient, the equations of
momentum, k and ε have an exact solution. The wind dies out downwards from the treetops as
U = U_h exp(b z), the profile that Inoue (1963) gives for the inside of canopies, with k = K U² and
ε = E C_d a U³. The rate b, K and E follow from

    momentum:  2 C_μ K² (b/(C_d a))² = E
    k:         ½ + β_p + (3/σ_k − β_d) K = E
    ε:         ½ C1 + C_ε4 β_p + (6/σ_ε − C_ε5 β_d) K = C2 E

and in the same way for the k-ω models. The solver's U, k and ω lie within 0.14 % of it for the standard
k-ε model with all three sets of constants, for k-ω and for k-ω SST.

The solution also shows what the constants mean. The friction velocity at the treetops over the wind
speed there, u*/U_h, is measured in and above forests and crops at about 0.3 (Raupach, Antonia &
Rajagopalan 1991 give less than 0.33). With the standard k-ε model:

| Constants | b/(C_d a) | k/U² | u*/U_h |
|---|---|---|---|
| Katul et al. (2004) | 6.99 | 0.311 | 0.267 |
| Liu et al. (1996) | 17.1 | 0.160 | 0.171 |
| Green (1992) | 0.988 | 1.23 | 0.711 |

### Far inside plants, and across a channel

* In a uniform wind far inside plants, what the leaves make and what they break up balance the
  dissipation: k/u² = (β_p/β_d) (C2 − C_ε4)/(C2 − C_ε5). Six turbulence models come within 0.1 %.
* Trees across a channel take the pressure drop ρ C_d a u² L, the force that belongs to it, and the
  temperature drop q L/(ρ c_p u) within 0.2 %.

### A shelter belt in front of a house

`api/tests/trees.rs` puts the belt above in front of a house 6 m high in a wind tunnel, meshed and run
from start to end with the commands that Studio and agents use, in the domain that the advisor's fix
gives and with cells of 1 m around both. The drag of the house falls by 42 % behind the belt.

A porous screen that loses K = 2 C_d a L = 1.6 dynamic pressures of the wind that blows through it has
the drag coefficient C_D = K/(1 + K/4)² = 0.82, with 1/(1 + K/4) = 0.71 of the wind going through it
(Taylor 1944). The belt takes 2 % more force than that in the largest domain above and 8 % more in this
one, with 0.73 and 0.76 of the wind among its leaves.

## Sources

* Majumdar et al. (2024), *The drag length is key to quantifying tree canopy drag*,
  [arXiv:2411.01570](https://arxiv.org/abs/2411.01570).
* Katul, Mahrt, Poggi & Sanz (2004), *One- and two-equation models for canopy turbulence*,
  Boundary-Layer Meteorology 113, 81–109.
* Liu, Chen, Black & Novak (1996), Boundary-Layer Meteorology 77, 21–44.
* Green (1992), PHOENICS Journal of Computational Fluid Dynamics and its Applications 5, 294–312.
* Inoue (1963), Journal of the Meteorological Society of Japan 41, 317–326.
* Raupach, Antonia & Rajagopalan (1991), Applied Mechanics Reviews 44, 1–25, as Kunadi, Silberstein &
  Thompson (2024), [Boundary-Layer Meteorology 190, 36](https://link.springer.com/article/10.1007/s10546-024-00876-8),
  give it.
* Amiro (1990), Boundary-Layer Meteorology 51, 99–121; Baldocchi & Meyers (1988), Boundary-Layer
  Meteorology 43, 345–364.
* Deak Sjöman, Hirons & Sjöman (2015), Journal of Environmental Quality,
  [doi 10.2134/jeq2015.02.0069](https://doi.org/10.2134/jeq2015.02.0069).
* Gromke, Jamarkattel & Ruck (2016), Atmospheric Environment 139, 75–86; Gromke et al. (2015), Building
  and Environment 83, 11–26.
* Lalić & Mihailović (2004), Journal of Applied Meteorology 43, 641–645.
* Taylor (1944), *Air resistance of a flat plate of very porous material*, Aeronautical Research Council
  R&M 2236.
* Franke et al. (2007), *Best practice guideline for the CFD simulation of flows in the urban
  environment*, COST Action 732.
* Viana Parente Lopes, Palma & Silva Lopes (2021), Journal of Fluid Mechanics 910, A7 (the sets of
  constants side by side).
