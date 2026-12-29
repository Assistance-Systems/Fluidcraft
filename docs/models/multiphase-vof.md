<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# More fluids (VOF with three or more phases)

Status: **implemented, not validated yet.** The model runs, keeps every fluid's volume and
keeps the fractions summing to one on the smoke tests below, and a column of three layers at
rest stays at rest with the exact hydrostatic pressure. Nothing has been compared with an
experiment yet: treat moving results as qualitative until the validation cases in this page
are run.

## What it does

A free surface has two fluids, a liquid under a gas. **More fluids** adds fluids between them,
each a phase of its own with its own **volume fraction** and none mixing with another: oil on
water under air, a layer of fresh water on sea water, two liquids released together in a dam
break. In every cell the fractions of all fluids add up to one; the cell holds their mixture,
with the density and viscosity of what it holds.

Use it where immiscible liquids with a sharp interface between them matter: oil spills and
oil-water separators, sloshing of layered tanks, stratified two-layer flows over a short time
(no mixing is modelled), lock-exchange gravity currents between liquids of different density.
It does **not** model mixing, dissolution, emulsions or surface tension (see
[Limitations](#limitations)).

STAR-CCM+ calls this the "VOF multiphase" model with three or more Eulerian phases; Fluent the
VOF model with more than two phases. Both call the start of a phase in part of the domain its
"initial volume fraction" (Fluent: "patch").

## Setting it up

Studio: **Physics → (your physics) → More fluids**, tick *More fluids*. A one-fluid physics
becomes a free surface of its material under *Air*. Every fluid in between is a material: add
oil (or any other liquid) under **Materials** with its density and viscosity first. The panel
lists all fluids heaviest first, picks each fluid in between, and gives each fluid a
**start layer** (between two heights, m, measured upward like the water level) or a **start
box** (between two corners, m). Untick it and the physics is the plain free surface again.

Command layer and MCP (`multiphase.set`; `"multiphase": null` switches it off):

```json
{"physics": "Fluid",
 "multiphase": {"fluids": ["Oil"],
                "start": [{"material": "Oil", "region": {"type": "layer", "from": 0.3, "to": 0.6}}]},
 "liquid": "Water", "gas": "Air"}
```

`liquid` and `gas` are optional: they set the free surface's phases in the same command (a
one-fluid physics gets its material as the liquid and *Air* as the gas). A box start is
`{"type": "box", "min": [x, y, z], "max": [x, y, z]}`. Renaming a material
(`setup.rename`) follows into the fluids and their starts.

| Setting | Meaning | Default |
|---|---|---|
| Fluids | materials between the liquid and the gas, each one phase | none |
| Start | where each fluid is at the start, in order: a layer or a box | none (the fluid starts nowhere: a warning with a fix) |
| Liquid, gas | the free surface's phases: the heaviest and the lightest fluid | the physics' own |

What the start does, step by step:

1. The physics' own initial state: with **calm water**, the liquid below the water level and
   the gas above it; otherwise the domain is full of gas (inlets then bring the liquid).
2. Each start, in order, puts its fluid in its layer or box over what is there: where it
   overlaps an earlier fluid it takes that fluid's place, and starts that only meet inside a
   cell share that cell: layers exactly, by the height of the cut; boxes to well under 1 % of
   the cell, by sampling 512 points in each tetrahedron of a cell the box cuts.
3. The pressure starts hydrostatic for the layered density.

Two rules keep the boundaries meaningful, and the case check enforces them: **the liquid of
the phases is the heaviest fluid and the gas the lightest.** Inlets bring the liquid (one with a
water level the liquid below it and the gas above), pressure outlets and openings let the gas in,
and a calm sea outside an opening is the liquid below its level and the gas above. A fluid heavier
than the liquid is an error whose fix swaps the two.

### Densities that are close

Oil on water (850 on 998 kg/m³) has an interface that moves under the **reduced gravity**
g' = g Δρ/ρ ≈ 1.46 m/s², not 9.81 m/s²: waves on it are √(g/g') ≈ 2.6 times slower than on a
free surface, and a disturbed layer takes that much longer to settle (Turner 1973; Benjamin
1968 for gravity currents, whose speed scales with √(g' h)). The advisor says so with the
numbers of the case (rule `bp.multiphase.reduced_gravity`). Plan run times on the slow
interface, not on the free surface.

## What a run gives

* Fields: **Volume fraction of** each fluid ("Volume fraction of Oil", 0 to 1), and **Water
  fraction**, which is everything but the gas (1 − the gas's fraction): its 0.5 surface is the
  free surface, as with two fluids. Density, viscosity, velocity and pressure as usual.
* Monitors: one **volume error** per fluid ("oil volume error"), the change of the fluid's
  volume less what crossed the boundaries, relative to the domain's volume; it stays at
  round-off and the pressure solver's tolerance. The volume integral report of a "Volume
  fraction of" field gives the fluid's volume in m³.
* The run's summary names the solver "Finite volume, 3 fluids (VOF)" (with the number of
  fluids).
* The checkpoint carries every fraction and the volume bookkeeping, so a restarted run
  continues where it stopped. A checkpoint of a two-fluid run does not restart one with more
  fluids (the error says so).

## Equations

Each fluid k has a volume fraction β_k, Σ_k β_k = 1, and moves with the mixture's velocity
(no slip between the fluids):

    ∂β_k/∂t + ∇·(β_k u) = 0,      ρ = Σ_k β_k ρ_k,      μ = Σ_k β_k μ_k

(Hirt & Nichols 1981; Ferziger, Perić & Street 2020, ch. 13). The mixture's momentum and
pressure equations are those of the two-fluid solver. That solver carries one fraction α; with
more fluids it carries the density's share of the range ρ_min … ρ_max,

    α = (ρ − ρ_min)/(ρ_max − ρ_min) = Σ_k w_k β_k,      w_k = (ρ_k − ρ_min)/(ρ_max − ρ_min),

so its two-fluid density ρ_min + α (ρ_max − ρ_min) is the mixture's, and the mass flux it
builds from the face fluxes F_k of the fractions, ρ_min φ + (ρ_max − ρ_min) Σ_k w_k F_k, is the
mixture's mass flux Σ_k ρ_k F_k exactly (Σ_k F_k = φ, the volume flux). The viscosity, which
is not linear in the density, comes from the fractions themselves, in the cells and on the
boundary faces.

## Numerics

The fractions move together in the sub-steps of the free-surface scheme (the Courant number of
a sub-step stays at or below 0.25, with at most 50 sub-steps per time step), in [`fv/src/vof/multi.rs`](../../fv/src/vof/multi.rs):

1. **Fluxes.** Every fluid gets the upwind flux φ β_k of its donor cell (bounded, but it
   smears) and a compressive face value of the HRIC or CICSAM kind from its own normalised
   variable (Muzaferija & Perić 1999; Ubbink & Issa 1999), the same scheme as the free surface.
   The face values of all fluids are scaled to sum to one, so the high-order corrections of all
   fluids sum to zero on every face.
2. **Limiter.** Each fluid's corrections are limited as in Zalesak's flux-corrected transport
   (1979), which keeps it inside [0, 1] and the range of its neighbours. A face takes the
   smallest coefficient of the fluids, one coefficient for all of them (Löhner et al. 1987), so
   the limited fluxes still sum to φ and every fluid stays bounded. This sharpens the interface
   between any two fluids.
3. **Update.** Every fluid but the gas is updated from its own fluxes, which conserves it
   exactly. The gas is what the others leave, so the fractions sum to one to round-off. Where
   the pressure solver's tolerance leaves the others summing to a little over one, they are
   scaled back and the volume this moves is booked per fluid, so the volume monitor shows it.

With two fluids this is the free-surface scheme itself (a unit test holds the two equal to
10⁻¹⁰).

Gravity (a documented choice): the two-fluid solver's **level-surface gravity term** (exact
balance of a flat free surface cutting cells at an angle) knows one level between two fluids,
so it is off with more fluids and the gravity term uses the face density of the mixture. On
cells aligned with gravity a layered column at rest stays at rest with the exact hydrostatic
pressure (the smoke tests below). On a mesh tilted against gravity the mixture term is not a
discrete gradient where an interface cuts cells at an angle, and interfaces at rest drive
spurious currents, mostly in the gas: of order 1 m/s for still water under air in the
two-fluid solver with its level-surface term off. Align the mesh with gravity where layers
rest.

Boundaries: inlets bring the liquid, or with a water level the liquid below it and the gas above;
pressure outlets and openings let the gas back in; a calm sea outside an opening is the liquid
below its level and the gas above; walls and symmetry planes let nothing through. A fluid in
between enters only through its start.

## Checks

Set-up checks (`case.check`, Studio's tree, at `physics/<name>/multiphase` unless named):

| Rule | Severity | When |
|---|---|---|
| `multiphase.invalid` | error | a fluid without a name, a fluid listed twice, a layer from higher to lower, a box with a corner the wrong way |
| `multiphase.free_surface` | error | the physics has one fluid (fix: the material under air) |
| `multiphase.empty` | warning | no fluid in between (fix: switch more fluids off) |
| `multiphase.duplicate` | error | the liquid or the gas listed as a fluid in between |
| `multiphase.material_unknown` | error | a fluid that is not a material |
| `multiphase.order` | error | a fluid heavier than the liquid or lighter than the gas (fix: swap them) |
| `multiphase.start_material` | error | a start of a material that is not one of the fluids |
| `multiphase.start_none` | warning | a fluid in between that starts nowhere (fix: a 0.1 m layer on the calm water) |
| `multiphase.cavitation`, `multiphase.waves`, `multiphase.energy` | error | cavitation, waves or heat together with more fluids (fix: switch it off) |
| `multiphase.moving_body` | error | a body free to move in a region with this physics (at the body; fix: hold it fixed) |
| `multiphase.wave_inlet` | error | a wave inlet in a region with this physics (at the boundary; fix: a calm sea) |
| `vof.multiphase.thin` | warning | the solver's pre-run check: a fluid starts in fewer full cells than cells its interfaces cut (thinner than about three cells) |

Overset meshes are refused when the case is built (the error says so).

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.multiphase.interface_resolution` | a start layer thinner than five cells across (warning, with the cell size the mesh has and the one to refine to); without a known cell size, the size to aim for (info) | Hirt & Nichols 1981; Ubbink & Issa 1999; Ferziger, Perić & Street 2020 |
| `bp.multiphase.density_ratio` | heaviest over lightest fluid above 1000: keep the automatic time step, which holds interfaces to a quarter of a cell per step | Rudman 1998; Ubbink & Issa 1999 |
| `bp.multiphase.reduced_gravity` | two fluids next in density within 25 %: the reduced gravity g' = g Δρ/ρ_heavy, how many times slower their interface moves, and to run that much longer | Turner 1973; Benjamin 1968; Simpson 1997 |

The cell size the advisor uses is the block mesh's cell along gravity, the automated mesh's
base size, or the sea mesh's band cell; refinement zones make it unknown (info instead of a
warning).

Mesh advice: give every layer five or more cells across its thickness; an interface takes
about two cells, so a layer of three cells is mostly interface. Refine where the interfaces
are, along gravity, rather than everywhere.

## Validation

Cases (both `not-validated`; the quick tier runs the smoke tests below):

* [`vof-three-layer-column`](../../validation/vof-three-layer-column/README.md) — water, oil
  and air at rest in a closed column: the exact hydrostatic pressure p_top + ∫ ρ g dz in every
  cell the layers do not cut, velocities at round-off, every fluid's volume kept.
* [`vof-three-phase-dam-break`](../../validation/vof-three-phase-dam-break/README.md) —
  silicone oil and salt water released side by side under air, Furuya et al. (2014): the
  leading edges of the two liquids against time and the interface shapes (figures still to
  be digitised; the reference shows that surface tension and the contact angle, which this
  model lacks, shift the leading edge).

Smoke tests (`cargo test -p fluidcraft-fv --test vof_multiphase -- --nocapture`, about 3 s):

* `three_layer_column_on_cell_faces_stays_at_rest_with_hydrostatic_pressure` and
  `three_layer_column_cutting_cells_stays_at_rest_with_hydrostatic_pressure` — water to 0.3 m
  (0.33 m), oil to 0.6 m (0.62 m) and air to 1 m on 20 cells, 20 steps: speeds under 10⁻⁸ m/s,
  pressure within 10⁻⁶ Pa of the exact profile away from the cut cells, Σβ − 1 under 10⁻¹⁴,
  volumes to 10⁻¹².
* `three_fluid_dam_break_keeps_every_fluid_and_the_fractions_sum_to_one` — the two columns of
  the dam break on 24 × 16 cells for 0.12 s: every fraction in [0, 1], Σβ − 1 under 10⁻¹⁴, every
  volume kept to 10⁻⁶ of the domain (the liquids exactly but for the booked scaling).
* `three_layers_build_from_the_setup_and_stay_at_rest` — the case contract end to end: oil
  added as a material, `multiphase.set`, calm water and an oil layer built by the free-surface
  case builder and run through the run engine's interface; fields and monitors as listed above.

Unit tests (`cargo test -p fluidcraft-fv --lib vof::multi`): the weights carry the mixture's
density and viscosity; layers and boxes that meet inside a cell share it with nothing lost
or counted twice; fractions
moved by a vortex sum to one with every fluid kept; two fluids move exactly as the free-surface
scheme; an inlet brings its fluid. Case checks: `cargo test -p fluidcraft-case --lib
multiphase`; advisor: `cargo test -p fluidcraft-advisor --lib multiphase`; commands and advice:
`cargo test -p fluidcraft-api --test advice more_fluids`.

## Limitations

* No surface tension between any two fluids: with more fluids every pair would need its own
  coefficient, so surface tension is refused here (it acts between the liquid and the gas of a
  plain free surface, see [surface tension](surface-tension.md)). Small drops and thin films
  are not right.
* No mixing, dissolution or diffusion between the fluids: fresh water on sea water stays a
  sharp layer.
* The liquid of the phases must be the heaviest fluid and the gas the lightest; inlets bring
  only the liquid, so a fluid in between cannot flow in through a boundary.
* Not together with cavitation, waves or wave inlets, heat, bodies free to move or overset
  meshes yet.
* The level-surface gravity term is off (see [Numerics](#numerics)): on meshes tilted against
  gravity, layers at rest drive spurious currents (of order 1 m/s in the gas for still water);
  keep the cells aligned with gravity where layers rest. A level-surface term for several
  interfaces is a follow-up.
* All fluids share one velocity (no slip between them) and one turbulence model, laminar flow or
  k-ω SST (the free-surface solver runs no other); the eddy viscosity is added to the mixture's.
  k-ω SST with more fluids is not validated.
* Box starts are sampled (512 points in each tetrahedron of a cut cell): a cell a box face cuts
  gets its share to well under 1 % of the cell, not exactly as a layer does.

## Sources (clean room: papers, textbooks and data only)

* C. W. Hirt, B. D. Nichols, *Volume of fluid (VOF) method for the dynamics of free
  boundaries*, J. Comput. Phys. 39 (1981) 201–225.
* O. Ubbink, R. I. Issa, *A method for capturing sharp fluid interfaces on arbitrary meshes*,
  J. Comput. Phys. 153 (1999) 26–50.
* S. Muzaferija, M. Perić, *Computation of free-surface flows using interface-tracking and
  interface-capturing methods*, in O. Mahrenholtz, M. Markiewicz (eds.), *Nonlinear Water Wave
  Interaction*, WIT Press, 1999.
* J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed.,
  Springer, 2020.
* S. T. Zalesak, *Fully multidimensional flux-corrected transport algorithms for fluids*,
  J. Comput. Phys. 31 (1979) 335–362.
* R. Löhner, K. Morgan, J. Peraire, M. Vahdati, *Finite element flux-corrected transport
  (FEM-FCT) for the Euler and Navier–Stokes equations*, Int. J. Numer. Meth. Fluids 7 (1987)
  1093–1109.
* M. Rudman, *A volume-tracking method for incompressible multifluid flows with large density
  variations*, Int. J. Numer. Meth. Fluids 28 (1998) 357–378.
* J. S. Turner, *Buoyancy Effects in Fluids*, Cambridge University Press, 1973.
* T. B. Benjamin, *Gravity currents and related phenomena*, J. Fluid Mech. 31 (1968) 209–248.
* J. E. Simpson, *Gravity Currents in the Environment and the Laboratory*, 2nd ed., Cambridge
  University Press, 1997.
* M. Furuya, Y. Oka, M. Satoh, S. Lo, T. Arai, *Experiments and volume-of-fluid (VOF)
  simulations of a three-fluid dam-break*, WIT Transactions on Engineering Sciences 83 (Heat
  Transfer XIII), 2014, 363–374, doi:10.2495/HT140321.
* F. Garoosi, T. Mahdi, *New benchmark problems for validation and verification of
  incompressible multi-fluid flows based on the improved Volume-Of-Fluid (VOF) method*,
  Colloids and Surfaces A 648 (2022) 129313 (candidate code-to-code reference for three-fluid
  cases; see the dam-break validation case).

## Turbulence

A free-surface run is laminar unless it asks for turbulence; LES, DES and SAS, and the RANS
models on request, are described in
[Scale-resolving turbulence with a free surface](free-surface-des.md).
