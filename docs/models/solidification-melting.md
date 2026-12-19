<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Solidification and melting

Ice that melts, a metal that freezes in a mould, wax in a heat store: a material that turns
from solid to liquid and back. FluidCraft models it with the **enthalpy–porosity method**
(Voller & Prakash 1987; Brent, Voller & Reid 1988), the method behind STAR-CCM+'s
**Melting-Solidification** model and Fluent's **Solidification & Melting** model. One
continuum covers the solid, the liquid and the **mushy zone** between them, on a fixed mesh:

* each cell has a **liquid fraction** β, 0 in the solid and 1 in the liquid, which follows the
  temperature between the material's **solidus** and **liquidus**;
* melting takes the **latent heat** from the energy equation, and freezing gives it back;
* the solid is held still by a drag that grows as the material solidifies, as if the mushy zone
  were a porous medium that closes up (Carman–Kozeny);
* the melt moves by natural convection (Boussinesq buoyancy) and carries the heat to the front.

The pressure-based finite-volume solver runs it, in transient runs with heat on. A material
without a phase change runs exactly as before, to the bit.

What this model does not cover: a solid that moves (settling crystals, a casting that is pulled
out), a solid that shrinks or a liquid that expands as it melts (one density for both), an
alloy whose components separate as it freezes (the liquid fraction follows the temperature
alone), undercooling, and melting with a free surface (the free-surface solver carries no
temperature).

## Setting it up in Studio

1. **Material.** Select the material in the setup tree (a material of your own, or a built-in
   one, which the case then copies) and switch its **Heat properties** on: specific heat,
   conductivity and thermal expansion, all of the liquid. Then tick **Phase change**. The
   material gets:
   * **Solidus temperature** and **Liquidus temperature**: solid below the solidus, liquid
     above the liquidus. A pure substance (water, gallium, tin) melts at one temperature: give
     both the same value. The **Mushy zone** row shows the range the run uses.
   * **Latent heat**, J/kg: water 334 000, gallium 80 160.
   * **Mushy-zone constant**, kg/(m³·s): automatic, 1.6 × 10⁶ (see below).
   * **Density of the solid**, **Specific heat of the solid** and **Conductivity of the solid**:
     automatic, the liquid's values, until you type the solid's own.

   Switched on, water starts with its freezing point (0 °C) and 334 kJ/kg; any other material
   starts at 300 K and 100 kJ/kg, to be replaced by its own numbers.
2. **Physics.** Make the physics' material the one that melts, and in **Heat and scalars**
   switch **Heat (energy equation)** on. Its **Starting temperature** sets where the run
   begins: at or below the solidus for a melting case, above the liquidus for a solidification
   case. The heat panel then shows **Phase change** with the material's melting range and a
   link to it.
3. **Buoyancy.** Where a wall heats or cools the material from the side or from below, switch
   **Gravity** and **Buoyancy (warm fluid rises)** on, with the **Reference temperature** at
   about the melting point: natural convection in the melt carries most of the heat to the
   front.
4. **Time.** Make the physics transient and give it a time step (see *Good practice*).
5. **Walls.** Give the heated and cooled walls their temperature or heat flux; the others are
   insulated.
6. **Solver.** The pressure-based finite-volume solver. Laminar flow is usual for melting in
   cavities and heat stores.

The case check stops a set-up that cannot run, each with a one-click fix: heat off, a steady
run, the lattice Boltzmann or density-based solver, and numbers that cannot be.

## By commands

`material.phase_change` gives a material a phase change, or takes it away with `null`; a
built-in material is copied into the case first:

```json
{"material": "Water", "phase_change": {"solidus": 273.15, "liquidus": 273.15, "latent_heat": 334000.0}}
{"material": "Paraffin", "phase_change": {"solidus": 299.0, "liquidus": 303.0, "latent_heat": 200000.0, "mushy_constant": 1.0e5, "solid_conductivity": 0.35}}
{"material": "Water", "phase_change": null}
```

`solidus`, `liquidus` (K) and `latent_heat` (J/kg) are required; `mushy_constant`
(kg/(m³·s)), `solid_density` (kg/m³), `solid_conductivity` (W/(m·K)) and `solid_specific_heat`
(J/(kg·K)) are automatic when left out. `material.add` and `material.set` take the same
`phase_change` object inside the material, and refuse numbers that cannot be (a liquidus below
the solidus, a latent heat of zero), saying which. A melting run then needs, with the usual
commands:

```json
energy.set   {"physics": "Melt", "energy": {"initial_temperature": 301.45, "buoyancy": true, "reference_temperature": 302.78}}
physics.set  {"name": "Melt", "time": "transient", "turbulence": "laminar", "gravity": [0.0, 0.0, -9.80665]}
solver.set   {"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}}
value.set    {"node": "physics/Melt", "field": "time_step", "value": 0.05}
```

MCP clients reach the same commands. In the case file the phase change sits in the material:

```toml
[[setup.materials]]
name = "Gallium"
density = 6093.0
viscosity = 1.81e-3

[setup.materials.thermal]
specific_heat = 381.5
conductivity = 32.0
expansion = 1.2e-4

[setup.materials.phase_change]
solidus = 302.78
liquidus = 302.78
latent_heat = 80160.0
# mushy_constant = 1.6e6       # optional; automatic when left out
```

Case files written before phase change existed read as materials that do not melt.

## Names in STAR-CCM+ and Fluent

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Phase change (enthalpy–porosity) | Melting-Solidification model | Solidification & Melting |
| Solidus temperature | Solidus Temperature | Solidus Temperature |
| Liquidus temperature | Liquidus Temperature | Liquidus Temperature |
| Latent heat | Latent Heat of Fusion | Melting Heat (Pure Solvent Melting Heat) |
| Mushy-zone constant A_mush | Mushy Zone Permeability (Carman-Kozeny) | Mushy Zone Constant |
| Liquid fraction | 1 − Relative Solid Volume Fraction | Liquid Fraction |
| Solid fraction | Relative Solid Volume Fraction | 1 − Liquid Fraction |

Each of these words has a glossary entry, which Studio shows when you point at the row.

## What the run shows

* Scenes get two fields, **Liquid fraction** and **Solid fraction** (1 − β). **New scene**
  offers **Melt front (liquid fraction 0.5)**, an isosurface at the middle of the mushy zone,
  and **Section plane coloured by liquid fraction**.
* The run's notes at the end give the liquid volume now and at the start, with its share of
  the region, and the mass that melted or froze, ρ_l ΔV; for example, for gallium in a cavity
  of 88.9 × 63.5 × 10 mm:

  ```text
  Phase change: liquid volume 3.9500e-6 m³ (7.0 % of the region), 0.0000e0 m³ (0.0 %) at the start
  Phase change: 2.4067e-2 kg melted (liquid volume +3.9500e-6 m³ at 6093 kg/m³)
  ```

  and a warning when the liquid fraction had not settled within a time step (see below).
* A checkpoint keeps the liquid fraction and its earlier time levels, so a run that continues
  from one carries on exactly where it stopped.

## How the solver does it

The energy equation of the mixture, with the solid at rest, divided by the liquid's ρ c:

∂/∂t [C(β)(T − T_s)] + (L/c) ∂β/∂t + ∇·(u T) = ∇·(α κ(β) ∇T)

with C(β) = β + (1 − β) ρ_s c_s / (ρ_l c_l) the heat capacity and κ(β) = β + (1 − β) k_s / k_l
the conductivity, both relative to the liquid's. The latent heat that the flow carries drops
out, because the liquid's velocity field is divergence-free and the solid does not move
(Bennon & Incropera 1987). Between a liquid and a solid cell the conductivity is the harmonic
mean of theirs, which keeps the heat flux continuous (Patankar 1980, §4.2-3).

**The liquid fraction** rises linearly from the solidus to the liquidus, β = F(T) (Voller &
Prakash 1987). A pure substance needs a range too: FluidCraft melts it over 0.01 K above its
melting point, so the front is about one cell thick. The latent heat is a source in the
temperature equation, linearised about the current fraction as in Voller & Swaminathan (1991),
and the temperature and the fraction are iterated within every outer iteration until no cell's
fraction changes by more than 10⁻⁷. Cells in the mushy zone, and cells whose temperature has
just crossed the solidus or the liquidus, take the slope of F; settled solid and liquid cells
keep their fraction. This is a Newton iteration on the piecewise-linear F (FluidCraft's choice)
that shares the latent heat of a front crossing several cells in one step over all of them;
when it ends, every cell's energy balance holds with β = F(T), so the heat that came in through
the walls is exactly the sensible and latent heat the cells gained. At most 25 such iterations
are taken per outer iteration; the run's notes say when that was not enough.

**The solid holds still** through the Carman–Kozeny sink in the momentum equations,

S = −A_mush (1 − β)² / (β³ + ε) u,  ε = 10⁻³

(Brent, Voller & Reid 1988), taken implicitly. In the solid it is large enough to hold the
velocity at zero; in the liquid it vanishes. The **mushy-zone constant** A_mush sets how fast
the flow stops as the material solidifies. Automatic: 1.6 × 10⁶ kg/(m³·s), the value Brent et
al. used for gallium. Most published values lie between 10⁴ and 10⁸; the front's shape and the
melting rate depend on it (Shmueli, Ziskind & Letan 2010), so check it against an experiment
of the same material. For an alloy, the Carman–Kozeny form gives about A_mush = 180 μ / d²,
with d the dendrite arm spacing (Carman 1937).

**Natural convection** comes from the Boussinesq buoyancy of the temperature, with the
liquid's expansion coefficient.

**Turbulence.** FluidCraft adds no sink of its own to the turbulence equations (Fluent does).
The momentum sink holds the solid still, so there is no shear to make turbulence there, and the
turbulent part of the heat conduction is scaled by the liquid fraction: none in the solid.
Melting driven by natural convection in the usual benchmarks is laminar, which is where the
method is validated.

## Good practice

The advisor checks a melting case against these, each with its source:

* **Time step** (`bp.phase_change.time_step`). The front should cross about one cell per time
  step at most. From Neumann's solution, at small Stefan numbers Ste = c ΔT / L, the front
  crosses a cell of size Δx in about Δx² / (α Ste), with ΔT the hot wall's excess over the
  liquidus (or the cold wall's shortfall below the solidus); a wall heat flux q melts a cell in
  about ρ L Δx / q. The melt's flow, about √(g β ΔT H) fast, should not cross more than a cell
  per step either. The advisor warns when the time step is longer and offers one that is not;
  with the automatic time step (1 ms for a transient finite-volume run) it says how much
  longer a step can be (Carslaw & Jaeger 1959, §11.2; Voller & Cross 1981; Bejan 2013, ch. 4).
* **Mesh** (`bp.phase_change.mesh`). The front is smeared over about one cell, so at least 20
  cells across the region place it to about 5 %. With buoyancy, the heat reaches the front
  through a thermal boundary layer about H (Ra · min(Pr, 1))^(−1/4) thick along the heated
  wall; give it at least three cells. Liquid metals (Pr ≪ 1) melting from a side wall form
  several convection rolls whose number changes with the mesh: compare the front on two meshes
  before trusting its shape (Bejan 2013, ch. 4; Hannoun, Alexiades & Mai 2003).
* **Mushy-zone constant** (`bp.phase_change.mushy_constant`): a warning outside 10⁴–10⁸
  kg/(m³·s), with the automatic value as the fix (Brent, Voller & Reid 1988; Voller & Prakash
  1987; Shmueli, Ziskind & Letan 2010).
* **Buoyancy** (`bp.phase_change.buoyancy`): a wall that heats or cools the material with
  buoyancy or gravity off. Without it the front stays straight and melts at the wrong rate (Gau
  & Viskanta 1986; Brent, Voller & Reid 1988).
* **Pure substance** (`bp.phase_change.pure_substance`): a note that the solidus equals the
  liquidus, so FluidCraft melts the material over 0.01 K (Voller & Prakash 1987).
* **Turbulence** (`bp.phase_change.turbulence`): a note when a turbulence model is on, as the
  turbulence equations get no sink in the mushy zone.

The case check (errors, each with a fix):

* `phase_change.needs_energy`: the material melts, and heat is off. Fix: heat on, starting
  solid at the solidus.
* `phase_change.needs_transient`: the front moves in time. Fix: a transient run.
* `solver.phase_change_fv`: the lattice Boltzmann solver has no phase change. Fix: the
  pressure-based finite-volume solver, transient.
* `phase_change.constant_density`: the density-based (compressible) solver has none either.
  Fix: constant density.
* `material.phase_change_range`, `material.phase_change_latent_heat`,
  `material.phase_change_invalid`, `material.phase_change_thermal`: numbers that cannot be, or
  a material without heat properties.
* `phase_change.free_surface` (warning): the free-surface solver's heat has no melting or
  solidification, so the material stays as it is.

## Limitations

* One density for the solid and the liquid: no shrinkage or expansion flow. The solid's
  density only changes its heat capacity.
* The solid does not move, and the liquid fraction follows the temperature alone: no settling
  crystals, no segregation of an alloy's components, no undercooling.
* Transient runs of the pressure-based finite-volume solver only, on a fixed mesh: not with
  overset or moving meshes, the free-surface solver, the density-based solver or the lattice
  Boltzmann solver.
* The turbulence equations get no mushy-zone sink.
* Heat in conducting solids (conjugate heat transfer) is separate: a solid region does not
  melt.

## Validation

* [One-dimensional melting, the Stefan problem](../../validation/fv-stefan-melting/README.md):
  against Neumann's exact solution at Ste = 0.1 on 50 cells, the front within 1 % (0.12 % in the
  solver's own test) and the liquid's temperature within 1.3 % of the wall's excess.
* A closed, insulated box that melts and freezes keeps its heat to 10⁻¹⁴ of its latent heat
  (Euler and second-order time stepping), and the mushy-zone drag holds a solid still under
  buoyancy (fv/src/phase_change/tests.rs).
* [Gallium in a side-heated cavity](../../validation/fv-gallium-melting-gau-viskanta/README.md)
  (Gau & Viskanta 1986): the experiment's melt fronts are still to be digitised; a smoke test
  for now.
* [Tin in a side-heated square cavity](../../validation/fv-tin-melting-bertrand/README.md)
  (Bertrand et al. 1999, case 2): the reference curves are still to be digitised; a smoke test
  for now.

## Sources

* Alexiades, V., Hannoun, N. & Mai, T.Z. (2003), Tin melting: effect of grid size and scheme on
  the numerical solution, *Electron. J. Differ. Equ.*, Conference 10, 55–69.
* Alexiades, V. & Solomon, A.D. (1993), *Mathematical Modeling of Melting and Freezing
  Processes*, Hemisphere.
* Bejan, A. (2013), *Convection Heat Transfer*, 4th ed., Wiley, ch. 4.
* Bennon, W.D. & Incropera, F.P. (1987), A continuum model for momentum, heat and species
  transport in binary solid-liquid phase change systems — I. Model formulation, *Int. J. Heat
  Mass Transfer* 30, 2161–2170.
* Bertrand, O., Binet, B., Combeau, H., et al. (1999), Melting driven by natural convection. A
  comparison exercise: first results, *Int. J. Thermal Sciences* 38, 5–26.
* Brent, A.D., Voller, V.R. & Reid, K.J. (1988), Enthalpy-porosity technique for modeling
  convection-diffusion phase change: application to the melting of a pure metal, *Numer. Heat
  Transfer* 13, 297–318.
* Carman, P.C. (1937), Fluid flow through granular beds, *Trans. Inst. Chem. Eng.* 15,
  150–166.
* Carslaw, H.S. & Jaeger, J.C. (1959), *Conduction of Heat in Solids*, 2nd ed., Oxford
  University Press, §11.2.
* Gau, C. & Viskanta, R. (1986), Melting and solidification of a pure metal on a vertical wall,
  *J. Heat Transfer* 108, 174–181.
* Hannoun, N., Alexiades, V. & Mai, T.Z. (2003), Resolving the controversy over tin and gallium
  melting in a rectangular cavity heated from the side, *Numer. Heat Transfer B* 44, 253–276.
* Patankar, S.V. (1980), *Numerical Heat Transfer and Fluid Flow*, Hemisphere, §4.2-3.
* Shmueli, H., Ziskind, G. & Letan, R. (2010), Melting in a vertical cylindrical tube:
  numerical investigation and comparison with experiments, *Int. J. Heat Mass Transfer* 53,
  4082–4091.
* Voller, V.R. & Cross, M. (1981), Accurate solutions of moving boundary problems using the
  enthalpy method, *Int. J. Heat Mass Transfer* 24, 545–556.
* Voller, V.R. & Prakash, C. (1987), A fixed grid numerical modelling methodology for
  convection-diffusion mushy region phase-change problems, *Int. J. Heat Mass Transfer* 30,
  1709–1719.
* Voller, V.R. & Swaminathan, C.R. (1991), General source-based method for solidification
  phase change, *Numer. Heat Transfer B* 19, 175–189.
* Ansys Fluent Theory Guide, *Solidification and Melting*; Simcenter STAR-CCM+ documentation,
  *Melting-Solidification* (model names and terms only).
