<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Non-Newtonian fluids

Blood, polymer solutions, slurries, drilling mud and fresh concrete have no single viscosity:
it changes with how fast the fluid is sheared. FluidCraft models them as *generalised Newtonian
fluids* (STAR-CCM+ and Fluent: **non-Newtonian viscosity**). The viscous stress is the Newtonian
one, τ = 2 μ S, but the viscosity μ follows the local **shear rate**

γ̇ = √(2 S:S),  S = ½ (∇u + ∇uᵀ),

the size of the rate of strain (Bird, Armstrong & Hassager 1987, ch. 4). In a pipe or between
plates γ̇ is simply du/dy. The pressure-based finite-volume solver follows the law cell by cell,
laminar or with a turbulence model. A Newtonian material runs exactly as before.

What this model does not cover: elasticity (normal stresses, die swell, rod climbing),
thixotropy (a viscosity that depends on how long the fluid has been sheared) and a viscosity that
changes with temperature.

## Giving a material a viscosity law

In Studio, select the material in the setup tree. **Viscosity model** is *Newtonian (constant)*
until you pick a law. The material then gets:

* the law's parameters, in SI units;
* **Lowest viscosity** and **Highest viscosity**, the bounds the run holds the law within;
* **Regularisation**, for a law with a yield stress;
* **Viscosity relaxation**, how far the viscosity moves from one iteration to the next;
* **Viscosity curve**: μ against γ̇ from 10⁻³ to 10⁵ 1/s on logarithmic axes, within the bounds.

The bounds, the regularisation and the relaxation are automatic: each row shows the value in
use, marked *automatic*, until you type your own; **Automatic** next to it goes back. The
material's **Dynamic viscosity** becomes its **Reference viscosity** (see below).

A newly picked law starts from the material's viscosity: shear-thinning, with the same viscosity
at a shear rate of 1/s, and for a law with a yield stress a yield stress of 10 Pa. Replace those
with values measured on your fluid.

## The laws

μ in Pa·s, γ̇ in 1/s. The names in brackets are the keys of the case file and the commands.

| Law (`law`) | Viscosity | Parameters | Typical fluids |
|---|---|---|---|
| Power law, Ostwald–de Waele (`power_law`) | μ = K γ̇ⁿ⁻¹ | consistency K (`consistency`, Pa·sⁿ), power-law index n (`index`) | polymer melts and solutions, pastes over a limited range of shear rates |
| Carreau (`carreau`) | μ = μ∞ + (μ₀ − μ∞) [1 + (λγ̇)²]^((n−1)/2) | zero-shear viscosity μ₀ (`zero_shear`, Pa·s), infinite-shear viscosity μ∞ (`infinite_shear`, Pa·s), time constant λ (`time_constant`, s), n (`index`) | blood, polymer solutions |
| Carreau–Yasuda (`carreau_yasuda`) | μ = μ∞ + (μ₀ − μ∞) [1 + (λγ̇)ᵃ]^((n−1)/a) | as Carreau, and the transition parameter a (`a`) | polymer solutions; a = 2 is Carreau's law |
| Cross (`cross`) | μ = μ∞ + (μ₀ − μ∞) / [1 + (λγ̇)ᵐ] | μ₀, μ∞, λ as Carreau, Cross exponent m (`exponent`) | xanthan gum and other polymer solutions |
| Herschel–Bulkley (`herschel_bulkley`) | τ = τ_y + K γ̇ⁿ once the fluid yields | yield stress τ_y (`yield_stress`, Pa), K (`consistency`), n (`index`) | drilling mud, food pastes, slurries |
| Bingham plastic (`bingham`) | τ = τ_y + μ_p γ̇ once the fluid yields | τ_y (`yield_stress`, Pa), plastic viscosity μ_p (`plastic_viscosity`, Pa·s) | fresh concrete, mortar, toothpaste |
| Casson (`casson`) | √τ = √τ_y + √(μ_c γ̇) once the fluid yields | τ_y (`yield_stress`, Pa), Casson viscosity μ_c (`plastic_viscosity`, Pa·s) | blood at low shear rates, chocolate, printing ink |

n below 1 is shear-thinning (the viscosity falls as the fluid is sheared faster), above 1
shear-thickening, and n = 1 with no yield stress is Newtonian. The laws are those of Ostwald and
de Waele, Carreau (1972), Yasuda, Armstrong & Cohen (1981), Cross (1965), Herschel & Bulkley
(1926), Bingham (1922) and Casson (1959); Bird, Armstrong & Hassager (1987, ch. 4) and Chhabra &
Richardson (2008, ch. 1) describe them all.

**Yield stress.** Below its yield stress a Bingham, Herschel–Bulkley or Casson fluid does not
flow at all, so its viscosity there is infinite. The solver regularises the law after
Papanastasiou (1987): the yield-stress term is multiplied by 1 − e^(−mγ̇) (for Casson's law
1 − e^(−√(mγ̇))). Where the fluid flows that leaves the law as it is; where it should not flow it
becomes a very viscous liquid that creeps. The exponent m (**Regularisation**, in seconds) is
automatic: m = 1000 / γ̇_y, with γ̇_y the shear rate at which the viscous stress equals the yield
stress (τ_y / μ_p for Bingham and Casson, (τ_y / K)^(1/n) for Herschel–Bulkley). The
regularised law is then within 0.01 % of the ideal one above γ̇_y / 100. A larger m is closer to
the ideal law and converges more slowly. Velocities and pressure drops converge quickly as m
grows; the shape of the regions that do not flow converges slowly, so read those from the
stress (where μ γ̇ is below τ_y) rather than from the velocity (Frigaard & Nouar 2005).

## Built-in fluids

The library has four non-Newtonian fluids. Pick one as a physics' material, or copy one into
the case with **Add from library…** on the **Materials** folder of the setup tree and change
it. Their reference viscosity is the law's viscosity at 100 1/s.

| Fluid | Law | Values | Source |
|---|---|---|---|
| Blood (whole human blood, 37 °C), 1050 kg/m³ | Carreau | μ₀ = 0.056 Pa·s, μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568 | Cho & Kensey (1991); density within Hinghofer-Szalkay & Greenleaf (1987) |
| Xanthan gum solution (0.25 % in tap water, 20 °C), 998.2 kg/m³ | Cross | μ₀ = 11.6 Pa·s, μ∞ = 0.00209 Pa·s, λ = 58.7 s, m = 0.675 | Escudier et al. (2001), Table 3, fit to all laboratories' data |
| Drilling mud (bentonite in water, 25 °C), 1019 kg/m³ | Herschel–Bulkley | τ_y = 1.963 Pa, K = 0.09558 Pa·sⁿ, n = 0.6287 | Amiri et al. (2025), Table 3 |
| Fresh concrete (flowing concrete), 2400 kg/m³ | Bingham | τ_y = 400 Pa, μ_p = 20 Pa·s | Banfill (2006), Table 2; density from Ferraris (1999) |

## What is automatic

* **Viscosity bounds.** A power law's viscosity goes to infinity or to zero at rest, which no
  solver can take, so every law is held between a lowest and a highest viscosity. Automatic: the
  smallest and largest of the law's viscosity at 10⁻³ 1/s (slow creep), at 10⁵ 1/s (fast flow
  through narrow gaps) and at rest where that is finite (the zero-shear plateau of the Carreau
  and Cross laws, a regularised plug).
* **Regularisation** of a yield stress: m = 1000 / γ̇_y, as above.
* **Viscosity relaxation**: 0.5. The viscosity moves halfway to the law's new value each
  iteration, in its logarithm, so that a viscosity that changes by orders of magnitude settles
  as fast going down as going up. Lower it (0.3 or less) when a strongly shear-thinning or
  yield-stress run oscillates.

## The reference viscosity

With a law the material keeps one number, the **Reference viscosity**. The run starts from it,
and what needs a single viscosity takes it: the advisor's Reynolds number (below), the start
values of the run, and the viscosity ratio of an inlet's turbulence where the case gives no
shear rate to work one out. The momentum equation takes the law, and so do the turbulence
models: they take the law's viscosity μ(γ̇)/ρ of each cell and of each wall face in their own
equations (diffusion, the blending and damping functions), in the wall treatment (friction
velocity and y⁺) and, for the turbulence of an inlet, the Metzner–Reed viscosity of the inlet's
speed and size (the law at 8V/D of a pipe of the inlet's diameter). See
[Local molecular viscosity in the turbulence models](turbulence-local-viscosity.md).

In the advisor's Reynolds number (is the flow laminar or turbulent, and the advice that
follows from it) the fluid's viscosity is that of Metzner & Reed (1955): the law at the nominal wall shear rate 8V/D,
written as a local power law (K′, n′),

μ_MR = K′ ((3n′ + 1) / 4n′)^n′ (8V/D)^(n′−1),

so that flow in a pipe turns turbulent near Re_MR = ρ V D / μ_MR ≈ 2100, as for a Newtonian
fluid. V is the inlet speed and D the length of the case's part along the flow. Without a part
the advisor takes the reference viscosity.

## How the solver follows the law

The pressure-based finite-volume solver (fv_rans, laminar or with a turbulence model), every
outer iteration:

1. the shear rate in every cell from the velocity gradients, and the law's viscosity there;
2. the viscosity of the momentum flux through every face from the law at the face's own shear
   rate. Interpolating the cell values instead (as Syrakos, Georgiou & Alexandrou 2013 do)
   overestimates the face viscosity where it is singular: on the centreline of a shear-thinning
   fluid and at the edge of a plug;
3. on no-slip walls the viscosity at the wall shear rate, so that the wall shear stress is the
   law's at the wall rather than at the first cell; on a wall that turns as a rigid body (a
   rheometer's bob, a mixer's shaft) the shear rate is taken relative to the wall's rotation,
   which strains nothing;
4. the part of the viscous stress that a varying viscosity adds, (∇u)ᵀ·∇ν, as a source of the
   momentum equation (zero for a constant viscosity).

With a turbulence model, the laminar part of the viscosity follows the law and the eddy
viscosity is added to it, and the turbulence model takes the same laminar viscosity cell by cell
and at each wall. The turbulence model itself is a Newtonian one: FluidCraft has no model for
the turbulence of drag-reducing fluids.

Scenes get two more fields: **Viscosity** (Pa·s; STAR-CCM+ *Dynamic Viscosity*,
Fluent *Molecular Viscosity*) and **Shear rate** (1/s; Fluent *Strain Rate*). Wall shear stress,
forces and y⁺ take the viscosity at each wall. A checkpoint keeps the viscosity, so a run that
continues from one carries on exactly where it stopped.

## On the GPU

Built with the `gpu` feature, the finite-volume solver runs a fluid with any of the laws on the
graphics card: laminar, and with k-ω SST (all three wall treatments), SST-DES, SST-DDES, SST-IDDES,
WALE and Smagorinsky. The card does the same steps each outer iteration (strain rate from its own
velocity gradients, the law in every cell, the viscosity of each face, the viscosity at each wall, the
force (∇u)ᵀ·∇ν), and the turbulence models take the viscosity of each cell and wall face there too. The
exact channels of the validation cases run to the same errors on the card as on the CPU, and its iterations equal the CPU's to
round-off in 64-bit numbers (see [Local molecular viscosity in the turbulence
models](turbulence-local-viscosity.md) and the section "Non-Newtonian viscosity on the GPU" of VALIDATION.md).
A viscosity that follows the temperature stays on the CPU (the energy equation is not on the card), and
the case is then run on the CPU with the reason named.

## Commands and case files

`material.non_newtonian` gives a material a law, or makes it Newtonian again with `null`. A
built-in material is copied into the case first, so the case keeps its own copy:

```json
{"material": "Water", "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}}
{"material": "Mortar", "non_newtonian": {"law": "bingham", "yield_stress": 50.0, "plastic_viscosity": 10.0, "regularisation": 20.0}}
{"material": "Water", "non_newtonian": null}
```

`law` and the law's parameters are required; `min_viscosity`, `max_viscosity` (Pa·s),
`regularisation` (s) and `relaxation` (0–1) are automatic when left out. `material.add` and
`material.set` take the same `non_newtonian` object inside the material. `material.non_newtonian`
and `material.set` refuse a law with impossible numbers (a negative consistency, a lowest
viscosity above the highest), saying which number is wrong; the case check reports one that came
in another way.

In the case file the law sits in the material:

```toml
[[setup.materials]]
name = "Mortar"
density = 2100.0
viscosity = 10.0              # the reference viscosity

[setup.materials.non_newtonian]
law = "bingham"
yield_stress = 50.0
plastic_viscosity = 10.0
max_viscosity = 1.0e4         # optional; automatic when left out
```

Case files written before non-Newtonian fluids existed read as Newtonian.

## Checks and advice

The case check stops a run that cannot follow the law, with a fix where there is one:

* `solver.non_newtonian_lbm`: the lattice Boltzmann solver takes a constant viscosity. Fix: the
  pressure-based finite-volume solver.
* `physics.non_newtonian_compressible`: a physics with an ideal gas (the density-based solver, and
  the pressure-based solver's gas) takes Newtonian fluids only. Fix: constant density.
* `physics.non_newtonian_free_surface`: the free-surface (two-phase) solver takes Newtonian
  fluids only for now. Use single-phase physics for the non-Newtonian fluid.
* `material.non_newtonian_invalid`: numbers the law cannot take.

The advisor adds, each with its source:

* `bp.physics.non_newtonian_reynolds`: with a turbulence model, the reference viscosity is more
  than twice or less than half the Metzner–Reed viscosity of the flow, which the Reynolds number
  the advisor judges the flow by and the run's start values take. Fix: set the reference
  viscosity to the Metzner–Reed value (Metzner & Reed 1955; Dodge & Metzner 1959; Chhabra &
  Richardson 2008, ch. 3).
* `bp.physics.non_newtonian_wall_functions`: wall functions, or all y⁺ on a mesh with a median
  y⁺ above 5, put the log law of Newtonian fluids at the first cell, and a shear-thinning fluid
  shifts it. Fix: low y⁺, then a mesh with y⁺ ≈ 1 at the walls (Dodge & Metzner 1959; Pinho
  2003).
* `bp.physics.yield_stress_regularisation`: a regularisation you set that is too weak to stop
  the fluid below its yield stress (fix: the automatic one), and after a run, how much of the
  fluid stayed below the yield stress (Papanastasiou 1987; Frigaard & Nouar 2005).
* `bp.physics.viscosity_bounds`: after a run, the viscosity sits at a bound in more than 10 % of
  the cells, where the bound and not the law sets the flow (Bird, Armstrong & Hassager 1987,
  ch. 4; Chhabra & Richardson 2008, ch. 1).

## Validation

* [Power-law fluid between plates](../../validation/fv-power-law-channel/README.md): against the
  exact solution for n = 0.5 and 1.5 on 8 × 16 cells, the velocity within 1 % of the centreline
  speed and the pressure gradient within 0.4 %.
* [Bingham plastic between plates](../../validation/fv-bingham-channel/README.md): against the
  exact solution on 16 × 32 cells, the velocity within 0.4 % of the plug speed, the pressure
  gradient within 0.7 % and the plug as wide as it should be.
* [Lid-driven cavity of power-law fluids](../../validation/fv-power-law-cavity/README.md)
  (Neofytou 2005): reference still to be digitised; a smoke test for now.
* [Shear-thinning flow through a sudden expansion](../../validation/fv-shear-thinning-expansion/README.md)
  (Neofytou & Drikakis 2003): reference still to be digitised; a smoke test for now.

## Sources

* Amiri et al. (2025), bentonite drilling fluid, *Annual Transactions of the Nordic Rheology
  Society* 33, 95–102.
* Banfill, P.F.G. (2006), Rheology of fresh cement and concrete, *Rheology Reviews 2006*,
  British Society of Rheology, 61–130.
* Bingham, E.C. (1922), *Fluidity and Plasticity*, McGraw-Hill.
* Bird, R.B., Armstrong, R.C. & Hassager, O. (1987), *Dynamics of Polymeric Liquids*, vol. 1,
  *Fluid Mechanics*, 2nd ed., Wiley, ch. 4.
* Carreau, P.J. (1972), Rheological equations from molecular network theories, *Trans. Soc.
  Rheol.* 16, 99–127.
* Casson, N. (1959), A flow equation for pigment-oil suspensions of the printing ink type, in
  Mill, C.C. (ed.), *Rheology of Disperse Systems*, Pergamon, 84–104.
* Chhabra, R.P. & Richardson, J.F. (2008), *Non-Newtonian Flow and Applied Rheology*, 2nd ed.,
  Butterworth-Heinemann, ch. 1 and 3.
* Cho, Y.I. & Kensey, K.R. (1991), Effects of the non-Newtonian viscosity of blood on flows in
  a diseased arterial vessel. Part 1: Steady flows, *Biorheology* 28, 241–262.
* Cross, M.M. (1965), Rheology of non-Newtonian fluids: a new flow equation for pseudoplastic
  systems, *J. Colloid Sci.* 20, 417–437.
* Dodge, D.W. & Metzner, A.B. (1959), Turbulent flow of non-Newtonian systems, *AIChE J.* 5,
  189–204.
* Escudier, M.P., Gouldson, I.W., Pereira, A.S., Pinho, F.T. & Poole, R.J. (2001), On the
  reproducibility of the rheology of shear-thinning liquids, *J. Non-Newtonian Fluid Mech.* 97,
  99–124.
* Ferraris, C.F. (1999), Measurement of the rheological properties of high performance
  concrete: state of the art report, *J. Res. Natl. Inst. Stand. Technol.* 104, 461–478.
* Ferziger, J.H. & Perić, M. (2002), *Computational Methods for Fluid Dynamics*, 3rd ed.,
  Springer, ch. 8.
* Frigaard, I.A. & Nouar, C. (2005), On the usage of viscosity regularisation methods for
  visco-plastic fluid flow computation, *J. Non-Newtonian Fluid Mech.* 127, 1–26.
* Herschel, W.H. & Bulkley, R. (1926), Konsistenzmessungen von Gummi-Benzollösungen,
  *Kolloid-Z.* 39, 291–300.
* Hinghofer-Szalkay, H. & Greenleaf, J.E. (1987), *J. Appl. Physiol.* 63 (blood density).
* Metzner, A.B. & Reed, J.C. (1955), Flow of non-Newtonian fluids: correlation of the laminar,
  transition, and turbulent-flow regions, *AIChE J.* 1, 434–440.
* Neofytou, P. (2005), A 3rd order upwind finite volume method for generalised Newtonian fluid
  flows, *Adv. Eng. Softw.* 36, 664–680.
* Neofytou, P. & Drikakis, D. (2003), Non-Newtonian flow instability in a channel with a sudden
  expansion, *J. Non-Newtonian Fluid Mech.* 111, 127–150.
* Papanastasiou, T.C. (1987), Flows of materials with yield, *J. Rheol.* 31, 385–404.
* Pinho, F.T. (2003), A GNF framework for turbulent flow models of drag reducing fluids and
  proposal for a k–ε type closure, *J. Non-Newtonian Fluid Mech.* 114, 149–184.
* Syrakos, A., Georgiou, G.C. & Alexandrou, A.N. (2013), Solution of the square lid-driven
  cavity flow of a Bingham plastic using the finite volume method, *J. Non-Newtonian Fluid
  Mech.* 195, 19–31.
* Yasuda, K., Armstrong, R.C. & Cohen, R.E. (1981), Shear flow properties of concentrated
  solutions of linear and star branched polystyrenes, *Rheol. Acta* 20, 163–178.
