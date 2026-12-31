<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Turbulence models

The finite-volume (pressure-based) solver offers a choice of turbulence models. Most flows of
practical interest are turbulent, and a mesh fine enough to resolve every eddy is far out of
reach, so the solver either models all of the turbulence (RANS: the Reynolds-averaged
equations with a turbulence model) or resolves the large eddies in time and models the rest
(LES, DES and SST-SAS). This page says which model to pick for which flow, what each one does
in plain words, and the options that fix their known weak spots: Kato–Launder production for
the k-ε models and the quadratic constitutive relation (QCR) for Spalart–Allmaras and k-ω SST.
LES and DES have their own page, [Large-eddy and detached-eddy simulation](les-des.md); the
[curvature correction](curvature-correction.md) and [wall roughness](wall-roughness.md) theirs,
and so do the models with anisotropic stresses, the EARSM and the SSG/LRR-ω Reynolds stress
model ([Reynolds stress models](reynolds-stress-models.md)), the four-equation transition
model ([γ-Reθ transition](gamma-re-theta-transition.md)) and the k-ε model resolved to the
wall ([Elliptic-blending k-ε](elliptic-blending-k-epsilon.md)).
The density-based (compressible) solver has k-ω SST only, resolved to the wall: see
[k-ω SST in the density-based solver](compressible-sst.md). The pressure-based solver's ideal gas
([An ideal gas in the pressure-based solver](compressible-pressure-based.md)) runs laminar flow
and k-ω SST only.
The lattice Boltzmann solver has no RANS models (its Smagorinsky LES switches on by itself).

## Which model for which flow

| You have | Model | Why |
|---|---|---|
| external aerodynamics: cars, wings, hulls, buildings, anything where the flow may separate from a smooth surface | **k-ω SST** (the default) | accurate in boundary layers and adverse pressure gradients; the usual choice where flow leaves a body |
| wings and other attached flows, quick design loops | **Spalart–Allmaras** | one equation, cheap and robust; made for attached boundary layers |
| laminar boundary layers that turn turbulent (gliders, model-scale tests, turbine blades, low-speed fans) | **k-ω SST + γ transition** | predicts where transition happens; needs y+ ≈ 1 |
| the same, compared with Fluent's *Transition SST* or STAR-CCM+'s *Gamma ReTheta Transition* | **k-ω SST + γ-Reθ transition** | the four-equation model with a transported onset Reynolds number; needs y+ ≈ 1; see [γ-Reθ transition](gamma-re-theta-transition.md) |
| internal and industrial flow: pipes, ducts, mixers, heat exchangers, HVAC, combustors | **realizable k-ε** | robust, well behaved in recirculation and jets; no stagnation-point excess |
| jets, mixing layers, simple internal flows, comparison with textbook or legacy k-ε results | **standard k-ε** | the classic model, well tested and well understood; switch on *Kato–Launder production* when the flow runs into bodies |
| swirling, strongly curved or recirculating internal flow (cyclones, swirl burners, sudden expansions) | **RNG k-ε** | its R term lowers the turbulence where the flow is strained fast; less dissipative in separated regions than the standard model |
| near-wall flow and heat transfer with a k-ε model resolved to the wall, comparison with STAR-CCM+'s *Elliptic Blending K-Epsilon* | **Elliptic-blending k-ε** | k-ε without damping functions: the wall's damping of the wall-normal fluctuations through v²/k and an elliptic blending; needs y+ ≈ 1; its skin friction runs high at high Reynolds numbers, see [Elliptic-blending k-ε](elliptic-blending-k-epsilon.md) |
| boundary layers in adverse pressure gradients, free shear flows, rough walls | **Standard k-ω (Wilcox 2006)** | good near walls and insensitive to the free-stream ω |
| corners: square and rectangular ducts, wing–body junctions, inlets, diffusers with corners | **Spalart–Allmaras or k-ω SST with QCR**, or the **EARSM** | the options that give the corner vortices (secondary flow of the second kind); see [Reynolds stress models](reynolds-stress-models.md) |
| swirl, vortices, rotating and curved passages where the turbulence's anisotropy matters | **EARSM k-ω**, or the **SSG/LRR-ω Reynolds stress model** (experimental) | anisotropic stresses that follow rotation and curvature; see [Reynolds stress models](reynolds-stress-models.md) |
| bluff-body wakes and other flow that turns unsteady by itself, when unsteady RANS gives too regular a wake | **SST-SAS**, transient | resolves the eddies where the flow breaks up, stays SST in attached boundary layers, no grid-dependent switch |
| massively separated flow at high Reynolds number, unsteady loads, noise sources | **DES** (see [LES and DES](les-des.md)) | RANS in the boundary layers, LES in the separated flow |
| moderate Reynolds numbers, transition in shear layers, reference data | **LES** (see [LES and DES](les-des.md)) | resolves the eddies everywhere; costly at walls |
| rotating machinery, swirl, U-bends with SST or Spalart–Allmaras | add the [curvature correction](curvature-correction.md) | eddy-viscosity models do not feel rotation and curvature otherwise |

The advisor's automatic choice (from the Reynolds number, the inlet turbulence and whether a wall
is rough) picks between laminar, k-ω SST and SST with transition; the models on this page are yours
to choose. Where a wall is rough, as the ground of a landscape is, it takes k-ω SST for a small part
too: the transition models know nothing of what roughness does to a boundary layer.

## Standard k-ε

The model of Launder & Spalding (1974), with the constants of Launder & Sharma (1974): one
transport equation for the turbulent kinetic energy k and one for its dissipation rate ε,
and the eddy viscosity ν_t = C_μ k²/ε.

```text
∂k/∂t + ∇·(u k) = ∇·[(ν + ν_t/σ_k) ∇k] + P − ε
∂ε/∂t + ∇·(u ε) = ∇·[(ν + ν_t/σ_ε) ∇ε] + C1 (ε/k) P − C2 ε²/k
P = ν_t S²,  S = √(2 S_ij S_ij)
C_μ = 0.09, C1 = 1.44, C2 = 1.92, σ_k = 1.0, σ_ε = 1.3
```

The eddy viscosity has a bound, ν_t ≤ k/(√3 S). With more than that a normal stress of the model
could come out below zero, which the mean of a square cannot (Schumann 1977; Durbin 1996).
Boundary layers, jets and wakes stay below it (S k/ε is 3 to 5 in them, and the bound begins at
6.4); it holds where a stream runs into a body, and where the mesh changes faster than ε can.

What it does well: free shear flows (plane jets, mixing layers, wakes), attached internal
flows, heat transfer away from separation; it is cheap and robust, and decades of results to
compare with use it. Where it goes wrong:

* **Stagnation points.** Where the flow runs into a body the strain is large and the
  production ν_t S² piles up turbulence that is not there (the stagnation-point anomaly,
  Durbin 1996). It is carried along the body, thickens its boundary layers and weakens the
  separation at its front edges. The bound on ν_t takes the worst of it, *Kato–Launder
  production* removes it (below).
* **Adverse pressure gradients.** It reacts late to them and predicts separation late, or not
  at all, on smooth surfaces. Use k-ω SST where that matters.
* **Round jets** spread about 40 % too fast with the constants that suit plane jets (the
  round-jet/plane-jet anomaly; Pope 1978).
* **Rotation and curvature** are missed, as by every linear eddy-viscosity model.

STAR-CCM+: *Standard K-Epsilon Two-Layer*; Fluent: *Standard k-epsilon* with the *Enhanced Wall
Treatment*.

## RNG k-ε

The k-ε model that Yakhot, Orszag, Thangam, Gatski & Speziale (1992) derived from
renormalisation-group theory. It has other constants and one more term, R, in the ε equation:

```text
C2* = C2 + C_μ η³ (1 − η/η0) / (1 + β η³),   η = S k/ε
C_μ = 0.0845, C1 = 1.42, C2 = 1.68, σ_k = σ_ε = 1/1.39, η0 = 4.38, β = 0.012
```

C2* takes the place of C2 in the sink C2* ε²/k. In weak strain (η below η0 = 4.38) R raises
the dissipation of ε, much as the standard model's larger C2 does. In fast strain (η above η0:
stagnation points, separation and reattachment, strongly curved streamlines) it turns into a
source of ε, which lowers k and ν_t where the standard model makes too much of them. That makes
RNG better than the standard model in swirling, curved and recirculating flow and less
dissipative in separated regions. The eddy viscosity has the standard model's bound, which begins
at η = 6.8 here.

FluidCraft runs the high-Reynolds-number form, ν_t = C_μ k²/ε, with the same two-layer wall
treatment as the other k-ε models; the theory's differential viscosity relation for low
Reynolds numbers and the swirl modification some codes add are not included.

STAR-CCM+ has no RNG model (its nearest is *Realizable K-Epsilon Two-Layer*); Fluent: *RNG
k-epsilon* with the *Enhanced Wall Treatment*.

## Kato–Launder production

An option of the standard and RNG k-ε models (Kato & Launder 1993): the production in both
equations becomes

```text
P = ν_t S Ω,   Ω = √(2 W_ij W_ij)   (instead of ν_t S²)
```

with W_ij the rotation (vorticity) tensor of the velocity gradient. In a shear layer or a
boundary layer the strain rate S and the vorticity Ω are equal and nothing changes. Where the
flow stagnates the strain is large and the vorticity small, and the production, with it the
stagnation-point excess, vanishes. Switch it on for flow around bluff bodies, buildings and
impinging jets. Realizable k-ε does not need it: its variable C_μ bounds the production by
itself. Fluent: *Production Kato-Launder*.

## Walls of the k-ε models

The standard and RNG models share the wall treatments of realizable k-ε (see the
[validation write-up of the realizable model](../../validation/fv-flat-plate-rke/README.md)):

* **All y+ and low y+** (two layers): next to the wall, where the wall-distance Reynolds number
  Re_y = √k y/ν is small, ε and ν_t come from Wolfstein's one-equation model,
  ε = k^(3/2)/l_ε and ν_t = C_μ √k l_μ, with l_ε = c_l y (1 − exp(−Re_y/A_ε)),
  l_μ = c_l y (1 − exp(−Re_y/70)), c_l = κ C_μ^(−3/4) and A_ε = 2 c_l. Jongen's function blends
  the two layers around Re_y* = 60 over ΔRe_y = 10 (STAR-CCM+'s values; Fluent's enhanced wall
  treatment blends at 200). All y+ takes the production of the first cell from the wall law, so
  it works on fine (y+ ≈ 1) and coarse (y+ 30–100) meshes.
* **Wall functions** (y+ 30–300): the first cell holds ε = C_μ^(3/4) k^(3/2)/(κ y) and the
  production of the log law.

Each model uses its own C_μ in these formulas, so the wall layer meets the log layer of the
same model: the log law's κ is 0.433 for the standard model and 0.398 for RNG (from
κ² = σ_ε (C2* − C1) √C_μ).

## SST-SAS

Scale-adaptive simulation (Menter & Egorov 2010) is k-ω SST with one more source in its ω
equation, Q_SAS. It compares the model's turbulence length L = √k/(C_μ^(1/4) ω) with the von
Kármán length of the velocity field, L_vK = κ S/|U''|, which uses the second derivative of the
velocity:

```text
Q_SAS = max[ ζ2 κ S² (L/L_vK)² − C (2k/σ_Φ) max(|∇ω|²/ω², |∇k|²/k²), 0 ]
L_vK  = max( κ S/|U''|, C_s √(κ ζ2/(β/C_μ − α)) Δ ),   |U''| = √(Σ_i (∇²u_i)²),   Δ = V^(1/3)
ζ2 = 3.51, σ_Φ = 2/3, C = 2, C_s = 0.11, κ = 0.41
```

In an attached boundary layer L_vK is the wall distance times κ, as is L, and the source is
zero: the model is SST (on the flat plate FluidCraft's SST-SAS gives SST's skin friction to six
digits). Where the flow turns unsteady by itself, the resolved eddies make |U''| large and
L_vK short; Q_SAS then raises ω, the eddy viscosity falls to what the mesh cannot resolve, and
the eddies down to about the cell size survive, as in an LES. The lower limit of L_vK keeps
the damping of the smallest resolved eddies at that of a Smagorinsky model with C_s = 0.11.

How it differs from DES: the switch is the flow's, not the mesh's. A fine mesh in an attached
boundary layer leaves it RANS (no grid-induced separation), and a time step or cells too coarse
for the eddies bring the model back to unsteady RANS instead of a grey area between two
models. The price is that it needs the flow to break up by itself: wakes of bluff bodies,
cavities, jets in crossflow and strongly swirling flow do; attached boundary layers and gently
separating flow (a diffuser, a mild step) do not, and there SST-SAS gives SST's answer at the
cost of a transient run.

**Running it.** SST-SAS runs transient only (choosing it makes the physics transient), with
bounded central differencing for the momentum (LES takes plain central differencing, DES a central/upwind blend), and an automatic time step at a
Courant number of about 1 in the cells away from walls. Its wall treatments are SST's. Time
statistics are on by default, as for LES and DES, and so is the choice of synthetic inflow
turbulence. The curvature correction is not offered with it.

STAR-CCM+ has no SAS model (its nearest is *SST K-Omega Detached Eddy*); Fluent: *Scale-Adaptive
Simulation (SAS)*.

## Quadratic constitutive relation (QCR)

Eddy-viscosity models take the turbulent stress as proportional to the strain rate (the
Boussinesq relation, τ_ij = 2 ν_t S_ij). In a shear flow that makes the normal stresses across
the flow equal, which they are not in real turbulence; their differences drive a secondary flow
in the corners of straight ducts and at wing–body junctions (Prandtl's secondary flow of the
second kind). Linear models give none: no corner vortices, the friction too uneven along the
walls, and corner separation missed or misplaced. Spalart (2000) adds a term quadratic in the
velocity gradient:

```text
τ_ij,QCR = τ_ij − C_cr1 (O_ik τ_jk + O_jk τ_ik),   O_ik = 2 W_ik / √(∂u_m/∂x_n ∂u_m/∂x_n),   C_cr1 = 0.3
```

It changes nothing in the shear stress of a two-dimensional boundary layer (the flat plate's
skin friction moves by about 1 %, through the streamwise change of the new normal stresses) and
gives the corner vortices in a square duct.

* **QCR2000** (Spalart 2000): the term above; the usual form.
* **QCR2013** (Mani et al. 2013) adds an isotropic stress −C_cr2 ν_t √(2 S*_mn S*_mn) δ_ij
  (C_cr2 = 2.5), and **QCR2013-V** (Rumsey, Lee & Pulliam 2020) the same with the vorticity in
  place of the strain. In flow of constant density an isotropic stress only shifts the
  pressure inside the flow and vanishes at walls, so all three forms give the same velocity and
  wall pressure here; the run applies the QCR2000 term for each and says so in its notes.

QCR is offered for Spalart–Allmaras and k-ω SST, with the transition model, under DES and in
SST-SAS. It is explicit (computed from the flow of the last iteration, as a force in the
momentum equation) and costs little. STAR-CCM+: *Quadratic Constitutive Relation*; Fluent:
*Corner Flow Correction* (similar in purpose).

## Setting it up in Studio

Select the physics or its *Turbulence* model node and pick the model in *Turbulence*; hover an
entry of the list for what it is and its STAR-CCM+ and Fluent names. Under it:

* *Wall treatment* for every RANS model, DES and SST-SAS, and in a lattice Boltzmann case, where it says
  whether the walls take the friction of the [law of the wall](lattice-wall-law.md).
* *Quadratic constitutive relation (QCR)* for Spalart–Allmaras and k-ω SST (also with the
  transition model, DES and SST-SAS); while it is on, *QCR variant* picks the form.
* *Kato–Launder production* for the standard and RNG k-ε models.

Each box is greyed out, with the reason on hover, where the run would not apply it (a model
the free-surface solver does not take, or the density-based solver). The tree's *Turbulence* node names the options
that are on ("Turbulence: k-ω SST, QCR2000").

**With a free surface** the free-surface (VOF) solver runs laminar flow and the models it takes (k-ω SST, Spalart–Allmaras, the k-ε and
k-ω models, LES, DES and SST-SAS; see [the free-surface page](free-surface-des.md)), and the
other models are greyed out in the list with that reason (rule `physics.free_surface_turbulence`
is an error if a case has one). k-ω SST runs on the mixture: the model is solved with the
kinematic viscosity of the liquid, its eddy viscosity is added to the mixture's in the momentum
equation as ρ_mix ν_t, the walls follow the physics' wall treatment, and each inlet's turbulence
(or the physics' initial turbulence, or 1 % intensity and ν_t/ν = 10 at the inlet speed) starts
it. The run's fields list *Turbulent viscosity* and *Turbulent kinetic energy*, and the walls'
*Wall y+* is a boundary field and a cell field (on the wall faces the liquid wets, and in each
wall cell the largest of its wetted faces: the wall law takes the liquid's viscosity, so a wall
in the gas has none, and the end-of-run y+ note and the advisor's y+ check count the wetted faces;
on the automated sea mesh, which has no prism layers on the hull, both say so instead of asking
for a thinner first layer). With heat, the eddy conductivity at a no-slip wall
is the wall law's (see *Free surface heat and evaporation*). A mesh without a no-slip wall to
measure the wall distance from, and an overset sea, stay laminar and say so as a warning in the
run's summary line. Before this was switched on, every free-surface run built from a case was
laminar, so its earlier results are not comparable.

## Commands and case file

```json
{"command": "physics.set", "name": "Fluid", "turbulence": "standard_k_epsilon"}
{"command": "kato_launder.set", "physics": "Fluid", "on": true}

{"command": "physics.set", "name": "Fluid", "turbulence": "rng_k_epsilon"}

{"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_sst"}
{"command": "qcr.set", "physics": "Fluid", "on": true}
{"command": "qcr.set", "physics": "Fluid", "variant": "qcr2013_v"}
{"command": "qcr.set", "physics": "Fluid", "on": false}

{"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_sst_sas"}
```

A QCR variant switches QCR on; the variants are `qcr2000`, `qcr2013` and `qcr2013_v`. Studio,
the command line and the MCP server use the same commands. In the case file:

```toml
[[setup.physics]]
name = "Fluid"
turbulence = "k_omega_sst"        # standard_k_epsilon, rng_k_epsilon, k_omega_sst_sas, ...
qcr = {}                          # on, QCR2000
# qcr = { variant = "qcr2013_v" }
# kato_launder = true             # standard and RNG k-ε
```

Files without these lines load as before.

## Results

* The k-ε models show *Turbulent kinetic energy*, *Turbulent dissipation rate* and the
  *Turbulent viscosity ratio*, like realizable k-ε. SST-SAS shows SST's fields and two of its
  own: *SAS source* (Q_SAS, 1/s², non-zero where the model resolves eddies) and *von Kármán
  length scale* (m).
* The run's name says the model and its production ("Finite volume, Standard k-ε (two-layer),
  Kato–Launder production, steady (SIMPLEC)").
* With QCR the end notes give the form, C_cr1 and how large the extra normal stresses grew
  against the largest eddy-viscosity stress.

## Checks

| Rule | Severity | When |
|---|---|---|
| `physics.qcr_unused` | warning | QCR is on, but the run goes without it: another turbulence model or the density-based solver (fix: switch it off) |
| `physics.kato_launder_unused` | warning | Kato–Launder production is on, but the model is not standard or RNG k-ε, or the solver does not apply it (fix: switch it off) |
| `physics.free_surface_turbulence` | error | the elliptic-blending k-ε, SST+γ, SST+γ-Reθ or inviscid flow with a free surface: the free-surface solver runs laminar flow, k-ω SST, Spalart–Allmaras, the k-ε and k-ω models, LES, DES and SST-SAS (fix: use k-ω SST). The EARSM and the SSG/LRR Reynolds stress model have a rule of their own, `physics.reynolds_stress_free_surface`. The picker greys all of them out with the reason |
| `physics.free_surface_overset_turbulence` | warning | k-ω SST on a physics a free-surface region on an overset body mesh uses: the wall distance is not measured across the meshes yet, so the run is laminar and says so (fix: set laminar) |
| `physics.needs_transient` | error | SST-SAS (like LES and DES) in a steady run (fix: make it transient) |
| `bp.physics.ke_stagnation` | advice | standard or RNG k-ε around a part without Kato–Launder production (fix: switch it on). Sources: Kato & Launder (1993); Durbin (1996) |
| `bp.physics.qcr_corners` | advice | no-slip walls of the domain meet in corners along the flow of a duct with no part in it, and Spalart–Allmaras or SST runs without QCR (fix: switch it on). Sources: Bradshaw (1987); Gavrilakis (1992); Spalart (2000) |
| `bp.physics.separation_model` | advice | standard, RNG or realizable k-ε (or Spalart–Allmaras) at a turbulent Reynolds number: k-ω SST is the usual choice where flow separates. Sources: Menter (1994); NASA TMR |
| `bp.sas.instability` | advice | SST-SAS resolves eddies only where the flow breaks up by itself; look at the SAS source. Sources: Menter & Egorov (2010); Egorov et al. (2010); Menter (2015) |
| `bp.les.courant`, `bp.les.statistics_time` | advice or warning | as for LES and DES: the Courant number where SST-SAS resolves eddies (where its source acts) and how long the statistics average |

## Validation

| Case | What | Status |
|---|---|---|
| [fv-flat-plate-ske](../../validation/fv-flat-plate-ske/README.md) | standard k-ε on NASA TMR's flat plate: C_f at x = 0.97 against TMR's SST and SA | not validated; smoke runs within 4 % of TMR's SST |
| [fv-flat-plate-rng](../../validation/fv-flat-plate-rng/README.md) | RNG k-ε on the same plate | not validated; smoke runs within 1 % of TMR's SST |
| [fv-sas-square-cylinder](../../validation/fv-sas-square-cylinder/README.md) | SST-SAS in the wake of a square cylinder at Re 22 000 (Lyn et al. 1995) | skeleton; the quick tier runs the SAS smoke test |
| [fv-qcr-square-duct](../../validation/fv-qcr-square-duct/README.md) | QCR's corner vortices in a straight square duct (DNS) | skeleton; the quick tier runs the duct smoke test |

The tests: `fv/tests/turbulence_zoo.rs` (the plate runs; `cargo test --profile fast -p
fluidcraft-fv --test turbulence_zoo`) and `fv/tests/turbulence_zoo_case.rs` (the models from a
case, SST-SAS transient, QCR on SA and SST, the square duct's corner vortices, and fingerprints
showing that the models that were there before give the same numbers to the last bit).

## Limitations

* The free-surface (VOF) solver runs laminar flow and k-ω SST only; every other model is an
  error with a free surface. k-ω SST there is not validated with a free surface (no validation
  case compares a free-surface run with it yet), it has no turbulence damping at the interface
  (the eddy viscosity is carried with the mixture, and the gas above the surface gets the same
  k and ω equations), and an overset sea stays laminar. Its wall law takes the liquid's
  viscosity on every no-slip wall face: on a wall the gas touches (the dry part of a hull) the
  wall shear is not the law's for the gas (roughly ten times too high, small next to the loads
  on the wet hull) and *Wall y+* is NaN.
* Kato–Launder production, QCR and SST-SAS run on the pressure-based finite-volume solver with
  one fluid and, for a free surface, on the [free-surface solver](free-surface-des.md); the
  density-based solver goes without the options (the checks say so). Rough walls get the same shifted wall law with standard
  and RNG k-ε as with realizable k-ε, whose wall code they share (see
  [Wall roughness](wall-roughness.md)); it has not been validated for them separately.
* RNG k-ε has no low-Reynolds-number (differential viscosity) form and no swirl modification.
* SST-SAS needs a transient run and a mesh and time step that can carry eddies (Courant number
  about 1, cells of about equal sides in the wake); with a coarse mesh or a large time step it
  is unsteady SST. It has no curvature correction.
* QCR is explicit: on strongly stretched cells or with large under-relaxation it may slow
  convergence. QCR2013 and QCR2013-V give QCR2000's velocity field in flow of constant density
  (their isotropic stress goes into the pressure).
* The advisor sees corners only where no-slip walls on the sides of the automated domain meet
  (a block-meshed duct). A duct read from a mesh file, a wing on a wall or a jet that strikes a
  plate does not show in the setup: switch QCR or Kato–Launder production on yourself for
  those.

## Sources

* B. E. Launder & D. B. Spalding (1974), The numerical computation of turbulent flows, Comput.
  Methods Appl. Mech. Eng. 3, 269–289.
* B. E. Launder & B. I. Sharma (1974), Application of the energy-dissipation model of
  turbulence to the calculation of flow near a spinning disc, Lett. Heat Mass Transfer 1(2),
  131–137.
* V. Yakhot, S. A. Orszag, S. Thangam, T. B. Gatski & C. G. Speziale (1992), Development of
  turbulence models for shear flows by a double expansion technique, Phys. Fluids A 4(7),
  1510–1520.
* M. Kato & B. E. Launder (1993), The modelling of turbulent flow around stationary and
  vibrating square cylinders, Proc. 9th Symposium on Turbulent Shear Flows, Kyoto, 10.4.
* U. Schumann (1977), Realizability of Reynolds-stress turbulence models, Phys. Fluids 20(5),
  721–725.
* P. A. Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow 17(1),
  89–90.
* S. B. Pope (1978), An explanation of the turbulent round-jet/plane-jet anomaly, AIAA J. 16(3),
  279–281.
* F. R. Menter & Y. Egorov (2010), The scale-adaptive simulation method for unsteady turbulent
  flow predictions. Part 1: theory and model description, Flow Turbul. Combust. 85(1),
  113–138.
* Y. Egorov, F. R. Menter, R. Lechner & D. Cokljat (2010), The scale-adaptive simulation method
  for unsteady turbulent flow predictions. Part 2: application to complex flows, Flow Turbul.
  Combust. 85(1), 139–165.
* F. R. Menter (2015), Best practice: scale-resolving simulations in ANSYS CFD, version 2.0,
  ANSYS technical report.
* P. R. Spalart (2000), Strategies for turbulence modelling and simulations, Int. J. Heat Fluid
  Flow 21(3), 252–263.
* M. Mani, D. A. Babcock, C. M. Winkler & P. R. Spalart (2013), Predictions of a supersonic
  turbulent flow in a square duct, AIAA Paper 2013-0860.
* C. L. Rumsey, H. C. Lee & T. H. Pulliam (2020), Reynolds-averaged Navier–Stokes computations
  of the NASA juncture flow model using FUN3D and OVERFLOW, AIAA Paper 2020-1304.
* P. Bradshaw (1987), Turbulent secondary flows, Annu. Rev. Fluid Mech. 19, 53–74.
* S. Gavrilakis (1992), Numerical simulation of low-Reynolds-number turbulent flow through a
  straight square duct, J. Fluid Mech. 244, 101–129.
* F. R. Menter (1994), Two-equation eddy-viscosity turbulence models for engineering
  applications, AIAA J. 32(8), 1598–1605.
* W. Rodi (1991), Experience with two-layer models combining the k-ε model with a one-equation
  model near the wall, AIAA Paper 91-0216; M. Wolfstein (1969), Int. J. Heat Mass Transfer 12,
  301–318; T. Jongen (1998), PhD thesis, EPF Lausanne.
* D. C. Wilcox (2006), Turbulence Modeling for CFD, 3rd ed., DCW Industries.
* NASA Langley Turbulence Modeling Resource: the Spalart–Allmaras page (SA-QCR2000, SA-QCR2013,
  SA-QCR2013-V) and the 2D zero-pressure-gradient flat plate (equations and reference results).
* Simcenter STAR-CCM+ User Guide and ANSYS Fluent Theory Guide: the k-ε models, the two-layer
  and enhanced wall treatments, Kato–Launder production, SAS, and the names in their menus.
