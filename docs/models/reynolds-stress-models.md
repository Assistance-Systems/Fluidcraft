<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Reynolds stress models: EARSM and SSG/LRR-ω

The usual RANS models (k-ω SST, Spalart–Allmaras, the k-ε models) give the turbulent stresses
from one eddy viscosity: the stresses line up with the strain of the mean flow, and the three
normal stresses (u'², v'², w'²) come out equal wherever the strain does not separate them. Real
turbulence is not like that. In a boundary layer u'² is about twice v'², the stresses lag
behind a change of strain, and rotation and curved streamlines change the turbulence in ways a
single viscosity cannot follow. Two kinds of models give the stresses their own anisotropy:

* **EARSM k-ω (anisotropic)**: the explicit algebraic Reynolds stress model of Hellsten
  (2005), on the anisotropy of Wallin & Johansson (2000). A k-ω model whose six stresses
  follow from the strain and rotation of the flow by an exact formula, so they differ between
  the directions and turn with the flow, at the cost of a two-equation model.
* **Reynolds stress (SSG/LRR-ω)**: the Reynolds stress transport model of Eisfeld, Rumsey &
  Togiti (2016) and Cécora et al. (2015). One transport equation for each of the six stresses
  and one for ω: the stresses carry their own history. **Experimental** in FluidCraft (see
  *Limitations*).

Both run on the pressure-based finite-volume solver, steady or transient, with one fluid.

## When to use them

| You have | Model | Why |
|---|---|---|
| corners along the flow: square and rectangular ducts, wing–body junctions, inlets, diffusers with corners | **EARSM**, or SA/SST with [QCR](turbulence-models.md#quadratic-constitutive-relation-qcr) | both give the corner vortices (Prandtl's secondary flow of the second kind) that linear models miss; the EARSM gets them from the model itself, QCR from a correction on top of a linear model |
| swirl, vortices, flow through curved or rotating passages, where the stresses' anisotropy matters and you want two-equation cost | **EARSM** | the anisotropy follows rotation and curvature without a separate correction |
| strong swirl, rotation and curvature where the stresses lag behind the flow (cyclones, swirl burners, vortex breakdown), research and comparison with a second-moment closure | **SSG/LRR-ω** (experimental) | no algebraic equilibrium assumed: the stresses are transported; compare with the EARSM and k-ω SST |
| anything else | **k-ω SST** (the default) | cheaper, more robust and better validated in FluidCraft |

Both models want the boundary layer resolved: the EARSM works with all three wall treatments
like k-ω SST; the SSG/LRR-ω model is made and calibrated for the first cell at y+ of about 1
(the *Low y+* treatment).

STAR-CCM+ has no EARSM (the nearest is *SST K-Omega* with *Constitutive Relation: Quadratic*)
and calls the stress transport model *Reynolds Stress Turbulence* (*Linear* or *Quadratic
Pressure Strain*, the latter being SSG). Fluent has *k-omega EARSM* (CFX: *BSL EARSM*) and,
under *Reynolds Stress*, the *Stress-BSL* model, which like SSG/LRR-ω uses the ω equation near
walls. Hover a model in Studio's list for the same names.

## The EARSM (Hellsten 2005)

With the turbulence time scale τ = 1/(β* ω) and the strain and rotation rates S and W made
dimensionless with τ, the anisotropy a_ij = R_ij/k − ⅔ δ_ij is the exact solution of the
algebraic (weak-equilibrium) form of a Reynolds stress model with a recalibrated
Launder–Reece–Rodi pressure–strain model (Wallin & Johansson 2000):

```text
a = β1 S + β3 (W² − ⅓ II_W I) + β4 (SW − WS) + β6 (SW² + W²S − ⅔ IV I) + β9 (WSW² − W²SW)
```

with coefficients from the invariants II_S = tr S², II_W = tr W², IV = tr(S W²) and N, the
production-to-dissipation ratio made self-consistent (the root of a cubic; Hellsten's
C_diff = 2.2 corrects it in weak shear). The linear part is an eddy viscosity ν_t = C_μ k τ
with a variable C_μ = −½ (β1 + II_W β6) (0.09 in a linear model, about 0.085 in a log layer and
lower where the flow is strained or rotated fast); the rest, −k a^ex, is an extra stress whose
divergence enters the momentum equation as a force, the way QCR's does.

k and ω follow Hellsten's k-ω model, its coefficients blended between an inner and an outer set
by f_mix = tanh(1.5 Γ⁴):

| | γ | β | σ_k | σ_ω | σ_d |
|---|---|---|---|---|---|
| inner | 0.518 | 0.0747 | 1.1 | 0.53 | 1.0 |
| outer | 0.44 | 0.0828 | 1.1 | 1.0 | 0.4 |

and β* = 0.09. The production is that of the full stress, −R_ij ∂u_i/∂x_j. Walls work as in
k-ω SST (low y+, all y+, wall functions); where a wall law carries the wall shear, the wall
cell's anisotropy takes the wall law's shear by the same weight.

Choices where the sources leave room (recorded for validation): the diffusivities use the
model's own ν_t, τ has no Kolmogorov bound, C_μ no upper limit, and the C_diff correction is on.

In a log layer the model gives −u'v'/k = 0.295, u'² = k (⅔ + 0.25), v'² = k (⅔ − 0.25) and
w'² = ⅔ k: in a two-dimensional mean flow this model puts no anisotropy in the spanwise stress.

## The SSG/LRR-ω Reynolds stress model (experimental)

```text
∂R_ij/∂t + ∇·(u R_ij) = P_ij + Π_ij − ⅔ ε δ_ij + ∇·[(ν + (D_SD/C_μ) k/ω) ∇R_ij]
∂ω/∂t + ∇·(u ω) = α_ω (ω/k) P_kk/2 − β_ω ω² + ∇·[(ν + σ_ω k/ω) ∇ω] + (σ_d/ω) max(∇k·∇ω, 0)
P_ij = −R_ik ∂u_j/∂x_k − R_jk ∂u_i/∂x_k,   ε = C_μ k ω,   k = ½ R_kk
```

The pressure–strain term Π_ij is the Speziale–Sarkar–Gatski model away from walls and the
Launder–Reece–Rodi model near them, every coefficient blended with Menter's F1 between the two
sets of the NASA Turbulence Modeling Resource's *SSG/LRR-RSM-w2012* model page:

| | α_ω | β_ω | σ_ω | σ_d | C1 | C1* | C2 | C3 | C3* | C4 | C5 | D |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| near walls (LRR, ω) | 0.5556 | 0.075 | 0.5 | 0 | 1.8 | 0 | 0 | 0.8 | 0 | 0.9709 | 0.5782 | 0.75 C_μ |
| outer flow (SSG, ε) | 0.44 | 0.0828 | 0.856 | 1.712 | 1.7 | 0.9 | 1.05 | 0.8 | 0.65 | 0.625 | 0.2 | 0.22 |

(C4 and C5 of the LRR set from C2ᴸᴿᴿ = 0.52.) The stress diffusion is the page's simple
diffusion (*-SD*), D_SD = ⅔ D.

* **Walls** (made for y+ ≈ 1): R_ij = 0 on the wall; ω held at 6 ν/(β_ω d²) in the wall
  cells and ten times that on the wall face (Menter 1994). With *All y+* and *Wall functions*
  on coarser meshes the wall cells blend towards the log law, as k-ω SST's do: an
  approximation, not a calibrated wall function (the case check warns about wall functions,
  the advisor about a coarse wall after a run).
* **Inflow**: R_ij = ⅔ k δ_ij from the inflow turbulence; **symmetry planes**: the shear
  stresses across the plane vanish.
* **Realizability**: after every solve the normal stresses are kept ≥ 0 and each shear
  stress within √(R_ii R_jj); the run's notes say in how many cells the limits acted.
* **Momentum**: an apparent viscosity k/ω carries the stress implicitly, like an eddy
  viscosity; the rest of the transported stress is an explicit force. Converged, the momentum
  equation holds the transported stresses exactly. This is the usual practice of collocated
  finite-volume solvers for second-moment closures (Obi, Perić & Scheuerer 1991; Lien &
  Leschziner 1994).

Two exact checks are tests: in isotropic turbulence the rapid pressure–strain is (4/5) k S_ij,
Crow's (1968) result, and without mean strain the LRR set returns the anisotropy to isotropy
at Rotta's rate (C1 − 1) ε/k. In homogeneous shear the near-wall set settles at P/ε = 1.5 with
−u'v'/k = 0.31; in a flat plate's log layer the model gives u'²/k = 0.91, v'²/k = 0.44,
w'²/k = 0.66 and −u'v'/k = 0.31.

## The stresses in the momentum equation

Both models put the part of the stress that an eddy viscosity cannot carry into the momentum
equation as a force, the divergence of a stress tensor of each cell. The stress's normal
component along the wall normal (the direction in which the wall distance grows) is taken out
first and left to the pressure, as the ⅔ ρ k of the eddy-viscosity models is: in a flow of
constant density an isotropic stress changes the pressure only. Kept in, that stress falls
from its log-layer value to zero across the few cells next to a wall, and a collocated solver
answers its steep change with a wall-normal velocity that alternates in sign from cell to cell.
The wall cells of a corner (on two walls) take both walls' wall-law shear, so the flow in a
square duct stays symmetric about the corner bisectors.

## Setting it up in Studio

Select the physics or its *Turbulence* node and pick *EARSM k-ω (anisotropic)* or *Reynolds
stress (SSG/LRR-ω)* in *Turbulence*; hover an entry for what it is and its STAR-CCM+ and
Fluent names. *Wall treatment* is under it: keep *All y+* or *Low y+* for the EARSM, and use
*Low y+* with a first prism layer at y+ of about 1 for the Reynolds stress model. QCR,
Kato–Launder production and the curvature correction are for other models: the panel does not
offer them with these, and one that is still on is shown as not applied (the case check says
so too). The checks and the advisor's findings below appear in the setup's issues.

## Commands and case file

```json
{"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_earsm"}
{"command": "physics.set", "name": "Fluid", "turbulence": "ssg_lrr_rsm", "wall_treatment": "low_y_plus"}
```

Studio, the command line and the MCP server use the same command. In the case file:

```toml
[[setup.physics]]
name = "Fluid"
turbulence = "k_omega_earsm"      # or "ssg_lrr_rsm"
wall_treatment = "all_y_plus"     # "low_y_plus" for ssg_lrr_rsm
```

The legacy solver setting takes them as `RansModel::KOmegaEarsm` and
`RansModel::SsgLrrRsm`. The variables (residuals) are k and ω for the EARSM and Rxx, Ryy, Rzz,
Rxy, Rxz, Ryz and ω for the Reynolds stress model.

## Results

* Fields: *Turbulent kinetic energy*, *Specific dissipation rate*, *Turbulent dissipation
  rate*, *Turbulent viscosity* (the EARSM's ν_t; k/ω for the Reynolds stress model), and the
  six *Reynolds stress xx … yz* (m²/s², ⟨u_i′ u_j′⟩). The EARSM adds *EARSM coefficient C_mu*.
* The run's notes: for the EARSM the range of C_μ and the largest normal-stress anisotropy;
  for the Reynolds stress model the largest anisotropy and in how many cells the realizability
  limits acted at the last iteration.
* The run's name says the model and its source ("Finite volume, EARSM k-ω (Hellsten 2005),
  steady (SIMPLEC)"; "SSG/LRR-ω Reynolds stress model (Eisfeld et al. 2016), experimental").

## Checks

| Rule | Severity | When |
|---|---|---|
| `physics.reynolds_stress_free_surface` | error | either model with a free surface: the free-surface solver runs laminar flow, k-ω SST, Spalart–Allmaras, the k-ε and k-ω models, LES, DES and SST-SAS (fix: use k-ω SST) |
| `physics.rsm_wall_functions` | warning | the Reynolds stress model with wall functions: it is made for a resolved sublayer (fix: low y+). Source: Eisfeld et al. (2016) |
| `physics.rsm_rotational_periodic` | warning | the Reynolds stress model with a rotational periodic pair: its six stresses are not turned across the period (fix: use the EARSM) |
| `physics.reynolds_stress_rotating_frame` | warning | either model in a region with a frozen-rotor zone: the stresses do not yet take the rotation of the frame (fix: k-ω SST, with the curvature correction) |
| `physics.rsm_experimental` | note | the Reynolds stress model is experimental: what it is for and that it is not validated yet |
| `bp.physics.rsm_wall_y_plus` | advice (warning) | after a run of the Reynolds stress model with all y+ or wall functions whose wall cells sat at a median y+ above 5 (fix: use the EARSM). Sources: Eisfeld, Rumsey & Togiti (2016); Cécora et al. (2015); Hellsten (2005) |
| `bp.physics.earsm_corners` | advice | no-slip walls of the domain meet in corners along the flow of a duct with no part in it, and a k-ε model or Wilcox's k-ω runs (they take no QCR; fix: use the EARSM). Sources: Bradshaw (1987); Gavrilakis (1992); Wallin & Johansson (2000); Hellsten (2005) |

## Validation

| Case | What | Status |
|---|---|---|
| [fv-flat-plate-earsm](../../validation/fv-flat-plate-earsm/README.md) | the EARSM on NASA TMR's zero-pressure-gradient flat plate: C_f at x = 0.97 against TMR's SST | not validated; smoke runs −0.9 % (y+ 40, all y+) and −7.0 % (y+ 1 on a 30-row mesh, where SST gives −7.6 %) |
| [fv-flat-plate-rsm](../../validation/fv-flat-plate-rsm/README.md) | the SSG/LRR-ω model on the same plate against TMR's SSG/LRR-RSM-w2012 results | not validated; smoke run −6.5 % against TMR's SST on the 30-row mesh |
| [fv-earsm-square-duct](../../validation/fv-earsm-square-duct/README.md) | the EARSM's corner vortices in a straight square duct (DNS) | skeleton; the quick tier runs the duct smoke test |
| [fv-rsm-square-duct](../../validation/fv-rsm-square-duct/README.md) | the same with the SSG/LRR-ω model | skeleton; the quick tier runs the duct smoke test |
| [fv-rsm-naca0012](../../validation/fv-rsm-naca0012/README.md) | the SSG/LRR-ω model on TMR's NACA 0012 at 0°, 10° and 15° (lift and drag of CFL3D, FUN3D and TAU) | skeleton |

The tests (`--profile fast`, seconds each):

* `cargo test --profile fast -p fluidcraft-fv --lib turbulence::` — the anisotropy against the
  algebraic equation in 3D, homogeneous shear and log-layer equilibria, the pressure–strain
  checks, return to isotropy, realizability, the stress divergence and symmetry planes;
* `cargo test --profile fast -p fluidcraft-fv --test reynolds_stress` — both models on the TMR
  flat plate;
* `cargo test --profile fast -p fluidcraft-fv --test reynolds_stress_case` — both models from
  a case (all wall treatments, transient), the square duct's corner vortices, and fingerprints
  showing that the models that were there before give the same numbers to the last bit;
* `cargo test -p fluidcraft-case reynolds_stress`, `cargo test -p fluidcraft-advisor
  reynolds_stress` and `cargo test --profile fast -p fluidcraft-api --test reynolds_stress`
  (the commands, checks, notes, fields and glossary).

## Limitations

* The pressure-based solver with one fluid only: not with a free surface, not on the
  density-based solver.
* Frozen-rotor zones: the stresses take the rotation of the flow from the velocity gradient,
  but not yet the rotation of the frame in which the flow is solved (the transport of the
  stress tensor's components in the turning frame, and the EARSM's correction of its rotation
  rate); the check warns. In a tank without baffles with a frozen rotor round the blades the EARSM gives
  the turbine a power number of 2.6 and the Reynolds stress model 2.2, where 0.9 is measured and k-ω SST
  with the curvature correction gives 1.2 (on 21 000 to 26 000 cells).
* Start the EARSM from some turbulence. Where everything stands still at the start and nothing flows in, the
  automatic start has next to none, and in such a tank the run is lost after three iterations. Give the start
  a velocity of the size of the blade tips' speed: the turbulence follows from it.
* The Reynolds stress model is experimental. Missing: the generalised gradient diffusion of
  the stresses (only the simple diffusion), the length-scale correction of SSG/LRR-RSM-w2019,
  calibrated wall functions, turning the stresses across rotational periodic pairs, and
  validation. It solves seven equations where a two-equation model solves two, and it needs
  more iterations (about 1.7 times the EARSM's on the flat plate).
* Both models' extra stress is explicit: on strongly stretched cells or with large
  under-relaxation factors it can slow convergence.

## Sources

* A. Hellsten (2005), New advanced k-ω turbulence model for high-lift aerodynamics, AIAA J.
  43(9), 1857–1869.
* S. Wallin & A. V. Johansson (2000), An explicit algebraic Reynolds stress model for
  incompressible and compressible turbulent flows, J. Fluid Mech. 403, 89–132.
* B. Eisfeld, C. Rumsey & V. Togiti (2016), Verification and validation of a second-moment
  closure model, AIAA J. 54(5), 1524–1541.
* T. Cécora, R. Radespiel, B. Eisfeld & A. Probst (2015), Differential Reynolds-stress
  modeling for aeronautics, AIAA J. 53(3), 739–755.
* NASA Langley Turbulence Modeling Resource: the SSG/LRR-RSM-w2012 model page, the 2D
  zero-pressure-gradient flat plate and the 2D NACA 0012 airfoil validation cases.
* C. G. Speziale, S. Sarkar & T. B. Gatski (1991), Modelling the pressure–strain correlation
  of turbulence: an invariant dynamical systems approach, J. Fluid Mech. 227, 245–272.
* B. E. Launder, G. J. Reece & W. Rodi (1975), Progress in the development of a
  Reynolds-stress turbulence closure, J. Fluid Mech. 68(3), 537–566.
* S. C. Crow (1968), Viscoelastic properties of fine-grained incompressible turbulence, J.
  Fluid Mech. 33(1), 1–20.
* F. R. Menter (1994), Two-equation eddy-viscosity turbulence models for engineering
  applications, AIAA J. 32(8), 1598–1605.
* S. Obi, M. Perić & G. Scheuerer (1991), Second-moment calculation procedure for turbulent
  flows with collocated variable arrangement, AIAA J. 29(4), 585–590.
* F. S. Lien & M. A. Leschziner (1994), A general non-orthogonal collocated finite volume
  algorithm for turbulent flow at all speeds incorporating second-moment turbulence-transport
  closure, Comput. Methods Appl. Mech. Eng. 114, 123–148.
* P. Bradshaw (1987), Turbulent secondary flows, Annu. Rev. Fluid Mech. 19, 53–74.
* S. Gavrilakis (1992), Numerical simulation of low-Reynolds-number turbulent flow through a
  straight square duct, J. Fluid Mech. 244, 101–129; R. Huser & S. Biringen (1993), Direct
  numerical simulation of turbulent flow in a square duct, J. Fluid Mech. 257, 65–95.
