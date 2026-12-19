<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Scale-resolving turbulence with a free surface

Status: **implemented, not validated yet.** On the solver's own tests DES (DDES, IDDES, with
SST and with Spalart–Allmaras), LES (WALE, Smagorinsky) and SST-SAS run in a closed box with the
water volume conserved to round-off and the fraction between 0 and 1; the DES switch picks LES
mode away from the walls; interface damping lowers the eddy viscosity in the interface cells; the
time statistics of a steady field equal the field. A laminar free-surface run, a free-surface run with a model
enabled directly through the API, and a single-phase LES or DES run are bit for bit what they
were; a free-surface run from a case now runs the physics' model. One measured flow runs with every model on, the dam break of Martin & Moyce (1952; `vof-dam-break-scale-resolving`, *partial*):
the surge front stays within 4.4 to 4.9 % of the record (4.1 % without a model) and the water volume is kept to 1e-14, but the front hardly depends on the model, so that is a check that the models do no harm and not a test of their turbulence;
the benchmark cases below, where the turbulence decides, are skeletons. One exact case runs,
`vof-standing-wave-viscous-decay`: with any model on, a laminar viscous standing wave decays as it does without
one (0.04 %), but the run without a model misses the exact decay rate by −37 % at 32 cells per wavelength, and −2 % with the
full viscous stress at the interface on (see below and [the option's page](free-surface-viscous-stress.md)).

## What it does

The free-surface (volume-of-fluid) solver runs the turbulence models of
[LES, DES and SAS](les-des.md) and [Turbulence models](turbulence-models.md) on the water and the
air together:

* the model is solved with the water's kinematic viscosity and the volume flux relative to the
  interface; the eddy viscosity enters the momentum as `μ_t = ρ_mix ν_t`, with the mixture
  density `ρ_mix = α ρ_w + (1 − α) ρ_a`;
* **which models run**: the model the physics picks, whenever the free-surface solver takes it:
  k-ω SST, Spalart–Allmaras, the k-ε models, k-ω, LES, DES (DDES, IDDES) and SST-SAS. No extra
  switch. Laminar and inviscid physics run without a model. The Reynolds-stress, algebraic-stress,
  elliptic-blending and transition models are not taken (a case error with a fix).
  **Before this change case-driven free-surface runs were laminar whatever the physics said, so
  earlier results from Studio (the free-fall lifeboat, for one) were laminar**, even where Studio
  showed k-ω SST; run them again if the turbulence matters;
* the inlet turbulence (or the automatic intensity) sets the inflow values of the model; the
  walls take the physics' wall treatment (LES: resolved walls);
* QCR and Kato–Launder production are applied as in a single-phase run (the QCR stress is
  taken per unit volume with the mixture density).

## Low-dissipation convection

A scale-resolving run needs momentum convection with little numerical dissipation where the
turbulence is resolved, and a bounded one at the interface. The solver splits the scheme by cell:

* in a cell touching the interface (0.01 < α < 0.99) the free-surface solver's own bounded,
  upwind-biased scheme runs, as in a RANS run, so that the sharp density jump does not make
  oscillations (Ubbink 1997);
* elsewhere LES uses central differences, SAS bounded central differences, and DES blends central
  differences with linear upwind, `(1 − σ) central + σ upwind`, where σ is the DES blending
  function that is 0 in LES mode and 1 in the RANS layer (Travin et al. 2000; Strelets 2001).

Low-dissipation schemes with a separate treatment of the interface are the usual choice for
LES and DES of two-phase flow (Lubin et al. 2006; Christensen 2006; Liovic & Lakehal 2007).
The run's notes say that the scheme is on.

## Damping at the interface

A RANS model under a smooth, sheared interface makes turbulence in the interface cells, where
the velocity gradient is large and the density jumps. Damping keeps this down with an extra
source in the specific dissipation rate ω, like the one that fixes ω at a rough wall (Egorov
2004; Frederix et al. 2018):

```
S_ω = A_i Δn β ρ (B 6 μ / (β ρ Δn²))²,   A_i = 2 α |∇α|,   Δn = V^(1/3)
```

The solver applies it per phase in kinematic form, `S = 2 |∇α| Δn β [α ω_w² + (1 − α) ω_a²]`
with `ω_k = B 6 ν_k / (β Δn²)` and `β = 0.075`. It is **off by default**. It applies to k-ω SST,
to DES with SST under it, and to SST-SAS; not to Spalart–Allmaras and not to the k-ε models.

The factor B is 10 (the factor of Menter's near-wall ω) unless set; Fan & Anglart (2019) find
that 1 is the other usual value and that the best one depends on the mesh, so treat it as a
tuning constant to check on your own mesh. The advice rule below suggests the damping for a
fast, sheared flow under a surface.

## Time statistics

The *Time statistics* of the physics (LES, DES and SAS; see [LES, DES and SAS](les-des.md))
work in a free-surface run as well. The solver keeps, with Welford's running update (West
1979), the mean and RMS of the velocity, the mean pressure (in Pa) and the mean and RMS of the
water fraction. They are written as cell fields of the run, are saved in the checkpoint and
resume with it. The start is the one given, else two flow-through times along the first inlet,
else the start of the run. A laminar free-surface run can ask for statistics too.

## In the app and in the case

In Studio the physics panel shows, under *Turbulence* for a free-surface physics with a model
that has an ω equation: *Interface damping* and its *Damping factor B*. QCR and Kato–Launder
are no longer greyed out for the models that take them.

| Command | What it does |
|---|---|
| `free_surface_turbulence.set` | `physics`, then `interface_damping` (on or off) and `damping_factor` (B) |

The case file holds the block `free_surface_turbulence` of the physics (absent: no damping; an
`on` field from an earlier version is ignored); `interface_damping.factor` is an automatic value that can be reset.

| Rule | Severity | When |
|---|---|---|
| `physics.vof_turbulence_model` | error | the model is not one the free-surface solver takes (fix: choose k-ω SST, Spalart–Allmaras, a k-ε model, LES, DES or SST-SAS) |
| `physics.vof_synthetic_inflow` | warning | synthetic inflow turbulence is on, which the free-surface solver does not apply |
| `physics.vof_scale_resolving_mixture` | warning | a scale-resolving model with more than two fluids or a mixture the solver does not take |
| `physics.free_surface_turbulence_unused` | warning | the block is set, but the physics has no free surface (fix: remove it) |
| `physics.interface_damping_factor` | error | the factor B is not above zero (fix: 10) |
| `physics.interface_damping_unused` | warning | damping is on for a model it does not apply to (fix: switch it off) |
| `bp.vof_scale.courant` | advice | a scale-resolving free-surface run with a Courant limit above 1. Sources: Menter (2012); Strelets (2001); Ubbink (1997) |
| `bp.vof_damping.stratified` | advice | an SST-family model with an inlet of 1 m/s or more and damping off. Sources: Egorov (2004); Frederix et al. (2018); Fan & Anglart (2019) |

## On the GPU

A free-surface run with SST-DES, SST-DDES or SST-IDDES runs on the graphics card (the `gpu`
feature), with the low-dissipation convection above: the interface cells and their neighbours
keep the free-surface solver's own scheme, the rest of the flow takes the hybrid scheme with the model's
upwind weight. The closed sloshing box of the smoke tests agrees with the CPU to 1e-9 in the
velocity, pressure, volume fraction and flux in 64-bit numbers, and the tests show that the scheme is in
force (a CPU run without it differs by 1e-3). Large-eddy simulation, DES on Spalart–Allmaras,
SST-SAS, the damping at the interface and periodic faces stay on the CPU in a free-surface run: the
device refuses the case by name and the run goes on the CPU. The time statistics of a free-surface
run are gathered on the host (read the state back with `GpuTwoPhase::to_host`, then
`TwoPhase::add_statistics`).

The speed on a real graphics card (one RTX 4070 Ti, Direct3D 12 and Mesa's Dozen layer in WSL2, against the 32 threads of the same PC;
the cube-shaped tank of `gpu_twophase_bench --case tank3d --sst --des`, the mean of 5 steps after the first): at 97 336 cells
(46³) a step of SST-IDDES takes 1 950 ms on the CPU and 98 ms on the card in 64-bit numbers (20 times), 87 ms with the mixed-precision pressure
solve and 92 ms in 32-bit numbers; at 1 000 000 cells (100³) 3 945 ms against 428 ms (9.2 times), 358 ms mixed and 308 ms in 32-bit numbers. Plain SST
costs the same (1 955 and 4 085 ms on the CPU, 108 and 442 ms on the card): a DES adds nothing to the step that shows, and the pressure solve is 80 to 90 % of
it either way. The tank stays in RANS mode almost everywhere, so this is the cost of a step and not a test of the eddies. A step costs about 2 500
dispatches at 97 336 cells and 6 500 at a million. After the five steps the fields differ from the CPU's by 1.3e-4 (97 336 cells) and 9.4e-6 (1 000 000) in 64-bit numbers, the level of the linear
solvers' tolerances that plain SST has too (32-bit numbers: 1.3e-4 and 2.3e-4).

## Validation cases

Status *partial*. Each benchmark case below has a quick run on a closed-box test that passes (re-run 2026-12-17), but none of those benchmarks is built, so no published number has been compared for them. The references to compare against are in each README:
`vof-des-hydraulic-jump` (Murzyn & Chanson 2009), `vof-les-plunging-breaker` (Ting & Kirby
1995), `vof-des-surface-piercing-cylinder` (Chaplin & Teigen 2003) and
`vof-interface-damping-stratified` (Fabre, Masbernat & Suzanne 1987).

**`vof-dam-break-scale-resolving`** (Martin & Moyce 1952, Tables 2 and 6; status *partial*; `fv/tests/vof_dam_break_scale.rs`, quick tier 50 s, all eight runs 2 minutes) is the dam break of the laminar case `vof-dam-break` with SST-DES, SST-DDES, SST-IDDES, LES (WALE, Smagorinsky), SST-SAS and
SST-IDDES with interface damping (B = 10 and 10000) switched on, 16 cells per column width, one cell thick. The surge front is compared with the record as the laminar case does (time shifted to pass Z = 1.44 at T = 1.19): the largest error is 4.13 % without a model and 4.43 to 4.91 % with
one, the residual column height at the wall deviates by 0.022 to 0.035 of the initial height (0.035 without), the eddy viscosity in the water reaches 27 to 67 times the water's, the water volume is kept to 1e-14. The front moves by 0.3 to 0.8 points between the laminar run and any model: the test is
not sensitive to the model (a wrong eddy viscosity would pass), and the mesh has no third direction for an LES. It checks the coupling with the interface and the wall treatment against a measurement.

**`vof-standing-wave-viscous-decay`** (exact: Lamb 1932 art. 349, Chandrasekhar 1961 sec. 92, Prosperetti 1976, 1981; status *partial*) is built and run
(`fv/tests/vof_standing_wave_decay.rs`, quick tier 165 s). A standing wave of one tank width (a k = 0.1) on a liquid of ν = 0.01 m²/s under air, in a closed free-slip
tank, 32 cells per wavelength; the exact decay rate 0.66037 1/s and frequency 7.7195 rad/s are the root of the two-fluid viscous dispersion relation, solved in the test
and checked against Lamb's closed form (nine digits), the inviscid limit and mirror symmetry. Run with LES (WALE, Smagorinsky), SST-DDES, SST-IDDES, SST-SAS, SST-DDES with
interface damping (B = 10) and SA-DDES, the decay rate is within 0.04 % and the frequency within 0.001 % of the run without a model, the eddy viscosity stays below 2e-3 of ν, and the damping lowers it in the
interface cells from 7.4e-4 to 2e-8 of ν: the models do no harm to a laminar flow (and a model that is wrong in ν_t by 100 % would pass, as ν_t is a thousandth of ν). The run without a model, however,
misses the exact solution: decay rate −2.2 %, −36.6 %, −47.1 % and frequency +5.2 %, +1.0 %, −2.5 % at 16, 32, 64 cells per wavelength. The error grows with resolution: the VOF momentum
equation takes the viscous stress as ∇·(μ∇u) without ∇·(μ(∇u)ᵀ), which halves the normal stress that damps a potential flow at the interface of a viscous liquid (water and air are much less
sensitive). The option "Full viscous stress at the interface" (off by default; [free-surface-viscous-stress.md](free-surface-viscous-stress.md)) adds the omitted term from the faces across the interface:
decay rate +31.0 %, −2.2 %, −14.3 % (−9.2 % at 64 with the velocity-pressure coupling converged) and frequency +4.7 %, +0.17 %, −3.2 %. An explicit cell-centred form of the term, tried first, overshot (+28.9 % at 32 cells) because
it used the wide cell gradients across the jump of μ; the face form does not. The case is *partial*. The 64-cell run for a workstation is `cargo test --release -p fluidcraft-fv --test vof_standing_wave_decay full_64 -- --ignored --nocapture` (about 15 minutes).

## Limitations

* Interface damping covers the ω equation of SST only. Spalart–Allmaras and the k-ε models have
  no form of it yet.
* A scale-resolving run needs a fine mesh and a Courant number near 1; the free-surface solver's
  adaptive steps keep the Courant number as asked, which is what the advice rule checks.
* The synthetic inflow turbulence of single-phase LES is not applied; the inlet takes the
  RANS-style intensity and length. LES at an inlet with a free surface therefore needs a long
  enough run-in.
* Two fluids only for the scale-resolving models; a three-fluid run has not been
  checked (a warning says so).
* No wall functions for LES in the free-surface solver beyond the physics' wall treatment; the
  mesh must resolve the wall layer for wall-resolved LES.
* The effect of the damping factor is mesh-dependent and not calibrated.
* The free-surface momentum equation has no ∇·(μ(∇u)ᵀ) term unless "Full viscous stress at the interface" is switched on (and in rotating zones):
  without it the viscous decay of waves on a viscous liquid is wrong by tens of per cent (see the standing-wave case above and
  [the option's page](free-surface-viscous-stress.md): −37 % at 32 cells per wavelength off, −2 % on).

## Sources

* Christensen, E. D., "Large eddy simulation of spilling and plunging breakers", Coastal
  Engineering 53, 463–485, 2006.
* Egorov, Y., "Contribution to the validation of CFD for two-phase flows", ANSYS CFX
  validation report, 2004 (the damping source, as quoted by Fan & Anglart 2019; not read
  directly).
* Fan, W. and Anglart, H., "Progress in phenomenological modeling of turbulence damping around
  a two-phase interface", Fluids 4(3), 136, 2019.
* Frederix, E. M. A., Mathur, A., Dovizio, D., Geurts, B. J. and Komen, E. M. J.,
  "Reynolds-averaged modeling of turbulence damping near a large-scale interface in two-phase
  flow", Nuclear Engineering and Design 333, 122–130, 2018.
* Liovic, P. and Lakehal, D., "Multi-physics treatment in the vicinity of arbitrarily deformable
  gas-liquid interfaces", J. Comput. Phys. 222, 504–535, 2007; and "Interface-turbulence
  interactions in large-scale bubbling processes", Int. J. Heat Fluid Flow 28, 127–144, 2007.
* Lubin, P., Vincent, S., Abadie, S. and Caltagirone, J.-P., "Three-dimensional large eddy
  simulation of air entrainment under plunging breaking waves", Coastal Engineering 53,
  631–655, 2006.
* Menter, F. R., "Two-equation eddy-viscosity turbulence models for engineering applications",
  AIAA J. 32, 1598–1605, 1994.
* Menter, F. R., "Best practice: scale-resolving simulations in ANSYS CFD", ANSYS, 2012.
* Strelets, M., "Detached eddy simulation of massively separated flows", AIAA 2001-0879, 2001.
* Travin, A., Shur, M., Strelets, M. and Spalart, P. R., "Physical and numerical upgrades in the
  detached-eddy simulation of complex turbulent flows", in Advances in LES of Complex Flows,
  Kluwer, 239–254, 2002 (presented 2000).
* Ubbink, O., "Numerical prediction of two fluid systems with sharp interfaces", PhD thesis,
  Imperial College London, 1997.
* West, D. H. D., "Updating mean and variance estimates: an improved method", Commun. ACM 22,
  532–535, 1979.
