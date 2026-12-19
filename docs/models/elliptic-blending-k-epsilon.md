<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Elliptic-blending k-ε model (Billard & Laurence 2012)

The two-layer k-ε models of FluidCraft (realizable, standard, RNG) treat the layer next to a
wall with a one-equation model and a prescribed length scale: robust on any near-wall mesh,
but blind to how the wall damps the turbulence across it. The **elliptic-blending k-ε** model
of Billard & Laurence (2012) is resolved to the wall instead, without damping functions. Two
equations join k and ε:

* the reduced wall-normal stress φ = v²/k, the share of the turbulence in the fluctuations
  across the nearest wall, which the wall blocks: it gives the eddy viscosity C_μ φ k T its
  near-wall decay;
* the elliptic blending coefficient α, from an elliptic (Helmholtz) equation, 0 on walls and 1
  a few turbulent length scales away, which switches the φ equation between its near-wall and
  its free-flow forms (the elliptic blending of Manceau & Hanjalić 2002, after Durbin's
  elliptic relaxation).

Billard & Laurence made it a robust member of the v²-f family and applied it to near-wall,
separated and buoyant flows, heat transfer included. It runs on the pressure-based
finite-volume solver, steady or transient, with one fluid, and needs the first cell at y+ of
about 1 everywhere: it has no wall law.

STAR-CCM+ calls it *Elliptic Blending K-Epsilon* (with its *Low y+ Wall Treatment*). Fluent
has no elliptic-blending model; its nearest is the v²-f model, a separately licensed add-on.
Hover the model in Studio's list for the same names.

## When to use it

| You have | Model | Why |
|---|---|---|
| heat transfer at walls, separated or buoyant flow along walls, on a mesh with y+ ≈ 1 | **elliptic-blending k-ε** | the wall's blocking of the turbulence comes from the model's equations, not from a prescribed near-wall length scale |
| a coarse near-wall mesh (y+ above 5), or a mesh whose y+ varies a lot | realizable k-ε (two-layer) or k-ω SST with all y+ | the elliptic-blending model has no wall law |
| rough walls | k-ω SST | the model has no rough-wall form (see *Checks*) |
| external aerodynamics of long bodies (boundary layers beyond Re_θ of about 5000) | k-ω SST | in FluidCraft's checks the model's skin friction rises above the measurements with the Reynolds number (see *Validation*) |
| laminar-to-turbulent transition | a transition model | the model is fully turbulent; with a quiet free stream it shows an apparent transition of its own |

## The model

With S = √(2 S_ij S_ij) the strain-rate magnitude, P = ν_t S² the production, n = ∇α/|∇α|
the direction away from the nearest wall:

```text
∂k/∂t + ∇·(u k) = ∇·[(ν/2 + ν_t/σ_k) ∇k] + P − ε − E
∂ε/∂t + ∇·(u ε) = ∇·[(ν/2 + ν_t/σ_ε) ∇ε] + (C_ε1 P − C_ε2 ε) / T
∂φ/∂t + ∇·(u φ) = ∇·[(ν/2 + ν_t/σ_φ) ∇φ] − (φ/k) P + (1 − α³) f_w + α³ f_h
              α − ∇·(L² ∇α) = 1

f_w = −φ ε / (2k)                                   near-wall redistribution
f_h = −(C1 − 1 + C2 P/ε) (φ − 2/3) / T              return to isotropy, isotropization of production
E   = 2 C_k (1 − α)³ ν ν_t (k/ε) |(n·∇)(2 S n)|²    second derivative of the mean velocity
ν_t = C_μ φ k min(T, C_lim / (√3 C_μ φ S))
T   = √((k/ε)² + C_T² ν/ε),   L = C_L √(k³/ε² + C_η² √(ν³/ε))
```

C_μ = 0.22, C_ε1 = 1.44, C_ε2 = 1.83, C1 = 1.7, C2 = 0.9, C_k = 2.3, C_L = 0.164, C_η = 75,
C_T = 4, C_lim = 1, σ_k = 1, σ_ε = 1.5, σ_φ = 1.

* T and L are the turbulence's time and length scales, bounded below by Kolmogorov's where
  k → 0 at the wall. The eddy viscosity's time scale is limited where the strain is large
  (Durbin 1996), so that a stagnation point does not over-produce k.
* ε is the homogeneous part of the dissipation, ε − (ν/2) ∇²k: hence the halved molecular
  diffusion of k, which the model gives ε and φ too. Away from walls it is the dissipation.
* (n·∇)(2 S n) is ∂²U/∂y² in a boundary layer. E is a sink of k in the buffer layer, where
  (1 − α)³ is not yet 0: it slows the growth of the turbulence there, as the second derivative
  of the mean velocity does in Jones & Launder's (1972) model.
* In the log layer α = 1 and P = ε, and the φ equation gives φ = (2/3)(C1 + C2 − 1)/(C1 + C2)
  = 0.41: C_μ φ = 0.090, the C_μ of the standard model, and κ² = σ_ε (C_ε2 − C_ε1) √(C_μ φ)
  gives κ = 0.42.

**Walls.** k = 0, φ = 0, α = 0, and on each wall face ε = ν k_P / y_P² from the wall cell's k
at its distance y_P (k = a y² next to a wall makes the homogeneous dissipation's wall value
(ν/2) ∂²k/∂y² = ν a). The model always runs with the low-y+ wall treatment: a case that asks
for another is switched to low y+ with a note.

**Inflow and start.** φ = 2/3 (isotropic turbulence); ε from the inflow's k and ω such that
the model's eddy viscosity C_μ φ k T is k/ω, the viscosity ratio the inlet asks for.

**Numerics.** Each update solves α (conjugate gradients, with the length scale of the last
fields), then k, ε and φ with bounded convection and implicit sinks, then ν_t. φ is kept
below 2 (v² ≤ 2k).

### Where the sources differ

Billard & Laurence's paper was not at hand; the equations come from the STAR-CCM+ theory
guide's *Elliptic Blending K-Epsilon* page and from Tunstall, Laurence, Prosser & Skillen
(2014), who state the model as Billard & Laurence's group runs it. Where they differ:

* **E.** Billard & Laurence's abstract says the second derivative of the mean velocity "is
  reintroduced as an extra sink term"; the STAR-CCM+ guide says E "was moved from the k
  equation to the ε equation for stability" and writes it there as C_k (1 − α)³ ν ν_t (k/ε)
  [∇·(2 S n n)]²/T_e; Tunstall et al. write 2 C_k (1 − α)³ ν ν_t (k/ε) (∂²u_i/∂x_j∂x_k)² in the
  ε equation. FluidCraft makes E the sink of k with Tunstall et al.'s 2 C_k. In a fully
  developed channel at Re_τ = 395 (the test's one-column channel, checked against a second,
  independent 1-D solver) the ε-equation placements give a skin friction 30–50 % above Dean's
  correlation and a log-law intercept of 1.3–2.5; the sink of k gives 1 % and 5.0.
* **T in the ε equation.** The bounded T, as Billard & Laurence and the elliptic relaxation
  models before them; the STAR-CCM+ guide writes k/ε there, which makes the sink ε²/k
  singular where k → 0 at the wall.
* **C_ε2.** Billard & Laurence lower C_ε2 towards 1 where the turbulent transport of k is
  large against ε (C_ε2* = C_ε2 + α³ (1 − C_ε2) tanh(|∇·(ν_t/σ_k ∇k)/ε|^(3/2)), STAR-CCM+'s
  optional free-stream modification), to stop the length scale growing where there is no
  production. FluidCraft does not: C_ε2* = C_ε2. In the channel at Re_τ = 2000 it would lower
  C_f by about 1.4 %.
* **Cross-diffusion.** The φ equation has no term (2/k)(ν_t/σ_k) ∇k·∇φ, as STAR-CCM+ drops it
  for robustness.
* **Curvature.** The term (2 S n)(∇·n) of ∇·(2 S n n), zero at plane walls, is dropped.
* **Wall treatment.** STAR-CCM+ also offers an all-y+ wall treatment for the model; FluidCraft
  does not.

## Setting it up in Studio

Select the physics or its *Turbulence* node and pick *Elliptic-blending k-ε* in *Turbulence*.
*Wall treatment* is *Low y+* (the others are greyed out with the reason); mesh with a first
prism layer at y+ of about 1. Give the inlet a turbulence intensity and an eddy-viscosity
ratio of about 10 (see *Checks*).

## Commands and case file

```json
{"command": "physics.set", "name": "Fluid", "turbulence": "elliptic_blending_k_epsilon"}
```

Studio, the command line and the MCP server use the same command. In the case file:

```toml
[[setup.physics]]
name = "Fluid"
turbulence = "elliptic_blending_k_epsilon"
wall_treatment = "low_y_plus"
```

The legacy solver setting takes it as `RansModel::EllipticBlendingKEpsilon`. The variables
(residuals) are k, epsilon, phi and elliptic_blending.

## Results

* Fields: *Turbulent kinetic energy*, *Turbulent dissipation rate*, *Reduced wall-normal
  stress* (φ = v²/k: 0 on walls, about 0.4 in the log layer, 2/3 in isotropic turbulence),
  *Elliptic blending factor* (α: 0 on walls, 1 away from them; it shows how far the walls'
  influence reaches), *Turbulent viscosity*.
* The run's name says the model and its source ("Elliptic-blending k-ε (Billard & Laurence
  2012)").

## Checks

| Rule | Severity | When |
|---|---|---|
| (generic) | | the wall treatment is set to low y+ whatever the case asks, with a note; the mesh aims at y+ 1; after a run `bp.mesh.wall_y_plus` warns when more than a tenth of the wall is above y+ 2, with the hint to thin the first prism layer or use k-ω SST with all y+ (not the all-y+ fix it offers other models) |
| `bp.physics.ebke_rough_wall` | advice (warning) | rough walls in a physics with the model: its near-wall turbulence stays that of a smooth wall (fix: k-ω SST). Sources: Billard & Laurence (2012); Knopp, Eisfeld & Calvo (2009); Aupoix & Spalart (2003) |
| `bp.boundary.ebke_free_stream` | advice (warning) | the inlet's eddy-viscosity ratio is below 1: the boundary layers can stay laminar far downstream (fix: a ratio of 10). Sources: Rumsey (2007); Spalart & Rumsey (2007); Billard & Laurence (2012) |

## Validation

| Case | What | Status |
|---|---|---|
| [fv-channel-ebke](../../validation/fv-channel-ebke/README.md) | fully developed channel flow at Re_τ 395 and 590 against the DNS of Moser, Kim & Mansour (1999) | not validated; the one-column test: C_f +0.9 % and +2.4 % against Dean's correlation, log-law intercept 5.00 and 4.78 (5.2) |
| [fv-flat-plate-ebke](../../validation/fv-flat-plate-ebke/README.md) | the NASA TMR zero-pressure-gradient flat plate | not validated; with 1 % free-stream turbulence C_f at x = 0.97 is 19.5 % above TMR's SST on the (12 + 40) × 50 test mesh, 18.7 % on (16 + 60) × 60 |

The skin friction of the one-column channel against Dean's correlation, and the intercept B
of u⁺ = ln(y⁺)/0.41 + B over 50 ≤ y⁺ ≤ 0.3 Re_τ (columns of 70 to 160 cells from y⁺ 0.5):

| Re_τ | 180 | 395 | 590 | 1000 | 2000 | 5200 |
|---|---|---|---|---|---|---|
| C_f against Dean | −1.1 % | +0.9 % | +2.4 % | +4.7 % | +8.6 % | +15.5 % |
| B | (no log layer) | 5.00 | 4.78 | 4.54 | 4.30 | 4.08 |

The tests (`--profile fast`):

* `cargo test --profile fast -p fluidcraft-fv --lib ebke` — the time and length scales, the
  eddy viscosity and its limit, the inflow's ε, the log-layer C_μ and κ, and the blending
  coefficient against the exact solution of its equation;
* `cargo test --profile fast -p fluidcraft-fv --test ebke` — the channels at Re_τ 395 and 590
  (seconds; `EBKE_PRINT=1` prints the profiles, `EBKE_CHANNEL=re_tau,ny,first_y_plus` runs
  another) and the TMR plate (about 20 s; `EBKE_PLATE=nx_up,nx,ny`,
  `EBKE_TMR_FREESTREAM=1`);
* `cargo test --profile fast -p fluidcraft-fv --test models_from_a_case` — the model built
  from a case (`elliptic_blending_k_epsilon`) through the solver contract, with its fields, and
  the same run whatever wall treatment the physics asks for;
* `cargo test --profile fast -p fluidcraft-fv --test turbulence_unchanged` — the models that
  were there before give the same results bit for bit;
* `cargo test --profile fast -p fluidcraft-advisor elliptic_blending` — the advice.

## Limitations

* **Skin friction at high Reynolds numbers.** The channel's C_f rises above Dean's correlation
  with Re_τ (table above) and the log-law intercept falls; on the TMR plate at Re_x = 5·10⁶
  C_f is 19 % above SST. An independent one-dimensional solver of the same equations gives
  the same numbers (Re_τ 395: +0.7 %, B 5.02; 2000: +8.7 %, B 4.29), so the trend belongs to
  the equations as FluidCraft reads them, not to the discretisation: k and ν_t next to the
  wall grow with Re_τ (at y⁺ = 15, ν_t/ν is 2.35 at Re_τ 395, 2.80 at 2000 and 2.89 at 5200),
  probably through the turbulent diffusion of k from the longer log layer, and the buffer
  layer thins. Moving E into the ε equation (C_f +32 % at Re_τ 395, +35 % at 2000), or adding a near-wall
  C_ε1 (1 + 0.1 (1 − α³) P/ε) to the sink of k (−18 % and −8 %), moves the level far more
  than it changes the trend. The paper's own tests were not at hand to compare (see *Where the
  sources differ*).
* **No wall law**: y+ ≈ 1 everywhere, no all-y+ treatment.
* **No rough walls**: the wall shear takes the rough law, the turbulence stays that of a smooth
  wall.
* **Apparent transition** with a quiet free stream: on the TMR plate the boundary layer stays
  laminar over the whole plate at TMR's free stream for the k-ω models (ν_t/ν = 0.009), and is
  laminar to Re_x ≈ 3·10⁵ with 1 % at ν_t/ν = 10.
* **Not in FluidCraft**: the C_ε2* correction, buoyancy production in the ε equation, the
  compressibility term, QCR and the curvature correction for this model, the elliptic-blending
  lag model (STAR-CCM+'s *Elliptic Blending Lag*).

## Sources

* F. Billard & D. Laurence (2012), A robust k–ε–v²/k elliptic blending turbulence model
  applied to near-wall, separated and buoyant flows, Int. J. Heat Fluid Flow 33, 45–58.
* R. Manceau & K. Hanjalić (2002), Elliptic blending model: a new near-wall Reynolds-stress
  turbulence closure, Phys. Fluids 14(2), 744–754.
* P. A. Durbin (1991), Near-wall turbulence closure modeling without "damping functions",
  Theor. Comput. Fluid Dyn. 3, 1–13.
* P. A. Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow 17, 89–90.
* D. R. Laurence, J. C. Uribe & S. V. Utyuzhnikov (2004), A robust formulation of the v2–f
  model, Flow Turbul. Combust. 73, 169–185.
* W. P. Jones & B. E. Launder (1972), The prediction of laminarization with a two-equation
  model of turbulence, Int. J. Heat Mass Transfer 15, 301–314.
* R. Tunstall, D. Laurence, R. Prosser & A. Skillen (2014), RANS studies of a T-junction: a
  comparison of turbulence models on low y+ meshes, 10th International ERCOFTAC Symposium on
  Engineering Turbulence Modelling and Measurements (ETMM10), Marbella.
* Simcenter STAR-CCM+ User Guide, theory: Elliptic Blending K-Epsilon model.
* R. D. Moser, J. Kim & N. N. Mansour (1999), Direct numerical simulation of turbulent channel
  flow up to Re_τ = 590, Phys. Fluids 11(4), 943–945.
* R. B. Dean (1978), Reynolds number dependence of skin friction and other bulk flow variables
  in two-dimensional rectangular duct flow, J. Fluids Eng. 100, 215–223.
* S. B. Pope (2000), Turbulent Flows, Cambridge University Press, §7.1.
* C. L. Rumsey (2007), Apparent transition behavior of widely-used turbulence models, Int. J.
  Heat Fluid Flow 28(6), 1460–1471.
* NASA Langley Turbulence Modeling Resource, 2D zero pressure gradient flat plate.
