<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# γ-Reθ transition model (Langtry & Menter 2009)

Boundary layers start laminar at the front of a body and turn turbulent some way along it. A
fully turbulent model (k-ω SST, Spalart–Allmaras) puts turbulent friction everywhere and so
over-predicts the drag of bodies with long laminar runs and misplaces separation where a
laminar layer separates. FluidCraft has two transition models on k-ω SST:

* **k-ω SST + γ transition**: Menter's one-equation γ model (Menter, Smirnov, Liu & Avancha
  2015), FluidCraft's default transition model.
* **k-ω SST + γ-Reθ transition**: the four-equation γ-Reθ model of Langtry & Menter (2009),
  this page. It is the "transition SST" model of the commercial codes and the model most
  transition studies of turbomachinery blades, wind-turbine and glider airfoils were made
  with. Two equations join k and ω: the intermittency γ, which switches the production of
  turbulence on where the boundary layer turns turbulent, and the transported onset Reynolds
  number R̃e_θt, which carries the free stream's empirical onset correlation into the boundary
  layers.

It runs on the pressure-based finite-volume solver, steady or transient, with one fluid.

## When to use it

| You have | Model | Why |
|---|---|---|
| transition from free-stream turbulence (bypass), natural transition at low turbulence, laminar separation bubbles, on a body in a fixed frame | **γ-Reθ** or **γ** | both predict where the boundary layers turn turbulent; γ-Reθ is the published reference many results were made with, γ is one equation cheaper |
| rotating zones, moving bodies, anything solved in a frame that moves | **γ** | γ-Reθ's correlations take the local flow speed and are not Galilean invariant (Menter et al. 2015) |
| crossflow transition on swept wings, spinning bodies | neither (see *Limitations*) | |
| boundary layers that turn turbulent near the leading edge, as on a building in a wind profile (the wind near the ground brings turbulence of its own: 11 % over open land) | **k-ω SST** | the transition model gives the same answer at more cost and needs y+ ≈ 1 |

Both transition models need the boundary layers resolved: the first cell at y+ of about 1
(at most 2) and, so that the laminar layer is seen, a mesh that is not much coarser along the
wall than the boundary layer is thick where transition happens.

STAR-CCM+ calls it *Gamma ReTheta Transition* (with *SST K-Omega*), Fluent *Transition SST* (4
equations, under *Viscous Model*), CFX *Gamma Theta* transition with SST. Hover the model in
Studio's list for the same names.

## The model

With S and Ω the strain-rate and vorticity magnitudes, U the local speed, y the wall distance,
R_T = k/(ν ω) the eddy-viscosity ratio and Re_V = y² S/ν the vorticity Reynolds number (its
maximum across a Blasius layer is 2.193 Re_θ):

```text
∂γ/∂t + ∇·(u γ) = P_γ − E_γ + ∇·[(ν + ν_t/σ_f) ∇γ]
P_γ = F_length c_a1 S √(γ F_onset) (1 − c_e1 γ),     E_γ = c_a2 Ω γ F_turb (c_e2 γ − 1)
∂R̃e_θt/∂t + ∇·(u R̃e_θt) = P_θt + ∇·[σ_θt (ν + ν_t) ∇R̃e_θt]
P_θt = c_θt / t (Re_θt − R̃e_θt) (1 − F_θt),          t = 500 ν / U²
```

Onset and transition length:

```text
F_onset1 = Re_V / (2.193 Re_θc),   F_onset2 = min(max(F_onset1, F_onset1⁴), 2)
F_onset3 = max(1 − (R_T/2.5)³, 0),  F_onset = max(F_onset2 − F_onset3, 0)
F_turb = exp(−(R_T/4)⁴)
F_length = F_length,1(R̃e_θt) (1 − F_sublayer) + 40 F_sublayer,   F_sublayer = exp(−(Re_ω/200)²)
F_θt = min(max(F_wake exp(−(y/δ)⁴), 1 − ((c_e2 γ − 1)/(c_e2 − 1))²), 1)
δ = 375 Ω ν R̃e_θt y / U²,   F_wake = exp(−(Re_ω/10⁵)²),   Re_ω = ω y² / ν
```

Re_θc (where the intermittency starts to grow) and F_length,1 are the polynomial correlations
of the 2009 paper in R̃e_θt (for R̃e_θt ≤ 1870, Re_θc = R̃e_θt − (3.96035 − 0.0120656 R̃e_θt +
8.68230e-4 R̃e_θt² − 6.96506e-7 R̃e_θt³ + 1.74105e-10 R̃e_θt⁴), above it R̃e_θt − (593.11 +
0.482 (R̃e_θt − 1870)); F_length,1 has four pieces between 39.8 at low R̃e_θt and 0.3188
above 1200).

Outside boundary layers (F_θt = 0) R̃e_θt relaxes to the free-stream correlation of the
turbulence intensity Tu (%) and the pressure-gradient parameter λ_θ:

```text
Re_θt = (1173.51 − 589.428 Tu + 0.2196/Tu²) F(λ_θ)   for Tu ≤ 1.3
Re_θt = 331.50 (Tu − 0.5658)^(−0.671) F(λ_θ)          for Tu > 1.3
F(λ_θ) = 1 + (12.986 λ_θ + 123.66 λ_θ² + 405.689 λ_θ³) exp(−(Tu/1.5)^1.5)   for λ_θ ≤ 0
F(λ_θ) = 1 + 0.275 (1 − exp(−35 λ_θ)) exp(−Tu/0.5)                         for λ_θ > 0
Tu = 100 √(2k/3) / U,   λ_θ = θ² / ν dU/ds,   θ = Re_θt ν / U,   dU/ds = u_i u_j ∂u_i/∂x_j / U²
```

limited to Tu ≥ 0.027, −0.1 ≤ λ_θ ≤ 0.1 and Re_θt ≥ 20; λ_θ depends on Re_θt, so the
correlation is solved for it in every cell (bisection). Inside boundary layers (F_θt = 1) the
free stream's value is carried in unchanged: the model needs no boundary-layer edge.

Laminar separation bubbles turn turbulent faster than the γ equation allows: where Re_V
exceeds the critical value by far, the separation-induced intermittency

```text
γ_sep = min(s1 max(0, Re_V/(3.235 Re_θc) − 1) F_reattach, 2) F_θt,   F_reattach = exp(−(R_T/20)⁴)
γ_eff = max(γ, γ_sep)
```

may exceed 1 and makes the bubble reattach. SST's k equation becomes

```text
∂k/∂t + ∇·(u k) = γ_eff P_k − min(max(γ_eff, 0.1), 1) β* k ω + ∇·[(ν + σ_k ν_t) ∇k]
```

with SST's own limited production P_k = min(ν_t S², 10 β* k ω); the ω equation is unchanged
and SST's blending function is F1 = max(F1, exp(−(y √k/(120 ν))⁸)), so that a laminar boundary
layer stays in the k-ω branch. Constants: c_a1 = 2, c_e1 = 1, c_a2 = 0.06, c_e2 = 50,
c_θt = 0.03, s1 = 2, σ_f = 1, σ_θt = 2.

**Boundary conditions.** Walls and outlets: zero normal gradient of γ and R̃e_θt. Inlets:
γ = 1, and R̃e_θt from the correlation at each inlet face's turbulence intensity (from its k
and speed, λ_θ = 0), so it follows the inlet you set.

**The free stream decays.** Between the inlet and the body nothing produces turbulence, and
k-ω SST lets it decay: k/k_in = (1 + β ω_in t)^(−β*/β) after a time t = L/U (β = 0.0828,
β* = 0.09; Spalart & Rumsey 2007). The model takes the onset from the intensity *at the body*,
so set the inlet's intensity and eddy-viscosity ratio for the intensity you want there: the
intensity left after a free length L is Tu/Tu_in = (1 + 1.5 β Tu_in² Re_L / r)^(−β*/(2β))
with Re_L = U L/ν and r = ν_t/ν. Langtry & Menter set their inlets this way for the ERCOFTAC
plates; the advisor checks it (`bp.boundary.transition_inlet_decay`) and offers the ratio that
keeps 90 %.

**Numerics (FluidCraft's choices).** The γ and R̃e_θt equations are solved after the flow and
before k, each once per iteration with the turbulence under-relaxation and the bounded TVD
convection of the other turbulence equations. The sources are split so that gains are explicit
and losses implicit in the cell value (P_γ = A √γ (1 − γ): A √γ explicit, A √γ γ implicit;
E_γ = B γ (c_e2 γ − 1): B γ explicit, c_e2 B γ γ implicit; P_θt implicit in R̃e_θt); γ is kept
in [0, 1] and R̃e_θt at 20 or more. R̃e_θt starts from the inlets' mean value (or the local
correlation without an inlet); a restart keeps the saved field.

## Setting it up in Studio

Select the physics or its *Turbulence* node and pick *k-ω SST + γ-Reθ transition* in
*Turbulence*. *Wall treatment* stays *All y+* or *Low y+* (wall functions are not offered: the
model resolves the laminar boundary layer); mesh with a first prism layer at y+ of about 1.
Give the inlet the turbulence intensity and eddy-viscosity ratio that reach the body (see
above). The curvature correction and QCR apply as to k-ω SST.

## Commands and case file

```json
{"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_sst_gamma_re_theta", "wall_treatment": "low_y_plus"}
```

Studio, the command line and the MCP server use the same command. In the case file:

```toml
[[setup.physics]]
name = "Fluid"
turbulence = "k_omega_sst_gamma_re_theta"
wall_treatment = "low_y_plus"     # or "all_y_plus"
```

The legacy solver setting takes it as `RansModel::KOmegaSstGammaReTheta`. The variables
(residuals) are k, omega, intermittency and re_theta_t.

## Results

* Fields: *Turbulent kinetic energy*, *Specific dissipation rate*, *Turbulent dissipation
  rate*, *Intermittency* (γ), *Transition onset Reynolds number* (R̃e_θt), *Effective
  intermittency* (γ_eff, above 1 in laminar separation bubbles), *Turbulent viscosity*. On a
  wall, low intermittency next to it marks the laminar boundary layer.
* The run's name says the model and its source ("k-ω SST with γ-Re_θ transition (Langtry &
  Menter 2009)").

## Checks

| Rule | Severity | When |
|---|---|---|
| (generic transition checks) | | wall functions are not offered with a transition model and a case that has them is switched to all y+; the mesh aims at y+ 1; after a run `bp.mesh.wall_y_plus` says where the wall is above y+ 2 |
| `bp.boundary.transition_inlet_decay` | advice (warning) | less than 80 % of the inlet's turbulence intensity reaches the body (fix: the eddy-viscosity ratio that keeps 90 %, at most 100). Sources: Langtry & Menter (2009); Spalart & Rumsey (2007) |
| `bp.physics.transition_moving_frame` | advice (warning) | a rotating zone of the physics or a moving body: the model is not Galilean invariant (fix: the γ model). Sources: Menter, Smirnov, Liu & Avancha (2015); Langtry & Menter (2009) |

## Validation

| Case | What | Status |
|---|---|---|
| [fv-t3a-gamma-retheta](../../validation/fv-t3a-gamma-retheta/README.md) | ERCOFTAC T3A, 3 % free-stream turbulence: bypass transition (Roach & Brierley 1992) | not validated; on the 30 × 30 test mesh transition starts at Re_x 1.34e5 (measured 1.35e5) and ends at 2.94e5 (2.74e5) |
| [fv-t3b-gamma-retheta](../../validation/fv-t3b-gamma-retheta/README.md) | ERCOFTAC T3B, 6 % free-stream turbulence | not validated; on the 24 × 24 test mesh the boundary layer reaches 90 % of the turbulent friction at Re_x 1.0e5 (measured 1.25e5), but its "laminar" part is 35–80 % above Blasius |
| [fv-nlf0416-gamma-retheta](../../validation/fv-nlf0416-gamma-retheta/README.md) | the NLF(1)-0416 airfoil at Re 4 million, α −4° to 8° (Somers 1981, NASA TP-1861; case 2 of the 1st AIAA Transition Modeling and Prediction Workshop): transition locations, lift and drag | skeleton; needs an airfoil grid family, the measurements still to be digitised; the quick tier runs the model from a case |

The tests (`--profile fast`, seconds each):

* `cargo test --profile fast -p fluidcraft-fv --lib gamma_re_theta` — the correlations, Re_θc,
  F_length and the onset and separation functions against the formulas of the 2009 paper, and
  the pressure-gradient equilibrium;
* `cargo test --profile fast -p fluidcraft-fv --test gamma_re_theta` — T3A and T3B on small
  plate meshes (`T3_MESH=nx,ny`, `T3_ITERATIONS=n`, `T3_PRINT=1` and `T3_PROFILE=x1,x2` for
  studies);
* `cargo test --profile fast -p fluidcraft-fv --test models_from_a_case` — the model built
  from a case (`k_omega_sst_gamma_re_theta`) through the solver contract, with its fields;
* `cargo test --profile fast -p fluidcraft-fv --test turbulence_unchanged` — the models that
  were there before give the same results bit for bit;
* `cargo test --profile fast -p fluidcraft-advisor transition` — the advice.

## Limitations

* **T3B and other very turbulent free streams.** At 6 % turbulence the onset correlation puts
  Re_θc near 95, about Re_x 2·10⁴, and the outer part of the young boundary layer carries the
  free stream's eddy viscosity (ν_t/ν near 100 there): on the test meshes the skin friction
  rises above Blasius from the leading edge, where the experiment stays near it to Re_x 5·10⁴.
  Finer meshes do the same; T3A (3 %) is close to the measurements.
* **Crossflow transition** (swept wings, spinning bodies) is not in the model; Langtry et al.
  (2015) extend it with a crossflow source, which FluidCraft does not have.
* **Roughness-induced transition** is not modelled: rough walls get the turbulent rough law.
* **Not Galilean invariant**: rotating zones and moving bodies (above).
* **Compressible flow**: the density-based solver runs inviscid, laminar and plain k-ω SST flow; it has no transition model.
* The correlations are those of the 2009 paper as the NASA Turbulence Modeling Resource's model
  page (SST-2003-LM2009) restates them; the variants other codes ship (other F_length or Re_θc
  fits, the 2015 crossflow and roughness extensions) are not.

## Sources

* R. B. Langtry & F. R. Menter (2009), Correlation-based transition modeling for unstructured
  parallelized computational fluid dynamics codes, AIAA J. 47(12), 2894–2906.
* F. R. Menter, R. B. Langtry, S. R. Likki, Y. B. Suzen, P. G. Huang & S. Völker (2006), A
  correlation-based transition model using local variables — Part I: model formulation,
  J. Turbomach. 128(3), 413–422.
* NASA Langley Turbulence Modeling Resource, "The Langtry-Menter 4-equation Transitional SST
  Model" (model page).
* P. R. Spalart & C. L. Rumsey (2007), Effective inflow conditions for turbulence models in
  aerodynamic calculations, AIAA J. 45(10), 2544–2553.
* F. R. Menter, P. E. Smirnov, T. Liu & R. Avancha (2015), A one-equation local
  correlation-based transition model, Flow Turbul. Combust. 95, 583–619.
* R. B. Langtry, K. Sengupta, D. T. Yeh & A. J. Dorman (2015), Extending the γ-Re_θt local
  correlation based transition model for crossflow effects, AIAA 2015-2474.
* P. E. Roach & D. H. Brierley (1992), The influence of a turbulent free-stream on zero
  pressure gradient transitional boundary layer development, Part I: test cases T3A and T3B,
  in Numerical Simulation of Unsteady Flows and Transition to Turbulence, Cambridge University
  Press (ERCOFTAC Classic Collection, case 020).
* D. M. Somers (1981), Design and experimental results for a natural-laminar-flow airfoil for
  general aviation applications, NASA TP-1861; 1st AIAA Transition Modeling and Prediction
  Workshop, description of test cases, rev. 1.2 (2020), case 2 (the airfoil skeleton).
