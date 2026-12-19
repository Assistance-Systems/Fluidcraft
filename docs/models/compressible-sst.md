<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# k-ω SST in the density-based solver

The density-based solver (supersonic and transonic flow of an ideal gas, shocks captured) runs
inviscid and laminar flow, and, with this model, turbulent flow: the compressible Navier–Stokes
equations with Menter's k-ω SST model (Menter, Kuntz & Langtry 2003), the model of the
supersonic flat-plate and bump cases of the NASA Turbulence Modeling Resource. Pick it under
**Flow** in the solver's panel (*k-ω SST (Navier–Stokes)*), or with `physics.set` and
`turbulence: k_omega_sst` on a case whose solver is `fv_density`.

## When to use it

| You have | Flow | Why |
|---|---|---|
| shocks and pressure forces on a body, no friction | *Inviscid* | no boundary layer to resolve |
| thin laminar boundary layers: nose regions, small or slow bodies, thin gas | *Laminar* | friction and wall heat flux where the layer has not turned turbulent |
| friction, wall heat flux, shock–boundary-layer interaction, separation on bodies at high Reynolds number | *k-ω SST* | the layers are turbulent from the leading edge, and the model takes separation |

The model is **wall-resolved**: there are no wall functions in this solver, so the first cell of
the wall mesh must sit at y⁺ of about 1 (at most 2). The automated mesh sizes its prism layers
for that whatever the physics' wall treatment says, and the advisor, the line at the end of the
run and the **Wall y+** field say what the run got. It has **no transition model**: the boundary
layers are turbulent from the leading edge, so a body with a long laminar run gets too much
friction (the laminar flow is the check for that).

## The model

Written from the equations of the NASA Turbulence Modeling Resource ("SST-2003", conservative
form) and with the constants and blending functions of the pressure-based solver's k-ω SST
(so the two agree where the density is constant):

```text
∂(ρk)/∂t + ∇·(ρ u k) = P − β* ρ ω k + ∇·[(μ + σ_k μ_t) ∇k]
∂(ρω)/∂t + ∇·(ρ u ω) = γ ρ S²  − β ρ ω² + ∇·[(μ + σ_ω μ_t) ∇ω] + 2 (1 − F1) ρ σ_ω2 /ω ∇k·∇ω
μ_t = ρ a1 k / max(a1 ω, F2 S),   P = min(μ_t (S² − ⅔ (∇·u)²), 10 β* ρ k ω)
```

The eddy viscosity adds to the viscosity in the stress, and c_p μ_t / Pr_t (turbulent Prandtl
number 0.9) to the heat conduction.

* ρk and ρω are two more variables of each cell, stepped with the flow by the same three-stage
  Runge–Kutta scheme, carried by the mass flux of the flow's Riemann solver with the value of
  the cell it comes from (first order, so they never go negative, shocks or not).
* The destruction terms are implicit in each stage and the production explicit, so the stiff
  values of ω next to a wall leave the time step to the flow. The time step also counts the eddy
  viscosity in its viscous limit.
* Next to a wall k is 0 and ω is held at Menter's 6 ν / (β₁ d²) (ν at the wall's temperature, d
  the distance of the cell centre), with 10 times that as the value on the wall face.
* The free stream and an inlet carry an intensity and a viscosity ratio (1 % and 10 unless you
  set them on the boundary, or in the physics' initial turbulence), as in the pressure-based
  solver; where gas comes in through such a boundary the turbulence comes with it, elsewhere it
  leaves with zero gradient.
* The ⅔ ρk terms of the stress and the energy, and the diffusion of k in the energy equation, are
  left out, as in the "m" variants of the Turbulence Modeling Resource: they are small while k
  stays small against the speed of sound squared. There is no compressibility correction (Sarkar,
  Wilcox), which the model's validation range (flat plates to Mach 5, the transonic bump) does not need.
* Scenes and reports get **Turbulent kinetic energy**, **Specific dissipation rate**,
  **Turbulent viscosity**, **Turbulent viscosity ratio**, **Wall distance** and, on the walls,
  **Wall y+**. A restart file carries ρk and ρω.

## What it is checked against

* The exact decay of k and ω with the sources only (a closed box, no flow): ω = ω₀/(1 + β ω₀ t),
  k = k₀ (1 + β ω₀ t)^(−β*/β), reached to 0.06 % in time and, in a uniform stream, along the
  stream (first order in the cell size, 3.3 % at 50 cells for four flow-through times, half of
  that at 100): `fluidcraft-fv`'s `compressible_sst` tests.

## Limits

* Wall-resolved only: no wall functions, so a coarse wall mesh is an error of the result, not a
  fall back (the advisor warns from y⁺ 2).
* No laminar–turbulent transition, no rough walls, no curvature correction, no QCR, no
  compressibility corrections.
* The turbulence variables are first order in space. The mean flow keeps its limiter.
* On the CPU only, for now.
