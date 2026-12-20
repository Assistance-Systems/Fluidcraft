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

The numbers are in [VALIDATION.md](../../VALIDATION.md); `cargo xtask validate <id>` runs the cases.

* **Exact decay of k and ω** with the sources only (`ns-sst-decay-exact`, verified): ω = ω₀/(1 + β₂ ω₀ t),
  k = k₀ (1 + β₂ ω₀ t)^(−β*/β₂). In a closed box the error is 0.12 % at Courant 0.8 and half of that at 0.4
  (first order in the time step); along a stream through a channel it is the first-order upwind transport of the model:
  the worst error of k and ω is 6.3 % and 5.9 % at 20 cells and 4.0 % and 3.7 % at 40, also when the stream is a case
  with an inlet's intensity and viscosity ratio.
* **Skin friction on supersonic flat plates** (`ns-sst-flat-plate-2dzph`, validated since 2026-12-19): the NASA
  Turbulence Modeling Resource's case 2DZPH at Mach 2 and 5, with the wall at 1.7, 2.7 and 5.5 times the free stream's
  temperature, against van Driest II and the Resource's CFL3D with SST-Vm. With the first cell at y⁺ about 1 the friction
  is within 0.7 % of CFL3D's at every station of every plate (mean +0.3, −0.2 and −0.1 %), the same with a first cell a
  quarter as high, and the u⁺ profile within 1 % of it. Before 2026-12-19 the friction was 4.7 to 5.2 % below CFL3D's
  with the first cell at y⁺ about 1 (1.8 % with the finer wall) and u⁺ 3 to 4 % high; the offset did not change with the
  Mach number or the wall temperature, so it was not the compressible part. The cause was shared with the
  pressure-based solver's SST: the production and destruction of ω were taken at the cell centre, not as the mean over
  the cell (VALIDATION.md, k-ω SST flat plate).
* **A case on the solver contract** (`ns-sst-case-coupling`, partial): a Mach 2 plate case with k-ω SST gives 3.8
  times the friction of the laminar flow on the same mesh, the wall y⁺ on the plate and the turbulence fields, and a
  restart that goes on bit for bit. No published value: it checks the wiring.
* **The transient solver the model runs on** (`euler-sod-transient-case`, verified): Sod's shock tube through the case
  solver, density L1 error 0.0052, the plateaus within 0.02 %, mass conserved to 4·10⁻¹⁵, restart bit for bit.

## On the GPU

The whole density-based solver runs on the GPU, not only this model: the steady iterations and the transient steps of
inviscid, laminar and k-ω SST flow, the four flux schemes with their shock switch, the walls (slip, no-slip, held
temperature or heat flux, moving), the free-stream, outflow and total-pressure boundaries, ρk and ρω, and the time step
(the device finds its own stable step). **Run on** works as for the pressure-based solver: *Auto* takes the GPU from 50 000
cells and the CPU below, *GPU* and *CPU* decide for you (`value.set` field `device`); a case the GPU cannot take runs on
the CPU, and the run says why before it starts.

* The numbers are 64-bit: the GPU needs shaders with 64-bit floats (most desktop cards do, many laptop and phone GPUs do
  not), and a software adapter counts only when you pick *GPU* yourself.
* The flow stays on the device while the run goes. Each step brings back only what the reports need of the walls (the
  pressure, shear and heat flux of every wall face, so forces and wall reports cost nothing extra); the fields of a scene,
  a probe or volume report in the gas, a restart file and the end of the run read the whole state once.
* A restart file written on the GPU goes on on either device, and a run that loses the device goes on on the CPU from the
  state it had, with a note in the run's output.
* Not on the device: a viscosity law other than constant, Sutherland's and the power law (the output names it).
* Against the CPU the GPU's 64-bit numbers agree to 3·10⁻¹⁴ in fields and forces after 40 iterations and in time (on a
  software device), and the Mach 2 plate of the Turbulence Modeling Resource, 20 000 iterations on the RTX 4070 Ti, to
  2·10⁻¹³ in the skin friction.
* Speed, on an NVIDIA GeForce RTX 4070 Ti against the best thread count of an Intel Core i9-13900F: the flat plate at
  Mach 2 with k-ω SST takes 5.8 ms an iteration on 80 000 cells (the CPU 41 ms, 7 times as long), 15.5 ms on 320 000
  (145 ms, 9 times) and 16 ms on a 3D grid of 262 000 cells (136 ms, 8.5 times); laminar and inviscid flow gain 4 to 7
  times. The gain is 3 times at 20 000 cells and 2.7 times on the 9 600-cell plate, where the device's fixed cost per
  iteration is a large part of the step (the automatic choice keeps the CPU below 50 000 cells). Forces and wall reports
  add 4 to 9 % at 320 000 cells and 10 to 30 % at 80 000 (VALIDATION.md has the table).
* A case whose biggest array does not fit into one buffer that the driver lets a shader bind stays on the CPU, and the run
  says which array. Through the Direct3D 12 layer in WSL2 that is 128 MiB, about 0.6 million cells in 2D and 0.8 million in
  3D with 64-bit numbers; the card's own drivers usually allow several times that (not measured here).

## Limits

* Wall-resolved only: no wall functions, so a coarse wall mesh is an error of the result, not a
  fall back (the advisor warns from y⁺ 2). At y⁺ about 1 expect the skin friction within 1 % of
  CFL3D's and within 1 to 4 % of van Driest II's correlation; it was 4 to 5 % low before 2026-12-19.
* No laminar–turbulent transition, no rough walls, no curvature correction, no QCR, no
  compressibility corrections.
* The turbulence variables are first order in space. The mean flow keeps its limiter.
