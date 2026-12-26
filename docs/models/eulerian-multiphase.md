<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Eulerian multiphase (two-fluid model)

FluidCraft's finite-volume solver can solve a dispersed phase and the fluid it is in as two
interpenetrating fluids, each with its own volume fraction and its own velocity, sharing one
pressure: gas bubbles in water, sand in water, drops in air. Uses: bubble columns and
airlift reactors, aeration tanks, subsea gas releases and bubble plumes, bubbly flow in pipes,
settling slurries and sediment.

STAR-CCM+ calls this "Eulerian Multiphase (EMP)" with "Phase Interaction" models; Fluent calls
it the "Eulerian" multiphase model. In the literature it is the two-fluid model (Ishii & Hibiki
2011; Drew & Passman 1999).

## Which model for which flow

| Flow | Model | Why |
|---|---|---|
| Fine particles or small bubbles that follow the flow at once (Stokes number well below 1): settling sand in a tank, dust in a room, an aeration plume far from walls | [Mixture](mixture.md) | One momentum equation for both phases, the slip from a local balance: cheapest, and the same answer when the slip settles at once. |
| Bubbles or particles whose own inertia, lift or wall forces matter: bubble columns, bubbly pipe flow (wall and core peaks of gas), plumes with entrainment, slurries with lag | **Eulerian** | Two momentum equations: the dispersed phase has its own velocity, accelerates against drag and virtual mass, and feels lift, wall lubrication and turbulent dispersion. |
| A sharp interface between two fluids: waves, sloshing, a jet into air, a filling tank, single large bubbles you want to see the shape of | [Free surface (VOF)](multiphase-vof.md) | The interface is resolved by the mesh; nothing is averaged over many bubbles. |
| Few particles or drops whose individual paths matter, sprays, heavy particles that cross each other's paths or bounce off walls (Stokes number above about 1 in a gas) | [Lagrangian particles](particles.md) | Each parcel has its own trajectory; one velocity per cell cannot describe crossing streams. |

The advisor says when a case is on the wrong side of these lines (below).

## What there is

* **Phase model** of a physics (Studio: the *Eulerian multiphase* node of the physics, with its
  phases and interaction models; command `eulerian.set`): the physics' material is the
  **continuous phase**, and the model adds one **dispersed phase**. Off by default; case files
  without it load and run unchanged.
* **The dispersed phase** (`eulerian.phase`): its name (fields and boundaries use it), what it
  is (gas bubbles of a gas of the gas library, drops of a material, solid particles of a given
  density), one **diameter**, its starting volume fraction (everywhere and in start regions),
  and the **packing limit** (automatic: 0.62 for solid particles, none for bubbles and drops).
* **Phase interaction** (`eulerian.interaction`), each model automatic from what the phases are
  and the turbulence, with the reason shown, and each can be set:

  | Force | Bubbles in a liquid | Drops in a liquid | Drops in a gas | Particles |
  |---|---|---|---|---|
  | Drag | Tomiyama (1998), slightly contaminated | Ishii–Zuber (1979) | Schiller–Naumann (1933) | Gidaspow (1994) |
  | Lift | Tomiyama (2002) | none | none | none |
  | Virtual mass C_vm | 0.5 | 0.5 | 0 | 0.5 in a liquid, 0 in a gas |
  | Turbulent dispersion | Burns et al. (2004) when turbulent | same | same | same |
  | Wall lubrication | Antal et al. (1991) | none | none | none |

  Further choices: Schiller–Naumann, Ishii–Zuber, Tomiyama (pure, slightly or fully
  contaminated liquid), Wen–Yu and Gidaspow drag; Tomiyama lift or a constant lift coefficient;
  Burns or Lopez de Bertodano turbulent dispersion; Antal wall lubrication with its two
  coefficients; the surface tension between the phases (water–air 0.0727 N/m) for the Eötvös
  numbers.
* **Turbulence**: the continuous phase carries the physics' RANS model (k-ε, k-ω SST, …), with
  **bubble-induced turbulence** (Sato & Sekoguchi 1975, automatic for bubbles in a turbulent
  liquid). The dispersed phase follows the continuous phase's eddy viscosity (default) or is
  laminar.
* **Boundaries** (`boundary.eulerian`):
  * *inlet*: the continuous phase at the boundary's own velocity, and for the dispersed phase its
    volume fraction and its velocity (default: the continuous phase's). A sparger is an inlet
    with gas fraction 1 at the gas's velocity;
  * *outlet*: a pressure outlet both phases leave through; what flows back carries the starting
    fraction;
  * *degassing*: the free surface of a column, a wall or symmetry plane that the dispersed phase
    leaves through with its own velocity while the continuous phase slides along it;
  * *walls*: the continuous phase does not slip; the dispersed phase slides along them by
    default (free slip; `dispersed_at_walls` makes it stick).
* **Fields**: *Volume fraction of \<phase\>* and *Velocity of \<phase\>* for both phases, *Slip
  velocity* (u_d − u_c), *Interphase drag force* (on the dispersed phase, N/m³), *Mixture
  density*, *Velocity* (the volume-weighted mean), *Pressure* (static, with the hydrostatic
  part), the turbulence fields and *Bubble-induced viscosity*. Scenes can pick them before a run.
* **Run notes**: the interaction models in use with the terminal velocity and relaxation time of
  one bubble or particle at the start; at the end the **gas hold-up** (the volume-averaged gas
  fraction) or the mean volume fraction, and a **mass balance of each phase** (start, in, out,
  now, imbalance), which closes to round-off.
* **Reports**: volume integrals and averages of any field, forces on walls (pressure).

## Bubble sizes that change (population balance)

Switch on *Bubble size classes* on the Eulerian node (`eulerian.population`). The dispersed phase is
split into size classes (10 by default) whose volumes grow by a constant factor from the smallest
to the largest (automatic: a quarter to four times the phase's diameter, which is the size at the
start and at the inlets; an inlet can give its own `diameter`). The classes share the dispersed
phase's velocity (the homogeneous discrete method, STAR-CCM+ "MUSIG"-type size groups, Fluent's
discrete population balance). Each class's volume fraction is carried by the dispersed phase's
volume flux in the share of the donor cell, so the classes always add up to the dispersed fraction;
in every cell and every step break-up and coalescence then move volume between the classes with the
fixed-pivot scheme of Kumar & Ramkrishna (1996), which keeps the volume of the gas to round-off and
the number of bubbles wherever a new bubble falls between two classes. The **Sauter mean diameter**
d₃₂ = Σα_i / Σ(α_i/d_i) of each cell takes the place of the one diameter in drag, lift, virtual
mass, turbulent dispersion, wall lubrication, Sato's bubble-induced turbulence and the heat
transfer.

* **Break-up** (`breakup`: `luo_svendsen`, default): Luo & Svendsen (1996). A bubble of diameter d
  breaks into daughters of volume fractions f and 1 − f (f up to ½) at the rate per bubble
  γ(f) = 0.923 (1 − α_d) (ε/d²)^⅓ ∫ (1 + ξ)² ξ^(−11/3) exp(−12 c_f σ / (β ρ_c ε^⅔ d^(5/3) ξ^(11/3))) dξ
  from ξ_min = 11.4 η/d to 1 (η the Kolmogorov length), c_f = f^⅔ + (1 − f)^⅔ − 1, β = 2.0.
* **Coalescence** (`coalescence`: `prince_blanch`, default): Prince & Blanch (1990). Two bubbles of
  diameters d_j and d_k merge at the rate θ λ per pair of bubbles per volume: the turbulent collision
  rate θ = (π/4)(d_j + d_k)² (u_j² + u_k²)^½ with u = 1.4 ε^⅓ d^⅓, times the efficiency
  λ = exp(−t_drain/τ), t_drain = (r³ρ_c/(16σ))^½ ln(h₀/h_f) (h₀ = 10⁻⁴ m, h_f = 10⁻⁸ m) and the contact
  time τ = r^⅔/ε^⅓, r = ½(1/r_j + 1/r_k)⁻¹. A `factor` scales the whole rate (1 as published).
* **Verification kernels** (`breakup`: `constant`, `coalescence`: `constant`): break-up at the frequency
  `frequency` (1/s) of every bubble into two daughters of uniformly distributed sizes, and coalescence of every
  pair at the rate `rate` (m³/s). They have exact solutions (McCoy & Madras 2003, Smoluchowski 1917) and are
  there to check the size classes and the bookkeeping, not to predict bubble sizes; they need no dissipation rate.
* The dissipation rate ε comes from the continuous phase's turbulence model (0.09 k²/ν_t); a laminar
  run has none, so there is no break-up or coalescence by the Luo–Svendsen and Prince–Blanch kernels unless you hold
  a least dissipation rate (`dissipation_floor`, m²/s³; the set-up check offers 0.01).
* Fields: *Sauter mean diameter* and *Interfacial area density* (a_i = 6α_d/d₃₂). The run notes give
  the classes and the volume-averaged d₃₂ with its range.

## Heat between the phases

With the physics' energy equation on (`energy.set`), each phase has its own temperature: *Temperature
of \<continuous\>* and *Temperature of \<phase\>*, and *Interphase heat transfer* (W/m³, from the
continuous to the dispersed phase). Each step: convection with the phases' volume fluxes (implicit
upwind in the form that keeps α·T conserved) and conduction (the continuous phase's k plus the eddy
part ρ c_p ν_t/Pr_t; the dispersed phase's eddy part when it follows the continuous phase's
turbulence), then the exchange Q = h a_i (T_c − T_d), a_i = 6α_d/d₃₂, h = Nu k_c/d₃₂ with
Nu = 2 + 0.6 Re^½ Pr^⅓ (Ranz & Marshall 1952; `heat`: `ranz_marshall` or a constant Nusselt number),
Re from the slip, integrated exactly over the step in each cell: the heat-capacity-weighted mean
temperature stays and the difference decays as exp(−Δt/τ), 1/τ = h a_i (1/C_c + 1/C_d). A uniform
case therefore relaxes at the exact Ranz–Marshall time constant at any time step.

* Dispersed heat properties: a gas from the gas library's specific heat with k = μ c_p/0.71; drops
  from their material; solid particles need `thermal` {specific_heat, conductivity} on the phase
  (the set-up check says so).
* Boundaries: walls hold the continuous phase at a temperature, a heat flux (W/m², into the fluid) or
  a convection condition (`boundary.thermal`; adiabatic otherwise); inlets bring the continuous phase
  at the boundary's temperature and each dispersed phase at its `temperature` in the inflow (default:
  the phase's starting temperature, `temperature` on the phase, else the physics' starting
  temperature).

## Gas that expands

Switch on *Gas expansion* (`eulerian.expansion`, bubbles of a library gas). The dispersed gas is an
ideal gas, ρ_d = p M/(R T_d), at the absolute pressure p = reference pressure + the static pressure
(and its own temperature with heat). Its mass α_d ρ_d is what is conserved and carried (to
round-off; the run notes give the gas mass balance); α_d follows from the mass and the density. The
liquid is incompressible, so what the gas gains in volume the mixture's volume flux must carry away,
∇·(α_c u_c + α_d u_d) = S, which the pressure equation takes as its source, with the gas's response
to the pressure change of each correction implicit (otherwise the lag makes pressure waves unstable).
The phase's diameter is the one at the standard atmosphere and the starting temperature; a bubble
follows the density as d ∝ ρ^(−1/3), class by class with the population balance. With a surface
without a pressure outlet the pressure level is held at the highest cell (gauge zero at the liquid's
surface). Fields: *Density of \<phase\>*.

## Equations

Each phase k (c continuous, d dispersed) with constant density ρ_k:

```text
∂α_k/∂t + ∇·(α_k u_k) = 0,                     α_c + α_d = 1
α_k ρ_k (∂u_k/∂t + u_k·∇u_k) = −α_k ∇p + ∇·(α_k μ_eff,k ∇u_k) + α_k ρ_k g + M_k,    M_c = −M_d
```

The force of the continuous phase on the dispersed one, per unit volume:

* **Drag** M_D = K (u_c − u_d), K = ¾ C_D α_d ρ_c |u_r| / d, u_r = u_d − u_c,
  Re = ρ_c |u_r| d / μ_c:
  * Schiller–Naumann: C_D = 24/Re (1 + 0.15 Re^0.687) up to Re 1000, 0.44 above;
  * Ishii–Zuber: the larger of 24/Re (1 + 0.1 Re^0.75) and, for bubbles and drops,
    (2/3)√Eo capped at 8/3 (solid particles: 0.45);
  * Tomiyama et al. (1998): the larger of the viscous drag (pure liquid min(16/Re (1 + 0.15
    Re^0.687), 48/Re); slightly contaminated min(24/Re (1 + 0.15 Re^0.687), 72/Re); fully
    contaminated 24/Re (1 + 0.15 Re^0.687)) and (8/3) Eo/(Eo + 4), Eo = g Δρ d²/σ;
  * Wen–Yu (1966): K = ¾ C_D(α_c Re) α_c α_d ρ_c |u_r| α_c^−2.65 / d, with Schiller–Naumann's
    C_D at the Reynolds number α_c Re;
  * Gidaspow (1994): Wen–Yu where α_c > 0.8, Ergun's packed bed below,
    K = 150 α_d² μ_c / (α_c d²) + 1.75 α_d ρ_c |u_r| / d.
* **Lift** M_L = −C_L ρ_c α_d u_r × (∇ × u_c), with Tomiyama et al.'s (2002)
  C_L = min(0.288 tanh(0.121 Re), f(Eo_d)) for Eo_d < 4 and f(Eo_d) above (held at
  f(10.7) ≈ −0.28 beyond Eo_d = 10.7),
  f = 0.00105 Eo_d³ − 0.0159 Eo_d² − 0.0204 Eo_d + 0.474, with Eo_d from the bubble's largest
  horizontal size d_H = d (1 + 0.163 Eo^0.757)^(1/3) (Wellek, Agrawal & Skelland 1966). The sign
  turns at about 5.8 mm for air in water.
* **Virtual mass** M_VM = C_vm α_d ρ_c (Du_c/Dt − Du_d/Dt), C_vm = 0.5 for a sphere (Auton,
  Hunt & Prud'homme 1988).
* **Turbulent dispersion**: Burns et al.'s (2004) Favre-averaged drag
  M_TD = −K (ν_t,c/σ_TD)(∇α_d/α_d − ∇α_c/α_c), σ_TD = 0.9; or Lopez de Bertodano's (1991)
  M_TD = −C_TD ρ_c k ∇α_d, C_TD = 0.1.
* **Wall lubrication** (Antal, Lahey & Flaherty 1991):
  M_WL = α_d ρ_c |u_r,∥|² / d · max(0, C_w1 + C_w2 d / y_w) n_w, C_w1 = −0.01, C_w2 = 0.05,
  with u_r,∥ the slip along the wall, y_w the distance to the nearest no-slip wall and n_w the
  direction away from it: it acts within five bubble diameters of the wall.
* **Bubble-induced turbulence** (Sato & Sekoguchi 1975): ν_t,c += C_μb α_d d |u_r|,
  C_μb = 0.6.

A uniform swarm rises or settles at the slip where drag balances buoyancy:
(K/α_d) u_r = α_c |ρ_c − ρ_d| g. In a bubble column fed at a superficial gas velocity j_g the
gas hold-up α follows from α = j_g / u_r(α).

## How it is solved

Transient only, on the pressure-based finite-volume solver. Each time step:

1. **Volume fractions**, explicitly and conservatively, sub-cycled to a Courant number of 0.45:
   the dispersed phase's flux through a face is the mixture's volume flux taken upwind plus the
   drift of the phases against each other with the monotone flux of the nonlinear drift
   α(1 − α) (LeVeque 2002), stopped at the packing limit; turbulent dispersion adds a diffusion
   of the fraction. 0 ≤ α ≤ 1 holds without clipping, and each phase's volume changes only by
   what its boundaries carry, to round-off.
2. **Momentum** of each phase per unit mass, upwind convection with the phase fluxes that moved
   the fractions, implicit in time, divided by α_k no lower than 10⁻⁶ (an absent phase still
   has the velocity drag gives it).
3. **Partial elimination** of drag and virtual mass (Spalding 1980; Vasquez & Ivanov 2000): in
   each cell the 2×2 system of the two velocities is solved for each in terms of the net force
   on the mixture, which is the pressure gradient less the mixture's weight. So drag as stiff as
   that of fine sand stays stable at any time step.
4. **Pressure**: the sum of the phases' continuity equations with those velocities gives a
   volume-fraction-weighted pressure equation, solved three times a step (PISO-like) with
   Rhie–Chow face fluxes. The net force is found on the faces of the cells, from the pressure
   difference across each and the weight between its two sides, and the cells take theirs from
   their faces. So where the pressure carries the weight nothing moves, also where the volume
   fraction jumps: sand that has settled, oil on water, gas under a ceiling.
5. **Friction in a thick phase** (glycerol, oil, tar): each pressure solve brings friction only one
   cell further, which leaves much of it out of the long steps that a thick liquid takes. Where
   more than 1 % would be left out, the step ends with a solve of the whole friction of that
   phase, with the other phase following as far as the drag takes it, and one more solve for the
   pressure that keeps the volume. Such a step takes longer. Water, air and other thin fluids are
   solved without it.

The pressure solved for has the continuous phase's hydrostatic part from the top taken out;
the reported *Pressure* has it back. Unless you set a time step, it follows a Courant number of 0.5
of the faster phase every step (and of the terminal velocity or the inlets while nothing moves yet).
The first step is no longer than it takes the heavier fluid to fall a fiftieth of a cell, and no step
is longer than all the time before it, since nothing tells beforehand how fast a cloud of bubbles or
sand will make the liquid move. A run starts from a pressure that balances the starting fractions
and inflows.

## On the GPU

Built with the `gpu` feature, the finite-volume solver can run the time step of an Eulerian case on a graphics card
(`fluidcraft_fv::gpu::GpuTwoFluid`). The case is built on the host as always and handed over; the volume fractions, both velocities, the
pressure and the fluxes then stay on the device from step to step and come back for output or a checkpoint (`to_host`; `load` takes a host
state back). A case the device does not have is refused by name, in plain words with the setting to change in brackets, and runs on the CPU
as before: the CPU path is untouched and its results are the same, bit for bit. **The Studio and the case runner have no "run on the GPU"
switch for the finite-volume solvers yet**: the device solver is reached through the Rust API and the benchmark examples.

### What runs on the device

| Physics | On the GPU |
|---|---|
| Flow | laminar flow; the volume fraction's sub-cycled transport, the momentum of both phases with the partial elimination of drag, the pressure equation (three correctors; conjugate gradients with an aggregation multigrid cycle, which goes down to simpler solvers by itself when it does not work), the first step's projection, the time step from the Courant number (`max_dt`, `courant`) |
| Forces | the five drag laws with the packing limit, virtual mass, buoyancy, the lift force (none, a constant coefficient or Tomiyama's), Antal's wall lubrication |
| Turbulence | the k-ω SST model of the liquid with the CPU's wall treatments, Sato's bubble-induced viscosity, the turbulent dispersion of Burns and of Lopez de Bertodano, the liquid's eddy viscosity in the dispersed phase |
| Population balance | size classes carried with the gas (2 to 40 in the case file; up to 64 through the API where nothing breaks up or coalesces), the inlets' own bubble sizes, the Sauter mean diameter of every cell in all the forces; break-up (Luo and Svendsen's or a constant rate) and coalescence (Prince and Blanch's or a constant rate) with the SST model's dissipation rate or the floor |
| Heat between the phases | the temperature of each phase (convection, conduction, the five thermal conditions of the patches), the exchange of Ranz and Marshall or with a constant Nusselt number; in 64-bit numbers or with the mixed pressure solve |
| Gas that expands | the ideal-gas density from the absolute pressure (and, with heat, the gas's own temperature), its mass and its ledger, the dilatation and compressibility in the pressure equation, the bubbles' diameter that follows the density, the pressure level held in the highest cell or by the degassing surface; with the classes, SST and heat |
| Boundaries | no-slip and slip walls, symmetry, empty patches, inlets, pressure outlets, degassing surfaces, and the ledger of the volumes that crossed them (`volumes`, `holdup`, `imbalance`) |

### What is refused, and why

`GpuTwoFluid::new` returns an error that lists what the case has and the device does not, one entry each ("the GPU solver does not have: ...;
run the case on the CPU"); `TwoFluid::gpu_blockers()` gives the same list without a card.

- **Stays on the CPU by design** (the entry says so): every turbulence model but laminar and k-ω SST, among them the k-ε family that bubble
  columns often use (so many such cases run on the CPU for now), Wilcox's k-ω and the detached-eddy and large-eddy models; the SST's curvature
  correction, quadratic constitutive relation and rough walls; periodic faces and mesh interfaces. The port took one RANS model and checked it.
- **Limits of the device** (the entry names the limit): more than 64 size classes, or more than 40 where break-up or coalescence is on
  (the case file takes 2 to 40); a table of thermal conditions that does not fit the patches or holds a number the device cannot take; a mesh
  whose face vectors do not fit in one buffer the driver binds (128 MiB through Direct3D 12: about 1.8 million hexahedra in 64-bit numbers,
  3.6 million in 32-bit ones, by the size of the face vectors; the refusal says "use 32-bit numbers or a smaller mesh").
- **By measurement**: heat between the phases in 32-bit numbers (see the table below).

One thing is refused by the step, not by the case: the device does not have the solve of the whole friction in a thick phase (number 5 under
"How it is solved"). It takes shorter steps in place of it: `max_dt` gives steps that leave out no more than 1 % of the friction (1.6 ms for
bubbles in glycerol on cells of 5 mm, where the CPU goes up to 40 ms), and `step` returns an error that says so when it is given a longer one.

### Which precision

Precision is a choice made when the device solver is built, not a feature of the case. Differences are against the CPU, on a software
Vulkan device, of every field against its own largest entry (the per-test numbers are in `VALIDATION.md` and in the module documentation of `fv/src/gpu/mod.rs`).

| Precision | What it is | Measured | Use it for |
|---|---|---|---|
| 64-bit (`Precision::F64`) | the CPU's arithmetic | 1e-11 to 1e-13 over 20 to 100 steps of the columns, 1e-9 or better in every such test; the 158 steps of the deep gas column 1e-8 (below) | everything; needs 64-bit floats in shaders (`SHADER_F64`) |
| mixed (`DeviceMethod::PcgAmgMixed`) | 64-bit state; only the pressure solve's multigrid cycle in 32-bit, as the preconditioner of a 64-bit conjugate gradient | 6e-12 to 1.4e-11 (columns, 20 steps), 1.1e-8 (the deep gas column, 158 steps), 1.7e-10 K (heat) | everything, where 64-bit is slow: the answer is the 64-bit solve's to its tolerance |
| 32-bit (`Precision::F32`) | what every card has | dilute columns 5e-6 to 8e-4 in the fields (hold-up, volumes and ledger 1e-7 or better), SST 4e-5, classes 4e-7, break-up and coalescence 8e-6, gas without heat 1.4e-4 to 2.9e-4 (gas mass kept to 4.6e-8), packed beds 2e-4 to 8e-4 and growing | statistics (hold-up, ledger, profiles), not the trajectory of a plume that meanders; beds that matter use the mixed solve |

**Heat between the phases is refused in 32-bit numbers**: temperatures near 300 K are 3e-5 K apart there, a heated column drifts from the CPU's by
1.3e-3 K in 60 steps and its heat balance is off by 2.3e-4 of the heat that came in after 20 steps, against the 1e-3 K and 1e-4 asked. Gas that expands with heat takes the
same refusal. Which precision is faster: on the card measured below, 32-bit numbers run a step 2.9 to 3.5 times faster than 64-bit ones and 2.3 to 2.8 times faster than
the mixed solve, and the mixed solve 1.2 to 1.35 times faster than 64-bit numbers (1.16 at 1.5 million cells with size classes).

### Speed on a card

Measured on 2026-12-18 on an NVIDIA GeForce RTX 4070 Ti (12 GB) through Direct3D 12 and the Mesa "Dozen" Vulkan layer (25.2.8) in WSL2, with the benchmark example at commit 62578cc; the
CPU is the same solver on the same machine's 32 threads at low priority. The column is the example's (cells of 10 mm, water with 4 mm bubbles, a sparger in the floor, a time step of
0.01 s; 524 288 cells, 1 474 560 where marked). Each entry is the mean time of a step over 20 timed steps after the first two (10 at 1.5 million cells), the device alone in memory, with in
brackets the cell-steps a second in millions and how many times faster than the CPU's step it is. The CPU's step is its second one: the first costs 35 to 78 percent more (it carries the
set-up of the solvers and the projection of the starting state), so the mean of the two, which the example prints as "the CPU row", would make every multiple 17 to 39 percent higher.

| Physics | Cells | CPU step | 64-bit | Mixed pressure solve | 32-bit |
|---|---|---|---|---|---|
| laminar | 0.52 M | 8.5 s | 781 ms (0.67; 10.9 x) | 621 ms (0.84; 13.7 x) | 270 ms (1.95; 31.6 x) |
| k-ω SST | 0.52 M | 9.0 s | 854 ms (0.61; 10.6 x) | 699 ms (0.75; 12.9 x) | 283 ms (1.86; 32.0 x) |
| SST, ten size classes with break-up and coalescence | 0.52 M | 9.0 s | 971 ms (0.54; 9.3 x) | 789 ms (0.66; 11.4 x) | 280 ms (1.87; 32.2 x) |
| the same with heat between the phases | 0.52 M | 13.1 s | 1021 ms (0.51; 12.8 x) | 830 ms (0.63; 15.7 x) | refused |
| gas that expands | 0.52 M | 9.4 s | 756 ms (0.69; 12.4 x) | 587 ms (0.89; 16.0 x) | 221 ms (2.37; 42.3 x) |
| gas that expands, SST | 0.52 M | 8.0 s | 732 ms (0.72; 10.9 x) | 543 ms (0.97; 14.8 x) | 231 ms (2.27; 34.7 x) |
| SST, ten size classes with break-up and coalescence | 1.47 M | 24.8 s | 2380 ms (0.62; 10.4 x) | 2050 ms (0.72; 12.1 x) | not run |
| gas that expands, SST | 1.47 M | 15.3 s | 1651 ms (0.89; 9.3 x) | 1286 ms (1.15; 11.9 x) | 536 ms (2.75; 28.5 x) |

The card runs these columns 9 to 13 times faster than the CPU's 32 threads in 64-bit numbers, 11 to 16 times faster with the mixed solve and 28 to 42 times faster in 32-bit
numbers; the cell rate is 8 to 25 percent higher at 1.5 million cells than at 0.5 million. The gain of 32-bit over 64-bit numbers (about 3) is far below the ratio of the card's
arithmetic units (its 64-bit units run at a small fraction of the 32-bit rate), so the step is not limited by the 64-bit arithmetic: it is about 17 800 dispatches of sparse products and vector updates
(the pressure solve is 75 to 95 percent of it, next section), which move data more than they compute. Read the multiples to two figures at most, as "about 10 times in 64-bit numbers and about 30 times in 32-bit ones": the same row measured in the other run (the
one that had the CPU's case in memory too) came out from 5 percent faster to 18 percent slower, and the slowest of the timed steps of a row is 16 to 64 percent above the fastest.
Once per run, the set-up of a row (the kernels' pipelines) takes 1.6 to 5.6 s and its first step (the multigrid hierarchy) 1.4 to 7.9 s. `nvidia-smi` showed at most 4.7 GB of the card's
12 at 0.5 million cells and 8.6 GB at 1.47 million, of which the desktop held 3.4 GB before any run.

### What a step costs the host

7 submissions and 7 read-backs (the volume fraction's, two for each of the three pressure solves), 8 with SST, one more of each with heat; the first
step 14 to 16, more on a big mesh where the pressure solves need more blocks of iterations. The population balance and the gas add dispatches, no submissions.
On the software device at 0.5 million cells a step is about 20 000 dispatches, three pressure solves of about 100 multigrid iterations each, and the pressure solve is 97 percent of the step's time there.
On the card (laminar, 64-bit numbers, 0.5 million cells) a step is 7 submissions, about 17 800 dispatches and 266 multigrid iterations in the three solves, and a profiled step (every phase waited
for) spends 94 percent in the pressure solve (602 of 637 ms). With SST it is 92 percent, with the gas 91 to 93 percent, with ten size classes that break up and coalesce 79 percent (the population balance
takes 165 ms, 16 percent), and with heat as well 75 percent (the heat's own phase is 12 ms); at 1.5 million cells with the classes the pressure solve is 75 percent (1771 of 2369 ms) and the population
balance 20 percent. The mixed solve takes the laminar column's pressure solve from 602 to 522 ms and 32-bit numbers to 216 ms; in 32-bit numbers the population balance takes 10 ms in place of 165
(the 64-bit exponentials, logarithms and powers of the break-up and coalescence kernels are computed in software, which is the likely reason).

### How the agreement was checked

The tests `fv/tests/gpu_eulerian*.rs` run the same case on the CPU and on a software Vulkan device in 64-bit numbers. Headline numbers: the five drag laws
1.8e-15 (16016 values); the bubble column with a sparger and a degassing top (60 steps) 5.6e-10 in every field, hold-up 8e-16, the ledger 1.2e-14; the lateral forces
(100 steps) 3.6e-12; the SST column (40 steps) 6.3e-13 in the volume fraction and 4.3e-12 in the eddy viscosity; the population balance (30 steps) 1e-10 in every field and 2e-13 in the classes,
with break-up and coalescence 1e-11; heat (30 steps) 2.8e-10 K; gas that expands (20 to 40 steps) 7.9e-13 in the volume fraction and 2.5e-11 in every field. The deep gas column (20 m, 158 steps) ends
9.9e-9 in the volume fraction and 3.2e-6 in the velocity apart: the plume amplifies the difference between the two sides' pressure solves (each stops at a residual of 1e-12), as much as the CPU's own run does
when its solves are stopped at 1e-12 and at 1e-17. With the production stopping rule of the SST model's own linear solves in place of the tightest tolerance the 40 steps of the SST column end 8.6e-8 apart in the volume fraction and 2.4e-5 in the eddy viscosity (the two solvers stop at different iterates of the same rule). The bench example repeats the check on the column it times: 8192 cells, 2 steps, 64-bit 1e-14 to 4e-13 (volume fraction, velocities, pressure), 32-bit 4e-7 to 1e-5; 524288 cells, 2 steps, 64-bit 6.4e-12 in the volume fraction, 2.8e-11 in the velocity.
On the card the same check at 0.5 and 1.5 million cells (the eight physics of the speed table, 2 steps): 64-bit 3.6e-13 to 4.2e-11 in the volume fraction, 1.0e-11 to 2.7e-10 in the continuous phase's
velocity and 1.1e-12 to 2.7e-11 in the pressure, the mixed solve's in the same ranges, and 32-bit 6.2e-6 to 1.2e-5, 5.8e-5 to 1.2e-4 and 5.6e-6 to 2.0e-5; no fallback of the pressure solve and nothing unconverged in any row.

The tests themselves were run on the card as well (the machine and the commit of the speed rows, one process, `--test-threads=1`, no test skipped). The 118 tests of `gpu_eulerian.rs`,
`gpu_eulerian_open.rs`, `gpu_eulerian_f32.rs`, `gpu_eulerian_forces.rs`, `gpu_eulerian_gas.rs`, `gpu_eulerian_heat.rs` and `gpu_eulerian_turb.rs` passed (the longest file, the gas's, in 766 s), the 64-bit ones of the population
files too. Three 32-bit assertions failed, all of them an assumption about rounding that the software device happened to meet, not a result of the kernels: a column with and without the population (or its
sources), which is the same flow to the round-off of the Sauter diameter, was assumed to take the same pressure iterations in 32-bit numbers (the card took 37 iterations against 36 in 8 steps of the laminar
column, and one iteration is 9 dispatches, so the dispatches the population adds came to 169 where 160 were counted), and the host's own 32-bit arithmetic was assumed to be within a factor of three of the device in the cells where
the 32-bit sweeps disagree by more than 1e-4 (3.08 in one cell, with the device the closer to the 64-bit result). The tests now check the dispatch counts step by step in the steps whose solves were the same in both cases (at least
half of them in 32-bit numbers, all of them in 64-bit numbers) and allow a factor of ten; they pass on the software device and on the card (run again on 2026-12-19, the same machine, one process, no test skipped: `gpu_eulerian_pop` 18 tests in 131 s and `gpu_eulerian_popsrc` 25 tests in 244 s). In 32-bit numbers the laminar column took the same solves with and without the population in 6 of its 8 steps (the step whose pressure solve took 20 iterations in one case and 19 in the other is left out, and the step after it), the column with the SST model in all 8, and in 64-bit numbers all 8 steps are the same; in the 13 cells where the 32-bit sweeps disagree by more than 1e-4 the host's own 32-bit arithmetic is within a factor of 3.79 of the device (3.08 on the first run: a factor of three was too tight, ten holds). No 64-bit test failed on the card.

### What is not measured

**Other cards and drivers**: the speed above is one RTX 4070 Ti through Direct3D 12 and Mesa's Dozen layer in WSL2. A native Windows or Linux Vulkan driver and other cards are not measured, and the ratio between
32-bit and 64-bit numbers follows the card (a card with fast 64-bit units, such as a data-centre card, would probably gain less from 32-bit numbers). **Meshes of more than 1.5 million cells** (the example ran 1.47 million with SST and the size classes, and with the gas and SST, on the
card; a buffer of 128 MiB limits a mesh to about 1.8 million hexahedra in 64-bit numbers); **32-bit numbers at 1.5 million cells with the size classes** (no row was made); and **long runs** (the card ran at most 21 steps of a
configuration, 11 at 1.5 million cells; the longest runs of the tests are 400 steps of the drift-flux column and 158 of the deep gas column, in the test columns; those tests passed on the card as well, see "How the agreement was checked").
The device holds about 1.6 kB a cell for a laminar case in 64-bit numbers (measured at 0.5 million cells: 0.8 GB), 2.2 kB with SST, four classes, heat and gas, and about 0.95 kB in 32-bit numbers (at 8192 cells): the buffers the library can name, so at least that; `nvidia-smi` showed more (4.7 GB at 0.5 million cells and 8.6 GB at 1.47 million, of which the desktop held 3.4 GB before any run).

### How to measure it

```text
cargo run --release -p fluidcraft-fv --features gpu --example gpu_eulerian_bench -- --n 64 64 128 --sst --classes 10 --kernels turbulent --mixed --f32 --profile
```

The example builds a three-dimensional bubble column (default 0.5 million cells, water with 4 mm bubbles, a sparger in the floor, a degassing top or with `--gas` a pressure outlet and expanding gas),
times the first step and the next `--steps` on the device in each precision (and with `--mixed` the mixed solve) against `--cpu-steps` steps of the CPU, compares the fields after the same steps, and prints the host's cost of a step,
the phases and kernels (`--profile`), the device memory the library can name, the largest buffer against the driver's limit, and any refusal in full; `--heat`, `--gas`, `--sst`, `--classes N` and `--run T` choose the physics and a longer run.
For the speed of the device rows alone run it again with `--cpu-steps 0 --steps 20`: the CPU's row is the mean of its steps, the first of which costs a third to three quarters more than the later ones (the multiples in the table above are against the second).

## In a case

```json
{"command": "eulerian.set", "physics": "Water", "eulerian": {"phases": [
  {"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.004}]}}
{"command": "boundary.eulerian", "region": "Column", "name": "Sparger",
 "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0, 0.1, 0]}]}}
{"command": "boundary.eulerian", "region": "Column", "name": "Top", "eulerian": {"type": "degassing"}}
{"command": "eulerian.interaction", "physics": "Water", "phase": "Air",
 "interaction": {"drag": {"type": "tomiyama", "contamination": "pure"}}}
```

The automatic choices refresh whenever the phases, the materials or the turbulence change;
values you set stay until you reset them (a model given as a bare value, as the drag above, is
yours; models left out stay automatic). `eulerian.set` with `null` switches the model off.

## Good practice

* **Transient, with gravity** and a way out at the top for gas that keeps coming in (degassing
  or an outlet); a bubble plume sways and needs long averaging times (Becker, Sokolichin &
  Eigenberger 1994).
* **Cells a few bubble diameters across**: the equations are averages over many bubbles.
* **Bubble size near 5.8 mm** (air–water): the lift changes sign there, and where the gas
  gathers follows the diameter you set.
* **Turbulent flows need turbulent dispersion**, bubbles need virtual mass, and bubbles in a
  turbulent liquid bubble-induced turbulence: the automatic choices give all three.
* **Hold-ups above about 0.3** (bubbles) or fractions above 0.6 (particles) are beyond dispersed
  flow.

## Checks and advice

Set-up checks (with fixes where one is clear): `eulerian.settings`, `eulerian.mixture` (the
mixture model is on too), `eulerian.free_surface`, `eulerian.steady`, `eulerian.compressible`,
`eulerian.density_model`, `eulerian.energy`, `eulerian.species`, `eulerian.particles`,
`eulerian.unsupported`, `eulerian.turbulence`, `eulerian.gravity_off`,
`eulerian.not_run` (on the lattice Boltzmann solver; offers the finite-volume solver),
`eulerian.material_unknown`, `eulerian.gas_in_gas`, `eulerian.no_slip`,
`eulerian.no_degassing` (offers degassing on the top), `eulerian.no_way_out`,
`eulerian.energy_buoyancy`, `eulerian.energy_radiation`, `eulerian.energy_properties`,
`eulerian.particles_thermal`, `eulerian.heat_unused`, `eulerian.population_laminar` (offers a
least dissipation rate), and on boundaries
`boundary.eulerian_unused`, `boundary.eulerian_settings`, `boundary.eulerian_degassing`,
`boundary.eulerian_inflow`, `boundary.eulerian_phase_unknown`. Two checks of other models stop
a case that has the Eulerian model on: `solid.eulerian` (conducting solids) and `fsi.eulerian`
(an FSI coupling); each offers to switch the Eulerian model off.

Advisor rules (each with its source in the rule catalog): `bp.eulerian.solver`,
`bp.eulerian.deformed_drag` (Tomiyama et al. 1998), `bp.eulerian.lift_reversal` (Tomiyama et
al. 2002), `bp.eulerian.turbulent_dispersion` (Burns et al. 2004), `bp.eulerian.wall_lubrication`
(Antal et al. 1991), `bp.eulerian.virtual_mass` (Auton et al. 1988),
`bp.eulerian.bubble_induced_turbulence` (Sato & Sekoguchi 1975), `bp.eulerian.fraction_range`
(Mishima & Ishii 1984; Scott & Kilgour 1969), `bp.eulerian.bubbles_and_cells` (Ishii & Hibiki
2011), `bp.eulerian.mixture_would_do` (Manninen et al. 1996) and
`bp.eulerian.crossing_trajectories` (Crowe et al. 2012), `bp.eulerian.single_size_bubbles` (Lucas
et al. 2005; Prasser et al. 2007; Krepper et al. 2008), `bp.eulerian.gas_expansion` (ideal gas law;
Milgram 1983) and `bp.eulerian.coarse_classes` (Kumar & Ramkrishna 1996).

## Verification and validation

Tests (`cargo test -p fluidcraft-fv --profile fast --test eulerian`, seconds):

* a uniform swarm of 3 mm air bubbles in a closed column rises at the slip of its drag law
  (0.248959971010 m/s against 0.248959971010 m/s from the balance of drag and buoyancy, relative
  difference about 10⁻¹³), with no net volume flux and the mixture's hydrostatic pressure
  gradient;
* settling sand in a closed box keeps the volume of each phase to round-off (worst relative
  change 3·10⁻¹⁵ over 300 steps), stays between 0 and the packing limit, and builds a bed;
* a 2-D bubble column with a gas inlet and a degassing top holds up the gas the slip predicts,
  α = j_g / (j_g + u_slip) (0.0196 against 0.0201 at j_g = 5 mm/s), and each phase's mass
  balance closes to round-off;
* a turbulent column (k-ω SST, Burns and Sato automatic) with an outlet holds up its gas
  (0.0194 against 0.0201);
* a checkpoint continues the run exactly;
* second round (`--test eulerian_second`): runs without the new options are unchanged bit for bit
  (fingerprint of a one-diameter bubble column); coalescence alone in a closed box keeps the gas
  volume to round-off (relative change below 10⁻¹²) and grows d₃₂ from 3.07 mm to 6.08 mm; break-up
  alone keeps the volume, multiplies the number of bubbles by 8 (2.83 to 23.5) and takes d₃₂ from
  6.14 mm to 3.42 mm; uniform sand at 300 K in water at 350 K relaxes with the Ranz–Marshall time
  constant (0.2796 s) to a relative difference of 10⁻¹³ with the weighted mean unchanged; in a 20 m
  column fed at the bottom the gas volume flux grows with height as p(bottom)/p(height) (2.265
  against 2.247 at 18 m, 1.389 against 1.387 at 10 m), the water beside it does not swing from
  cell to cell, and the gas mass balance closes to 10⁻¹⁷ kg;
* what lies still stays still (`--test eulerian_balance`): a bed of sand that has settled moves at
  2.7 mm/s, oil on water at 1.5·10⁻⁷ m/s after 2 s, gas gathers under a ceiling until it is all gas
  there, and the pressure above an inlet of bubbles is the same whatever the time step;
* thick liquids at the steps a run chooses (`--test eulerian_thick`): a cloud of 4 mm bubbles let go
  in glycerol (1.4 Pa·s) has its middle at 40.4, 54.4 and 77.8 mm after 0.25, 0.5 and 1 s, where
  very short steps give 41.2, 55.1 and 78.6 mm; bubbles in a liquid of 100 Pa·s, on cells graded up
  to 200 to 1 and between slippery walls, oil that rises and sand that sinks in glycerol follow
  theirs as closely;
* runs without the model are unchanged bit for bit (fingerprints of single-phase, mixture and
  free-surface runs taken before the model went in).

Validation cases (folders under `validation/`). The four with exact reference values are
*verified*, the drift-flux case is *partial* (a published correlation, not measurements); the others are
*not validated*: no open table of their published numbers was found (searched 2026-12-17), and their
full runs are not built. See VALIDATION.md, *Eulerian multiphase*.

* `eulerian-pb-smoluchowski-constant` (verified): coalescence at a constant rate against Smoluchowski's exact solution
  (bubble number −0.17 %, mean volume +11 to +24 % with classes of volume ratio 2, Sauter diameter +0.6 to +2.0 %; the
  number error is the first-order time stepping);
* `eulerian-pb-breakage-constant` (verified): break-up at a constant frequency into uniform daughters against the exact
  solution of McCoy & Madras (number −1.55 %, second moment +1.9 %, Sauter diameter +0.43 % at γt = 2);
* `eulerian-drift-flux-ishii` (partial): the gas hold-up of a 2-D bubble column against Zuber & Findlay's relation with
  Ishii's (1977) constants, −7.4 % and −9.4 % at j_g = 0.01 and 0.02 m/s (+1.1 % with the lift and wall-lubrication forces off);

* `eulerian-terminal-slip` (verified): a uniform swarm in a closed column against the exact slip of its
  drag law (the reference values are exact);
* `eulerian-bubble-column-deen`: Deen, Solberg & Hjertager's (2001) square bubble column, Chem.
  Eng. Sci. 56, 6341–6349;
* `eulerian-subsea-bubble-plume`: Milgram's (1983) round bubble plumes, J. Fluid Mech. 133,
  345–376;
* `eulerian-pipe-bubble-size-evolution`: bubble sizes along a vertical air–water pipe (Lucas,
  Krepper & Prasser 2005, Int. J. Multiphase Flow 31, 1304–1328; Prasser et al. 2007, Nucl. Eng. Des.
  237, 1848–1861), to compare with the population balance (values to digitise);
* `eulerian-heated-particles-relaxation` (verified): the exact exponential relaxation of uniform heated
  particles (the reference values are exact);
* `eulerian-subsea-plume-expansion`: Milgram's (1983) plumes, where the gas's expansion matters
  (values to digitise);
* `eulerian-bubbly-pipe-flow`: Wang, Lee, Jones & Lahey's (1987) bubbly upflow in a pipe with its
  wall peak of gas, Int. J. Multiphase Flow 13(3), 327–343.

## Limitations

* **One dispersed phase**; its sizes change only with the population balance (below), which has
  no mass transfer between the phases (no evaporation, condensation, dissolution).
* **Constant densities** of the continuous phase, drops and particles (only gas bubbles expand);
  heat is the phases' temperatures with the interphase exchange: no buoyancy from temperature, no
  radiation, no pressure work or viscous heating, no phase change; no gas mixtures, no free
  surface, no Lagrangian particles with the model; the lattice Boltzmann and density-based
  solvers do not carry it.
* **Transient only**; first-order upwind convection and implicit Euler time stepping; no
  non-orthogonal correction of the pressure equation.
* **Turbulence of the continuous phase only**, not weighted by its volume fraction (exact in the
  dilute limit); no turbulence equations of the dispersed phase.
* **Turbulent dispersion is taken as the drift it causes** where drag balances it (a diffusion
  of the volume fraction), not as an explicit force in the momentum equations.
* **Wall lubrication only at no-slip walls**; forces on walls report the pressure part.
* **Granular beds** are held at the packing limit, not computed: no granular temperature,
  collisions or friction (kinetic theory).
* **On the graphics card** the solver runs laminar flow and the k-ω SST model with walls, inlets, pressure outlets and degassing surfaces, the lift force, the
  wall lubrication, the bubble-induced viscosity and the turbulent dispersion, the size classes with their break-up and coalescence, the heat between the phases
  and gas that expands (see "On the GPU" for which precision suits which case); everything else (the other turbulence models, periodic faces and interfaces) runs
  on the CPU, with the reason named. How fast it is stands in "Speed on a card".

## Sources

* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer.
* Drew & Passman (1999), *Theory of Multicomponent Fluids*, Springer.
* Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), *Multiphase Flows with Droplets and
  Particles*, 2nd ed., CRC Press.
* Spalding (1980), Numerical computation of multi-phase fluid flow and heat transfer, in Taylor
  & Morgan (eds.), *Recent Advances in Numerical Methods in Fluids* 1, Pineridge Press.
* Vasquez & Ivanov (2000), A phase coupled method for solving multiphase problems on
  unstructured meshes, ASME FEDSM2000-11159.
* LeVeque (2002), *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press.
* Schiller & Naumann (1933), Z. Ver. Dtsch. Ing. 77, 318–320.
* Ishii & Zuber (1979), Drag coefficient and relative velocity in bubbly, droplet or particulate
  flows, AIChE J. 25(5), 843–855.
* Tomiyama, Kataoka, Zun & Sakaguchi (1998), Drag coefficients of single bubbles under normal
  and micro gravity conditions, JSME Int. J. Ser. B 41(2), 472–479.
* Wen & Yu (1966), Mechanics of fluidization, Chem. Eng. Prog. Symp. Ser. 62, 100–111.
* Gidaspow (1994), *Multiphase Flow and Fluidization*, Academic Press.
* Ergun (1952), Fluid flow through packed columns, Chem. Eng. Prog. 48, 89–94.
* Tomiyama, Tamai, Zun & Hosokawa (2002), Transverse migration of single bubbles in simple
  shear flows, Chem. Eng. Sci. 57(11), 1849–1858.
* Wellek, Agrawal & Skelland (1966), Shape of liquid drops moving in liquid media, AIChE J. 12,
  854–862.
* Auton, Hunt & Prud'homme (1988), The force exerted on a body in inviscid unsteady non-uniform
  rotational flow, J. Fluid Mech. 197, 241–257.
* Burns, Frank, Hamill & Shi (2004), The Favre averaged drag model for turbulent dispersion in
  Eulerian multi-phase flows, 5th Int. Conf. on Multiphase Flow, Yokohama, paper 392.
* Lopez de Bertodano (1991), *Turbulent bubbly two-phase flow in a triangular duct*, PhD
  thesis, Rensselaer Polytechnic Institute.
* Antal, Lahey & Flaherty (1991), Analysis of phase distribution in fully developed laminar
  bubbly two-phase flow, Int. J. Multiphase Flow 17(5), 635–652.
* Sato & Sekoguchi (1975), Liquid velocity distribution in two-phase bubble flow, Int. J.
  Multiphase Flow 2(1), 79–95.
* Clift, Grace & Weber (1978), *Bubbles, Drops, and Particles*, Academic Press.
* Mishima & Ishii (1984), Flow regime transition criteria for upward two-phase flow in vertical
  tubes, Int. J. Heat Mass Transfer 27(5), 723–737.
* Scott & Kilgour (1969), The density of random close packing of spheres, J. Phys. D 2, 863–866.
* Manninen, Taivassalo & Kallio (1996), *On the mixture model for multiphase flow*, VTT
  Publications 288.
* Becker, Sokolichin & Eigenberger (1994), Gas–liquid flow in bubble columns and loop reactors:
  Part II, Chem. Eng. Sci. 49(24B), 5747–5762.
* Deen, Solberg & Hjertager (2001), Large eddy simulation of the gas–liquid flow in a square
  cross-sectioned bubble column, Chem. Eng. Sci. 56, 6341–6349.
* Milgram (1983), Mean flow in round bubble plumes, J. Fluid Mech. 133, 345–376.
* Wang, Lee, Jones & Lahey (1987), 3-D turbulence structure and phase distribution measurements
  in bubbly two-phase flows, Int. J. Multiphase Flow 13(3), 327–343.
* Kumar & Ramkrishna (1996), On the solution of population balance equations by discretization –
  I. A fixed pivot technique, Chem. Eng. Sci. 51(8), 1311–1332.
* Luo & Svendsen (1996), Theoretical model for drop and bubble breakup in turbulent dispersions,
  AIChE J. 42(5), 1225–1233.
* Prince & Blanch (1990), Bubble coalescence and break-up in air-sparged bubble columns, AIChE J.
  36(10), 1485–1499.
* Ranz & Marshall (1952), Evaporation from drops, Chem. Eng. Prog. 48(3), 141–146 and 48(4),
  173–180.
* Lucas, Krepper & Prasser (2005), Development of co-current air-water flow in a vertical pipe,
  Int. J. Multiphase Flow 31, 1304–1328.
* Prasser et al. (2007), Evolution of the structure of a gas–liquid two-phase flow in a large
  vertical pipe, Nucl. Eng. Des. 237(15–17), 1848–1861.
* Krepper, Lucas, Frank, Prasser & Zwart (2008), The inhomogeneous MUSIG model for the simulation
  of polydispersed flows, Nucl. Eng. Des. 238, 1690–1702.
