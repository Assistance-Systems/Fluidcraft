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
   each cell the 2×2 system of the two velocities is solved for each in terms of the pressure
   gradient, so drag as stiff as that of fine sand stays stable at any time step.
4. **Pressure**: the sum of the phases' continuity equations with those velocities gives a
   volume-fraction-weighted pressure equation, solved three times a step (PISO-like) with
   Rhie–Chow face fluxes; buoyancy enters as a face force, so a still column stays still.

The pressure solved for has the continuous phase's hydrostatic part from the top taken out;
the reported *Pressure* has it back. The time step follows a Courant number of 0.5 of the
faster phase every step (and from the terminal velocity or the inlets at the start) unless you
set one. A run starts from a pressure that balances the starting fractions and inflows.

## On the GPU

Built with the `gpu` feature, the finite-volume solver can run the time step of an Eulerian case on
the graphics card (`GpuTwoFluid`): the case is built on the host and handed over, the volume fraction, the
two velocities, the pressure and the fluxes stay on the device between the steps, and a case the device
does not have is refused by name (in plain words, ending "run the case on the CPU") and runs on the CPU as
before. The CPU path does not change: its results are the same, bit for bit. The port is done in slices; the
closed box was the first, the open boundaries (inlets, pressure outlets, degassing surfaces) and the ledger
of what crosses them the second, the lift force, the wall lubrication and the control of the time step the third,
the k-ω SST turbulence of the liquid with the bubble-induced viscosity and the turbulent dispersion the fourth, the choice of
precision (64-bit, 32-bit, or the mixed-precision pressure solve) with a pressure solve that falls back by itself the fifth, and the
transport of a population balance's size classes with the Sauter mean diameter in the forces the sixth, the break-up and coalescence
of those classes the seventh, the heat between the phases the eighth, and the gas that expands with the pressure the ninth.

| On the GPU | On the CPU only (named when the run is refused) |
|---|---|
| walls, slip and symmetry sides, empty patches (2-D columns and a distorted 3-D box are tested) | the turbulence models other than k-ω SST (the k-ε family, Wilcox's k-ω, the detached-eddy and large-eddy variants), and the SST's curvature correction, quadratic constitutive relation and rough walls |
| inlets (each phase's velocity and the fraction coming in), pressure outlets (what flows back in carries the patch's fraction), degassing surfaces (the gas leaves, the liquid's level swells and settles); a case may have all three | periodic faces and mesh interfaces |
| the ledger of the volumes of each phase that came in and left, the hold-up and the imbalance, the level flux of the degassing surface | |
| laminar flow, or the k-ω SST model of the liquid (wall treatment as on the CPU); one bubble or particle diameter at constant densities | |
| gas that expands (an ideal gas whose density follows the absolute pressure and, with heat, its own temperature): its mass carried with the dispersed phase's flux and its ledger, the dilatation and the compressibility in the pressure equation, the bubbles' diameter that follows the density, the pressure level held in the highest cell or the degassing surface's level flux with the expansion in it; with the size classes and their sources, the SST model and the heat; in 64-bit numbers, with the mixed-precision pressure solve, and in 32-bit numbers where the case has no heat | gas that expands with heat in 32-bit numbers (refused by name: the heat's reason, see the table of the precisions) |
| the size classes of a population balance (2 to 40 in the case file, up to 64 on the device where there is no break-up or coalescence), carried with the gas, with the inlets' own bubble sizes, and the Sauter mean diameter of every cell in all the forces | |
| the break-up and coalescence of the classes (Luo and Svendsen's and the constant break-up, Prince and Blanch's and the constant coalescence), with the dissipation rate of the SST model or the floor | |
| the heat between the phases in 64-bit numbers (or with the mixed-precision pressure solve): the temperature of each phase with its convection and conduction, the five thermal conditions of the patches (adiabatic, a wall's temperature, heat flux and convection, the inlet's temperatures), the exchange of Ranz and Marshall or with a constant Nusselt number, the population balance's sources ahead of it | heat between the phases in 32-bit numbers (refused by name, with the reason: see the table of the precisions) |
| 64-bit numbers, 32-bit numbers, and the mixed-precision pressure solve (64-bit state, 32-bit multigrid cycle): a choice made when the device solver is built, not a feature of the case | |
| Sato's bubble-induced viscosity, the turbulent dispersion of Burns and of Lopez de Bertodano, the liquid's eddy viscosity in the dispersed phase | |
| all five drag laws and the packing limit's growth of the drag; virtual mass with its convective parts | |
| the lift force (none, a constant coefficient, or Tomiyama's, which changes sign with the bubble's size) and Antal's wall lubrication | |
| the time step from the Courant number (`max_dt`, `courant`), read off the device at no extra cost between steps | |
| the volume fraction's sub-cycled transport, the momentum of both phases, the partial elimination of drag, the pressure equation with three correctors, the first step's projection | |

Each step costs the host 7 submissions and read-backs (the volume fraction's, two for each of the three pressure
solves: measured on a column of 256 cells, in both precisions, with the ledger summed
on the device and coming back with the volume fraction's read-back), and one more of each with turbulence (the solves of k and ω); the
first step costs 14 or 15 (15 or 16 with turbulence), and a flow whose pressure solves change in their iteration counts now and then costs one more;
the pressure equation is solved by conjugate gradients with the
aggregation multigrid cycle on the device and goes down a ladder when that does not work: Jacobi-preconditioned conjugate gradients, and then
BiCGStab. A hierarchy that does not suit the matrix or does not fit the device hands the rest of the run to the conjugate gradients; a solve
that does not meet its stopping rule goes down a rung for that solve alone; a solve that no method can finish is counted and flagged in
`pressure_report()` and the step completes with the best pressure it has, as the CPU's does at its iteration limit. A population balance
adds dispatches to a step and no submission or read-back (see below), and so does gas that expands (see below); heat between the phases adds one submission and one read-back (see below). `GpuTwoFluid::to_host` gives the CPU the device's state (a
checkpoint, output, or a host step from there: the ledger and the level flux of the degassing surface go with it), and `load` takes a
host state back; `volumes`, `holdup` and `imbalance` are the CPU's.

The lift force and the wall lubrication are the CPU's formulas on the device: the lift force needs the curl of the liquid's velocity, so the
velocity gradient is formed there for it as well, and the wall lubrication uses the distance to the nearest no-slip wall and the direction
away from it, which the host works out once and hands over. The time step is controlled on the device: `max_dt` is the CPU's (the Courant
setting over the larger of the fluxes' Courant number and the speed the flow will reach over the smallest cell), and after a step it costs
nothing, because the Courant number of the fluxes comes back with the numbers the step reads anyway; the same goes for everything the
step reports (the Courant number, the sub-steps, the pressure solve's residuals, the range of the volume fraction, the continuity error).
`to_host` fills every field of the output list of a laminar case (the velocities, the pressure, both volume fractions, the slip velocity,
the interphase drag force, the mixture density) and the pressure force on the walls follows from it, and with turbulence the turbulent
viscosity, the kinetic energy, ω, the wall state and the bubble-induced viscosity as well (`load` takes a host state with turbulence back),
and with a population balance or gas that expands the Sauter mean diameter and the interfacial area density. With gas that expands the field "Density of
\<phase\>" is filled and the rest of the gas's state goes with it (its mass, the dilatation, the compressibility, the pressure the density was taken at, the flag
that says the gas has started and the ledger of its mass), and `load` takes it back. The temperatures of both phases and the interphase heat
transfer are filled when the case has heat.

With turbulence the k and ω equations are advanced after the last pressure correction as on the CPU: one implicit Euler step with the
mixture flux and the liquid's velocity of that correction, by the same device code as the single-phase k-ω SST (`GpuTurbulence`), the two
linear solves side by side in one submission; the old levels of k and ω are stored once per step, before the first correction. The eddy
viscosity of the start of the step is held through the three corrections; it is added to the liquid's viscosity and, when the setting is on,
to the dispersed phase's, and on a no-slip wall the momentum flux takes the turbulence's wall viscosity (the wall treatment's), as the CPU's does.
Sato's bubble-induced viscosity (the setting times the volume fraction, the diameter and the slip speed of each correction's own velocities)
is added to the liquid's viscosity, with or without a turbulence model as on the CPU, and does not enter the equations of k and ω. The turbulent dispersion is a diffusion of the volume
fraction, formed on the device once per step from the eddy viscosity, k, the fractions and the velocities of the start of the step: Burns'
diffusivity is the eddy viscosity over the turbulent Prandtl number and over the larger of the liquid's fraction and 0.2, Lopez de
Bertodano's the coefficient times the liquid's density and k over the drag per fraction. It enters the face flux of every sub-step and the rate
that decides how many sub-steps the step takes, so the device takes the CPU's count.

**The size classes.** The device carries the classes of a population balance: in every
sub-step of the volume fraction's transport each class's volume fraction moves with the dispersed phase's volume flux in the share of the
donor cell, and the classes are then scaled to the cell's new volume fraction, so they keep adding up to it (to round-off in 64-bit
numbers, to 3e-9 in 32-bit ones). An inlet whose bubbles have a diameter of their own brings its own class shares in; gas that comes back
in through any other boundary brings the start's shares. The Sauter mean diameter of every cell is made again at the end of each step's
transport and is the diameter of the drag laws and their Eötvös number, of Sato's viscosity, of the lift force (and the Eötvös number of the
bubble's largest horizontal size, where Tomiyama's coefficient changes sign), of the wall lubrication and of Lopez de Bertodano's
dispersion, as on the CPU. The classes are kept in groups of eight (up to 64 of them where there is no break-up or coalescence kernel and 40 where
there is one: a case with more is refused by name),
and a step costs the host the same submissions and read-backs as without them (7, or 8 with turbulence) with three more dispatches for each
group of eight classes and sub-step and one more for each group for the Sauter diameters: 20 more in a step of 730 on the test column with
ten classes. `to_host` gives the host the classes and
the Sauter diameters (so the fields "Sauter mean diameter" and "Interfacial area density" of a run on the card are filled) and `load` takes
them back, with the inlets' shares as the host has them; a state with other classes is refused by name.

**Break-up and coalescence.** Once in a step, after the transport and before the first pressure correction, the sources of the population
balance move volume between the classes in every cell, with the CPU's own formulas: the dissipation rate of each cell from the SST model's
k and eddy viscosity (0.09 k²/ν_t; none in a laminar run, where only the floor `dissipation_floor` applies), Prince and Blanch's coalescence
rate of every pair of classes and Luo and Svendsen's break-up rate of every class at ten daughter sizes (or the two constant verification
kernels), and the CPU's inner loop of steps of a fifth of the fastest loss time (at most 400), with the new bubbles shared between the two
classes whose volumes enclose theirs so that the gas volume and the number of bubbles are kept; the classes are then scaled to the cell's volume
fraction and the Sauter mean diameters made again, so the forces of the step's pressure corrections have them, as on the CPU. A cell with
less than 1e-12 of gas, or without a dissipation rate where the kernel needs one, is left alone. The sources are in the first submission of
the first pressure correction, so a step costs the host the same submissions and read-backs (7, or 8 with turbulence) and `3 + g` dispatches
more, g being the groups of eight classes (five with ten classes: the dissipation rate, the sources, a flag that makes them run once even
when a pressure solve is refused and run again, and the Sauter diameters of each group). In 64-bit numbers the kernel is the CPU's to
round-off: cell by cell, for random classes at dissipation rates of 1e-4 to 50 W/kg, volume fractions of 1e-9 to 0.4 and steps of 0.1 ms to
1 s, to 3e-15 of the cell's volume fraction for Prince and Blanch's and Luo and Svendsen's kernels and 1e-14 for both with a floor and a
volume scale of the bubbles, and bit for bit for the constant kernels, also where the inner loop runs out its 400 steps; the SST column with both
kernels (30 steps) to 3e-13 in the classes and 1e-11 in every field; and the box with Smoluchowski's constant coalescence and McCoy and
Madras's constant break-up follows the exact solutions as the CPU does (the device's classes equal the CPU's to the last bit). In 32-bit
numbers the classes of the column are within 3e-7 of the CPU's after 20 steps and the cell-by-cell results within 1e-4 but where the
inner loop runs out its 400 steps (tens of W/kg at steps of 10 ms and more, or bubbles of tens of microns at a high gas fraction): the
CPU's last step is then one explicit step several times the stable one, which grows the round-off of 32-bit numbers to 1e-3 and more (2e-3 at most; the CPU's own
arithmetic in 32-bit numbers does the same in the same cells), and a column's runs do not get there.

**Heat between the phases.** The temperatures of the two phases, the heat they exchange (W/m³) and the thermal conditions of the patches are on
the device, with the CPU's formulas. In every step, after the transport and after the population balance's sources (the exchange reads the Sauter
diameter they leave, so the order is the CPU's: transport, sources, heat), each phase's temperature equation is assembled (the time term of the heat
content with the phase's fraction before and after the transport, the implicit upwind convection with the phase's volume flux of the transport, the
conduction between the cells, the patches' conditions) and the two are solved side by side by BiCGStab with the CPU's stopping rule (a normalised
residual of 1e-12, at most 1000 iterations; the CPU takes the conjugate gradients where a matrix is symmetric, and the two agree to the rule); the
exchange then follows in every cell, exact over the step as on the CPU: the mean of the two temperatures weighted by the heat capacities stays and the
difference decays as exp(−Δt/τ), with Ranz and Marshall's Nusselt number or the constant one of the settings and the cell's Sauter diameter. The
conduction is the continuous phase's conductivity plus the eddy part ρ c_p ν_t/Pr_t with the k-ω SST model (the eddy part alone in the dispersed
phase, where the case lets it follow the eddies), and a wall's temperature, heat flux or convection acts on the continuous phase through the wall
treatment's viscosity, as on the CPU. The sources of the population balance are the first dispatches of the heat's first submission, so they run once and
in front of the heat. A case whose table of thermal conditions does not hold one for each patch, a condition with a number the device cannot take (not
finite; a negative heat transfer coefficient) and heat properties that are not positive numbers are named. **A step with heat costs the host one
submission and one read-back more than one without:** 8 and 8 (9 and 9 with SST) against 7 and 7 (8 and 8), with or without a population balance (the
first step 15 to 16 against 14 to 15), and 304 more dispatches in a step of the test column of 6 x 16 cells (559 against 255 laminar, 712 against 399 with
SST): 10 are the assembly and the exchange, the rest are the blocks of iterations of the two solves (6 and 10 iterations a step on average). On the
software device the heat takes 41 to 47 percent of a laminar step (22 to 33 ms of 55 to 76 ms) and 33 to 36 percent of an SST step, since its dispatches are costly
there; what it costs on a card is not measured, and
`phase_times()` has the heat as its own share. **Heat is on the device in 64-bit numbers and with the mixed-precision pressure solve, and is refused by
name in 32-bit numbers** (the table below has the measurements); `to_host` gives the temperatures and the interphase heat and `load` takes them.

**Gas that expands.** The gas of a case with *Gas expansion* (see "Gas that expands" above) is on the device with the CPU's formulas: the density of every cell
from the ideal-gas law at the absolute pressure (the reference pressure, the pressure the solve leaves and the hydrostatic part from the top) and the dispersed
phase's temperature (the heat's where the case has heat, else the setting); the gas's mass, carried in every sub-step of the volume fraction's transport with the
dispersed phase's volume flux and the donor cell's density, with the mass that crossed the boundaries booked in the gas's ledger; the volume fraction from the mass and
the density; the dilatation and the compressibility, which the pressure equation takes as its source and as the implicit response of each correction; the bubbles'
diameter that follows the density (class by class with a population balance) in the forces and their Eötvös numbers; the pressure
level held in the cell highest against gravity where no outlet holds it, and the level flux of a degassing surface with the expansion in it. The order of a step is
the CPU's (the transport, the gas's update, the classes' renormalisation, the population balance's sources, the heat, the correctors), so a case with gas that
expands is accepted where the earlier slices refused it by name. **The gas adds no submission and no read-back to a step**, with or without heat, SST and the size
classes, in either precision (7 and 7 laminar, 8 and 8 with SST or with heat, 9 and 9 with both, the first step 13 to 15, as without the gas); it adds s + 6
dispatches a step, s + 8 with the eight classes of a population balance (one chunk), and one copy of the volume fraction, s being the sub-step slots the transport's plan has
(the last step's count plus one, 3 for a step of 2 sub-steps: the gas's mass moves in each slot, `k_eu_gasadv`; the other six are `k_eu_bsum`, `k_eu_gas`, `k_eu_d32` and `k_eu_gasp`
once in each of the three correctors, and with the classes `k_eu_ctot` and `k_eu_renorm`), that is 9 and 11 on the test column of 6 x 16 cells (264 dispatches against 255, 408 against 399 with SST);
with heat a step with the gas also takes 37 to 46 more dispatches of the heat's own solves than one without (they are not named kernels), because the solves iterate otherwise there. `to_host` gives the gas's density, mass, dilatation, compressibility, the pressure its density was taken at, the flag that
says it has started and the ledger of its mass, and `load` takes them back, bit for bit in 64-bit numbers; `gas_mass` and `gas_mass_imbalance` are the CPU's. **Gas
that expands is on the device in 64-bit numbers, with the mixed-precision pressure solve, and in 32-bit numbers where the case has no heat** (the table below has
the measurements); with heat it is refused in 32-bit numbers for the heat's reason.

**Which precision.** The device runs in 64-bit numbers (the CPU's answer to round-off), in 32-bit numbers (which every card has), or with the mixed-precision pressure solve (the 64-bit state, with the multigrid cycle, the
expensive part of the pressure solve, in 32-bit numbers as the preconditioner of a 64-bit conjugate gradient: the 64-bit answer to the
solve's tolerance). The pressure solve of a 64-bit run stops at the CPU's residual of 1e-12; in 32-bit numbers it stops at an absolute 1e-7:
a tighter rule is reached by the solver but does not bring the result closer to the CPU's, and a rule relative to the first residual leaves
a packed bed 9 percent away. The linear solves of k and ω keep the CPU's rule in 32-bit numbers with the absolute tolerance floored at
1e-7 (an absolute 1e-18 is reached too and agrees no closer after 40 steps). What each class of case may
use, from the runs against the CPU on a software Vulkan device (`fv/tests/gpu_eulerian_f32.rs`; the differences are of every field, each
against its own largest entry):

| Class of case | May use | Measured difference to the CPU | Reason |
|---|---|---|---|
| Dilute bubble column, laminar (a few percent gas: sparger, degassing top or outlet) | 32-bit, mixed or 64-bit | 32-bit 5e-6 (a uniform swarm, 40 steps) to 8e-4 (a column with an outlet, 60 steps); the hold-up, the volumes of the phases and the ledger of what crossed the boundaries 1e-7 or better. Mixed 6e-12 to 1.4e-11 (20 steps), 64-bit 1e-9 and better | The pressure matrix is well conditioned (the face coefficients stay within a factor of 3), so 32-bit gives the statistics a column is run for (hold-up, ledger, profiles) and the fields to a part in a thousand over seconds. Compare a field with a reference below 1e-3 in 64-bit or mixed |
| Dilute bubble column with the k-ω SST model | 32-bit, mixed or 64-bit | 32-bit 4e-5 in every field including the eddy viscosity, k and ω (40 steps); 64-bit 3e-11 | The turbulence's solves keep an absolute floor of 1e-7 in 32-bit numbers; the eddy viscosity, k and ω come out within 4e-5 of the CPU's |
| Columns with the lift force, wall lubrication or turbulent dispersion | 32-bit while the plume is steady; mixed or 64-bit for the pointwise fields of a plume that meanders | Lift and lubrication of 6 mm bubbles 2.5e-6 (100 steps), with SST 6e-6 (40 steps). A plume that meanders (jg 0.02 m/s without the lateral forces) 5e-4 at 100 steps with the hold-up 4e-8 and the ledger 5e-8 | A meandering plume amplifies any difference in the last bits (about a factor of ten in 20 steps once it starts): 32-bit holds the statistics, not the trajectory |
| Bubble column with a population balance (the size classes carried, no break-up or coalescence), laminar or with SST, lift, lubrication and dispersion | 32-bit, mixed or 64-bit | 32-bit: classes 4e-7 (of the largest volume fraction), Sauter diameter 2e-7, every field 1e-4 (30 steps); with SST, lift, lubrication and dispersion 2e-7, 2e-7 and 6e-6 (20 steps). Mixed 4e-13 in the classes, 64-bit 2e-13 in the classes and 1e-10 in every field | The classes move with the volume fraction's flux by the same rule and are scaled to it in every sub-step, so they add up to it to 3e-9 in 32-bit numbers; the Sauter diameter is a ratio of two sums over the classes, good to 2e-7 in 32-bit numbers, where the size classes move the flow by 9e-2 in the test column (a sparger whose bubbles are larger than the water's). Compare the classes and the diameter as the volume fraction |
| Bubble column whose population balance breaks up and coalesces (the published kernels or the constant ones), laminar or with SST | 32-bit, mixed or 64-bit | 32-bit, SST column of ten classes, 20 steps: classes 3e-7 (of the largest volume fraction), Sauter diameter 2e-7, the classes' sum 4e-9 off the volume fraction, every field 8e-6, hold-up 3e-8; the sources alone from a CPU state 1e-7. Cell by cell, 27648 random results (bubbles of 10 microns to 12 mm, dissipation rates of 1e-4 to 50 W/kg, steps of 1 ms to 0.1 s): 27622 within 1e-4 of the cell's volume fraction, 26 (14 cells) 1e-4 to 2.4e-3 off. Mixed 4e-13 (classes, 20 steps), 64-bit 3e-13 (classes, 30 steps) and 1e-11 (every field) | The sources are sums over the classes of one cell and the classes are scaled to the cell's volume fraction at the end, so the volume is kept to 6e-7 whatever happens inside; the counts of bubbles need no scaling down to bubbles of a micron. The 26 results are cells in which the CPU's inner loop runs out its 400 steps (tens of W/kg at 10 ms, or small bubbles at a high gas fraction at 10 ms and 0.1 s), where 32-bit round-off grows to 1e-3 and more as it does in the CPU's own 32-bit arithmetic; the column's runs (up to 0.3 W/kg, steps of 20 ms) do not reach that. Compare the classes as the volume fraction |
| Heated case: the temperatures of both phases with the thermal conditions of walls and inlets and the exchange of heat, laminar or with SST, with or without a population balance | Mixed or 64-bit; **32-bit is refused by name** | 32-bit, measured with the refusal lifted, on the flowing column of 6 x 16 cells (water at 330 K and air at 360 K into a column at 300 K, at most 30 K of difference): the temperatures 1.2e-4 K from the CPU's after 1 step, 4.6e-4 after 20, 7.4e-4 after 40 and 1.3e-3 after 60; the heat balance (what the walls and inlets brought against the change of the stored heat) off by 2.3e-4 of the heat that came in after 20 steps and 5.1e-5 after 60; the SST column 3.6e-4 K at most over 30 steps (3.1e-4 at the end); the flow, the classes and the interphase heat as without heat (1.8e-5 and 2.4e-5 in the fields, 5.5e-7 in the classes, 2.4e-5 in the heat). 64-bit 2.8e-10 K after 30 steps, mixed 1.7e-10 K (20 steps) | The decision asked the temperatures within 1e-3 K and the heat balance within 1e-4 of the heat that came in, and 32-bit numbers fail each at one of the lengths measured (the balance after 20 steps, the temperatures after 60). The temperatures sit near 300 K, where a 32-bit number is 3e-5 K, and every step rounds each cell's heat to that spacing: the drift is about one spacing a step (2e-5 K), whatever the flow is, so a longer run is further off. Temperatures as differences from a reference would be another scheme than the CPU's on absolute temperatures and were not tried |
| Gas that expands with the pressure (*Gas expansion*), without heat, laminar or with SST, with or without a population balance, closed, with a pressure outlet or with a degassing surface | 32-bit, mixed or 64-bit | 32-bit: the gas's kernels alone 2.5e-7 at the worst (the start of the gas, its update, the transport of its mass). One step from the CPU's state (6 x 30 cells, 6 m deep): volume fraction 2.6e-7, density 1.8e-7, mass 1.0e-7, dilatation 2.1e-4, pressure 1.7e-5, velocities 1.8e-4, fluxes 4.7e-4. Runs of 30 to 40 steps (closed, degassing, the classes with the constant kernels, SST with the turbulent kernels): volume fraction 9.7e-7 to 3.6e-6, every field 1.4e-4 to 2.9e-4, pressure 1.7e-5 to 3.0e-5, classes 1.1e-6, **the gas's mass kept to 4.6e-8 of itself at the worst** (the decision asks 1e-6), the sub-steps the CPU's in every step. The CPU test's deep column (20 m, 150 s, 158 steps) on the device alone: **the flux of the gas against the pressure ratio 1.3788 against 1.3871 at 10 m and 2.1799 against 2.2474 at 18 m, the CPU's own numbers (0.6 and 3.0 percent; the decision asks 5)**, the gas's mass kept to 6.3e-8 of itself, the bubbles' diameter ratio to 3.6e-7 of ρ^(−1/3); step by step against the CPU the volume fraction 8.8e-6, the velocities 7.2e-4, the pressure 1.4e-4, the sub-steps the CPU's in all 158 steps. Mixed: the deep column 1.1e-8 in the volume fraction, 5.7e-10 in the pressure, 3.4e-6 in the velocities. 64-bit 1e-11 and better in the runs of 30 to 40 steps, 9.9e-9 (volume fraction) and 3.2e-6 (velocity) after the 158 steps of the deep column | The density comes from a reference pressure of 1e5 Pa and the pressure the solve leaves, where a 32-bit number is 0.01 Pa apart: a relative 1e-7 in the density, which is what the kernels show. The mass moves by the donor rule with the fluxes and is kept to 6e-8 of itself over 158 steps, so nothing drifts; the volume fraction is the mass over the density, a ratio good to a few round-offs. The dilatation is the change of the volume fraction over the step plus the divergence of the dispersed flux, a difference that loses three or four of the seven digits (a few 1e-8 1/s against 5e-4 to 2e-3), so it is good to 1e-4 to 4e-4 of its largest value, and moves the pressure by 1e-5 and the velocities by 2e-4 and no more. The deep column keeps the CPU's flux ratios, which are the physics of the density, to four digits, and its trajectory to 1e-3 in the velocities and 1e-5 in the volume fraction over 150 s; the 64-bit differences after the same run are the plume's amplification of the differences between the two sides' pressure solves, as large in the CPU's own run with its solves stopped at 1e-12 and at 1e-17 (both sides stopped at 1e-17 end 30 times closer). Compare a field with the CPU or a reference below 1e-3 in 32-bit numbers and 1e-5 in 64-bit or mixed ones, the gas's mass and the flux ratios to 1e-4 in any |
| Gas that expands, with the heat between the phases (the gas's temperature is the heat's, and the heat takes the gas's density and diameters) | Mixed or 64-bit; **32-bit is refused by name** (the heat's reason) | 64-bit, 30 steps of the heated outlet column (water at 330 K, bubbles at 300 K to start with and 400 K from the sparger): volume fraction 4.3e-13, temperatures 9.8e-11 K, interphase heat 3.1e-12; the heated SST column with the turbulent population 7.5e-13, 1.4e-10 K and 6.0e-12; mixed pressure solve, 20 steps with the classes, 4.2e-13 and 9.4e-11 K. The gas's own kernels with the heat's temperatures in 32-bit numbers (the refusal lifted) 2.5e-7, as without heat | The refusal is the heat's (temperatures near 300 K are 3e-5 K apart in 32-bit numbers and drift by about 2e-5 K a step: see the heated case above), not the gas's, whose kernels hold in 32-bit numbers with the heat's temperatures as without. A heated column with gas runs in 64-bit numbers or with the mixed-precision pressure solve |
| Packed or settling sand and particle beds (volume fraction above 0.5, towards the packing limit) | Mixed or 64-bit; 32-bit only with the default absolute pressure rule, and for statistics | 32-bit 2e-4 (a box of sand, 100 steps), 1e-4 after 60 and 8e-4 after 150 steps of a packed bed of 400 cells (3 s), 2e-4 (2000 cells, 10 steps); 9e-2 with a relative pressure rule. Mixed 4e-11 (20 steps), 64-bit 1e-10 (100 steps) | The velocities of packed cells react to what the pressure solve leaves; the 32-bit bed is within a part in a thousand but the error grows with time and the margin is thin, so the beds that matter use the mixed solve |

The multigrid hierarchy's structure is built on the host once, in the first step, in the columns and the packed bed (counted per step in
`pressure_report()`); the jumps of the pressure equation's face coefficient at packed sand that the design feared (1e3 to 1e6) do not occur
here, because the drag couples the phases (the largest factor measured between faces is 3). The structure is built again in most steps on a
mesh whose cells are twice as tall as wide, where the coupling across the long faces sits exactly on the aggregation's strength threshold
(0.25); a threshold of 0.15 (`AmgSettings::theta`) or any other shape of cell does not. With `phase_times()` a run can see where a step's time
goes (the transport, the assembly of the equations, the pressure solve, the correction and the turbulence: on the software device the pressure
solve takes three quarters of a laminar step). **Not measured:** how much faster a card runs 32-bit numbers than 64-bit and mixed ones (the
64-bit units of consumer cards run at a small fraction of their 32-bit rate); that comes with the speed measurements of the port, and may
move the lines of the table.

How well it agrees: the automated tests (`fv/tests/gpu_eulerian.rs`, `fv/tests/gpu_eulerian_open.rs`, `fv/tests/gpu_eulerian_forces.rs`,
`fv/tests/gpu_eulerian_turb.rs`, `fv/tests/gpu_eulerian_pop.rs`, `fv/tests/gpu_eulerian_popsrc.rs`, `fv/tests/gpu_eulerian_heat.rs`, `fv/tests/gpu_eulerian_gas.rs`) compare
the device with the CPU on a software Vulkan device with 64-bit numbers. The drag laws agree to 1.8e-15 relative (16016 values over
the fraction, the slip speed and the packing limit); from the same state the volume fraction's transport
gives the same sub-steps and the same fractions to the last bit, the operators, their H, the elimination
and the pressure matrix agree to 1.1e-15 of the largest entry, and one pressure correction to 1.7e-12 in
the fluxes and 2.8e-14 in the pressure. Over a run on the CPU's time steps the fields agree to 1e-12 after
40 steps of a uniform swarm (its slip within 1e-6 of the drag law's, as on the CPU), to 1.1e-10 after
100 steps of settling sand (each phase's volume constant to 3e-15, nothing clipped), to 8e-12 after 10 steps of a column of 2000
cells, and to 6.5e-12 after 20 steps of a distorted 3-D box under a tilted gravity. With open boundaries: the bubble column of the CPU's
test (8 x 32 cells, a sparger and a degassing top) agrees to 5.6e-10 in every field over 60 steps, its hold-up to 8e-16 and the six
entries of its ledger to 1.2e-14 of what crossed, and the volumes of the phases are what the ledger says to 3e-15; the same column open
through a pressure outlet to 5.2e-10 (hold-up 1.8e-14); sand settling under an outlet that the water enters as well as leaves to 7e-11; a
distorted 3-D box with a sparger, a degassing side and an outlet, and the same closed at the top, to 6e-12; the transport from a state
whose boundary fluxes go both ways (one to 108 sub-steps) is the CPU's to the last bit in the fractions and fluxes and to 1.3e-14 in the
ledger, and the five sums that make the level flux of the degassing surface agree to 2e-16. The differences that grow are those of the linear
solves, which stop at a residual of 1e-12 on both sides (the largest, the continuous phase's flux measured against its own largest
entry, is the CPU's: a device solve to 1e-15 leaves it where it is). With the lift force and the wall lubrication: the lift
coefficient of the three models agrees to 1.7e-15 relative (2941 values, every branch of Tomiyama's model); the assembly of a corrector
from a swirling flow between walls, in a box without a no-slip wall, and in a distorted 3-D box under a tilted gravity, for every
combination of virtual mass, lift model and lubrication, to 3.9e-15 of the largest entry, and one pressure correction to 2e-13 in the
fluxes and 3e-12 in the pressure; the bubble column of the drift-flux test (bubbles of 6 mm, the lift force and the lubrication on, both
gas flows, 100 steps) agrees to 3.6e-12 in every field, its hold-up to 8e-15 and the force on the walls to 3e-15 N, and without
the two forces the same steps end far from it (the liquid's velocity by as much as itself), so the forces are in play; a distorted 3-D box under a tilted gravity, with a
constant lift coefficient and with Tomiyama's, agrees to 4.3e-12 over 20 steps. The CPU test's own run (6 s, about 400 steps) on the device
alone, with the device's own time-step control, holds up 7.0 % and 8.5 % less gas than Zuber and Findlay's relation with Ishii's constants at
the two gas flows (the CPU test allows 12 %), the same as the CPU's run to 1.2e-13, and the two controls' time steps differ by 1.6e-12.
`max_dt` of the device is the CPU's to the last bit on a state at rest with an inlet, on a developed column and on a state with large
fluxes on the empty faces (which no sum may count). With turbulence: the dispersion's diffusivity of both
models is the CPU's formula to the last bit in the cells (192 cells with volume fractions from 0 to 1, the liquid's fraction on both sides
of its floor of 0.2, eddy viscosities from 0 to 0.5 m2/s, k from 0 to 4 m2/s2, slips from 0 to 20 m/s) and agrees to 4e-16 on the faces;
the transport with it takes the CPU's number of sub-steps (up to 149) and agrees to the last bit in the fractions; the viscosities of the cells and of the wall faces, the operators and H from a
common state of a turbulent column are the CPU's to the last bit, one pressure correction agrees to 7.5e-12 in the fluxes and 6.0e-12 in the
pressure, and one update of k and ω to 4.5e-13 in the eddy viscosity. The turbulent bubble column of the CPU's test (8 x 32 cells, k-ω SST,
Burns' dispersion, Sato's viscosity, a sparger, an outlet, 40 steps) agrees to 6.3e-13 in the volume fraction, 4.3e-12 in the eddy viscosity
and 2.7e-11 in the liquid's flux (against its own largest entry), the hold-up to 1.1e-15 and the ledger to 3.3e-13, with the same number of
sub-steps in every step; with Lopez de Bertodano's dispersion and the eddy viscosity in the dispersed phase, and with the lift force and
the wall lubrication, the differences are as small, a run three times as long (2.25 s) stays within 1.5e-11, and a distorted 3-D box under a
tilted gravity agrees to 1.9e-12 in the eddy viscosity. These comparisons take the linear solves of k and ω to the tightest tolerance on both
sides; with the production stopping rule (the residual down to a tenth of its initial value, which the two solvers reach at different
iterates) the 40 steps agree to 8.6e-8 in the volume fraction, 9.2e-7 in the velocities and 2.4e-5 in the eddy viscosity, with the same number
of sub-steps in every step. With a population balance (ten classes from 1.5 to 9 mm, a sparger of 5.5 mm bubbles into water that starts with 3 mm ones):
from one stirred state with fluxes of both signs on every face, two inlets of their own bubble sizes, empty, nearly empty and full cells, the
transport gives the CPU's count of sub-steps (1 to 108), and the volume fraction, every class and the Sauter diameter equal to the last bit (with
2, 8, 9, 17 and 64 classes too); the bubble column of 8 x 32 cells over 30 steps agrees to 1e-10 in every field, 2e-13 in the classes and
5e-14 in the Sauter diameter, with the classes adding up to the volume fraction to 7e-18, and with the k-ω SST model, the lift force, the lubrication and Lopez de
Bertodano's dispersion (20 steps) to 1e-11, 4e-13 and 4e-14, and a distorted three-dimensional box under a tilted gravity (12 steps) to 2e-12,
1e-13 and 1e-14; the same cases without the size classes end 9e-2 (with SST 1.3e-1, in the box 6e-2) away in the volume fraction, so the Sauter
diameter is in the forces. With break-up and coalescence in the same column (the k-ω SST model, Luo and Svendsen's and Prince and
Blanch's kernels, with the SST's own dissipation rate and with a floor of 0.3 W/kg, 30 steps) the fields agree to 1e-11, the volume fraction
to 5e-13, the classes to 3e-13 and the Sauter diameter to 5e-14, with the same sub-steps in every step, and the same case without the sources ends 4e-2
to 5e-1 away in the classes, so the sources are in the run; from the state of the CPU's column after 8 steps one step of the sources gives the
classes to 2e-16 and the dissipation rate to the last bit. Each
of the models moves the CPU's own result by far more than that (over 30 steps the volume fraction differs by 8.4e-4 without Burns'
dispersion, by 5.3e-3 without Sato's viscosity, by 7.7e-5 without the eddy viscosity in the dispersed phase and by 9.2e-5 without Lopez de
Bertodano's dispersion), so the agreement shows they are on the device. With heat between the phases (`fv/tests/gpu_eulerian_heat.rs`): the exchange alone agrees with the CPU's formulas on a table of 28800 cells (volume fractions from 0
to 0.6, particle Reynolds numbers from 0 to 1e4, Prandtl numbers 1 to 10, steps from 1e-4 to 100 s, both Nusselt numbers) to 1.2e-14 of the cell's temperature
difference, and uniform sand in water at 50 K more relaxes with the analytic time constant to 1.4e-13 (the weighted mean stays to 3e-12 K, and the
device's run is the CPU's to 0.0 K). From the CPU's state after 8 steps of a closed laminar column one step of the transport and the heat gives the temperatures
to 9.1e-13 K and the heat to 2.5e-14 of its largest entry; each thermal condition of the walls (a temperature, a heat flux of either sign, convection, and the
four sides with one each) to 8.5e-13 K, where each moves the continuous phase's temperature by 2e-2 to 2.4e-1 K against the adiabatic column; an inlet
with a pressure outlet and walls 1.2e-11 K; sand through an inlet, its phases 23 K apart, 2.4e-10 K (the host's own linear solve stops at a residual of
1e-12 and that sets the difference: with 1e-16 on both sides the two agree to 2.8e-13 K); the k-ω SST column, whose eddy diffusivity of heat is 82 times the
molecular one, 4.1e-12 K, with and without the eddy part in the dispersed phase (the two settings differ by 3.6e-7 K, so the setting is in the answer); and the population
balance's sources ahead of the heat 1.7e-13 K, where the heat ahead of the sources ends 6.4 K away. Over 30 steps on the CPU's time steps (a column of 6 x 16 cells
with water at 330 K and air at 360 K coming in to a column at 300 K, a pressure outlet, temperatures spread over 28 K): a laminar column with a wall at 310 K, a heat flux of
2e4 W/m² and the constant kernels of a population balance agrees to 2.8e-10 K in the temperatures, 7.0e-12 in the interphase heat and 1.1e-12 in the fields; the SST
column with a convection wall, a wall at 312 K and the kernels of Luo and Svendsen and of Prince and Blanch 9.6e-11 K, 9.3e-12 and 3.6e-13; with the mixed-precision pressure
solve (20 steps) 1.7e-10 K; the sub-steps are the CPU's in every step. The heat balance (the phases' stored heat against what the walls and inlets brought over each
step) closes to 1.0e-12 of the larger of the two on the device and to 3.8e-12 on the CPU, and the device's change of stored heat, heat brought in and error are the CPU's to 5.3e-12.
With gas that expands (`fv/tests/gpu_eulerian_gas.rs`, 64-bit numbers): the start of the gas and its update on 576 cells (the pressure from −2e4 to 5e5 Pa, the dispersed phase's temperature from 270 to
420 K, volume fractions from 0 to 0.6, 85 cells at the clamp, 83 empty, the dilatation from −329 to 411 1/s) are the CPU's to the last bit in every field, and the transport of the gas's mass over 5184 cells and 20880
faces with fluxes of both signs, two inlets, an outlet and a wall gives the mass to the last bit and what crossed the boundaries to 4.2e-16. From the CPU's state after 12 or 16 steps of a column of
6 x 30 cells, 6 m deep (the gas expands by 1.6 from the floor to the top), one step of the transport, the update, the sources, the heat and a correction agrees in the volume fraction, the density,
the mass, the dilatation and the compressibility to the last bit, in the pressure to 2.5e-13 and in the velocities to 3.2e-11 (the fluxes to 7.5e-11: the two sides' linear solves stop at a residual
of 1e-12, and stopped at 1e-17 on both sides the seven stages agree to 2.3e-14 in the pressure, 4.5e-13 in the velocities and 1.8e-12 in the fluxes at the worst): the outlet column, the closed column with its level held in the top cell, the degassing surface, the heated column, the population balance,
the SST column, and the SST column with the turbulent kernels and heat; without the gas's terms in the pressure equation the CPU's own pressure of the same step ends 7 to 9 percent away (the dispersed
velocity 1.0 to 2.9 percent), so they are in play. Over 20 to 40 steps on the CPU's time steps the closed column agrees to 7.9e-13 in the volume fraction and 2.5e-11 in the fields (the hold-up equal to 10 digits, the pressure of the top cell to 9), the degassing surface to 1.2e-13 and 2.7e-11
(the level flux to 5.1e-13), the population balance with the constant kernels 1.4e-13 (the classes 7.0e-14), the SST column with the turbulent kernels 2.8e-13, the column with heat 4.3e-13 and 9.8e-11 K, the heated
SST column with the turbulent population 7.5e-13, 6.8e-13 in the classes and 1.4e-10 K; the volume fraction is the gas's mass over its density to the last bit, the gas's mass is kept to 4e-16 of itself, and the
sub-steps are the CPU's in every step. The CPU test's deep column (2 x 40 cells, 20 m of water, air bubbles of 4 mm sparged at 2 percent, a pressure outlet, 150 s in 158 steps) on the device alone has the CPU's
flux of the gas against the pressure ratio (1.3788 against 1.3871 at 10 m, 2.1798 against 2.2474 at 18 m), the gas's mass kept to 4.5e-16 of itself and the diameter ratio 1.30986 against ρ^(−1/3) to 4.0e-8; step by step
against the CPU `max_dt` agrees to 9.3e-12, the sub-steps are the same in all 158 steps (519 in all), the ledger agrees to 2.1e-14, and the fields grow from 5.5e-16 (volume fraction) and 9e-14 (pressure) after the first step to 9.9e-9 in the volume
fraction, 3.2e-6 in the liquid's velocity and 5.4e-10 in the pressure at the end: that is the plume's, not the scheme's, since the CPU's own run with its pressure solves stopped at 1e-12 and at 1e-17 differs
from itself by 9.5e-9, 3.1e-6 and 5.1e-10 (the plume that reaches the top amplifies the differences of the two sides' solves: the volume fraction's grows from 5.5e-16 after the first step to 9.9e-9), and with both sides'
solves stopped at 1e-17 the device ends 30 times closer (3.4e-10, 1.1e-7 and 1.9e-11). With the mixed-precision pressure solve the same run agrees to 1.1e-8, 3.4e-6 and 5.7e-10.
**Not
measured:** the speed on a real graphics card (a software device says nothing about it), runs with heat on meshes of more than 96 cells (one heat stage is measured on a mesh of 4900 cells: 2.6e-11 K) and runs of more than 30 steps in 64-bit numbers with heat; with gas that expands also columns deeper than 20 m or with a pressure ratio above 2.9, runs of the deep column of more than 158 steps, three-dimensional meshes and meshes of more than a few thousand cells, and gas in 32-bit numbers on a card whose exponential and logarithm (the density and the diameters' cube root rest on them) are not the software device's.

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
  (0.0193 against 0.0201);
* a checkpoint continues the run exactly;
* second round (`--test eulerian_second`): runs without the new options are unchanged bit for bit
  (fingerprint of a one-diameter bubble column); coalescence alone in a closed box keeps the gas
  volume to round-off (relative change below 10⁻¹²) and grows d₃₂ from 3.07 mm to 5.43 mm; break-up
  alone keeps the volume, multiplies the number of bubbles by 8 (2.83 to 23.5) and takes d₃₂ from
  6.14 mm to 3.42 mm; uniform sand at 300 K in water at 350 K relaxes with the Ranz–Marshall time
  constant (0.2796 s) to a relative difference of 10⁻¹³ with the weighted mean unchanged; in a 20 m
  column fed at the bottom the gas volume flux grows with height as p(bottom)/p(height) (2.18
  against 2.25 at 18 m, 1.38 against 1.39 at 10 m) and the gas mass balance closes to 10⁻¹⁷ kg;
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
  Ishii's (1977) constants, −7.0 % and −8.5 % at j_g = 0.01 and 0.02 m/s (+1.0 % with the lift and wall-lubrication forces off);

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
* **On the graphics card** laminar flow and the k-ω SST model with walls, inlets, pressure outlets and degassing surfaces run for now, with
  the lift force, the wall lubrication, the bubble-induced viscosity and the turbulent dispersion, in 64-bit or 32-bit numbers or with the
  mixed-precision pressure solve (see "On the GPU", which says which precision suits which case), and with the size classes of a population
  balance carried with the gas and their break-up and coalescence (up to 40 classes with a kernel, 64 without), and with the heat between the
  phases in 64-bit numbers or with the mixed-precision pressure solve (not in 32-bit numbers: the temperatures of a heated column drift from the CPU's by more than
  a thousandth of a kelvin in 60 steps there), and with gas that expands (in 64-bit numbers, with the mixed-precision pressure solve, and in 32-bit numbers
  where the case has no heat); everything else (the other turbulence models, periodic faces and interfaces) runs on the CPU,
  with the reason named.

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
