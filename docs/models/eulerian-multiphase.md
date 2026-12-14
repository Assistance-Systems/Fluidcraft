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
`eulerian.no_degassing` (offers degassing on the top), `eulerian.no_way_out`, and on boundaries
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
`bp.eulerian.crossing_trajectories` (Crowe et al. 2012).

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
* runs without the model are unchanged bit for bit (fingerprints of single-phase, mixture and
  free-surface runs taken before the model went in).

Validation cases (folders under `validation/`, status not-validated until their full runs are
done):

* `eulerian-terminal-slip`: a uniform swarm in a closed column against the exact slip of its
  drag law (the reference values are exact);
* `eulerian-bubble-column-deen`: Deen, Solberg & Hjertager's (2001) square bubble column, Chem.
  Eng. Sci. 56, 6341–6349;
* `eulerian-subsea-bubble-plume`: Milgram's (1983) round bubble plumes, J. Fluid Mech. 133,
  345–376;
* `eulerian-bubbly-pipe-flow`: Wang, Lee, Jones & Lahey's (1987) bubbly upflow in a pipe with its
  wall peak of gas, Int. J. Multiphase Flow 13(3), 327–343.

## Limitations

* **One dispersed phase, one diameter**: no size distribution, break-up, coalescence or mass
  transfer; the gas keeps its density as it rises.
* **Constant densities**, no heat, no gas mixtures, no free surface, no Lagrangian particles
  with the model; the lattice Boltzmann and density-based solvers do not carry it.
* **Transient only**; first-order upwind convection and implicit Euler time stepping; no
  non-orthogonal correction of the pressure equation.
* **Turbulence of the continuous phase only**, not weighted by its volume fraction (exact in the
  dilute limit); no turbulence equations of the dispersed phase.
* **Turbulent dispersion is taken as the drift it causes** where drag balances it (a diffusion
  of the volume fraction), not as an explicit force in the momentum equations.
* **Wall lubrication only at no-slip walls**; forces on walls report the pressure part.
* **Granular beds** are held at the packing limit, not computed: no granular temperature,
  collisions or friction (kinetic theory).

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
