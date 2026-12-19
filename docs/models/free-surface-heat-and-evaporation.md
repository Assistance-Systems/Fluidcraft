<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Heat with a free surface, evaporation and condensation

Status: **implemented, not validated yet.** On the smoke tests below the model conducts heat
across a layer of water under air as the exact series resistance, keeps the energy of a
sloshing tank to round-off, and grows a vapour layer on a superheated wall as the Stefan
problem says (4.6 % of the growth off on 20 cells, 1.9 % on 40, 0.8 % on 80, mass and energy
conserved to round-off); the validation cases in this page have not been run. Treat results as
qualitative until they are.

## What it does

**Heat with a free surface.** A free-surface (volume-of-fluid, VOF) run can carry a temperature:
one temperature for the two fluids, as one velocity, each fluid with its own density, specific
heat and conductivity from its material. Walls can be held at a temperature or given a heat
flux (adiabatic otherwise), inlets bring fluid at their temperature, and openings (outlets, a
calm sea) take back what flows in at theirs. Gravity acts on the density difference of the two
fluids as before; buoyancy inside each fluid (Boussinesq) is optional. Use it for tanks and
pools that are heated or cooled, hot liquid poured into a mould, cooling by a film of water, and
as the base of evaporation and condensation.

**Evaporation and condensation (Lee model).** When the gas is the liquid's own vapour (water and
steam), the liquid evaporates where it is hotter than the saturation temperature and the vapour
condenses where it is colder. The new vapour takes room (water boiling at 1 atm swells 1600
times) and pushes the liquid away; the latent heat comes out of, or goes into, the energy
equation. Mass and energy are conserved. Use it for film boiling on a hot wall, a vapour layer
or bubble growing in superheated liquid, film condensation on a cold wall, and flashing or
condensing at a free surface.

Runs without heat are bit for bit what they were before this model existed.

**Properties that follow the temperature.** A fluid's material can give its viscosity,
conductivity or specific heat a law of the temperature (Material.laws, as in
[Material properties](material-properties.md)): water's viscosity falls to a third from 20 to
80 °C. The free-surface run then takes each fluid's value at each cell's temperature and mixes
the fluids by the volume fraction as it mixes the constant ones: the momentum equation's
μ = α μ_l(T) + (1 − α) μ_g(T) in the cells, on the faces and in the wall shear; the conductivity
of each fluid in the laminate rule of the conduction; and the specific heats through each
fluid's enthalpy ∫ c_p dT, so the energy equation conserves ρ h (the specific heat is taken at
the temperature the step starts from: the energy balance closes to the change of c_p within one
step, about 10⁻⁵ of the energy turned over in the tests; with a viscosity or a conductivity law
alone it closes to round-off). The densities stay constant for each fluid, whatever laws the
materials hold. A RANS turbulence model in the run takes the liquid's viscosity μ_l(T)/ρ_l in
every cell and on every wall face
([Local molecular viscosity in the turbulence models](turbulence-local-viscosity.md)). The laws
need heat; without it the properties stay constant (the case check says so). Runs whose
materials have no law are bit for bit what they were.

STAR-CCM+ calls these the energy model (segregated fluid temperature) with the VOF multiphase
model and the "Evaporation and condensation" phase interaction; Fluent the energy equation with
the VOF model and the "Evaporation-Condensation" mass transfer mechanism (Lee model) between the
liquid and the vapour phase.

## Setting it up

Studio: **Physics → (your physics) → Heat and scalars**, with a free surface: tick *Heat
(energy equation)*, then *Evaporation and condensation*. Switched on for water under air, the
phases become *Water at 100 °C* and *Steam at 100 °C* and heat starts at the saturation
temperature. The panel shows the saturation temperature, the latent heat and the two Lee
coefficients (automatic, with why; type a value with its unit to set one), the operating
pressure, and whether the saturation temperature follows the local pressure. Wall temperatures
and heat fluxes are set on each wall: **Regions → (region) → (wall) → Heat**.

Command layer and MCP:

```json
{"command": "energy.set", "physics": "Fluid", "energy": {"initial_temperature": 293.15}}
{"command": "evaporation.set", "physics": "Fluid", "evaporation": {}}
{"command": "evaporation.set", "physics": "Fluid", "evaporation": {"reference_pressure": 200000,
  "saturation_law": {"type": "clausius_clapeyron"}}}
{"command": "evaporation.set", "physics": "Fluid", "evaporation": null}
{"command": "boundary.thermal", "region": "Tank", "name": "Floor", "thermal": {"type": "temperature", "value": 383.12}}
{"command": "value.set", "node": "physics/Fluid/evaporation", "field": "evaporation_coefficient", "value": "5000 1/s"}
```

`evaporation.set` with `{}` takes every automatic value; on a physics without heat it switches
heat on at the saturation temperature; on water under air (or under water vapour) it switches
the fluids to the saturated water and steam. `value.reset` hands a value back to FluidCraft.

| Setting | Meaning | Default |
|---|---|---|
| Starting temperature | of both fluids, K | (the energy model's) |
| Buoyancy | Boussinesq inside each fluid about the reference temperature, besides the density difference | off |
| Wall heat | temperature (K), heat flux into the fluid (W/m²) or adiabatic | adiabatic |
| Inlet temperature | the temperature of the fluid that comes in | the starting temperature |
| Saturation temperature | at the operating pressure, K | **auto**: water's (IAPWS), else asked for |
| Latent heat of vaporisation | J/kg | **auto**: water's (Clapeyron with the IAPWS line), else asked for |
| Evaporation frequency r_e | Lee coefficient, 1/s | **auto**: 10 k T_sat/(ρ_l L Δx²) on the smallest cell, at least 100 |
| Condensation frequency r_c | Lee coefficient, 1/s | **auto**: the same with the vapour's density |
| Operating pressure | absolute pressure at gauge 0, Pa | 101 325 |
| Saturation law | constant; Clausius–Clapeyron with the vapour's gas constant R/M; or a table of [p, T] points | constant |

Built-in fluids (saturation at 1 atm, 373.12 K):

| | ρ kg/m³ | μ Pa·s | c_p J/(kg K) | k W/(m K) | β 1/K |
|---|---|---|---|---|---|
| Water at 100 °C | 958.37 | 2.82e-4 | 4216 | 0.679 | 7.5e-4 |
| Steam at 100 °C | 0.5976 | 1.227e-5 | 2080 | 0.0251 | 1/373.12 |

Densities from the IAPWS saturation equations (Wagner & Pruß 1993), specific heats from
IAPWS-95 (Wagner & Pruß 2002), viscosities from IAPWS 2008 (Huber et al. 2009),
conductivities from IAPWS 2011 (Huber et al. 2012); the expansion of the liquid from
Incropera et al. (2007, Table A.6), the vapour's as an ideal gas. The saturation temperature
and latent heat at another operating pressure follow the IAPWS saturation line (1 MPa: 453.03
K and 2.0147 MJ/kg).

## What a run gives

* Fields: **Temperature** (K), and with evaporation **Mass transfer rate** (kg/(m³·s),
  positive where liquid evaporates, negative where vapour condenses); on the boundaries **Wall
  heat flux** (W/m², into the fluid) and **Wall temperature** (K).
* Run notes: `heat (free surface): temperature … K to … K; heat in through walls and inlets … W
  now, … J since the start; energy balance error … J (… of the energy turned over)`; with
  evaporation, the saturation temperature, latent heat and coefficients used (and whether they
  were automatic, for which cell size), then `… kg evaporated and … kg condensed since the start
  (net … kg); surface within … K of saturation; α clipping … m³ of liquid`.
* The residual list has the *energy balance error*: what the energy of the run differs from what
  it started with plus what came in. It stays at round-off.
* Checkpoints keep the temperature and the evaporation's state, so a run continues exactly.

## Equations

**Energy.** With θ = T − T_ref (T_ref the saturation temperature with evaporation, the starting
temperature without), the one-temperature energy equation of the mixture is

    ∂(C θ)/∂t + ∇·(C u θ) − ∇·(k ∇T) = −ṁ L,      C = α ρ_l c_l + (1 − α) ρ_g c_g,

the volume-fraction weighted heat capacity C per volume of the one-fluid VOF energy equation
(Kharangate & Mudawar 2017, §4). It conserves E = C θ + (1 − α) ρ_g L: with enthalpies measured
from the liquid at T_ref the latent heat at another temperature follows Kirchhoff's law without
another term.

**Conductivity at the surface.** Where the surface cuts a cell the two fluids lie in layers
across its normal n = ∇α/|∇α|: heat crossing the layers sees them in series, heat along them in
parallel. Wiener (1912) showed these are the bounds of any mixture; a laminate has the tensor
k_∥ (I − n n) + k_⊥ n n (Milton 2002). Along a face normal e a cell takes

    k = k_∥ (1 − (n·e)²) + k_⊥ (n·e)²,   k_∥ = α k_l + (1 − α) k_g,   1/k_⊥ = α/k_l + (1 − α)/k_g,

(the average over all directions, (n·e)² = 1/3, where α has no direction) and a face the
distance-weighted harmonic mean of its two cells (Patankar 1980, §4.2-3). A layer of water under
air conducts exactly as the series resistance of the layers, whether the surface lies on a face
or in a cell. A k-ω SST run (the free-surface solver runs laminar flow or k-ω SST) adds the eddy
conductivity C ν_t/Pr_t. At a no-slip wall face it takes the eddy viscosity of the wall law
instead, ν_w − ν, the one in the wall's momentum flux (zero with the low-y+ treatment), with the
same constant turbulent Prandtl number: the wall cell's own ν_t is the cell centre's, about
κ u_τ d in the log layer, and over the whole half cell it would carry the wall heat flux far above
the wall law's. The wall heat flux, the energy balance and the wall temperature that a given heat
flux leaves follow the wall law's conductivity.

**Buoyancy.** The two densities are constant, so gravity acts on their difference, the free
surface, and nowhere else; a heated wall under the surface drives no flow that way. With
buoyancy on, each fluid's density also falls with temperature in the gravity term,
ρ_k (1 − β_k (T − T₀)) (Boussinesq inside each fluid, valid while β ΔT stays below about 0.1:
Gray & Giorgini 1976), as a face flux built like the gravity term so that it balances at rest.

**Lee model** (Lee 1980). In kg/(m³ s), positive where liquid evaporates:

    ṁ = r_e α ρ_l (T − T_sat)/T_sat      where T > T_sat,
    ṁ = r_c (1 − α) ρ_v (T − T_sat)/T_sat  where T < T_sat.

It enters three equations:

* the volume fraction, ∂α/∂t + ∇·(α u) = −ṁ/ρ_l;
* the pressure equation, ∇·u = ṁ (1/ρ_v − 1/ρ_l);
* the energy equation, −ṁ L.

The coefficients r_e and r_c are numerical relaxation rates, not properties. Published studies
used 0.1 to 10⁷ 1/s; De Schepper, Heynderickx & Marin (2009) kept the default 0.1 1/s on a
coarse industrial mesh, and the reviews of Kharangate & Mudawar (2017, §4.2.3) report the
results' sensitivity to it. A surface cell of size Δx stays at saturation only if the Lee term
pulls it back faster than heat crosses the cell. Per kelvin that pull is r ρ L/(T_sat ρc), and
the crossing rate is k/(ρc Δx²). FluidCraft's automatic coefficient keeps a margin of ten:

    r = 10 k T_sat / (ρ L Δx²),   at least 100 1/s,

with k the larger conductivity, ρ the liquid's for r_e and the vapour's for r_c, and Δx the
smallest cell. This is FluidCraft's scale estimate from the model's equations. A fixed
coefficient loses the Stefan problem on fine meshes (100 1/s: 3 % of the growth off on 40
cells, 5 % on 80, 30 % on 160); the automatic one converges.

**Saturation temperature.** It is constant, or follows the absolute pressure p = p_op + p_gauge.
The Clausius–Clapeyron option integrates the relation from the operating point,

    1/T_sat = 1/T_ref − (R/L) ln(p/p_ref),

for an ideal-gas vapour with the liquid's volume neglected and L constant (e.g. Çengel & Boles,
*Thermodynamics*, ch. 12). It is within a kelvin of IAPWS at 2 atm. The table option
interpolates [p, T] points linearly in ln p.

## How it is solved

In [`fv/src/vof/heat.rs`](../../fv/src/vof/heat.rs) and
[`fv/src/vof/lee.rs`](../../fv/src/vof/lee.rs), once per time step, after the volume fraction
has moved:

1. **Convection by the α step's own fluxes.** A face's heat-capacity flux is
   F = ρ_g c_g φ + (ρ_l c_l − ρ_g c_g) φ_α, from the volume flux φ and the α flux φ_α of the step
   just taken (as the momentum equation builds its mass flux; Rusche 2002). The time term uses C
   from α before and after that step. C V then changes by exactly −Δt Σ F, so a uniform
   temperature stays uniform. With upwind face temperatures the matrix keeps Patankar's (1980)
   rules, so the temperature stays bounded.
2. **Implicit latent heat.** The α step used the rates of the last pressure solve. The energy
   equation takes the latent heat of the next rates implicitly, ṁ = K (T − T_sat), with the
   slope K of the branch (evaporating or condensing) of each cell's new temperature; a few
   passes settle the branch. Heat that reaches the surface in a step is spent there, however
   long the step. With rates from the step before, heat crossed the surface cell in a long step
   and boiled the liquid ahead of it, leaving liquid behind in the vapour: 21 % of the Stefan
   problem's growth off on 80 cells at 10 ms steps.
3. **Pending mass.** The mass whose latent heat a solve took is pending until the next α step
   converts it, and E counts it. Whatever that step does not convert goes back into the next
   energy solve: what the step limit holds back, and the effect of a changed time step. Energy
   is conserved to round-off.
4. **Step limit.** A cell converts no more liquid (or vapour) in a step than it holds:
   |ṁ| Δt (α/ρ_v + (1 − α)/ρ_l) ≤ α for evaporation (1 − α for condensation). The limit leaves
   every rate the cell can afford untouched.
5. **No liquid made up.** In the step a surface cell runs dry, the liquid it pushes out and the
   liquid it evaporates can come to more than it held. The missing liquid is taken back from the
   α fluxes of the faces it flowed out through, out of the neighbours that received it. Nothing
   is clipped into existence; the clipped volume the notes report stays at round-off.
6. **The pressure equation** gets the volume source ṁ (1/ρ_v − 1/ρ_l) V of the new rates. The
   momentum equation's continuity correction covers it. A run with evaporation steps through
   time with backward Euler (first order), as cavitation does.

## Checks and advice

Case checks (block a run when they are errors):

| Rule | Severity | When |
|---|---|---|
| `energy.free_surface` | error | heat with more than two fluids, cavitation, waves, an overset hull zone or radiation (fix: switch heat, or radiation, off) |
| `energy.material` | error | a fluid of a free surface without heat properties (fix for water vapour: the saturated water and steam) |
| `lee.invalid` | error | a value below zero, or a bad saturation law |
| `lee.one_fluid` | error | evaporation on a physics with one fluid (fix: water and steam) |
| `lee.no_energy` | error | evaporation without heat (fix: heat at the saturation temperature) |
| `lee.unknown_saturation`, `lee.unknown_latent_heat` | error | a liquid other than water without them (fix: water's at 1 atm) |
| `lee.gas_not_vapour` | warning | the gas is not the liquid's vapour (air): the Lee model does not compute evaporation into air |
| `lee.cavitation` | error | evaporation together with cavitation: two models of the same boiling |
| `lee.multiphase` | error | evaporation with more fluids |

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.lee.coefficient` | a coefficient set by hand turns a surface cell into vapour (or liquid) less than ten times as fast as heat crosses it (warning below once): the surface drifts off saturation and the result depends on the mesh (fix: automatic) | Lee 1980; Kharangate & Mudawar 2017; FluidCraft's Stefan problem test |
| `bp.lee.wall_boiling` | a wall 5 K to 120 K above saturation, or giving more than 10⁴ W/m²: nucleate (or transition) boiling, which is not modelled | Nukiyama 1934; Incropera et al. 2007, §10.3; Rohsenow 1952; Kurul & Podowski 1990 |
| `bp.lee.time_step` | a time step set by hand longer than a vapour (condensate) film one cell thick takes to grow by a cell, ρ L Δx²/(k ΔT) (fix: a time step below it) | Alexiades & Solomon 1993; Welch & Wilson 2000; Courant, Friedrichs & Lewy 1928 |

## Boiling on walls is not modelled

Bubbles that nucleate at a heated wall, grow and leave it are not modelled. These are
nucleate and transition boiling, between about 5 K and 120 K of wall superheat for water at
1 atm (Nukiyama 1934; Incropera et al. 2007, §10.3). Their sites are cavities far smaller than
any cell. Solvers model them with a wall heat partitioning (the RPI model of Kurul & Podowski
1990) or a correlation (Rohsenow 1952); FluidCraft has neither. A wall above saturation here
heats the liquid by conduction, and the Lee model evaporates the liquid where it is superheated,
so where liquid touches such a wall its heat transfer is far too low. The advisor says so
(`bp.lee.wall_boiling`). Film boiling, a continuous vapour film on a very hot wall, is resolved
by the free surface (Welch & Wilson 2000).

## Limitations

* Two fluids only: no heat with more fluids, cavitation, waves, an overset hull zone or thermal
  radiation (the case check refuses them).
* The conduction has no non-orthogonal correction (exact on orthogonal meshes).
* With k-ω SST, the heat flux at a wall with a wall law (all y+ and wall functions) takes the
  momentum wall law's eddy viscosity over a constant turbulent Prandtl number. The
  single-phase solver's thermal wall law (Kader) is not used, so the Stanton number at such a
  wall is not validated; with the low-y+ treatment the wall conducts laminar.
* Walls take a temperature, a heat flux or none. There is no convective condition with a heat
  transfer coefficient, and no conduction into solids (conjugate heat transfer is single-phase).
* Both densities are constant, whatever laws the materials hold: the vapour does not expand with
  temperature or pressure, and only the Boussinesq option lets the temperature act on buoyancy.
  The laws of the viscosity, conductivity and specific heat act (see above); the Lee model's
  saturation and latent heat stay those of its settings.
* The Lee model's gas is the pure vapour. Evaporation into air (by the vapour's partial
  pressure and diffusion) is not modelled.
* The surface temperature is that of the surface cell; there is no sharp-interface temperature
  condition. Recoil pressure, Marangoni stresses (surface tension's temperature dependence)
  and kinetic interface resistance are not modelled.
* The automatic coefficients take the smallest cell of the mesh; a mesh much finer away from the
  surface gives larger coefficients than needed. That is harmless, as the latent heat is
  implicit.

## Validation cases

| Case | Reference | Compares |
|---|---|---|
| `vof-heat-stratified-conduction` | exact (series resistance) | heat flux and temperatures across water under air |
| `vof-stefan-evaporation` | exact (Stefan problem; Alexiades & Solomon 1993; Welch & Wilson 2000) | vapour layer thickness against time |
| `vof-sucking-interface` | Welch & Wilson (2000), J. Comput. Phys. 160 | interface position of a layer evaporating into superheated liquid |
| `vof-film-condensation` | Nusselt (1916) film condensation on a vertical plate | film thickness and local Nusselt number |
| `vof-bubble-growth-superheated` | Scriven (1959) exact growth; Florschuetz, Henry & Rashid Khan (1969) photographs | bubble radius against time in superheated water |

Quick checks (`cargo test -p fluidcraft-fv --profile fast --test vof_heat`, seconds):
conduction across a stratified layer, energy conservation in a sloshing tank, a hot wall under
the surface with and without buoyancy, unchanged runs without heat, and the Stefan problem on
20 and 40 cells.

## Sources

* Alexiades, V. & Solomon, A. D. (1993), *Mathematical Modeling of Melting and Freezing
  Processes*, Hemisphere, Washington DC.
* Çengel, Y. A. & Boles, M. A., *Thermodynamics: An Engineering Approach*, McGraw-Hill, ch. 12
  (the Clapeyron and Clausius–Clapeyron equations).
* Courant, R., Friedrichs, K. & Lewy, H. (1928), Über die partiellen Differenzengleichungen der
  mathematischen Physik, Math. Ann. 100, 32–74.
* De Schepper, S. C. K., Heynderickx, G. J. & Marin, G. B. (2009), Modeling the evaporation of a
  hydrocarbon feedstock in the convection section of a steam cracker, Comput. Chem. Eng. 33,
  122–132.
* Gray, D. D. & Giorgini, A. (1976), The validity of the Boussinesq approximation for liquids
  and gases, Int. J. Heat Mass Transfer 19, 545–551.
* Huber, M. L. et al. (2009), New international formulation for the viscosity of H2O, J. Phys.
  Chem. Ref. Data 38, 101–125 (IAPWS 2008).
* Huber, M. L. et al. (2012), New international formulation for the thermal conductivity of
  H2O, J. Phys. Chem. Ref. Data 41, 033102 (IAPWS 2011).
* Incropera, F. P., DeWitt, D. P., Bergman, T. L. & Lavine, A. S. (2007), *Fundamentals of Heat
  and Mass Transfer*, 6th ed., Wiley (§10.3, the boiling curve; Table A.6).
* Kharangate, C. R. & Mudawar, I. (2017), Review of computational studies on boiling and
  condensation, Int. J. Heat Mass Transfer 108, 1164–1196.
* Kurul, N. & Podowski, M. Z. (1990), Multidimensional effects in forced convection subcooled
  boiling, Proc. 9th Int. Heat Transfer Conf., Jerusalem, 21–26.
* Lee, W. H. (1980), A pressure iteration scheme for two-phase flow modeling, in Veziroglu,
  T. N. (ed.), *Multiphase Transport: Fundamentals, Reactor Safety, Applications*, Hemisphere,
  Washington DC, 407–431.
* Milton, G. W. (2002), *The Theory of Composites*, Cambridge University Press.
* Nukiyama, S. (1934), The maximum and minimum values of the heat Q transmitted from metal to
  boiling water under atmospheric pressure, J. Jpn. Soc. Mech. Eng. 37, 367–374.
* Nusselt, W. (1916), Die Oberflächenkondensation des Wasserdampfes, Z. VDI 60, 541–546 and
  569–575.
* Patankar, S. V. (1980), *Numerical Heat Transfer and Fluid Flow*, Hemisphere.
* Rohsenow, W. M. (1952), A method of correlating heat transfer data for surface boiling of
  liquids, Trans. ASME 74, 969–976.
* Rusche, H. (2002), Computational fluid dynamics of dispersed two-phase flows at high phase
  fractions, PhD thesis, Imperial College London.
* Scriven, L. E. (1959), On the dynamics of phase growth, Chem. Eng. Sci. 10, 1–13.
* Florschuetz, L. W., Henry, C. L. & Rashid Khan, A. (1969), Growth rates of free vapor bubbles
  in liquids at uniform superheats under normal and zero gravity conditions, Int. J. Heat Mass
  Transfer 12, 1465–1489.
* Wagner, W. & Pruß, A. (1993), International equations for the saturation properties of
  ordinary water substance. Revised according to the international temperature scale of 1990,
  J. Phys. Chem. Ref. Data 22, 783–787.
* Wagner, W. & Pruß, A. (2002), The IAPWS formulation 1995 for the thermodynamic properties of
  ordinary water substance for general and scientific use, J. Phys. Chem. Ref. Data 31,
  387–535.
* Welch, S. W. J. & Wilson, J. (2000), A volume of fluid based method for fluid flows with phase
  change, J. Comput. Phys. 160, 662–682.
* Wiener, O. (1912), Die Theorie des Mischkörpers für das Feld der stationären Strömung, Abh.
  Math.-Phys. Kl. Kön. Sächs. Ges. Wiss. 32, 509–604.
