<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Gas mixtures and variable density

FluidCraft's finite-volume solver can carry several gases that mix without reacting (species
transport) and let the density follow the temperature and the composition at low Mach number.
Together they cover gas dispersion: a hydrogen or methane leak in a module, CO2 or propane
slumping along the ground, helium rising from a balloon, a ventilation study with a tracer gas,
a hot plume whose temperature differences are too large for the Boussinesq approximation.

STAR-CCM+ calls this "Multi-Component Gas" with "Non-Reacting Species Transport" and the
"Ideal Gas" equation of state at constant (operating) pressure; Fluent calls it "Species
Transport" with the "incompressible-ideal-gas" density.

## What there is

* **Density models** of a physics (`density.set`):
  * **Constant**: the material's density. Heat with buoyancy and scalars with an expansion
    coefficient still act through the Boussinesq term, as before.
  * **Boussinesq**: constant density except in the gravity term. The temperature's term
    (β of the material) and one term per gas, β_k = M_ref (1/M_k − 1/M_carrier), from the
    molar masses at the starting composition, are added. Good while the density differs by less
    than about 10 % from the surroundings'.
  * **Ideal gas (low Mach)**: ρ = p_ref M_mix / (R_u T) in every cell, with the mixture's molar
    mass 1/M_mix = Σ Y_k / M_k and the temperature from the energy equation (the reference
    temperature without it). p_ref is a fixed absolute pressure (101 325 Pa by default): the
    flow's own pressure changes leave the density alone, so sound waves are not resolved. Any
    density ratio.
  * **Polynomial of temperature**: ρ = a₀ + a₁ T + a₂ T² + … for liquids heated by tens of
    kelvin. Needs the energy equation (it is switched on with the model).
* **Gas mixture** of a physics (`species.set`, `species.add`, `species.remove`): a carrier gas
  (air by default) and N other gases. Each other gas has a transported mass fraction Y_k; the
  carrier takes 1 − Σ Y_k. Each gas has a molecular diffusivity in the carrier (automatic from
  Fuller's correlation, or your own) and the turbulent diffusivity ν_t/Sc_t (Sc_t = 0.7 by
  default).
* **Gas library**: air, N₂, O₂, CO₂, H₂, He, CH₄, NH₃, water vapour, propane, with molar mass,
  specific heat, viscosity, diffusion volume and (for the flammable ones) flammability limits.
  A gas of your own takes `properties` (molar mass, c_p, viscosity, diffusion volume, limits).
* **Mixture properties**: molar mass as above, viscosity by Wilke's mixing rule, specific heat
  mass-weighted, c_p = Σ Y_k c_p,k.
* **Mixture transport** (`species.transport`): the mixture's viscosity, conductivity and
  specific heat and every gas's diffusivity from the gases at the local temperature and
  composition (kinetic theory, Wilke, Mathur–Saxena, NASA polynomials, mixture-averaged,
  constant-Lewis or constant-Schmidt diffusion), with the enthalpy the diffusing gases carry:
  [material-properties.md](material-properties.md).
* **Boundaries** (`boundary.species`, `boundary.mass_flow`):
  * an inlet brings the mass fractions it is given (the gases' starting fractions where it gives
    none); with a mass flow (kg/s) its speed is the one that carries that mass flow at its own
    density, so a leak through a surface is an inlet with a mass flow and the leaking gas at
    mass fraction 1;
  * an outlet lets its composition flow back in where the flow turns inwards (by default the
    starting composition: the surroundings);
  * a wall lets no gas through, unless it is given a composition (an evaporating or absorbing
    surface held at that mass fraction).
* **Release zones** (`release.set`, `release.remove`): a sphere, box or cylinder inside the
  domain that releases a gas at a mass flow (kg/s), spread over the cells whose centres are in
  it, from a start time for a duration (a puff) or to the end of the run. In a steady run a
  zone releases all the time.
* **Fields** (scenes, probes, reports): `<gas> mass fraction` (kg/kg, transported),
  `<gas> mole fraction` (mol/mol), `<gas> concentration` (ppm by volume), `<gas> volume
  percent` (vol-%), `Density` (kg/m³), `Viscosity` (Pa·s, when it varies), `Specific heat`,
  and with flammable gases `Fraction of LFL` (Le Chatelier's rule for several fuels) and
  `Flammable cloud` (1 between the lower and upper limits, 0 elsewhere). A volume-integral
  report of `Flammable cloud` is the flammable cloud volume in m³. Scenes, reports, exports and
  field functions offer these fields, and the physics' passive scalars, before the first run:
  a probe or a volume report on one is accepted when you set it up.

`<gas>` is the library formula (`H2`, `CO2`, `C3H8`) or the name of a gas of your own.

## Equations

Mass, momentum and gases, with the hydrostatic part of the reference density taken out of the
pressure (p_rgh = p − ρ_ref g·x):

    ∂ρ/∂t + ∇·(ρu) = S_m
    ∂(ρu)/∂t + ∇·(ρuu) = −∇p_rgh + ∇·[(μ + μ_t)(∇u + ∇uᵀ)] + (ρ − ρ_ref) g
    ∂(ρY_k)/∂t + ∇·(ρuY_k) = ∇·[ρ (D_k + ν_t/Sc_t) ∇Y_k] + S_k

S_m is the mass released per m³ and second (Σ_k S_k), D_k the diffusivity of gas k in the
carrier (Fick's law for each gas against the carrier).

Fuller's correlation (Fuller, Schettler & Giddings 1966; the form of Poling, Prausnitz &
O'Connell 2001, eq. 11-4.4) gives the automatic diffusivities at the run's temperature and
pressure:

    D_AB = 0.00143 T^1.75 / (p M_AB^½ [(Σv)_A^⅓ + (Σv)_B^⅓]²)    (cm²/s, T in K, p in bar,
                                                                  M_AB = 2/(1/M_A + 1/M_B) in g/mol)

Wilke's rule (Wilke 1950) gives the mixture's viscosity from the gases' viscosities and molar
masses.

## How it is solved

The pressure-based SIMPLEC/PIMPLE solver works with the density over the reference density,
r = ρ/ρ_ref, so that the pressure stays kinematic and a constant-density run is unchanged:

* the face mass flux is Φ = r_f u_f·S, and the pressure equation is the continuity equation,
  ∇·(r_f (HbyA)_f) − ∇·(r_f rAt_f ∇p) = −(∂r/∂t) + S_m/ρ_ref, with no compressibility term (the
  density does not follow the pressure);
* momentum, gases and temperature are convected with Φ and weighted with r in time; their
  equations subtract the continuity error (r Dφ/Dt form), which keeps mass fractions between
  0 and 1 while the mass balance is not yet converged;
* the buoyancy (r − 1) g is put on the faces next to the pressure gradient, and the cells'
  pressure gradient is rebuilt from the faces' net force (balanced force, Mencinger & Žun 2007,
  J. Comput. Phys. 221): a light gas resting in a heavy one stays at rest instead of being
  pushed by a mismatch between cell and face forces;
* the density is updated from the transported fields after each outer iteration, under-relaxed
  in steady runs (0.5) and taken in full in transient ones; BDF2 time steps use the density of
  the two levels before;
* an inlet with a mass flow gets, when the run is set up, the speed that carries that mass flow
  at the density of what comes in through it; restarts write the density, its old levels and
  the mass fluxes, so a run picks up exactly where it stopped.

With constant density (the default) none of this runs and results are bit-for-bit those of
before (a test fingerprints them).

## In a case

The commands of the setup (`density.set`, `species.set`, `species.add`, `species.remove`,
`release.set`, `release.remove`, `boundary.species`, `boundary.mass_flow`) are also the API's and
the MCP server's. For example, hydrogen leaking from a pipe flange into a module:

```json
{"command": "density.set", "physics": "Air", "density": {"type": "ideal_gas"}}
{"command": "species.add", "physics": "Air", "component": {"gas": "H2"}}
{"command": "boundary.species", "region": "Module", "name": "Leak", "gas": "H2", "mass_fraction": 1.0}
{"command": "boundary.mass_flow", "region": "Module", "name": "Leak", "mass_flow": 0.01}
```

or a puff of propane released over 10 s inside a box:

```json
{"command": "species.add", "physics": "Air", "component": {"gas": "propane"}}
{"command": "release.set", "physics": "Air", "release": {"name": "Puff", "gas": "propane",
  "mass_flow": 0.5, "start": 0.0, "duration": 10.0,
  "shape": {"type": "box", "min": [0, 0, 0], "max": [1, 1, 1]}}}
```

In Studio, the physics' "Gases and density" node has the density model, the mixture (carrier,
gases, diffusivities, turbulent Schmidt number) and the release zones; a boundary shows the
mass fraction of each gas and, at an inlet, the mass flow.

## Checks and advice

The case refuses or flags: a variable density model with a free surface or with the compressible
ideal gas of the density-based solver (`density.free_surface`, `density.two_models`),
Boussinesq without gravity (`density.boussinesq_gravity`), Boussinesq settings that variable
density does not use (`density.boussinesq_unused`), gases unknown to the mixture or fractions
outside 0 to 1 at a boundary, mass flows on boundaries that are not inlets or in a physics with
a free surface (which takes the inlet's speed).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.species.boussinesq_limit` | Boussinesq with a gas whose density differs by more than 10 % from the surroundings' | Gray & Giorgini (1976), Int. J. Heat Mass Transfer 19; Ferziger & Perić, *Computational Methods for Fluid Dynamics* |
| `bp.species.buoyancy_off` | a light or heavy gas with constant density | Britter & McQuaid (1988), HSE CRR 17/1988 |
| `bp.species.gravity_off` | a density model that varies, but no gravity | set-up check |
| `bp.species.schmidt` | Sc_t outside 0.2 to 1.3 | Tominaga & Stathopoulos (2007), Atmos. Environ. 41 |
| `bp.species.release_resolution` | fewer than 4 cells across a release zone | COST Action 732 (Franke et al. 2007); ERCOFTAC BPG (Casey & Wintergerste 2000) |
| `bp.species.puff_steady` | a release that stops, in a steady run | Britter & McQuaid (1988) |
| `bp.species.heavy_gas_ground` | a gas heavier than air: resolve the ground layer | Britter & McQuaid (1988); McQuaid & Roebuck (1985), CEC EUR 10029 |
| `bp.species.lattice_inertia` | a gas less than a quarter as heavy as the surroundings, on the lattice Boltzmann method | Thring & Newby (1953), Symp. (Int.) Combust. 4 |

## Verification and validation

Tests (`fv/tests/species.rs`, each a few seconds on a tiny mesh):

* constant density is unchanged bit for bit (fingerprints of a heated channel flow with
  Boussinesq buoyancy and a tracer: steady laminar, transient with BDF2, and k-ω SST);
* helium and air interdiffusing in a closed tube at constant pressure and temperature follow
  the exact solution: the mole fraction is X = ½ erfc((x − x₀)/(2√(Dt))) because the molar-average
  velocity is zero, and the mass-average velocity that the density change drives is
  v = −D (M_A − M_B)/M ∂X/∂x (Bird, Stewart & Lightfoot, *Transport Phenomena*, §17.7 and
  §19.1); a tracer at constant density follows the same erf profile in its mass fraction;
* mass and each gas are conserved with variable density and an inflow of a light gas;
* a small helium plume stays between 0 and 1 and rises;
* a column of CO2 at one end of a closed box slumps and runs along the floor as a gravity
  current (a lock exchange): it keeps its mass, and its front runs out at the speed of the order
  of ½ √(g′H) that Benjamin (1968) gives;
* a hydrogen leak through the case contract (mass-flow inlet, outlet backflow, flammable-cloud
  fields and volume report), steady and transient, and a release zone that puts in its mass and
  restarts exactly.

Validation cases (folders under `validation/`; the first is verified, the others not validated
until their full runs are done):

* `fv-species-binary-diffusion`: the exact interdiffusion solution above, second order on 50 to 400
  cells;
* `fv-species-stefan-tube`: evaporation through a stagnant gas, exact solution
  N_A = (c D/L) ln[(1 − x_A,L)/(1 − x_A,0)] (Bird, Stewart & Lightfoot §18.2);
* `fv-species-helium-plume`: the Sandia 1 m helium plume, O'Hern, Weckman, Gerhart, Tieszen &
  Schefer (2005), J. Fluid Mech. 544, 143–171;
* `fv-species-thorney-island`: the Thorney Island heavy-gas trials, McQuaid & Roebuck (1985),
  CEC Report EUR 10029 EN, Phase I trial 8.

## Limitations

* **Energy**: without mixture transport the temperature equation keeps one specific heat (the
  surroundings' mixture's); the mixture's own c_p is shown as a field but does not enter it,
  and the enthalpy the gases carry as they diffuse is left out. Hot plumes with large
  composition changes get the heat balance only approximately; mixture transport
  (`species.transport`) takes both into account.
* **Diffusion**: Fick's law of each gas against the carrier. No multicomponent (Stefan–Maxwell)
  diffusion, no thermal diffusion (Soret effect); fine for one or two gases diluted in air,
  approximate for concentrated mixtures of several gases.
* **Low Mach number**: one thermodynamic pressure for the whole domain. Where the domain has an
  opening it is fixed. In a closed vessel it rises and falls in a run in time so that the gas keeps
  its mass: the density changes by the same share in every cell. Reports and pictures do not show
  that rise of the pressure, and what it warms the gas by is left out, so air in a vessel that is shut
  tight warms by 1 °C where it should warm by 1.4 °C. In a steady run of a closed vessel the pressure
  stays at its reference. Flows above Mach 0.3 need the density-based solver.
* **Release zones with constant density** add the gas without adding volume (a dilute release);
  with variable density they are true mass sources.
* **Puffs with BDF2**: a release that switches on and off in the middle of a run is integrated
  by the second-order backward scheme, which spreads the switch over two steps; the total
  released can differ from ṁ × duration by up to about half a time step's release.
* **Steady runs** of strongly buoyant releases (Richardson number well above 1) may not settle:
  such plumes puff and meander, and a transient run is the right model.
* The lattice Boltzmann method carries the gases of a mixture and gives them their lift, and with
  the density of an ideal gas their own inertia, down to a quarter of that of the surroundings: see
  [Smoke, gas and heat in the lattice Boltzmann solver](lattice-gas.md).
* Not available yet: variable density on overset meshes, gases with a free surface (VOF) or in the
  density-based solver; mass-flow inlets only in the finite-volume solver for one fluid, and on
  a part in the lattice Boltzmann solver.

## Sources

* Bird, Stewart & Lightfoot (2002), *Transport Phenomena*, 2nd ed., Wiley: §17.7 (diffusion
  fluxes and reference velocities), §18.2 (Stefan tube), §19.1 (equations of change for
  mixtures).
* Fuller, Schettler & Giddings (1966), Ind. Eng. Chem. 58(5), 18–27; Fuller, Ensley & Giddings
  (1969), J. Phys. Chem. 73, 3679–3685; Poling, Prausnitz & O'Connell (2001), *The Properties of
  Gases and Liquids*, 5th ed., McGraw-Hill, §11-4 and Table 11-1.
* Wilke (1950), A viscosity equation for gas mixtures, J. Chem. Phys. 18, 517–519.
* Le Chatelier's mixing rule for flammability limits; limits from NFPA, *Fire Protection Guide
  to Hazardous Materials*, and Zabetakis (1965), U.S. Bureau of Mines Bulletin 627.
* Mencinger & Žun (2007), On the finite volume discretization of discontinuous body force
  field on collocated grid: application to VOF method, J. Comput. Phys. 221, 524–538.
* Ferziger & Perić (2002), *Computational Methods for Fluid Dynamics*, 3rd ed., Springer
  (pressure-correction methods; the Boussinesq approximation).
* Gray & Giorgini (1976), Int. J. Heat Mass Transfer 19, 545–551.
* Britter & McQuaid (1988), *Workbook on the dispersion of dense gases*, HSE Contract Research
  Report 17/1988.
* Benjamin (1968), Gravity currents and related phenomena, J. Fluid Mech. 31, 209–248.
* Tominaga & Stathopoulos (2007), Atmos. Environ. 41, 8091–8099.
* Property data: IUPAC standard atomic weights; Incropera & DeWitt, *Fundamentals of Heat and
  Mass Transfer*, Table A.4; CRC Handbook of Chemistry and Physics.
