<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Mixture model (dispersed phase)

FluidCraft's finite-volume solver can carry one dispersed phase in a fluid: many small gas
bubbles in water, sand or sediment in water, droplets or dust in air. The bubbles, grains or
drops move with the flow and, on top of it, rise or settle through it at a slip velocity of
their own. Uses: bubble plumes and curtains (aeration and oxygenation in aquaculture, oil-spill
and noise curtains, de-icing of harbours), settling tanks and sediment, slurries in pipes, dust
or spray in a room.

STAR-CCM+ calls this "Multiphase Mixture" (MMP) with the "Algebraic Slip" model; Fluent calls
it the "Mixture" multiphase model with slip velocities. In the literature it is the algebraic
slip mixture model (Manninen, Taivassalo & Kallio 1996) or the drift-flux model (Ishii & Hibiki
2011).

## What it is, and what it is not

The run solves **one momentum equation for the mixture** and **one volume-fraction equation for
the dispersed phase**. The dispersed phase's velocity differs from the mixture's by a slip that
follows, at each place and moment, from the balance of drag, buoyancy and the mixture's
acceleration (the "local equilibrium" of the algebraic slip model). That makes it cheap and
robust, and right where the particles or bubbles adjust to the flow quickly: a Stokes number
(their relaxation time over the flow's time scale) well below 1.

It is **not**:

* a two-fluid (Euler–Euler) model: the phases share one momentum equation, so there is no lift
  force, no wall lubrication and no separate turbulence of the dispersed phase;
* a model for large or heavy particles that lag the flow (sand blown by the wind, rain, spray
  leaving a nozzle): track those as [Lagrangian particles](particles.md);
* a model of bubble break-up and coalescence: every bubble, grain or drop has one diameter;
* a model of several dispersed phases: one per physics;
* a free-surface model: the water surface of a tank is a flat boundary that degasses (below),
  not a moving interface. For waves and sloshing use the [free-surface (VOF)](multiphase-vof.md)
  solver;
* a granular model: a bed at the packing limit stays put, but its compaction, yield and
  sliding are not computed.

## What there is

* **Phase model** of a physics (Studio: *Phases → Mixture (dispersed phase)*, or the
  *Dispersed phase* node; command `mixture.set`): the physics' material is the continuous fluid,
  and the mixture adds one dispersed phase. Off by default; old case files load unchanged.
* **The dispersed phase**:
  * *gas bubbles* of a gas of the gas library (air, N₂, O₂, CO₂, CH₄, …) at 1 atm and the
    physics' temperature (15 °C without heat);
  * *droplets* of a material of the case or the library;
  * *solid particles* of a given density (sand and sediment 2650 kg/m³).
* **Diameter** (one size; 3 mm bubbles and 0.2 mm sand by default).
* **Drag law** of the slip:
  * *Schiller–Naumann* (1933): C_D = 24/Re (1 + 0.15 Re^0.687) up to Re 1000, 0.44 above. Rigid
    spheres: grains, small droplets, bubbles below about 1 mm.
  * *Ishii–Zuber* (1979): the viscous regime C_D = 24/Re (1 + 0.1 Re^0.75); for bubbles and drops
    the distorted regime C_D = (2/3) √Eo up to the cap regime's 8/3 (Newton's 0.45 for solid
    particles), whichever is larger. Eo = g Δρ d²/σ is the Eötvös number, with the surface
    tension σ (water–air 0.0727 N/m by default). Air bubbles of 2 to 15 mm then rise at about
    0.23 m/s in water. The default for bubbles above 1 mm.
  * *Terminal velocity you give* (m/s, under the physics' gravity): a measured settling or rise
    velocity. Other accelerations scale it as in the Stokes regime.
* **Hindered settling** (on by default): a crowd settles slower than one particle alone,
  u = u_t (1 − α)^n in a closed vessel, with the **Richardson–Zaki exponent** n (Richardson &
  Zaki 1954) automatic from the terminal Reynolds number Re_t: 4.65 below Re_t 0.2,
  4.35 Re_t^−0.03 below 1, 4.45 Re_t^−0.1 below 500, 2.39 above. Its row says where the value
  came from; type a value to set your own, *Reset* to hand it back.
* **Packing limit** α_max (0.62 by default, Ishii & Zuber's value for solid particles; random
  close packing of equal spheres is about 0.64): the slip falls to zero over the last 0.02
  below it, so a bed at the limit stays packed.
* **Mixture viscosity**: *Ishii–Zuber* (default), μ_m = μ_c (1 − α/α_max)^(−2.5 α_max μ*) with
  μ* = (μ_d + 0.4 μ_c)/(μ_d + μ_c), which is *Krieger–Dougherty* (1959) for solid particles
  (μ* = 1) and weaker for bubbles (μ* = 0.4); Krieger–Dougherty itself; or the continuous
  fluid's viscosity (dilute flow). Held below 1000 times the fluid's.
* **Turbulent dispersion**: the fraction diffuses with ν_t/Sc_t through the mixture's volume, as
  much of the continuous fluid going the other way, Sc_t = 1 by default (a common choice for
  bubbly flows and sediment; the turbulent Schmidt number of the panel). Where it holds the
  particles up against their weight the profile is the balance of the two (Rouse 1937).
* **Slip from the mixture's acceleration** (on by default): the slip feels a = g − Du_m/Dt
  (Manninen et al. 1996), so swirl throws heavy particles out and draws bubbles to its centre
  (hydrocyclones, vortices). A particle takes its relaxation time to follow (0.08 s for 0.1 mm
  sand in air, 0.01 s for bubbles in water). Off: gravity alone, and the slip is there at once.
* **Where it starts**: a starting volume fraction everywhere, and layers (between two heights
  against gravity) or boxes at other fractions (a suspension in a settling column, a sediment
  bed).
* **Injections** (`injection.set`, `injection.remove`): an aerator, a sparger or a feed puts the
  dispersed phase in at a mass flow (kg/s) or a volume flow (m³/s at its density in the model:
  gas at 1 atm), spread over the cells of a zone by volume (a sphere, a box or a cylinder: a
  diffuser grid, a sparger ring) or over the cells next to a boundary by its faces' areas (a
  porous floor, a diffuser plate), from a start time, for a duration or to the end. The
  continuous fluid does not come in with it. In a steady run an injection runs all the time.
* **Boundaries** (`boundary.dispersed`):
  * an *inlet* brings the volume fraction it is given (the starting fraction when it has none);
  * an *outlet* lets the dispersed phase out with the flow and lets its *backflow fraction* in
    where the flow turns inwards (the starting fraction by default);
  * a wall or symmetry plane lets nothing through, unless it is a **degassing boundary**: the
    water surface of a tank or a basin, modelled as a slip wall. The bubbles leave through it
    with their own rise velocity, α (1 − α)^(n−1) u_t, and the liquid flows in where they were.
    In a tank without an outlet the water that the bubbles push away leaves there too, as the
    level of a real tank rises.
* **Fields** (scenes, probes, reports): `Dispersed volume fraction` (α), `Slip velocity` (m/s,
  the slip of the dispersed phase through the fluid, hindered by the crowd), `Dispersed phase
  velocity` (m/s, u_m plus the drift), `Mixture density` (kg/m³) and `Mixture viscosity` (Pa·s).
  A volume-average report of `Dispersed volume fraction` is the **holdup** (gas holdup of a
  bubble column); a volume-integral report is the volume of gas or solids held, m³.
* **End-of-run notes**: the dispersed phase's balance, in kg (transient: since the start; steady:
  kg/s): in through inlets and injections, out through outlets and degassing boundaries, held
  now and at the start, and the balance error; and the mean volume fraction (holdup) of the
  domain with the volume held. A note warns when a time step needed more than 2000 explicit
  sub-steps for the fraction, or the fraction rose above the packing limit.

## Equations

With the mixture density ρ_m = α ρ_d + (1 − α) ρ_c and the mass-averaged velocity u_m
(Manninen et al. 1996; Ishii & Hibiki 2011, ch. 13):

    ∂ρ_m/∂t + ∇·(ρ_m u_m) = S_m
    ∂(ρ_m u_m)/∂t + ∇·(ρ_m u_m u_m) = −∇p + ∇·[(μ_m + μ_t)(∇u_m + ∇u_mᵀ)] + ρ_m g − ∇·D
    ∂α/∂t + ∇·(α j) + ∇·(α (1 − α) u_dc) = ∇·(ν_t/Sc_t ∇α) + S_α

with j the flow of the mixture's volume, which the centre of mass goes ahead of (or behind, for
bubbles) where one phase drifts through the other,

    j = α u_d + (1 − α) u_c = u_m − α (1 − α) ((ρ_d − ρ_c)/ρ_m) u_dc

Neither phase is compressed, so ∇·j = S_V, the volume that is put in: with the fraction's
equation that is the first one above. The drift stress is
D = α (1 − α) (ρ_d ρ_c/ρ_m) u_dc u_dc. The slip u_dc = u_d − u_c is the
terminal velocity of one particle or bubble of the drag law under the acceleration
a = g − Du_m/Dt (along a for heavy particles, against it for bubbles), hindered by the crowd:

    u_dc = u_t(|a|) (1 − α)^(n−1) a/|a|

The terminal velocity solves (π d³/6) |ρ_d − ρ_c| |a| = C_D(Re) (π d²/4) ρ_c u_t²/2. In a closed
vessel, where the mixture's volume flux is zero, the dispersed phase then settles at
u_t (1 − α)^n (Richardson & Zaki 1954) and its flux is Kynch's (1952) batch flux
α (1 − α)^n u_t.

## How it is solved

* The mixture's continuity and momentum run on the variable-density SIMPLEC/PIMPLE of the gas
  mixtures ([species and variable density](species-and-variable-density.md)) with the
  continuous fluid's density as the reference: the density is r = ρ_m/ρ_c, its buoyancy
  (r − 1) g sits on the faces next to the pressure gradient (Mencinger & Žun 2007), and the
  pressure starts hydrostatic, so a settled bed under clear water, or bubbles at rest, stay at
  rest. The drift stress enters momentum as a source.
* The pressure equation is that of the **volume**, ∇·j = S_V, not that of the mass: the speed of
  a stream then does not depend on the cloud it carries, at any ratio of the densities. The mass
  that crosses a face follows from the fraction that the flow carries and the drift, so mass is
  kept too.
* The volume fraction is advanced **explicitly and conservatively**, face by face: the flow of the
  mixture's volume carries the upwind fraction, and the drift flux f(α) (u_t·S),
  f(α) = α (1 − α) (1 − α)^(n−1), is Godunov's flux of that non-convex function (its
  least value between the two cells' fractions where the fraction rises along the slip, its
  largest where it falls: Osher 1984; LeVeque 2002, §16.1). What leaves one cell enters its
  neighbour, so the dispersed phase is conserved to round-off; the update is sub-cycled so
  that each sub-step stays monotone (α never falls below 0).
* A transient step recomputes the fraction at the new time from the old one in each outer
  iteration with the latest fluxes, and the mass that momentum is carried by changes by the same
  Euler formula. Use Euler or BDF2 for the flow as usual; the fraction itself is first order in
  time.
* Over a time step the slip goes the way (τ u_old + Δt u_t)/(τ + Δt) towards the terminal velocity
  u_t under the latest acceleration, with τ the particle's relaxation time (the one the advisor's
  Stokes number is made of), in parts that the flow has time to answer. Bubbles and heavy clouds
  then give the same answer with long and with short steps.
* A steady run advances the fraction in pseudo-time (four sweeps of local steps per outer
  iteration) and relaxes the density.
* Restarts write the density with its old levels, the mass fluxes, the slip and the balance, so
  a run picks up exactly where it stopped.

Runs without the mixture model are bit for bit what they were (tests fingerprint both the
constant-density and the variable-density paths).

## In a case

The commands (`mixture.set`, `boundary.dispersed`, `injection.set`, `injection.remove`) are also
the API's and the MCP server's. An aeration tank: air bubbles of 3 mm from a diffuser plate on
the floor, leaving through the water surface:

```json
{"command": "physics.set", "name": "Water", "time": "transient", "gravity": [0, 0, -9.80665]}
{"command": "mixture.set", "physics": "Water", "mixture": {"dispersed": {"type": "bubbles", "gas": "air"},
  "diameter": 0.003, "drag": {"type": "ishii_zuber"}}}
{"command": "injection.set", "physics": "Water", "injection": {"name": "Diffuser",
  "place": {"type": "zone", "shape": {"type": "box", "min": [-0.1, -0.1, 0.0], "max": [0.1, 0.1, 0.02]}},
  "rate": {"volume_flow": 0.0005}}}
{"command": "boundary.dispersed", "region": "Tank", "name": "Surface", "dispersed": {"type": "degassing"}}
```

A settling column of fine sand (Kynch's batch settling):

```json
{"command": "mixture.set", "physics": "Water", "mixture": {"dispersed": {"type": "particles", "name": "Sand",
  "density": 2650}, "diameter": 0.0001, "initial": 0.1}}
```

and a slurry inlet at 5 % sand by volume:

```json
{"command": "boundary.dispersed", "region": "Pipe", "name": "Inlet", "dispersed": {"type": "fraction", "value": 0.05}}
```

In Studio, the physics' *Phases* row offers *Mixture (dispersed phase)* beside one fluid and a
free surface. Its *Dispersed phase* node has what the dispersed phase is, its diameter and
drag law (with the terminal velocity, particle Reynolds number and Eötvös number one bubble or
grain would have alone), hindered settling with the Richardson–Zaki exponent, the packing
limit, the mixture viscosity, the turbulent Schmidt number, the starting fraction with its
layers and boxes, and the injections with their zones or boundaries, rates and times. An inlet
shows its volume fraction, an outlet its backflow fraction, a wall or symmetry plane its
*Degassing boundary* box. Scenes offer the mixture's fields before the first run.

## Good practice

* **Check the Stokes number.** The advisor estimates it from the particles' relaxation time
  τ = (ρ_d + ½ ρ_c) u_t / (|ρ_d − ρ_c| g) and the flow's time scale (the part's size over the
  inlet speed, or over the terminal velocity in a plume the bubbles drive themselves). Above 1,
  use Lagrangian particles.
* **Bubbles above about 1 mm need Ishii–Zuber drag**: they flatten and wobble, and rigid-sphere
  drag lets them rise too fast (a 5 mm air bubble at about 0.39 m/s instead of 0.23 m/s).
* **Bubble plumes are transient**: they sway and wander; a steady run does not settle on them.
  Run transient and average over many circulation times.
* **Give rising bubbles a way out**: a degassing boundary at the water surface, or an outlet.
  Without one they gather under the top.
* **Keep gravity on**: without it nothing rises or settles.
* **Stay in dispersed flow**: gas fractions below about 0.3 (above, bubbles make slugs and
  churn), grains below about 0.6 (above, they touch and form a bed).
* **Resolve the source**: an injection zone needs several cells across, or it lands on a few
  cells and the plume starts too narrow.
* **Time step**: the fraction is advanced explicitly and sub-cycled within each time step; a
  time step far above the cells' size over the slip makes many sub-steps (the run notes say so
  above 2000). For plumes, a flow Courant number around 1 is usual anyway.

## Checks and advice

The case refuses or flags (`case.check`): settings out of range (diameter, densities, the
exponent, the packing limit, fractions, injection rates and times: `mixture.settings`); the
mixture with a free surface (`mixture.free_surface`), an unknown droplet material
(`mixture.material_unknown`), the density-based solver's ideal gas (`mixture.compressible`), a
variable density model (`mixture.density_model`), gas mixtures (`mixture.species`), heat
(`mixture.energy`) or fires (`mixture.fires`), each with a fix; a mixing plane, which passes the
fraction on with the flow but leaves the slip through it out (`mixture.mixing_plane`, a
warning); a dispersed phase as dense as the fluid
(`mixture.no_slip`); an injection through a boundary no region has
(`mixture.injection_boundary`); and at boundaries a condition without the model
(`boundary.dispersed_unused`), a fraction outside 0 to the packing limit
(`boundary.dispersed_fraction`), a fraction where nothing flows in (`boundary.dispersed_kind`)
and degassing on a boundary that is not a wall or symmetry plane (`boundary.degassing_kind`).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.mixture.stokes_number` | Stokes number above 0.1 (a hint) or 1 (a warning: use Lagrangian particles) | Manninen, Taivassalo & Kallio (1996), VTT Publications 288; Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012) |
| `bp.mixture.fraction_range` | gas fractions from 0.3, solid fractions from 0.6, a packing limit above 0.64 | Mishima & Ishii (1984), Int. J. Heat Mass Transfer 27; Ishii & Zuber (1979), AIChE J. 25; Scott & Kilgour (1969), J. Phys. D 2 |
| `bp.mixture.distorted_bubbles` | bubbles or drops with Eötvös number above 1 on rigid-sphere drag | Ishii & Zuber (1979); Clift, Grace & Weber (1978) |
| `bp.mixture.degassing` | bubbles fed in with no outlet or degassing boundary | Schlegel, Hänsch, Krull, Meller & Kota (2025), Exp. Comput. Multiphase Flow 7 |
| `bp.mixture.transient_plume` | a bubble plume in a steady run | Becker, Sokolichin & Eigenberger (1994), Chem. Eng. Sci. 49; Schlegel et al. (2025) |
| `bp.mixture.gravity_off` | the mixture model without gravity | Manninen et al. (1996) |
| `bp.mixture.solver` | the lattice Boltzmann or density-based solver, which do not carry the model | set-up check |

## Verification and validation

Tests (`fv/tests/mixture.rs`, `fv/tests/mixture_unchanged.rs` and the unit tests of
`case/src/mixture.rs` and `fv/src/mixture/`, each a few seconds):

* the terminal velocity of one sphere: Stokes' law Δρ g d²/(18 μ) at low Reynolds number and the
  Schiller–Naumann velocity from its formula, Ishii–Zuber's distorted regime √2 (σ g Δρ/ρ_c²)^¼
  for air bubbles of a few mm, the Richardson–Zaki exponents;
* batch settling in a closed column (Kynch 1952): the clear-water interface falls at the hindered
  settling velocity u_t (1 − α₀)^n, and the mass of sand is conserved to round-off;
* a settled bed under clear water at rest stays at rest (no velocity beyond round-off);
* a bubble plume from an aerator: the bubbles rise and leave through the degassing surface, the
  balance closes, and a restart continues exactly;
* a steady channel carrying sand stays between 0 and the packing limit;
* a stream keeps its speed of 1 m/s where a cloud begins, in water and in air, with 0.1 to 20 % of
  sand, in time and steady (to 1e-6 without turbulence);
* a round cloud of dust 1.6 to 430 times as heavy as the air starts to fall as potential flow says
  (within 5 % for the cloud's own speed);
* bubbles and sand in a closed box move alike with time steps of 20, 10, 2 and 1 ms;
* dust and sand that turbulence holds up have the profile of the exact balance between weight and
  turbulence;
* a closed tank gives way to its bubbles at the surface, not in a corner;
* runs without the model are unchanged bit for bit (fingerprints of the constant-density and
  the variable-density paths, the latter taken with the code before the model went in).

Validation cases (folders under `validation/`; those without a word on it are not validated until
their full runs are done):

* `fv-mixture-batch-settling` (verified): a column of 10 % and of 30 % sand against Kynch's theory with
  Richardson & Zaki's hindered settling velocity, the falling top and the rising bed. On 25 to 400 cells
  the top comes to it at first order. On 100 cells 3.5 % and 2.9 % of the sand is not where the theory
  puts it, nearly all of it at the top of the bed;
* `fv-mixture-bubble-plume`: Milgram's (1983) round bubble plumes (plume heights from 3.7 to
  50 m), J. Fluid Mech. 133, 345–376;
* `fv-mixture-bubble-column`: Deen, Solberg & Hjertager's (2001) square bubble column, Chem. Eng.
  Sci. 56, 6341–6349;
* `fv-mixture-slurry-pipe`: Kaushal, Sato, Toyota, Funatsu & Tomita's (2005) glass-bead slurry
  in a horizontal 54.9 mm pipe (concentration profiles and pressure drop), Int. J. Multiphase
  Flow 31, 809–823; no open data set for a secondary settling tank was found.

## Limitations

* **One momentum equation**: no lift, wall-lubrication or turbulent-dispersion forces besides
  the ν_t/Sc_t diffusion of the fraction; bubble columns' radial holdup profiles are only as good
  as that diffusion makes them.
* **Local equilibrium**: the slip is the one in balance with the forces, but for the particle's
  relaxation time (small Stokes numbers only).
* **One diameter, one dispersed phase**: no size distribution, no break-up or coalescence, no
  mass transfer (gas dissolving, oxygen transfer), no expansion of bubbles as they rise (the gas
  keeps its density at 1 atm).
* **No heat** with the mixture model yet, no gas mixtures with it, no free surface (VOF), no
  overset meshes, no non-Newtonian continuous fluid; the lattice Boltzmann and density-based
  solvers do not carry it.
* **Granular beds** are held at the packing limit, not computed: no compaction, yield stress,
  bed-load transport or scour.
* **The volume fraction is first order** in space (upwind and Godunov fluxes) and time; sharp
  fronts (a settling interface) spread over a few cells.
* **The degassing boundary is flat**: the water surface does not rise with the holdup.

## Sources

* Manninen, Taivassalo & Kallio (1996), *On the mixture model for multiphase flow*, VTT
  Publications 288, Technical Research Centre of Finland.
* Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase Flow*, 2nd ed., Springer (the
  drift-flux model).
* Ishii & Zuber (1979), Drag coefficient and relative velocity in bubbly, droplet or particulate
  flows, AIChE J. 25(5), 843–855.
* Schiller & Naumann (1933), Über die grundlegenden Berechnungen bei der Schwerkraftaufbereitung,
  Z. Ver. Dtsch. Ing. 77, 318–320.
* Richardson & Zaki (1954), Sedimentation and fluidisation: Part I, Trans. Inst. Chem. Eng. 32,
  35–53.
* Kynch (1952), A theory of sedimentation, Trans. Faraday Soc. 48, 166–176.
* Rouse (1937), Modern conceptions of the mechanics of fluid turbulence, Trans. ASCE 102 (sediment
  held up by turbulence).
* Krieger & Dougherty (1959), A mechanism for non-Newtonian flow in suspensions of rigid spheres,
  Trans. Soc. Rheol. 3, 137–152.
* Clift, Grace & Weber (1978), *Bubbles, Drops, and Particles*, Academic Press.
* Crowe, Schwarzkopf, Sommerfeld & Tsuji (2012), *Multiphase Flows with Droplets and Particles*,
  2nd ed., CRC Press.
* Mishima & Ishii (1984), Flow regime transition criteria for upward two-phase flow in vertical
  tubes, Int. J. Heat Mass Transfer 27(5), 723–737.
* Scott & Kilgour (1969), The density of random close packing of spheres, J. Phys. D 2, 863–866.
* Osher (1984), Riemann solvers, the entropy condition, and difference approximations, SIAM J.
  Numer. Anal. 21, 217–235; LeVeque (2002), *Finite Volume Methods for Hyperbolic Problems*,
  Cambridge University Press, §16.1.
* Mencinger & Žun (2007), On the finite volume discretization of discontinuous body force field
  on collocated grid: application to VOF method, J. Comput. Phys. 221, 524–538.
* Becker, Sokolichin & Eigenberger (1994), Gas–liquid flow in bubble columns and loop reactors:
  Part II. Comparison of detailed experiments and flow simulations, Chem. Eng. Sci. 49(24B),
  5747–5762.
* Schlegel, Hänsch, Krull, Meller & Kota (2025), Comparison of upper boundary treatments for
  bubble column simulations with the two-fluid model, Exp. Comput. Multiphase Flow 7(2),
  227–244.
* Milgram (1983), Mean flow in round bubble plumes, J. Fluid Mech. 133, 345–376.
* Deen, Solberg & Hjertager (2001), Large eddy simulation of the gas–liquid flow in a square
  cross-sectioned bubble column, Chem. Eng. Sci. 56, 6341–6349.
* Kaushal, Sato, Toyota, Funatsu & Tomita (2005), Effect of particle size distribution on
  pressure drop and concentration profile in pipeline flow of highly concentrated slurry, Int. J.
  Multiphase Flow 31, 809–823.
