<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Lagrangian particles

Droplets, dust, sand, glass beads or bubbles carried by a computed flow. Each computed
**parcel** stands for many real particles of one size and density. Parcels are released by
**injectors**, moved by drag, gravity and the other forces of the model, scattered by the
turbulence, and sent on by the boundaries they reach: they bounce, stick or leave.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Particles (in a physics) | Lagrangian multiphase, Lagrangian phase | Discrete phase model (DPM) |
| Injector | Injector | Injection |
| Parcel | Parcel | Particle stream |
| Rebound / Stick / Escape | Rebound / Stick / Escape | reflect / trap / escape |
| Fates | Boundary fates | DPM summary (escaped, trapped, incomplete) |
| Particle tracks (scene) | Track displayer | Particle tracks |
| Erosion (DNV, Oka, Finnie) | Erosion (wall interaction: Oka, Archard, …) | DPM erosion (Generic, Finnie, Oka, McLaury, DNV) |
| Wall material | Wall material (erosion properties) | erosion model constants per wall |
| Grant–Tabakoff rebound | Restitution: Grant–Tabakoff | Discrete phase reflection coefficients (polynomial) |
| Droplet breakup (TAB, KH-RT) | Droplet breakup (TAB, KHRT, SSD) | Breakup (TAB, Wave, KHRT, SSD) |
| Evaporation | Quasi-steady evaporation, Abramzon–Sirignano | Droplet heating and evaporation (diffusion controlled, convection/diffusion controlled) |

Particles run with the pressure-based finite-volume solver (`fv_rans`), steady or transient, in
one region with a single fluid. The code is the `fluidcraft-particles` crate (`particles/`,
with `erosion.rs` and `droplet.rs` for wall erosion and droplets); the case contract is
`case/src/particles.rs` (with `case/src/erosion.rs` and `case/src/droplets.rs`); the run hook is
`api/src/particles.rs`.

## Setting up

In Studio: **Physics → (the physics) → Particles** switches the model on; the **Injectors**
folder of the setup tree (shown once a physics has particles) holds the injectors
(right-click → New injector); each boundary's properties have a **Particles** row (automatic,
Rebound, Stick, Escape). The Particles node also switches on **Erosion**, **Droplet breakup**
and **Evaporation**, with their settings; an injector's **Particles are** row makes its
particles water droplets (or back to solid particles); a wall of a physics with erosion has an
**Erosion** row (as the physics, off on this wall, or its own law and material). The same
changes are commands:

| Command | What it does |
|---|---|
| `particles.set` | `{"physics": "Air", "particles": {…}}` switches particles on with these settings; `"particles": null` switches them off |
| `injector.add`, `injector.set` | add an injector, or replace one with the same name |
| `boundary.particles` | `{"region": …, "name": …, "particles": {"type": "stick"}}`; `null` = the default for the boundary's kind |
| `boundary.erosion` | `{"region": …, "name": …, "erosion": {"law": "oka", "material": {…}}}` gives a wall its own erosion law or material; `{"off": true}` no erosion there; `null` = as the physics. The physics needs erosion on |
| `setup.delete` with `kind = "injector"` | remove an injector |
| `particles.track` | track the case's injectors through the current or a saved solution now (steady) |
| `particles.fates` | where the particles of a run ended up, per boundary, with residence times; with erosion on, each wall's impacts, mass loss, peak erosion and thinning rates; with droplets, breakups, child parcels, evaporated mass and Sauter mean diameters |

In the case file the model sits in its physics, the injectors in their own list:

```toml
[[setup.physics]]
name = "Air"
# …the physics' other settings…
[setup.physics.particles]
coupling = "one_way"            # or "two_way"
drag = "schiller_naumann"       # or "morsi_alexander", "stokes"
dispersion = true               # random walk in turbulent flow

[[setup.injectors]]
name = "Spray"
density = 998.0                 # kg/m³
mass_flow = 0.002               # kg/s
parcels = 2000
shape = { type = "cone", position = [0.0, 0.0, 0.5], direction = [0.0, 0.0, -1.0], half_angle = 0.26, speed = 20.0, radius = 0.0005 }
diameter = { type = "rosin_rammler", size = 8e-5, spread = 3.5 }
```

### The model (`particles` of a physics)

| Key | Default | Meaning |
|---|---|---|
| `coupling` | `one_way` | `two_way`: the particles' drag also acts on the flow |
| `drag` | `schiller_naumann` | drag law: `schiller_naumann`, `morsi_alexander` or `stokes` |
| `pressure_gradient` | off | the fluid's acceleration acting on the particle's volume (bubbles, sand in water) |
| `virtual_mass` | off | added mass, C_vm = ½ (bubbles) |
| `saffman_lift` | off | Saffman lift in shear flow |
| `dispersion` | on | turbulent dispersion by random walk; no effect in laminar flow |
| `step` | 0 = 0.3 | step length as a fraction of the cell the parcel crosses |
| `max_time` | 0 = none | longest time a parcel is followed, s; then it counts as "still in the flow" |
| `max_steps` | 0 = 50 000 | most steps per parcel |
| `seed` | 0 = fixed | seed of the random numbers, so a run repeats exactly |
| `coupling_every` | 0 = 20 | steady two-way coupling: flow iterations between two trackings |
| `tracks_kept` | 0 = 500 | most tracks kept for scenes and saved with the run |
| `erosion` | off | wall erosion by the particles' impacts (see [Erosion](#erosion)) |
| `breakup` | off | droplet breakup (see [Droplet breakup](#droplet-breakup)) |
| `evaporation` | off | droplet heating and evaporation (see [Droplet heating and evaporation](#droplet-heating-and-evaporation)) |

Gravity and buoyancy come from the physics' gravity. Without gravity the particles neither
settle nor rise (the set-up check says so).

### Injectors

| Key | Default | Meaning |
|---|---|---|
| `shape` | | `point` (`position`, `velocity`), `cone` (`position`, `direction`, `half_angle` in rad, `speed`, nozzle `radius`) or `surface` (`boundary`, `speed` normal to it; none = the flow's velocity there) |
| `density` | | kg/m³ (sand 2650, water 998, glass 2500, air bubbles 1.2) |
| `diameter` | | `fixed` (`diameter`), `uniform` (`min`, `max`) or `rosin_rammler` (`size`, `spread`, cut-offs `min`, `max`; 0 = none), m |
| `mass_flow` | 0.001 kg/s | sets how many real particles a parcel stands for (two-way coupling, volume fraction, fates by mass) |
| `parcels` | 200 | steady: parcels tracked; transient: parcels released per time step while on |
| `start`, `stop` | 0 | transient: when the injector is on, s (stop 0 = keeps going) |
| `liquid` | none | the droplets' liquid (`Liquid::water()` in code; `injector.set` with `"liquid": {…}`): `name`, `surface_tension` N/m, `viscosity` Pa s, `specific_heat` J/(kg K), `latent_heat` J/kg at the boiling point, `boiling_point` K, `critical_temperature` K, `molar_mass` kg/mol, `diffusivity` m²/s of the vapour in the gas at 298.15 K, `vapour_pressure` (`{"type": "water"}` or `{"type": "antoine", "a", "b", "c"}`: log10(p/Pa) = a − b/(T/K + c)) and the injection `temperature` K. Breakup and evaporation act only on injectors with a liquid |

Every parcel of an injector carries the same mass, so a size distribution is one of mass: the
sizes are drawn by inverting the cumulative mass fraction at stratified points (one random point
in each of n equal slices), so even a few parcels cover the whole distribution. Cone directions
are spread evenly over the cone's solid angle; a surface injector spreads its parcels over the
boundary's faces by area, a thousandth of a cell inside the flow.

### Boundaries

| Boundary kind | Default | Why |
|---|---|---|
| inlet, outlet, free stream, open sea sides | Escape | particles leave the domain |
| wall, symmetry | Rebound, elastic (1, 1) | as STAR-CCM+ and Fluent do; set Stick for deposition |

`rebound` takes the restitution coefficients `normal` and `tangential` (0 to 1): after the bounce
the normal velocity is reversed and scaled by `normal`, the tangential velocity scaled by
`tangential`.

## How it works

### Tracking through the mesh

A parcel moves along the straight chord of each step and is followed from face to face through
the cells it crosses, never searched for (Macpherson, Nordin and Weller 2009). Every cell is cut
into tetrahedra (cell centre, face centre and one face edge), the same way on both sides of a
face, so the tetrahedra tile the mesh even where faces are warped. In each tetrahedron the
parcel's barycentric coordinates change linearly along the chord; the first to reach zero names
the face it leaves through: into the neighbouring cell, into the next tetrahedron of the same
cell, or onto the boundary, where the boundary's rule applies for the rest of the step. Paths
through edges and corners are harmless. Should the walk stall (a degenerate tetrahedron,
round-off along a face), the parcel is placed at its end point by a search through a
bounding-volume hierarchy of the cells, and the run counts how often that happened. On a 2D mesh
(one cell thick) the parcels move in its plane.

### Forces and the velocity update

The equation of motion is that of a small rigid sphere in a non-uniform flow (Maxey and Riley
1983), without the Basset history force:

```text
(ρ_p + C_vm ρ_f) V dv/dt = (m_p/τ_d)(u − v)          drag
                         + (ρ_p − ρ_f) V g            gravity and buoyancy
                         + ρ_f V Du/Dt                pressure gradient (optional)
                         + C_vm ρ_f V Du/Dt           virtual mass (optional, C_vm = ½)
                         + F_L                        Saffman lift (optional)
```

with the drag relaxation time τ_d = ρ_p d² / (18 μ f(Re)), f = C_D Re / 24 and the particle
Reynolds number Re = ρ_f |u − v| d / μ. Drag laws:

* Schiller and Naumann (1933): f = 1 + 0.15 Re^0.687 below Re = 1000, C_D = 0.44 above.
* Morsi and Alexander (1972): C_D = a₁ + a₂/Re + a₃/Re², piecewise from Re 0.1 to 5·10⁴.
* Stokes: f = 1 (creeping flow only, Re ≪ 1).

Saffman lift (Saffman 1965, corrigendum 1968): F_L = 1.615 μ d² (ν|ω|)^(−½) (u − v) × ω, with ω
the vorticity of the mean flow; valid for small particle Reynolds numbers.

Over a step h the fluid velocity, the other accelerations a and τ are frozen and the equation is
solved exactly: v(h) = u + aτ + (v₀ − u − aτ) e^(−h/τ), and the displacement is its integral.
The update is stable for any step, so small particles (τ ≪ h) need no tiny steps: they take the
local fluid velocity plus their settling velocity aτ. A step is a fraction (`step`) of the cell,
at the faster of the parcel's speed, the fluid's and the settling speed, and no longer than the
current eddy lasts.

The fluid velocity at a parcel is the cell value carried to it by the cell's least-squares
gradient, kept between the smallest and largest value of the cell and its neighbours. The
fluid's acceleration Du/Dt = ∂u/∂t + (u·∇)u (pressure gradient, virtual mass) uses the previous
time step's velocities in transient runs.

### Turbulent dispersion

With a RANS model the parcels see eddies one after another (discrete random walk, Gosman and
Ioannides 1983). Each eddy gives a fluctuation u′ drawn from a normal distribution with the
variance 2k/3 of isotropic turbulence and lasts the shorter of its lifetime t_e = l_e / √(2k/3),
with the eddy size l_e = C_μ^¾ k^{3/2} / ε, and the time the parcel needs to cross it,
t_r = −τ ln(1 − l_e / (τ |u − v|)). k-ω models give ε = C_μ k ω. Each parcel has its own random
stream, seeded from the case's seed, so a run repeats exactly.

### Steady and transient runs, coupling

* **Steady**: every injector releases its parcels once, and each is followed through the
  converged flow at the end of the run until it escapes, sticks, or reaches the time or step
  limit. Each parcel carries a share of its injector's mass flow, so the fates are mass-flow
  fractions. `particles.track` does the same afterwards, through the current or a saved solution.
* **Transient**: the injectors that are on release their parcels at random moments within each
  time step, and every parcel in the flow moves on with the flow's step. Each parcel carries a
  share of the mass injected in the step.
* **Two-way coupling** follows the particle-source-in-cell method (Crowe, Sharma and Stock 1977):
  the momentum drag and lift give each parcel in a cell is taken from the fluid in that cell, as
  a force per volume, handed to the momentum equations as an explicit source. A steady run tracks
  the parcels every `coupling_every` iterations and relaxes the source by half each time; a
  transient run passes it every time step. The source acts through the cells' faces: it is
  interpolated to them, where the pressure equation balances it, and each cell gets it back as
  reconstructed from its faces (the balanced-force treatment, Francois et al. 2006). Taken cell
  by cell instead, a source with a jump, as at the edge of a packed bed or a spray, drives false
  velocities in the cells around the jump.

## Erosion

Each time a moving parcel hits a wall that erodes, the wall face gets the eroded mass
E(U, α, d) × the parcel's mass (mass flow in a steady run), from the impact speed U, the angle α
between the path and the wall (90° = head on) and the particle diameter d. The particle then
bounces (or sticks, on a Stick wall) as usual: with the boundary's own restitution, erosion
does not change the tracking, so a run with erosion on has the same tracks as one without
(Grant–Tabakoff restitution changes the bounces).

```toml
[setup.physics.particles.erosion]
law = "dnv"                     # or "oka", "finnie"
restitution = "grant_tabakoff"  # or "boundary" (the boundary's coefficients, the default)
material = { name = "Steel", density = 7800.0, k = 2.0e-9, n = 2.6 }
# oka_k = 65.0                  # Oka's particle constant, mm³/kg (0: automatic, 65 for sand)
# finnie_share = 0.5            # Finnie: share of ideally cutting particles (0: automatic, 0.5)
walls = [{ boundary = "Elbow", law = "oka", material = { name = "Stainless steel 316", density = 7990.0, k = 2.0e-9, n = 2.6, hardness = 1.83 } }]
```

| Law | E, kg of wall per kg of particles | Constants |
|---|---|---|
| `dnv` (default) | K U^n F(α), F(α) = Σ_{i=1..8} (−1)^{i+1} A_i α^i | DNV-RP-O501 (2011) Eq. 7.1–7.3; A_1…A_8 = 9.370, 42.295, 110.864, 175.804, 170.137, 98.398, 31.211, 4.170 (Table 7-1, steel); K, n of the wall material (Table 7-2) |
| `oka` | g(α) E90 × 1e-9 ρ_w, E90 = K Hv^−0.12 (U/104)^{2.3 Hv^0.038} (d/326 µm)^0.19 mm³/kg, g(α) = sin^{n1}α (1 + Hv(1 − sin α))^{n2}, n1 = 0.71 Hv^0.14, n2 = 2.4 Hv^−0.94 | Oka, Okamura and Yoshida (2005); Oka and Yoshida (2005); Hv the wall's Vickers hardness in GPa; K = 65 for silica sand |
| `finnie` | c ρ_w U² f(α) / (4 p), f = sin 2α − 3 sin²α for tan α ≤ 1/3, cos²α / 3 above | Finnie (1960), force ratio 2 and contact length twice the cut depth; p = the wall's flow stress, taken as its Vickers hardness; c = 0.5 |

Wall material presets (Studio's **Wall material** row; a changed value makes it your own):

| Preset | Density kg/m³ | K (m/s)^−n | n | Hardness GPa | Source |
|---|---|---|---|---|---|
| Steel | 7800 | 2.0e-9 | 2.6 | — | DNV-RP-O501 (2011) Table 7-2 |
| Stainless steel 316 | 7990 | 2.0e-9 | 2.6 | 1.83 | hardness as used with Oka's model for 316 (ASME FEDSM-ICNMM2010-31271); K, n Table 7-2 steel |
| Titanium | 4500 | 2.0e-9 | 2.6 | — | Table 7-2 |
| GRP (epoxy) | 1800 | 0.3e-9 | 3.6 | — | Table 7-2 |
| GRP (vinyl ester) | 1800 | 0.6e-9 | 3.6 | — | Table 7-2 |

Oka and Finnie need the hardness: picking one of them for a material without it takes the
stainless steel preset (Studio), and the set-up check offers that fix.

**Grant–Tabakoff rebound** (`restitution = "grant_tabakoff"`): on eroding walls the normal and
tangential restitution follow the impact angle β, e_n = 0.993 − 1.76β + 1.56β² − 0.49β³ and
e_t = 0.988 − 1.66β + 2.11β² − 0.67β³ (Grant and Tabakoff 1975, sand on 2024 aluminium; clamped
to 0…1), instead of the boundary's constant coefficients.

**Where it applies**: wall boundaries whose particle treatment is Rebound or Stick (a Stick wall
counts the hit that stops the particle). Per wall, `walls` (or `boundary.erosion`) overrides the
law or material, or switches the wall off.

**Results**: the wall fields **Erosion rate** (kg/(m² s): eroded mass per face area and per
second; a transient run averages over the time tracked) and **Wall thinning rate** (mm/year =
rate / ρ_wall × 1000 × 3.15576e7 s/year), in scenes on the walls; the run notes and
`particles.fates` give per wall the impacts, mass loss (kg/s), peak erosion and thinning rates,
mean impact speed and angle, and the smallest near-wall cell of the eroding walls.

## Droplet breakup

For injectors with a `liquid`. The droplets' Weber number We = ρ_g |u − v|² d / σ is kept on
the tracks.

```toml
[setup.physics.particles.breakup]
model = "tab"          # or "kh_rt"
# b1 = 40.0            # KH-RT breakup time constant (0: automatic, 40)
# c_rt = 0.1           # KH-RT Rayleigh–Taylor size constant (0: automatic, 0.1)
# max_parcels = 0      # most parcels with children (0: ten times the parcels released, at least 1000)
```

* **TAB** (O'Rourke and Amsden 1987): the droplet's equator distortion y obeys a damped spring
  driven by the gas, ÿ = C_F ρ_g U² / (C_b ρ_l r²) − C_k σ y / (ρ_l r³) − C_d μ_l ẏ / (ρ_l r²),
  C_F = 1/3, C_k = 8, C_d = 5, C_b = 1/2, solved exactly over each step with the slip held. When
  y passes 1 the parcel's droplets become droplets of the Sauter radius
  r32 = r / (1 + 8K/20 + ρ_l r³ ẏ² (6K − 5)/(120 σ)), K = 10/3, of the same total mass (more of
  them), flying apart at C_b r ẏ across the slip. From rest, below We = 12 the droplet only
  oscillates. The parcel keeps one size: it does not split.
* **KH-RT** (Reitz 1987; Patterson and Reitz 1998; Beale and Reitz 1999): Kelvin–Helmholtz waves
  (wavelength Λ and growth rate Ω from Reitz's fit of the dispersion relation) strip droplets of
  radius B0 Λ (B0 = 0.61) off the parent, which shrinks as dr/dt = −(r − B0 Λ)/τ,
  τ = 3.726 B1 r / (Λ Ω). Beyond the breakup length (B1/2) √(ρ_l/ρ_g) d₀ from the injector,
  Rayleigh–Taylor waves of the decelerating droplet (wavelength 2π C_RT / K_RT) shatter it into
  droplets of that size once they have grown for 1/Ω_RT.

**Child parcels and mass**: the mass KH stripping takes off a parcel collects until it is 3 % of
the parcel's mass at release; it then leaves as a child parcel of the stripped droplets' size,
at the parent's place and velocity. Each released parcel may have at most
`max_parcels / parcels released − 1` descendants (a child takes half of what is left of its
parent's allowance), so the parcel count stays under `max_parcels` and runs repeat exactly; past
that the stripped droplets stay in the parent parcel at its size. Parent, children and the
droplets still waiting hold exactly the injected mass (tested to 1e-12).

**Results**: **Sauter mean diameter** (D32, m) in the cells, **Weber number** and the droplet
diameter along the tracks, breakups and child parcels in the notes and `particles.fates`.

## Droplet heating and evaporation

For injectors with a `liquid`. Each droplet has one temperature (infinite conductivity).

```toml
[setup.physics.particles.evaporation]
film = true                  # Abramzon–Sirignano film model (false: Ranz–Marshall with the Spalding number only)
# gas_temperature = 293.15   # K, when the energy equation is off (0: automatic, 20 °C)
# humidity = 0.0             # relative humidity of the gas when no scalar carries the vapour
# pressure = 101325.0        # Pa (0: automatic)
vapour_scalar = "Vapour"     # a passive scalar of the physics: the vapour mass fraction
```

* Heat and mass transfer: Ranz and Marshall (1952), Nu₀ = 2 + 0.6 Re^½ Pr^⅓,
  Sh₀ = 2 + 0.6 Re^½ Sc^⅓; Spalding's mass transfer number B_M = (Y_s − Y_∞)/(1 − Y_s) with the
  surface vapour mass fraction Y_s from the vapour pressure; the evaporation rate
  ṁ = π d ρ_g D Sh* ln(1 + B_M).
* Film model (Abramzon and Sirignano 1989, default): Sh* = 2 + (Sh₀ − 2)/F(B_M),
  Nu* = 2 + (Nu₀ − 2)/F(B_T), F(B) = (1 + B)^0.7 ln(1 + B)/B, B_T = (1 + B_M)^φ − 1,
  φ = (c_p,v/c_p,g)(Sh*/Nu*)/Le; heat from the gas Q = ṁ c_p,v (T_∞ − T_s)/B_T, and
  m c_l dT/dt = Q − ṁ L(T).
* Water's vapour pressure: Wagner and Pruss (1993) (IAPWS); other liquids: Antoine's equation
  with your constants. Latent heat scaled from the boiling point with Watson's law (exponent
  0.38). Vapour diffusivity scaled as T^1.75 (Fuller et al. 1966) from its value at 298.15 K
  (water in air: 2.60e-5 m²/s, Cussler 2009 Table 5.1-1).
* Boiling: at the boiling point (vapour pressure = gas pressure) the droplet stays at that
  temperature and boils off at ṁ = π d (k/c_p) Nu₀ ln(1 + c_p (T_∞ − T_b)/L) (Spalding 1953;
  Kuo 2005).
* A droplet smaller than 10 nm, or whose last mass evaporates within a step, is gone; it counts
  in the **evaporated** fate.

**Coupling**: with the energy equation on, the gas temperature comes from it and the heat the
droplets take goes back into it (two-way); with it off, the gas has the fixed `gas_temperature`
and does not cool (one-way: the set-up check says so). With `vapour_scalar`, the humidity
comes from that passive scalar and the evaporated mass goes into it as a source (add one with
`scalar.add`: the set-up check offers it); without one the gas has the fixed `humidity` and the
vapour is not followed. The gas density does not change with the vapour (droplets are not
coupled to the [gas mixtures](species-and-variable-density.md) model), and its properties are
the carrier's constant ones; air's specific heat and conductivity are used when the material
gives none. Steady runs relax these sources by half between trackings;
transient runs pass them every step.

**Results**: **Droplet temperature** and diameter along the tracks; **Evaporation rate**
(kg/(m³ s)) in the cells; the evaporated share in the fates, and the evaporated mass in the
notes and `particles.fates`.

## Results

* **Scenes**: the *Particle tracks* displayer draws the paths (and in transient runs the parcels
  in the flow now). Colour them by *Particle velocity*, *Particle diameter*, *Residence time*,
  *Droplet temperature* or *Weber number*, or by any flow field; filter by injector. With
  erosion or droplets the scenes also have *Erosion rate* and *Wall thinning rate* (on the
  walls), *Sauter mean diameter* and *Evaporation rate* (in the cells).
* **Fates** (`particles.fates`, the run's notes): per boundary the share escaped and stuck, the
  number of rebounds, and the residence times (mean, shortest, longest); parcels still in the
  flow and parcels the tracking lost.
* **Per injector**: mean diameter, relaxation time, Stokes number St = τ U / L with the run's
  reference speed and length, and the terminal settling speed.
* **Files**: `particles.json` in the run folder, and a copy beside each saved post file, so the
  solution history keeps the parcels of each saved moment.

## Advisor rules

| Rule | Checks | Source |
|---|---|---|
| `bp.particles.volume_fraction` | the particles' volume fraction against the coupling: two-way above about 1e-6, dense flow (collisions, not modelled) above about 1e-3 | Elghobashi (1994) |
| `bp.particles.time_step` | with two-way coupling, a time step longer than the particles' relaxation time | Crowe, Sharma and Stock (1977); Crowe et al. (2012) |
| `bp.particles.few_parcels` | fewer than 100 parcels (1000 with the random walk): the shares at each boundary are uncertain by √(p(1 − p)/N) | binomial standard error; Gosman and Ioannides (1983) |
| `bp.particles.stokes_drag` | Stokes drag with particle Reynolds numbers above 1 | Clift, Grace and Weber (1978); Schiller and Naumann (1933) |
| `bp.erosion.impacts_per_face` | after a run: most hit wall faces had fewer than 10 impacts, so the erosion map is noise (fix: ten times the parcels) | Parsi et al. (2014); DNV-RP-O501 (2011) Section 7 |
| `bp.erosion.near_wall_cells` | after a run: wall cells smaller than the largest particles | Parsi et al. (2014) |
| `bp.erosion.dispersion` | erosion in turbulent flow with the random walk off (fix: on) | Chen, McLaury and Shirazi (2004) |
| `bp.erosion.loading` | erosion at volume fractions above 1e-3 (shielding and collisions left out: erosion overestimated; one-way coupling is fine below) | Parsi et al. (2014) |
| `bp.droplets.breakup` | droplets at Weber numbers above 12 with breakup off (fix: TAB on); below 12 breakup can stay off | Pilch and Erdman (1987) |
| `bp.droplets.breakup_time_step` | two-way coupled transient runs with a step longer than the droplets' total breakup time (Pilch and Erdman's correlation) | Pilch and Erdman (1987); Crowe, Sharma and Stock (1977) |
| `bp.droplets.exchange_time_step` | evaporation that feeds the gas, with a step longer than the droplets' heating time ρ_l c_l d² / (6 k_g Nu) or their d² law lifetime ρ_l d² / (4 ρ_g D Sh ln(1 + B_M)), whichever is shorter | Sazhin (2006); Crowe, Sharma and Stock (1977) |
| `bp.evaporation.gas` | evaporation with the energy equation off and the automatic gas temperature (fix: set it) | Abramzon and Sirignano (1989) |

Set-up checks (errors and warnings in the setup tree): `particles.settings`,
`particles.free_surface`, `particles.density_based` (the density-based solver does not track
particles; fix: the pressure-based solver), `particles.no_injector`, `particles.no_gravity`,
`particles.model_off`, `injector.invalid`, `boundary.particles`; for erosion and droplets
`boundary.erosion` (settings for a boundary that is not an eroding wall), `droplets.no_liquid`
(breakup or evaporation on, but no injector has a liquid; fix: water droplets),
`droplets.liquid` (a liquid's properties), `evaporation.vapour_scalar` (the named scalar is
missing; fix: add it), `evaporation.no_energy` (one-way heat transfer, information).

## Validation

| Case | Reference | Status |
|---|---|---|
| `particles-stokes-settling` | Stokes' terminal velocity (exact) | not-validated (unit test passes) |
| `particles-relaxation` | exponential relaxation to a uniform flow (exact) | not-validated (unit test passes) |
| `particles-bend-deposition` | Pui, Romay-Novas and Liu (1987), 90° bend | not-validated |
| `particles-grid-dispersion` | Snyder and Lumley (1971), grid turbulence | not-validated |
| `particles-channel-two-way` | Kulick, Fessler and Eaton (1994), vertical channel | not-validated |
| `erosion-elbow-sand` | Mazumder, Shirazi and McLaury (2008); Chen, McLaury and Shirazi (2004): sand in air through a 90° elbow | not-validated (quick run: single impacts against each law) |
| `droplet-evaporation-single` | single water droplet: the d² law and the wet-bulb temperature (Stull 2011); Ranz and Marshall (1952) | not-validated (quick run passes) |
| `droplet-breakup-regimes` | Pilch and Erdman (1987), Hsiang and Faeth (1992): breakup regimes and times against We | not-validated (quick run: the critical Weber number) |

Tests: `cargo test -p fluidcraft-particles` (tracking never loses or doubles a parcel on
hexahedral, tetrahedral and polyhedral meshes; Stokes terminal velocity; relaxation; elastic
rebound keeps the speed; escapes counted at the outlet; Rosin–Rammler mean), and the particle
tests of `fluidcraft-api`, `fluidcraft-advisor` and `fluidcraft-studio`. Erosion and droplets:
`cargo test -p fluidcraft-particles --lib erosion droplet` (single normal and oblique impacts
against each law's formula, Grant–Tabakoff values, TAB oscillation below and breakup above the
critical Weber number, KH stripping and RT shattering, the d² law's slope, the wet-bulb
temperature, water's boiling point) and `cargo test -p fluidcraft-particles --test spray`
(erosion in a cloud against the formula, a symmetric erosion map from a symmetric spray, KH-RT
children keep the mass, TAB breaks large droplets, the evaporated mass reaches the cells);
`--test unchanged` checks that runs without these models give bit for bit what they gave
before.

## Limitations

* Only the pressure-based finite-volume solver, and one region with a single fluid: not with the
  lattice Boltzmann solver, free-surface (VOF) or density-based compressible flow.
* Dilute flow only: parcels do not collide or coalesce; solid particles are rigid spheres. For
  particles that collide with each other and the walls, pack into beds and pile up, switch on
  the DEM ([dem.md](dem.md)): every particle is then a sphere of its own.
* Erosion: the eroded wall does not change shape; impacts are taken at the parcel's centre (no
  particle radius at the wall); the material constants are the presets' or yours (DNV's are for
  sand, Oka's K is for silica sand); Finnie takes the flow stress as the Vickers hardness and
  gives no erosion head on. DNV-RP-O501 states its angle function (Eq. 7.2–7.3, Table 7-1) for
  steel grades; FluidCraft uses it for every material, also GRP, which as a brittle material
  erodes most at normal impact (DNV-RP-O501 Figure 7-2), so GRP's erosion by steep impacts is
  underestimated. Only walls (Rebound or Stick) erode. In transient runs the rates are averaged
  over the whole time tracked.
* Breakup: TAB products keep one (Sauter) size per parcel; KH children start with the parent's
  velocity (no sideways speed); the KH-RT breakup length constant B1/2 is an assumption to
  check against the paper. No coalescence or secondary atomisation of wall films.
* Evaporation: one temperature per droplet; constant gas properties (the carrier's), the
  vapour's specific heat taken as the gas's; the gas density does not change with the vapour
  (droplets are not coupled to the gas mixtures model); no condensation onto droplets below the dew point (the rate is clamped at
  zero); stripped droplets still waiting in their parcel do not evaporate on their own; the
  heat and vapour sources go to the cell whose centre matches, as the scalars evaluate them.
  The cell fields of a transient run (D32, evaporation rate) are those of the last step.
* The two-way coupling source is explicit (no implicit part) and carries momentum only; the
  particles' volume is not taken from the fluid.
* The random walk is isotropic (k from a RANS model); no Basset history force.
* A continued run needs the particle model it was saved with. After a change of model (from parcels to
  spheres that touch, or back), or with a restart file from before the files held the particles, it starts
  without the ones that were in the flow, and says so.
* A saved state opened with `results.open` (the states a run saves every so many steps) shows
  the flow's fields without the particles' tracks.
* With a fluid–structure coupling the parcels are tracked on the mesh as built: the mesh
  morphing is not followed.

## Sources

* Macpherson, G.B., Nordin, N. and Weller, H.G. (2009). Particle tracking in unstructured,
  arbitrary polyhedral meshes for use in CFD and molecular dynamics. *Communications in
  Numerical Methods in Engineering* 25(3), 263–273.
* Maxey, M.R. and Riley, J.J. (1983). Equation of motion for a small rigid sphere in a
  nonuniform flow. *Physics of Fluids* 26(4), 883–889.
* Schiller, L. and Naumann, A. (1933). Über die grundlegenden Berechnungen bei der
  Schwerkraftaufbereitung. *Zeitschrift des Vereines Deutscher Ingenieure* 77, 318–320.
* Morsi, S.A. and Alexander, A.J. (1972). An investigation of particle trajectories in two-phase
  flow systems. *Journal of Fluid Mechanics* 55(2), 193–208.
* Saffman, P.G. (1965). The lift on a small sphere in a slow shear flow. *Journal of Fluid
  Mechanics* 22(2), 385–400; corrigendum (1968), 31(3), 624.
* Gosman, A.D. and Ioannides, E. (1983). Aspects of computer simulation of liquid-fuelled
  combustors. *Journal of Energy* 7(6), 482–490.
* Crowe, C.T., Sharma, M.P. and Stock, D.E. (1977). The particle-source-in cell (PSI-CELL) model
  for gas-droplet flows. *Journal of Fluids Engineering* 99(2), 325–332.
* Crowe, C.T., Schwarzkopf, J.D., Sommerfeld, M. and Tsuji, Y. (2012). *Multiphase Flows with
  Droplets and Particles*, 2nd ed. CRC Press.
* Elghobashi, S. (1994). On predicting particle-laden turbulent flows. *Applied Scientific
  Research* 52(4), 309–329.
* Francois, M.M., Cummins, S.J., Dendy, E.D., Kothe, D.B., Sicilian, J.M. and Williams, M.W.
  (2006). A balanced-force algorithm for continuous and sharp interfacial surface tension models
  within a volume tracking framework. *Journal of Computational Physics* 213(1), 141–173.
* Rosin, P. and Rammler, E. (1933). The laws governing the fineness of powdered coal. *Journal
  of the Institute of Fuel* 7, 29–36.
* Clift, R., Grace, J.R. and Weber, M.E. (1978). *Bubbles, Drops, and Particles*. Academic Press.
* DNV (2011). *Managing sand production and erosion*. Recommended Practice DNV-RP-O501, Section 7
  (Eq. 7.1–7.3, Tables 7-1 and 7-2). Det Norske Veritas.
* Oka, Y.I., Okamura, K. and Yoshida, T. (2005). Practical estimation of erosion damage caused
  by solid particle impact. Part 1: Effects of impact parameters on a predictive equation.
  *Wear* 259, 95–101.
* Oka, Y.I. and Yoshida, T. (2005). Practical estimation of erosion damage caused by solid
  particle impact. Part 2: Mechanical properties of materials directly associated with erosion
  damage. *Wear* 259, 102–109.
* Finnie, I. (1960). Erosion of surfaces by solid particles. *Wear* 3(2), 87–103.
* Grant, G. and Tabakoff, W. (1975). Erosion prediction in turbomachinery resulting from
  environmental solid particles. *Journal of Aircraft* 12(5), 471–478.
* Parsi, M., Najmi, K., Najafifard, F., Hassani, S., McLaury, B.S. and Shirazi, S.A. (2014). A
  comprehensive review of solid particle erosion modeling for oil and gas wells and pipelines
  applications. *Journal of Natural Gas Science and Engineering* 21, 850–873.
* Chen, X., McLaury, B.S. and Shirazi, S.A. (2004). Application and experimental validation of a
  computational fluid dynamics (CFD)-based erosion prediction model in elbows and plugged tees.
  *Computers & Fluids* 33, 1251–1272.
* Mazumder, Q.H., Shirazi, S.A. and McLaury, B.S. (2008). Experimental investigation of the
  location of maximum erosive wear damage in elbows. *Journal of Pressure Vessel Technology*
  130(1), 011303.
* O'Rourke, P.J. and Amsden, A.A. (1987). The TAB method for numerical calculation of spray
  droplet breakup. SAE Technical Paper 872089.
* Reitz, R.D. (1987). Modeling atomization processes in high-pressure vaporizing sprays.
  *Atomisation and Spray Technology* 3, 309–337.
* Patterson, M.A. and Reitz, R.D. (1998). Modeling the effects of fuel spray characteristics on
  diesel engine combustion and emission. SAE Technical Paper 980131.
* Beale, J.C. and Reitz, R.D. (1999). Modeling spray atomization with the Kelvin-Helmholtz /
  Rayleigh-Taylor hybrid model. *Atomization and Sprays* 9(6), 623–650.
* Pilch, M. and Erdman, C.A. (1987). Use of breakup time data and velocity history data to
  predict the maximum size of stable fragments for acceleration-induced breakup of a liquid
  drop. *International Journal of Multiphase Flow* 13(6), 741–757.
* Hsiang, L.-P. and Faeth, G.M. (1992). Near-limit drop deformation and secondary breakup.
  *International Journal of Multiphase Flow* 18(5), 635–652.
* Ranz, W.E. and Marshall, W.R. (1952). Evaporation from drops. *Chemical Engineering Progress*
  48(3), 141–146 and 48(4), 173–180.
* Abramzon, B. and Sirignano, W.A. (1989). Droplet vaporization model for spray combustion
  calculations. *International Journal of Heat and Mass Transfer* 32(9), 1605–1618.
* Spalding, D.B. (1953). The combustion of liquid fuels. *Fourth Symposium (International) on
  Combustion*, 847–864.
* Kuo, K.K. (2005). *Principles of Combustion*, 2nd ed. Wiley, Chapter 6.
* Sazhin, S.S. (2006). Advanced models of fuel droplet heating and evaporation. *Progress in
  Energy and Combustion Science* 32(2), 162–214.
* Wagner, W. and Pruss, A. (1993). International equations for the saturation properties of
  ordinary water substance. Revised according to the international temperature scale of 1990.
  *Journal of Physical and Chemical Reference Data* 22(3), 783–787.
* Watson, K.M. (1943). Thermodynamics of the liquid state. *Industrial & Engineering Chemistry*
  35(4), 398–406.
* Fuller, E.N., Schettler, P.D. and Giddings, J.C. (1966). A new method for prediction of binary
  gas-phase diffusion coefficients. *Industrial & Engineering Chemistry* 58(5), 18–27.
* Cussler, E.L. (2009). *Diffusion: Mass Transfer in Fluid Systems*, 3rd ed. Cambridge
  University Press, Table 5.1-1.
* Incropera, F.P., DeWitt, D.P., Bergman, T.L. and Lavine, A.S. (2007). *Fundamentals of Heat
  and Mass Transfer*, 6th ed. Wiley, Tables A.4 and A.6.
* Stull, R. (2011). Wet-bulb temperature from relative humidity and air temperature. *Journal of
  Applied Meteorology and Climatology* 50(11), 2267–2269.
