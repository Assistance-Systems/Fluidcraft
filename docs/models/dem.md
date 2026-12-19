<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Discrete element method (DEM)

With the DEM every particle is a sphere of its own that touches, pushes and rubs the other
spheres and the walls, the soft-sphere method of Cundall and Strack (1979). Spheres pile up into
heaps, pack into beds, flow out of silos and are carried, held back or fluidised by the flow.
The DEM is an option of the [particle model](particles.md): the same injectors release the
spheres, the same scenes draw them, and the flow's drag, buoyancy and pressure gradient act on
them (unless the run is dry), with a drag corrected for the spheres around (Di Felice 1994).

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| DEM (on the particle model) | Discrete Element Model (Lagrangian multiphase) | DEM Collision (discrete phase model) |
| Contact material (particles, walls) | particle material and phase interaction contact properties | DEM collision partners |
| Hertz–Mindlin contact, Tsuji damping | Hertz Mindlin no-slip contact | Hertzian-dashpot normal law, friction |
| Rolling friction (Ai et al. model A) | rolling resistance | rolling friction |
| Fill a box (packed bed) | random injector filling a part | volume injection |
| Voidage correction of drag (Di Felice) | drag with a voidage correction | dense DPM drag |
| Dry (no drag or buoyancy) | DEM without the fluid's forces | DEM with the flow's forces off |

The code is `particles/src/dem/` (`mod.rs` the engine, `contact.rs` the contact law, `grid.rs`
the broad phase, `walls.rs` the walls, `run.rs` the DEM in a run); the case contract is
`case/src/dem.rs` (settings, material presets, checks, results); the run hook is
`api/src/particles.rs`; the advisor rules are `advisor/src/dem.rs`.

## Setting up

### In Studio

* **Physics → (the physics) → Particles**: the **DEM (colliding spheres)** check switches it on.
  Then the **Particle contact material** and **Wall contact material** (a preset or your own
  values: Young's modulus E, Poisson's ratio ν, restitution e, sliding friction μ, rolling
  friction μr), the **DEM step** (0: automatic), the **Share of the Rayleigh time** it takes when
  automatic (0: 0.2), **Dry** (no drag or buoyancy) and the **Voidage correction of drag**.
* **Injectors**: with the DEM on, an injector's shape can be **Fill a box (packed bed)**: the
  box's corners, the number of particles, when it is filled, and whether the spheres **settle
  under gravity first**. Every injector gets a **Contact material** row: as the physics, or a
  preset of its own (with its values).
* **Boundaries**: a wall of a physics with the DEM has a **Wall contact material** row: as the
  physics, or a preset of its own (with its values).

### Commands (also MCP tools, `.` → `_`)

| Command | What it does |
|---|---|
| `particles.set` | `{"physics": "Air", "particles": {…, "dem": {…}}}`: `"dem": {}` switches the DEM on with glass beads and steel walls; `null` switches it off |
| `injector.add`, `injector.set` | `"shape": {"type": "fill", "min": […], "max": […], "settle": true}` fills a box; `"material": {…}` gives the injector's spheres their own contact material |
| `boundary.dem` | `{"region": …, "name": …, "material": {…}}` gives a wall its own contact material; `null` = the DEM settings' wall material |
| `particles.fates` | after a run, also a `dem` object: particles, contacts, coordination number, kinetic energy (and of it the rotation), the DEM step and the Rayleigh time, DEM steps per time step, the largest overlap, spheres that reached a wall, spheres waiting at their injector, and the force on each wall |

### Case file

```toml
[setup.physics.particles]
coupling = "two_way"            # the spheres' drag goes back into the flow

[setup.physics.particles.dem]
time_step = 0.0                 # s; 0: rayleigh_fraction of the Rayleigh time
rayleigh_fraction = 0.0         # 0: 0.2
dry = false                     # true: gravity and contacts only
voidage = true                  # Di Felice's correction of the drag (on by default)

[setup.physics.particles.dem.particles]
name = "Glass beads"
young = 7e10                    # Pa
poisson = 0.25
restitution = 0.9
friction = 0.3
rolling = 0.01

[setup.physics.particles.dem.wall]
name = "Steel"
young = 2.1e11
poisson = 0.3
restitution = 0.9
friction = 0.3
rolling = 0.01

[[setup.physics.particles.dem.walls]]   # one wall's own material (boundary.dem)
boundary = "Floor"
material = { name = "Aluminium alloy", young = 7e10, poisson = 0.3, restitution = 0.9, friction = 0.3, rolling = 0.01 }

[[setup.injectors]]
name = "Bed"
density = 2500.0
parcels = 2000                  # the number of spheres in the box
diameter = { type = "uniform", min = 0.004, max = 0.006 }
shape = { type = "fill", min = [0.0, 0.0, 0.0], max = [0.1, 0.1, 0.2], settle = true }
```

The material presets (`glass`, `steel`, `alumina`, `aluminium`, `soft`) and where their values
come from are in `case/src/dem.rs` (`MATERIALS`). The restitution, friction and rolling friction
of the presets are typical starting values: calibrate them for your material.

## How it works

### Contacts

Two spheres touch where they overlap, δ = R₁ + R₂ − |x₁ − x₂| > 0; a sphere touches a wall
where its centre is nearer the wall than its radius. The contact has the effective radius
R* = R₁R₂/(R₁ + R₂) (R₁ on a wall), mass m* = m₁m₂/(m₁ + m₂) (m₁ on a wall), Young's modulus
1/E* = (1 − ν₁²)/E₁ + (1 − ν₂²)/E₂ and shear modulus 1/G* = (2 − ν₁)/G₁ + (2 − ν₂)/G₂
(Johnson 1985, §4.2 and §7.2).

* **Normal**: Hertz's elastic force k δ^{3/2}, k = (4/3) E* √R*, with Tsuji's dashpot
  η_n = α √(m* k) δ^{1/4} (Tsuji, Tanaka and Ishida 1992); the force never pulls. With this
  dashpot the coefficient of restitution depends on α alone, not on the impact speed; α is found
  for each pair's restitution by solving the contact's dimensionless equation, so a head-on
  impact gives the restitution exactly (Thornton, Cummins and Cleary 2013).
* **Tangential**: Mindlin's no-slip spring k_t = 8 G* √(R* δ) on the tangential displacement
  since the contact began, with a dashpot of the normal one's damping ratio, together at most
  the Coulomb friction μ f_n; while sliding the spring is cut back to carry μ f_n (Mindlin 1949).
  The displacement is turned with the contact plane.
* **Rolling**: a torque μ_r R* f_n against the relative rolling (model A of Ai, Chen, Rotter and
  Ooi 2011), cut back so that it never reverses the rolling within a step. Spin about the
  contact normal (twisting) is not resisted.
* Two particle materials take the mean of their restitution and friction coefficients; on a wall
  the wall material's apply. The forces act at the contact point, on a lever of the radius less
  half the overlap.

### Walls

The walls are the mesh's boundary faces of the boundaries that keep particles in (Rebound and
Stick), each face cut into triangles round its centre, with a bounding-volume hierarchy to find
the triangles near a sphere. A sphere's closest point on a triangle is found from the Voronoi
regions of its corners, edges and face (Ericson 2004). A sphere on a flat wall cut into several
triangles overlaps several of them; it keeps one contact per wall: face contacts before edge and
corner ones, and a contact is dropped when its normal is within 5° of a kept one's or its point
lies in the plane of a kept face contact (Kremmer and Favier 2001 for walls of triangles in DEM).
A sphere in a corner keeps one contact per wall.

What a boundary is to the spheres follows its particle condition: **Escape** lets a sphere out
when its centre crosses it, **Rebound** is a wall of the wall material, **Stick** a wall that
keeps every sphere that touches it; a **symmetry plane** whose particles rebound is a mirror: the
sphere meets its mirror image, so the plane is rigid and frictionless and the sphere keeps the
restitution of its material. The front and back of a 2D mesh are no walls: the spheres move in
its middle plane.

### Finding contacts

The spheres are sorted into cubic bins one largest diameter wide, hashed into a table twice as
long as the number of spheres (Teschner et al. 2003); a sphere looks for partners in its own and
the 26 neighbouring bins, so a step costs O(N). Each pair is worked out once, by the sphere with
the lower number. Above 384 spheres the contacts are worked out in parallel.

### Moving the spheres

Velocities and spins are advanced by the central-difference (leapfrog) scheme of Cundall and
Strack (1979), with velocities at half steps: v^{n+½} = v^{n−½} + h F^n/m,
ω^{n+½} = ω^{n−½} + h T^n/I, x^{n+1} = x^n + h v^{n+½}, I = (2/5) m R². The drag of the flow
is taken implicitly in the velocity, so it never overshoots however small the sphere. Each sphere
is then followed through the mesh's cells along its step; should its centre reach a wall (a
contact the step missed) it is held at the wall and counted (`wall_passes`).

### The DEM step

A contact force cannot change faster than a surface wave crosses the sphere: the Rayleigh time
T_R = π R √(ρ/G) / (0.1631 ν + 0.8766) (Li, Xu and Thornton 2005). The DEM takes a share of
the Rayleigh time of the smallest, softest sphere of the injectors (0.2 unless set), or the step
you give, and cuts each time step of the flow into as many DEM steps as it takes (at most a
million; beyond that the step is made longer and the run says so). Real moduli give short steps:
a 1 mm glass bead's Rayleigh time is about 5 µs. Softening the particles by orders of magnitude
(the `soft` preset, 50 MPa) is the usual way to take longer steps; contacts last longer and
overlap more, but the bulk flow changes little while the overlaps stay small (Lommen, Schott and
Lodewijks 2014).

### Injection and filling

* With the DEM each computed particle is one real sphere: an injector releases as many as its
  mass flow brings in each DEM step, the share of a sphere left over waiting for the next. A
  new sphere enters only where it touches no other sphere and no wall; until then it waits at
  its injector (a point injector releases one sphere at a time, as fast as they make room).
* **Fill a box**: random sequential insertion, the largest spheres first, each at the first of
  up to 2000 random places in the box where it touches nothing (and is inside the mesh). Random
  insertion jams at about 38 % of the volume (Torquato, Uche and Stillinger 2006): a box asked for
  more takes what fits and the run says so. With **settle**, the spheres then fall under gravity
  alone (no flow) until they have had the time to fall the box's height and their rms speed is
  below 1 % of √(g d), at most twenty fall times; the run then starts from the packed bed at
  rest. The mesh's openings are walls while they settle, so that none leaves before the run (a
  silo's orifice opens when the run starts); they stay open only when spheres are already in the
  domain before the fill, which only a fill that starts later in a run can meet.

### The flow's forces and the coupling

The flow solver's velocity u is taken as the superficial velocity, so the slip that drives the
drag is w = u − ε v with ε the fluid's volume fraction in the sphere's cell. The drag is Di
Felice's (1994): F = 3π μ d f(Re) ε^{−χ} w, Re = ρ d |w| / μ, f the drag law's factor
C_D Re / 24 (Schiller–Naumann by default) and χ = 3.7 − 0.65 exp(−(1.5 − log₁₀ Re)²/2). ε is
counted per cell by the particle centroid method (each sphere wholly in the cell of its centre)
and never taken below 0.36, the voidage of random close packing (Scott and Kilgour 1969); with
the voidage correction off ε = 1 (the drag of a lone sphere). Buoyancy and, when the model has
them, the pressure-gradient force and Saffman lift act too; virtual mass and the random walk are
left out with the DEM.

With **two-way coupling** the momentum the drag gives the spheres in each cell over a time step
is taken from the fluid there (Crowe, Sharma and Stock 1977). **Dry** runs leave the flow out:
gravity and contacts only (the flow is still solved, but does not touch the spheres).

## Results

* **Run notes** and `particles.fates`: particles, contacts, coordination number (2 × contacts /
  particles), particle–wall contacts, kinetic energy of translation and rotation, the DEM step,
  the Rayleigh time and DEM steps per time step, the largest overlap as a share of the radius,
  spheres that reached a wall, spheres waiting at their injector, and the mean force of the
  spheres on each wall over the last time step (N).
* **`dem.csv`** in the run folder: one row per time step with the time, particles, contacts, wall
  contacts, coordination number, kinetic and rotational energy, largest overlap, spheres waiting,
  and the force on each wall (Fx, Fy, Fz).
* **Scenes**: the *Particle tracks* displayer draws the spheres' paths and positions (coloured by
  *Particle velocity* or *Particle diameter*); the *Particle volume fraction* field shows the
  spheres' share of each cell's volume at the end of the run.
* **Files**: `particles.json` (with its `dem` object) and `dem.csv` in the run folder.

## Checks and advisor rules

Set-up checks: `dem.steady` (error: the DEM needs a transient physics; fix: make it transient),
`dem.droplets` (error: no breakup or evaporation of DEM spheres; fix: switch them off),
`dem.erosion` (warning: walls do not erode from DEM contacts yet), `boundary.dem` (a wall material
for a boundary that is not a wall; fix: remove it), `dem.liquid` (error: an injector of droplets;
fix: solid particles), `dem.fill_without_dem` (error: a box fill without the DEM; fix: switch it
on), `dem.fill_dense` (warning: a box asked for more spheres than random insertion places), and
the settings themselves under `particles.settings`.

| Rule | Checks | Source |
|---|---|---|
| `bp.dem.time_step` | a DEM step set above half the Rayleigh time (fix: automatic) | Li, Xu and Thornton (2005); O'Sullivan and Bray (2004) |
| `bp.dem.substeps` | more than 10 000 DEM steps per time step of the flow (fix: soften the particles to 50 MPa) | Lommen, Schott and Lodewijks (2014); Tsuji, Kawaguchi and Tanaka (1993) |
| `bp.dem.rolling` | spheres without rolling friction in a dry run or a filled bed (fix: μr = 0.01) | Ai et al. (2011); Zhou et al. (1999); Wensrich and Katterfeld (2012) |
| `bp.dem.coupling` | a packed bed in a flow with one-way coupling (fix: two-way) | Tsuji, Kawaguchi and Tanaka (1993); Zhu et al. (2007); Crowe, Sharma and Stock (1977) |
| `bp.dem.voidage` | a packed bed in a flow without the voidage correction (fix: on) | Di Felice (1994); Zhu et al. (2007) |
| `bp.dem.overlap` | after a run: overlaps above 5 % of the radius | Johnson (1985); Cundall and Strack (1979); Lommen et al. (2014) |
| `bp.dem.wall_passes` | after a run: spheres whose centre reached a wall (fix: a shorter DEM step) | Cundall and Strack (1979); O'Sullivan and Bray (2004) |
| `bp.dem.cell_size` | after a run: cells narrower than three particle diameters for the coupling | Peng et al. (2014); Zhu et al. (2007) |

With the DEM on, the parcel model's rules on dense flow (`bp.particles.volume_fraction` above
1e-3) and on parcel counts (`bp.particles.few_parcels`) stand aside; a dry run also skips the
coupling, coupling time step and drag-law rules.

## Verification and validation

Unit tests (`cargo test --profile fast -p fluidcraft-particles dem::`, about 3 s):

* Hertz's elastic impact, Chung and Ooi (2011) Tests 1 and 2: contact duration, largest overlap
  and largest force within 0.2 % of the benchmark's values, for two spheres head on and a sphere
  on a plane, the latter over the corner where four wall faces meet (one contact).
* A damped impact on a wall rebounds with the restitution asked for (0.9 and 0.5, at 0.2 and
  2 m/s: Tsuji's damping makes it independent of the speed), and the damping coefficient found
  for restitutions from 0.1 to 0.95 gives them back to 1e-7.
* Oblique impact in the sliding regime (Maw, Barber and Fawcett 1976): the tangential speed
  lost, μ (1 + e) V_n, and the spin gained.
* A sphere rolling on a plane stops at the deceleration (5/7) μ_r g, rolling, not sliding.
* A column of spheres settles: its kinetic energy dies away and the walls carry its weight
  within 1 %.
* Box filling: no overlaps, a box asked for more than fits says so, settling packs the bed.
* Two-way coupling: what the spheres gain from the drag the fluid loses, to round-off.
* Mass-flow injection, the sides (open, sticky, mirror), the wall contacts of a sphere on a flat
  wall cut into triangles, the broad phase against all pairs, Di Felice's exponent.

Integration tests (`cargo test --profile fast -p fluidcraft-particles --test dem`), the quick runs
of the validation cases: elastic impacts against Hertz, a fill settling into a heap, a 2D silo
draining through its orifice, and a bed floating on the drag of an upward flow (the drag carries
its buoyant weight within 10 %; below fluidisation the walls carry the rest). Also the DEM tests
of `fluidcraft-api` (`particles::tests::dem_in_a_run`), `fluidcraft-advisor` (`dem::`),
`fluidcraft-studio` (`setupprops::particles`) and `fluidcraft-post` (the particle volume fraction).

The full runs of two of the cases are ignored tests that take minutes: the silo
(`--test dem_silo`) and the fluidised bed (`-p fluidcraft-api --test dem_fluidised_bed`).

| Case | Reference | Status |
|---|---|---|
| `dem-chung-ooi-benchmarks` | Chung and Ooi (2011), single-impact benchmarks | partial: Tests 1 and 2 within 0.01 % of Hertz; restitution and gross sliding within 0.1 % in unit tests; Tests 4–8 not run |
| `dem-angle-of-repose` | Zhou, Xu, Yu and Zulli (2002): angle of repose of glass spheres | not validated: data to be digitised (quick run: a fill settles into a heap) |
| `dem-hopper-discharge` | Beverloo, Leniger and van de Velde (1961): discharge rate of a flat-bottomed silo | partial: C = 0.591, k = 1.83 (literature 0.55–0.65, 1–2); rates 7–19 % below C = 0.58, k = 1.4 |
| `dem-fluidised-bed` | The momentum balance of a fluidised bed (exact), Ergun (1952), Wen and Yu (1966); measurements to be digitised | not validated: minimum fluidisation 3.0 times Ergun's (the fluidised pressure drop is within 1.5 %) |

## Limitations

* Transient finite-volume runs only, one region with a single fluid, as the particle model.
* The flow equations keep no volume fraction: the spheres do not displace the fluid (the drag
  and the coupling see the voidage, the continuity and momentum equations do not). Right for
  dilute flow, wrong in packed and fluidised beds: the spheres get their buoyancy but not the rest
  of the pressure force, so the drag alone lifts their buoyant weight where Di Felice's correction
  expects the voidage times it. In the case `dem-fluidised-bed` the bed fluidises at 3.0 times
  Ergun's velocity; do not rely on the minimum fluidisation velocity or the expansion.
* The voidage is counted by the particle centroid method only, noisy in cells narrower than a
  few particle diameters; there is no smoothing over neighbouring cells, and no resolved
  (immersed boundary) coupling for particles larger than the cells.
* Spheres only (no clumps or other shapes; rolling friction stands in for shape); no cohesion
  (JKR, liquid bridges), no breakage, no heat transfer between spheres, no erosion or wear from
  DEM contacts; the walls do not move (not with moving or rotating walls of the flow).
* The restitution does not change with the impact speed; twisting is not resisted; rolling
  friction is model A only (no rolling spring).
* The two-way source reaches the flow a time step late (explicit coupling).
* At most 500 000 spheres and a million DEM steps per time step; the contacts run in parallel
  on one machine (no domain decomposition).
* Studio shows the results in the run notes, `particles.fates`, the tracks and the volume
  fraction field; the history (`dem.csv`) has no plot of its own yet.

## Sources

* Cundall, P.A. and Strack, O.D.L. (1979). A discrete numerical model for granular assemblies.
  Géotechnique 29(1), 47–65.
* Johnson, K.L. (1985). Contact Mechanics. Cambridge University Press (§4.2 Hertz theory, §7.2
  tangential loading; ch. 11 impact).
* Mindlin, R.D. (1949). Compliance of elastic bodies in contact. Journal of Applied Mechanics 16,
  259–268.
* Tsuji, Y., Tanaka, T. and Ishida, T. (1992). Lagrangian numerical simulation of plug flow of
  cohesionless particles in a horizontal pipe. Powder Technology 71(3), 239–250.
* Thornton, C., Cummins, S.J. and Cleary, P.W. (2013). An investigation of the comparative
  behaviour of alternative contact force models during inelastic collisions. Powder Technology
  233, 30–46.
* Ai, J., Chen, J.-F., Rotter, J.M. and Ooi, J.Y. (2011). Assessment of rolling resistance models
  in discrete element simulations. Powder Technology 206(3), 269–282.
* Li, Y., Xu, Y. and Thornton, C. (2005). A comparison of discrete element simulations and
  experiments for 'sandpiles' composed of spherical particles. Powder Technology 160(3), 219–228.
* O'Sullivan, C. and Bray, J.D. (2004). Selecting a suitable time step for discrete element
  simulations that use the central difference time integration scheme. Engineering Computations
  21(2/3/4), 278–303.
* Lommen, S., Schott, D. and Lodewijks, G. (2014). DEM speedup: Stiffness effects on behavior of
  bulk material. Particuology 12, 107–112.
* Chung, Y.C. and Ooi, J.Y. (2011). Benchmark tests for verifying discrete element modelling codes
  at particle impact level. Granular Matter 13(5), 643–656.
* Maw, N., Barber, J.R. and Fawcett, J.N. (1976). The oblique impact of elastic spheres. Wear
  38(1), 101–114.
* Kharaz, A.H., Gorham, D.A. and Salman, A.D. (2001). An experimental study of the elastic
  rebound of spheres. Powder Technology 120(3), 281–291.
* Ericson, C. (2004). Real-Time Collision Detection. Morgan Kaufmann (§5.1.5, closest point on a
  triangle).
* Kremmer, M. and Favier, J.F. (2001). A method for representing boundaries in discrete element
  modelling — part I: Geometry and contact detection. International Journal for Numerical
  Methods in Engineering 51(12), 1407–1421.
* Teschner, M., Heidelberger, B., Müller, M., Pomeranets, D. and Gross, M. (2003). Optimized
  spatial hashing for collision detection of deformable objects. Proc. Vision, Modeling,
  Visualization 2003, 47–54.
* Allen, M.P. and Tildesley, D.J. (1987). Computer Simulation of Liquids. Oxford University Press
  (§5.3, cell lists).
* Torquato, S., Uche, O.U. and Stillinger, F.H. (2006). Random sequential addition of hard
  spheres in high Euclidean dimensions. Physical Review E 74, 061308.
* Scott, G.D. and Kilgour, D.M. (1969). The density of random close packing of spheres. Journal
  of Physics D 2(6), 863–866.
* Di Felice, R. (1994). The voidage function for fluid-particle interaction systems.
  International Journal of Multiphase Flow 20(1), 153–159.
* Crowe, C.T., Sharma, M.P. and Stock, D.E. (1977). The particle-source-in cell (PSI-CELL) model
  for gas-droplet flows. Journal of Fluids Engineering 99(2), 325–332.
* Tsuji, Y., Kawaguchi, T. and Tanaka, T. (1993). Discrete particle simulation of
  two-dimensional fluidized bed. Powder Technology 77(1), 79–87.
* Zhu, H.P., Zhou, Z.Y., Yang, R.Y. and Yu, A.B. (2007). Discrete particle simulation of
  particulate systems: Theoretical developments. Chemical Engineering Science 62(13), 3378–3396.
* Peng, Z., Doroodchi, E., Luo, C. and Moghtaderi, B. (2014). Influence of void fraction
  calculation on fidelity of CFD-DEM simulation of gas-solid bubbling fluidized beds. AIChE
  Journal 60(6), 2000–2018.
* Zhou, Y.C., Wright, B.D., Yang, R.Y., Xu, B.H. and Yu, A.B. (1999). Rolling friction in the
  dynamic simulation of sandpile formation. Physica A 269(2–4), 536–553.
* Wensrich, C.M. and Katterfeld, A. (2012). Rolling friction as a technique for modelling
  particle shape in DEM. Powder Technology 217, 409–417.
* Zhou, Y.C., Xu, B.H., Yu, A.B. and Zulli, P. (2002). An experimental and numerical study of the
  angle of repose of coarse spheres. Powder Technology 125(1), 45–54.
* Beverloo, W.A., Leniger, H.A. and van de Velde, J. (1961). The flow of granular solids through
  orifices. Chemical Engineering Science 15(3–4), 260–269.
* Ergun, S. (1952). Fluid flow through packed columns. Chemical Engineering Progress 48(2),
  89–94.
* Wen, C.Y. and Yu, Y.H. (1966). A generalized method for predicting the minimum fluidization
  velocity. AIChE Journal 12(3), 610–612.
* Richardson, J.F. and Zaki, W.N. (1954). Sedimentation and fluidisation: Part I. Transactions of
  the Institution of Chemical Engineers 32, 35–53.
* Kunii, D. and Levenspiel, O. (1991). Fluidization Engineering, 2nd ed. Butterworth–Heinemann.
