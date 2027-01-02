<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Large-eddy and detached-eddy simulation (LES, DES)

The finite-volume (pressure-based) solver runs two kinds of scale-resolving simulation besides
the RANS models:

* **LES**, large-eddy simulation: the grid and the time steps resolve the large,
  energy-carrying eddies, and a subgrid model takes the eddies smaller than a cell.
* **DES**, detached-eddy simulation (hybrid RANS-LES): a RANS model (k-ω SST or
  Spalart–Allmaras) in the attached boundary layers and LES in the separated flow away from
  walls, where the grid resolves the eddies.

A third, **SST-SAS** (scale-adaptive simulation), is k-ω SST with a source that lets it resolve
eddies where the flow breaks up by itself, with no switch that depends on the cell size; it
runs as DES does (transient, Courant number about 1, the same time statistics) and is described
with the RANS models in [Turbulence models](turbulence-models.md#sst-sas).

Both run transient. They give what a RANS model averages away: the unsteady loads, the
fluctuations, the spectra and the mean flow of massively separated flows. They cost far more:
a fine grid where the eddies matter, small time steps and a long run to average.

| | RANS | DES | LES |
|---|---|---|---|
| Boundary layers | modelled | modelled (RANS) | resolved (y⁺ ≈ 1, Δx⁺ 50–150, Δz⁺ 15–40) |
| Separated flow, wakes | modelled | resolved | resolved |
| Time | steady or transient | transient | transient |
| Typical use | forces, pressures, design loops | bluff bodies, cars, buildings, cavities at high Re | moderate Re, transition, noise sources, reference data |

The lattice Boltzmann solver has its own Smagorinsky LES, which switches on by itself when
the lattice is too coarse for the Reynolds number, with [the law of the wall](lattice-wall-law.md)
for its walls from a Reynolds number of 500 000, and with a steady shear left out where
[a plume rises](lattice-gas.md#how-it-works); this page is about the finite-volume solver.
The advisor tells when the lattice does it (`bp.mesh.lattice_under_resolved`). Below that
Reynolds number its forces are then indicative only (a sphere at Re 1000 on 16 cells per diameter
had a drag coefficient of 0.75 against about 0.44 in FluidCraft's validation).

## Setting it up

**Studio:** select the physics' *Turbulence* model and pick *LES* or *DES (hybrid RANS-LES)*;
the time model becomes transient by itself. Below it, LES shows the *Subgrid model* and its
*Subgrid model constant*; DES shows the *DES formulation* and the *RANS model under DES*
(and the wall treatment, as for RANS). Both show *Synthetic inflow turbulence*. The *Time
model* node shows *Time statistics* and *Statistics start* for a transient run.

**Commands** (Studio, the command line and the MCP server use the same ones):

```json
{"command": "physics.set", "name": "Fluid", "turbulence": "les"}
{"command": "scale_resolving.set", "physics": "Fluid", "subgrid": "dynamic_smagorinsky"}
{"command": "physics.set", "name": "Fluid", "turbulence": "des"}
{"command": "scale_resolving.set", "physics": "Fluid", "des": "iddes", "des_base": "spalart_allmaras"}
{"command": "scale_resolving.set", "physics": "Fluid", "statistics": "on", "statistics_start": 0.5}
{"command": "scale_resolving.set", "physics": "Fluid", "synthetic_inflow": true}
```

`scale_resolving.set` takes any of `subgrid` (`wale`, `smagorinsky`, `dynamic_smagorinsky`),
`constant` (C_w or C_s; it is then yours, `value.reset` with node
`physics/<name>/scale_resolving` and field `constant` gives it back), `des` (`des`, `ddes`,
`iddes`), `des_base` (`k_omega_sst`, `spalart_allmaras`), `statistics` (`auto`, `on`, `off`)
`statistics_start` (s of simulated time; `value.reset` hands the choice back to the
solver) and `synthetic_inflow` (`true`: synthetic eddies at the inlets).

**Case file:**

```toml
[[setup.physics]]
name = "Fluid"
time = "transient"
turbulence = "des"            # or "les"

[setup.physics.scale_resolving]
subgrid = "wale"              # LES: wale | smagorinsky | dynamic_smagorinsky
des = "ddes"                  # DES: des | ddes | iddes
des_base = "k_omega_sst"      # DES: k_omega_sst | spalart_allmaras
statistics = "auto"           # auto (LES and DES) | on | off
synthetic_inflow = false      # true: synthetic eddies at the inlets
```

Without the `scale_resolving` table the defaults apply: WALE, SST-DDES, statistics on.

## The models

### LES subgrid models

The filter width is the cube root of the cell volume, Δ = V^(1/3) (on a one-cell-thick 2D
mesh, the square root of the cell's area). The subgrid viscosity ν_t comes from the resolved
velocity gradient g_ij = ∂u_i/∂x_j in every outer iteration; there are no transport equations.

* **WALE** (default; Nicoud & Ducros 1999):
  ν_t = (C_w Δ)² (S^d_ij S^d_ij)^(3/2) / ((S_ij S_ij)^(5/2) + (S^d_ij S^d_ij)^(5/4)), with
  S^d_ij the traceless symmetric part of g². It vanishes in pure shear, so laminar flow and the
  viscous sublayer need no damping, and it grows as y³ from a wall. C_w = 0.325 (Nicoud and
  Ducros relate it to Smagorinsky's constant by C_w² ≈ 10.6 C_s²; 0.325 matches C_s = 0.1).
* **Smagorinsky** (Smagorinsky 1963) with van Driest damping (1956):
  ν_t = (C_s Δ D)² |S|, |S| = √(2 S_ij S_ij), D = 1 − exp(−y⁺/26), y⁺ from the friction
  velocity of the nearest wall face. C_s = 0.1, the value for wall-bounded shear flows
  (Deardorff 1970); Lilly's (1967) 0.17 suits isotropic turbulence.
* **Dynamic Smagorinsky** (Germano et al. 1991, with Lilly's 1992 least squares): C = C_s² in
  every cell from the resolved flow, C = ⟨L_ij M_ij⟩/⟨M_ij M_ij⟩, with a test filter of twice
  the grid's width (the volume-weighted mean over a cell and its face neighbours), averaged
  locally (there are no homogeneous directions on a general mesh) and clipped to
  0 ≤ C ≤ 0.09.

LES always takes the all-y⁺ wall law: where the first cell is at y⁺ ≈ 1 it is no slip, where
it is coarser the law of the wall gives the friction (a wall-modelled LES, less accurate).

### DES formulations

The RANS model's length scale l_RANS is replaced by a hybrid length l that falls to
C_DES Δ (Δ the longest edge of the cell) where the grid resolves eddies:

* **DES** (Spalart et al. 1997; on SST Strelets 2001): l = min(l_RANS, C_DES Δ). The switch
  depends on the grid alone, so a grid refined along an attached boundary layer can turn part
  of it to LES without resolved eddies to carry the stress (modelled-stress depletion), and
  the boundary layer can separate too early (grid-induced separation).
* **DDES** (default; Spalart et al. 2006; on SST Gritskevich et al. 2012): l = l_RANS −
  f_d max(0, l_RANS − C_DES Δ) with the shielding function f_d = 1 − tanh((C_d1 r_d)^C_d2),
  r_d = (ν_t + ν)/(κ² d² √(U_ij U_ij)): f_d ≈ 0 in attached boundary layers, which stay RANS
  whatever the grid.
* **IDDES** (Shur et al. 2008; on SST Gritskevich et al. 2012): DDES with a wall-modelled LES
  branch, which takes over where the inflow carries resolved turbulence into a boundary layer
  on a fine grid, and Δ = min(C_w max(d, h_max), h_max), C_w = 0.15.

On **k-ω SST** the hybrid length enters the destruction of k (k^(3/2)/l instead of β* k ω),
with C_DES = 0.78 F1 + 0.61 (1 − F1) (Strelets 2001). On **Spalart–Allmaras** it replaces the
wall distance in the destruction term and in S̃, with C_DES = 0.65 and the low-Reynolds-number
correction Ψ of Spalart et al. (2006). The shielding constants are C_d1 = 20, C_d2 = 3 for SST
(Gritskevich et al. 2012) and 8, 3 for SA (Spalart et al. 2006).

## Numerics

* **Convection of momentum.** LES takes plain central differencing (see "Why LES takes plain central differencing" below). DES
  takes the hybrid scheme of Travin et al. (2000): per face a blend σ of upwind-biased
  (linear upwind) and plain central differencing, σ → 0 where the eddies are resolved and σ → 1 in
  the RANS regions and in irrotational flow, with the blending function of Strelets (2001)
  and the flow's convective time (body length over the reference speed) as its floor. The
  turbulence quantities, heat and scalars keep their bounded (limited linear) scheme. RANS and
  laminar runs are unchanged.
* **Time.** BDF2 with PIMPLE outer iterations. With no time step set, the solver picks it from
  the Courant number: ½ for LES in the smallest cell (V^(1/3)) at the reference speed (the
  fastest inlet, or the starting velocity), 1 for DES in the smallest cell of its LES region
  (cells farther from walls than their longest edge). A time step set on the physics is kept.
  It is not loss-free: a Taylor–Green vortex of 8 cells per wavelength that decays for one time
  unit (the exact solution loses 1.6 % of its energy) loses 2.5 % more at a Courant number of
  0.01, 3.4 % at 0.05 and 5.2 % at 0.12. The coupling of pressure and velocity takes that; tighter
  linear tolerances, more outer iterations and another under-relaxation leave it alone. Carried
  along at ten times its own speed the vortex loses 1.9 % at a Courant number of 0.15 and 33 % at
  0.56, since BDF2 damps small eddies that cross a cell in two steps: set a shorter time step
  where a fast stream carries them (see `fv/tests/les_translating_vortex.rs`).
* **Inflow.** Inlets carry a steady velocity (and RANS turbulence for DES), so an LES's
  boundary layers and wakes make their own eddies, unless synthetic inflow turbulence is on
  (below). Without it an LES makes nothing of an inlet's turbulence intensity and length scale, and
  the check before a run says so when you have set them.

**Why LES takes plain central differencing.** Until this was changed LES used the bounded
central scheme (a Gamma-type limiter that turns to upwind at every local extremum of the
velocity). An upwind face adds a viscosity of about |U| Δx / 2, and U is the whole velocity
through the face, not its fluctuation. With a mean flow 10 to 25 times the fluctuations (a
channel, a wake) the scheme's viscosity is hundreds of times the molecular one, where the
eddy viscosity of the model is 1 to 3 times it, so the scheme, not the model, sets the
dissipation, and it changes when the same turbulence is seen from a frame that moves
(Galilean invariance is lost). Measured with the exact solution of a decaying 2D Taylor–Green
vortex (8 cells per wavelength, `fv/tests/les_translating_vortex.rs`): the bounded scheme
keeps 0.82 of the exact energy for a vortex at rest and 0.20 when the same vortex is carried
along at ten times its own speed, plain central differencing 0.97 and 0.98. On the Re_τ = 395
channel at a coarse 24 × 32 × 24 grid (WALE, 20 time units of statistics, CPU) the bounded
scheme gave a bulk velocity of 29.65 u_τ against the DNS's 17.54 (+69 %, the near-wall cycle
broken: u′ 115 % high and v′ 80 % low at y⁺ ≈ 30), plain central differencing 18.96 (+8.1 %).
Central differencing is the usual choice for LES for this reason: the dissipation of an upwind-biased
scheme is far larger than the model's (Mittal & Moin 1997), and the numerical errors of low-order
schemes compete with the subgrid model in any case (Kravchenko & Moin 1997). It does not dissipate,
so the model has to, and on a grid that is too coarse for it the energy piles up at the cut-off (the shells next to it hold 1.4 to 2.9 times
the measured energy on the 32³ box of the decaying-turbulence case, and the streamwise
fluctuations of the coarse channels are 25 to 56 % high at y⁺ 5 to 50 on 24 × 32 × 24 cells and 23 to 36 % on 32 × 48 × 32). The scheme is a property of the
model, not a setting of the case: LES = central, DES = the blend above, SAS = the bounded
central scheme (the best-practice guide of Menter 2015 asks for it), and `flow.settings.convection` in the Rust API still
takes any of them.

The central part of the DES blend was the bounded central scheme too, until the same day. In a box where the blend σ is 0.25 on average
(0 in the cores of the vortices, 1 at the saddles between them; `fv/tests/des_translating_vortex.rs`, SST-DDES, a model viscosity ten times the
fluid's) the same vortex carried along at ten times its own speed keeps 0.46 of the exact energy with the plain central part and kept 0.075 with the
bounded one (plain central differencing everywhere, with the same model: 0.85; the bounded scheme everywhere: 0.18). What stays below plain
central differencing is the blend's own upwind part: linear upwind damps with the speed of the mean flow too, and σ decides where it acts.

## On the GPU

Built with the `gpu` feature, the finite-volume solver can run the single-phase step of a
scale-resolving case on the graphics card, the way it runs k-ω SST: the case is built on the
host and handed over, the fields stay on the device between the steps, and a case the device
does not have is refused by name (in plain words, with "run the case on the CPU") and runs on the
CPU as before. The CPU path does not change: its results are the same, bit for bit.

| On the GPU | On the CPU only |
|---|---|
| WALE and Smagorinsky (with the van Driest damping next to walls) | the dynamic Smagorinsky model: its test filter averages over the neighbours of every cell |
| SST-DES, SST-DDES and SST-IDDES, with the hybrid convection of momentum | DES on Spalart–Allmaras, SST-SAS |
| the central convection of momentum of an LES | |
| periodic pairs of a translation (the x and z sides of a channel) and their drive by a fixed pressure gradient | pairs that rotate, non-conformal interfaces, a drive that holds the bulk velocity or a flow rate |
| time statistics (see below) | |

A fluid with a viscosity law of the shear rate (see [Non-Newtonian fluids](non-newtonian.md)) runs
on the GPU with these models too: the models take the viscosity of each cell and wall face from the
card's own copy of the law, and the card's steps equal the CPU's to 1e-13 to 1e-11 in 64-bit numbers.

The time statistics read the velocity and pressure back from the device at the steps you ask
for and add them on the host with the same code as on the CPU, so they are the CPU's
arithmetic on the device's fields; the read-back is a small part of a step, and sampling every
few steps makes it smaller. Large-eddy simulation under a free surface runs on the CPU only
(SST-DES with a free surface is on the GPU: see
[Scale-resolving turbulence with a free surface](free-surface-des.md)).

How well it agrees: the automated tests compare the device with the CPU on a software Vulkan
device with 64-bit numbers, step by step from the same start (`fv/tests/gpu_les.rs`,
`gpu_des.rs`). After five steps of the quick channel (16 × 24 × 16 cells) the velocity, pressure,
face flux and eddy viscosity agree to 1e-13 to 1e-11 (WALE and Smagorinsky); on the small DES
channel the velocity, k, ω, ν_t, the hybrid blending and the shielding function agree to 1e-13 (the three variants, and the
LES region is the same in every cell); the same holds for the periodic channel of the Re_τ = 395 case in small, driven by a pressure
gradient (12 × 16 × 8 cells, first cell at y⁺ = 0.8, SST-DES, DDES and IDDES: velocity 4e-13, pressure 3e-12, k 3e-10). In 32-bit numbers the agreement is about 1e-4 to 1e-5,
with one exception: **a wall-resolved DES in 32-bit numbers** (a first cell below y⁺ of about 1) has the SST model's k off the CPU's
by 2.5 % of its largest value after the first step and by 16 % after four, from a start far from the channel's own turbulence (with the
first cell at y⁺ = 3 or coarser it agrees to 1e-4). The cause is not found; run a wall-resolved DES in 64-bit numbers, which is what
`gpu_les_bench --run` does when the card has them.
LES is chaotic, so a long run does not follow the CPU's in detail, and the comparison of a long run is by its statistics
(the bulk velocity and mean wall shear of 200 steps of a small channel agree to 1e-4; finer meshes and longer runs are not compared yet). The speed on a real graphics card: the coarse 48 × 64 × 48 channel (147 456 cells, 64-bit numbers, 3 outer iterations) ran 15 656 steps in 5 539 s on a 4070 Ti through WSL, 0.35 s a step with a second run sharing the card most of the time (about 0.25 s alone, the later minutes of the run); the same mesh with SST-DDES (`--des sst-ddes`) took 322 ms a step on the card against 5.3 s on the 32 threads of the CPU (the CPU's mean of two steps, 5.33 s the first and 5.27 s the second, so the 16 times holds against either); `cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench`
times a step and runs the case. A run on that path (WSL with the dzn driver) grows by about 1.2 MB of host memory per step (12 to 14 GB after 10 000 steps; a software device stays flat): run one at a time.

## Synthetic inflow turbulence

With `synthetic_inflow = true` every uniform inlet of an LES or DES gets velocity fluctuations
from the synthetic eddy method of Jarrin et al. (2006). Eddies fill a box around the inlet
faces, as long as the inlet plus one eddy size σ on each side, in a frame with one axis along
the inflow. Each has a position x_k and a sign ε_k^i = ±1 per velocity component, and the
fluctuation at a face centre x is

u′_i(x) = u_rms / √N Σ_k ε_k^i f_σ(x − x_k),  f_σ(x) = √(V_B / σ³) Π_d f(x_d / σ),

with N = V_B / σ³ eddies in the box of volume V_B and the tent f(r) = √(3/2) (1 − |r|) for
|r| < 1, normalised so that ∫ f² dr = 1. The fluctuations then have the variance u_rms² in
each component and no correlation between components (isotropic Reynolds stresses), with
u_rms = I U from the inlet's turbulence intensity I and speed U. The eddies travel with the
inflow; one that leaves the box downstream comes back at its upstream end at a new random
place across the inlet with new signs. The eddy size σ is the inlet's turbulence length
scale, but at least two inlet faces across, as a grid carries no smaller eddies. The eddies
are in the run's checkpoints, so a restart continues them exactly, and the sequence is
repeatable (a fixed seed per inlet).

Set the inlet's turbulence intensity and length scale to what the experiment had (in Studio
on the inlet, or `value.set` with node `regions/<region>/<inlet>/turbulence` and field
`intensity` or `length_scale`); the automatic 1 % and ν_t/ν = 10 give weak, small eddies. A
wind inlet (an atmospheric boundary layer) keeps its steady profile, also in the lattice
Boltzmann solver; the check before a run says that it gets no eddies.

## Fields

| Field | Runs | What |
|---|---|---|
| Turbulent viscosity, Turbulent viscosity ratio | LES, DES | the subgrid (LES) or RANS/LES (DES) eddy viscosity |
| Subgrid filter width | LES | Δ = V^(1/3), m |
| Dynamic Smagorinsky coefficient | dynamic LES | C = C_s² |
| DES shielding function | DDES, IDDES | f_d (f̃_d for IDDES): 0 where a boundary layer is kept in RANS |
| DES LES region | DES | 1 where the grid sets the length scale (LES), 0 where the RANS model does |
| Hybrid convection blending | DES | σ of the convection: 0 central, 1 upwind |
| Courant number | LES, DES | the cell Courant number of the last step |
| Mean velocity, Mean pressure | statistics | time averages |
| Velocity RMS, Pressure RMS | statistics | RMS of the fluctuations about the mean |
| Reynolds shear stresses (u'v', u'w', v'w') | statistics | resolved covariances, m²/s² |
| Resolved turbulent kinetic energy | statistics | ½ (u'u' + v'v' + w'w') |

## Time statistics

LES and DES average the flow by default (`statistics = "auto"`); any other transient run can
switch them on. Each time step after the start adds the velocity and pressure with weight Δt
by the weighted form of Welford's update (West 1979), which keeps the small fluctuations exact
against a large mean over long runs. The automatic start is two flow-through times of the
domain (its length along the inflow over the inlet speed), so the start-up has left it; set
`statistics_start` to choose. The statistics are in the run's checkpoints, so a restarted run
continues averaging.

Average over at least about 5 to 10 flow-through times, or many vortex-shedding periods,
after the start; RMS values and spectra need longer.

### In a lattice Boltzmann run

A run on the lattice resolves its eddies too, so it averages by default as well and gives the same
fields. It does not take in every step: it looks at the flow whenever the fastest of it has gone two
cells, which is every 20 to 40 steps, since eddies are larger than that. The automatic start is two
passes of the wind through the tunnel, and half-way through the run at the latest. In still air no
wind says how long a pass is, so there it is when what rises over a fire or a warm part could have
gone the length of the domain ten times. The run says from when on its mean is. A `statistics_start`
that you set stands, and the advisor says so where the run would end before it. For a longer mean, run
longer under **Stopping criteria**: a run that has ended goes on with the mean it has.

A **Point probe** report reads these fields too. With *Mean velocity* at a door it is the mean wind there so
far, and its curve shows whether the mean has settled.

A façade has to hold the strongest suction of a storm, not the mean of it. A
[field function](../user-guide.md#parameters-and-expressions) gives an estimate in every cell:
`${Mean pressure} - 3.5 * ${Pressure RMS}`, with the peak factor of 3.5 that Eurocode 1 (EN 1991-1-4)
has behind its gusts. At the corners of roofs single peaks go further than that.

What the air carries has a mean too: **Mean temperature**, **Mean … concentration** of each gas, the
mean of each scalar, and **Mean visibility** in the smoke of a fire. The lattice keeps the mean of what
a cell holds in its own volume, and the temperature, the gases' fractions and the visibility are worked
out from that mean. So where the density follows the temperature they are means weighted with the
density (Favre's): hot, light gas counts for less than cold air of the same volume. A scalar of your
own is the amount in a cell as its own field shows it, and its mean is that field's mean over time,
whatever the density does.

Finer boxes that [move with the flow](lattice-refinement.md) take their means along; a cell that is
divided hands its mean to the cells it becomes. The means are in the run's restart files. They take
44 bytes of memory a cell and 8 more for each thing that the air carries. Where the computer or its
graphics card has no room for them the run goes without, and says so.

## Best practice (advisor)

The advisor checks LES and DES set-ups and runs (`advice.list`):

| Rule | What it checks | Source |
|---|---|---|
| `physics.needs_transient` | LES and DES need a transient run (an error, with the fix) | |
| `bp.les.courant` | more than 5 % of the resolved cells above Courant 1 at the end of a run; a time step you set | Menter (2015) |
| `bp.les.wall_resolution` | an LES whose first cells sit above y⁺ ≈ 2 (median) | Piomelli & Chasnov (1996); Choi & Moin (2012) |
| `bp.les.reynolds` | an LES at a Reynolds number of a million or more on the body: DES instead | Choi & Moin (2012); Spalart (2009) |
| `bp.des.grid_induced_separation` | the original DES: use DDES | Menter & Kuntz (2004); Spalart et al. (2006); Shur et al. (2008) |
| `bp.des.grey_area` | the RANS-to-LES switch in separated shear layers: grid there | Spalart (2009); Spalart (2001) |
| `bp.les.statistics_time` | a run that ends before the statistics start, or averages less than 5 flow-through times | Menter (2015); Mockett et al. (2010) |

Grids: for a wall-resolved LES, Δx⁺ ≈ 50–150 along the flow, Δz⁺ ≈ 15–40 across it and the
first cell at y⁺ ≈ 1 (Piomelli & Chasnov 1996); the cell count then grows about as Re^(13/7)
(Choi & Moin 2012). For DES, cells of about equal sides in the regions where the eddies are
resolved, and a RANS-quality grid in the boundary layers (Spalart 2001).

## Validation

**LES: partial; DES, DDES and IDDES: partial (the wall-resolved channel; the separated flow of `fv-ddes-backstep` is not run); SAS: not validated yet.**

* `validation/fv-les-decaying-isotropic` (Comte-Bellot & Corrsin 1971) runs: 32³ cells, WALE and Smagorinsky, a random solenoidal start with the
  measured spectrum at x/M = 42, compared at 98 and 171 below the box's cut-off (`fv/tests/les_decaying_isotropic.rs`, about 4 minutes). With the plain central
  differencing LES takes, the energy of the shells below 0.96 1/cm is 13.0 % high at station 98 and 19.3 % low at 171 with WALE (12.5 % high and 10.2 % low with
  Smagorinsky), the shells below 0.39 1/cm are 5.0 % and 32.0 % low (2.7 % and 24.0 %), the energy of all resolved shells 35.8 % and 16.0 % high (24.1 % and
  7.1 %: a pile-up next to the cut-off, where the shells hold 1.4 to 2.9 times the measured energy), and the decay between the stations is 14.6 % (13.7 %) too
  fast. The bounded central scheme LES had before gave 10.5 % and 1.9 % on the same run, but it drains eddies by the speed of the mean flow (see "Why LES takes
  plain central differencing"), and this box has no mean flow. At 64³ (WALE, 258 steps) the pile-up in the range the 32³ box resolves is gone (the shells 9–15 hold 0.96 to 1.19 times the measured energy at station 98), the shells 1–8
  are 8 % low at station 98 and 30 % low at 171, the shells next to the 64³ cut-off hold 1.2 to 2.1 times the measured energy, and the decay between the stations is 25 % too fast. With Smagorinsky (C_s 0.17) at 64³ every shell up to the cut-off is within 21 % (station 98) and 26 % (station 171) of the measured energy and the decay is 15.8 % too fast: the pile-up of the WALE run is its weak eddy viscosity at the cut-off on this grid, not the scheme alone. Status **partial**.
* `validation/fv-les-channel-retau395` (Moser, Kim & Mansour 1999) runs as a periodic, pressure-gradient-driven case (`fv/tests/les_channel_retau395.rs`; its quick tier,
  a small mesh over three flow-through times, holds the mean-flow momentum balance to 0.3 %), and its DNS rows are in `reference.csv`. On 32 × 48 × 32 cells (Δx⁺ ≈ 78, WALE, CPU, 15 time units of statistics) the bulk velocity is 17.78 u_τ against the DNS's 17.54 (+1.3 %; 18.96 on 24 × 32 × 24 and 29.65 with the bounded scheme), the mean velocity is within 6 % and −u′v′ within 7 % of the DNS over y⁺ 5 to 300, the streamwise fluctuations are 23 to 36 % high and the wall-normal ones 12 to 45 % low near the wall. Full size (48 × 64 × 48, Δx⁺ ≈ 52, the 4070 Ti in 64-bit numbers, 25 time units of statistics): the bulk velocity is 17.07 u_τ against the DNS's 17.54 (−2.7 %), the mean velocity within 4.1 % and −u′v′ within 3.5 % at y⁺ 15 to 300, the streamwise fluctuations 11 to 20 % high and the wall-normal ones 14 to 28 % low in the buffer layer (the worst of 40 comparisons is v′ at y⁺ 5, −28.0 %). Status **partial**.
* The exact test of the momentum convection of an LES is `fv/tests/les_translating_vortex.rs` (no validation case of its own): a Taylor–Green vortex of 8 cells per
  wavelength, decaying as the exact solution does, at rest and carried along at ten times its own speed. Plain central differencing keeps 0.975 and 0.981 of the
  exact energy, the bounded central scheme 0.816 and 0.204. In longer steps the vortex at rest keeps 0.966 (Courant number 0.05) and 0.948 (0.12).
* The same test for the hybrid scheme of a DES is `fv/tests/des_translating_vortex.rs`: SST-DDES in a periodic box that starts with a turbulence of viscosity ratio 10
  (a laminar vortex gives the model no eddy viscosity and the blend then goes to upwind, which says nothing about the central part), so the reference is plain central
  differencing with the same model. Energy at the end over the exact solution's (molecular viscosity only), at rest and carried along at ten times the vortex's speed:
  the blend 0.798 and 0.462 (0.729 and 0.075 with the bounded central part it had until 2026-12-18), plain central differencing 0.850 and 0.855, the bounded scheme
  0.714 and 0.179; SST-DES and SST-IDDES at ten times the speed 0.462 against 0.855.
* `validation/fv-des-channel-retau395` (the channel of the LES case with the detached-eddy models; `fv/tests/des_channel_retau395.rs` for its quick tier, 50 s, the three models on a small mesh, each holding the mean-flow momentum balance to 0.3 %) was run on the 4070 Ti for
  each of SST-DDES, SST-IDDES and the original SST-DES (48 × 64 × 48, 64-bit numbers, 50 time units, the statistics of the last 25, one realisation each; `gpu_les_bench --des`). Each model does what its design says, and none gives the DNS.
  **SST-DDES stays a RANS model** in the whole attached channel (bulk velocity 17.86 against the DNS's 17.54, +1.8 %, mean velocity within 4.1 %, no resolved fluctuations: the shielding function keeps the model's own
  viscosity), so the run checks its RANS branch and not the LES branch, which a DDES does not enter from a quiet start or from one with a viscosity ratio of 0.1. **SST-IDDES goes into LES mode** (a RANS layer to y⁺ 23, handing over to LES between y⁺ 25 and 60) and keeps resolved eddies, with a log-layer
  mismatch: bulk velocity +10.1 % and still falling at t = 50, mean velocity 13 to 16 % high at y⁺ 50 to 100 (the shift is built up where the model hands its stress over to the resolved eddies; the stresses add up to what the momentum
  balance asks within 3.5 %), resolved −u′v′ within 3.3 % of the DNS's from y⁺ 100. **The original SST-DES turns to LES from y⁺ 35 and grows its eddies only after t = 30** (modelled-stress depletion until then): bulk velocity +25.5 % and still falling at t = 50, mean velocity up to +51.6 %, and a flow that
  overshoots (bulk velocity 26.5 at t = 34, wall shear 1.4 to 1.5) instead of settling. **The plain central part of the blend matters in the channel:** with the bounded one of before 2026-12-18 the SST-DES run keeps no resolved fluctuation at all (bulk velocity +59.8 %, a smooth flow without turbulence), and the SST-IDDES run is 1.6 points further off in bulk velocity (+11.7 %) with its resolved v′ and −u′v′ 2.6 to 9 points further from the DNS's at every station. Status **partial**.
* `validation/fv-les-cylinder-re3900` (Parnaudeau et al. 2008) and `validation/fv-ddes-backstep` (Driver & Seegmiller 1985) are skeletons whose quick tier runs the
  smoke tests in `fv/tests/les_des.rs`.
* With a free surface: `validation/vof-standing-wave-viscous-decay` (exact viscous decay of a standing wave, Lamb; Chandrasekhar; Prosperetti) runs every model on a
  laminar wave: each leaves the decay of the run without a model alone (0.04 %), but the run without a model misses the exact decay by −37 % (see
  [free-surface-des.md](free-surface-des.md)).

The models' unit tests are in `fv/src/turbulence/les.rs` and `des.rs` (Smagorinsky viscosity in linear shear, WALE zero in pure shear, DDES shielding of an
attached boundary layer, and more).

## Limitations

* Synthetic inflow turbulence is isotropic (no Reynolds-stress tensor or profile across the
  inlet; the Cholesky scaling of Jarrin et al. is not applied) and not on wind inlets; the
  fluctuations change the inflow's mass flux by a little.
* Periodic pairs (channel, cylinder span, isotropic box) are on the CPU solver (see
  [Periodic pairs and mesh interfaces](periodic-and-interfaces.md)); on the GPU only the pairs of a
  translation are.
* The free-surface (VOF) solver runs LES, DES and SAS too; see
  [Scale-resolving turbulence with a free surface](free-surface-des.md) for what it does and what
  it leaves out.
* The upwind part of the DES blend still damps with the speed of the mean flow where σ is above zero: in the box of `fv/tests/des_translating_vortex.rs`
  (σ 0.25 on average) a vortex carried along at ten times its own speed keeps 0.46 of the exact energy, half of what plain central differencing keeps. Whether
  that matters in a real shear layer is what `validation/fv-ddes-backstep` is for; it is not run yet. DES on Spalart–Allmaras takes the same blend through the
  same operator and was not measured in the box (its initial turbulence gives the box almost no eddy viscosity, so the blend is mostly upwind there).
* IDDES uses Gritskevich et al.'s cell size without the wall-normal step of Shur et al.
* A DDES or IDDES that starts from a quiet field in an attached wall-resolved channel does not give the LES the grid could carry: the DDES stays in RANS (the shielding function is 0 where the model's viscosity is large), and the IDDES
  hands over to LES with a log-layer mismatch of 2 to 3 u_τ (`validation/fv-des-channel-retau395`). A DDES started from the case's quiet start and from one with a viscosity ratio of 0.1 and a larger disturbance ended in the same RANS solution (bulk velocity +1.8 % and +1.7 %); a start from a developed turbulent field was not tried. The original DES (no shielding)
  loses the stress where it turns to LES (the same case).
* The dynamic model averages its coefficient locally (no homogeneous directions) and clips
  backscatter.
* The statistics are cell fields: no wall-face means (mean friction), spectra or spanwise
  averaging yet. (The spectrum of a periodic box is estimated by a small FFT inside the
  decaying-turbulence test, together with the spectral synthesis of its start field; neither is a solver feature.)

## References

* Choi, H. and Moin, P., "Grid-point requirements for large eddy simulation: Chapman's
  estimates revisited", Phys. Fluids 24, 011702, 2012.
* Deardorff, J. W., "A numerical study of three-dimensional turbulent channel flow at large
  Reynolds numbers", J. Fluid Mech. 41, 453–480, 1970.
* Germano, M., Piomelli, U., Moin, P. and Cabot, W. H., "A dynamic subgrid-scale eddy
  viscosity model", Phys. Fluids A 3, 1760–1765, 1991.
* Gritskevich, M. S., Garbaruk, A. V., Schütze, J. and Menter, F. R., "Development of DDES and
  IDDES formulations for the k-ω shear stress transport model", Flow Turbul. Combust. 88,
  431–449, 2012.
* Jasak, H., Weller, H. G. and Gosman, A. D., "High resolution NVD differencing scheme for
  arbitrarily unstructured meshes", Int. J. Numer. Meth. Fluids 31, 431–449, 1999.
* Jarrin, N., Benhamadouche, S., Laurence, D. and Prosser, R., "A synthetic-eddy-method for
  generating inflow conditions for large-eddy simulations", Int. J. Heat Fluid Flow 27,
  585–593, 2006.
* Kravchenko, A. G. and Moin, P., "On the effect of numerical errors in large eddy simulations
  of turbulent flows", J. Comput. Phys. 131, 310–322, 1997.
* Lilly, D. K., "The representation of small-scale turbulence in numerical simulation
  experiments", Proc. IBM Scientific Computing Symposium on Environmental Sciences, 195–210,
  1967; "A proposed modification of the Germano subgrid-scale closure method", Phys. Fluids A
  4, 633–635, 1992.
* Menter, F. R., "Best practice: scale-resolving simulations in ANSYS CFD", version 2.0,
  ANSYS Inc., 2015.
* Menter, F. R. and Kuntz, M., "Adaptation of eddy-viscosity turbulence models to unsteady
  separated flow behind vehicles", in The Aerodynamics of Heavy Vehicles: Trucks, Buses, and
  Trains, Lecture Notes in Applied and Computational Mechanics 19, Springer, 339–352, 2004.
* Mittal, R. and Moin, P., "Suitability of upwind-biased finite difference schemes for
  large-eddy simulation of turbulent flows", AIAA J. 35(8), 1415–1417, 1997.
* Mockett, C., Knacke, T. and Thiele, F., "Detection of initial transient and estimation of
  statistical error in time-resolved turbulent flow data", 8th Int. ERCOFTAC Symposium on
  Engineering Turbulence Modelling and Measurements (ETMM8), Marseille, 2010.
* Nicoud, F. and Ducros, F., "Subgrid-scale stress modelling based on the square of the
  velocity gradient tensor", Flow Turbul. Combust. 62, 183–200, 1999.
* Piomelli, U. and Chasnov, J. R., "Large-eddy simulations: theory and applications", in
  Turbulence and Transition Modelling, Kluwer, 269–336, 1996.
* Shur, M. L., Spalart, P. R., Strelets, M. Kh. and Travin, A. K., "A hybrid RANS-LES approach
  with delayed-DES and wall-modelled LES capabilities", Int. J. Heat Fluid Flow 29,
  1638–1649, 2008.
* Smagorinsky, J., "General circulation experiments with the primitive equations. I. The basic
  experiment", Mon. Weather Rev. 91, 99–164, 1963.
* Spalart, P. R., Jou, W.-H., Strelets, M. and Allmaras, S. R., "Comments on the feasibility of
  LES for wings, and on a hybrid RANS/LES approach", 1st AFOSR Int. Conf. on DNS/LES, Ruston,
  1997.
* Spalart, P. R., "Young-person's guide to detached-eddy simulation grids", NASA
  CR-2001-211032, 2001.
* Spalart, P. R., Deck, S., Shur, M. L., Squires, K. D., Strelets, M. Kh. and Travin, A., "A
  new version of detached-eddy simulation, resistant to ambiguous grid densities", Theor.
  Comput. Fluid Dyn. 20, 181–195, 2006.
* Spalart, P. R., "Detached-eddy simulation", Annu. Rev. Fluid Mech. 41, 181–202, 2009.
* Strelets, M., "Detached eddy simulation of massively separated flows", AIAA 2001-0879, 2001.
* Taylor, G. I. and Green, A. E., "Mechanism of the production of small eddies from large
  ones", Proc. R. Soc. Lond. A 158, 499–521, 1937 (the exact vortex of `les_translating_vortex.rs`).
* Travin, A., Shur, M., Strelets, M. and Spalart, P. R., "Physical and numerical upgrades in the
  detached-eddy simulation of complex turbulent flows", in Advances in LES of Complex Flows,
  Kluwer, 239–254, 2002.
* van Driest, E. R., "On turbulent flow near a wall", J. Aeronaut. Sci. 23, 1007–1011, 1956.
* West, D. H. D., "Updating mean and variance estimates: an improved method", Commun. ACM 22,
  532–535, 1979.
