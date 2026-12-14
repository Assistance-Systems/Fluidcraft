# Aerosol deposition in a 90° bend (`particles-bend-deposition`)

## Purpose
Particles too heavy to follow the flow round a bend hit the outer wall: inertial deposition,
the cause of losses in sampling lines, inhalation through the airways and erosion in pipe
bends. The case checks the particle solver's deposition on walls (boundaries set to Stick),
the fates counted per boundary, and the drag in a curved, developing flow against the classic
measurements of Pui, Romay-Novas and Liu (1987).

**Status: not run yet.** The full bend needs a meshed bend with a developed inlet flow; the
reference points are still to be digitised. Until then the quick run checks the mechanism the
case rests on, inertial impaction, against an exact result (below).

## Reference
Pui, D.Y.H., Romay-Novas, F. and Liu, B.Y.H. (1987). Experimental study of particle deposition
in bends of circular cross section. Aerosol Science and Technology 7(3), 301–315.
Experiment: monodisperse aerosol drawn through 90° bends of circular tubes at laminar and
turbulent Reynolds numbers; the fraction deposited in the bend is measured against the Stokes
number of the particles (particle relaxation time × mean speed / tube radius or diameter: check
the paper's definition before comparing). Data: measured points in the paper's figures, to be
digitised with the figure numbers recorded in reference.csv.

**What to compare:** deposition efficiency η (fraction of the particles entering the bend that
deposit in it) against Stokes number, for each Reynolds number of the paper; the laminar series
first (no random walk), then the turbulent ones.

## Set-up (planned)
* Geometry, tube diameter, bend radius (curvature ratio) and Reynolds numbers from the paper.
  A straight tube before the bend long enough for the flow profile the paper reports, and a
  short one after.
* Steady FV run, laminar or k-ω SST; then particles one-way, Schiller–Naumann drag, walls Stick,
  inlet and outlet Escape; a surface injector on the inlet at the flow's velocity, a few
  thousand parcels per particle size (the advisor's rule bp.particles.few_parcels), sizes chosen
  to give the paper's Stokes numbers.
* η = (parcels stuck on the bend's wall) / (parcels entering the bend), from `particles.fates`
  (give the bend's wall its own boundary so its count is separate from the straight tubes').

## The quick run: impaction in a stagnation-point flow
In the plane stagnation-point flow u = a (−x, y) towards a wall at x = 0, a particle with
Stokes drag obeys τ ẍ + ẋ + a x = 0 across the wall: it reaches the wall only when that
oscillation is under-damped, at a Stokes number St = a τ above ¼. Below, it comes ever closer
without touching the wall and the flow carries it away. Four parcels start with the flow's
velocity at x = 0.94 m, y₀ = 0.15, 0.2, 0.25 and 0.35 m (a = 10 1/s, a 1 × 1 m domain of
40 × 20 cells, the wall sticky, the top an outlet). Solving the equation for each start gives
0, 3, 4 and 4 parcels on the wall at St = 0.1, 0.5, 1 and 2 (at St = 0.5 the parcel from
y₀ = 0.35 m leaves at y = 1 m before it reaches the wall); each outcome holds with a wide margin.
FluidCraft gives exactly these counts.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (stagnation flow) | parcels on the wall of 4 at St = 0.1, 0.5, 1, 2 | 0, 3, 4, 4 | 0, 3, 4, 4 (exact) |
| bend | deposition efficiency against St | not run | to be digitised |

## Tolerances
Quick run: exact counts. Bend (planned): deposition efficiency within 0.1 of the measured points
for laminar flow and 0.15 for turbulent flow (measurement scatter and the random walk), to be
set from the first runs.

## Known limitations
The flow at a particle is the cell value carried to it by the cell's gradient (a linear
reconstruction, with no-slip walls as neighbours at rest), so near the wall the first cells'
size matters for small Stokes numbers. Turbulent deposition relies on the
isotropic random walk, which overpredicts deposition of small particles near walls (no
near-wall anisotropy of the fluctuations).

## How to run
Quick run: `cargo xtask validate particles-bend-deposition`, or
`cargo test -p fluidcraft-particles --test validation impaction -- --nocapture`. Under a second.

## Sources (clean-room)
* Pui, D.Y.H., Romay-Novas, F. and Liu, B.Y.H. (1987). Experimental study of particle deposition
  in bends of circular cross section. Aerosol Science and Technology 7(3), 301–315.
* Gosman, A.D. and Ioannides, E. (1983). Aspects of computer simulation of liquid-fuelled
  combustors. Journal of Energy 7(6), 482–490 (random walk for the turbulent runs).
