# Particle dispersion in decaying grid turbulence (`particles-grid-dispersion`)

## Purpose
Turbulence scatters particles: how far, and how much less for heavy particles that fall through
the eddies, sets the spread of sprays, dust and pollutants. The case checks the discrete random
walk (Gosman and Ioannides 1983) that FluidCraft uses for turbulent dispersion with a RANS
model, against the measurements of Snyder and Lumley (1971) for four kinds of particles in grid
turbulence.

**Status: not run yet.** The full case needs the decaying grid turbulence (k and ε along the
tunnel) and the digitised measurements. Until then the quick run checks the random walk against
its exact statistics and the crossing-trajectories effect (below).

## Reference
Snyder, W.H. and Lumley, J.L. (1971). Some measurements of particle velocity autocorrelation
functions in a turbulent flow. Journal of Fluid Mechanics 48(1), 41–71.
Experiment: nearly isotropic turbulence behind a grid in a vertical wind tunnel with upward
flow; particles from light (hollow glass beads, close to fluid particles) to heavy (copper beads)
are released on the axis and followed; their velocity autocorrelations and mean-square lateral
displacements are measured against time behind the grid. Heavy particles falling through the
eddies lose correlation sooner and spread less (the crossing-trajectories effect). Data: the
paper's figures, to be digitised with the figure numbers recorded in reference.csv.

**What to compare:** mean-square lateral displacement against time (or distance) behind the
grid, for each particle kind; then the particle velocity autocorrelation if the run records it.

## Set-up (planned)
* Tunnel section, grid mesh size, mean speed, particle kinds (diameter, density) from the paper.
* Steady FV run of the tunnel with a RANS model, or k and ε set to decay as the paper measured
  them (the case needs the measured decay, not a model's prediction of it, to test the walk).
* Gravity against the flow, particles one-way with Schiller–Naumann drag and the random walk on;
  a point injector on the axis at the first measuring station, thousands of parcels per kind
  (the advisor's rule bp.particles.few_parcels); the spread read from the tracks.

## The quick run: the random walk's own statistics
Homogeneous turbulence k = 0.5 m²/s², ε = 2 m²/s³ carried by a uniform 5 m/s stream (a 4 × 1 × 1 m
box of 16 × 4 × 4 cells), gravity against the stream. In the walk each eddy gives a fluid particle
a velocity u′ with variance 2k/3 for its lifetime t_e = l_e / √(2k/3), l_e = C_μ^¾ k^{3/2} / ε, so
after n eddies the spread across the stream has the exact variance n (2k/3) t_e² (a sum of n
independent steps). 2000 parcels of 1 µm droplets (fluid particles) and 2000 of 200 µm glass
beads (falling at about 1.4 m/s through eddies of 3 cm) are followed for 8 eddy lifetimes.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick | lateral variance of fluid particles after 8 eddies | 6.747e-3 m² | 6.750e-3 m² (exact expectation; ±2 % sampling) |
| quick | the same with seeds 11, 12345, 987654 | +1.9 %, −1.9 %, −3.3 % | sampling error about 2 % |
| quick | 200 µm glass against fluid particles | 0.39 | below 1 (crossing trajectories) |
| grid turbulence | mean-square displacement against time | not run | to be digitised |

## Tolerances
Quick run: 8 % on the fluid particles' variance (four standard errors of the 4000 samples), and
the heavy beads below 0.6 of it. Grid turbulence (planned): 25 % on the mean-square displacement,
to be set from the first runs.

## Known limitations
The walk is isotropic (all three fluctuations from k) with a fixed eddy lifetime; it does not
reproduce the exponential tail of the velocity autocorrelation, and its crossing time uses the
slip at the start of each eddy. No Basset force.

## How to run
Quick run: `cargo xtask validate particles-grid-dispersion`, or
`cargo test -p fluidcraft-particles --test validation random_walk_dispersion -- --nocapture`.
Under a second.

## Sources (clean-room)
* Snyder, W.H. and Lumley, J.L. (1971). Some measurements of particle velocity autocorrelation
  functions in a turbulent flow. Journal of Fluid Mechanics 48(1), 41–71.
* Gosman, A.D. and Ioannides, E. (1983). Aspects of computer simulation of liquid-fuelled
  combustors. Journal of Energy 7(6), 482–490.
