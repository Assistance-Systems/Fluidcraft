# Particle-laden vertical channel flow with two-way coupling (`particles-channel-two-way`)

## Purpose
At mass loadings near the air's own, particles change the flow that carries them: they take
momentum from it and damp its turbulence. The case checks FluidCraft's two-way coupling (the
particle-source-in-cell method of Crowe, Sharma and Stock 1977, the particles' drag returned to
the momentum equations as a source) against the channel measurements of Kulick, Fessler and
Eaton (1994).

**Status: not run yet.** The full case needs the developed channel flow, the digitised profiles
and, for the turbulence attenuation, a source in the turbulence equations that FluidCraft does not
have yet. Until then the quick run checks the coupling's momentum balance exactly (below).

## Reference
Kulick, J.D., Fessler, J.R. and Eaton, J.K. (1994). Particle response and turbulence
modification in fully developed channel flow. Journal of Fluid Mechanics 277, 109–134.
Experiment: fully developed downward air flow in a vertical channel of high aspect ratio, laden
with glass and copper beads of tens of micrometres at mass loadings up to the order of the air's
own; laser-Doppler measurements of gas and particle mean and fluctuating velocities across the
channel. The particles attenuate the gas turbulence, more for higher Stokes number and loading,
most in the streamwise direction away from the walls. Data: the paper's profiles, to be
digitised with the figure numbers recorded in reference.csv.

**What to compare:** gas streamwise and wall-normal turbulence intensity across the channel
against mass loading; particle mean velocity and its lag or lead on the gas; particle velocity
fluctuations.

## Set-up (planned)
* Channel width, aspect ratio, Reynolds number, particle kinds and loadings from the paper.
* A channel section long enough for developed flow (or a precursor), k-ω SST, gravity along the
  flow; particles two-way coupled (`coupling = "two_way"`, the advisor's rule
  bp.particles.volume_fraction asks for it above a volume fraction of about 1e-6), walls Rebound;
  a surface injector on the inlet with the mass flow of the loading.
* Steady with the particles tracked every `coupling_every` iterations, or transient with the
  time step below the particles' relaxation time (rule bp.particles.time_step).

## The quick run: the coupling's momentum balance
50 µm grit (2500 kg/m³, 0.2 kg/s) released at rest into a uniform 3 m/s stream in a
1 × 0.2 × 0.2 m channel of 10 × 2 × 2 polyhedra. Steady tracking: the force on the fluid summed
over the cells must be minus the momentum flux the particles gain, ṁ (v_out − v_in). Transient:
over a time step the impulse given to the fluid must be minus the parcels' momentum gain.
One-way coupling must leave the fluid alone.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick, steady | force on the fluid | −0.600000 N | −ṁ v_out = −0.600000 N |
| quick, one time step | impulse on the fluid | −2.164104e-3 N·s | −Σ m Δv = −2.164104e-3 N·s |
| quick, one-way | force on the fluid | 0 | 0 |
| channel | gas and particle velocity profiles | not run | to be digitised |

## Tolerances
Quick run: 1e-6 (steady, the outlet speed is stored in single precision) and 1e-9 (transient)
relative; the impulse is the exact integral of the drag over each step. Channel (planned): set
from the first runs.

## Known limitations
The particles' drag enters the momentum equations only (an explicit source; steady runs relax
it by half each time the particles are tracked). There is no source in the k and ε/ω equations,
so the turbulence attenuation the paper measured is not modelled; the particles' volume is not
taken from the fluid; no particle-particle collisions (four-way coupling).

## How to run
Quick run: `cargo xtask validate particles-channel-two-way`, or
`cargo test -p fluidcraft-particles --test validation two_way -- --nocapture`. Under a second.

## Sources (clean-room)
* Kulick, J.D., Fessler, J.R. and Eaton, J.K. (1994). Particle response and turbulence
  modification in fully developed channel flow. Journal of Fluid Mechanics 277, 109–134.
* Crowe, C.T., Sharma, M.P. and Stock, D.E. (1977). The particle-source-in cell (PSI-CELL) model
  for gas-droplet flows. Journal of Fluids Engineering 99(2), 325–332.
* Elghobashi, S. (1994). On predicting particle-laden turbulent flows. Applied Scientific
  Research 52(4), 309–329.
