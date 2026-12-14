# Particle picked up by a uniform stream and stopped by still air (`particles-relaxation`)

## Purpose
Checks how a particle follows a change of the flow, the time scale behind every Stokes number:
a particle released at rest in a uniform stream speeds up to the stream's speed, and a particle
shot into still air stops after its stopping distance. Both follow an exponential with the drag
relaxation time τ. It exercises the exact velocity and position update over a step, the
velocity of the flow at the particle (a uniform field must stay uniform), and the tracking
through a distorted polyhedral mesh.

## Reference
Exact solution of dv/dt = (u − v)/τ with Stokes drag (τ = ρ_p d² / 18 μ) in a uniform flow u = U:

    v(t) = U + (v₀ − U) e^(−t/τ),   x(t) = x₀ + U t + (v₀ − U) τ (1 − e^(−t/τ)).

Stopped by still air (U = 0) the particle comes to rest after the stopping distance v₀ τ. For
the case's particle τ = 3.086420e-2 s and v₀ τ = 1.543210e-2 m (reference.csv).

## Set-up
* Air, ρ_f = 1.2 kg/m³, μ = 1.8e-5 Pa·s, no gravity.
* One particle, d = 100 µm, ρ_p = 1000 kg/m³, Stokes drag, no turbulent dispersion.
* Picked up: the air moves at 0.5 m/s along the channel, the particle starts at rest. Stopped:
  the air is at rest, the particle starts at 0.5 m/s along the channel.
* Mesh: a 100 × 10 × 10 mm channel of 20 × 2 × 2 polyhedra, interior points moved by up to 15 %
  of a cell. The outlet lets the particle out, the other sides bounce it.
* Transient: 30 time steps of 5 ms (4.8 relaxation times); the particle crosses several cells.

## Results
| Metric | FluidCraft | Reference | Error |
|---|---|---|---|
| velocity after every step, both variants | exact solution | exact | < 5e-10 m/s |
| position after every step, both variants | exact solution | exact | < 1e-10 m |
| distance after 4.81 τ (stopped) | 1.530677e-2 m | v₀ τ (1 − e^(−4.81)) | round-off |

## Tolerances
Round-off: in a uniform flow the update over a step is the exact solution, whatever the step.

## Known limitations
The exactness holds for Stokes drag. With Schiller–Naumann or Morsi–Alexander drag the relaxation
time depends on the slip and is taken at the start of each step (first order in the step for
the slip change within it). The status stays "not-validated" until the case is reviewed; the
check itself is against an exact solution and passes.

## How to run
`cargo xtask validate particles-relaxation`, or directly
`cargo test -p fluidcraft-particles --test validation relaxation -- --nocapture`. Under a second.

## Sources (clean-room)
* Stokes, G.G. (1851). On the effect of the internal friction of fluids on the motion of
  pendulums. Transactions of the Cambridge Philosophical Society 9, 8–106.
* Crowe, C.T., Schwarzkopf, J.D., Sommerfeld, M. and Tsuji, Y. (2012). Multiphase Flows with
  Droplets and Particles, 2nd ed. CRC Press (momentum response time, stopping distance).
