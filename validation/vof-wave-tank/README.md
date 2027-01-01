# vof-wave-tank: regular waves through a 2D numerical wave tank

A Stokes 5th-order wave (H = 0.04 m, T = 1 s, d = 0.5 m, λ = 1.518 m, H/λ = 0.026) is made at
the left end by the wave boundary (α and velocity of the wave on the inlet faces) and a 1 λ
forcing zone towards the wave, crosses a 2 λ working section and is absorbed by a 1.5 λ
forcing zone towards calm water in front of a slip wall. Forcing zones (Perić &
Abdel-Maksoud 2016) add the implicit term −ρσ(u − u_ref) to the momentum equations and relax
α towards the wave the same way; σ = 2ω·s², s going from 0 at the inner end of the zone to 1
at the boundary. The water the zones add or take is booked, so the volume balance closes to
round-off. 8 periods are run; heights are taken over the last 3 at 13 probes over one λ in
the middle of the working section.

| Cells per λ / per H | Courant | Time | Gravity term | Wave height | Reflection | RMS of η − η_exact |
|---|---|---|---|---|---|---|
| **50 / 8** (test) | 0.5 | BDF2 | water level in its cell | **−3.0 %** | 0.8 % | 2.3 % of H |
| 50 / 8 | 0.15 | BDF2 | water level in its cell | −1.5 % | 0.5 % | 1.6 % |
| 80 / 12 | 0.5 | BDF2 | water level in its cell | −1.4 % | 0.6 % | 1.2 % |
| 50 / 8 | 0.5 | Euler | water level in its cell | −3.5 % | 0.9 % | 2.2 % |
| 50 / 8 | 0.5 | BDF2 | water spread over its cell | −2.8 % | 1.0 % | 1.9 % |
| 50 / 8, up to 0.14.0 | 0.5 | BDF2 | level of a cell with its neighbours above and below | −6.5 % | 2.3 % | 3.5 % |

The height loss falls with smaller cells and time steps, as numerical damping should.

Three findings on the way:

* **The face between water and air.** Up to 0.14.0 the pressure's coefficient on a face between a full and an empty cell took
  all of the way between their centres for air, and the pressure in the water was that of a surface half a cell off. The waves lost twice as
  much height (−6.5 % instead of −3.0 %, −4.4 % instead of −1.5 % with short steps) and came back
  from the far end three to five times as high. See "The face between water and air" in VALIDATION.md.
* **Local level.** The gravity term that keeps still water at
  rest on cells at an angle to gravity (the default) first took the local surface level of a cut cell from
  the cell and all its face neighbours. On a wave's flank the side neighbours hold the surface
  at another height, and averaging them in made the pressure see a flattened wave: about 6 %
  of the height per wave length, whatever the mesh. Then the level came from the cell and its
  neighbours above and below. Now every cell's water lies level at the bottom of that cell, so no neighbour can flatten a wave,
  and spray weighs what it should. A level surface gives every cell the same level, so
  still water stays exactly at rest on rotated meshes as before (`vof_rotated`).
* **BDF2 needs a second-order α step.** With BDF2 momentum and the α step carrying the flux
  of the previous time level, waves grew by about 2π²/N per period (N steps per period): +12.7 %
  in this tank. Backward Euler damped the same amount, so the pair was neutral by accident.
  The α step now carries the flux extrapolated to the middle of the step (Adams–Bashforth 2),
  which makes the coupling second order and neutral; a model oscillator shows the same:
  growth 1.103 per period at N = 100 with the old flux, 1.000 with the extrapolated one.

HRIC instead of the default interface scheme and stronger or weaker zones (σ = ω or 4ω)
changed the height by less than 1 %.

Volume balance: 4e-14 of the water volume.

Run: `cargo test -p fluidcraft-fv --release --test vof_waves -- --nocapture` (about 60 s);
`NL`, `NH`, `CO`, `NT`, `TS` (1 Euler, 2 BDF2), `LG`, `HRIC`, `ZS`, `H`, `T`, `D` change the setup.
