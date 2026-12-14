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
| **50 / 8** (test) | 0.5 | BDF2 | level potential | **−6.5 %** | 2.3 % | 3.5 % of H |
| 50 / 8 | 0.15 | BDF2 | level potential | −4.4 % | 2.5 % | 2.4 % |
| 80 / 12 | 0.5 | BDF2 | level potential | −3.3 % | 1.8 % | 1.7 % |
| 50 / 8 | 0.5 | Euler | level potential | −7.3 % | 2.4 % | 3.4 % |
| 50 / 8 | 0.5 | BDF2 | face mixture | −5.9 % | 3.2 % | 6.9 % |
| 50 / 8 | 0.5 | Euler | level potential, side neighbours in the local level (before the fix) | −12.1 % | 4.1 % | 5.0 % |

The height loss falls with smaller cells and time steps, as numerical damping should; what is
left at 50 cells per λ is mostly the spatial discretisation of the surface and the momentum.

Two findings on the way:

* **Local level.** The level-potential gravity term (the default; it keeps still water at
  rest on cells at an angle to gravity) first took the local surface level of a cut cell from
  the cell and all its face neighbours. On a wave's flank the side neighbours hold the surface
  at another height, and averaging them in made the pressure see a flattened wave: about 6 %
  of the height per wave length, whatever the mesh. The level now comes from the cell and its
  neighbours above and below (faces that look up or down by more than 60°; the others count as
  the cell itself, like a boundary face). A level surface gives every group the same plane, so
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
