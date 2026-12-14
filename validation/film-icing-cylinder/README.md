# Ice accretion on a cylinder in an icing wind: Makkonen (1984) and ISO 12494 (`film-icing-cylinder`)

## Purpose
Atmospheric icing of structures: a cylinder (a power line, a guy wire, a mast member) in a wind
carrying supercooled droplets gathers ice, rime in cold air, glaze near freezing. The case will
check FluidCraft's film icing (droplets that join the film on the cylinder, the Messinger
balance with the wall treatment's heat transfer, runback round the cylinder) against Makkonen's
ice loads.

**Status: not run yet.** The quick run checks what the case rests on: water reaching a cold wall
in a gas flow freezes, through the case contract, with its heat budget closed.

## Reference
* Makkonen, L. (1984). Modeling of ice accretion on wires. Journal of Climate and Applied
  Meteorology 23, 929–938. The ice load on wires from the collision, sticking and accretion
  efficiencies, dM/dt = α1 α2 α3 w A v (w the liquid water content, A the cross-section, v the
  wind speed), against measured loads. Kind of reference: experiment and model.
* ISO 12494:2017. Atmospheric icing of structures (the ice classes, rime and glaze, and their
  densities).

Data: the measured ice loads against time in the paper's figures, to be digitised with their
conditions recorded in reference.csv. None are assumed here.

**What to compare:** the ice mass per length against time; rime or glaze; where the ice grows.

## Set-up (planned)
* Geometry: the paper's wire diameter in cross-flow, 2D, cells refined towards it (y+ ≈ 1).
* Physics: air, RANS, energy on; an injector of droplets upstream with the paper's droplet size
  and liquid water content; the cylinder a film wall (particle condition *Film*) with *Film
  icing* on; transient, or steady with *Icing time of a steady run*.
* Measure: the run notes' ice per wall (kg per depth), the *Ice mass per area* round the
  cylinder, the *Freezing fraction*.

## The quick run
`steady_icing_in_a_cold_channel` (fv/tests/film_icing.rs): a 2D channel of air at −20 °C, water
at 274 K fed into the film over the floor's inlet edge at 2·10⁻⁵ kg/s, steady: ice forms, the
freezing fraction stays in [0, 1], no more freezes than was fed, the heat budget closes to 10⁻⁴
of what came in, and the notes give the ice after an hour of icing.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (2D channel) | ice forms, budget | yes; closes to 10⁻⁴ | qualitative |
| full | ice mass per length against time | not run | Makkonen (1984), to be digitised |

## Tolerances
See tolerances.toml.

## Known limitations
The ice does not change the mesh (Makkonen's wire turns and its ice stays round; a fixed
cylinder's ice grows into the flow and changes it: grow it in steps, see the advisor's
`bp.film.ice_thickness`). No collection-efficiency solver: the droplets are Lagrangian
particles. Droplets do not freeze in flight.

## How to run
`cargo xtask validate film-icing-cylinder` (quick tier, a second), or
`cargo test -p fluidcraft-fv --test film_icing steady_icing_in_a_cold_channel`.

## Sources (clean-room)
Makkonen (1984), ISO 12494:2017 as above; Messinger (1953), Myers (2001) for the model
([docs/models/film-icing.md](../../docs/models/film-icing.md)). No code of other CFD or icing
programs was used.
