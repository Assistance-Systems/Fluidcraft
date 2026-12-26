# Liquid film on a heated wall under a cool gas: steady conduction in series with the gas (`film-heated-wall`)

## Purpose
The film's heat: a liquid film on a heated wall passes the wall's heat by conduction through
itself and gives it to the gas over its surface. Steady, the two are in series, and the film's
temperature, its surface temperature and the heat flux follow exactly. The case checks the
film's energy balance on its surface mesh, its conduction to a wall held at a temperature, its
convection to the gas, and that its heat budget closes.

## Reference
Exact solution of the model (a plane layer with resistances in series: Incropera, DeWitt,
Bergman & Lavine 2007, Fundamentals of Heat and Mass Transfer, 6th ed., ch. 3):

    q = (T_w − T_g) / (h/k + 1/h_g),   T_film = T_w − q h/(2k),   T_s = T_g + q/h_g

with T_w the wall, T_g the gas, h the film's thickness, k the liquid's conductivity and h_g the
gas's heat transfer coefficient. The film is one temperature across its thickness with a linear
profile to its surface (its middle half a film from the wall). Kind of reference: exact.

## Set-up
Quick run: a plate of 2 faces (0.2 m × 0.1 m), 1 mm of still water (k = 0.6 W/(m K)) on a wall
held at 330 K, gas at 290 K over it with h_g = 25 W/(m² K) given (not solved): q = 960 W/m², the
film at 329.2 K, its surface at 328.4 K.

Planned full case: a heated plate in a 2D channel of air, the plate a film wall held at a
temperature, a water film fed at its leading edge, energy and *Film heat* on; the run's own h_g
from the wall treatment, cells refined to y+ ≈ 1.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (2 faces) | film / surface temperature | 329.2 / 328.4 K within 10⁻⁹ K | 329.2 / 328.4 K (exact) |
| quick (2 faces) | heat through the wall | 960 W/m² within 10⁻⁹ | 960 W/m² |
| quick (2 faces) | heat budget | closes to 10⁻¹² | – |
| full | surface temperature, wall heat flux | not run | series solution with the run's h_g |

Through the case contract, `heated_floor_film_warms_the_air` (fv/tests/film_icing.rs) runs a
heated floor's film under air in time with the gas coupled both ways (the film's surface
temperature is the gas's wall temperature) and checks its budget.

The status is verified on the quick run: the model's exact solution, met to round-off with the
gas's h_g given. The full run, which solves the gas as well, is still to do.

## Tolerances
See tolerances.toml: round-off for the exact solution of the model.

## Known limitations
One temperature across the film (a linear profile to its surface): a thick film whose
temperature profile is not linear, or that holds heat on time scales shorter than its
conduction time h²/α, is outside the model. The gas's h_g comes from the wall treatment.

## How to run
`cargo xtask validate film-heated-wall` (quick tier, under a second), or
`cargo test -p fluidcraft-fv --test film_heat heated_wall_film_conducts_in_series_with_the_gas`.

## Sources (clean-room)
Incropera et al. (2007) as above; the film model of [docs/models/film-icing.md](../../docs/models/film-icing.md).
No code of other CFD programs was used.
