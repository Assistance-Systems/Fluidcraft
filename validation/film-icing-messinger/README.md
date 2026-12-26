# Freezing fraction and surface temperature of an icing surface: Messinger (1953) and Myers (2001) (`film-icing-messinger`)

## Purpose
Film icing: water that lands on a cold wall freezes in the share Messinger's heat balance gives,
the rest running on as film (glaze), or all of it where it lands with the surface below freezing
(rime); the ice conducts heat into the wall (Myers 2001), which turns rime into glaze once the
ice is thick. The case checks the freezing fraction, the water's and the rime's temperatures and
the budgets, then the change from rime to glaze in time against Myers's worked example.

## Reference
* Messinger, B.L. (1953). Equilibrium temperature of an unheated icing surface as a function of
  air speed. J. Aeronaut. Sci. 20(1), 29–42 (the balance; exact for the model).
* Myers, T.G. (2001). Extension to the Messinger model for aircraft icing. AIAA Journal 39(2),
  211–218 (the ice's conduction; the worked example with its glaze onset times and thicknesses,
  quoted in reference.csv).

    n ṁ L_f + ṁ V²/2 + h T_r = h (T_m − T_a) + L ṁ_e + ṁ c_w (T_m − T_d) + k_i (T_m − T_w)/B

## Set-up
Quick run: water 0.01 kg/(m² s) at −10 °C landing head on at 15 m/s on a plate of 3 faces tilted
0.3 rad, air at −10 °C with h = 50 W/(m² K) given, adiabatic wall, no evaporation: n =
920.675/3344 = 0.2753 on the first face (glaze); then 0.002 kg/(m² s) at −40 °C on a plate of 2
faces: rime.

Myers's example: airspeed 90 m/s, liquid water content 1 g/m³, collection efficiency 0.55, h =
500 W/(m² K), 6.3·10⁴ Pa, on a wall at the air's temperature. The water lands at the rate β LWC V
= 0.0495 kg/(m² s) on every face, and the film runs in time in steps of 0.1 s (263.15 K) and
0.02 s (270 K) until water first stays on the ice. Two things of his are set by hand:
* He gives no recovery factor for the air's own heating. The run takes a turbulent boundary
  layer's, Pr^(1/3) = 0.89.
* His evaporation takes heat, 11 m/s · 27.03 Pa/K · (T − T_a), but no water. The run gives the
  air that heat to take. A second run has the program's own evaporation, which takes the water
  as well, with the transfer coefficient that takes the same heat at the freezing point.

Still planned: the same example with its droplets from an injector and the gas's flow solved.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick | freezing fraction, first face | 0.27532 within 10⁻⁹ | 920.675/3344 (Messinger, by hand) |
| quick | rime: ice = water landed, surface temperature | to 10⁻¹², within 10⁻⁶ K | Messinger's rime balance |
| Myers's example | glaze onset at 263.15 K | 45.80 s, 2.576 mm | 45.86 s, 2.58 mm (Myers 2001) |
| Myers's example | glaze onset at 270 K | 7.96 s, 0.448 mm | 7.95 s, 0.45 mm (Myers 2001) |
| Myers's example | no glaze below | between 254.5 K (none in two hours) and 255 K (after 43 minutes, on 145 mm of ice) | 254.76 K (Myers 2001) |
| the evaporated water gone too | glaze onset at 263.15 K / 270 K | 48.70 s, 2.703 mm / 8.06 s, 0.452 mm | – |

The last row is what the program itself gives a user: water that evaporates cannot freeze, so
the ice grows a little slower and can be a little thicker before water stays on it. Myers leaves
that mass out as small.

## Tolerances
See tolerances.toml.

## Known limitations
The ice holds no heat (Myers's quasi-steady ice) and does not change the mesh; water arriving
comes from droplets and feeds (no collection-efficiency solver). The two references are models,
not measurements: the case shows that the balance is solved right, not that it is right for a
wing in a cloud.

## How to run
`cargo xtask validate film-icing-messinger` (quick tier, a few seconds), or
`cargo test -p fluidcraft-fv --test film_heat messinger_freezing_fraction_and_rime_surface_temperature`
and `cargo test -p fluidcraft-fv --test film_heat rime_turns_to_glaze_when_myers_says -- --nocapture`.

## Sources (clean-room)
Messinger (1953), Myers (2001) as above; the model in
[docs/models/film-icing.md](../../docs/models/film-icing.md). No code of other CFD or icing
programs was used.
