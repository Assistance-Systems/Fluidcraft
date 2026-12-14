# Water film evaporating from a plate into dry air: the Chilton-Colburn rate (`film-evaporation-plate`)

## Purpose
Film evaporation: a water film gives off vapour into the gas at the rate the analogy of heat and
mass transfer gives from the gas's heat transfer coefficient, takes the latent heat from
itself, and stops when it has dried. The case checks the rate, the cooling it brings, and the
film's mass and heat budgets; through the case contract, that the vapour reaches the gas.

## Reference
* Chilton, T.H. & Colburn, A.P. (1934). Mass transfer (absorption) coefficients: prediction
  from data on heat transfer and fluid friction. Ind. Eng. Chem. 26, 1183–1187.
* Incropera, F.P., DeWitt, D.P., Bergman, T.L. & Lavine, A.S. (2007). Fundamentals of Heat and
  Mass Transfer, 6th ed., §6.7 (eq. 6.92, the heat and mass transfer analogy) and ch. 7 (the
  flat plate in parallel flow).

    ṁ″ = h_m (ρ_v,s(T_s) − ρ_v,∞),   h_m = h_g / (ρ c_p Le^(2/3))

Kind of reference: the analogy (exact for the model); the full case adds the laminar flat-plate
correlation and, when digitised, measured rates.

## Set-up
Quick run: a plate of 2 faces (0.2 m × 0.1 m), 1 mm of water on a wall held at 300 K, dry air at
300 K over it with h_g = 20 W/(m² K) given, ρ c_p = 1.2 × 1005 J/(m³ K), Le = 0.87; 40 steps of
5 s.

Planned full case: a 2D channel of dry air over a plate wetted by a water film, air with water
vapour (H2O) in a gas mixture so the vapour goes into the gas, energy and *Film evaporation*
on, laminar flow.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (2 faces) | evaporation rate | h_m ρ_v,s(T_s) within 10⁻⁷ | the analogy |
| quick (2 faces) | mass and heat budgets | close to 10⁻¹² and 10⁻¹¹ | – |
| full | local rate along the plate | not run | laminar flat plate (Incropera et al. 2007, ch. 7) |

Through the case contract, `evaporating_film_feeds_the_gas_vapour` (fv/tests/film_icing.rs)
runs a film in a room of air with water vapour in its gas mixture: the vapour the gas gains is
what the film lost, within 2 % after four time steps (the vapour goes in one step late).

## Tolerances
See tolerances.toml.

## Known limitations
Low mass-transfer rates: the analogy without the blowing of the vapour itself, good well below
the boiling point and increasingly off towards it. The heat transfer coefficient is the wall
treatment's; without a gas mixture carrying water vapour the air over the film has a fixed
humidity.

## How to run
`cargo xtask validate film-evaporation-plate` (quick tier, under a second), or
`cargo test -p fluidcraft-fv --test film_heat film_evaporates_at_the_chilton_colburn_rate`.

## Sources (clean-room)
As above; vapour pressure of water: Wagner & Pruss (1993), J. Phys. Chem. Ref. Data 22,
783–787. No code of other CFD programs was used.
