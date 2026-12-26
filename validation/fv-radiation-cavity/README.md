# Natural convection with surface radiation in an air-filled square cavity (`fv-radiation-cavity`)

## Purpose
Radiation coupled to the energy equation and the flow: in a differentially heated cavity filled
with air, the walls exchange heat by radiation as much as the air carries it by natural
convection, and the insulated top and bottom walls warm and cool until their conduction to the
air balances their net radiation. This is the everyday case of radiation in buildings,
electronics and ovens: a transparent gas with walls of moderate emissivity.

## Reference
Wang, H., Xin, S. & Le Quéré, P. (2006), *Étude numérique du couplage de la convection naturelle
avec le rayonnement de surfaces en cavité carrée remplie d'air* (Numerical study of natural
convection-surface radiation coupling in air-filled square cavities), Comptes Rendus Mécanique
334, 48–57, doi:10.1016/j.crme.2005.10.011. Kind: accurate numerical solution (spectral
methods, Boussinesq). reference.csv holds the hot wall's mean Nusselt numbers of Table 1
(convective, radiative and total) for Ra = 10⁴, 10⁵, 10⁶ and ε = 0, 0.2, 0.8, as published.

## Set-up
The benchmark:
* 2D square cavity of side H (0.021, 0.045 and 0.097 m for Ra = 10⁴, 10⁵, 10⁶), air with the
  Boussinesq approximation, Pr = 0.71, λ = 0.025 W/(m·K), transparent to radiation.
* Left wall at T₀ + ΔT/2, right wall at T₀ − ΔT/2, T₀ = 293.5 K, ΔT = 10 K. Top and bottom
  insulated: conduction balances net radiation there (FluidCraft's adiabatic wall in a radiating
  physics does exactly this). All walls gray and diffuse, the same emissivity ε.
* Nusselt numbers on H, λ and ΔT; Nu_r = q_r H/(λ ΔT).
* In FluidCraft: laminar flow, heat with buoyancy, surface-to-surface radiation, the emissivity on
  every wall, steady. Meshes of 32 × 32, 64 × 64 and (at Ra = 10⁶) 96 × 96 cells, clustered towards
  the walls, where the cells are 0.45 to 0.47 times as wide as even ones. A run ends when the hot
  wall's heat changes by less than 10⁻⁵ of itself in 100 iterations.
* The tests are `air_between_radiating_walls_carries_the_heat_of_the_benchmark` and the same with
  `_on_finer_cells` in `fv/tests/radiation.rs`.

A second quick run (`the_hot_walls_heat_leaves_through_the_cold_wall`) is a smoke test of all three
radiation models with a still gas, without gravity: a 0.1 m cavity on 12 × 12 cells, hot wall 600 K,
cold wall 300 K, insulated walls of emissivity 0.6, with P-1 (κ = 5 1/m), S4 (κ = 2 1/m) and
surface-to-surface.

## Results
The hot wall's mean Nusselt numbers, by the air, by radiation and in all, and how far each lies
from the benchmark's (26 December 2026, 64-bit numbers on the processor):

| Ra | ε | Cells | Convective | Radiative | Total |
|---|---|---|---|---|---|
| 10⁴ | 0 | 32 × 32 | 2.248 | | 2.248 (+0.07 %) |
| | | 64 × 64 | 2.246 | | 2.246 (−0.02 %) |
| | 0.2 | 32 × 32 | 2.261 (+0.05 %) | 0.506 (−0.13 %) | 2.768 (+0.02 %) |
| | | 64 × 64 | 2.260 (0.00 %) | 0.506 (−0.13 %) | 2.766 (−0.03 %) |
| | 0.8 | 32 × 32 | 2.249 (0.00 %) | 2.400 (−0.05 %) | 4.649 (−0.03 %) |
| | | 64 × 64 | 2.249 (+0.02 %) | 2.399 (−0.07 %) | 4.649 (−0.03 %) |
| 10⁵ | 0 | 32 × 32 | 4.544 | | 4.544 (+0.08 %) |
| | | 64 × 64 | 4.527 | | 4.527 (−0.28 %) |
| | 0.2 | 32 × 32 | 4.403 (+0.20 %) | 1.090 (−0.04 %) | 5.493 (+0.16 %) |
| | | 64 × 64 | 4.390 (−0.08 %) | 1.089 (−0.06 %) | 5.480 (−0.08 %) |
| | 0.8 | 32 × 32 | 4.191 (+0.05 %) | 5.195 (−0.03 %) | 9.386 (+0.01 %) |
| | | 64 × 64 | 4.186 (−0.07 %) | 5.193 (−0.06 %) | 9.379 (−0.07 %) |
| 10⁶ | 0 | 32 × 32 | 8.990 | | 8.990 (+1.56 %) |
| | | 64 × 64 | 8.863 | | 8.863 (+0.13 %) |
| | | 96 × 96 | 8.842 | | 8.842 (−0.11 %) |
| | 0.2 | 32 × 32 | 8.440 (+0.70 %) | 2.355 (−0.01 %) | 10.794 (+0.54 %) |
| | | 64 × 64 | 8.366 (−0.18 %) | 2.354 (−0.02 %) | 10.721 (−0.14 %) |
| | | 96 × 96 | 8.350 (−0.37 %) | 2.354 (−0.03 %) | 10.704 (−0.30 %) |
| | 0.8 | 32 × 32 | 7.880 (+0.83 %) | 11.263 (−0.02 %) | 19.143 (+0.33 %) |
| | | 64 × 64 | 7.826 (+0.14 %) | 11.260 (−0.04 %) | 19.086 (+0.03 %) |
| | | 96 × 96 | 7.815 (+0.01 %) | 11.259 (−0.05 %) | 19.075 (−0.03 %) |

From 64 × 64 cells on, all 21 numbers of the table are met within 0.4 %. At an emissivity of 0.8 the
walls radiate more heat than the air carries, and at Ra = 10⁶ the air itself carries a tenth less than
without radiation (7.82 for 8.85): the insulated top radiates its heat away and cools the air under it,
and the bottom, warmed by the other walls, warms the air over it. The case shows that FluidCraft gets
this coupling right, not only the sum. The benchmark's own numbers without radiation lie a little above
the solution of de Vahl Davis (1983) that [`fv-heated-cavity`](../fv-heated-cavity/README.md) uses, 4.540
against 4.519 at Ra = 10⁵ and 8.852 against 8.800 at 10⁶; FluidCraft's finest meshes lie between the two.

Smoke test of the three models (heat through the 0.01 m deep slice, after 400 steady iterations):

| Model | Hot wall | of which radiated | Cold wall | Insulated walls |
|---|---|---|---|---|
| P-1, κ = 5 1/m | 5.4841 W | 5.1021 W | −5.4841 W | 0 |
| S4, κ = 2 1/m | 4.6400 W | 4.4098 W | −4.6400 W | 0 |
| Surface-to-surface | 4.9335 W | 4.7696 W | −4.9335 W | 0 |

Conduction alone gives 0.15 W. For black hot and cold walls with re-radiating side walls the
textbook exchange through a clear gas is σ(T₁⁴ − T₂⁴) A (F₁₂ + F₁R F₂R/(F₁R + F₂R)) = 4.87 W
(F₁₂ = √2 − 1); surface-to-surface radiates 4.77 W, a little less because the side walls also
pass heat to the gas.

## Tolerances
See tolerances.toml. Every number of the table within 0.5 %, but for the coarsest mesh at Ra = 10⁶
(2 %); the cold wall takes the hot wall's heat within 0.1 %. In the smoke test: heat balance to 1 %,
insulated walls tight, temperatures in range.

## Known limitations
* The benchmark is run with surface-to-surface radiation only. Discrete ordinates in a clear gas
  (κ = 0) should give the same but are not run here.
* The flow is laminar and steady at these Rayleigh numbers; the turbulent cavity is not part of the
  case.
* Surface-to-surface view factors come from ray casting; on a 2D mesh the walls are segments.

## How to run
`cargo xtask validate fv-radiation-cavity` (quick tier, about 15 s); `--tier standard` adds the finer
meshes (5 to 17 minutes on two threads). Directly:
`cargo test --release -p fluidcraft-fv --test radiation air_between -- --nocapture`, with
`--include-ignored` for the finer meshes. Each prints its Nusselt numbers.

## Sources (clean-room)
Wang, Xin & Le Quéré (2006), above; Modest (2013), *Radiative Heat Transfer*, 3rd ed. (view
factors, radiosity, the discrete ordinates method, the P_N approximation); Incropera & DeWitt,
*Fundamentals of Heat and Mass Transfer* (re-radiating surfaces in an enclosure).
