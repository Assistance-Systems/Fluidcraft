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
* In FluidCraft: heat with buoyancy, radiation surface-to-surface (or discrete ordinates with
  κ = 0), the wall emissivity on every wall boundary.

The quick run (`the_hot_walls_heat_leaves_through_the_cold_wall` in `fv/tests/radiation.rs`) is
a smoke test of the same coupling without gravity: a 0.1 m cavity of still gas on 12 × 12 cells,
hot wall 600 K, cold wall 300 K, insulated walls of emissivity 0.6, with P-1 (κ = 5 1/m), S4
(κ = 2 1/m) and surface-to-surface.

## Results
Quick run (heat through the 0.01 m deep slice, after 400 steady iterations):

| Model | Hot wall | of which radiated | Cold wall | Insulated walls |
|---|---|---|---|---|
| P-1, κ = 5 1/m | 5.4841 W | 5.1021 W | −5.4841 W | 0 |
| S4, κ = 2 1/m | 4.6400 W | 4.4098 W | −4.6400 W | 0 |
| Surface-to-surface | 4.9335 W | 4.7696 W | −4.9335 W | 0 |

Conduction alone gives 0.15 W. For black hot and cold walls with re-radiating side walls the
textbook exchange through a clear gas is σ(T₁⁴ − T₂⁴) A (F₁₂ + F₁R F₂R/(F₁R + F₂R)) = 4.87 W
(F₁₂ = √2 − 1); surface-to-surface radiates 4.77 W, a little less because the side walls also
pass heat to the gas.

The benchmark's Nusselt numbers are not computed yet.

## Tolerances
See tolerances.toml: heat balance to 1 %, insulated walls tight, temperatures in range.

## Known limitations
* The benchmark run itself (natural convection at Ra = 10⁶, ε = 0.2 and 0.8, a grid family) is
  still to be added as a standard-tier run.
* Surface-to-surface view factors come from ray casting; on a 2D mesh the walls are segments.

## How to run
`cargo xtask validate fv-radiation-cavity` (quick tier, about a second).

## Sources (clean-room)
Wang, Xin & Le Quéré (2006), above; Modest (2013), *Radiative Heat Transfer*, 3rd ed. (view
factors, radiosity, the discrete ordinates method, the P_N approximation); Incropera & DeWitt,
*Fundamentals of Heat and Mass Transfer* (re-radiating surfaces in an enclosure).
