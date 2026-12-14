# Heating and evaporation of a single water droplet: d² law and wet-bulb temperature (`droplet-evaporation-single`)

## Purpose
Evaporating sprays (cooling towers, spray drying, humidifiers, fuel sprays) are only as good
as the heating and evaporation of each droplet. This case checks the droplet model of the
particle solver on a single droplet, where the answers are known: the d² law of a droplet
evaporating in hot dry air, and the wet-bulb temperature a droplet settles at in humid air.

**Status: not-validated** (the quick run passes). The measured series of Ranz and Marshall
(1952) for droplets in a gas stream are still to be digitised.

## Reference
* d² law (exact for the model): a droplet at rest in a gas, once at its equilibrium
  temperature, evaporates with d² falling linearly in time at K = 8 ρ_g D ln(1 + B_M)/ρ_l,
  B_M = (Y_s − Y_∞)/(1 − Y_s) the Spalding mass transfer number (Spalding 1953; Kuo 2005,
  Ch. 6). At rest the Abramzon–Sirignano film corrections vanish (Sh* = Sh₀ = 2), so the
  model's slope must equal K.
* Wet-bulb temperature (psychrometric): air at 20 °C and 50 % relative humidity at sea-level
  pressure has a wet-bulb temperature of 13.7 °C (Stull 2011, Eq. 1, accurate to about
  ±0.3 °C against psychrometric tables). A droplet whose heat and mass transfer have a Lewis
  number of 1 settles at this temperature.
* Ranz, W.E. and Marshall, W.R. (1952). Evaporation from drops. Chemical Engineering Progress
  48(3), 141–146 and 48(4), 173–180: measured evaporation of suspended drops in an air stream,
  the source of the Nu and Sh correlations the model uses (to be digitised for a convective
  series).

## Set-up
No mesh: the droplet's equations are advanced directly (`fluidcraft_particles::droplet::Film`).
* d² law: a water droplet of 200 µm at 20 °C, at rest in dry air at 500 K and 1 atm (air:
  1.2 kg/m³, 1.8e-5 Pa s, 1007 J/(kg K), 0.0263 W/(m K)); warmed for 0.7 s, then d² measured
  over 0.2 s.
* Wet bulb: a water droplet of 50 µm at 20 °C, at rest in air at 20 °C and 50 % humidity, with
  the vapour diffusivity set so that the Lewis number is 1, advanced 0.5 s (its heating time
  is about 0.03 s).

In a full case the same model runs in every droplet of a spray: an injector with `liquid`
water, `evaporation` on in the particle model, the energy equation on for two-way heat
transfer and a passive scalar for the vapour.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick | slope of d² against the d² law | within 1 % | K = 8 ρ_g D ln(1 + B_M)/ρ_l (exact) |
| quick | equilibrium droplet temperature, 20 °C / 50 % air | within 0.5 °C of 13.7 °C | 13.7 °C (Stull 2011) |
| convective series | Nu, Sh against Re | not run | to be digitised |

## Tolerances
d² law 1 %: the model's exact answer up to the sub-stepping of the droplet temperature. Wet
bulb 0.5 °C: Stull's formula is accurate to about 0.3 °C, and the model uses constant air
properties.

## Known limitations
One temperature per droplet (infinite liquid conductivity); constant gas properties; the
vapour's specific heat is taken as the gas's; no condensation below the dew point; the gas
density does not change with the vapour.

## How to run
Quick run: `cargo xtask validate droplet-evaporation-single`, or
`cargo test -p fluidcraft-particles --test spray a_water_droplet -- --nocapture`. Under a second.

## Sources (clean-room)
* Abramzon, B. and Sirignano, W.A. (1989). Droplet vaporization model for spray combustion
  calculations. International Journal of Heat and Mass Transfer 32(9), 1605–1618.
* Ranz, W.E. and Marshall, W.R. (1952), above.
* Spalding, D.B. (1953). The combustion of liquid fuels. Fourth Symposium (International) on
  Combustion, 847–864.
* Kuo, K.K. (2005). Principles of Combustion, 2nd ed. Wiley, Chapter 6.
* Wagner, W. and Pruss, A. (1993). International equations for the saturation properties of
  ordinary water substance. Journal of Physical and Chemical Reference Data 22(3), 783–787.
* Stull, R. (2011). Wet-bulb temperature from relative humidity and air temperature. Journal of
  Applied Meteorology and Climatology 50(11), 2267–2269.
