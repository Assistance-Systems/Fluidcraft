# Turbulent pipe flow of heated water: the friction correction for variable viscosity (`turbulent-pipe-heated-viscosity-correction`)

**Status: not validated.** The case has no reference value: the formulas it is to be compared with could not be confirmed from an open source (searched 2026-12-17: an open collection of heat-transfer correlations, citing Incropera et al. 7th ed., gives Sieder and Tate's Nu = 0.027 Re^0.8 Pr^(1/3) (mu/mu_w)^0.14 for Re of 10 000 and more, and Petukhov's smooth-tube friction factor f = (0.790 ln Re - 1.64)^-2, but no friction correction for variable viscosity; the (7 - mu_b/mu_w)/6 below is the form recalled from Petukhov 1970 and is not confirmed). The pipe below is not built. The quick run, a plane channel of heated water, passes (re-run 2026-12-17): the wall shear stress over density is 2.236e-3 m2/s2 heated against 2.979e-3 isothermal (ratio 0.751), and 2.367e-3 (ratio 0.794) when the turbulence model is given the reference viscosity, so the per-cell viscosity lowers the friction of the heated liquid further, as it should; the cell viscosity runs from 7.9e-7 to 1.0e-6 m2/s and the wall faces reach 3.5e-7 m2/s. For orientation only: the recalled correction gives 0.70 at the inlet viscosity ratio of 2.8 and 0.80 at a ratio of 2.2, and the run's ratio of 0.751 lies between; the run is a developing channel flow, not a developed pipe, so this is a plausibility check and not a comparison with a reference value.

## Purpose
Checks that the turbulence models see the viscosity the fluid has at each cell's temperature
and at the wall: the wall friction of a liquid heated at the wall, against the published
property-ratio corrections. Model page: docs/models/turbulence-local-viscosity.md.

## Reference
* E. N. Sieder, G. E. Tate, "Heat transfer and pressure drop of liquids in tubes", Industrial &
  Engineering Chemistry 28(12), 1429-1435, 1936, doi:10.1021/ie50324a027.
* B. S. Petukhov, "Heat transfer and friction in turbulent pipe flow with variable physical
  properties", Advances in Heat Transfer 6, 503-564, 1970, doi:10.1016/S0065-2717(08)70153-9.

## What to compare
The ratio f/f_iso of the friction factor of the heated pipe to that of the isothermal pipe at the
same Reynolds number, against the viscosity ratio mu_b/mu_w. Petukhov's correction for the
heating of liquids is f/f_iso = (7 - mu_b/mu_w)/6 (its range of validity is to be
checked against the source); the exponent form (mu_w/mu_b)^m of the Sieder-Tate type is
the other published correction. Check the formula, the range and the exponents against the
paper (or Kakac, Shah & Aung, Handbook of Single-Phase Convective Heat Transfer, 1987, ch. 4)
before entering numbers in reference.csv.

## Set-up
A smooth pipe (or plane channel) of water at Re 2e4 to 1e5, inlet at 20 C and walls at 40, 60
and 80 C (mu_b/mu_w from 1.4 to 2.5), long enough for the temperature profile to develop; SST
with the all-y+ or the low-y+ wall treatment; the friction factor from the wall shear stress
averaged over the developed part; the isothermal run at the bulk temperature. The viscosity
follows the IAPWS law (material.laws.viscosity = reference water).

## Reference data
reference.csv holds no values yet: the correction is to be read from the sources above, with
its stated range and scatter, before the case can be called anything but not-validated.
