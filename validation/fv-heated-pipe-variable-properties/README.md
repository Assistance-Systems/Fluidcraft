# Laminar heated flow with a temperature-dependent viscosity (Sieder & Tate 1936) (`fv-heated-pipe-variable-properties`)

**Status: not validated.** The pipe of the reference is not set up and its correlation values are not worked out, so there is no number to compare with: the Sieder-Tate form for turbulent flow (Nu = 0.027 Re^0.8 Pr^(1/3) (mu/mu_w)^0.14 for Re of 10 000 and more) was confirmed on 2026-12-17 against an open collection of heat-transfer correlations that cites Incropera et al., 7th ed.; the laminar form and the property-ratio friction exponent below are still to be read from the sources. The quick run, a plane channel, passes (re-run 2026-12-17): water heated by its walls has a wall friction below the friction at its bulk viscosity, air has more.

## Purpose
Heating a liquid lowers its viscosity by the wall: the velocity profile fills out, the wall
friction falls below the friction at the bulk viscosity and the heat transfer rises. Cooling it
does the opposite; a gas does the opposite of a liquid. The pressure-based solver takes the
material's laws of the temperature in every cell (`Material.laws`,
docs/models/material-properties.md). This case checks the friction and the heat transfer of
heated water in a pipe with its viscosity's law against the correlations with the
property-ratio correction.

## Reference
Sieder, E. N. & Tate, G. E. (1936), Heat transfer and pressure drop of liquids in tubes,
*Ind. Eng. Chem.* 28(12), 1429–1435: for laminar flow in a tube at constant wall temperature,
Nu_D = 1.86 (Re_D Pr D/L)^{1/3} (μ_b/μ_w)^{0.14}, properties at the mean bulk temperature except
μ_w at the wall's. The friction of heated liquids follows the property-ratio method,
f/f_cp = (μ_w/μ_b)^m (Kays, Crawford & Weigand 2005, *Convective Heat and Mass Transfer*, 4th
ed., temperature-dependent fluid properties). Both are correlations of measurements,
evaluated at the run's own conditions: reference.csv
has no rows until the case's set-up (diameter, length, flow rate, temperatures) is fixed and
the correlation values for it are worked out.

## Set-up
To be fixed: water entering a straight pipe (D about 10 mm, L/D about 100) at 20 °C with a
wall at 80 °C, laminar (Re_D about 500), the viscosity, conductivity and density by water's
reference correlations (IAPWS 2008 and 2011, Kell 1975), a mesh family of 10, 20 and 40 cells
across the radius. Compare the mean Nusselt number and the friction factor with and without
the laws.

## Results
None yet (status not-validated). The quick run is the solver test
`heating_lowers_a_liquids_wall_friction_and_raises_a_gases` (fv/tests/properties.rs): in a
laminar 2-D channel, water heated by walls at 80 °C has a wall friction below the friction at
its bulk viscosity, within 0.1 of (μ_w/μ_b)^0.58; air heated by its walls has more.

## Tolerances
None yet: the test asserts itself.

## Known limitations
* The quick run is a plane channel, not a pipe: the trend, not the Sieder–Tate numbers.
* The turbulence models take the reference temperature's laminar viscosity in their own
  equations, so a turbulent version of this case would test only the momentum's and the wall's
  μ(T).

## How to run
`cargo xtask validate fv-heated-pipe-variable-properties` (quick tier), or
`cargo test --release -p fluidcraft-fv --test properties heating_lowers`. About ten
seconds after the build.

## Sources (clean-room)
Sieder & Tate (1936); Kays, Crawford & Weigand (2005); Petukhov (1970), Heat transfer and
friction in turbulent pipe flow with variable physical properties, *Adv. Heat Transfer* 6,
503–564; IAPWS R12-08 (2008) and R15-11 (2011); Kell (1975).
