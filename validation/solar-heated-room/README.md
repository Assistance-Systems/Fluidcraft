# Solar loads: a room heated by the sun through a window (`solar-heated-room`)

**Status: not validated** (skeleton: the quick runs check the sunlit patch and the energy
balance; the measured room is still to be chosen and its data digitised).

## Purpose

The use a solar load is mostly for: the sun through glazing heats a room — a patch of floor in
the direct sun, the walls and the glazing by the sky's light — and the air above them rises and
mixes. It checks the tracing through glazing (transmissivity, absorptivity on both sides), the
shadow of the wall below the window, and that the heat the walls absorb reaches the air.

## Reference

Planned: a measured full-scale test room with a south window under the real sun, whose hourly
direct normal and diffuse horizontal irradiance, outdoor temperature, glazing and wall
properties and indoor air and surface temperatures were measured. The candidate is one of the
IEA EBC Annex 58 twin-house experiments (Fraunhofer IBP, Holzkirchen), whose data were released
for model validation: Strachan, P., Svehla, K., Heusler, I. & Kersken, M. (2016). Whole model
empirical validation on a full-scale building. *Journal of Building Performance Simulation*
9(4), 331–350. Its licence, the instruments' uncertainty and the period to run (a few sunny
days, after a free-floating period) are to be checked before any value enters
`reference.csv`.

A code-to-code alternative without measurements is the ANSI/ASHRAE Standard 140 (BESTEST)
building with south windows (the Case 600 family), whose published ranges are hourly and
annual loads of building energy programs.

Exact relations the quick runs check (no table needed):

* the sun 30° up in the east through a window from 1 m above the floor of a 3 m wide room lights
  the floor from the west wall to 3 − 1/tan 30° = 1.27 m;
* the light through glazing of transmissivity 0.8 on that patch is at least
  0.8 · 800 · sin 30° = 320 W/m²; the glazing absorbs 0.1 of the sunshine on its outer side,
  E_bn cos 30° + E_dh/2 + ρ_g (E_bn sin 30° + E_dh)/2 with ρ_g = 0.2;
* in a closed room with adiabatic walls the air gains, per second, the power the walls absorb.

## Set-up

Quick runs (`fv/tests/solar.rs`): a 2D room 3 m wide and 2.5 m high (12 × 10 cells, one cell
thick), x east and y up (gravity −y), north −z; adiabatic walls; a window in the east wall from
1 m up to the ceiling (transmissivity 0.8, absorptivity 0.1); the other walls black (α = 1);
the sun given as a direction 30° up in the east, E_bn = 800 W/m², E_dh = 100 W/m²; air at
293.15 K, laminar, buoyancy on; a steady set-up for the patch, three 1 s steps of a transient
run for the warming.

Planned: the test room's geometry and glazing in 3D, its measured irradiance hour by hour as the
solar load's values given (or its place and clock with the sunshine factor fitted to the
measured global irradiance), the measured outdoor and adjacent-room temperatures as the walls'
conditions (or conjugate walls), a transient run over the sunny days.

## Results

Quick runs: the five floor faces west of 1.2 m are sunlit, each within the test's bounds of 320
to 420 W/m² (the glazing's direct sun plus part of the sky's light), and those east of 1.3 m in
shade; the window's outer side takes exactly 0.1 of its sunshine; the air's heat gain
over 3 s is within 5 % of 3 s of the absorbed power. No measured comparison yet.

## Tolerances

None yet for the measured comparison. Planned: the air temperature within 1 K and the floor's
surface temperature within 2 K of the measured ones, reported only until the run is done (the
measurements' own uncertainty and the walls' storage set what can be expected).

## Known limitations

* Light reflected between the walls is left out: a light floor sends part of the sun back to the
  walls and ceiling and out of the window. For a room whose floor absorbs most of the sun the
  error is the floor's reflectance times what it takes.
* Glazing's transmissivity does not change with the angle of incidence, and the share it absorbs
  all warms the room's air.
* The heat of an opaque wall's outer side (the façade in the sun) is not counted: give the wall
  a heat flux or a conjugate model for it.

## How to run

`cargo xtask validate solar-heated-room` (quick tier, a few seconds once built).

## Sources (clean-room)

* ANSYS, Inc. (2009). *ANSYS FLUENT 12.0 User's Guide*, §13.3.9 Using the Solar Load Model.
* Duffie, J. A. & Beckman, W. A. (2013). *Solar Engineering of Thermal Processes*, 4th ed.,
  Wiley (§2.15–2.16, §5 on glazing).
* Strachan, P., Svehla, K., Heusler, I. & Kersken, M. (2016). Whole model empirical validation
  on a full-scale building. *Journal of Building Performance Simulation* 9(4), 331–350.
* ANSI/ASHRAE Standard 140, *Standard Method of Test for the Evaluation of Building Energy
  Analysis Computer Programs* (BESTEST).
