# Solar loads: a flat roof open to the sky takes the direct sun and the sky's light (exact) (`solar-flat-roof-flux`)

**Status: verified.** The flux is the exact one to round-off, and within the rounding of the ASHRAE
table. The planned comparison with measured sunshine is not done yet.

## Purpose

The simplest surface a solar load heats: a horizontal roof that nothing shades and that sees the
whole sky. Its absorbed flux has a closed form, so it checks the whole chain — the sun's
elevation, the clear-sky irradiance, the ray tracing (which must find nothing in the way and the
whole sky open), the absorptivity — to round-off, and that what the roof absorbs goes into the
air next to it.

## Reference

Exact: a horizontal surface open to the whole sky takes the direct sun E_bn sin β and the
isotropic sky's diffuse light E_dh, and absorbs the share α of them,

    q = α (E_bn sin β + E_dh)

(Duffie & Beckman 2013, §1.6 and §2.15–2.16; the isotropic sky of Liu & Jordan 1963).

Published table: the ASHRAE Handbook—Fundamentals (2021), ch. 14, gives for Atlanta
Hartsfield-Jackson (WMO 722190, 33.630° N, 84.442° W, UTC−5) in July the clear-sky optical depths
τ_b = 0.515 and τ_d = 2.065 and, at solar noon on the 21st, E_bn = 248 Btu/(h·ft²) (782 W/m²)
and E_dh = 53 Btu/(h·ft²) (167 W/m²), printed to the unit.

## Set-up

A 4 m × 4 m horizontal no-slip wall (4 × 4 faces) under a 2 m high box of air whose other five
sides are open (pressure outlets); gravity −Z, so up is +Z; north +Y.

1. *Irradiance given*: the sun 30° up in the south (direction [0, −√3, 1]), E_bn = 800 W/m²,
   E_dh = 100 W/m², absorptivity 0.6: q = 0.6 (800 · 0.5 + 100) = 300 W/m².
2. *ASHRAE clear sky*: Atlanta, 21 July 2021 at solar noon (the clock time `sun_times` gives
   for the day and place), ASHRAE 2013 model with July's τ_b and τ_d, black roof:
   q = E_bn sin β + E_dh against 3.154591 (248 sin β + 53) W/m².
3. *Oslo, moving sun*: 59.913° N, 10.739° E, 21 June 2026 at 13:30 (UTC+2), the default clear
   sky, absorptivity 0.6, a transient run of two 60 s steps whose sun follows the run's time.

## Results

Quick runs (`fv/tests/solar.rs`):

| Run | Metric | FluidCraft | Reference | Error |
|---|---|---|---|---|
| irradiance given | roof flux | 300.000000000 W/m² | 300 W/m² (exact) | < 1e-9 W/m² |
| Atlanta, July, noon (β = 76.69°) | roof flux | 927.6 W/m² | 928.5 ± 3.1 W/m² (table) | −0.9 W/m² |
| Oslo, 13:30 and 13:32 | roof flux | α (E_bn sin β + E_dh) at each moment | exact | < 1e-9 (relative) |

Every face of the roof has the same flux and is sunlit; the reports of the roof's mean flux and
heat flow agree with them, and the air next to the roof gains what the roof absorbs (within 5 %,
the solver's ρ c_p).

## Tolerances

* Irradiance given and Oslo: round-off (1e-9), as the closed form is exact for a surface with
  nothing in its way: the ray tracing must find the whole sky open and no shadow.
* Atlanta: the table's rounding, 0.5 Btu/(h·ft²) on each of E_bn and E_dh, so
  3.154591 · 0.5 (sin β + 1) W/m² = 3.1 W/m² on the roof. The case's own check of the clear sky
  (`case/src/solar.rs`, `clear_sky_matches_the_ashrae_table_for_atlanta_in_july`) holds E_bn
  and E_dh within 1 Btu/(h·ft²) each.

## Known limitations

* The table check uses FluidCraft's own sun elevation at solar noon (76.69°); the Handbook's
  table does not print it.
* Planned: a measured comparison — global horizontal irradiance on clear days from a radiometric
  station (for instance NREL's Solar Radiation Research Laboratory in Golden, Colorado) against
  the clear-sky model with that site's ASHRAE optical depths, reported only, as real skies are
  seldom the model's.
* A roof that is not open to the whole sky (a parapet, a neighbour) is the shading cases'
  business (`fv/tests/solar.rs`, `a_box_shades_the_ground_behind_it`).

## How to run

`cargo xtask validate solar-flat-roof-flux` (quick tier, a few seconds once built).

## Sources (clean-room)

* ASHRAE (2021). *ASHRAE Handbook—Fundamentals*, ch. 14, Climatic Design Information (the
  clear-sky model and the station tables).
* Gueymard, C. A. & Thevenard, D. (2009). Monthly average clear-sky broadband irradiance
  database for worldwide solar heat gain and building cooling load calculations. *Solar Energy*
  83(11), 1998–2018.
* Kasten, F. & Young, A. T. (1989). Revised optical air mass tables and approximation formula.
  *Applied Optics* 28(22), 4735–4738.
* Liu, B. Y. H. & Jordan, R. C. (1963). The long-term average performance of flat-plate
  solar-energy collectors. *Solar Energy* 7(2), 53–74.
* Duffie, J. A. & Beckman, W. A. (2013). *Solar Engineering of Thermal Processes*, 4th ed.,
  Wiley.
* Michalsky, J. J. (1988). The Astronomical Almanac's algorithm for approximate solar position
  (1950–2050). *Solar Energy* 40(3), 227–235.
