# Solar loads: the sun's position against the published worked examples (exact) (`solar-position-noaa`)

**Status: verified** against two published worked examples, every angle within 0.006°. The planned
comparison over a year of hours is not done yet.

## Purpose

A solar load puts the sun where the date, the local clock time and the place say it is
(`solar.set`, and the calculator `solar.position`). Everything the solver does with the sun —
which walls it reaches, which are in shade, how strong the clear sky shines — follows from its
elevation and azimuth, so they are checked first, against values computed with high-precision
algorithms and printed with them.

## Reference

Exact (to the printed digits) worked examples:

* Reda, I. & Andreas, A. (2004). Solar position algorithm for solar radiation applications.
  *Solar Energy* 76(5), 577–589; NREL/TP-560-34302 (revised 2008). Worked example: Golden,
  Colorado (39.742476° N, 105.1786° W), 17 October 2003 at 12:30:30 local standard time
  (UTC−7): topocentric zenith angle 50.11162°, topocentric azimuth 194.34024° (eastward from
  north), geocentric declination −9.31434°. NREL's algorithm is accurate to ±0.0003°; its
  example uses refraction for 820 mbar and 11 °C at the site.
* Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed., Willmann-Bell, Example 25.a:
  1992 October 13.0 TD (JD 2448908.5), apparent right ascension 13h 13m 31.4s (198.38083°),
  apparent declination −7° 47′ 06″ (−7.78507°).

The case is named for NOAA's solar calculator, which its documentation says is based on
Meeus's equations; NOAA's published equations (Global Monitoring Laboratory, *General Solar
Position Calculations*, after Spencer 1971) document the same quantities. Only published
values are in `reference.csv`; no code of any solar calculator was used.

## Set-up

No mesh: the quick run calls the functions the solver and the commands use
(`fluidcraft_case::solar::sun_at`, `julian_day`, `solar_coordinates`) for the two examples. The
algorithm is the Astronomical Almanac's (Michalsky 1988) with Sæmundsson's refraction for
standard air (1010 mbar, 10 °C).

## Results

Quick run (`fv/tests/solar.rs`, `the_sun_stands_where_the_published_examples_put_it`):

| Example | Metric | FluidCraft | Reference | Error |
|---|---|---|---|---|
| NREL SPA | zenith angle | 50.10698° | 50.11162° | −0.0046° |
| NREL SPA | azimuth | 194.33697° | 194.34024° | −0.0033° |
| NREL SPA | declination | −9.31589° | −9.31434° | −0.0016° |
| Meeus 25.a | Julian day | 2448908.5 | 2448908.5 | 0 |
| Meeus 25.a | right ascension | 198.37526° | 198.38083° | −0.0056° |
| Meeus 25.a | declination | −7.78284° | −7.78507° | +0.0022° |

Part of the zenith difference is the refraction: NREL's example corrects for the site's lower
pressure (820 mbar), FluidCraft for standard air.

## Tolerances

0.01° on every angle: the stated accuracy of the Almanac's algorithm between 1950 and 2050
(Michalsky 1988). A sun 0.01° off moves a shadow's edge 0.2 mm per metre of the wall that casts
it. The Julian day is exact.

## Known limitations

* Two moments only. Planned: every hour of a year at a few latitudes (0°, 34° N, 60° N, 70° N,
  34° S) against values from NOAA's calculator or NREL's SPA read off their published outputs,
  with the elevation within 0.01° and the azimuth within 0.01°/cos(elevation).
* The algorithm is for 1950–2050; outside, its error grows (Michalsky 1988).
* The refraction is for standard air; a high or cold site differs by a few thousandths of a
  degree above 10° of elevation.

## How to run

`cargo xtask validate solar-position-noaa` (quick tier, under a second once built).

## Sources (clean-room)

* Michalsky, J. J. (1988). The Astronomical Almanac's algorithm for approximate solar position
  (1950–2050). *Solar Energy* 40(3), 227–235.
* Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed., Willmann-Bell (ch. 7 Julian day, ch. 16
  refraction, ch. 25 solar coordinates).
* Sæmundsson, Þ. (1986). Astronomical refraction. *Sky and Telescope* 72, 70.
* Reda, I. & Andreas, A. (2004). Solar position algorithm for solar radiation applications.
  *Solar Energy* 76(5), 577–589; NREL/TP-560-34302 (rev. 2008).
* NOAA Global Monitoring Laboratory. *General Solar Position Calculations* (equations after
  Spencer, J. W. (1971). Fourier series representation of the position of the sun. *Search*
  2(5), 172).
