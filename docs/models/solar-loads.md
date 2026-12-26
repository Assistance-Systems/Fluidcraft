<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Solar loads

FluidCraft's finite-volume solver can put the sun's heat on the walls of a model: the sun stands
where the date, the local clock time and the place put it (or where you point it), shines as
strongly as a clear sky lets it (or as you say), and its light is traced over the walls with the
shadows the model's own walls cast. What each wall absorbs goes into the energy equation of the
air next to it. It answers the questions of buildings, sites and vehicles in the sun: which
façades and roofs heat up and when, how much heat comes in through the windows, where the sun
falls on a floor, how hot a car park or a courtyard gets at three in the afternoon.

Fluent calls it the solar load model with its solar calculator (solar ray tracing; the sunshine
factor; North and East of the mesh); STAR-CCM+ the solar loads with their solar calculator. The
glossary and the tooltips give these names next to FluidCraft's.

## What there is

* **A solar load of a physics** (`solar.set`), off until switched on. An empty object takes
  every default:
  * **The sun** (`sun`): from the calendar (`"type": "calendar"`: `year`, `month`, `day`, the
    local clock time `hour` (13.5 for 13:30), `utc_offset`, the hours the clock is ahead of UTC
    (+1 for Oslo in winter, +2 in summer, −5 for New York in winter), `latitude` (° north) and
    `longitude` (° east), and the `city` the place was picked from), or a direction you give
    (`"type": "direction"`, `towards_sun` in the model's axes). The default is Atlanta at noon on
    21 July 2026 (UTC−5), and the case says so until you set your own. `solar.cities` lists the
    50 cities a place can be picked from (`"city": "Oslo"` next to `solar`).
  * **The sunshine** (`irradiance`): the **ASHRAE clear sky** (`"type": "clear_sky"`, `model`
    `ashrae2013` (the 2013 to 2021 Handbooks) or `ashrae2009`, with the place's beam and diffuse
    optical depths `tau_b` and `tau_d` of the month from the Handbook's climatic design tables;
    July at Atlanta, 0.515 and 2.065, by default), scaled by the **sunshine factor** (`sunshine`,
    1: a clear sky), or **values you give** (`"type": "fixed"`, `direct_normal` and
    `diffuse_horizontal`, W/m², from a weather file or a measurement; the direct part only while
    the sun is up).
  * **North in the model** (`north`, +Y): the sun's compass direction is laid on the model with
    it; only its horizontal part counts. **Up** (`up`) is automatic: against gravity, or +Z
    without gravity, and says where it came from.
  * **Ground reflectance** (`ground_reflectance`, 0.2, as Fluent's default ground reflectivity):
    the share of the sunshine on the ground around the model that it reflects onto walls facing
    down.
  * **Shadows** (`shading`, on): the model's walls shade each other and block part of each
    wall's sky. Off, every wall takes the sun and the sky as if it stood alone.
  * **The sun moves with the run's time** (`follow_run_time`, on): in a transient run the clock
    starts at the time set and moves on with the flow time.
* **What a wall does with the sunshine** (`boundary.solar`, no-slip walls): its **solar
  absorptivity** α (`absorptivity`, 1: black) and, for glazing, its **solar transmissivity** τ
  (`transmissivity`, 0: opaque); α + τ ≤ 1, the rest is reflected. A transmissivity given alone
  lowers the absorptivity to 1 − τ.
* **Fields** for scenes: *Solar heat flux* (W/m², what a wall face absorbs) and *Sunlit* (1 in
  the direct sun, 0 in shade) on the wall faces and, for scenes that colour walls by the cells
  next to them, in those cells (area-weighted; NaN elsewhere).
* **Reports**: the surface average of *Solar heat flux* over a boundary or a mesh surface (its
  mean, W/m²), of *Solar heat flow* (what it absorbs in all, W) and of *Sunlit* (its share in the
  direct sun).
* **Run notes**: where the sun is and when (elevation, azimuth, the date, clock time and place),
  the direct normal and diffuse horizontal irradiance and where they came from; what the walls
  absorb in all, how much of it warms the fluid, and how much wall is in the direct sun; and
  each wall's share, largest first.
* **A calculator**: `solar.position` gives, without a run, where the sun is (elevation, zenith,
  azimuth, the direction towards it in the model's axes, declination, hour angle, equation of
  time), the day's solar noon, sunrise, sunset and length, and how strong it shines (direct
  normal, diffuse horizontal and global horizontal irradiance), for a physics' solar load,
  partial settings or a city; `seconds` moves the clock on as a transient run does.

## Equations

**Where the sun is.** The Astronomical Almanac's formulas for the Sun (Michalsky 1988), within
0.01° from 1950 to 2050. With n the days from J2000.0 (the Julian day of Meeus 1998, ch. 7, of
the clock time less the UTC offset):

```text
L = 280.460° + 0.9856474° n              mean longitude
g = 357.528° + 0.9856003° n              mean anomaly
λ = L + 1.915° sin g + 0.020° sin 2g     ecliptic longitude
ε = 23.439° − 0.0000004° n               obliquity of the ecliptic
α = atan2(cos ε sin λ, cos λ),   δ = asin(sin ε sin λ)
GMST = 18.697374558 h + 24.06570982441908 h · n,   H = 15° GMST + longitude − α
sin h = sin δ sin φ + cos δ cos φ cos H                         elevation h at latitude φ
A = atan2(−cos δ sin H, sin δ cos φ − cos δ sin φ cos H)          azimuth, from north towards east
R = 1.02′ / tan(h + 10.3/(h + 5.11))                            refraction (Sæmundsson 1986)
```

The equation of time is 4 min/° (L − α); sunrise and sunset are when the sun's centre is 0.833°
below the horizon (refraction and the sun's radius). The sun's compass direction is laid on the
model with north n̂ (its horizontal part) and up û: east is ê = n̂ × û, and the direction towards
the sun is s = cos h (cos A n̂ + sin A ê) + sin h û.

**How strong it shines.** The ASHRAE clear sky (ASHRAE Handbook—Fundamentals, ch. 14; Gueymard &
Thevenard 2009):

```text
E_bn = E₀ exp(−τ_b m^ab),   E_dh = E₀ exp(−τ_d m^ad)
E₀ = 1367 W/m² (1 + 0.033 cos(360° (n_day − 3)/365))
m = 1 / (sin β + 0.50572 (6.07995 + β)^−1.6364)           (β in degrees; Kasten & Young 1989)
2013: ab = 1.454 − 0.406 τ_b − 0.268 τ_d + 0.021 τ_b τ_d
      ad = 0.507 + 0.205 τ_b − 0.080 τ_d − 0.190 τ_b τ_d
2009: ab = 1.219 − 0.043 τ_b − 0.151 τ_d − 0.204 τ_b τ_d
      ad = 0.202 + 0.852 τ_b − 0.007 τ_d − 0.357 τ_b τ_d
```

times the sunshine factor, "a linear reduction factor for the computed incident load" (ANSYS
FLUENT 12.0 User's Guide §13.3.9). The sun below the horizon gives neither. A sun given as a
direction takes the mean E₀ (no date).

**On a wall face** of unit normal n̂ (on the side the light comes from), with the sun's direction
s, up û and the ground's reflectance ρ_g (Liu & Jordan 1963; Duffie & Beckman 2013, §2.15–2.16):

```text
E = E_bn (n̂·s) f_sun  +  E_dh (1 + n̂·û)/2 · f_sky  +  ρ_g E_th (1 − n̂·û)/2 · f_ground
E_th = E_bn sin β + E_dh                                       (the sunshine on the ground)
q = α E                                                        (W/m², Solar heat flux)
```

f_sun is the share of the direct sun that reaches the face (0 in a shadow, τ through glazing),
f_sky and f_ground the open shares of its view of the sky and of the ground. A face with nothing
in its way has f = 1: a flat roof takes exactly α (E_bn sin β + E_dh). The sky is isotropic.

**Into the energy equation.** Each wall face's absorbed power goes into the cell next to it as a
source of the temperature equation, q A / (ρ c_p V) in K/s, every outer iteration (as Fluent
couples its solar heat fluxes to the flow through a source term of the energy equation, §13.3.9). Glazing absorbs on both
its sides, and all it absorbs warms the fluid next to it. Walls with a fixed temperature take
what they absorb themselves.

## How it is computed

When the run starts, the no-slip walls are cut into triangles (a fan about each face's first
point) and held in a bounding volume hierarchy; a ray is tested against the triangles its path
crosses with the ray–triangle test of Möller & Trumbore (1997). On a 2D mesh (one cell thick)
the walls run on without end through the thickness, so the rays move in the plane over the
walls' side faces as line segments.

* **Shadows**: one ray from each face's centre towards the sun. An opaque wall in the way puts
  the face in shade (Sunlit 0); glazing lets its transmissivity through. A face is in the sun or
  in shade as a whole, so a shadow's edge is as sharp as the mesh.
* **Sky and ground**: 64 rays from each side of a face that takes light, spread over its
  hemisphere with the cosine law (equal-area rings turned by the golden angle). f_sky is the
  share of those going up that leave the model (through glazing at its transmissivity), f_ground
  the share of those going down that leave it or end on the model's own ground (walls facing up
  that see the sky straight up). These are traced once.
* **A moving sun**: in a transient run whose sun follows the run's time, the sunshine is worked
  out again every time step, and the shadows traced again once the sun has moved a tenth of a
  degree, or has risen or set.

The flow does not feel the solar load until it is switched on: runs without one are the same,
bit for bit (`fv/tests/noise_solar_unchanged.rs`).

## In a case

The commands are also the API's and the MCP server's. `solar.set` changes what it is given and
keeps the rest; `null` switches the solar load off:

```json
{"command": "energy.set", "physics": "Air", "energy": {"initial_temperature": 293.15}}
{"command": "solar.set", "physics": "Air", "city": "Oslo", "solar": {"sun": {"month": 6, "day": 21, "hour": 13.5, "utc_offset": 2.0}}}
{"command": "solar.set", "physics": "Air", "solar": {"north": [0.5, 0.866, 0.0], "irradiance": {"type": "clear_sky", "tau_b": 0.40, "tau_d": 2.3}}}
{"command": "boundary.solar", "region": "Site", "name": "Roof", "solar": {"absorptivity": 0.6}}
{"command": "boundary.solar", "region": "Site", "name": "Windows", "solar": {"transmissivity": 0.7}}
{"command": "solar.set", "physics": "Air", "solar": null}
```

and the sun without a run:

```json
{"command": "solar.position", "city": "Oslo", "solar": {"sun": {"month": 6, "day": 21, "hour": 13.5, "utc_offset": 2.0}}}
{"command": "solar.position", "physics": "Air", "seconds": 3600}
{"command": "solar.cities"}
```

In Studio, the physics' "Solar load" node has the switch, the sun (a city or a place of your
own, the date, the local clock time and the hours ahead of UTC, with the day's sunrise, solar
noon and sunset; or a direction), the sunshine (the ASHRAE clear sky with its model, optical
depths and sunshine factor, or values you give), north, up (automatic), the ground reflectance,
the shadows, whether the sun moves with a transient run's time, and where the sun is and how
strongly it shines at the time set. A no-slip wall of a physics with a solar load has its solar
absorptivity and transmissivity rows, and a button to make it black again.

## Checks and advice

The case refuses or flags: settings out of range (`solar.settings`: a date that does not exist,
a clock time outside 0–24 h, a time zone outside UTC−12 to UTC+14, a place off the globe,
optical depths, irradiance, sunshine factor or ground reflectance out of range), north along up
(`solar.north`, fix: +Y north and +Z up), a solar load with a free surface (`solar.free_surface`)
or the density-based solver (`solar.density_based`), which leave it out; the default place
(`solar.default_place`); walls with a fixed temperature, which keep what they absorb
(`solar.fixed_temperature`); a wall's absorptivity and transmissivity out of range or adding up
to more than 1 (`solar.surface`), or on a boundary that is not a no-slip wall
(`solar.surface_kind`).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.solar.needs_energy` | a solar load with the energy equation off: the run shows where the sun falls but warms nothing | ANSYS FLUENT 12.0 User's Guide (2009), §13.3.9 |
| `bp.solar.sun_below_horizon` | the sun is below the horizon at the time set, with that day's sunrise and sunset | Michalsky (1988); NOAA GML, *General Solar Position Calculations*; ASHRAE Handbook—Fundamentals (2021), ch. 14 |
| `bp.solar.north` | a sun from the calendar with north left at +Y: check that +Y points north in the model | ANSYS FLUENT 12.0 User's Guide, §13.3.9; Duffie & Beckman (2013), §1.6 |
| `bp.solar.absorptivity` | walls in the sun with no absorptivity given (black) | Incropera, DeWitt, Bergman & Lavine (2007), Table A.12 |
| `bp.solar.ignored_by_lbm` | a solar load on the lattice Boltzmann method | set-up check; ANSYS FLUENT 12.0 User's Guide, §13.3.9 |

## Verification and validation

Tests, each well under a second:

* the sun and the sky (`case/src/solar.rs`): NREL's Solar Position Algorithm example (Reda &
  Andreas 2004: zenith 50.11162°, azimuth 194.34024°, declination −9.31434°) and Meeus's
  Example 25.a (apparent right ascension 198.38083°, declination −7.78507°), within 0.01°; the
  ASHRAE 2021 table of Atlanta in July (248 and 53 Btu/(h·ft²) at solar noon) within its
  rounding; the air mass overhead and at the horizon; the day's length at the equator at the
  equinox and the polar night; directions in the model; the settings, their checks and the
  commands;
* the rays (`fv/src/solar/rays.rs`): a triangle stops a ray and glass lets part through; the
  sky's rays carry the cosine law;
* the solver (`fv/tests/solar.rs`): a flat roof takes exactly α (E_bn sin β + E_dh), to 1e-9,
  under Oslo's moving sun and under the irradiance given, and the ASHRAE sunshine of Atlanta
  within the table's rounding; the air next to it gains what it absorbs; a box shades the ground
  behind it for exactly its shadow's length; the sun through a window lights the patch of floor
  geometry says and the glass absorbs its share; a closed room's air gains what its walls absorb;
  `fv/tests/noise_solar_unchanged.rs` keeps runs without a solar load unchanged, bit for bit;
* the commands (`api/src/solar.rs`), the glossary words, the advisor rules and the Studio panel's
  settings through the commands.

Validation cases (folders under `validation/`; the first two are verified, the third is not validated
until its full run is done):

* `solar-position-noaa`: the sun's position against the published worked examples (exact);
* `solar-flat-roof-flux`: a flat roof open to the sky, against the exact flux and the ASHRAE
  table for Atlanta;
* `solar-heated-room`: a room heated by the sun through a window — the sunlit patch and the
  energy balance now; a measured test room planned (candidate: the IEA EBC Annex 58 twin houses).

## Limitations

* Light reflected between the walls is left out: what a wall does not absorb or let through is
  lost, not sent on to other walls.
* The outer side of an opaque wall is outside the model: the sun on a façade whose inside is the
  model's air is not counted. Give such a wall a heat flux, or model the wall (conjugate heat).
* Glazing's transmissivity is the same at every angle of incidence, and all it absorbs warms the
  fluid on its inner side.
* Walls with a fixed temperature keep the heat; conjugate walls give it to the fluid cell next to
  them, not to the solid.
* The shadows are traced on the geometry at the start of the run: moving and morphing meshes keep
  the first shadows.
* The sky is isotropic (no brightening round the sun or near the horizon), and its share of each
  wall's view is found with 64 rays per side, in steps of about 3 %.
* One clear-sky model (ASHRAE) with a sunshine factor for clouds; no weather files (give the
  measured irradiance as values instead, hour by hour).
* The sun is a point: shadows have no penumbra, and each face is lit or in shade as a whole.
* Not yet with a free surface (VOF), the density-based solver or the lattice Boltzmann method.

## Sources

* Michalsky, J. J. (1988). The Astronomical Almanac's algorithm for approximate solar position
  (1950–2050). *Solar Energy* 40(3), 227–235.
* Meeus, J. (1998). *Astronomical Algorithms*, 2nd ed. Willmann-Bell.
* Sæmundsson, Þ. (1986). Astronomical refraction. *Sky and Telescope* 72, 70.
* Reda, I. & Andreas, A. (2004). Solar position algorithm for solar radiation applications.
  *Solar Energy* 76(5), 577–589; NREL/TP-560-34302 (rev. 2008).
* NOAA Global Monitoring Laboratory. *General Solar Position Calculations*; Spencer, J. W. (1971).
  Fourier series representation of the position of the sun. *Search* 2(5), 172.
* ASHRAE (2021). *ASHRAE Handbook—Fundamentals*, ch. 14, Climatic Design Information (and the
  2009 edition for its clear-sky coefficients).
* Gueymard, C. A. & Thevenard, D. (2009). Monthly average clear-sky broadband irradiance database
  for worldwide solar heat gain and building cooling load calculations. *Solar Energy* 83(11),
  1998–2018.
* Kasten, F. & Young, A. T. (1989). Revised optical air mass tables and approximation formula.
  *Applied Optics* 28(22), 4735–4738.
* Liu, B. Y. H. & Jordan, R. C. (1963). The long-term average performance of flat-plate
  solar-energy collectors. *Solar Energy* 7(2), 53–74.
* Duffie, J. A. & Beckman, W. A. (2013). *Solar Engineering of Thermal Processes*, 4th ed. Wiley.
* Incropera, F. P., DeWitt, D. P., Bergman, T. L. & Lavine, A. S. (2007). *Fundamentals of Heat
  and Mass Transfer*, 6th ed. Wiley, Table A.12.
* Möller, T. & Trumbore, B. (1997). Fast, minimum storage ray-triangle intersection. *Journal of
  Graphics Tools* 2(1), 21–28.
* ANSYS, Inc. (2009). *ANSYS FLUENT 12.0 User's Guide*, §13.3.9 Using the Solar Load Model.
