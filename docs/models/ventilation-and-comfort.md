<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Ventilation and comfort

FluidCraft's finite-volume solver can report how well a room is ventilated and how comfortable
the people in it are: the age of the air, the air change effectiveness and how well a
contaminant is removed, the PMV and PPD of thermal comfort, the draught rate, the mean radiant
and operative temperatures, the relative humidity and dew point of the air, and the walls on
which water would condense. They answer the usual questions of an HVAC study: does fresh air
reach the people in an office, classroom or meeting room, does the CO2 they breathe out leave,
is anyone too warm, too cold or in a draught, does a cold window get wet.

In STAR-CCM+ the age of air is a passive scalar and PMV and PPD are field functions; in Fluent a
user-defined scalar and custom field functions; SimScale calls them "Age of air" and "Thermal
comfort parameters". The glossary and the tooltips give these names next to FluidCraft's.

## What there is

* **Ventilation results of a physics** (`ventilation.set`), off until switched on. An empty
  object takes every default:
  * **Age of air** (`age_of_air`, on): the local mean age of air, the average time the air at a
    point has spent in the room since it came in (Sandberg 1981). From it follow the local air
    change index, the nominal time constant τn = V/Q with the air changes per hour, the air
    change effectiveness and the air exchange efficiency.
  * **Contaminant** (`contaminant`, none): a gas of the mixture (see
    [gas mixtures](species-and-variable-density.md)) whose removal is reported, usually the gas a
    release zone gives off, such as the CO2 people breathe out: the contaminant removal
    effectiveness and the local air quality index.
  * **Relative humidity** (`relative_humidity`, 50 %): the room air's humidity at its starting
    temperature where the air carries no water vapour of its own (50 %: the middle of the 30 to
    70 % rooms are usually designed for). With water vapour (H2O) in the mixture, the vapour
    sets the humidity.
  * **Occupied zone** (`occupied_zone`, also `occupied_zone.set`; the whole region by default):
    where the averages, extremes and effectiveness values are taken.
    * `whole_region`;
    * `room`: from the floor (the region's lowest point along gravity) up to `height` (1.8 m for
      standing people, 1.1 m for seated ones) and `clearance` in from the sides of the region's
      bounding box (0.5 m: between ASHRAE 55's 1.0 m from outside walls and windows and 0.3 m
      from inside walls; EN 16798-3 keeps about 0.5 m from walls and 1 m from windows and
      doors). Sides closer together than twice the clearance, such as the front and back of a
      2D slice, are not trimmed;
    * `box`: from corner `min` to corner `max`, for a zone that keeps different distances from
      different walls.
  * **Thermal comfort** (`comfort`, none; `comfort.set` sets it and switches the ventilation
    results on). Needs heat (the energy equation):
    * `metabolic_rate`, met (1.2: seated office work, ISO 7730 Table B.1; 1 met = 58.2 W/m²);
    * `clothing`, clo (1.0: winter indoor clothing, 0.5: summer, ASHRAE 55; 1 clo =
      0.155 m²·K/W);
    * `external_work`, met (0, as for almost every activity);
    * `radiant_temperature`: `automatic` (from the surfaces round each point, see below),
      `air_temperature` (walls as warm as the air) or `fixed` with a `value` in K;
    * `turbulence_intensity`, % for the draught rate (none: from the turbulence model's k where
      the run has a RANS model, else 40 %, the value ISO 7730 takes when it is not known).

  | Activity preset | | met |
  |---|---|---|
  | `reclining` | Reclining | 0.8 |
  | `seated_relaxed` | Seated, relaxed | 1.0 |
  | `office` | Seated office work, school, home | 1.2 |
  | `standing_light` | Standing, light activity (shopping, laboratory) | 1.6 |
  | `standing_medium` | Standing, medium activity (shop assistant, housework, machine work) | 2.0 |

  Clothing presets: `summer` (trousers and a short-sleeved shirt, 0.5 clo) and `winter`
  (trousers, a long-sleeved shirt and a sweater or jacket, 1.0 clo).

* **Fields** (scenes, probes, reports, saved results):

  | Field | Unit | When |
  |---|---|---|
  | `Age of air` | s | age of air on (the transported scalar) |
  | `Local air change index` | – | age of air on: τn/τ |
  | `Local air quality index` | – | a contaminant |
  | `Relative humidity` | % | heat |
  | `Dew point`, `Humidity ratio` | K, kg/kg | heat and water vapour in the mixture |
  | `Dew point margin` (on walls) | K | heat: the wall's temperature minus the dew point of the air next to it; below zero water condenses |
  | `Mean radiant temperature`, `Operative temperature` | K | comfort |
  | `PMV`, `PPD`, `Draught rate` | –, %, % | comfort |

* **Notes at the end of a run**: the nominal time constant and air changes per hour; the mean
  age in the room, in the occupied zone and in the air leaving (which must equal τn once the
  flow has settled, and the notes say whether it does); the air change effectiveness and air
  exchange efficiency; the contaminant removal effectiveness with the concentrations coming in,
  going out and in the occupied zone; PMV (mean and range), PPD and draught rate (mean and
  worst) in the occupied zone with the share within ±0.5 (category B), the operative
  temperature, and the share of the zone where PMV is used outside its range; the relative
  humidity; and the walls colder than the dew point of the air next to them, with their area.

ISO 7730 sorts rooms into three categories (Annex A, Table A.1), which the notes and
`comfort.evaluate` use:

| Category | PMV within | PPD below | Draught rate below |
|---|---|---|---|
| A | ±0.2 | 6 % | 10 % |
| B | ±0.5 | 10 % | 20 % |
| C | ±0.7 | 15 % | 30 % |

## Equations

The age of air is a scalar that every parcel of air carries and that grows one second per
second, zero where fresh air comes in:

    ∂τ/∂t + ∇·(u τ) = ∇·[(D + ν_t/Sc_t) ∇τ] + 1

With variable density the mass ages: ∂(ρτ)/∂t + ∇·(ρuτ) = ∇·[ρ(D + ν_t/Sc_t)∇τ] + ρ.

Every second the air of the room grows V seconds older in all, and in a steady flow all of that
leaves with the supply Q, so the air leaving is on average exactly as old as the **nominal time
constant** (Sandberg 1981):

    τn = V/Q,   air changes per hour = 3600/τn,   ⟨τ⟩_exhaust = τn

From the age and the concentration c of the contaminant (c_s coming in, c_e leaving, both
flow-weighted; ⟨·⟩_oz the mean over the occupied zone):

    local air change index              τn / τ_p
    air change effectiveness            τn / ⟨τ⟩_oz           (ASHRAE 129: 1 for full mixing)
    air exchange efficiency             τn / (2 ⟨τ⟩_room)     (50 % full mixing, 100 % piston flow)
    contaminant removal effectiveness   (c_e − c_s) / (⟨c⟩_oz − c_s)
    local air quality index             (c_e − c_s) / (c_p − c_s)

The age is what tracer measurements give: a room filled with tracer that takes in clean air
keeps at each point the share of its air older than t, so the area under the point's
normalised decay curve is its mean age, τ_p = ∫ c_p(t)/c_p(0) dt (Sandberg & Sjöberg 1983).
A transient run counts the age from its start, and its age at time t is the area up to t. In a
fully mixed room the tracer decays as c(t)/c(0) = e^(−t/τn): to 37 % after τn and to 5 % after
3τn.

**PMV** (predicted mean vote, −3 cold to +3 hot) is Fanger's heat balance of a person, as
ISO 7730:2005 gives it, with M and W the metabolic rate and mechanical power in W/m², p_a the
water vapour pressure in Pa, t_a and t_r the air and mean radiant temperatures in °C, I_cl the
clothing's insulation in m²·K/W:

    PMV = [0.303 e^(−0.036 M) + 0.028] {(M − W) − 3.05·10⁻³ [5733 − 6.99 (M − W) − p_a]
          − 0.42 [(M − W) − 58.15] − 1.7·10⁻⁵ M (5867 − p_a) − 0.0014 M (34 − t_a)
          − 3.96·10⁻⁸ f_cl [(t_cl + 273)⁴ − (t_r + 273)⁴] − f_cl h_c (t_cl − t_a)}
    t_cl = 35.7 − 0.028 (M − W) − I_cl {3.96·10⁻⁸ f_cl [(t_cl + 273)⁴ − (t_r + 273)⁴] + f_cl h_c (t_cl − t_a)}
    h_c  = max(2.38 |t_cl − t_a|^0.25, 12.1 √v),   f_cl = 1.00 + 1.290 I_cl (I_cl ≤ 0.078), 1.05 + 0.645 I_cl above

The sweating term counts only above 58.15 W/m². **PPD** = 100 − 95 exp(−0.03353 PMV⁴ −
0.2179 PMV²), 5 % at PMV 0.

**Draught rate** (Fanger, Melikov, Hanzawa & Ring 1988; ISO 7730), the share of people
dissatisfied by draught at the neck, with v the mean air speed (at least 0.05 m/s) and Tu the
turbulence intensity in %:

    DR = (34 − t_a) (v − 0.05)^0.62 (0.37 v Tu + 3.14),   at most 100 %
    Tu = 100 √(2k/3) / v   from a RANS model's k, kept within the model's 10 to 60 %

**Operative temperature** t_o = A t_a + (1 − A) t_r with A = 0.5 below 0.2 m/s, 0.6 up to
0.6 m/s and 0.7 above (ASHRAE 55; ISO 7726).

**Mean radiant temperature**: from a radiation model's incident radiation G, T_r = (G/4σ)^¼
(a small black sphere absorbs G/4 per unit area); from the surfaces round a point,
σT_r⁴ = Σ (Ω_i/4π) E_i, with Ω_i the solid angle surface i fills seen from the point and E_i
what it sends, σT_i⁴ for a black surface or its radiosity (ISO 7726, annex B).

**Moist air** (temperatures in °C): the saturation pressure over water of Alduchov & Eskridge
(1996), within 0.4 % of the IAPWS values from −40 to 50 °C, and its exact inverse, the dew point:

    p_s(t) = 610.94 exp(17.625 t / (t + 243.04)) Pa
    RH = 100 p_v / p_s(t),   t_dew = 243.04 L / (17.625 − L) with L = ln(p_v / 610.94)

With water vapour in the mixture p_v = x_w p (its mole fraction times the thermodynamic pressure:
the ideal-gas model's reference pressure, else 101 325 Pa) and the humidity ratio is
Y_w / (1 − Y_w), kg of water per kg of the rest. Without it p_v is one value,
RH/100 · p_s(t₀) at the starting temperature.

## How it is solved

* **Age**: one more transported scalar of the pressure-based SIMPLEC/PIMPLE solver, convected
  with the face fluxes and the same schemes as the other scalars. Its diffusivity is a gas's in
  air (2·10⁻⁵ m²/s) plus ν_t/Sc_t with the mixture's turbulent Schmidt number (0.7 without a
  mixture). It is zero at inlets and in air that flows back in through outlets (fresh air
  through an opening), walls let none through, and it is kept at or above zero. A steady run
  starts it at τn (from the inlets' flow) so that it settles sooner; a transient run starts it
  at zero, so it counts from the start (the advisor says when it is still building up).
* **Contaminant**: the gas's mass fraction from the mixture; c_s and c_e are the means over the
  boundary faces weighted by what flows in and out through them.
* **Comfort**: worked out in every cell, in parallel, the first time a scene, probe, report or
  saved result asks for it after a step (PMV needs an iteration for t_cl in each cell). The air
  speed is the local mean speed (the person is taken to be still), Tu comes from k.
* **Mean radiant temperature**, `automatic`: with discrete ordinates or P-1 radiation, from G;
  with surface-to-surface radiation, from the walls' radiosity weighted by solid angle; without
  radiation, from the temperatures of the walls and openings (black, symmetry planes left out)
  weighted by solid angle. Near faces count exactly (each a fan of triangles, the solid angle of
  a triangle by Van Oosterom & Strackee 1983); groups of far faces count as one, with a
  first-order correction for their spread, once the point is more than five times their radius
  away (Barnes & Hut 1986). On a 2D mesh the faces are strips and count by their plane angles.
  The notes say which way was taken.
* **Occupied zone**: the cells whose centres lie in it; a zone that holds no cell centre is
  refused with what to change.
* Runs without ventilation results are unchanged, bit for bit (a test fingerprints them).

## In a case

The setup commands `ventilation.set`, `comfort.set` and `occupied_zone.set` are also the API's
and the MCP server's. `ventilation.set` and `comfort.set` change what they are given and keep
the rest; a choice given with its `type` (`occupied_zone`, `radiant_temperature`) replaces the
old one, and `null` switches a part off (`"ventilation": null` all of it). An office with a cold
window, comfort judged where seated people are:

```json
{"command": "energy.set", "physics": "Air", "energy": {"initial_temperature": 294.15, "buoyancy": true}}
{"command": "boundary.thermal", "region": "Office", "name": "Window", "thermal": {"type": "temperature", "value": 283.15}}
{"command": "ventilation.set", "physics": "Air", "ventilation": {}}
{"command": "comfort.set", "physics": "Air", "comfort": {"metabolic_rate": 1.2, "clothing": 1.0}}
{"command": "occupied_zone.set", "physics": "Air", "zone": {"type": "room", "height": 1.1, "clearance": 0.5}}
```

and the CO2 of a person sitting at a desk (about 1·10⁻⁵ kg/s, the order of what a seated adult
breathes out), whose removal is reported:

```json
{"command": "species.add", "physics": "Air", "component": {"gas": "CO2"}}
{"command": "release.set", "physics": "Air", "release": {"name": "Person", "gas": "CO2",
  "mass_flow": 1e-5, "shape": {"type": "box", "min": [1.2, 1.0, 0.0], "max": [1.6, 1.4, 1.2]}}}
{"command": "ventilation.set", "physics": "Air", "ventilation": {"contaminant": "CO2"}}
```

Two read-only commands help choose and check the settings: `comfort.presets` lists the
activities, clothing, defaults, ISO 7730's ranges of validity and its categories, and
`comfort.evaluate` works out PMV, PPD, the draught rate, the operative temperature and the dew
point for one set of conditions without a run, in °C as ISO 7730 gives them (a value above
150 is taken for kelvin and refused with the value in °C):

```json
{"command": "comfort.evaluate", "air_temperature": 22.0, "air_speed": 0.2}
```

gives, with the defaults (mean radiant temperature as the air's, 50 %, 1.2 met, 1.0 clo, 40 %
turbulence), a PMV close to neutral but a draught rate of 22.6 %: category C.

In Studio, the physics' "Ventilation and comfort" node has the switch, the age of air, the
contaminant gas, the relative humidity, the occupied zone (whole region, the lower part of the
room, or a box) and thermal comfort with the activity and clothing presets or your own values,
where the radiant temperature comes from and the turbulence intensity for the draught rate; a
last row lists the fields the run will have. New scenes offer sections at seated head height
(1.1 m above the floor) coloured by the age of air, PMV (on a fixed −2 to +2 scale), PPD, the
draught rate and the relative humidity.

## Checks and advice

The case refuses or flags: settings out of range (`ventilation.settings`), the results with a
free surface (`ventilation.free_surface`) or with the density-based solver's compressible gas
(`ventilation.density_based`), an age of air in regions with no inlet or outlet
(`ventilation.no_supply`), a contaminant that is not a gas of the mixture
(`ventilation.contaminant`), a released gas that could be reported as the contaminant
(`ventilation.contaminant_unused`), comfort without heat (`comfort.needs_heat`) and humidity
without it (`ventilation.no_heat`), a room's occupied zone without gravity
(`ventilation.zone_gravity`), and a fixed mean radiant temperature that hides the radiation
model's results (`comfort.fixed_radiant`). Each comes with a fix where there is one.

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.ventilation.buoyancy` | heat on, but buoyancy or gravity off | Etheridge & Sandberg (1996); Awbi (2003), *Ventilation of Buildings*; Sørensen & Nielsen (2003), Indoor Air 13(1) |
| `bp.comfort.validity` | met or clo, the starting temperature or a fixed mean radiant temperature outside the ranges ISO 7730 gives PMV | ISO 7730:2005, section 4; Fanger (1970) |
| `bp.ventilation.occupied_zone` | comfort or a contaminant judged over the whole region of a room | EN 16798-3:2017 (formerly EN 13779); ASHRAE 55; ASHRAE 129-1997 |
| `bp.ventilation.heated_walls` | walls that heat or cool the room with the all-y+ treatment, and the last run's first cells at a median y+ above 5 | Sørensen & Nielsen (2003); Chen & Srebric (2002), HVAC&R Research 8(2); Kader (1981) |
| `bp.ventilation.age_developing` | a transient run whose mean age is still above a third of the time run | Sandberg (1981); Etheridge & Sandberg (1996) |
| `bp.ventilation.ignored_by_lbm` | ventilation results on the lattice Boltzmann method | set-up check |

Thermal radiation in rooms is the radiation rules' advice (`bp.radiation.needed`), and the
first cells' y+ after a run the mesh rules' (`bp.mesh.wall_y_plus`).

## Verification and validation

Tests, each a few seconds:

* the formulas (`case/src/comfort.rs`): PMV against the eight points ASHRAE 55-2017
  (Addendum d, 2020, Normative Appendix B) gives for its comfort zone (within 0.08), PPD from
  PMV, the draught rate worked by hand, the operative temperature's weights, the saturation
  pressure against IAPWS values (within 0.5 %), the dew point as its inverse (9.3 °C for 20 °C
  and 50 %), the humidity ratio (7.3 g/kg at 20 °C, 50 %, sea level);
* the solver (`fv/tests/ventilation.rs`): runs without the results are unchanged bit for bit;
  plug flow along a duct is x/U old and leaves τn old; a tracer flushed out of the duct (the
  step-down method) gives the age as the area under each point's decay curve, τn under the
  exhaust's, and the transient age min(x/U, t), with the tracer conserved step by step; a room
  lets its air out τn old and a gas released in it leaves at ṁ/(ρQ) above the supply's
  concentration; in a heated room PPD follows PMV, the operative temperature weighs air and
  radiation equally in still air, the mean radiant temperature is lower next to the cold window,
  and the window colder than the dew point gets wet; water vapour in the mixture sets the
  relative humidity, dew point and humidity ratio; the occupied zone of a room holds the cells
  it should;
* the solid angles (`fv/src/ventilation/radiant.rs`): a box is seen whole (4π) and each wall in
  its own solid angle, a 2D room in its plane angles;
* the commands, presets and `comfort.evaluate` (`api/src/ventilation.rs`), the advisor rules,
  the Studio panel.

Validation cases (folders under `validation/`; the last two wait for their full runs):

* `fv-ventilation-tracer-decay` (verified): the exact results of piston flow, and the step-down
  identities in a duct and in a room whose air goes round;
* `fv-ventilation-annex20`: the IEA Annex 20 two-dimensional ventilated room, Nielsen (1990),
  with the measurements of Restivo (1979);
* `fv-ventilation-displacement-office`: an office with displacement ventilation and heat sources
  (occupants, computers, lamps), Yuan, Chen, Glicksman, Hu & Yang (1999), ASHRAE Transactions
  105(1): air temperature, air speed and tracer-gas concentration profiles.

## Limitations

* **Time averages**: the time statistics of a finite-volume run average the velocity and the pressure
  only, so the age and comfort fields of a transient run are those of its last step, not means over
  time.
* **Mean radiant temperature without a radiation model**: the surfaces are black and nothing
  hides anything (furniture and people cast no radiant shadow, there are no reflections). With
  surface-to-surface radiation the radiosity takes care of emissivity and reflections, but not
  of what an obstacle hides from a point.
* **The occupant**: PMV and the draught rate take the local mean air speed and air temperature
  at each point, as if a person stood there without changing the flow (no body heat or plume
  of its own: model the occupants as heated blocks or release zones to have them). The
  turbulence intensity comes from k assuming isotropic fluctuations; without a RANS model it is
  40 %.
* **Comfort models**: Fanger's steady-state PMV and PPD and the draught rate. Not available:
  the adaptive comfort model for naturally ventilated rooms (ASHRAE 55, EN 16798-1), the other
  local discomfort of ISO 7730 (vertical air temperature difference, radiant asymmetry, warm or
  cool floors), heat stress (ISO 7933), the standard effective temperature, transient or
  multi-node models of the body.
* **The occupied zone of a room** keeps one distance from every side of the region's bounding
  box; for windows and doors farther away, or a room that is not a box, use a box zone.
* **Humidity**: water vapour is carried, but nothing condenses or evaporates (no phase change,
  no latent heat): the dew point margin flags the risk only. Saturation is over water, also
  below 0 °C.
* **Several supplies** at different concentrations or ages: the contaminant removal
  effectiveness and τn use their flow-weighted mean.
* Only the pressure-based finite-volume solver for one fluid: not the lattice Boltzmann method,
  the density-based solver or free surfaces (VOF). No report kind for volume averages of the age
  yet: the notes give them at the end of a run.

## Sources

* Sandberg (1981), What is ventilation efficiency?, Building and Environment 16(2), 123–135.
* Sandberg & Sjöberg (1983), The use of moments for assessing air quality in ventilated rooms,
  Building and Environment 18(4), 181–197.
* Etheridge & Sandberg (1996), *Building Ventilation: Theory and Measurement*, Wiley.
* ANSI/ASHRAE Standard 129-1997, Measuring Air-Change Effectiveness.
* ISO 7730:2005, Ergonomics of the thermal environment: analytical determination and
  interpretation of thermal comfort using calculation of the PMV and PPD indices and local
  thermal comfort criteria (section 4, Annex A Table A.1, Annex B Table B.1).
* Fanger (1970), *Thermal Comfort*, Danish Technical Press.
* Fanger, Melikov, Hanzawa & Ring (1988), Air turbulence and sensation of draught, Energy and
  Buildings 12, 21–39.
* ANSI/ASHRAE Standard 55-2017, Thermal Environmental Conditions for Human Occupancy, with
  Addendum d (2020), Normative Appendix B (comfort envelope points used in the tests).
* ISO 7726:1998, Ergonomics of the thermal environment: instruments for measuring physical
  quantities (mean radiant and operative temperature, annex B).
* Alduchov & Eskridge (1996), Improved Magnus form approximation of saturation vapor pressure,
  J. Appl. Meteorol. 35, 601–609; Wagner & Pruß (2002), J. Phys. Chem. Ref. Data 31 (IAPWS
  values in the tests); ASHRAE Handbook of Fundamentals, psychrometrics (humidity ratio).
* Van Oosterom & Strackee (1983), The solid angle of a plane triangle, IEEE Trans. Biomed. Eng.
  BME-30(2), 125–126.
* Barnes & Hut (1986), A hierarchical O(N log N) force-calculation algorithm, Nature 324,
  446–449.
* EN 16798-3:2017, Ventilation for non-residential buildings (formerly EN 13779:2007); EN
  16798-1:2019, Indoor environmental input parameters.
* Awbi (2003), *Ventilation of Buildings*, 2nd ed., Spon Press.
* Sørensen & Nielsen (2003), Quality control of computational fluid dynamics in indoor
  environments, Indoor Air 13(1), 2–17.
* Chen & Srebric (2002), A procedure for verification, validation, and reporting of indoor
  environment CFD analyses, HVAC&R Research 8(2), 201–216.
* Kader (1981), Temperature and concentration profiles in fully turbulent boundary layers, Int.
  J. Heat Mass Transfer 24, 1541–1544.
