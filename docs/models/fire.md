<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Fires: sources of heat and smoke

FluidCraft can burn a fire the way fire-safety engineering designs with one: a source of heat and smoke whose heat release rate (HRR) you give, as a constant, a
t-squared growth curve or a table. Its heat warms the gas, its smoke (CO₂, water vapour, CO and
soot) is carried by the flow, and the hot gas rises by its own buoyancy into a plume and a smoke
layer under the ceiling. From the smoke the run shows the visibility, the CO concentration and the
fractional effective dose of a person breathing it.

There is no combustion chemistry: no flame model, mixture fraction or reaction rates, no flame
spread over surfaces, no extinction when the oxygen runs out, and the fire does not answer to its
ventilation. The fire burns as given, as in the design fires of C/VM2, NFPA 92 or BS 7974, and
the run says so where the air at the fire runs low on oxygen.

Both solvers take the same fires. The finite volumes have all that is on this page. The lattice Boltzmann solver runs a fire in
time, in a wind with gusts and among buildings, without radiation and without the dose: [Fires on the
lattice](lattice-gas.md#fires) says what is different there.

STAR-CCM+ users set such a fire up as a volumetric energy source and species mass sources (no
reaction model); Fluent users as energy and species source terms in a cell zone; in FDS it is a
burner surface with a heat release rate per unit area (HRRPUA) and a simple-chemistry reaction.

## What there is

* **Fires** of a physics (`fire.set`, `fire.remove`), each with:
  * a **heat release rate** curve (`hrr`):
    * `constant`: `hrr` in W from the start;
    * `t_squared`: Q = α (t − start)² up to `peak` (W), then steady at the peak. α comes from the
      growth class unless you give it (W/s²): the classes of NFPA 92 and NFPA 72, named by the
      time the fire takes to reach 1055 kW:

      | `growth` | time to 1055 kW | α (kW/s²) |
      |---|---|---|
      | `slow` | 600 s | 0.00293 |
      | `medium` (default) | 300 s | 0.0117 |
      | `fast` | 150 s | 0.0469 |
      | `ultra_fast` | 75 s | 0.1876 |

    * `table`: (time s, HRR W) rows, linear in between, the first value before the first time and
      the last after the last.
  * a **fuel** (`fuel`): a preset whose formula, effective heat of combustion and soot and CO
    yields fill in what you leave out; each value you give is yours (locked), as with every
    automatic value (see the table below);
  * a **radiative fraction** χ_r (`radiative_fraction`): the share of the heat that leaves as
    thermal radiation, 0.35 by default (the C/VM2 design fires);
  * a **shape** (`shape`): where it burns:
    * `box` (`min`, `max`), `cylinder` (`centre`, `axis`, `radius`, `length`) or `sphere`
      (`centre`, `radius`): the cells whose centres lie inside;
    * `burner` (`boundary`, optional `flame_height`): a fire on a wall boundary of its own (a
      floor or wall surface). Its heat and smoke go into the cells on the boundary's faces and
      those over them up to the flame height: Heskestad's mean flame height at the peak,
      L = 0.235 Q^(2/5) − 1.02 D (Q in kW, D the diameter of a circle of the burner's area), unless
      you give it. A cell is over a face when its centre lies within the flame height along the
      burner's normal and within the face's half-diagonal across it.
* **What comes on with a fire** (the case's automatic values, each listed as a change): heat (the
  energy equation, at 20 °C unless it is on already), the ideal-gas density at low Mach number
  (constant and Boussinesq density become it) and gravity (9.81 m/s² down along −z). A physics
  with a free surface or the compressible ideal gas of the density-based solver cannot take a
  fire (the case check says so).
* **Products**: each fire's products are one gas of the physics' mixture, `<fire> products` (a
  mixture added for you, in air, when the physics has none). One transport equation per fire.

### Fuel presets

| `preset` | Formula | ΔH_c (MJ/kg) | Y_soot | Y_CO | Source |
|---|---|---|---|---|---|
| `design_fire` (default) | CH₂O₀.₅ | 20.0 | 0.07 | 0.04 | C/VM2 (MBIE, 2nd ed. 2025), Table 2.3.2.1, pre-flashover design fire; generic fuel of its note 2 |
| `upholstered_furniture` | CH₂O₀.₅ | 20.0 | 0.20 | 0.04 | BRANZ Study Report SR185 (Robbins & Wade 2007), Table 12, armchair |
| `wood` (red oak) | CH₁.₇O₀.₇₄N₀.₀₀₂ | 12.4 | 0.015 | 0.004 | soot: Butler & Mulholland (2004), Table 1; ΔH_c and CO: Tewarson (2002); formula: Tewarson (2008), Table 2 |
| `heptane` | C₇H₁₆ | 41.2 | 0.037 | 0.010 | soot: Butler & Mulholland (2004); ΔH_c and CO: Tewarson (2002) |
| `propane` | C₃H₈ | 43.7 | 0.024 | 0.005 | as heptane |
| `methane` | CH₄ | 50.0 | 0 | 0 | ΔH_c: Drysdale, Table 1.13; a clean gas burner |
| `ethanol` | C₂H₆O | 25.6 | 0.008 | 0.001 | as heptane |
| `pmma` | CH₁.₆O₀.₄ | 24.2 | 0.022 | 0.010 | as wood |
| `polystyrene` | CH | 27.0 | 0.164 | 0.060 | as wood |
| `polypropylene` | CH₂ | 38.6 | 0.059 | 0.024 | as wood |
| `polyethylene` | CH₂ | 38.4 | 0.060 | 0.024 | as heptane |
| `nylon` | CH₁.₈O₀.₁₇N₀.₁₇ | 27.1 | 0.075 | 0.038 | as wood |

The heats of combustion are the effective (chemical) ones of well-ventilated fires, which count
incomplete burning. The Tewarson values were taken from the handbook as cited; check them against
your edition of the SFPE Handbook before a design calculation, and give your own values where a
design guide prescribes them.

## How it is solved

* **Heat.** Each time step a fire burns at its mean heat release rate over the step,
  Q̄ = ∫Q dt / Δt, exact for the curve, so the heat it gives is the curve's to the last joule; a
  steady run burns at the peak. The gas of the fire's cells gets (1 − χ_r) Q̄ / V (V the cells'
  volume) as a source of the energy equation.
* **Radiation.** The radiative part χ_r Q̄ / V goes into P-1 or discrete-ordinates radiation as an
  isotropic emission of the gas in the fire's cells (−∇·(Γ∇G) + κG = 4κn²σT⁴ + e for P-1, e/(4π)
  in every direction's source for discrete ordinates): an absorbing gas takes up part of it, the
  walls the rest. With surface-to-surface radiation (no gas to carry it) or without radiation the
  radiant part leaves the run; the case check and the run's notes say so.
* **Mass.** The fuel, Q̄/ΔH_c, is a mass source of the continuity equation. It burns with the
  oxygen of the air it uses: by Huggett's constant, 13.1 MJ of heat per kg of O₂ consumed (within
  about ±5 % for most organic fuels; the principle of oxygen-consumption calorimetry). Burning the
  fuel C_cH_hO_oN_n whole, less the carbon its CO and soot yields hold, takes (c + h/4 − o/2) mol
  of O₂ per mol, less ½ mol per mol of CO and 1 mol per mol of soot carbon. Where Huggett's rule
  says less oxygen goes (wood: ΔH_c / 13.1 MJ/kg = 0.95 kg of O₂ per kg, where burning it whole
  takes 1.33 kg) only that share χ_b of the fuel burns, and the rest leaves unburned with the
  products: χ_b is the fuel's combustion efficiency.
* **Mass balance.** The products per kg of fuel are 1 kg plus the air used (its oxygen burns, its
  nitrogen and argon pass through), exactly: CO₂, H₂O, CO, soot, the inert part of the air and
  the unburned fuel, with element balances that close with the same atomic weights. The carrier
  gas (air) loses the air the fire uses, the products gain the fuel and that air, and the
  continuity equation gains the fuel. The products are one ideal gas whose molar mass follows
  from its composition (soot has mass but, as particles, no moles); the mixture's ideal-gas
  density includes it.
* **Temperature of the fuel.** The fuel comes in at the surroundings' temperature: the energy
  equation brings released mass in at the cell's own temperature, so the fire adds
  ṁ''' (T∞ − T) with the cell's latest temperature, refreshed every outer iteration.
* **Buoyancy.** The ideal-gas density follows the temperature and the composition in every cell,
  with gravity on: the plume and the smoke layer come from it (the variable-density solver of
  [gas mixtures](species-and-variable-density.md)).

Runs without fires are unchanged, bit for bit (a test fingerprints them against the code before
fires went in).

## Fields

| Field | Unit | What it is |
|---|---|---|
| `Temperature` | K | the gas temperature |
| `<fire> products mass fraction` | kg/kg | each fire's products |
| `Soot mass fraction` | kg/kg | Σ over the fires of Y_products × the soot share of the products |
| `Smoke density` | mg/m³ | the soot's mass per volume, ρ Y_soot |
| `Extinction coefficient` | 1/m | K = K_m ρ Y_soot, K_m = 8700 m²/kg (Mulholland & Croarkin 2000) |
| `Visibility` | m | V = C/K with C = 3 (signs that reflect light; C = 8 for signs that give light, Jin 1978), up to 30 m |
| `CO concentration` | ppm | by volume (`Fire CO concentration` when the mixture has CO of its own) |
| `CO2 volume percent` | vol-% | the fires' CO₂ (`Fire CO2 volume percent` when the mixture has CO₂ of its own) |
| `O2 volume percent` | vol-% | the oxygen left in the air (when the carrier is air) |
| `Heat release rate per volume` | kW/m³ | where the fires' heat goes in |
| `Fractional effective dose` | – | Purser's FED, accumulated from the start of a transient run |

**FED** (Purser, SFPE Handbook): per minute, FED_CO = 3.317·10⁻⁵ [CO]^1.036 V_E / D with
[CO] in ppm, V_E = 25 L/min (light activity) and D = 30 % COHb (incapacitation), multiplied by the
CO₂ hyperventilation factor exp(0.1903 [CO₂] + 2.0004)/7.1 ([CO₂] in vol-%), plus
FED_O = 1/exp(8.13 − 0.54 (20.9 − [O₂])) for low oxygen. 1 incapacitates an average adult at
light work; ISO 13571 takes 0.3 to cover more sensitive people. The field is the dose for someone
standing in each cell from the start.

## End-of-run notes

* each fire: its heat release rate now and at the peak, the split between the gas and the
  radiation (and where the radiation goes), the fuel burned per second, the energy released so
  far; for a burner its area and flame height; an opening within the fire's reach (its flame
  height or D*); and D*/δx with its cells;
* the hottest gas: temperature, place, time;
* the lowest visibility outside the fires (reflecting and light-emitting signs);
* the smoke layer: the interface height of the domain's temperature profile, averaged over
  horizontal slices outside the fires, by the method of Janssens & Tran (1992):
  z_int = T_l (I₁ I₂ − H²) / (I₁ + I₂ T_l² − 2 T_l H), with I₁ = ∫₀ᴴ T dz, I₂ = ∫₀ᴴ dz/T, H the
  ceiling height and T_l the temperature at the floor, and the upper layer's mean temperature
  (or "no smoke layer yet" when the gas under the ceiling is no warmer than near the floor);
* the highest fractional effective dose outside the fires;
* where the air at a fire holds less than 15 vol-% oxygen: a real fire would burn less there
  (ventilation-limited), this one keeps the heat release rate you gave.

## In a case

The commands are also the API's and the MCP server's. A sofa that grows as a fast t-squared fire
to 2 MW in a room:

```json
{"command": "fire.set", "physics": "Air", "fire": {"name": "Sofa",
  "shape": {"type": "box", "min": [1.0, 1.0, 0.0], "max": [2.0, 2.0, 0.5]},
  "hrr": {"type": "t_squared", "growth": "fast", "peak": 2e6},
  "fuel": {"preset": "upholstered_furniture"}}}
```

a 300 kW heptane pool on its own floor patch, with a radiative fraction of your own:

```json
{"command": "fire.set", "physics": "Air", "fire": {"name": "Pool",
  "shape": {"type": "burner", "boundary": "Pool surface"},
  "hrr": {"type": "constant", "hrr": 3e5},
  "fuel": {"preset": "heptane"}, "radiative_fraction": 0.3}}
```

and a fire from a table (s, W):

```json
{"command": "fire.set", "physics": "Air", "fire": {"name": "Bin",
  "shape": {"type": "cylinder", "centre": [0, 0, 0.2], "axis": [0, 0, 1], "radius": 0.2, "length": 0.4},
  "hrr": {"type": "table", "points": [[0, 0], [60, 50000], [600, 50000], [900, 0]]}}}
{"command": "fire.remove", "physics": "Air", "name": "Bin"}
```

A fire in the open on a calm day needs a domain that is open all round. A new case is a wind tunnel, and one command takes the
wind out of it:

```json
{"command": "case.still_air", "ground": true}
```

The sides of the domain open to the air around them, the air starts at rest, and the run lasts until the fire burns at its highest
and its plume has gone the height of the domain twenty times (or the `seconds` you give). `ground` puts a floor at the part's lowest
point, for what stands on the ground; false leaves air under it. An automatic domain is a wind tunnel's, short before the part, long
behind it and low over it, and gets lengths for a plume instead: as far to each side, and two and a half times as high as the
flames. Two reports tell how warm it is and how fast the air rises over the largest fire, half as high over the tip of its flames as
they are high, as means over the last half of the run, since flames puff. The answer of the run starts with them, and not with the
force on the part, which says nothing about a fire in still air. In Studio it is **Let the air stand still** on the region's menu,
and the button beside the message that an inlet at 0 m/s gives. See [Still air and open
sides](lattice-gas.md#still-air-and-open-sides).

In Studio, the physics' **Fires** node lists the fires with their curve (constant, t-squared with
its growth class, α and peak, or a table of times and kW), fuel (the presets above, each value
overridable with a Reset), radiative fraction and shape (a burner picks from the walls of the
physics' regions), D* at the peak with the cell sizes that resolve it, and buttons that add a fire
(1 MW fast t-squared fire of the design fuel) and temperature and visibility scenes through a fire
(a vertical section, and a plane at head height, 2 m above the fire's base, for visibility from 0
to 30 m).

## Checks and advice

The case refuses or flags: settings out of range (`fire.settings`: names, curves, fuels,
fractions, shapes), two fires of one name (`fire.names`), a burner on a boundary that does not
exist (`fire.burner_boundary`) or is not a wall (`fire.burner_kind`), a free surface
(`fire.free_surface`), the compressible gas of the density-based solver (`fire.compressible`), a
density model that is not the ideal gas (`fire.density`), a material that is not a gas
(`fire.gas`), a region without an opening (`fire.no_opening`: the low-Mach solver holds the
pressure level at an opening, and a closed room heated by a fire would need its pressure to
rise), and the radiant part left out (`fire.radiation_lost`, a note).

The advisor adds:

| Rule | When | Source |
|---|---|---|
| `bp.fire.resolution` | D*/δx below 4 (warning) or above 16 (note), with the mesh plan's cell size at the fire | NUREG-1824 / EPRI 1011999 (2007), vol. 7; FDS User's Guide (NIST SP 1019) |
| `bp.fire.heat` | heat off, or a density that is not the ideal gas | Rehm & Baum (1978), J. Res. NBS 83(3); Gray & Giorgini (1976) |
| `bp.fire.gravity` | gravity off | Heskestad, SFPE Handbook (fire plumes); Rehm & Baum (1978) |
| `bp.fire.radiation` | a fire of 200 kW or more without P-1 or discrete-ordinates radiation (on the lattice, which has none, a note) | Drysdale (2011), ch. 2 and 9; Tewarson, SFPE Handbook |
| `bp.fire.transient` | a fire that grows, in a steady run | NFPA 92 (2021); Karlsson & Quintiere (2000) |
| `bp.fire.opening_pressure` | an opening held at a pressure other than the surroundings' | Steckler, Quintiere & Rinkinen (1982), NBSIR 82-2520; FDS User's Guide |
| `bp.fire.room` | the flames (Heskestad's height over a burner, or the fire's own volume) reach out of the domain, whose gas gets all of their heat; the button beside it makes the domain two and a half times as high as they are | Heskestad, SFPE Handbook (flame height); FDS User's Guide |
| `bp.fire.still_air` | nothing blows through the domain, and its sides are still walls without friction (warning) or the run counts passes of the wind (note) | Heskestad, SFPE Handbook (fire plumes); McCaffrey (1979), NBSIR 79-1910; FDS User's Guide |

## Good practice

* **Mesh**: resolve the plume by D* = (Q / (ρ∞ c_p T∞ √g))^(2/5), not by the burner: 4 to 16 cells
  across D* (the range validated in NUREG-1824). A 1 MW fire has D* ≈ 0.96 m, so cells of 6 to
  24 cm; a 100 kW fire D* ≈ 0.38 m, cells of 2.4 to 9.5 cm. Give the fire and its plume a
  refinement zone.
* **Physics**: transient for a fire that grows and for smoke filling; laminar or LES on fine
  meshes, a RANS model with buoyancy on coarse ones (the plume's entrainment depends on it).
* **Radiation**: on, P-1 or discrete ordinates, for fires above a few hundred kW; give the walls
  their emissivity, and the gas an absorption coefficient if the smoke is dense (0.1 to 1 1/m for
  hot combustion gases).
* **Openings**: doors and windows to the outside as openings (outlets at 0 Pa: the surroundings'
  hydrostatic pressure, which the solver takes out of its pressure), with the domain going on
  beyond them so that their fixed pressure does not act on the flow at the door; the run warns
  when an opening comes within the fire's flame height or D*.
* **Fire size**: the heat release rate is the design's; C/VM2, NFPA 92, BS 7974 and PD 7974-1 give
  growth classes and peaks. A fire that needs more oxygen than the room lets in burns less in
  reality: watch the oxygen note.

## Limitations

* No combustion: the flame is a volume of heat and smoke sources, its temperature follows from
  the heat put into its cells. Flame temperatures in the fire's own cells depend on the cells
  and are not those of a real flame; judge the plume above it and the smoke away from it.
* The volume stands where you put it, and over a burner it stands upright, in the wind too. A real
  flame of a metre or two leans far over when the wind blows a few metres a second, so its smoke
  starts out lower and hotter than the run has it. Where that matters, beside a wall for instance,
  give a burner a lower flame height, or put a box where the flames will lie.
* No flame spread, no ignition of other objects, no extinction, no ventilation-limited burning,
  no suppression (sprinklers, water mist).
* One lumped products gas per fire: the yields are fixed (those of a well-ventilated fire).
* Soot is carried as a gas (no deposition on walls, no settling, no thermophoresis).
* The visibility uses one mass-specific extinction coefficient for all smokes and the light
  extinction of soot alone.
* The FED counts CO, CO₂ (hyperventilation) and low O₂ (Purser's asphyxiant model): no HCN, no
  irritants, no heat dose.
* The smoke layer is that of the whole domain's horizontally averaged profile: in a large or
  divided domain judge it from probes at the places that matter.
* Fires need the pressure-based finite-volume solver with one gas phase, or the
  [lattice Boltzmann solver](lattice-gas.md#fires); the density-based solver and free surfaces
  refuse them.

## Tests and validation

* `cargo test -p fluidcraft-case --lib fire`: the case contract (presets, t-squared values and
  energies, the products' element and mass balance, Huggett's oxygen, D*, Heskestad's flame
  height, McCaffrey's plume, visibility, FED, the Janssens–Tran layer, the resolve rules and
  the checks).
* `cargo test -p fluidcraft-fv --profile fast --test fire` (seconds): heat and mass balances of a
  steady fire in a channel and a transient fire in a room, a burner's cells and a t-squared
  fire's step means, smoke rising over a fire and gathering under the ceiling (with its smoke
  layer in the run notes), the radiative part in P-1 and discrete ordinates, a restart, and runs
  without fires unchanged bit for bit.
* `cargo test -p fluidcraft-advisor --lib fire`: the advisor's fire rules.
* Validation cases (`validation/`): `fv-fire-mccaffrey-plume` (McCaffrey's centreline correlation,
  NBSIR 79-1910), `fv-fire-heskestad-flame-height` (Heskestad's flame height), `fv-fire-steckler-
  doorway` (doorway flows of Steckler, Quintiere & Rinkinen 1982, NBSIR 82-2520) and
  `fv-fire-vtt-hall` (smoke filling of a large hall, Hostikka, Kokkala & Vaari 2001). All are
  not yet validated: their quick runs are the smoke tests above.

## References

* Butler, K. M. & Mulholland, G. W. (2004), Generation and transport of smoke components, *Fire
  Technology* 40, 149–176.
* Drysdale, D. (2011), *An Introduction to Fire Dynamics*, 3rd ed., Wiley.
* Gray, D. D. & Giorgini, A. (1976), The validity of the Boussinesq approximation for liquids and
  gases, *Int. J. Heat Mass Transfer* 19, 545–551.
* Heskestad, G. (1983), Luminous heights of turbulent diffusion flames, *Fire Safety Journal* 5,
  103–108; and Fire plumes, flame height, and air entrainment, *SFPE Handbook of Fire Protection
  Engineering*.
* Hostikka, S., Kokkala, M. & Vaari, J. (2001), *Experimental study of the localized room fires:
  NFSC2 test series*, VTT Research Notes 2104, VTT Technical Research Centre of Finland, Espoo.
* Huggett, C. (1980), Estimation of rate of heat release by means of oxygen consumption
  measurements, *Fire and Materials* 4, 61–65.
* Janssens, M. & Tran, H. C. (1992), Data reduction of room tests for zone model validation,
  *Journal of Fire Sciences* 10, 528–555.
* Jin, T. (1978), Visibility through fire smoke, *Journal of Fire & Flammability* 9, 135–155.
* Karlsson, B. & Quintiere, J. G. (2000), *Enclosure Fire Dynamics*, CRC Press.
* McCaffrey, B. J. (1979), *Purely buoyant diffusion flames: some experimental results*, NBSIR
  79-1910, National Bureau of Standards.
* MBIE (2025), *C/VM2 Verification Method: Framework for Fire Safety Design*, 2nd ed., New
  Zealand Ministry of Business, Innovation and Employment.
* McGrattan, K. et al., *Fire Dynamics Simulator User's Guide*, NIST Special Publication 1019
  (concepts only: D*/δx, open boundaries).
* Mulholland, G. W. & Croarkin, C. (2000), Specific extinction coefficient of flame generated
  smoke, *Fire and Materials* 24, 227–230.
* NFPA 72, *National Fire Alarm and Signaling Code*; NFPA 92 (2021), *Standard for Smoke Control
  Systems* (t-squared growth classes).
* Purser, D. A. (2008), Assessment of hazards to occupants from smoke, toxic gases, and heat,
  *SFPE Handbook of Fire Protection Engineering*, 4th ed., section 2, chapter 6.
* Rehm, R. G. & Baum, H. R. (1978), The equations of motion for thermally driven, buoyant flows,
  *J. Res. Natl. Bur. Stand.* 83(3), 297–308.
* Robbins, A. P. & Wade, C. A. (2007), *Soot yield values for modelling purposes: residential
  occupancies*, BRANZ Study Report SR185.
* Steckler, K. D., Quintiere, J. G. & Rinkinen, W. J. (1982), *Flow induced by fire in a
  compartment*, NBSIR 82-2520, National Bureau of Standards.
* Tewarson, A. (2002), Generation of heat and chemical compounds in fires, *SFPE Handbook of Fire
  Protection Engineering*, 3rd ed., section 3, chapter 4; Tewarson, A. (2008), Smoke emissions in
  fires, *Fire Safety Science* 9, 1153–1164.
* U.S. NRC & EPRI (2007), *Verification and Validation of Selected Fire Models for Nuclear Power
  Plant Applications*, NUREG-1824 / EPRI 1011999, vol. 7.

Written from these papers, standards and handbooks (equations and published values), not from
the source code of any CFD program.
