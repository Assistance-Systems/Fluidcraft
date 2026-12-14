# Sea spray icing of a vessel: Kulyakhtin and Tsarau (2014), Zakrzewski (1987) (`film-sea-spray-icing-vessel`)

## Purpose
Marine icing: spray thrown up where waves meet a ship's bow lands on its deck and
superstructure in freezing air and builds saline ice, which loads and destabilises small
vessels and offshore structures (ISO 19906:2019 asks for it in design). The salt lowers the
freezing point and part of the brine is trapped in the ice. The case will check FluidCraft's
sea spray icing (salt water films freezing by the Messinger balance with brine) against a
computed vessel icing.

**Status: not run yet.** The quick run checks what the case rests on: sea water freezing on a
cold plate keeps its salt and freezes below fresh water's freezing point.

## Reference
* Kulyakhtin, A. & Tsarau, A. (2014). A time-dependent model of marine icing with application of
  computational fluid dynamics. Cold Regions Science and Technology 104–105, 33–44 (vessel icing
  computed in time on a flow; kind: model).
* Zakrzewski, W.P. (1987). Splashing a ship with collision-generated spray. Cold Regions Science
  and Technology 14, 65–83 (the spray a medium-sized fishing vessel makes).
* Lozowski, E.P., Szilder, K. & Makkonen, L. (2000). Computer simulation of marine ice accretion.
  Phil. Trans. R. Soc. Lond. A 358, 2811–2845.
* Makkonen, L. (1987). Salinity and growth rate of ice formed by sea spray. Cold Regions Science
  and Technology 14, 163–171 (brine trapped in the ice).
* Fofonoff, N.P. & Millard, R.C. (1983). UNESCO Tech. Pap. Mar. Sci. 44 (sea water's freezing
  point).

Data: the ice on the vessel against time in the papers' figures, to be digitised with their
conditions recorded in reference.csv. None are assumed here.

**What to compare:** the ice thickness and mass on the deck and superstructure against time.

## Set-up (planned)
* Geometry: the papers' vessel above the waterline in an air domain, wind from ahead.
* Physics: air, RANS, energy on; the spray as injectors of sea-water droplets at the bow with
  Zakrzewski's flux and droplet sizes, in time with the spray events; the deck and
  superstructure film walls with *Film icing* on and *Salinity of the water* 35 g/kg.
* Measure: the run notes' ice per wall, *Ice thickness*, the freezing fraction.

## The quick run
`sea_spray_freezes_below_fresh_water_and_keeps_its_salt` (fv/tests/film_heat.rs): sea water of
35 g/kg at −10 °C landing at 0.01 kg/(m² s) on a closed plate of 2 faces in air at −10 °C (h_g =
50 W/(m² K) given), 20 s: sea water freezes 1.92 K below fresh water (UNESCO 1983); the brine
left on the plate is saltier still and freezes lower; ice forms; the salt that came is in the
brine and the ice to 10⁻¹², the heat budget closes to 10⁻¹¹.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (plate) | freezing point of sea water | 1.9223 K below fresh | UNESCO (1983) |
| quick (plate) | salt and heat budgets | close to 10⁻¹² and 10⁻¹¹ | – |
| full | ice on deck and superstructure | not run | Kulyakhtin & Tsarau (2014), to be digitised |

## Tolerances
See tolerances.toml.

## Known limitations
The spray's generation by waves is not modelled (give it as injectors); the brine is trapped at
a fixed share and does not drain from the ice over time; the ice does not change the mesh.

## How to run
`cargo xtask validate film-sea-spray-icing-vessel` (quick tier, under a second), or
`cargo test -p fluidcraft-fv --test film_heat sea_spray_freezes_below_fresh_water_and_keeps_its_salt`.

## Sources (clean-room)
As above; the model in [docs/models/film-icing.md](../../docs/models/film-icing.md). No code of
other CFD or icing programs was used.
