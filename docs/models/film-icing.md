<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Heat, evaporation and icing of liquid films

Status: **verified against exact solutions, not validated yet.** On the tests below the film
conducts the exact steady heat of a heated wall through itself and into the gas, evaporates at the
Chilton–Colburn rate, freezes the share of its water that Messinger's balance gives (glaze, by
hand to 10⁻⁹), turns all the water that lands into rime where it is cold enough, and keeps its
heat, water and salt budgets to round-off. In the aircraft example that Myers (2001) works
through, rime turns to glaze within 1 % of the time and thickness he gives. The cases against
measurements in this page have not been run. Treat results as qualitative until they are.

This page adds to [Liquid films on walls](wall-film.md): the film itself (its thickness, its
flow, its feeds and droplets) is described there.

## What it does

Three settings of a physics' liquid film, each switched on by itself:

* **Film heat.** The film's temperature is solved on every film wall face from the heat its wall
  conducts through it (the wall's own thermal condition: held at a temperature, a heat flux, or
  none), the heat it exchanges with the gas over its surface (the heat transfer coefficient of
  the gas's wall treatment), and the heat of the droplets and liquid it gets, carried along with
  the film. In a transient run the gas sees the film's surface temperature as its wall
  temperature there. Evaporation and icing switch it on.
* **Film evaporation.** The film evaporates into the gas where the vapour at its surface is
  denser than the gas's next to the wall, and the gas's vapour condenses on it where it is less
  dense, at the rate the analogy of heat and mass transfer gives (Chilton and Colburn 1934). The
  latent heat comes from the film; a wall that dries stops. With water vapour (H2O) in the
  physics' gas mixture the vapour goes into the gas, as a source in the cells next to the wall
  (transient runs); without it the gas over the film has a fixed humidity and the vapour leaves
  the run.
* **Film icing.** The film freezes into ice where its heat runs out: on every wall face the
  Messinger (1953) balance of the water arriving, the heat the cold air takes, the kinetic
  heating and the heat the ice conducts into the wall (Myers 2001) decides how much freezes; the
  rest runs on as film and may freeze further on (runback). Rime ice where all the water freezes
  where it lands, glaze ice where part of it runs on; ice on a wall warmer than freezing melts.
  With **sea spray** (a salinity, 35 g/kg for the open ocean) the salt lowers the freezing point,
  the brine left over grows saltier, and part of it is trapped in the ice (Makkonen 1987).

The ice is a layer on the wall: it does not change the mesh, and the gas sees the wall where it
was. A run without these settings is bit for bit what it was before they existed.

| | FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|---|
| The film's heat | Film heat | Fluid Film Energy | Eulerian Wall Film: energy equation |
| Evaporation | Film evaporation | Fluid Film Evaporation/Condensation | Eulerian Wall Film: vaporization–condensation |
| Icing | Film icing (the Messinger model) | Fluid Film Freezing (icing) | Eulerian Wall Film: solidification; Fluent Icing (FENSAP-ICE) |
| Salt water | Sea spray icing: *Salinity of the water* | – | – |
| Fields | Film surface temperature, Film evaporation rate, Ice thickness, Ice mass per area, Freezing fraction | fluid film interface temperature, evaporation rate, ice thickness and mass | wall film surface temperature, vaporization rate; Fluent Icing ice thickness |

## Setting it up

All three need heat (the energy equation) on in the physics: it gives the gas's temperature next
to the film.

Studio:

* **Physics → (your physics) → Liquid film**, below the liquid's rows:
  * *Film heat* (tick) and *Liquid thermal conductivity* (water 0.6 W/(m·K)).
  * *Film evaporation* (tick) and, when the gas carries no water vapour, *Humidity of the air
    over the film* (automatic: saturated with icing on, 50 % otherwise).
  * *Film icing* (tick), *Salinity of the water* (g/kg; 0 fresh, 35 sea spray), with salt *Brine
    trapped in the ice* (automatic a third), *Airspeed for kinetic heating* (automatic: the
    fastest inlet's speed; 0 leaves it out) and, in a steady run, *Icing time of a steady run*
    (an hour unless set).
* **Regions → (region) → (film wall)**: with icing on, *Ice thickness at the start*.
* The wall's own thermal condition (**Regions → (wall) → Thermal**) is the wall under the film:
  a temperature, a heat flux, or adiabatic.

Command layer and MCP (`film_heat`, `film_evaporation`, `film_icing`, `boundary_film`):

```json
{"command": "film.heat", "physics": "Air", "heat": {}}
{"command": "film.heat", "physics": "Air", "heat": {"conductivity": 0.6}}
{"command": "film.evaporation", "physics": "Air", "evaporation": {}}
{"command": "film.evaporation", "physics": "Air", "evaporation": {"relative_humidity": 0.8}}
{"command": "film.icing", "physics": "Air", "icing": {}}
{"command": "film.icing", "physics": "Air", "icing": {"salinity": 35, "airspeed": 15, "duration": 1800}}
{"command": "boundary.film", "region": "Box", "name": "Deck", "film": {"initial_ice": 0.002}}
{"command": "film.icing", "physics": "Air", "icing": null}
```

| Setting | Meaning | Default |
|---|---|---|
| `heat.conductivity` | thermal conductivity of the liquid, W/(m K) | 0.6 (water) |
| `evaporation.relative_humidity` | humidity of the gas over the film when the gas carries no water vapour, 0 to 1 | automatic: 1 with icing, 0.5 otherwise |
| `icing.salinity` | salinity of the water reaching the walls, g/kg | 0 (fresh) |
| `icing.airspeed` | speed for the kinetic heating r V²/(2 c_p), m/s | the fastest inlet's |
| `icing.duration` | steady runs: how long the icing lasts, s | 3600 |
| `icing.brine_entrapment` | salt water: share k = S_ice/S_brine of the brine trapped in the ice | 1/3 |
| `icing.ice` | freezing point, latent heat, glaze and rime densities, conductivity, specific heat | 273.15 K, 3.344·10⁵ J/kg, 917 and 880 kg/m³, 2.18 W/(m K), 2050 J/(kg K) (Myers 2001) |
| `walls[].initial_ice` | ice on the wall at the start, m | 0 |

The liquid's specific heat, starting temperature, vapour pressure and latent heat are the film
liquid's own (`film.set`); droplets bring their own temperature, and liquid fed at an edge
comes in at the liquid's starting temperature.

## What a run gives

* Fields on the film walls (and in the cells next to them): **Film temperature** (K), **Film
  surface temperature** (K); with evaporation **Film evaporation rate** (kg/(m²·s), below zero
  where vapour condenses); with icing **Ice thickness** (m), **Ice mass per area** (kg/m²) and
  **Freezing fraction** (0 to 1).
* Run notes, per wall: `film heat on Deck: mean film temperature … K, evaporated … kg, ice … kg
  on … % of it, thickest … mm (rime on … m²)` (steady: rates in kg/s and `after … s of icing`),
  then the heat budget: `film heat budget: from the walls … J, from the gas … J, brought by
  droplets and feeds … J; carried off by the vapour … J, into the ice … J, left at the edges …
  J; stored … J (at the start … J); evaporated … kg, frozen … kg` (W and kg/s in a steady run).
  Heat is counted from 0 K, so what liquid carries in and out is its whole heat.
* Checkpoints keep the film's temperature, its ice, the salt in its water and its ice, and the
  budget, so a run continues exactly.

## Equations

**Film heat.** Each film face holds liquid of mass m = ρ h A at one temperature T (well mixed
across its thickness h), carried with the liquid from face to face (upwind, as its mass is):

    d(m c_w T)/dt = A (q_w + q_g − L ṁ″) − ṁ″ A c_w T + (heat carried in and out with the liquid)
    q_w = (T_w − T) / (B/k_i + h/(2k))         wall held at T_w (through ice B and half the film)
        = q_given                              wall with a heat flux;   0 adiabatic
    q_g = h_g (T_g + T_r − T_s)                the gas next to the wall at T_g, kinetic heating T_r
    2k/h (T − T_s) = h_g (T_s − T_g − T_r) + L ṁ″     (the surface, which holds no heat)

h_g is the gas's heat transfer coefficient at the wall, ρ c_p D_w/d_n, with D_w the diffusivity
of the energy equation's wall treatment (molecular where the sublayer is resolved, Kader's
(1981) thermal wall law otherwise) and d_n the distance of the wall cell's centre from the wall.
Held at T_w without ice, the steady film passes q = (T_w − T_g)/(h/k + 1/h_g): conduction
through the film in series with the gas (Incropera et al. 2007, ch. 3).

**Evaporation** (Chilton and Colburn 1934; Incropera et al. 2007, §6.7, eq. 6.92):

    ṁ″ = h_m (ρ_v,s(T_s) − ρ_v,∞),     h_m = h_g / (ρ c_p Le^(2/3)),     Le = α/D_v

ρ_v,s is the vapour density at the liquid's vapour pressure at the surface temperature (water:
Wagner and Pruss 1993, supercooled water too; over ice Murphy and Koop 2005; salt lowers it,
Nayar et al. 2016), ρ_v,∞ the gas's next to the wall (its own vapour, or the fixed humidity), D_v
the vapour's diffusivity in the gas and L the latent heat at the surface temperature.

**Icing** (Messinger 1953; Myers 2001). On a surface at the freezing point T_m where water ṁ_w
arrives at T_d, the share n that freezes balances

    n ṁ_w L_f′ + h_g T_r = h_g (T_m − T_g) + L ṁ″ + ṁ_w c_w (T_m − T_d) + k_i (T_m − T_w)/B

n ≤ 0: the surface is wet and above freezing; 0 < n < 1: **glaze** (the surface at T_m, the rest
of the water runs on); n ≥ 1: **rime** (all the water freezes where it lands, the surface below
T_m, from the same balance with n = 1, the ice's sensible heat c_i (T_m − T_s) and sublimation,
L_s = L_v + L_f, instead of evaporation). The ice conducts k_i (T_w − T)/B to a wall held at
T_w (Myers 2001: the ice holds no heat of its own) and grows by the mass that freezes, as rime
(880 kg/m³) or glaze (917 kg/m³). A wall warmer than freezing melts the ice on it.

**Salt water** (Makkonen 1987; Horjen 2015). Water of salinity S freezes at

    T_m(S) = T_m − 0.0575 S + 1.710523·10⁻³ S^1.5 − 2.154996·10⁻⁴ S²      (UNESCO 1983; −1.92 K at 35 g/kg)

As ice forms, a share k of the brine is trapped in it and the rest of the salt stays in the
water, which grows saltier: S_b = S/(1 − n (1 − k)); per kg of accretion only (1 − k) L_f is set
free. The freezing point follows the brine's salinity.

**Kinetic heating.** The gas warms the surface by T_r = r V²/(2 c_p), r = Pr^(1/3) turbulent,
Pr^(1/2) laminar (Incropera et al. 2007, §7.2.3; Schlichting and Gersten 2017, §10.4).

## How it is solved

In [`fv/src/film/heat.rs`](../../fv/src/film/heat.rs), with the film's own steps:

1. **The heat moves with the film.** Each face keeps the heat of its liquid (volume × T),
   carried across edges with the film's own upwind fluxes; droplets and feeds bring theirs.
2. **Each face's balance, implicit.** Over a film step the face's temperature and its surface
   temperature are solved together (backward Euler), the vapour density linearised about the
   last surface temperature, so any step is stable. The face's new heat is the old plus exactly
   what the wall and the gas gave and the vapour took, so the heat budget closes to round-off.
   A face that evaporates dry within a step dries to zero; the heat left over stays in the wall's
   account.
3. **Icing on the water-and-ice compatibility of the SWIM model** (Bourgault, Beaugendre and
   Habashi 2000): water present means T ≥ T_m, ice growing means T ≤ T_m. Water cooling below T_m
   sits at T_m and the missing heat freezes it (glaze); heat to spare melts the ice under it,
   then warms the water; when all the water freezes the ice's surface temperature is solved
   from Messinger's balance with sublimation (rime); dry ice sublimates or melts.
4. **The gas.** Before every iteration the film takes the gas's temperature in the wall cells
   and the heat transfer coefficient of the wall treatment. In a transient run the film's
   surface temperature (less the kinetic heating) is the gas's temperature on the film walls,
   and the vapour of the last step goes into the gas's H2O mass fraction and its continuity as
   sources in the wall cells, so the water the film loses is the water the gas gains (one step
   late). Walls shared with a conducting solid keep their conjugate coupling: there the film
   exchanges heat with the gas but the solid is not coupled to it (the run says so).
5. **Steady runs** settle the film's heat with its liquid at the end of the run (until the
   heat stored changes by less than 10⁻⁶ of what passes through per step) and give the ice as
   the ice at the start plus the settled rate times the icing time. The gas does not feel the
   film's heat and vapour (the run says so).

## Checks and advice

Case checks:

| Rule | Severity | When |
|---|---|---|
| `film.heat_settings` | error | a conductivity, humidity, salinity, airspeed, icing time, brine share or ice property out of range (fix: the automatic settings) |
| `film.heat_no_energy` | error | heat, evaporation or icing without the energy equation (fix: switch heat on) |
| `film.evaporation_vapour` | warning | evaporation into a gas mixture without water vapour (fix: add H2O to the mixture), or a liquid other than water evaporating into the gas's water vapour |
| `film.evaporation_no_species` | info | evaporation without a gas mixture: the gas over the film has a fixed humidity and the vapour leaves the run |
| `film.icing_liquid` | warning | icing of a liquid other than water (the ice and brine are water's) |
| `film.icing_no_freezing` | info | icing on, but the gas, the walls and the liquid all start or are held above the freezing point |
| `film.heat_steady` | info | a steady run: the film's heat and vapour do not go back into the gas |

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.film.icing_no_water` | icing is on, but no droplets reach the film walls, no liquid is fed and the walls start dry: no ice forms | Messinger 1953, J. Aeronaut. Sci. 20, 29–42 |
| `bp.film.ice_thickness` | after a run, ice thicker than a tenth of the cells next to its wall: the ice does not change the mesh; grow it in steps with the iced shape in the geometry | Wright 2008, LEWICE 3.2 user's manual, NASA/CR-2008-214255; the 10 % margin is FluidCraft's |
| `bp.film.hot_wall` | a film wall held above the boiling point: boiling is not modelled (fix without evaporation: let the film evaporate) | Bai, Rusche & Gosman 2002; Incropera et al. 2007, §10.3 |

## Limitations

* The ice does not change the mesh or the gas's flow: for thick ice (see
  `bp.film.ice_thickness`) grow it in steps, putting the iced shape into the geometry.
* The film is one temperature across its thickness with a linear profile to its surface; the
  ice holds no heat (quasi-steady, Myers 2001). Fast transients inside thick ice are outside the
  model.
* Evaporation at low mass-transfer rates (the Chilton–Colburn analogy without the blowing of
  the vapour itself): fine well below the boiling point, increasingly off towards it. No boiling.
* Two-way coupling with the gas in transient runs only, and the vapour into the gas only with
  water vapour (H2O) in the gas mixture; one way in steady runs. The gas takes the film's
  surface temperature on the wall surfaces (mesh patches) the film covers whole; walls shared
  with a conducting solid (conjugate heat transfer) are not coupled to the film's heat.
* The water reaching the walls comes from droplets (Lagrangian particles) and edge feeds:
  there is no Eulerian droplet field or collection-efficiency solver, and the droplets do not
  freeze in flight (no supercooled large droplets, no ice crystals).
* Sea spray: the spray's generation by waves hitting a vessel (Zakrzewski 1987) is not modelled:
  give the spray as an injector. Brine is trapped at a fixed share and does not drain out of the
  ice over time.
* No film separation at sharp edges (Friedrich et al. 2008): the runback follows the walls.
* Steady icing assumes the conditions last unchanged for the icing time.

## Sources

* Bourgault, Y., Beaugendre, H. & Habashi, W.G. (2000). Development of a shallow-water icing
  model in FENSAP-ICE. Journal of Aircraft 37(4), 640–646.
* Chilton, T.H. & Colburn, A.P. (1934). Mass transfer (absorption) coefficients: prediction from
  data on heat transfer and fluid friction. Industrial & Engineering Chemistry 26(11), 1183–1187.
* Fofonoff, N.P. & Millard, R.C. (1983). Algorithms for computation of fundamental properties of
  seawater. UNESCO Technical Papers in Marine Science 44.
* Horjen, I. (2015). Offshore drilling rig ice accretion modeling including a surficial brine
  film. Cold Regions Science and Technology 119, 84–110.
* Incropera, F.P., DeWitt, D.P., Bergman, T.L. & Lavine, A.S. (2007). Fundamentals of Heat and
  Mass Transfer, 6th ed., Wiley: ch. 3 (conduction), §6.7 (the heat and mass transfer analogy),
  §7.2.3 (recovery factor), §10.3 (the boiling curve).
* ISO 12494:2017. Atmospheric icing of structures.
* ISO 19906:2019. Petroleum and natural gas industries — Arctic offshore structures.
* Kader, B.A. (1981). Temperature and concentration profiles in fully turbulent boundary layers.
  International Journal of Heat and Mass Transfer 24(9), 1541–1544.
* Kulyakhtin, A. & Tsarau, A. (2014). A time-dependent model of marine icing with application
  of computational fluid dynamics. Cold Regions Science and Technology 104–105, 33–44.
* Lozowski, E.P., Szilder, K. & Makkonen, L. (2000). Computer simulation of marine ice
  accretion. Philosophical Transactions of the Royal Society A 358, 2811–2845.
* Makkonen, L. (1984). Modeling of ice accretion on wires. Journal of Climate and Applied
  Meteorology 23, 929–938.
* Makkonen, L. (1987). Salinity and growth rate of ice formed by sea spray. Cold Regions Science
  and Technology 14, 163–171.
* Messinger, B.L. (1953). Equilibrium temperature of an unheated icing surface as a function of
  air speed. Journal of the Aeronautical Sciences 20(1), 29–42.
* Murphy, D.M. & Koop, T. (2005). Review of the vapour pressures of ice and supercooled water for
  atmospheric applications. Q. J. R. Meteorol. Soc. 131, 1539–1565.
* Myers, T.G. (2001). Extension to the Messinger model for aircraft icing. AIAA Journal 39(2),
  211–218.
* Nayar, K.G., Sharqawy, M.H., Banchik, L.D. & Lienhard V, J.H. (2016). Thermophysical
  properties of seawater: a review and new correlations that include pressure dependence.
  Desalination 390, 1–24.
* Schlichting, H. & Gersten, K. (2017). Boundary-Layer Theory, 9th ed., Springer, §10.4.
* Wagner, W. & Pruss, A. (1993). International equations for the saturation properties of
  ordinary water substance. J. Phys. Chem. Ref. Data 22, 783–787.
* Wright, W.B. (2008). User's Manual for LEWICE Version 3.2. NASA/CR-2008-214255.
* Zakrzewski, W.P. (1987). Splashing a ship with collision-generated spray. Cold Regions Science
  and Technology 14, 65–83.

Clean room: the equations come from the papers, textbooks and standards above; no code of other
CFD or icing programs was read or used.

## Validation cases

| Case | Reference | Compares |
|---|---|---|
| `film-heated-wall` (verified) | exact (conduction in series) | film and surface temperature and heat flux of a film on a heated wall under a cool gas |
| `film-evaporation-plate` | Chilton–Colburn analogy (Incropera et al. 2007) | the evaporation rate of a film on a plate into dry air |
| `film-icing-messinger` (verified) | Messinger 1953, Myers 2001 (exact balances; Myers's examples) | freezing fraction, surface temperature, rime/glaze change-over |
| `film-icing-cylinder` | Makkonen 1984; ISO 12494:2017 (values to digitise) | ice mass on a cylinder in an icing wind |
| `film-sea-spray-icing-vessel` | Kulyakhtin & Tsarau 2014; Zakrzewski 1987 (values to digitise) | sea spray ice on a vessel's deck and superstructure |

## Tests

* `cargo test -p fluidcraft-fv --lib film::heat_tests` (seconds with `--profile fast`): exact
  steady conduction of a heated-wall film, Chilton–Colburn evaporation and a film that dries,
  the Messinger fraction (glaze by hand; with evaporation and Myers's substrate, steady), rime
  ice = the water that landed, sea spray freezing lower and keeping its salt, melting, and
  checkpoints.
* `cargo test -p fluidcraft-fv --test film_heat`: the quick runs of the validation cases on a
  plate (exact series conduction, the Chilton–Colburn rate, the Messinger fraction and rime
  temperature by hand, Myers's example of rime that turns to glaze, sea spray below fresh water's
  freezing point keeping its salt).
* `cargo test -p fluidcraft-fv --test film_icing`: through the case contract, a heated floor's
  film warming the air (two-way), the film's vapour reaching the gas's H2O (water conserved),
  steady icing in a cold channel, and film runs without heat, evaporation or icing unchanged bit
  for bit.
* `cargo test -p fluidcraft-case film_heat` (the Messinger balance by hand, the sea-water
  relations, commands and checks).
