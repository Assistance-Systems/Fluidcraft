<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Wall roughness

A smooth wall has friction from the thin viscous layer next to it. Once the bumps of a surface
stick out of that layer they add drag of their own: paint on a full-size ship, rusty or cast
metal, concrete, the ground under a wind. FluidCraft describes a rough wall by one length:

* the **equivalent sand-grain height k_s**: the height of Nikuradse's tightly packed sand that
  gives the same friction once the flow is fully rough. STAR-CCM+: *Wall Surface
  Specification: Rough* with a *Roughness Height*; Fluent: *Wall Roughness* with a *Roughness
  Height* and a *Roughness Constant*.
* for the ground under a wind, its **aerodynamic roughness length z₀**: the height where the
  logarithmic wind profile reaches zero (*Roughness length* of STAR-CCM+'s atmospheric boundary
  layer).

| You have | Use |
|---|---|
| a smooth wall, or a model in a towing tank or wind tunnel | Smooth (the default) |
| a surface whose sand-grain height you know or can look up | Sand-grain height |
| a commercial pipe or a paint, compared with the Moody chart or Colebrook's formula | Sand-grain height, gradual (Colebrook) |
| the ground or sea under an atmospheric boundary layer | Roughness length z₀, the wind profile's own |

Roughness needs a turbulence model (RANS or DES) on the pressure-based finite-volume solver, or
walls that take the friction of the law of the wall on the
[lattice Boltzmann solver](#in-the-lattice-boltzmann-solver).

## How rough is rough

What matters is the **roughness Reynolds number** k_s⁺ = k_s u_τ/ν, the sand-grain height in
wall units:

* below 2.25 the grains hide in the viscous sublayer: **hydraulically smooth**, no effect;
* from 2.25 to 90: **transitionally rough**, friction rises with k_s⁺;
* above 90: **fully rough**, friction no longer depends on the viscosity.

So the same paint is smooth on a towing-tank model and rough on the ship. Runs write k_s⁺ on
every rough wall face (field *Roughness Reynolds number*) and say its range and regime when
they end.

## Typical values

Sand-grain heights of engineering surfaces (Moody 1944):

| Surface | k_s |
|---|---|
| drawn tubing, glass | 0.0015 mm |
| commercial steel, wrought iron | 0.045 mm |
| galvanised iron | 0.15 mm |
| cast iron | 0.26 mm |
| concrete | 0.3–3 mm |

Ship hulls (Schultz 2007, Table 2; AHR is the average hull roughness, Rt50, that the ITTC
method uses):

| Hull condition | AHR | k_s |
|---|---|---|
| hydraulically smooth | 0 | 0 |
| typical as-applied antifouling coating | 150 μm | 30 μm |
| deteriorated coating or light slime | 300 μm | 100 μm |
| heavy slime | 600 μm | 300 μm |
| small calcareous fouling or weed | 1000 μm | 1000 μm |
| medium calcareous fouling | 3000 μm | 3000 μm |
| heavy calcareous fouling | 10000 μm | 10000 μm |

Roughness lengths of the ground (Wieringa 1992; EN 1991-1-4): open sea 0.0002 m, open flat land
0.01–0.03 m, farmland with hedges 0.1 m, suburbs 0.5–1 m, city centres 1–2 m.

## How it works

Roughness shifts the logarithmic layer of the velocity profile down by the roughness function
ΔB(k_s⁺):

```text
u⁺ = ln(y⁺)/κ + B − ΔB(k_s⁺)
```

* **Sand-grain height**: Nikuradse's sand, in Cebeci & Bradshaw's (1977) fit: ΔB = 0 below
  k_s⁺ = 2.25, the fully rough ΔB = B − 8.5 + ln(k_s⁺)/κ above 90 (so u⁺ = ln(y/k_s)/κ + 8.5),
  and a smooth sine-weighted blend between.
* **Colebrook**: ΔB = ln(1 + C_s k_s⁺)/κ (Colebrook 1939), rough a little at any k_s⁺ like
  commercial pipes. The roughness constant C_s left empty is 0.26, which gives Nikuradse's
  fully rough limit. Fluent's *Roughness Constant* (0.5 by default there) belongs to its own
  wall function, with E = 9.793; do not copy it over unchanged.
* **Roughness length**: always fully rough, with the log layer ln(y/z₀)/κ: Richards & Hoxey's
  (1993) wind profile.

The solver writes the shifted law as the model's smooth law of a wall moved down by a
**virtual origin** y₀: u⁺ = U(y⁺ + y₀⁺) − U(y₀⁺) with U(y₀⁺) = ΔB. In the log layer this is
the law above; with ΔB = 0 it is the smooth law, bit for bit (a hydraulically smooth wall gives
exactly the smooth wall's result). Fully rough, y₀ → 0.031 k_s, the virtual wall distance of
the rough-wall extensions of Spalart–Allmaras (Aupoix & Spalart 2003) and of k-ω models (Knopp,
Eisfeld & Calvo 2009). For a roughness length over land, y₀ = z₀ and the whole profile
(u_τ/κ) ln((y + z₀)/z₀) holds at every cell height.

A rough face always takes its rough law, whatever the wall treatment, and the turbulence model
sees the wall at the virtual origin:

* **k-ω SST and k-ω**: ω, the production of k and the wall-law blending at d + y₀ (Knopp et
  al.'s idea; Wilcox's ω_w = u_τ² S_R/ν surface condition would need a mesh resolving the
  layer below k_s, which wall functions do not have).
* **Spalart–Allmaras**: the wall distance becomes d + y₀ (Aupoix & Spalart's d + d₀), the wall
  cell holds ν̃ = κ u_τ (d + y₀), the wall face ν̃ = κ u_τ y₀.
* **Realizable k-ε**: the wall-law production and ε, and the two-layer length scales, at
  d + y₀.

Wall shear stress, y+, forces and moments follow from the rough u_τ. **Heat** follows through
u_τ too (Kader's thermal law with the rough wall's larger u_τ); the thermal sublayer stays that
of a smooth wall, so rough walls raise heat transfer less than friction, as Dipprey & Sabersky
(1963) measured, but without a roughness Stanton-number correlation.

## The ground under a wind

A wind profile at the inlet holds downstream only over ground of the roughness it was made for:
over smoother ground the wind near the ground speeds up and its turbulence fades, over rougher
ground the opposite, so a building or platform meets another wind than the inlet's (Blocken,
Stathopoulos & Carmeliet 2007 call the empty domain that keeps it *horizontally homogeneous*).
Give the ground the wind's own **roughness length**: Studio's *Roughness length* choice starts
from it, and the advisor offers it as a fix.

In the **lattice Boltzmann solver** the ground under a wind (the −Z face of the tunnel) is a
mirror plane at the domain's z_min, and parts stand on it. The friction of the terrain and the
turbulence that feeds it cancel over the wind's own ground, so the solver has both of them or
neither:

* With [gusts](gusts.md) in the wind of the inlet, a ground with a roughness length holds the
  wind back as that land does, and the gusts bring the speed down again.
* Without gusts the ground takes no friction, whatever its z₀. The wind reaches the buildings as
  it came in: within some 3 % from the second cell up, and up to 15 % too strong in the lowest
  cell after 200 m on 5 m cells.

A **smooth no-slip** ground does slow the wind near the ground on the way (by about a quarter
at 10 m after 500 m on 4 m cells), so give it a roughness or make it a slip wall.

z₀ and k_s describe the same fully rough ground: with FluidCraft's law ln(y/z₀)/κ =
ln(y/k_s)/κ + 8.5, so **k_s = e^{8.5κ} z₀ ≈ 32.6 z₀** (≈ 30 z₀ with κ = 0.40, the textbook
rule). Codes whose wall functions read u⁺ = ln(E y⁺/(1 + C_s k_s⁺))/κ (Fluent, CFX) need
k_s = 9.793 z₀/C_s instead (Blocken et al. 2007), and a first cell centre above k_s; that
is where their well-known conflict between a fine mesh near the ground and a large k_s comes
from. FluidCraft takes z₀ itself and has neither restriction.

## In the lattice Boltzmann solver

The surfaces of parts and the walls of the domain feel their roughness where they take the
friction of the [law of the wall](lattice-wall-law.md): from a Reynolds number of 500 000 on with
the wall treatment *All y+* (the one a new case has), at any Reynolds number that the cells
cannot resolve with *Wall functions*, and never with *Low y+*. Where they do not, the advisor
says so and offers to switch, and the run tells it when it starts. The ground under a wind goes
by the rules above instead.

The law is the shifted one above on top of Reichardt's (1951) smooth law, with the same three
kinds of wall. Its speed is taken 2 to 3 cells out from the wall, so the cells need not be
larger than the roughness: hills with a z₀ of half a metre can have cells of two metres,
although their sand grains would be 16 m high.

A pipe with sand on its wall, a sixtieth of the radius high, is a
[validation case](../../validation/lbm-wall-law/README.md) against Nikuradse's (1933)
measurements: at the same push the mean speed is 1.5 % too low with the TRT collision and 4.1 %
with the cumulants, so the friction is 3 and 9 % too high. Along a smooth wall the fluid would go
63 % faster there.

## Ship hulls

Towing-tank models are smooth, and model-scale results (KCS, Tokyo 2015) are for smooth hulls.
The **ITTC 1978 performance prediction** adds the paint of the full-size ship afterwards, as the
roughness allowance (Townsin's formula, recommended by the 17th ITTC in 1984):

```text
ΔC_F = 0.044 [(AHR/L)^(1/3) − 10 Re^(−1/3)] + 0.000125,   AHR = 150 μm for a new ship
```

For the KCS at full scale (L = 230 m, 24 knots, Re = 2.4·10⁹) ΔC_F ≈ 0.18·10⁻³, about 13 % of
the smooth friction coefficient. A CFD hull either stays smooth and gets ΔC_F added, or carries
its roughness (k_s ≈ 30 μm for new paint; k_s⁺ ≈ 8 there, transitionally rough) and gets
nothing added: adding both counts the roughness twice. At model scale the same paint has
k_s⁺ ≈ 2 and changes nothing. The advisor says which applies.

## Setting it up in Studio

Select a no-slip wall boundary. *Wall roughness* offers *Smooth*, *Sand-grain height*,
*Sand-grain height, gradual (Colebrook)* and *Roughness length z₀ (ground under a wind)*;
below it the height in mm (or the length in m), Colebrook's *Roughness constant* (empty:
automatic), and a line of typical values. A new sand-grain height starts at 0.03 mm (new paint);
a new roughness length starts at the region's wind profile's z₀ (else 0.03 m, open land);
switching between them keeps the same fully rough friction (k_s ≈ 32.6 z₀). Hover a label for
the STAR-CCM+ and Fluent names.

## Commands and case file

```json
{"command": "boundary.roughness", "region": "Tunnel", "name": "Hull",
 "roughness": {"type": "sand_grain", "height": 3e-5}}

{"command": "boundary.roughness", "region": "Pipe", "name": "Wall",
 "roughness": {"type": "colebrook", "height": 4.5e-5, "constant": 0.26}}

{"command": "boundary.roughness", "region": "Site", "name": "Ground",
 "roughness": {"type": "roughness_length", "length": 0.1}}

{"command": "boundary.roughness", "region": "Tunnel", "name": "Hull", "roughness": null}
```

Heights and lengths are in metres. Only no-slip walls take a roughness. In the case file the
boundary gets one more line; files without it load as before, smooth:

```toml
[[setup.regions.boundaries]]
name = "Ground"
surfaces = ["domain/z-"]
type = "wall"
roughness = { type = "roughness_length", length = 0.1 }
```

## Results

* **Roughness Reynolds number** (k_s⁺) on every wall face: 0 on smooth walls, k_s u_τ/ν on
  rough ones (a roughness length shows its equivalent k_s ≈ 32.6 z₀).
* The run's end note gives the k_s⁺ range and median of the rough walls and their regime, and
  says when most rough faces stayed hydraulically smooth. Rough faces are left out of the wall
  y+ note: they take their rough law at any y+.
* Wall shear stress, y+, forces and heat flux include the roughness.

## Checks

| Rule | Severity | When |
|---|---|---|
| `boundary.roughness` | error | a sand-grain height, constant or roughness length that is not above zero |
| `boundary.roughness_kind` | warning | roughness on a slip wall or on a boundary that is not a wall (fix: remove it) |
| `boundary.roughness_unused` | warning | rough walls in a laminar physics or an LES, which ignore the roughness (fix on laminar: k-ω SST) |
| `bp.physics.roughness_solver` | advice | rough walls on the density-based, the free-surface or the two-fluid (Eulerian) solver, which take them as smooth, and on the lattice where its walls hold the fluid (fix there: the friction of the law of the wall, or the finite-volume method); on the lattice, [the ground under a wind](#the-ground-under-a-wind) without gusts is said to take no friction (fix: let [gusts](gusts.md) come in with the wind) |
| `bp.physics.gusts_solver` | advice | gusts in the wind of an inlet on the finite volumes, which have the swings of the wind in their turbulence model (fix: take the gusts off) |
| `bp.physics.roughness_low_y_plus` | advice | rough walls with the low-y+ treatment: a tip that it works and that cells at y+ ≈ 1 are finer than needed there; with the transition model a warning, as it has no roughness-induced transition (fix: k-ω SST). Sources: Knopp et al. (2009); Aupoix & Spalart (2003); Wilcox (2006) |
| `bp.mesh.roughness_first_cell` | advice (tip) | after a run, more than 10 % of the cells next to a sand-grain wall have their centre below k_s (fix on the ground under a wind: its roughness length). Sources: Blocken et al. (2007); Knopp et al. (2009) |
| `bp.boundary.ground_roughness` | advice | the ground under a wind is smooth, slip, or of another roughness than the profile's z₀ (fixes, one at a time: split the ground off the other sides, make it a no-slip wall, give it the wind's z₀; on lattice Boltzmann only a smooth no-slip ground). Sources: Richards & Hoxey (1993); Blocken et al. (2007); COST 732 |
| `bp.physics.hull_roughness` | advice (tip) | a slender part in water: smooth at a scale where new paint is felt (add ITTC ΔC_F, or fix: k_s = 30 μm), rough (do not add ΔC_F again), or rough but hydraulically smooth at model scale. Sources: ITTC 7.5-02-03-01.4 (Townsin's formula); Townsin et al. (1981); Schultz (2007) |

## Limitations

* Only the pressure-based finite-volume solver with a RANS model or DES takes roughness, and the
  lattice Boltzmann solver [where its walls take the friction of the law of the
  wall](#in-the-lattice-boltzmann-solver). The density-based solver and the free-surface (VOF)
  solver take rough walls as smooth, and so do laminar runs and LES on the finite volumes (their
  checks say so). Free-surface ship runs therefore need the ITTC allowance added afterwards.
* The transition model has no roughness-induced transition: rough walls get the turbulent
  rough law.
* DES shields its boundary layers with the wall distance, not the shifted one.
* Heat: no roughness correlation for the thermal sublayer (see above).
* Roughness is uniform over a boundary; split a boundary to give its parts different values.
* The sand-grain height of a real surface is an equivalent value from friction measurements;
  correlations from surface statistics are not built in.

## Validation

* Tests: `cargo test --profile fast -p fluidcraft-fv --test roughness` (a fully rough channel
  follows Nikuradse's law for k-ω SST, Spalart–Allmaras, k-ω and realizable k-ε, with friction
  within 20 % of Colebrook's at the hydraulic diameter; hydraulically smooth sand changes
  nothing, bit for bit; a wind over ground of its own roughness length keeps its profile within
  5 % under a slip wall 200 m up, over smooth ground it does not); `cargo test -p fluidcraft-case roughness`;
  `cargo test -p fluidcraft-advisor roughness`; `cargo test -p fluidcraft-api --test
  roughness` (the command, the advisor's fixes and a run).
* The lattice: `lbm-wall-law`, a pipe with sand on its wall against Nikuradse (1933).
* Verified: `fv-abl-homogeneity` (Richards & Hoxey 1993; Blocken et al. 2007). The wind of land with a
  roughness length of 0.1 m arrives after a kilometre of such land with its speed within 0.8 %, its
  turbulent energy within 8.4 % (a peak in the first cells at the ground, lower on finer cells) and its
  friction within 2.3 %, with k-ω SST and standard k-ε on 40 × 64 cells. The top of the domain must hold
  the wind at its own speed (an inlet with the same profile) or stand 500 m up.
* Not validated yet (set-ups and references recorded): `fv-rough-channel` (Nikuradse 1933;
  Colebrook 1939), `fv-rough-flat-plate` (Mills & Hang 1983), `kcs-hull-roughness` (ITTC 1978 allowance;
  Schultz 2007).

## Sources

* J. Nikuradse, "Strömungsgesetze in rauhen Rohren", VDI-Forschungsheft 361, 1933.
* C. F. Colebrook, "Turbulent flow in pipes, with particular reference to the transition region
  between the smooth and rough pipe laws", *Journal of the Institution of Civil Engineers*
  11(4), 133–156, 1939.
* L. F. Moody, "Friction factors for pipe flow", *Transactions of the ASME* 66, 671–684, 1944.
* T. Cebeci and P. Bradshaw, *Momentum Transfer in Boundary Layers*, Hemisphere, 1977.
* H. Schlichting and K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017 (ch. 17).
* B. Aupoix and P. R. Spalart, "Extensions of the Spalart–Allmaras turbulence model to account
  for wall roughness", *International Journal of Heat and Fluid Flow* 24(4), 454–462, 2003.
* T. Knopp, B. Eisfeld and J. B. Calvo, "A new extension for k-ω turbulence models to account
  for wall roughness", *International Journal of Heat and Fluid Flow* 30(1), 54–65, 2009.
* D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006 (surface
  roughness).
* P. J. Richards and R. P. Hoxey, "Appropriate boundary conditions for computational wind
  engineering models using the k-ε turbulence model", *Journal of Wind Engineering and
  Industrial Aerodynamics* 46–47, 145–153, 1993.
* B. Blocken, T. Stathopoulos and J. Carmeliet, "CFD simulation of the atmospheric boundary
  layer: wall function problems", *Atmospheric Environment* 41(2), 238–252, 2007.
* J. Franke, A. Hellsten, H. Schlünzen and B. Carissimo (eds.), *Best practice guideline for the
  CFD simulation of flows in the urban environment*, COST Action 732, 2007.
* J. Wieringa, "Updating the Davenport roughness classification", *Journal of Wind Engineering
  and Industrial Aerodynamics* 41(1–3), 357–368, 1992; EN 1991-1-4, Eurocode 1: Actions on
  structures, Wind actions.
* ITTC Recommended Procedure 7.5-02-03-01.4, *1978 ITTC Performance Prediction Method*
  (Townsin's roughness allowance, recommended by the 17th ITTC, 1984).
* R. L. Townsin, D. Byrne, T. E. Svensen and A. Milne, "Estimating the technical and economic
  penalties of hull and propeller roughness", *Transactions of SNAME* 89, 295–318, 1981.
* M. P. Schultz, "Effects of coating roughness and biofouling on ship resistance and powering",
  *Biofouling* 23(5), 331–341, 2007.
* A. F. Mills and X. Hang, "On the skin friction coefficient for a fully rough flat plate",
  *Journal of Fluids Engineering* 105(3), 364–365, 1983.
* D. F. Dipprey and R. H. Sabersky, "Heat and momentum transfer in smooth and rough tubes at
  various Prandtl numbers", *International Journal of Heat and Mass Transfer* 6, 329–353, 1963.
* Simcenter STAR-CCM+ documentation (wall surface specification, rough walls; atmospheric
  boundary layer) and ANSYS Fluent User's Guide (wall roughness): names of settings only.
