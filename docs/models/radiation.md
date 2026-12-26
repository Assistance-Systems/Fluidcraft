<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Thermal radiation

Heat also travels as infrared light: between surfaces that see each other, and through a gas
that absorbs and emits it. FluidCraft's finite-volume solver computes this radiation and adds it
to the temperature (the energy equation) of a physics with heat.

Radiation grows with the fourth power of the absolute temperature. Between two black surfaces it
carries about 6 W/(m²·K) per kelvin of difference at room temperature, as much as natural
convection in air, and more than 100 W/(m²·K) at 1000 K. Switch it on when walls are much hotter
or colder than the gas (furnaces, ovens, flames, hot exhausts, heaters), and in still or slow air
between surfaces at different temperatures (rooms, cavities, electronics boxes). The advisor
estimates radiation against convection for your case and says when it is needed
(`bp.radiation.needed`) or changes little (`bp.radiation.negligible`).

## Switching it on

**Studio:** Physics → *Heat and scalars* → tick *Radiation*. It starts as discrete ordinates
through a clear gas. Walls of a radiating physics get an *Emissivity*; inlets and outlets a
*Radiation temperature*.

**Commands and MCP** (MCP tools `radiation_set` and `boundary_radiation`):

```json
{"command": "radiation.set", "params": {"physics": "Air", "radiation": {
  "model": "discrete_ordinates", "order": 4, "absorption": 0.0, "scattering": 0.0,
  "refractive_index": 1.0, "every": 10}}}

{"command": "boundary.radiation", "params": {"region": "Room", "name": "Heater",
  "radiation": {"emissivity": 0.9}}}
```

`"radiation": null` switches it off. Radiation is part of heat: the physics needs heat
(`energy.set`) first. In the case file it is the `radiation` table of the physics' `energy`, and
of a boundary; old case files without it read as before (radiation off).

## Models

| Model | Use it for | Cost | Watch out for |
|---|---|---|---|
| **Discrete ordinates** (default) | Any gas, clear to thick; walls of any emissivity; shadows | One sweep of the mesh per direction: 24, 48 or 80 directions (order 4, 6, 8) in 3D, half in 2D | Streaks from few directions (*ray effect*), smearing on coarse cells (*false scattering*) |
| **P-1** | Optically thick gas: sooty flames, large furnaces, (κ + σ_s) L above about 1 | One diffusion equation, like heat conduction | Wrong wall fluxes in thin or clear gas: it needs a gas that absorbs or scatters |
| **Surface-to-surface** | A clear gas that neither absorbs nor emits: air in rooms, cavities, electronics | View factors by casting 512 rays from every wall face once at the start, then a cheap radiosity solve | Leaves the gas's absorption out |

Discrete ordinates use the level-symmetric S_N sets (Fiveland 1984) with a step scheme along each
direction, swept over the cells in upwind order, so any mesh works, polyhedral cells included.
Surface-to-surface casts cosine-weighted rays from every wall face to find what it sees; its view
factors are made to satisfy reciprocity and add up to one.

## Settings

| Setting | Meaning | Default |
|---|---|---|
| Absorption coefficient κ (1/m) | How strongly the gas absorbs and emits. Dry air ≈ 0; hot combustion gases roughly 0.1–1; sooty flames more | 0 |
| Scattering coefficient σ_s (1/m) | Particles (soot, dust, droplets), scattering equally in all directions | 0 |
| Refractive index n | 1 for gases; the medium emits n² σ T⁴ | 1 |
| Order | Directions of discrete ordinates: 4, 6 or 8 | 4 |
| Solve radiation every | Outer iterations between radiation solves; a transient run also solves at every time step | P-1: 1, others: 10 |

The optical thickness (κ + σ_s) L, with L the size of the domain (for an enclosure the mean beam
length 3.6 V/A), tells thin from thick: below about 0.1 the gas is practically clear, above about
1 radiation diffuses through it.

## Boundaries

* **Walls** are gray and diffuse. *Emissivity*: 0 to 1, the share of black-body radiation the
  surface emits and of the radiation it receives that it absorbs (it reflects the rest). Without
  one a wall is **black (1)**. Paint, brick, oxidised steel and most non-metals: 0.8–0.95;
  polished metals: 0.03–0.2. The advisor flags hot walls left black
  (`bp.radiation.emissivity_missing`).
* A wall **held at a temperature** emits at it; the radiation it gives the fluid is added to the
  conducted heat in *Wall heat flux*.
* A wall with a **heat flux, or adiabatic** (insulated): the given heat is what it puts into the
  fluid by conduction and radiation together. Its temperature settles where both balance, so an
  insulated wall in a radiating enclosure warms or cools until it re-radiates what it takes by
  conduction (and the other way round). *Wall temperature* shows it.
* **Inlets and outlets** open onto black surroundings at the *Radiation temperature*: by default
  the boundary's own temperature, else the fluid's starting temperature.
* **Symmetry planes** mirror radiation; the front and back of a 2D mesh carry none. For
  discrete ordinates a symmetry plane must be flat and normal to x, y or z, so that the mirror
  image of every direction is in the set.

## Results

| Field | Where | Meaning |
|---|---|---|
| Incident radiation G (W/m²) | cells (not surface-to-surface) | All radiation arriving at a point; 4 σ T⁴ in a gas at one temperature |
| Radiative heat source (W/m³) | cells (not surface-to-surface) | κ (G − 4 n² σ T⁴): heat the gas gains from radiation |
| Radiative heat flux (W/m²) | walls, inlets, outlets | Heat a boundary gives the fluid by radiation |
| Wall heat flux (W/m²) | walls | Conduction plus radiation |

## How it is coupled

The temperature equation gains, divided by ρ c_p, the absorbed minus the emitted radiation of the
gas, κ G − 4 κ n² σ T⁴, with the emission implicit (linearised around the current temperature),
and at walls that balance their heat, the radiation they send into the fluid instead of
conducting it, linearised in the wall cell's temperature too. The radiation itself is solved
every few outer iterations (*Solve radiation every*) and at the start of each time step, from the
latest temperatures. Restart files keep the radiation's state, so a restart continues exactly.

## Limitations

* Gray radiation only: one absorption coefficient for all wavelengths (no band or
  weighted-sum-of-gray-gases model yet), isotropic scattering, diffuse gray walls.
* The pressure-based finite-volume solver only: not the density-based solver (the case check
  `radiation.density_based` says so), not the lattice Boltzmann method, not overset meshes.
* No solar load, no semi-transparent walls, no radiation inside solids.
* Surface-to-surface treats the gas as clear. Its view factors are counted from rays (512 per
  wall face): between two single faces that see little of each other they are approximate,
  while reciprocity and the sum over each face hold exactly. The start-up time grows with the
  number of wall faces.
* Discrete ordinates' step scheme is first order: refine the mesh where shadows and wall fluxes
  matter. Their symmetry planes must be normal to x, y or z.

## Validation

* `fv-radiation-slab` (verified): an isothermal gray slab against its exact wall flux, σT⁴
  (1 − 2E₃(τ)), S8 within 2 % on 40 cells; and radiative equilibrium between two plates (Heaslet &
  Warming 1965), where the error halves with the cells and S8 ends within 1 % on 320. Give a cell
  an optical thickness well under 0.1: on 40 cells the flux at τ = 5 is 7 % high.
* `fv-radiation-cube`: a cube of hot gas in cold black walls (Fiveland 1984; Kim & Huh 2000);
  symmetry and energy balance now, the published centreline flux to be compared.
* `fv-radiation-cavity` (validated): natural convection with surface radiation in an air-filled
  square cavity (Wang, Xin & Le Quéré 2006) at Ra = 10⁴ to 10⁶ and emissivities of 0, 0.2 and 0.8.
  The hot wall's convective and radiative Nusselt numbers are within 0.4 % of the benchmark from
  64 × 64 cells on, clustered towards the walls.

## Words in other codes

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Discrete ordinates | Participating Media Radiation (DOM) | Discrete Ordinates (DO) |
| P-1 | Participating Media Radiation (Spherical Harmonics) | P1 |
| Surface-to-surface | Surface-to-Surface Radiation | Surface to Surface (S2S) |
| Emissivity | Emissivity | Internal Emissivity |
| Radiation temperature | Radiation Temperature | External Black Body Temperature |
| Solve radiation every | | Flow Iterations per Radiation Iteration |

## Sources

* Modest, M. F. (2013), *Radiative Heat Transfer*, 3rd ed., Academic Press: the radiative
  transfer equation, the P_N (spherical harmonics) approximation with Marshak's boundary
  condition, the discrete ordinates method, view factors and radiosity, exact one-dimensional
  solutions.
* Siegel, R. & Howell, J. R., *Thermal Radiation Heat Transfer*: the same, and the differential
  approximation.
* Fiveland, W. A. (1984), J. Heat Transfer 106(4), 699–706: discrete ordinates in rectangular
  enclosures, level-symmetric sets.
* Chai, J. C., Lee, H. S. & Patankar, S. V. (1993), *Ray effect and false scattering in the
  discrete ordinates method*, Numer. Heat Transfer B 24(4), 373–389.
* Patankar, S. V. (1980), *Numerical Heat Transfer and Fluid Flow*: linearised sources.
* Incropera, F. P. & DeWitt, D. P., *Fundamentals of Heat and Mass Transfer*: the radiation heat
  transfer coefficient, emissivities of surfaces, natural (Churchill & Chu 1975) and forced
  convection correlations used by the advisor.
* Heaslet & Warming (1965), Int. J. Heat Mass Transfer 8(7), 979–994; Kim & Huh (2000), Int. J.
  Heat Mass Transfer 43, 1233–1242; Wang, Xin & Le Quéré (2006), C. R. Mécanique 334, 48–57.
