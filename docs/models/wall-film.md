<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Liquid films on walls

Status: **verified against exact solutions, not validated yet.** On the tests below the film settles at
Nusselt's thickness and surface velocity down an inclined wall and at the Couette film under a
constant gas shear (both within 10⁻⁵), spreads as Huppert's (1982) gravity current (height
within 3 %, front within three cells), drains as Jeffreys's (1930) film at first order, and
conserves its liquid to round-off; sprayed droplets hand the film exactly their mass. The cases
against measurements in this page have not been run. Treat results as qualitative until they are.

## What it does

A thin layer of liquid on chosen walls: rain or condensate running down a facade, the liquid
of a spray that hits a plate or a port wall, a falling film in a column, water driven along a
windscreen by the air. The film has its thickness h and a mean velocity along the wall. Gravity
along the wall and the gas's shear on its surface drive it; the wall's friction holds it back;
the slope of its surface (its own weight across it, and the gas's pressure) spreads it. It
comes in over the edges the film walls share with a boundary the liquid is fed at, and from
droplets that hit it, and it leaves where the film walls end at an open boundary. A wall where
it has no liquid is dry, and the film spreads onto it at its front.

The film is solved on its own surface mesh, made of the film walls' boundary faces; the gas
flow is solved as before. The gas gives the film its wall shear and pressure; the film does
not change the gas flow (its thickness is not taken out of the cells, and the gas sees a wall).

Runs without a film are bit for bit what they were before the model existed.

The film's heat exchange with its wall and the gas, its evaporation and its freezing into ice
(rime, glaze and sea spray icing) are switched on separately: see
[Heat, evaporation and icing of liquid films](film-icing.md).

| | FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|---|
| The model | Liquid film | Fluid Film | Eulerian Wall Film (EWF) |
| Film walls | *Liquid film* ticked on a wall | Fluid film shell region on the wall boundaries | Wall film on the wall zones |
| Thickness | Film thickness | Fluid Film Thickness | Wall Film Height |
| Fed at an edge | Liquid fed into the film here | Fluid film inflow at a film edge | Wall film inflow |
| Droplets that hit it | particle wall condition *Film* | impingement into the fluid film | DPM wall-film boundary condition |
| Impingement regimes | Bai–Gosman | Bai–Gosman (among others) | Stanton–Rutland, Kuhnke |
| Own time step | Film Courant number | fluid film sub-stepping | wall film sub-time steps |

## Setting it up

Studio:

* **Regions → (region) → (wall) → Liquid film**: tick it on each no-slip wall the film runs on.
  The first tick gives the physics a water film. *Film thickness at the start* wets the wall
  from the start (0: dry).
* On a boundary beside a film wall (an inlet above it, a feeder wall, an outlet):
  *Liquid fed into the film here*, kg/s, comes in over the edges the two share, spread by edge
  length.
* **Physics → (your physics) → Liquid film**: the walls and feeds, the liquid's density,
  viscosity and surface tension (with heat: its temperature and boiling point), the *Film
  Courant number* and, in a steady run, the *Most steps to settle a steady film*.
* Droplets: on a film wall the particle wall condition is *Film* unless set otherwise
  (**Regions → (wall) → Particles**). **Physics → Particles → Impingement regimes
  (Bai-Gosman)** lets droplets stick, rebound, spread or splash instead of all joining.

Command layer and MCP (`film_set`, `boundary_film`):

```json
{"command": "boundary.film", "region": "Box", "name": "Plate", "film": {}}
{"command": "boundary.film", "region": "Box", "name": "Plate", "film": {"initial_thickness": 1e-4}}
{"command": "boundary.film", "region": "Box", "name": "Plate", "film": null}
{"command": "film.set", "physics": "Air", "film": {"walls": [{"boundary": "Plate"}],
  "feeds": [{"boundary": "Feeder", "mass_flow": 0.002}], "courant": 0.5}}
{"command": "film.set", "physics": "Air", "film": null}
{"command": "boundary.particles", "region": "Box", "name": "Plate", "particles": {"type": "film"}}
{"command": "particles.set", "physics": "Air", "particles": {"impingement": {"model": "bai_gosman"}}}
```

| Setting | Meaning | Default |
|---|---|---|
| `liquid` | viscosity, surface tension, specific heat, starting temperature, boiling point | water at 20 °C |
| `density` | of the liquid, kg/m³ | 998.2 |
| `walls[].boundary` | a no-slip wall the film runs on | – |
| `walls[].initial_thickness` | film at the start, m | 0 (dry) |
| `feeds[]` | `{boundary, mass_flow}`: liquid fed in over the film's edges with `boundary`, kg/s | none |
| `courant` | Courant number of the film's own steps | 0 → 0.5 |
| `settle_steps` | steady runs: most film steps to settle the film | 0 → 200 000 |
| `particles.impingement` | `{model: bai_gosman}`: the impingement regimes | off (all droplets join) |

An edge of the film walls that no other film wall shares is closed where it meets a symmetry
plane, a slip wall or the front and back of a 2D mesh, and open elsewhere: the film leaves
there, and liquid fed in at that boundary comes in there.

## What a run gives

* Fields on the film walls (and in the cells next to them, so scenes colour the walls with
  them): **Film thickness** (m), **Film velocity** (m/s, the mean over the thickness), **Film
  mass per area** (kg/m²), **Film deposition rate** (kg/(m²·s), what the droplets bring) and,
  with heat, **Film temperature** (K); with the film's heat, evaporation or icing on, also the
  fields of [film-icing.md](film-icing.md) (surface temperature, evaporation rate, ice).
* Run notes: per wall `liquid film on Plate: … kg, … % of … m² wet, mean thickness … µm, largest
  … µm`, then `liquid films: … kg now; deposited by droplets …, fed at edges …; left at the
  edges: Drain …` (kg in a transient run, kg/s of the settled film in a steady one, with the
  film steps it took to settle). With particles, the fates add `… % into liquid films` and,
  with the regimes, the impacts per regime and the mass splashed off.
* Checkpoints keep the film, so a run continues exactly.
* A transient run steps the film with each time step of the flow. A steady run settles it at the
  end, under the final flow and the droplets' steady deposition rates, by stepping it until its
  liquid no longer changes (relative change per step below 10⁻⁶ of what passes through it).

## Equations

The film is thin: its thickness is much smaller than the lengths it changes over, and the
lubrication approximation holds (Oron, Davis & Bankoff 1997, Rev. Mod. Phys. 69, 931–980,
§II). Across the film the velocity u(y) balances the wall's friction, the gas's shear τ on its
surface and the driving force per volume G along the wall:

    μ ∂²u/∂y² = −G,   u(0) = 0,   μ ∂u/∂y(h) = τ      →   u(y) = (τ/μ) y + (G/μ)(h y − y²/2)
    G = ρ g_t − ∇_s p,   p = p_gas − ρ (g·n) h

(g_t gravity along the wall, n the wall's normal into the gas, ∇_s the gradient along the
wall: the semi-parabolic profile). The liquid per width and time, with the droplets' momentum S
(force per area along the wall) spread over the film's depth:

    q = (h³/3μ) G + (h²/2μ) τ + (h²/3μ) S,        Ū = q/h,        u_s = (h/μ)(τ + h G/2 + S/2)
    ∂(ρh)/∂t + ∇_s·(ρ q) = ṁ″   (droplets, feeds)

This is the depth-averaged momentum balance of the Eulerian wall film (ANSYS Fluent Theory
Guide) and of O'Rourke & Amsden's spray film (1996, SAE 961961) without the film's inertia.
Exact solutions: a film falling down a plane at θ fed with q per width (Nusselt 1916),
h = (3 μ q/(ρ g sin θ))^⅓ and u_s = 3/2 Ū; a film under a constant shear (Couette),
h = (2 μ q/τ)^½, Ū = τ h/(2μ), u_s = τ h/μ.

**Impingement (Bai & Gosman 1995, SAE 950283).** A droplet's Weber number across the wall
We = ρ_l v_n² d/σ, its Laplace number La = ρ_l σ d/μ_l² and whether the wall is wet (film at
least 1 µm thick) give its regime:

| Wall | Regime | We | Outcome |
|---|---|---|---|
| wet | stick | < 2 | joins the film |
| wet | rebound | 2 to 20 | bounces off: e_n = 0.993 − 1.76 θ + 1.56 θ² − 0.49 θ³ across the wall (θ the angle from the wall), 5/7 along it |
| wet | spread | 20 to 1320 La^−0.183 | joins the film |
| wet | splash | above | r_m = 0.2 + 0.9 ξ of its mass leaves as N_s = 5 (We/We_c − 1) droplets (at least one) |
| dry | adhesion | < 2630 La^−0.183 | joins the film |
| dry | splash | above | r_m = 0.2 + 0.6 ξ of its mass leaves (ξ uniform in [0, 1]) |

## How it is solved

In [`fv/src/film`](../../fv/src/film):

1. **Surface mesh** (the finite-area method: Tuković & Jasak 2012). Each film wall face is a
   cell; an edge two film faces share is an inner edge, with the in-plane normals of both sides
   (a fold between two walls is crossed with the normal the two sides agree on). Other edges
   are rims, closed or open by the boundary beyond them.
2. **Fluxes.** At an edge the forces are frozen (gravity along the edge's normal, the pressure
   difference of the two cells over their distance, the mean shear) and the flux per width is a
   cubic of h, q(h) = h² (a h + b). Across the edge it is Godunov's flux of that function
   between the two thicknesses: the upwind cell's film one way, the extreme of q between them
   where the flow turns. A dry cell loses nothing, and the film spreads into dry neighbours at
   its front (an upwind mobility, which keeps the film positive: Zhornitskaya & Bertozzi 2000,
   SIAM J. Numer. Anal. 37, 523–555).
3. **Steps.** The film steps explicitly, sub-cycled within each time step of the flow, at the
   Courant number over the fastest kinematic wave dq/dh, the hydrostatic spreading and the
   liquid fed in (which fills a cell by at most its own film per step). A cell never loses more
   than it holds in a step (its outflows are scaled down if it would), so h ≥ 0; a film that
   drains dries to h = 0 exactly. Each cell keeps its liquid volume, which changes only by the
   volume crossing its edges: the liquid is conserved to round-off, and the budget (start, fed,
   deposited, left at each open edge) closes.
4. **Gas loads.** After every iteration of the flow the film takes the wall shear stress and
   the pressure on its faces.
5. **Droplets.** A parcel that reaches a film wall hands its mass, momentum along the wall and
   heat to the film face it hits (transient runs: at once; steady runs: as rates the film
   settles under). With the regimes, rebounding and splashed parcels go on through the flow.

## Checks and advice

Case checks:

| Rule | Severity | When |
|---|---|---|
| `film.settings` | error | a density, viscosity or surface tension that is not above 0, or a Courant number, starting thickness or fed mass flow below 0 (fix: a water film on the same walls) |
| `film.free_surface` | error | a film in a free-surface physics (fix: switch the film off) |
| `film.walls` | warning | the film is on, but on no wall |
| `film.no_gravity` | info | no gravity: only the gas's shear and the droplets move the film |
| `film.wall` | warning | a film wall that does not exist or is not a no-slip wall |
| `film.feed` | warning | liquid fed at a boundary that does not exist or is a film wall |
| `film.particles` | warning | droplets sent to a film (condition *Film*) on a wall without one |

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.film.solver` | the lattice Boltzmann or density-based solver leaves the film out (fix: the finite-volume method) | FluidCraft (set-up check) |
| `bp.film.hot_wall` | a film wall held above the liquid's boiling point: it would boil, droplets bounce off a vapour cushion; boiling is not modelled (fix without evaporation: let the film evaporate) | Bai, Rusche & Gosman 2002, Atomization and Sprays 12, 1–27; Incropera et al. 2007, §10.3 |
| `bp.film.splash` | droplets fast enough to splash (warning) or rebound (tip) at a wetted wall while the regimes are off (fix: the regimes on) | Bai & Gosman 1995, SAE 950283 |
| `bp.film.thickness` | after a run, a film thicker than a tenth of the cells next to its wall | Oron, Davis & Bankoff 1997; the Eulerian wall film of the Fluent Theory Guide; the 10 % margin is FluidCraft's |
| `bp.film.waves` | after a run, a film Reynolds number 4Γ/μ above 30 (wavy, tip) or 1800 (turbulent, warning) | Incropera, DeWitt, Bergman & Lavine 2007, §10.7–10.8 |

The checks and advice on the film's heat, evaporation and icing (`film.heat_*`,
`film.evaporation_*`, `film.icing_*`, `bp.film.icing_no_water`, `bp.film.ice_thickness`) are in
[film-icing.md](film-icing.md#checks-and-advice).

## Limitations

* The film does not act on the gas: its thickness is not taken out of the near-wall cells, and
  its surface moves under the gas as a wall at rest.
* No inertia in the film (lubrication theory): fast, thick films that would accelerate or form
  jumps are outside the model, and so are waves and turbulence in the film (the advisor says so
  above a film Reynolds number of 30 and 1800).
* No surface tension in the film itself: no capillary pressure, rivulets, contact angle or
  dry-patch formation (Meredith 2011's model has them); a film dries only where it drains.
* No separation of the film at sharp edges (Friedrich et al. 2008) and no stripping of the film
  by the gas: the film follows the walls round any corner.
* Heat: without *Film heat* (or evaporation or icing) the film's temperature is that of the
  liquid it is made of (fed liquid and droplets), mixed as it flows, and it exchanges no heat
  with the wall or the gas. With them, see the limitations in [film-icing.md](film-icing.md).
* Impingement: the splashed droplets leave with the rebound's velocity (Bai and Gosman's energy
  balance for their speeds and angles is not modelled), splashing takes no liquid from the film,
  and the walls are taken below the liquid's boiling point (the hot-wall regimes of Bai, Rusche
  & Gosman 2002 are not modelled).
* The pressure-based finite-volume solver only (also with conjugate heat transfer and FSI):
  not on the lattice Boltzmann or density-based solvers, and not with a free surface.
* A steady run settles the film once, at the end; a film that keeps changing (dripping, moving
  fronts) needs a transient run (the notes say so when it does not settle).

## Sources

* Bai, C. & Gosman, A.D. (1995). Development of methodology for spray impingement simulation.
  SAE Technical Paper 950283.
* Bai, C.X., Rusche, H. & Gosman, A.D. (2002). Modeling of gasoline spray impingement.
  Atomization and Sprays 12, 1–27.
* Huppert, H.E. (1982). The propagation of two-dimensional and axisymmetric viscous gravity
  currents over a rigid horizontal surface. J. Fluid Mech. 121, 43–58.
* Incropera, F.P., DeWitt, D.P., Bergman, T.L. & Lavine, A.S. (2007). Fundamentals of Heat and
  Mass Transfer, 6th ed., §10.3 (the boiling curve) and §10.7–10.8 (film condensation on a vertical plate).
* Jeffreys, H. (1930). The draining of a vertical plate. Proc. Camb. Phil. Soc. 26, 204–205.
* Meredith, K.V. et al. (2011). A numerical model for partially-wetted flow of thin liquid
  films. Computational Methods in Multiphase Flow VI, WIT Press (concepts only).
* Nusselt, W. (1916). Die Oberflächenkondensation des Wasserdampfes. VDI-Zeitschrift 60.
* O'Rourke, P.J. & Amsden, A.A. (1996). A particle numerical model for wall film dynamics in
  port-injected engines. SAE Technical Paper 961961.
* Oron, A., Davis, S.H. & Bankoff, S.G. (1997). Long-scale evolution of thin liquid films.
  Rev. Mod. Phys. 69, 931–980.
* Tuković, Ž. & Jasak, H. (2012). A moving mesh finite volume interface tracking method for
  surface tension dominated interfacial fluid flow. Computers & Fluids 55, 70–84.
* Zhornitskaya, L. & Bertozzi, A.L. (2000). Positivity-preserving numerical schemes for
  lubrication-type equations. SIAM J. Numer. Anal. 37, 523–555.
* ANSYS Fluent Theory Guide, "Eulerian Wall Films" (the depth-averaged film equations; concepts
  only).

## Validation cases

| Case | Reference | Compares |
|---|---|---|
| `film-falling-nusselt` (verified) | exact (Nusselt 1916) | film thickness and surface velocity down an inclined plate |
| `film-shear-driven` (verified) | exact (Couette film) | film thickness and velocities under a constant gas shear |
| `film-spray-impingement-plate` | measurement (values to digitise) | film thickness under a spray on a plate |
| `film-edge-separation` | Friedrich et al. 2008, J. Fluids Eng. 130 (values to digitise) | film flow at a sharp edge (separation is not modelled yet) |

The cases of the film's heat, evaporation and icing (`film-heated-wall`,
`film-evaporation-plate`, `film-icing-messinger`, `film-icing-cylinder`,
`film-sea-spray-icing-vessel`) are listed in [film-icing.md](film-icing.md#validation-cases).
