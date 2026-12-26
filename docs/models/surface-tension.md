<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Surface tension and contact angle

Status: **implemented, not validated yet.** The model holds the Laplace pressure of a drop at
rest within 3 %, but finer cells do not bring it closer: it settles 2.4 % low. On the smoke tests
below it lets a drop on a wall spread or bead up towards its contact angle, and raises a meniscus
in a slot; the other validation cases in this page have not been run. Treat results as
qualitative until they are.

## What it does

A free surface pulls itself together like a stretched skin, with a force per unit length σ,
the **surface tension coefficient** of the liquid against the gas (N/m). It makes drops and
bubbles round, holds a meniscus up at a wall and gives the pressure jump of Young and Laplace
across a curved surface: Δp = σ/R across a cylindrical surface of radius R (a drop on a 2D
mesh), 2σ/R across a sphere. Where the surface meets a wall it does so at the **contact angle**
θ of the wall, measured through the liquid: below 90° the liquid wets the wall (water on clean
glass, a few degrees), above 90° it does not (water on PTFE, about 110°); at 90° the surface
meets the wall square, as without any wall adhesion.

FluidCraft adds surface tension to the free-surface (volume-of-fluid, VOF) solver as a
continuum surface force (CSF) with balanced-force face fluxes, and the contact angle as a wall
condition on the surface's normal. Runs without surface tension are bit for bit what they were
before it existed.

Use it where surface tension is as strong as what drives the flow: drops, bubbles, capillary
rise, thin jets and sheets, small-scale sloshing, model tests where the scale is small enough
for it to matter. For ship waves and most hydraulic flows it hardly changes anything (see
[When it matters](#when-it-matters)).

STAR-CCM+ calls these the "Surface Tension Force" (a VOF phase interaction model) with a
"Contact Angle" on walls; Fluent the "Surface tension coefficient" (in the phase interaction,
continuum surface force model) with "Wall adhesion" and a contact angle on wall boundaries.

## Setting it up

Studio: **Physics → (your physics) → Phases**, with a free surface: tick *Surface tension*. The
coefficient is filled in for water and sea water under air (or under water vapour); for another
pair type it in, with a unit (`72.8 mN/m` or `0.0728`). The panel shows the capillary length it
gives. The contact angle is set on each wall: **Regions → (region) → (wall boundary) → Contact
angle** (empty or *90°*: no wall adhesion).

Command layer and MCP (`surface_tension.set`; `{}` takes the automatic coefficient, `null`
switches it off):

```json
{"physics": "Fluid", "surface_tension": {}}
{"physics": "Fluid", "surface_tension": {"coefficient": 0.03}}
{"physics": "Fluid", "surface_tension": null}
```

and on a wall boundary (`boundary.contact_angle`, degrees; `null` is 90°):

```json
{"region": "Tank", "name": "Glass", "angle": 30}
```

A physics with one fluid that gets surface tension becomes a free surface of its material under
*Air*. Gravity is not needed with surface tension (a drop in weightlessness). The automatic
coefficient is changed and handed back with `value.set` / `value.reset` on the node
`physics/<name>/surface_tension`, field `coefficient` (units are accepted: `"50 mN/m"`).

| Setting | Meaning | Default |
|---|---|---|
| Surface tension coefficient σ | force per length of the liquid against the gas, N/m | **auto**: the known value of the pair, else 0 (the case check asks for it) |
| Contact angle θ | per wall boundary, degrees through the liquid, 0° to 180° | 90° |

Built-in coefficients: water against air 0.0728 N/m at 20 °C (IAPWS R1-76(2014), after
Vargaftik, Volkov & Voljak 1983: 72.74 mN/m); sea water of 35 g/kg against air 0.0745 N/m at
15 °C (Nayar, Panchanathan, McKinley & Lienhard 2014). The case crate has both as functions of
temperature (`fluidcraft_case::surface_tension::{water_surface_tension,
sea_water_surface_tension}`) for materials at other temperatures. Water against its own vapour
takes water's value (the gas changes it by less than 0.1 %).

Rough static contact angles of water, as a start: clean glass a few degrees, acrylic (PMMA)
about 70°, metals anywhere from 50° to 90° depending on the finish and how clean they are,
paraffin wax and PTFE above 100°. The angle depends on the surface's chemistry, roughness and
cleanliness (de Gennes, Brochard-Wyart & Quéré 2004): a measured static angle of the actual
surface is better than any table.

## When it matters

Three dimensionless numbers say how strong surface tension is against what else drives the flow
(Clift, Grace & Weber 1978, ch. 1–2; de Gennes et al. 2004, ch. 1), at a size L of the flow and
its speed U:

| Number | Formula | Against |
|---|---|---|
| Weber number | We = ρ_l U² L / σ | inertia |
| Bond (Eötvös) number | Bo = Δρ g L² / σ | gravity |
| Capillary number | Ca = μ_l U / σ | viscous forces |

Below about 10 surface tension is as strong as what drives the flow and shapes it: leave it out
and drops, bubbles and menisci come out wrong. Above about 1000 it hardly changes the flow (a
ship's waves: L = 1 m and U = 1 m/s give We ≈ 14 000, Bo ≈ 130 000). The **capillary length**
√(σ/(Δρ g)), 2.7 mm for water under air, is the size below which surface tension beats gravity:
a meniscus at a wall is about this high. The advisor works these out from the part's smallest
size and the fastest inlet and says when surface tension is missing or does nothing
(`bp.surface_tension.needed`, `bp.surface_tension.negligible`).

## What a run gives

* Fields: **Interface curvature** (κ, 1/m, where the surface is) and **Surface tension force**
  (N/m³, the cell force the face forces add up to), besides the volume fraction, velocity and
  pressure.
* A line in the run's summary: `Surface tension: σ … N/m, contact angle 30° at …, capillary
  time-step limit … s, largest speed at the interface … m/s`, the walls named by their mesh
  patches (`contact angle 90° at every wall` without wall adhesion). The largest speed at the
  interface of a drop at rest is its **spurious current**, the error of the curvature as a
  speed.
* The automatic time step stays below the capillary limit of the smallest cells the surface
  crosses (below). A fixed time step above it is reported before the run
  (`vof.surface_tension.time_step`, with a fix that gives the time step back to FluidCraft).

## Equations

The continuum surface force of Brackbill, Kothe & Zemach (1992) turns the pressure jump σκ
across the surface into a force per unit volume where the volume fraction α changes:

    F = σ κ ∇α,   κ = −∇·n̂,   n̂ = ∇α̃ / |∇α̃|

with κ the curvature (1/m; a sphere of radius R has κ = 2/R, a cylinder 1/R) and n̂ the unit
normal into the liquid, from a smoothed volume fraction α̃ (the curvature of a sharp volume
fraction is noise).

At a wall the surface meets the solid at the contact angle θ (wall adhesion, Brackbill et al.
1992): the normal at the wall is

    n̂_wall = n_w cos θ + t_w sin θ

with n_w the unit normal of the wall pointing into it and t_w the unit vector along the wall,
normal to the contact line, pointing into the liquid. A symmetry plane takes 90°; open
boundaries take the normal of the cell next to them.

The force is explicit, so the time step must resolve the fastest capillary waves the cells
hold (Brackbill et al. 1992; Denner & van Wachem 2015):

    Δt < √(ρ_avg Δx³ / (2π σ)),   ρ_avg = (ρ_l + ρ_g)/2

about 1 ms for cells of 1 mm with water and air, 33 µs for cells of 0.1 mm: fine cells make
this the tightest limit of the run.

## How it is solved

In [`fv/src/vof/surface_tension.rs`](../../fv/src/vof/surface_tension.rs), once per time step
after the volume fraction has moved:

1. **Smoothing**: four passes in which every mesh point takes the mean of the volume fraction
   of the cells around it and every cell the mean of its points. On a uniform Cartesian mesh one
   pass is the binomial filter ¼(1, 2, 1) in each direction, so four passes are a nearly
   isotropic kernel of standard deviation √2 cells reaching four cells out: a discrete form of
   the kernel smoothing of Lafaurie et al. (1994) and Williams, Kothe & Puckett (1998). On a
   2D drop at rest with 5, 10 and 20 cells across the radius the Laplace jump comes out within
   2.5 % of σ/R with four passes, 4 % low with two.
2. **Normal and curvature**: the cell gradient of α̃ by Gauss's theorem, the face normal from the
   interpolated gradient, normalised there, and κ = −(1/V) Σ_f n̂_f·S_f; at walls the face takes
   cos θ |S_f| (the tangential part of the wall normal does not cross the face).
3. **Curvature averaging**: two passes of averaging over each cell and its face neighbours,
   weighted by |∇α̃|, so the cells at the surface take the curvature of the band around it
   rather than the noise at its edges.
4. **Balanced force** (Francois et al. 2006): the force goes into the momentum equation the way
   the pressure gradient does, on every face as σ κ_f (α_N − α_P) |S_f|²/(d·S_f) with κ_f the
   linear interpolate of the cell curvatures, through the same face difference as the pressure
   Laplacian. A drop at rest then holds the Laplace jump in pressure, and what remains of the
   spurious currents comes from the error of κ alone, not from a mismatch between the discrete
   force and the discrete pressure gradient.

The contact angle acts only where the fluid that wets the wall (the liquid below 90°, the gas
above) fills more than half of the wall cells by the smoothed volume fraction, and on the few
wall cells beyond, over which the curvature at the contact line is averaged; the other wall
cells take 90°. Acting all along the wall, its pull drew a film of the wetting fluid ahead of
the contact line out of the little of it the advection smears into the wall cells (in a slot
2 mm wide with walls at 30° a film crept 2 mm up the walls in 4 ms); kept to the wetted part,
the meniscus rings about its static depth, alike on 10 and 20 cells across the half slot. On a
no-slip wall the contact line moves at all only through the slip of about one cell the
discretisation gives it (Renardy, Renardy & Li 2001), so how fast it moves depends on the
mesh.

## Checks and advice

Case checks (block a run when they are errors):

| Rule | Severity | When |
|---|---|---|
| `surface_tension.invalid` | error | a coefficient below zero or not a number |
| `surface_tension.one_fluid` | error | a physics with one fluid (fix: the material under Air) |
| `surface_tension.unknown` | error | the pair's coefficient is not known and none is set (fix: water against air's 0.0728 N/m) |
| `surface_tension.multiphase` | error | surface tension together with more fluids (fix: switch it off) |
| `boundary.contact_angle_invalid` | error | an angle outside 0° to 180° (fix: 90°) |
| `boundary.contact_angle_kind` | warning | a contact angle on a boundary that is not a wall; it is ignored (fix: remove it) |
| `boundary.contact_angle_unused` | warning | a contact angle on a physics without surface tension; it is ignored (fix: switch surface tension on) |
| `vof.surface_tension.time_step` | warning | the solver's own pre-run check: a fixed time step above the capillary limit of the cells at the surface (fix: the automatic time step) |

Advisor rules (best practice; never block a run):

| Rule | Says | Source |
|---|---|---|
| `bp.surface_tension.needed` | surface tension is off, but the Weber and Bond numbers at the part's smallest size are below 10 (fix: switch it on) | Clift, Grace & Weber 1978; de Gennes et al. 2004 |
| `bp.surface_tension.negligible` | surface tension is on, but both numbers are above 1000: it does nothing but limit the time step (fix: switch it off) | Clift et al. 1978; Brackbill et al. 1992 |
| `bp.surface_tension.cells` | fewer than 10 cells across the smallest radius it shapes (the capillary length or half the part's smallest size), where the cells at the surface are known before meshing | Williams, Kothe & Puckett 1998; Francois et al. 2006 |
| `bp.surface_tension.time_step` | a fixed time step above the capillary limit of the cells at the surface (fix: the automatic time step) | Brackbill et al. 1992; Denner & van Wachem 2015 |

Mesh advice: give a drop, a bubble or a meniscus 10 to 20 cells across its radius (the Laplace
jump is within a few per cent from about 10), and keep the cells near the surface uniform; the
smoothing reaches four cells out, so a surface closer than that to a wall or to another surface
feels it.

## Validation

Cases (`not-validated` but the first; the quick tier runs the smoke tests below):

* [`vof-laplace-droplet`](../../validation/vof-laplace-droplet/README.md) (`partial`) — a drop at
  rest, Δp = σ/R in 2D (2σ/R in 3D), and the spurious currents (Brackbill et al. 1992; Francois
  et al. 2006). On 5, 10, 20 and 40 cells across the radius the jump is 1.5 % high, then 1.4, 2.2
  and 2.4 % low.
* [`vof-rising-bubble-hysing`](../../validation/vof-rising-bubble-hysing/README.md) — the
  rising bubble benchmark of Hysing et al. (2009), test cases 1 and 2: centre of mass, rise
  velocity, circularity.
* [`vof-capillary-rise`](../../validation/vof-capillary-rise/README.md) — the height of a
  column of water between two wetted plates against Jurin's law.
* [`vof-oscillating-droplet`](../../validation/vof-oscillating-droplet/README.md) — the period
  of a drop's shape oscillation against Lamb's (1932) frequency.

Smoke tests (`cargo test -p fluidcraft-fv --profile fast --test vof_surface_tension`, about
6 s):

* `a_droplet_at_rest_holds_the_laplace_pressure` — σ = 1 N/m, R = 0.25 m on 10 cells across the
  radius, equal densities and a ratio of 1000: Δp = 3.94 Pa against σ/R = 4 Pa, the curvature
  within 3 %, capillary number of the spurious currents below 2·10⁻³.
* `a_drop_on_a_wall_at_60_degrees_spreads`, `a_drop_on_a_wall_at_120_degrees_beads_up` — a
  half drop on the floor moves towards the height of the cap of its contact angle.
* `a_bubble_of_hysing_s_first_test_case_rises` — Hysing's test case 1 on a coarse mesh: the
  bubble rises at about 0.1 m/s, its area kept.
* `a_meniscus_climbs_a_wetted_wall_in_a_case` — built from a case: σ from the materials,
  30° walls in a slot 2 mm wide, the automatic time step under the capillary limit, the
  meniscus 0.3 to 1.2 mm deep, no film creeping up the walls, the volume kept, the fields and
  the summary line.
* `the_preflight_warns_of_a_time_step_above_the_capillary_limit`.

`cargo test -p fluidcraft-fv --test vof_unchanged` holds a free-surface run without surface
tension and zones bit for bit to what it gave before either existed. Case contract:
`cargo test -p fluidcraft-case --lib surface_tension`; advisor:
`cargo test -p fluidcraft-advisor --lib surface_tension`; commands and advice:
`cargo test -p fluidcraft-api --test advice surface_tension`.

## Limitations

* One static contact angle per wall: no hysteresis between advancing and receding angles and
  no dynamic angle that depends on the contact line's speed. How fast a contact line moves on a
  no-slip wall depends on the mesh (above).
* Two fluids only: with more fluids every pair would need its own coefficient, so surface
  tension is refused together with more fluids.
* The curvature comes from a smoothed volume fraction (CSF), not from reconstructed heights:
  expect a few per cent on κ at 10 cells across a radius, worse below; spurious currents do not
  vanish entirely.
* Explicit in time: the capillary time-step limit holds, and on fine cells it can be the
  tightest limit of the run.
* σ is constant: no Marangoni stresses (σ changing with temperature or surfactants along the
  surface).
* Not tested on moving or overset meshes.

## Sources (clean room: papers, textbooks and data only)

* J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface tension*,
  J. Comput. Phys. 100 (1992) 335–354.
* B. Lafaurie, C. Nardone, R. Scardovelli, S. Zaleski, G. Zanetti, *Modelling merging and
  fragmentation in multiphase flows with SURFER*, J. Comput. Phys. 113 (1994) 134–147.
* M. W. Williams, D. B. Kothe, E. G. Puckett, *Accuracy and convergence of continuum surface
  tension models*, in W. Shyy, R. Narayanan (eds.), Fluid Dynamics at Interfaces, Cambridge
  University Press (1998) 294–305.
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian, M. W. Williams, *A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework*, J. Comput. Phys. 213 (2006) 141–173.
* M. Renardy, Y. Renardy, J. Li, *Numerical simulation of moving contact line problems using a
  volume-of-fluid method*, J. Comput. Phys. 171 (2001) 243–263.
* F. Denner, B. G. M. van Wachem, *Numerical time-step restrictions as a result of capillary
  waves*, J. Comput. Phys. 285 (2015) 24–40.
* S. Hysing, S. Turek, D. Kuzmin, N. Parolini, E. Burman, S. Ganesan, L. Tobiska, *Quantitative
  benchmark computations of two-dimensional bubble dynamics*, Int. J. Numer. Methods Fluids 60
  (2009) 1259–1288.
* R. Clift, J. R. Grace, M. E. Weber, *Bubbles, Drops, and Particles*, Academic Press, 1978.
* P.-G. de Gennes, F. Brochard-Wyart, D. Quéré, *Capillarity and Wetting Phenomena: Drops,
  Bubbles, Pearls, Waves*, Springer, 2004.
* H. Lamb, *Hydrodynamics*, 6th ed., Cambridge University Press, 1932 (the oscillations of a
  liquid globe under capillarity, after Lord Rayleigh, *On the capillary phenomena of jets*,
  Proc. R. Soc. Lond. 29 (1879) 71–97).
* J. Jurin, *An account of some experiments shown before the Royal Society; with an enquiry into
  the cause of the ascent and suspension of water in capillary tubes*, Phil. Trans. R. Soc. 30
  (1718) 739–747.
* IAPWS R1-76(2014), *Revised Release on Surface Tension of Ordinary Water Substance*; N. B.
  Vargaftik, B. N. Volkov, L. D. Voljak, *International tables of the surface tension of water*,
  J. Phys. Chem. Ref. Data 12 (1983) 817–820.
* K. G. Nayar, D. Panchanathan, G. H. McKinley, J. H. Lienhard V, *Surface tension of seawater*,
  J. Phys. Chem. Ref. Data 43 (2014) 043103.
* Simcenter STAR-CCM+ and Ansys Fluent user documentation (the names of the settings only).
