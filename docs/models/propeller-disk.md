<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Propeller disks and fans

A **propeller disk** is a propeller without its blades: its thrust and torque push and swirl
the fluid in a disk-shaped zone where the propeller turns. A **fan** does the same for a fan in
a duct, pushing with the pressure rise of its fan curve. Neither needs a mesh of the blades or a
moving mesh, so they are the usual way to put a propeller behind a hull (self-propulsion), to
study a slipstream, or to drive the flow through a duct.

| FluidCraft | STAR-CCM+ | Fluent |
|---|---|---|
| Propeller disk | Virtual disk (body force propeller method) | Fan zone / momentum source (actuator disk) |
| Fan | Fan interface / fan momentum source | Fan boundary / 3D fan zone |
| Open-water curve | Propeller performance table | Fan curve (as a pressure jump) |
| Propeller disk on its blade elements | Virtual disk, Blade Element Method | Virtual Blade Model (VBM) |

Both run in the pressure-based finite-volume solver, in single-phase and in free-surface (VOF)
runs (see [In a free-surface run](#in-a-free-surface-run)). The lattice Boltzmann solver has them too,
on the processor and the graphics card, except a disk on its blade elements: see
[zones in the lattice Boltzmann solver](lattice-zones.md). The density-based solver does not model them
yet.

## Setting one up

In Studio, right-click the region and pick **New zone > Propeller disk** or **New zone > Fan**,
then set the zone in its properties. Agents use the same commands (`zone.add`, `zone.set`):

```json
{"command": "zone.add", "region": "Sea", "zone": {
  "name": "Propeller",
  "shape": {"type": "cylinder", "centre": [0.0, 0.0, -0.2], "axis": [-1.0, 0.0, 0.0], "radius": 0.125, "length": 0.025},
  "model": {"type": "actuator_disk", "mode": "open_water", "rpm": 570.0,
            "open_water": [{"j": 0.1, "kt": 0.482, "kq": 0.0678}, {"j": 0.8, "kt": 0.137, "kq": 0.0247}],
            "rotation": "clockwise", "distribution": "optimum", "hub_radius": 0.0225}}}
```

The zone must be a **cylinder**: its axis is the direction the disk pushes the fluid (aft for a
ship propeller), its radius the propeller's, its length the disk's thickness (about the
propeller's axial extent). Cells whose centres lie inside it, outside the hub, carry the force.

## Propeller disk settings

| Setting | What it is | Default |
|---|---|---|
| Thrust from (`mode`) | **Thrust and torque given**, **Open-water curve and rotation rate**, or **Blade elements (sections and polars)** (below) | given |
| Thrust (`thrust`), N | The force along the axis (given mode). Negative: a braking disk (turbine, screen) | (required) |
| Torque (`torque`), N·m | The torque about the axis, in the sense of the rotation (given mode) | 0 |
| Rotation seen from behind (`rotation`) | Clockwise (a right-handed ship propeller) or anticlockwise, seen from behind the propeller looking the way it pushes the water | anticlockwise |
| Load across the radius (`distribution`) | **Uniform** (momentum theory) or **Propeller (Hough–Ordway optimum)** | uniform |
| Hub radius (`hub_radius`), m | No force inside it | 0 |
| Rotation rate (`rpm`) | Needed on the open-water curve; with a given thrust it gives J, KT, KQ and the power | 0 |
| Open-water curve (`open_water`) | Rows of J, KT, KQ (at least two, J increasing) | empty |
| Advance speed measured (`inflow`) | **At the disk, less its own induced speed** or **On a plane upstream** | at the disk |
| Plane upstream of the disk (`upstream_diameters`), D | Distance of that plane, in diameters | 1 |
| Blades (`blades`) | The blades whose sections give the thrust and torque (blade-element mode, below) | none |

Old cases with only `thrust`, `torque` and `hub_radius` load unchanged (given mode,
anticlockwise, uniform).

**The force.** The disk spreads its thrust T and torque Q over its cells so that their sums are
T and Q exactly, whatever the mesh:
f = T φ_x(r)/Σ φ_x V · a + s Q φ_θ(r)/Σ φ_θ r V · e_θ, with s = +1 anticlockwise, −1 clockwise.
**Uniform**: the same force per unit volume between hub and tip. **Propeller (Hough–Ordway)**:
φ_x = r*√(1 − r*), φ_θ = φ_x/r' with r* = (r' − r'_h)/(1 − r'_h), r' = r/R: zero at hub and tip,
largest at two thirds of the blade (Hough & Ordway 1965, as used by Stern et al. 1988).

**The open-water curve.** At the advance ratio J = V_A/(nD) (n revolutions per second, D the
zone's diameter) the curve gives KT and KQ, linearly between its rows, and the disk pushes with
T = ρ n² D⁴ KT and Q = ρ n² D⁵ KQ, updated every outer iteration. Beyond the curve's rows KT and
KQ stay at the end values and the run says so. In Studio the curve is a table: **+ Row** adds a
row, ✕ deletes one, rows keep in order of J. Tables often give 10 KQ: type KQ itself. The
**KP505 (KCS)** button fills in the KP505 propeller of the KRISO container ship (towing-tank
tests at the Ship Research Institute, now NMRI, as tabulated by Çınar, Dikmen & Uçar 2025,
Table 4), its hub (0.18 of the radius), clockwise rotation and the propeller load; set the
rotation rate yourself. For any other propeller the table starts empty: use its maker's or its
open-water test's numbers.

**The advance speed V_A.** *At the disk* (default, the choice behind a hull, where no plane
upstream is free of it): the mean axial velocity of the disk's cells less the speed the disk
adds itself by momentum theory, w = T/(2ρA V_disk). Exact for a uniformly loaded disk in
momentum theory; with the propeller load, swirl and a smeared disk it is an estimate. *On a
plane upstream*: the mean axial velocity of a disk-sized slab that many diameters ahead, for
open water and ducts. It reads a little high, because the disk already draws the flow there
(11 % of its induced speed one diameter upstream, 3 % at two). In a duct the disk fills,
momentum theory does not hold: measure upstream there.

## Blade elements

With **Thrust from: Blade elements** the disk computes its thrust and torque every outer
iteration from the blade sections in the flow the CFD gives at the disk: the generalized
actuator disk of wind-energy codes (Sørensen & Myken 1992; Mikkelsen 2003), STAR-CCM+'s
virtual disk with the Blade Element Method, Fluent's Virtual Blade Model (Zori & Rajagopalan
1995). It needs the rotation rate and the blades:

```json
{"command": "zone.add", "region": "Tunnel", "zone": {
  "name": "Rotor",
  "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.447, "length": 0.05},
  "model": {"type": "actuator_disk", "mode": "blade_element", "rpm": 1282.0, "hub_radius": 0.045,
            "blades": {"count": 3, "kind": "turbine",
                       "sections": [{"r": 0.2, "chord": 0.18, "twist": 20.0}, {"r": 1.0, "chord": 0.06, "twist": 0.0}],
                       "polars": [{"name": "S826", "rows": [{"alpha": -10.0, "cl": -0.4, "cd": 0.02}, {"alpha": 10.0, "cl": 1.3, "cd": 0.02}]}]}}}}}
```

(the numbers here only show the format). To start from a published rotor,
`{"command": "zone.blade_preset", "region": "Tunnel", "zone": "Rotor", "preset": "ntnu_blind_test_1"}`
or, in Studio, the **NREL 5-MW** and **NTNU Blind test 1** buttons in the zone's properties.

| Blade setting | What it is | Default |
|---|---|---|
| Number of blades (`count`) | B | 3 |
| Rotor type (`kind`) | **Propeller, fan or rotor** (pushes the flow: α = θ − φ) or **Turbine** (takes power from it: α = φ − θ) | propeller |
| Blade pitch (`pitch`), ° | Added to every section's twist (a turbine's pitch, a controllable-pitch propeller's) | 0 |
| Blade sections (`sections`) | Rows of r/R, chord/R, twist (°) and the aerofoil's polar name, from the root to the tip, at least two | (required) |
| Polars (`polars`) | Named tables of α (°), C_L, C_D, α increasing | none: thin aerofoil |
| Tip loss (`tip_loss`) | **None**, **Prandtl (Glauert 1935)** or **Shen et al. (2005)** | Prandtl |
| Hub loss (`hub_loss`) | Prandtl's hub loss as well (Moriarty & Hansen 2005) | off |
| Reference speed (`reference_speed`), m/s | The free-stream speed for J, λ, the coefficients and Shen's correction | the fastest inlet's |
| Velocity at the blades (`sampling`) | **Averaged around each annulus** (even inflow) or **Cell by cell** (behind a hull, sheared wind) | annulus |

**A section in the flow.** The zone's axis **a** points downstream; a section at radius r moves
at Ω r along **e_m**. With the CFD's velocity **u** there it sees V_x = **u**·**a** and V_t =
Ω r − **u**·**e_m**, the inflow angle φ = atan2(V_x, V_t) and W² = V_x² + V_t² (Sørensen & Shen
2002; Troldborg 2008, eqs. 2.2–2.3). Its angle of attack is α = σ(φ − θ), θ = twist + pitch,
σ = +1 for a turbine and −1 for a propeller, so a polar is read at the angles it was measured
at. The force of one blade per unit span on the fluid is the reaction to its lift and drag,
f = −½ ρ W² c [C_L σ (cos φ **a** + sin φ **e_m**) + C_D (sin φ **a** − cos φ **e_m**)].

**The tips.** The disk's velocity is the mean round the turn. Near a tip the blade itself meets
more of what its lift induces: round the turn that is F times what it is at the blade, with
Prandtl's F = (2/π) acos(exp(−B(R − r)/(2r |sin φ|))) (Glauert 1935). The mean follows from the
lift and the annulus' momentum, so the blade's angle of attack is lower than the disk's by an
angle δ, sin δ / cos² δ = (1/F − 1) B c C_L(α − δ) / (8π r |sin φ|), and the relative velocity W
is W cos δ. (For |sin φ| no less is taken than ½ cos δ √(B c |C_L| / (2π r)), which a rotor that
hovers has, so a propeller starts in still air.) The lift falls to zero at the tip and turns with
the flow that the blade meets, and the drag stays. The hub loss works the same way. Shen's factor,
which has g = exp(−0.125(Bλ − 21)) + 0.1 in the exponent, multiplies the whole force instead, as it
was derived for (Shen et al. 2005).

Up to 0.14.0 Prandtl's factor multiplied the force too. That keeps the disk's direction of the
force and loses the drag at the tips, so a turbine takes too much power (Pirrung & van der Laan
2018): on the NTNU turbine 8 % too much at its design point and 43 % at a tip speed ratio of 10,
where it is 5 and 27 % now.

**The velocity at the disk** holds the rotor's own induction, which the CFD computes: there are
no induction factors and no momentum balance as in blade-element momentum theory. It is the
velocity through the disk's thickness, so the swirl is taken about halfway through its growth
across the rotor, as blade-element theory takes it (Glauert 1935).

**The force.** The disk is cut into annuli about one cell wide; the B blades' force over each
annulus' span (integrated at four points, so the tip loss's fall is followed) is spread evenly
over the annulus' cells, the time average of the blades sweeping it. The cells' forces add up
to each annulus' thrust and torque exactly, whatever the mesh.

**Polars.** Linear between rows, held at the end rows beyond them (the run warns: no stall
model). Between two sections with different polars the coefficients blend linearly in r. A
section without a polar name takes the blade's first polar; a blade without polars takes
thin-aerofoil theory, C_L = 2πα with C_D = 0.01, which knows no camber and no stall: the run and
the advisor flag it. Give polars at the rotor's Reynolds number (model rotors at 10⁵ have much
higher drag and lower maximum lift than the same aerofoil at 10⁶). In Studio the sections and
each polar are tables (**+ Section**, **+ Row**, **+ Polar**, ✕ deletes); renaming a polar
renames it in the sections.

**Published rotors.** `zone.blade_preset` (or the Studio buttons) sets the number of blades,
the sections (scaled to the zone's radius, or with `full_size` the zone takes the rotor's), the
hub, the rotation and Prandtl's tip loss of:

* **NREL 5-MW** (`nrel_5mw`): the NREL offshore 5-MW reference turbine (Jonkman et al. 2009,
  Table 3-1), R = 63 m, hub 1.5 m, with the root cylinders' drag (C_D 0.50 and 0.35). Its DU and
  NACA 64 polars are tabulated in the report's Appendix B: type them in (`case.check` lists them
  until then).
* **NTNU Blind test 1** (`ntnu_blind_test_1`): the NTNU model turbine of the "Blind test"
  workshop (Krogstad, Eriksen & Melheim 2011, Table 3; Krogstad & Eriksen 2013), R = 0.447 m,
  NREL S826 aerofoil, design tip speed ratio 6 at 10 m/s (1282 rpm). Its S826 polar at the
  rotor's Reynolds number (about 10⁵) and the root cylinder's drag are not tabulated there. The
  S826's lift and drag measured at chord Reynolds numbers from 40 000 to 400 000 (Sarlak et al.
  2018) are in the validation case, `validation/fv-blade-ntnu-bt1/s826-lift.csv` and
  `s826-drag.csv`: type in the rows nearest the rotor's (Somers 2005 gives the S826 at full-scale
  Reynolds numbers).

**What the run shows.** The field "Propeller force"; in the output window the thrust, torque
and power with J, KT, KQ and the open-water efficiency η₀ = J KT/(2π KQ) for a propeller, or
the tip speed ratio λ = ΩR/U, C_T = T/(½ρU²πR²) and C_P = P/(½ρU³πR²) for a turbine; at the end
a table of the loading along the radius (dT/dr, dQ/dr, α, φ, the loss factor, C_L, C_D) averaged
around the disk, with the angles that the blades meet. Warnings: the cell checks of any propeller
disk, the angle of attack beyond the polars (where along the blade), the thin-aerofoil default,
Shen's correction without a free-stream speed, a blade table that starts well outside the hub.

**Turning rotors in time.** To follow each blade as it turns (blade passing, tip vortices,
blade–tower interaction) use an [actuator line](actuator-line.md) instead, in a transient run.

## Fan settings

| Setting | What it is | Default |
|---|---|---|
| Fan curve (`curve`) | Rows of volume flow (m³/s) and pressure rise (Pa), flow increasing; one row is a fixed pressure rise | empty |
| Hub radius (`hub_radius`), m | No force inside it | 0 |

The fan pushes evenly along its axis with Δp A, A = π(R² − R_H²), where Δp is the curve's
pressure rise at the volume flow through it, Q = A × (mean axial velocity of its cells), updated
every outer iteration. It settles where the curve meets the duct's resistance. Make the zone's
cylinder fit the duct: its area is the cylinder's.

A fan is its own model rather than a mode of the propeller disk because it has other inputs
(a pressure–flow curve instead of thrust, torque and a propeller's coefficients) and no swirl.

## What the run shows

* **Fields**: "Propeller force" and "Fan force", the force per unit volume (N/m³, a vector), in
  scenes like any other field.
* **Output window**, at the end of the run: one line per zone, in the form
  `Propeller: Thrust … N, Torque … N·m, Axial velocity at the disk … m/s, Advance speed … m/s,
  Advance ratio J …, Thrust coefficient KT …, Torque coefficient KQ …, Open-water efficiency …,
  Power … W` (J, KT, KQ, efficiency and power with a rotation rate); for a fan its volume flow,
  pressure rise, thrust and air power.
* **Warnings** in the run's summary when the solver builds the zone: fewer than 10 cells along
  the radius (ITTC 7.5-03-03-01 asks for at least 10), fewer than 3 through the thickness,
  fewer than 20 cells in all, a cylinder less than half filled with fluid cells (partly in a
  hull, or larger than the duct), an inlet or outlet within two diameters of a propeller disk;
  at the end, an operating point beyond the open-water or fan curve.

## Advice before the run

| Rule | Checks | Source |
|---|---|---|
| `bp.disk.cells` | The cells an automated mesh gives the disk: at least 10 along its radius and 3 through its thickness; hint: a refinement zone around it. On a lattice, the cells along the radius | ITTC 7.5-03-03-01 (2024) |
| `bp.disk.advance_ratio` | J at the free-stream speed below the open-water curve (warning) or above it (behind a hull the wake lowers it: a note) | ITTC 7.5-03-03-01 (2024); Carlton (2019) |
| `bp.disk.momentum_theory` | A braking disk loaded beyond C_T = 1, where momentum theory ends (turbulent wake state) | Glauert (1926); Burton et al. (2011) |
| `bp.blade.cells` | A blade-element disk with fewer than 20 cells along its radius (the tip loss's fall over the outer fifth would sit in three or four) | Glauert (1935); Mikkelsen (2003) |
| `bp.blade.polar_default` | Blade sections without polars (thin-aerofoil default) | Abbott & von Doenhoff (1959) |
| `bp.blade.polar_range` | After a run: the angle of attack left the polars somewhere along the blade | Viterna & Corrigan (1982); Hansen (2015) |
| `bp.free_surface.zone_crossing` | In a free-surface run, a disk or fan that the still water level cuts: the share of its height under water at the start, and for a disk that it gives that much less thrust and does not model ventilation | Kozłowska, Steen & Koushan (2009); Carlton (2019) |

## Good practice

* Mesh: a refinement zone around the disk (a cylinder a little larger) with cells of at most
  R/10 and a third of the thickness; ITTC asks for 10 cells along the radius and 10 through a
  propeller's axial extent.
* Keep inlets and outlets at least two diameters away (the disk draws the flow ahead of it and
  its slipstream needs about two diameters to settle).
* Square cells do not follow the disk's edge, so the cells with their centres inside cover a little
  more or less than its area: up to 10 % off with 4 to 8 cells along the radius, 4 % with 10 to 20
  and 1.3 % with 20 to 40. The thrust is right, but it is spread over that area. A propeller hardly
  minds. Behind a turbine near Betz' limit it counts: 1 % too much area makes the wake about 4 % too
  fast. Use 20 cells or more along the radius there.
* The force steps at the disk's faces, so the cell velocities next to them wiggle by a few per
  cent at C_T ≈ 1 (a step in a body force on a collocated grid); the face fluxes and the pressure
  jump are right. More cells through the disk reduce it.

## In a free-surface run

A propeller disk or fan works the same way in a free-surface (VOF) run, behind a hull in calm
water or waves: same settings, same fields and output lines, the same build warnings. What
changes is which fluid it pushes:

* A **propeller disk** pushes the liquid. Its thrust and torque are spread over its cells as in
  a single-phase run, and each cell takes the share of the liquid it holds (F = α ρ_l f). Fully
  under water the disk gives exactly its thrust and torque; where the surface dips into it, the
  part in air gives nothing, as a blade in air loses its thrust, instead of throwing the light
  air about with a force meant for water. The open-water curve's T = ρ n² D⁴ K_T and the
  momentum-theory advance speed take the liquid's density.
* A **fan** pushes the fluid that fills most of it at the start: an air fan above the water, a
  water jet below it.
* The forces are evaluated once per time step from the velocities at its start and the volume
  fraction after the free surface has moved.
* At the start the run warns of a disk or fan that the still water level cuts, and the advisor
  says it before the run (`bp.free_surface.zone_crossing`).

A [rotating zone](free-surface-rotation.md) with the propeller's blades in the grid works in a
free-surface run as well. Porous zones and nets act in free-surface runs too
([porous media and nets](porous-and-nets.md#in-a-free-surface-run)).

## Limitations

* No blades in time: no blade-rate unsteadiness, tip vortices or blade–rudder interaction
  beyond the mean slipstream (an [actuator line](actuator-line.md) has them). In
  blade-element mode the thrust and torque come from the sections, averaged over a revolution.
* Blade elements: rigid, straight blades in the rotor plane (no sweep, cone, tilt or yaw
  correction), polars without Reynolds-number dependence (give the sections polars of their own
  where the chord's Reynolds number changes much along the blade) or rotational augmentation, no stall
  model beyond the polars' rows, no dynamic stall. The published rotors' polars that their
  reports do not tabulate are left to type in.
* The advance speed at the disk is an estimate (above). Run reports and monitors of the disk's
  thrust over the iterations are not available yet: the values are in the output window at the
  end of the run.
* The mesh checks against inlets and outlets run when the solver builds the disk, not in the
  advisor before the run.
* In a free-surface run a disk that the surface cuts gives only the thrust of its part under
  water; it does not model ventilation, the air a real propeller this close to the surface
  draws down to its blades and the thrust it loses with it (the advisor says so).

## Validation

* `fv-disk-channel`: a disk filling a slip channel, exact pressure jump T/A (quick tier).
* `fv-disk-momentum-theory`: open flow against Rankine–Froude momentum theory, from a propeller with
  C_T = 2 to a turbine at Betz' limit. With 10 cells along the radius the slipstream's speed is within
  0.4 %, the step in total pressure within 0.1 % and the speed through the disk within 1 %.
* `fv-disk-wake-lignarolo`: porous disc wake against stereo-PIV (Lignarolo et al. 2016, to be
  digitised).
* `kcs-self-propulsion-body-force`: KCS self-propulsion with the KP505 as a body-force
  propeller (Tokyo 2015; Hino et al. 2021, to be digitised).
* Free-surface smoke tests (`cargo test -p fluidcraft-fv --test vof_zones`, a few seconds): a
  disk under calm water pushes the water with its thrust, a disk cut by the surface gives the
  thrust of its part under water and warns.

Blade elements:

* `fv-blade-ntnu-bt1`: a model wind turbine (D 0.944 m) in NTNU's wind tunnel (Bartl & Sætran
  2017), with the section's measured lift and drag (Sarlak et al. 2018). On 181 000 cells the power
  is +5 % and the thrust +1 % off at the design point, +3 and −4 % at a tip speed ratio of 4.5,
  +6 and +3 % at 8, and +27 and +13 % at 10; in the open it agrees within 4 % with the
  theory of rotors ([VALIDATION.md](../../VALIDATION.md#rotating-parts-the-same-wind-turbine-without-its-blades-in-the-grid)).
* `fv-blade-nrel-5mw`: code-to-code against published BEM results for the NREL 5-MW, not run yet.
* The smoke test `fv/tests/blade_element.rs` runs one in seconds.

## References

* Abbott, I. H. & von Doenhoff, A. E. (1959), Theory of Wing Sections, Dover.
* Bartl, J. & Sætran, L. (2017), Blind test comparison of the performance and wake flow between two
  in-line wind turbines exposed to different turbulent inflow conditions, Wind Energy Science 2,
  55–76, doi:10.5194/wes-2-55-2017.
* Burton, T., Jenkins, N., Sharpe, D. & Bossanyi, E. (2011), Wind Energy Handbook, 2nd ed.,
  Wiley, ch. 3.
* Carlton, J. (2019), Marine Propellers and Propulsion, 4th ed., Butterworth-Heinemann.
* Çınar, M., Dikmen, F. & Uçar, H. (2025), Numerical investigation of the self propulsion
  performance of KCS hull, Journal of Naval Sciences and Engineering 21(1), 25–49,
  doi:10.56850/jnse.1573476.
* Glauert, H. (1926), A general theory of the autogyro, ARC R&M 1111.
* Glauert, H. (1935), Airplane propellers, in Durand, W. F. (ed.), Aerodynamic Theory, vol. IV,
  division L, Springer, 169–360.
* Glauert, H. (1947), The Elements of Aerofoil and Airscrew Theory, 2nd ed., Cambridge
  University Press.
* Hansen, M. O. L. (2015), Aerodynamics of Wind Turbines, 3rd ed., Routledge, ch. 6.
* Hino, T., Stern, F., Larsson, L., Visonneau, M., Hirata, N. & Kim, J. (eds.) (2021), Numerical
  Ship Hydrodynamics: An Assessment of the Tokyo 2015 Workshop, Springer LNACM 94,
  doi:10.1007/978-3-030-47572-7.
* Hough, G. R. & Ordway, D. E. (1965), The generalized actuator disk, Developments in
  Theoretical and Applied Mechanics 2, 317–336.
* Kozłowska, A. M., Steen, S. & Koushan, K. (2009), Classification of different type of
  propeller ventilation and ventilation inception mechanism, First International Symposium on
  Marine Propulsors (SMP'09), Trondheim.
* ITTC (2024), Practical guidelines for ship self-propulsion CFD, Recommended procedure
  7.5-03-03-01.
* Jonkman, J., Butterfield, S., Musial, W. & Scott, G. (2009), Definition of a 5-MW reference
  wind turbine for offshore system development, NREL/TP-500-38060.
* Krogstad, P.-Å. & Eriksen, P. E. (2013), "Blind test" calculations of the performance and
  wake development for a model wind turbine, Renewable Energy 50, 325–333,
  doi:10.1016/j.renene.2012.06.044.
* Krogstad, P.-Å., Eriksen, P. E. & Melheim, J. A. (2011), "Blind test" Workshop: Calculations
  for a model wind turbine, NTNU and Gexcon AS (the workshop's invitation).
* Lignarolo, L. E. M., Ragni, D., Ferreira, C. J. & van Bussel, G. J. W. (2016), Experimental
  comparison of a wind-turbine and of an actuator-disc near wake, Journal of Renewable and
  Sustainable Energy 8, 023301, doi:10.1063/1.4941926.
* Mikkelsen, R. (2003), Actuator disc methods applied to wind turbines, PhD thesis,
  MEK-FM-PHD 2003-02, Technical University of Denmark.
* Moriarty, P. J. & Hansen, A. C. (2005), AeroDyn theory manual, NREL/TP-500-36881.
* Pirrung, G. R. & van der Laan, M. P. (2018), A simple improvement of a tip loss model for
  actuator disc and actuator line simulations, Wind Energy Science Discussions,
  doi:10.5194/wes-2018-59 (later in Wind Energy 23(4), 1154–1163, 2020).
* Sarlak, H., Frère, A., Mikkelsen, R. & Sørensen, J. N. (2018), Experimental investigation of
  static stall hysteresis and 3-dimensional flow structures for an NREL S826 wing section of finite
  span, Energies 11(6), 1418, doi:10.3390/en11061418.
* Shang, H., Zhan, C. & Liu, Z. (2021), Numerical simulation of ship maneuvers through
  self-propulsion, Journal of Marine Science and Engineering 9(9), 1017.
* Shen, W. Z., Mikkelsen, R., Sørensen, J. N. & Bak, C. (2005), Tip loss corrections for wind
  turbine computations, Wind Energy 8(4), 457–475.
* Somers, D. M. (2005), The S825 and S826 airfoils, NREL/SR-500-36344.
* Sørensen, J. N. & Myken, A. (1992), Unsteady actuator disc model for horizontal axis wind
  turbines, Journal of Wind Engineering and Industrial Aerodynamics 39, 139–149.
* Sørensen, J. N. & Shen, W. Z. (2002), Numerical modeling of wind turbine wakes, Journal of
  Fluids Engineering 124(2), 393–399.
* Stern, F., Kim, H. T., Patel, V. C. & Chen, H. C. (1988), A viscous-flow approach to the
  computation of propeller–hull interaction, Journal of Ship Research 32(4), 246–262.
* Troldborg, N. (2008), Actuator line modeling of wind turbine wakes, PhD thesis, Technical
  University of Denmark.
* Viterna, L. A. & Corrigan, R. D. (1982), Fixed pitch rotor performance of large horizontal
  axis wind turbines, NASA CP-2230, 69–85.
* Zori, L. A. J. & Rajagopalan, R. G. (1995), Navier–Stokes calculations of rotor–airframe
  interaction in forward flight, Journal of the American Helicopter Society 40(2), 57–67.
