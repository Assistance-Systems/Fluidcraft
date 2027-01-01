<a href="../../README.md"><img src="../../site/assets/fluidcraft.svg" alt="FluidCraft" width="144"></a>

# Actuator lines

An **actuator line** is a rotor whose blades are lines of forces that turn with it, time step by
time step: at points along each line the blade section takes its lift and drag in the flow the
CFD gives there, and spreads that force over the cells around the point (Sørensen & Shen 2002;
Troldborg 2008). The blades are not meshed and the mesh does not move, yet the wake shows each
blade's tip and root vortices, the blade passing and the loading along the blades. It is the
usual way to study wind and tidal turbine wakes, rows of turbines in a farm, and a rotor in a
gusty or sheared inflow.

| FluidCraft | STAR-CCM+ | Fluent | Research codes |
|---|---|---|---|
| Actuator line | (nearest: Virtual Disk with the Blade Element Method, averaged over a revolution) | (nearest: Virtual Blade Model) | Actuator line model (ALM) |
| Blade sections | Blade geometry table (radius, chord, twist) | Blade geometry (r/R, chord, twist) | Blade element table |
| Polars | Airfoil lift and drag tables | Airfoil C_L/C_D tables | Airfoil polars |
| Gaussian width ε | — | — | Smearing / regularisation kernel width |

For a rotor's mean effect in a steady run use a [propeller disk on its blade
elements](propeller-disk.md#blade-elements), which takes the same blades and polars.

It runs in the single-phase finite-volume solver (`fv_rans`, laminar, RANS or LES/DES), in
**transient** runs only: the blades turn with time. The lattice Boltzmann solver and
free-surface (VOF) runs do not model it yet.

## Setting one up

In Studio, right-click the region and pick **New zone > Actuator line (turning blades)**. Its
blade starts empty: press **NTNU Blind test 1** or **NREL 5-MW** in its properties to start from
a published rotor, or type the blade's sections and polars. Make the physics transient (the
check offers it as a fix) and set the rotation rate. Agents use the same commands:

```json
{"command": "zone.add", "region": "Tunnel", "zone": {
  "name": "Rotor",
  "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.447, "length": 0.1},
  "model": {"type": "actuator_line", "rpm": 1282.0, "hub_radius": 0.045, "rotation": "anticlockwise",
            "blades": {"count": 3, "kind": "turbine",
                       "sections": [{"r": 0.2, "chord": 0.18, "twist": 20.0}, {"r": 1.0, "chord": 0.06, "twist": 0.0}]}}}}
{"command": "zone.blade_preset", "region": "Tunnel", "zone": "Rotor", "preset": "ntnu_blind_test_1"}
```

(the numbers of the first command only show the format). The zone must be a **cylinder**: its
centre is the hub's, its axis points downstream (the way the flow passes through the rotor),
its radius is the tip radius. Its length does not matter to the lines; it is the rotor's place
for the advisor and the scenes.

## Settings

| Setting | What it is | Default |
|---|---|---|
| Rotation rate (`rpm`) | Revolutions per minute, above 0 | (required) |
| Rotation seen from behind (`rotation`) | Clockwise or anticlockwise, seen from downstream looking upstream. A wind turbine turning clockwise seen from upwind turns anticlockwise seen from behind | anticlockwise |
| Hub radius (`hub_radius`), m | The lines run from it to the tip | 0 |
| Blades (`blades`) | Number, rotor type, pitch, sections, polars, tip and hub loss, reference speed: as for the [blade-element disk](propeller-disk.md#blade-elements) | (sections required) |
| Line points (`points`) | Points along each blade | about one per cell along the blade, at least 20 |
| Gaussian width ε (`width`), m | How far each point's force is spread | twice the cell size at the rotor (Troldborg 2008) |
| Starting azimuth (`azimuth`), ° | Where the first blade points at time 0, from the rotor plane's upward direction, counted the way the rotor turns | 0 |

The rotor plane's upward direction is the vertical z seen in the plane (x when the axis is
vertical).

## How it works

**The lines.** Blade b of B points along the angle ψ_b = s(ψ₀ + Ω t + 2π b/B) in the rotor
plane, s = +1 anticlockwise seen from behind. The angle follows from the simulation time alone,
so a run restarted from its checkpoint goes on with the blades where they were (only the
averaging over the current revolution starts again). Each line holds N points at the middles of
N equal stretches from the hub to the tip.

**The force at a point.** The velocity at a point is that of the nearest cell carried to the
point with the cell's gradient. It holds the induction of the rotor and its wake, so no
induction factors are needed. With it the section takes its lift and drag exactly as on the
blade-element disk (relative velocity, inflow angle φ, angle of attack α = σ(φ − θ), the polars),
and the point's force is the force per unit span times its stretch (Troldborg 2008, eqs. 2.2–2.5).
Prandtl's or Shen's tip loss multiplies that force. A disk takes Prandtl's factor on the flow that its
blades meet instead, but the lines leave tip vortices of their own, and the factor only makes up for a
part of what the spreading of the force takes from them.

**Spreading it.** A point's force reaches the cells around it through the Gaussian
η(d) = exp(−(d/ε)²)/(ε³π^{3/2}) of Sørensen & Shen (2002), normalised on the mesh so that the
cells' forces add up to the point's force exactly, on stretched meshes and next to walls too.
Cells farther than 3.5 ε take none.

**Time step.** Left to FluidCraft (the physics' time step automatic), a run's time step is
the one in which the blade tips move one cell, Δt = Δx/(Ω R), or the turbulence model's when
that is shorter. A time step from the flow's Courant number would be λ times too long: the tips
would jump over cells (Troldborg 2008, §3.3).

## What the run shows

* **Field** "Actuator line force", the force per unit volume (N/m³, a vector), in scenes like
  any other field: the turning blades.
* **Output window**, at the end of the run: thrust, torque and power, with J, KT, KQ and η₀ for
  a propeller or the tip speed ratio λ, C_T and C_P for a turbine, at the last time step and
  averaged over the last full revolution; and a table of the loading along the blades (dT/dr,
  dQ/dr, α, φ, the loss factor, C_L, C_D), averaged over the blades and that revolution.
* **Warnings**: a steady run (the blades stand still), tips moving more than one cell per time
  step, ε below two cells, fewer than 15 cells along the radius, fewer than 20 points, points
  outside the fluid, and those of the blade-element disk (α beyond the polars, the
  thin-aerofoil default, Shen's correction without a free-stream speed, a blade table that
  starts outside the hub).

## Advice before the run

| Rule | Checks | Source |
|---|---|---|
| `zone.actuator_line_steady` (check, error) | An actuator line in steady physics; fix: make the physics transient | — |
| `bp.line.cells` | Cells along the radius an automated mesh gives the rotor: at least 15 (Troldborg used 30); hint: a refinement zone around the rotor and its near wake | Troldborg (2008), §2.4 |
| `bp.line.time_step` | A time step that takes the tips more than one cell; fix: the time step that takes them one | Troldborg (2008), §3.3 |
| `bp.line.width` | ε below 2 cells (warning) or above 4 (note), with the chord-based optimum for comparison | Troldborg (2008), §3.2; Martínez-Tossas et al. (2017); Jha et al. (2014) |
| `bp.line.points` | Fewer than 25 points, or points farther apart than ε | Sørensen & Shen (2002); Troldborg (2008) |
| `bp.blade.polar_default` | Blade sections without polars (thin-aerofoil default) | Abbott & von Doenhoff (1959) |
| `bp.blade.polar_range` | After a run: the angle of attack left the polars | Viterna & Corrigan (1982); Hansen (2015) |

## Good practice

* **Cells**: about 30 cells along the rotor's radius in a refinement zone around the rotor and
  its near wake (Troldborg 2008); 15 is the least that still shows tip vortices.
* **Gaussian width**: ε = 2 cells; 1.5 left the loading oscillating (Troldborg 2008, §3.2).
  The best ε for the blade alone is 0.14 to 0.25 of its chord (Martínez-Tossas, Churchfield &
  Meneveau 2017), which needs cells several times smaller than most meshes have. With ε set by
  the mesh the loads near the tip come out too high, and with them the power: on the NTNU turbine
  by 18 % at the design point with 8 cells along the radius and 10 % with 16, and by 39 and 23 %
  when it turns a third faster. For a rotor's power use the
  [blade-element disk](propeller-disk.md#blade-elements), and the lines for its wake in time.
* **Points**: at least 25 along each blade, no farther apart than ε (the force ripples along
  the line by about 2 exp(−π²ε²/Δr²), 17 % at Δr = 2ε).
* **Time step**: the tips at most one cell per step; leave it automatic.
* **Averaging**: run a few revolutions for the wake to leave the rotor before reading the
  revolution averages.

## Limitations

* Rigid, straight blades in the rotor plane: no cone, tilt, yaw, sweep or bending; no tower or
  nacelle.
* No dynamic stall; the polars have no Reynolds-number dependence and no rotational
  augmentation; beyond their rows the coefficients are held at the end values.
* Prandtl's or Shen's tip factor rather than a smearing correction such as Meyer Forsting,
  Pirrung & Ramos-García (2019).
* The force is explicit within each outer iteration, at the end of the step's time.
* The published rotors' polars that their reports do not tabulate are left to type in (the
  NREL 5-MW's DU and NACA 64 tables, Appendix B of its report; the NTNU turbine's S826 at
  about 10⁵).
* The advisor looks at the first region's rotors and automated meshes.

## Validation

* `fv-line-ntnu-bt1`: a model wind turbine in NTNU's wind tunnel (Bartl & Sætran 2017), with the
  section's measured lift and drag. Power +10 % and thrust −7 % off at the design point on 16 cells
  along the radius; status partial ([VALIDATION.md](../../VALIDATION.md#rotating-parts-the-same-wind-turbine-without-its-blades-in-the-grid)).
  The blade-element disk of the same rotor is `fv-blade-ntnu-bt1`. Its wake has not been compared
  with measurements yet.
* The smoke test `fv/tests/blade_element.rs` turns a three-bladed turbine for a few steps and
  checks its report, its force field and its warnings in seconds.

## References

* Abbott, I. H. & von Doenhoff, A. E. (1959), Theory of Wing Sections, Dover.
* Bartl, J. & Sætran, L. (2017), Blind test comparison of the performance and wake flow between two
  in-line wind turbines exposed to different turbulent inflow conditions, Wind Energy Science 2,
  55–76, doi:10.5194/wes-2-55-2017.
* Hansen, M. O. L. (2015), Aerodynamics of Wind Turbines, 3rd ed., Routledge, ch. 6.
* Jha, P. K., Churchfield, M. J., Moriarty, P. J. & Schmitz, S. (2014), Guidelines for volume
  force distributions within actuator line modeling of wind turbines on large-eddy simulation-type
  grids, Journal of Solar Energy Engineering 136(3), 031003.
* Jonkman, J., Butterfield, S., Musial, W. & Scott, G. (2009), Definition of a 5-MW reference
  wind turbine for offshore system development, NREL/TP-500-38060.
* Krogstad, P.-Å. & Eriksen, P. E. (2013), "Blind test" calculations of the performance and
  wake development for a model wind turbine, Renewable Energy 50, 325–333,
  doi:10.1016/j.renene.2012.06.044.
* Krogstad, P.-Å., Eriksen, P. E. & Melheim, J. A. (2011), "Blind test" Workshop: Calculations
  for a model wind turbine, NTNU and Gexcon AS (the workshop's invitation).
* Martínez-Tossas, L. A., Churchfield, M. J. & Meneveau, C. (2017), Optimal smoothing length
  scale for actuator line models of wind turbine blades based on Gaussian body force
  distribution, Wind Energy 20(6), 1083–1096.
* Meyer Forsting, A. R., Pirrung, G. R. & Ramos-García, N. (2019), A vortex-based tip/smearing
  correction for the actuator line, Wind Energy Science 4, 369–383.
* Shen, W. Z., Mikkelsen, R., Sørensen, J. N. & Bak, C. (2005), Tip loss corrections for wind
  turbine computations, Wind Energy 8(4), 457–475.
* Shen, W. Z., Sørensen, J. N. & Mikkelsen, R. (2005), Tip loss correction for
  actuator/Navier–Stokes computations, Journal of Solar Energy Engineering 127(2), 209–213.
* Sørensen, J. N. & Shen, W. Z. (2002), Numerical modeling of wind turbine wakes, Journal of
  Fluids Engineering 124(2), 393–399.
* Troldborg, N. (2008), Actuator line modeling of wind turbine wakes, PhD thesis, Technical
  University of Denmark.
* Viterna, L. A. & Corrigan, R. D. (1982), Fixed pitch rotor performance of large horizontal
  axis wind turbines, NASA CP-2230, 69–85.
