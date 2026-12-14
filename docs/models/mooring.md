<!-- SPDX-License-Identifier: AGPL-3.0-or-later -->
# Mooring lines and spring couplings

A floating body can be held by **mooring lines**: each runs from an **anchor** fixed in the
world to a **fairlead** on the body. In a free-surface run the lines' tensions pull the body at
its fairleads, added to the fluid's loads at every coupling iteration, so the body drifts, heaves
and turns on its lines; the run records every line's tension in `mooring.csv` and says at the
end how hard each line was pulled. Without a run, FluidCraft gives each line's tension at the
start (pretension), the mooring's **offset curve** (the force that pulls the body back as it
is moved) and the periods of the body on its lines.

Three kinds of line:

* **Catenary line**: a heavy line such as a chain or wire, hanging from the fairlead down to an
  anchor on the seabed, part of it resting there. Its weight in water shapes it and it
  stretches by its axial stiffness EA; quasi-static (below).
* **Spring**: a linear spring and damper along the line between the fairlead and a fixed point;
  pushes as well as pulls, or, *tension only*, pulls like a rope and is slack when shorter than
  its rest length.
* **Taut line**: a straight, weightless elastic line (a taut-leg polyester line, a tether): it
  pulls when stretched past its unstretched length and is slack below it.

| FluidCraft | STAR-CCM+ | Fluent |
| --- | --- | --- |
| Mooring line (of a body) | DFBI catenary coupling / linear spring coupling | Six DOF external force (mooring line) |
| Catenary line | DFBI catenary coupling | Six DOF external force (quasi-static catenary) |
| Spring, Tension only | DFBI linear spring coupling | Six DOF spring (external force) |
| Fairlead | Coupling end attached to the body | Point of application of the external force |
| Anchor | Coupling end fixed in space | – |
| Axial stiffness EA | Axial stiffness of the catenary coupling | – |
| Weight in water | Mass per unit length less buoyancy (catenary coupling) | – |

Bodies move in free-surface (VOF) runs of the finite-volume solver, with the whole domain moving
with the body or an overset body mesh; the first body of the setup is the one that moves, and
its lines are the ones a run uses. The lattice Boltzmann solver keeps bodies still and leaves
the lines out (the advisor says so).

## Set-up

### In Studio

* Right-click a body under **Bodies** and pick **Add a mooring line**: *New catenary line
  (chain)*, *New spring* or *New taut line*. The body gets a **Mooring lines (n)** node; its
  menu adds more (**New mooring line**), and its **Delete** removes them all (Ctrl+Z brings them
  back).
* The node's panel has a section per line: its name and type, the **Anchor** (world
  coordinates) and the **Fairlead** (the body's geometry coordinates, those its centre of
  gravity is given in), its **Unstretched length** (a spring's **Rest length**), and what its type
  needs: **Weight in water**, or **Line diameter** and **Line density**, **Axial stiffness EA**
  and **Seabed friction** for a catenary; **Spring constant**, **Line damping** and **Tension
  only** for a spring; EA and damping for a taut line; and an optional **Breaking load**
  (MBL). Changing the type keeps what the line has and fills in what the new type needs.
  *Remove this line* deletes it.
* **Without a run: pretension and offset curve**: each line's tension at the start, its share
  of the breaking load, its length on the seabed, whether it is slack or pulled straight; the
  mooring's stiffness along x, y and up; the periods of the body on its lines; and the offset
  curve along surge (x), sway (y) or heave (up) as a plot and a table with each line's tension.
  It is recomputed from the case as the lines change.
* Numbers take units ("40 kN/m", "750 MN", "5 kN·s/m"); tooltips give STAR-CCM+'s and Fluent's
  words for each setting. Every change is a command, so it can be undone, and an agent can make
  the same one. Settings are locked while a run goes on.
* Problems with a line (below) show on the **Mooring lines** node, with a fix where there is one.

### Where a new line starts

The menu's lines start from below the body's centre of gravity: the fairlead at the CG, the
anchor 50 m below the still water (or twice the CG's depth, if deeper) and four of those depths
out along x.

* A catenary line is the chain of the OC4-DeepCwind semi-submersible: 108.63 kg/m in water
  (1065.3 N/m) and EA = 753.6 MN (Robertson et al. 2014, NREL/TP-5000-60601, table 5-1), 12 %
  longer than the distance between its ends, so part of it lies on the seabed.
* A taut line is 1 % shorter than that distance, with EA = 100 MN.
* A spring is 10 kN/m at its rest length (no pretension).

The panel says this under its *Add* buttons. These are starting points to edit, not a design.

### Commands (also MCP tools, `.` → `_`)

| Command | What it does |
| --- | --- |
| `body.mooring_add {body, line}` | Add a line to a body |
| `body.mooring_set {body, line}` | Replace the body's line of that name |
| `body.mooring_remove {body, name}` | Remove a line |
| `body.mooring_curve {body, max_offset?, points?}` | Without a run: each line's pretension, anchor tension, length on the seabed and share of its MBL, the lines' force and moment at the start, the stiffness matrix, the periods on the lines and the offset curves along x, y and up (`points` each side, default 5) |
| `advice.list` | The `bp.mooring.*` rules below, after a run with the run's tensions |

A line is a JSON object: `name`, `type` (`catenary`, `spring` or `taut`), `anchor` and
`fairlead` ([x, y, z] in m), `length` (m; a spring's rest length), and per type `weight` (N/m in
water) or `diameter` (m) and `density` (kg/m³), `ea` (N), `seabed_friction`, `stiffness` (N/m),
`damping` (N·s/m), `tension_only`; optional `mbl` (N).

```text
template_apply {inputs: {...}}                     # a body that floats, in a free-surface setup
body_mooring_add {body: "Buoy", line: {name: "North", type: "catenary",
  anchor: [0, 837.6, -200], fairlead: [0, 40.868, -14], length: 835.5, weight: 1065.3, ea: 7.536e8, mbl: 6.0e6}}
body_mooring_curve {body: "Buoy", max_offset: 20}  # pretension, stiffness, periods, offset curves
advice_list                                        # time step against the period on the lines, MBL
run_start; run_status {wait_s: 50, until_end: true}  # again while it runs
advice_list                                        # the run's largest tension against the MBL, snap loads
```

### Case file

The lines are a list under their body in the `*.fluidcraft.toml`; a case without lines has no
`mooring` key and loads as before.

```toml
[[setup.bodies]]
name = "Buoy"
# mass, cg, inertia, motion, ... as for any body

[[setup.bodies.mooring]]
name = "North"
type = "catenary"
anchor = [0.0, 837.6, -200.0]     # m, world
fairlead = [0.0, 40.868, -14.0]   # m, body geometry coordinates
length = 835.5                    # m, unstretched
weight = 1065.3                   # N/m in water; or diameter = 0.0766 and density = 7850.0
ea = 753600000.0                  # N
seabed_friction = 0.5             # optional
mbl = 6000000.0                   # N, optional

[[setup.bodies.mooring]]
name = "Rope"
type = "spring"
anchor = [0.0, 0.0, -20.0]
fairlead = [0.0, 0.0, -0.5]
length = 15.0                     # m, rest length
stiffness = 100.0                 # N/m
damping = 0.0                     # N·s/m, optional
tension_only = true
```

## How it works

### In the coupling loop

Each time step the 6-DOF model predicts the body's motion; then at every coupling iteration the
flow gives its loads at the trial motion, and before the 6-DOF model takes them each line is
evaluated at the same trial motion:

* fairlead in the world: x_F = x_G + R (p_F − p_G), with x_G the CG's position, R the body's
  rotation, p_F and p_G the fairlead and the CG in the body's geometry coordinates;
* its velocity: v_F = v_G + ω × R (p_F − p_G);
* the line's force on the body at the fairlead, **F**, and its moment about the CG,
  R (p_F − p_G) × **F**, are added to the fluid's force and moment.

The implicit coupling and its Aitken relaxation then act on the total, so the lines and the
flow converge together on the same motion. When the step is committed the lines are evaluated
once more at the committed motion; that is what `mooring.csv` records. The body's gravity and
buoyancy are untouched: a catenary's weight reaches the body through its tension. At the start
of a run the body's first accelerations include the lines' loads; a run continued from a restart
file keeps the body's own.

### Catenary line (quasi-static elastic catenary)

The line has unstretched length L, weight per length in water w, axial stiffness EA and, on the
seabed, a friction coefficient C_B. The anchor lies on a flat seabed; the fairlead is x away
from it horizontally and z above it. With H and V the horizontal and vertical tension at the
fairlead (Irvine 1981, ch. 2; Faltinsen 1990, ch. 8; Jonkman 2007, sec. 4.2):

Fully suspended (V ≥ wL; the line pulls its anchor up with V_A = V − wL):

```text
x = H/w [asinh(V/H) − asinh(V_A/H)] + H L / EA
z = H/w [√(1 + (V/H)²) − √(1 + (V_A/H)²)] + (V L − w L²/2) / EA
```

Part of it on the seabed (V < wL), a length L_B = L − V/w lying there:

```text
x = L_B + H/w asinh(V/H) + H L / EA + C_B w / (2 EA) [−L_B² + (L_B − H/(C_B w)) max(L_B − H/(C_B w), 0)]
z = H/w [√(1 + (V/H)²) − 1] + V² / (2 EA w)
```

The friction term is the stretch the laid part loses as its tension falls by C_B w per metre
towards the anchor; the anchor's horizontal tension is max(H − C_B w L_B, 0). The fairlead
tension is √(H² + V²); the force on the body is H along the horizontal towards the anchor and V
downwards.

Given the fairlead's x and z, H and V are found by Newton's method on the two equations with
their exact Jacobian, from the starting guess of Peyrot & Goulois (1979) or from the line's last
solution (a couple of iterations each coupling iteration), with a backtracking line search that
keeps H > 0. If Newton does not converge, a bracketed search (V for a given H from the z
equation, then H from the x equation, both monotonic) finds the solution, so a line that has one
is always solved. Handled before the iterations: a line so slack that some of it lies in a heap
(H = 0, the fairlead holds the hanging part only), and a fairlead right above its anchor. A line
stretched past its length is still an elastic catenary with little sag; only when no catenary
fits is it taken as a straight elastic bar, and an inextensible line that cannot reach is left
out with a note in the run's output rather than stopping the run.

Quasi-static means the line takes, at every instant, the shape of a line at rest: it gives the
mean and slowly varying tension well, but leaves out the line's own inertia and the water's drag
on it, which raise the tension peaks when the fairlead moves fast (Hall & Goupee 2015; the
advisor watches for it).

### Spring and taut line

```text
spring:      T = k (ℓ − ℓ₀) + c dℓ/dt          (tension only: T = max(T, 0), and 0 when ℓ ≤ ℓ₀)
taut line:   T = EA/L (ℓ − L) + c dℓ/dt  when ℓ > L, else 0 (slack); never below 0
```

ℓ is the distance from the anchor to the fairlead and dℓ/dt its rate (the fairlead's velocity
along the line). The force on the body is T along the line towards the anchor (a negative
tension, a spring pushing, away from it).

### Weight in water

Given as `weight`, or from the line's diameter d and density ρ_line in the setup's water:
w = (ρ_line − ρ_water) g π d²/4, with ρ_water and g from the free-surface physics.

### Without a run

`body.mooring_curve`, the Studio panel and the advisor take the body where it is drawn, at
rest:

* **Pretension**: each line's tension there.
* **Offset curve**: the lines' total force and moment about the CG, and each line's tension,
  with the body moved along x, y and up (orientation kept) by up to ± the largest offset; by
  default a tenth of the lines' mean depth (catenaries) or length (springs, taut lines), rounded
  down to 1, 2 or 5 times a power of ten (the panel says which).
* **Stiffness**: K_ij = −∂F_i/∂x_j by central differences with a step of a thousandth of the
  largest offset.
* **Periods on the lines**: T_i = 2π √(m / K_ii), the body's mass on the lines alone: no added
  mass and no water plane, which sets a floating body's heave period. They are what the
  advisor's time-step rule uses.

## What the run records

* `mooring.csv` in the run folder: the time, then per line its tension at the fairlead and at
  the anchor (N), the fairlead's position (m) and acceleration (m/s²), the length on the seabed
  (m), and whether it is slack (1/0) or, a catenary, pulled straight (1/0); a row at the start
  and one per time step. A comma in a line's name becomes a semicolon in the header.
* At the start, a note with each line's tension.
* At the end, a note per line: its largest tension and when, its share of the breaking load,
  its mean tension, the share of time steps it was slack (and how many times it took up its load
  again: snap loads) or pulled straight.

A run continued from a restart file starts a new `mooring.csv`.

## Checks

The case checks every line (`mooring.*` issues, on the body's **Mooring lines** node):

| Rule | When | Fix |
| --- | --- | --- |
| `mooring.body_fixed` | The body does not move | Make the body free to move |
| `mooring.no_free_surface` | No free-surface physics: the lines are not used | – |
| `mooring.numbers` | A number that is not finite | – |
| `mooring.length` | Length not above zero (a spring may have rest length 0) | – |
| `mooring.stiffness` | EA or a spring's stiffness not above zero | – |
| `mooring.damping`, `mooring.friction` | Negative damping or seabed friction | Set it to zero |
| `mooring.mbl` | A breaking load not above zero | Leave it out |
| `mooring.weight` | A catenary without a weight in water, or one that floats | – |
| `mooring.gravity` | A catenary in physics without gravity | Switch gravity on |
| `mooring.anchor_above_water` | The anchor above the still water | – |
| `mooring.swapped` | Fairlead far from the body and anchor near it | Swap anchor and fairlead |
| `mooring.fairlead_below` | A catenary's fairlead not above its anchor | – |
| `mooring.taut` | A catenary too short to hang: it starts stretched | Make it a taut line |
| `mooring.slack` | A catenary so long that part of it lies in a heap (info) | – |
| `mooring.taut_slack` | A taut line that starts slack (info) | – |

The checks that need the fairlead's position at the start (`fairlead_below`, `taut`, `slack`,
`taut_slack`) take the body where it is drawn; for a body with a launch they are skipped, as it
reaches the water elsewhere.

## Advisor rules

| Rule | Warns when | Source |
| --- | --- | --- |
| `bp.mooring.solver` | The lattice Boltzmann solver (lines left out); fix: the finite-volume solver, transient | FluidCraft (bodies move with the free-surface finite-volume solver only) |
| `bp.mooring.time_step` | Fewer than 20 time steps per period of the body on its lines (the set time step, or the latest run's largest); fix: half that period over 20 | Hughes 1987, ch. 9 (the trapezoidal rule lengthens a period by about (ωΔt)²/12); Faltinsen 1990, ch. 8 |
| `bp.mooring.mbl` | The largest tension of the latest run (else the pretension) times 1.70 above 0.95 × MBL (warning, consequence class 1); times 2.50 (information, class 2) | DNV-OS-E301 (2013), Ch. 2 Sec. 2, ULS partial safety factors for a quasi-static analysis, as reproduced in Bergdahl & Kofoed 2015, table 2-1 and eq. 2-2 |
| `bp.mooring.snap` | A line that went slack and took up its load again in the latest run, or a catenary pulled straight | Hsu, Thiagarajan, Hall, Macnicoll & Akers 2014; Hall & Goupee 2015 |
| `bp.mooring.quasi_static` | A catenary's fairlead accelerated above a tenth of gravity in the latest run; before a run in waves (information) | Hall & Goupee 2015; Masciola, Jonkman & Robertson 2014 |

DNV-OS-E301's factors for a dynamic analysis (1.10 on the mean and 1.50 on the dynamic tension
in class 1; 1.40 and 2.10 in class 2) are quoted in the rule's explanation; FluidCraft's lines
are quasi-static, so the rule uses the quasi-static factors. A short CFD run's largest tension
is not the extreme of a design storm; the rule says so.

## Verification and validation

* `motion/src/mooring/catenary.rs` (unit tests): the inverse of the elastic catenary in every
  branch and both friction cases, the classical hanging chain, the touchdown formulas, the
  stretch of the laid part, slack and vertical lines, a hard start, errors for bad input.
* `motion/src/mooring/mod.rs`: spring and damper loads and the moment about the CG, a taut line
  slack below its length, a mass on a spring decaying with the exact damped motion and period,
  the coupling-loop adapter against a direct integration, a spread mooring's symmetric,
  stiffening offset curve.
* `motion/tests/mooring.rs`: the static catenary against its exact solution (errors below
  1e-11) and the OC4-DeepCwind lines' surge period (a free decay within 0.1 % of 2π √(m/K)).
* `fv/tests/mooring.rs` (through the solver contract, 3 s with `--profile fast`): a slack rope
  leaves a free-surface run bit for bit as it is without one; a steady pull moves the body as the
  same force on its mass does; a spring pushes back with its own law.
* `api/tests/mooring_run.rs`: lines added by command hold a floating body in a VOF run; every
  tension in `mooring.csv` is the line's at the position `body.csv` records; the run notes and
  the advisor read the run; a case without lines writes no record and its motion is unchanged.
* Validation cases (`validation/`, status *not-validated*, each with a quick run on the tests
  above): `mooring-static-catenary` (exact solution) and `mooring-oc4-deepcwind-free-decay`
  (Robertson et al. 2014; reference periods still to be digitised).

## Limitations

* Catenary lines are quasi-static: no line inertia, no drag on the line, no lumped-mass or
  finite-element line dynamics; snap loads are flagged, not computed.
* The seabed is flat at each anchor's height; no sloping seabed, no clump weights or buoys on a
  line, no line-to-line contact.
* Only the first body of the setup moves in a run, so only its lines are used; the lines of
  other bodies are checked and shown but not run.
* No static equilibrium of a moored body with its hydrostatics without CFD; the periods on the
  lines leave out the water plane and added mass.
* Lines are renamed by removing and adding them; Studio names new lines.
* A run continued from a restart file starts a new `mooring.csv`.

## References

* Irvine, H. M. (1981). *Cable Structures*. MIT Press.
* Faltinsen, O. M. (1990). *Sea Loads on Ships and Offshore Structures*. Cambridge University
  Press, ch. 8.
* Jonkman, J. M. (2007). *Dynamics Modeling and Loads Analysis of an Offshore Floating Wind
  Turbine*. NREL/TP-500-41958, National Renewable Energy Laboratory, sec. 4.2.
* Peyrot, A. H. & Goulois, A. M. (1979). Analysis of cable structures. *Computers & Structures*
  10, 805–813.
* Hughes, T. J. R. (1987). *The Finite Element Method: Linear Static and Dynamic Finite Element
  Analysis*. Prentice-Hall, ch. 9.
* DNV (2013). *Offshore Standard DNV-OS-E301: Position Mooring*, Ch. 2 Sec. 2.
* Bergdahl, L. & Kofoed, J. P. (2015). *Simplified Design Procedures for Moorings of
  Wave-Energy Converters*. DCE Technical Report No. 172, Aalborg University.
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Hsu, W., Thiagarajan, K. P., Hall, M., Macnicoll, M. & Akers, R. (2014). Snap loads on
  mooring lines of a floating offshore wind turbine structure. OMAE2014-23587.
* Masciola, M., Jonkman, J. & Robertson, A. (2014). Extending the capabilities of the Mooring
  Analysis Program: a survey of dynamic mooring line theories for integration into FAST.
  OMAE 2014, NREL/CP-5000-61159.
* Robertson, A., Jonkman, J., Masciola, M., Song, H., Goupee, A., Coulling, A. & Luan, C.
  (2014). *Definition of the Semisubmersible Floating System for Phase II of OC4*.
  NREL/TP-5000-60601.
