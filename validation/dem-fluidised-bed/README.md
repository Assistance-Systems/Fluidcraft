# CFD-DEM fluidised bed of glass beads in a liquid: pressure drop, minimum fluidisation and bed expansion (`dem-fluidised-bed`)

## Purpose
A fluidised bed is the standard test of coupling the DEM to a flow (CFD–DEM): a liquid or gas
flowing up through a bed of particles lifts it once the drag carries the bed's weight less
buoyancy. Below that, the packed bed resists the flow as Ergun's equation says and rests on its
floor; above, the pressure drop across the bed stays at its buoyant weight per unit area and the
bed expands with the flow. The case checks FluidCraft's coupling (drag with Di Felice's voidage
correction, buoyancy, two-way momentum exchange, contacts with the walls) on that behaviour.

**Status: not validated** (December 2026). One target of the full run is met and one is missed:

* **Minimum fluidisation: 15.8 mm/s, 3.0 times Ergun's and 4.5 times Wen and Yu's (missed).** The
  drag in FluidCraft's coupling has to carry the bed's whole buoyant weight, where the model it
  uses (Di Felice's) expects the voidage times it.
* **Pressure drop of the fluidised bed: 0.985 to 0.997 of the buoyant weight per unit area** at 20
  to 40 mm/s (the target is 1 within 5 %, met).

The momentum balance of the coupling holds: the pressure drop and the walls' load add up to the
buoyant weight to within 0.2 % at every velocity.

## Reference
* Momentum balance of a fluidised bed (exact): above minimum fluidisation the drag on the
  particles equals their weight less buoyancy, and the pressure drop across the bed is that per
  unit area. See e.g. Kunii, D. and Levenspiel, O. (1991). Fluidization Engineering, 2nd ed.
  Butterworth–Heinemann.
* Ergun, S. (1952). Fluid flow through packed columns. Chemical Engineering Progress 48(2),
  89–94: the pressure drop of a packed bed; set equal to the bed's buoyant weight it gives the
  minimum fluidisation velocity. Wen, C.Y. and Yu, Y.H. (1966). A generalized method for predicting the minimum
  fluidization velocity. AIChE Journal 12(3), 610–612: a correlation of it.
* Richardson, J.F. and Zaki, W.N. (1954). Sedimentation and fluidisation: Part I. Transactions
  of the Institution of Chemical Engineers 32, 35–53: the expansion of liquid-fluidised beds,
  u / u_t = ε^n, with u the superficial velocity, u_t a particle's terminal velocity and n
  depending on the particle Reynolds number and the column's size; from experiments.
* Di Felice, R. (1994). The voidage function for fluid–particle interaction systems.
  International Journal of Multiphase Flow 20(1), 153–159: the voidage correction of the drag
  used by FluidCraft's DEM, fitted to fixed and fluidised beds and suspensions.

Data in reference.csv: the two exact momentum balances, as ratios to the bed's buoyant weight, and
the minimum fluidisation velocities of Ergun and of Wen and Yu. Measured pressure drops and bed
expansions of glass beads fluidised by a liquid (for example the experiments Richardson and Zaki
correlate) are still to be digitised, with their table and figure numbers.

**What to compare:** the pressure drop across the bed against the superficial velocity (rising as
Ergun's equation below minimum fluidisation, flat at the buoyant weight per unit area above it);
the minimum fluidisation velocity; the bed's voidage (or height) against the superficial
velocity, against Richardson and Zaki's correlation and the measurements.

## The full run
`fluidised_bed_pressure_drop_and_minimum_fluidisation` (api/tests/dem_fluidised_bed.rs, release
build, about 40 minutes on a shared desktop computer): the finite-volume solver and the DEM,
coupled both ways.

* A column of 20 × 20 × 120 mm on 3 × 3 × 20 cells, slip walls for the liquid, a velocity inlet at
  its foot (uniform, standing in for the distributor) and a pressure outlet at its top; the beads
  touch the walls and the inlet face.
* 2300 glass beads of 2 mm (2500 kg/m³) in a liquid of 1000 kg/m³ and 0.01 Pa s, filled and
  settled under gravity to a bed 42.0 mm high at a voidage of 0.427. Soft glass (E = 2·10⁶ Pa,
  ν = 0.25, restitution 0.9, friction 0.3, rolling friction 0.01).
* Twelve superficial velocities from 2 to 40 mm/s, 2 s each in steps of 1 ms, averaged over the
  last 0.5 s. The liquid starts as a plug at the inlet's speed (a new case's flow starts at the
  wind tunnel's speed along x, which a closed column keeps as a swirl: set the initial velocity).
* The pressure drop is the mean pressure on the inlet face (which includes the half cell of the
  beads' force in front of it) less the mean of the top cell layer.

## The quick run: a bed floats on the drag of an upward flow
`a_bed_floats_on_the_drag_of_an_upward_flow` (particles/tests/dem.rs): 60 glass beads of 2 mm
(2500 kg/m³) in a liquid of 1000 kg/m³ and 0.1 Pa s that flows up through an 8 × 8 × 80 mm
column of 1 × 1 × 10 cells at a given speed. The liquid's velocity is given, not solved, so the
test isolates the drag, the voidage correction and the contacts; the force on the beads is read
from what the liquid loses through the two-way coupling, cell by cell. The beads are soft
(E = 2·10⁶ Pa, ν = 0.25, restitution 0.5, friction 0.3). Two runs of 0.3 s in steps of 5 ms,
averaged over the last 0.1 s:
* fluidised: the liquid at a third of a bead's Stokes settling speed (33 mm/s), the beads filled
  loosely to 16 mm (about a quarter solids, where such a bed floats): the drag must carry the
  beads' weight less buoyancy within 10 %, the walls under 10 % of it;
* packed: the liquid at a 3000th of the settling speed, the beads settled into a packed bed
  first: the drag must stay under 20 % of the buoyant weight, and drag and walls together carry
  it within 5 %.

## Results

Quick run:

| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick, fluidised | drag / buoyant weight; walls / buoyant weight | 0.935; 0.066 | 1 (exact); 0 |
| quick, packed | drag / buoyant weight; (drag + walls) / buoyant weight | 0.003; 1.000 | small; 1 (exact) |

Full run (pressure drop and the beads' force on the walls and the floor, over their buoyant
weight; averages over the last 0.5 s):

| U, mm/s | Pressure drop | Walls | Bed height, mm |
|---|---|---|---|
| 2 | 0.137 | 0.863 | 42.1 |
| 4 | 0.268 | 0.732 | 42.1 |
| 6 | 0.396 | 0.604 | 42.1 |
| 8 | 0.523 | 0.477 | 42.2 |
| 10 | 0.654 | 0.346 | 42.3 |
| 12 | 0.773 | 0.226 | 42.5 |
| 14 | 0.886 | 0.115 | 42.7 |
| 16 | 0.962 | 0.037 | 43.2 |
| 20 | 0.985 | 0.014 | 45.3 |
| 25 | 0.989 | 0.009 | 49.0 |
| 30 | 0.995 | 0.007 | 52.9 |
| 40 | 0.997 | 0.004 | 59.8 |

| Metric | FluidCraft | Reference | |
|---|---|---|---|
| pressure drop at 20, 25, 30, 40 mm/s over the buoyant weight per area | 0.985, 0.989, 0.995, 0.997 | 1 (exact) | within 1.5 % |
| pressure drop plus walls' load over the buoyant weight, all velocities | 0.998 to 1.002 | 1 (exact) | momentum is conserved |
| cells' mean velocity over the superficial velocity, each of 20 layers, all velocities | 0.98 to 1.02 | 1 (continuity) | |
| minimum fluidisation velocity | 15.8 mm/s (fit of the six packed points) | 5.2 mm/s (Ergun at voidage 0.427), 3.5 mm/s (Wen & Yu) | **3.0 and 4.5 times too high** |
| bed height at 40 mm/s | 59.8 mm (voidage 0.60) | Richardson & Zaki | not compared |

At 20 mm/s a quarter of the time step (0.25 ms) changes little: 1.007 and −0.006. The other
velocities were not repeated at a shorter step.

### Why the minimum fluidisation velocity is high
**The drag lifts more than it should.** The flow equations carry no volume fraction. The beads get
the hydrostatic part of the pressure force (their buoyancy) but not the rest of it, so the drag
alone has to lift their buoyant weight, W′. With a volume fraction in the equations the pressure
gradient would carry the share 1 − ε of that weight and the drag only ε W′. Di Felice's correction
is written for the second balance: it gives Richardson and Zaki's expansion exponent with ε W′ in
creeping and in inertial flow, and not with W′. At a uniform voidage of 0.427 its formula reaches
W′ at 14.8 mm/s and ε W′ at 6.3 mm/s; the run's 15.8 mm/s is near the first. A trial in the same
harness with the drag divided by ε (a temporary change, not in the code) had the flow's drag carry
(one less the walls' share) 0.26, 0.51, 0.74, 0.96 and 0.94 of the weight at 2, 4, 6, 8 and
10 mm/s: fluidisation near 8 mm/s, 1.5 times Ergun's. The trial was not repeated with other
settings, and it was made while the cells at the bed's ends were still too slow (below).

### The cell velocities at the bed's ends
The beads feel the cell velocities. While their force was a force in the cells only, those in the
lowest layer had 0.35 to 0.54 of the superficial velocity, and those in the top layer of a packed
bed 0.49 to 0.60 of it: the minimum fluidisation velocity was then 17.8 mm/s and the fluidised
pressure drop 0.93 to 0.95 of the weight. The force now acts through the faces, where the pressure
equation balances it (docs/models/particles.md), and every layer has the superficial velocity.

## Tolerances
See tolerances.toml. Quick run: 10 % fluidised, where the loose fill is still expanding into its
floating state after 0.3 s, and 5 % packed, a static balance missed only by the beads' remaining
motion. Full run: asserted, the pressure drop and the walls' load adding up to the buoyant weight
within 0.5 %. The targets, a fluidised pressure drop within 5 % of the buoyant weight per unit area
and a minimum fluidisation velocity near Ergun's or Wen and Yu's, are printed, not asserted.

## Known limitations
The flow equations carry no volume fraction: the liquid does not see the room the beads take,
only their drag (two-way) and the voidage in the drag law, so the interstitial velocity and the
displaced volume of a dense bed are not in the flow. The voidage of a cell is from the beads
whose centres lie in it (no smoothing), so cells must be several bead diameters wide. The
coupling is explicit: the drag of one flow step is applied in the next. Di Felice's correction
was fitted mostly to expanded beds and suspensions; in a packed bed its drag can differ from
Ergun's, which moves the minimum fluidisation velocity.

## How to run
`cargo xtask validate dem-fluidised-bed` (quick tier, under a second), or with `--tier full`
(about 40 minutes), or
`cargo test --release -p fluidcraft-api --test dem_fluidised_bed -- --ignored --nocapture`.

## Sources (clean-room)
The papers above; the DEM's contact law from Tsuji, Y., Tanaka, T. and Ishida, T. (1992).
Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal pipe.
Powder Technology 71(3), 239–250. No code of other DEM or CFD programs was used.
