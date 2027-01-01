# Cylinder that turns in a stream (`fv-cylinder-spinning`)

Full write-up: [VALIDATION.md, a cylinder that turns in a stream](../../VALIDATION.md#rotating-parts-a-cylinder-that-turns-in-a-stream).

## Purpose
A cylinder that turns in a stream is pushed across it: the lift of Magnus, that Flettner's rotor ships sail by and that bends the path of a ball
with spin. The case exercises a wall that turns on its own (**Motion: Rotating** on a wall) in a flow that the wall's speed rules: three and four
times as fast as the stream comes. Lift, drag and torque all hang on how well the friction at the wall is carried out into the rounds of fluid
that go with it.

## Reference
Two published calculations of the steady laminar flow, by other methods:

* S. Mittal and B. Kumar, "Flow past a rotating cylinder", J. Fluid Mech. 476 (2003) 303–334: finite elements.
* J. C. Padrino and D. D. Joseph, "Numerical study of the steady-state uniform flow past a rotating cylinder", J. Fluid Mech. 557 (2006)
  191–223: finite volumes on rings of cells, tables 2, 4 and 9.

They agree on the lift at Re 200 to 0.3 %. The drag is the small rest of a pressure and a friction of about 0.7 each that pull against each other,
and there they are up to 0.07 apart at three and four times the stream's speed. reference.csv has the numbers, typed in from the tables of the
second paper, which has those of the first beside its own.

## Set-up
`fv/tests/spinning_cylinder.rs`: rings of cells round a cylinder of diameter d, the stream coming in through the half of the outer circle that lies
ahead and leaving through the half behind (pressure 0). Steady, laminar, Re = Ud/ν of 200, 400 and 1000. Above about twice the stream's speed at
the surface no vortices are shed, and the flow is steady.

The outer circle is 400 diameters away. A body with that much lift bends the stream far out: at a distance R it would lean by C_L d/(4πR), and the
circle, which holds it straight, gets a lift that is as much askew, so a drag of C_L² d/(4πR). With four times the stream's speed that is 0.25 on a
circle 100 diameters out and 0.06 at 400. Runs with both circles were 0.182 apart in drag, as it says, and the same in lift and torque.

## Results
C_L = L / (½ρU²d), C_D = D / (½ρU²d), C_T = T / (½ρU²d²), for a metre of cylinder.

| Re | Surface over stream | Cells | C_L | Published | C_D | Published | C_T | Published |
|---|---|---|---|---|---|---|---|---|
| 200 | 3 | 6 000 | 10.42 | 10.34 (+0.7 %), 10.37 (+0.5 %) | 0.002 | 0.012, 0.035 | 0.352 |  |
| 200 | 3 | 13 680 | 10.36 | 10.34 (+0.1 %), 10.37 (−0.1 %) | 0.023 | 0.012, 0.035 | 0.348 |  |
| 200 | 4 | 13 680 | 17.63 | 17.58 (+0.3 %), 17.60 (+0.2 %) | −0.086 | −0.124, −0.055 | 0.454 | 0.453 (+0.2 %) |
| 400 | 4 | 13 680 | 18.11 | 18.06 (+0.3 %) | −0.050 | −0.084 | 0.277 | 0.275 (+0.6 %) |
| 1000 | 3 | 13 680 | 10.63 | 10.60 (+0.2 %) | −0.011 | −0.016 | 0.120 | 0.118 (+1.6 %) |

The first of two published numbers is that of Padrino and Joseph, the second that of Mittal and Kumar.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* Two dimensions and laminar. A Flettner rotor on a ship runs at a Reynolds number of a million, with its ends in the wind; nothing here says how
  well that goes.
* The drag is held to 0.08, which is all of it: at these speeds it is next to nothing. What the outer circle adds (0.02 with three times the
  stream's speed, 0.06 with four) is part of that.
* At five times the stream's speed and Re 200 the steady solver does not settle on this grid. Mittal and Kumar found the flow unsteady again
  between 4.34 and 4.70 times.

## How to run
`cargo xtask validate fv-cylinder-spinning` runs the coarse rings (ten seconds on one core), `--tier standard` the four flows as well (six minutes).

## Sources (clean-room)
The two papers above, for their numbers: <https://dept.aem.umn.edu/~./faculty/joseph/archive/docs/921-JFM-FINAL.pdf> and
<https://repository.ias.ac.in/24676/1/316.pdf>. docs/models/rotating-frames.md.
