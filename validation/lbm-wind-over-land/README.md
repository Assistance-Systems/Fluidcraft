# A wind with gusts over flat land in the lattice Boltzmann solver (`lbm-wind-over-land`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the [gusts in the wind of the lattice Boltzmann solver](../../docs/models/gusts.md) and the friction of the ground
that goes with them. With nothing in its way a wind over even land is the same everywhere: it must go on through the
tunnel with the mean, the swings and the stress it came in with. A tunnel that does not hold its own wind gives every
building in it another wind than the land has.

## Reference
Exact for the mean: the wind over even land is the same at every place along it (Richards & Hoxey 1993), here the log law
it came in with. The stress −u′w′ is the square of the friction velocity u* at every height near the ground. For the swings
the reference is the wind over land as it has been measured: standard deviations of 2.4, 1.9 and 1.25 times u* along the
wind, across it, and up and down (Panofsky & Dutton 1984).

Kind: analytical, and measured values for the swings.

## Set-up
* A wind of 8 m/s at 10 m over land with the roughness length z₀. It comes in with the gusts of that land; the setting is
  empty (`gusts = {}`).
* The ground is a wall with the same roughness length, and the sides and the top are mirrors. A tunnel needs a part, so a
  wall one cell high and eight wide stands behind the last place that is looked at, after 85 % of the length.
* Large-eddy simulation (Smagorinsky). The wind passes through the tunnel five times (four times with the finest cells), and
  the numbers are taken over the last half of that and across the tunnel.
* The wind is looked at in six places: at the inlet and 5, 12, 25, 45 and 70 % down the tunnel.

| Cells | Land | Tunnel | |
|---|---|---|---|
| 5 m | z₀ = 0.3 m, fields with scattered houses | 250 × 150 × 120 m, 37 440 cells | cells for a wind farm or a large site |
| 2 m | z₀ = 0.5 m, a suburb | 160 × 80 × 80 m, 131 200 cells | cells that see a house |
| 0.6 m | z₀ = 0.5 m, a suburb | 90 × 24 × 24 m, 243 200 cells | cells that see the wind where people walk |

## Results
The mean of the wind over that of the land, the lowest and the highest of the six places:

| Cells | In the lowest layer | In the second | In the third | Above |
|---|---|---|---|---|
| 5 m | 1.000–1.055 (2.5 m up) | 0.974–1.007 (7.5 m) | 1.001–1.030 (12.5 m) | 0.999–1.020 |
| 5 m, cumulant collision | 0.972–1.000 | 0.968–1.001 | 1.003–1.030 | 0.998–1.024 |
| 2 m | 0.958–1.050 (1 m up) | 0.947–1.016 (3 m) | 0.984–1.023 (5 m) | 0.977–1.035 |
| 0.6 m | 0.794–1.047 (0.3 m up) | 0.888–1.009 (0.9 m) | 0.934–1.041 (1.5 m) | 0.940–1.038 |

The standard deviations and the stress 45 % down the tunnel, over u* and its square:

| Cells | Up from the ground | Along the wind | Across it | Up and down | Stress |
|---|---|---|---|---|---|
| Over land | | 2.4 | 1.9 | 1.25 | 1 |
| 5 m | 12.5 to 57.5 m | 2.12–2.25 | 1.40–1.65 | 1.11–1.48 | 1.15–1.37 |
| 5 m, cumulant collision | 12.5 to 57.5 m | 2.02–2.22 | 1.35–1.63 | 1.02–1.42 | 1.02–1.27 |
| 2 m | 5 to 23 m | 1.93–2.22 | 1.28–1.62 | 1.00–1.38 | 0.78–1.13 |
| 0.6 m | 2.7 to 6.9 m | 1.59–1.87 | 1.33–1.56 | 1.09–1.37 | 0.57–0.82 |

The wind keeps its profile: over the fields and over the suburb it is within 6 % of the land's at every height, in every
place. The ground takes off it what the gusts bring down, and neither runs away from the other. Where people's heads are,
1.5 m up on the finest cells, it is within 7 %.

The two lowest layers of the finest cells are 0.3 and 0.9 m up, less than two roughness lengths. There the wind of a suburb is
what its hedges and houses make it, and they are not in the model. It is up to a fifth too weak there. The swings along the
wind come out lower in that tunnel, since eddies longer than half its width do not fit in it.

These numbers are one set of gusts, passed a whole number of times. Another set, with another `seed`, moves the mean near the
ground by up to some 5 %.

## Tolerances
In [tolerances.toml](tolerances.toml), wider for the lowest layers and the finer cells; the tests assert them. The swings must
be within about a third of those over land, and the stress between 0.4 and 1.6 of u*².

## Known limitations
* Wind over even land only: no hills, no heat, no change from one kind of land to another.
* The place in the lowest layers of cells is the worst, and it is the one people walk in. Take at least three cells below the
  height you ask about.
* The swings follow the length of the run: the slowest ones pass only a few times. All of them pass a whole number of times over
  the part of the run that is looked at, so the mean at the inlet is the land's, but the largest swirls are few.
* The turbulence of real wind is longer than these tunnels are wide. A gust that lasts for minutes is not in them.

## How to run
`cargo xtask validate lbm-wind-over-land` runs the cells of 5 m, and with `--gpu` the graphics card against the processor.
`--tier standard` adds the cells of 2 m (some minutes), `--tier full` those of 0.6 m (a quarter of an hour).

## Sources
* P. J. Richards & R. P. Hoxey (1993), Appropriate boundary conditions for computational wind engineering models using the k-ε
  turbulence model. *J. Wind Eng. Ind. Aerodyn.* 46–47, 145–153.
* H. A. Panofsky & J. A. Dutton (1984), *Atmospheric Turbulence*. Wiley.
