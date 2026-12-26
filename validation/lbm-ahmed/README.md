# The Ahmed body, a car made simple, on a lattice with the law of the wall (`lbm-ahmed`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
The flow round a car leaves it at sharp edges behind, and the layer of slow air on it is thinner than any cell a lattice
round the whole car can have. This case checks what the lattice makes of the forces then: with walls that take the friction
of [the law of the wall](../../docs/models/lattice-wall-law.md), and with walls that hold the air.

## Reference
Measurements in wind tunnels of the body of Ahmed, Ramm & Faltin (1984) with a slant of 25° at its back, on which the air comes
back to the body, and with one of 35°, on which it does not:

* Meile et al. (2011), figure 4, at 40 m/s, a Reynolds number of 2.78·10⁶ by the length: a drag coefficient of 0.299 and a lift
  coefficient of 0.345 at 25°, and 0.279 and 0.004 at 35°. What the four legs feel is taken off. The fine simulation of Ashton
  et al. (2024), without the legs as here, gives 0.285 and 0.343 at 25°.
* Ahmed, Ramm & Faltin (1984) at 60 m/s: a drag coefficient of 0.285 at 25°, of which the nose has 0.020, the slant 0.140, the
  base 0.070 and the friction 0.055 (as given in table 1 of COMSOL's description of the same case), and 0.260 at 35°.

Kind: experiment. The numbers are published ones, typed in.

## Set-up
* The body is 1.044 m long, 0.389 m wide and 0.288 m high. The edges of its nose are rounded with a radius of 0.1 m, its
  slant is 0.222 m long, and it stands 0.05 m over the ground without its four legs.
* Air at 40 m/s, a Reynolds number of 2.78·10⁶ by the length.
* The tunnel is 1.87 m wide and 1.4 m high, as the open test section of Lienhart & Becker (2003), 1.5 m before the body and
  3 m behind it. Its sides and top are mirrors, and its floor is a wall that stands still.
* 32 cells across the body, each 12 mm, in two boxes inside each other: 0.4 of the body's length to each side and 1.0 behind
  it. The cells are twice as large in the outer box and four times outside, 0.64 million in all.
* Large-eddy simulation (Smagorinsky, C_s 0.14) with the cumulant collision, in single precision. The walls take the friction
  of Reichardt's law (1951) for the speed two cells out, which is about 3000 times ν/u_τ from the wall.
* The run starts from an even wind and goes two ways through the tunnel. The means are over the second.

## Results
Measured 2026-12-26 on the processor. A slant of 25°:

| | Measured | Law of the wall, 32 cells | Walls that hold the air, 32 cells |
|---|---|---|---|
| C_D | 0.299 (Meile), 0.285 (Ahmed) | **0.268** (−10 %) | 0.715 (+139 %) |
| of it the nose | 0.020 | 0.084 | 0.552 |
| the slant | 0.140 | 0.094 | 0.045 |
| the base | 0.070 | 0.059 | 0.065 |
| the friction on the rest | 0.055 | 0.030 | 0.052 |
| C_L | 0.345 (Meile) | 0.198 (−43 %) | 0.303 (−12 %) |

The drag comes out near the measured one in part because errors cancel. The nose feels four times as much as was measured, and
the slant, the base and the friction on the sides, the roof and the underside feel too little.

The means are over the time that the wind takes through the tunnel once, and the drag swings between 0.19 and 0.35 in it. The same
run gave 0.285 before a change to the solver that touches a few cells only, so about 0.02 of the drag is luck.

**A slant of 35°**, on the same cells with the law of the wall:

| | Measured | Law of the wall, 32 cells |
|---|---|---|
| C_D | 0.279 (Meile), 0.260 (Ahmed) | 0.323 (+16 %) |
| C_L | 0.004 (Meile) | 0.356 |

This one is wrong. At 35° the air leaves the body at the edge between the roof and the slant, and the lift is gone. In the run it
stays on the slant and pulls at it, as at 25°. On 32 cells the lattice does not tell which of the two happens.

## Tolerances
In `tolerances.toml`; the tests assert them. The drag may be 15 % off, the spread that good simulations of this body have. The
lift is shown and not judged.

## Known limitations
* **The parts of the drag are not right, only their sum.** The edges of the nose are 8 cells in radius. The turbulence model's own
  viscosity costs the air some of its speed as it goes round them, so the low pressure that should pull the nose forward is too
  weak.
* **The lift is too low.** On a slant of 25° the air comes back to the body between two strong vortices from its side edges, and
  pulls at it. Only a few cells lie across them here, and the slant is pulled too little.
* **The friction is too low.** The law takes the speed 30 mm out. By the formula for a flat plate the layer of slow air on the body
  is 10 to 20 mm thick, so the air has all its speed there, and the law gives the friction of a thicker layer.
* The forces by surface are sums over the links of the lattice that meet each surface. At the edges between surfaces they are
  0.02 or so uncertain. Their sum is not.

## How to run
`cargo xtask validate lbm-ahmed --tier standard` for the run on 32 cells (half an hour on four cores). `--tier full` adds walls
that hold the air, and with `--gpu` the run on 64 cells, about 5 million in all.

## Sources (clean-room)
* Ahmed, S. R., Ramm, G. & Faltin, G. (1984), Some salient features of the time-averaged ground vehicle wake, SAE Technical
  Paper 840300, [doi 10.4271/840300](https://doi.org/10.4271/840300).
* Meile, W., Brenn, G., Reppenhagen, A., Lechner, B. & Fuchs, A. (2011), Experiments and numerical simulations on the
  aerodynamics of the Ahmed body, *CFD Letters* 3(1), 32–39.
* Ashton, N. et al. (2024), AhmedML: High-fidelity computational fluid dynamics dataset for incompressible, low-speed bluff
  body aerodynamics, [arXiv 2407.20801](https://arxiv.org/abs/2407.20801).
* Lienhart, H. & Becker, S. (2003), Flow and turbulence structure in the wake of a simplified car model, SAE Technical Paper
  2003-01-0656, [doi 10.4271/2003-01-0656](https://doi.org/10.4271/2003-01-0656). The size of its test section is from
  Krajnović & Davidson (2005), Flow around a simplified car, part 1, *J. Fluids Eng.* 127, 907–918,
  [doi 10.1115/1.1989371](https://doi.org/10.1115/1.1989371).
* COMSOL, [Airflow Over an Ahmed Body](https://doc.comsol.com/5.6/doc/com.comsol.help.models.cfd.ahmed_body/models.cfd.ahmed_body.pdf),
  table 1 (the parts of the measured drag).
* Reichardt, H. (1951), Vollständige Darstellung der turbulenten Geschwindigkeitsverteilung in glatten Leitungen, *Z. angew.
  Math. Mech.* 31, 208–219.
