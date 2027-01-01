# Air between a warm and a cold wall, on a lattice (`lbm-heated-cavity`)

## Purpose
Heat lifts air, the air goes round, and it takes heat along. This case checks all three in the lattice Boltzmann solver
([Smoke, gas and heat](../../docs/models/lattice-gas.md)): what goes through a wall that is kept warm, how the stream takes it
along and how it spreads by itself, and the lift it gives. A room full of air between a warm wall and a cold one is the common
test of this. [`fv-heated-cavity`](../fv-heated-cavity/README.md) holds the finite-volume solver against the same square room.

## Reference
* **A square room:** G. de Vahl Davis (1983), Natural convection of air in a square cavity: a bench mark numerical solution.
  *International Journal for Numerical Methods in Fluids* 3, 249–264.
* **A cube:** E. Tric, G. Labrosse & M. Betrouni (2000), A first incursion into the 3D structure of natural convection of air in
  a differentially heated cubic cavity, from accurate numerical solutions. *International Journal of Heat and Mass Transfer* 43,
  4043–4056.

Kind: numerical benchmark solutions, given to four and five digits. `reference.csv` has the numbers.

## Set-up
* The wall at x− is warm and the one at x+ cold. The floor, the roof and, in the cube, the two other sides let no heat through. In
  the square room the two other sides are periodic, so it goes on for ever that way.
* Air as a fluid of one density that heat lifts (Boussinesq), Prandtl number 0.71. The speed that the whole difference in heat
  gives over the height of the room is 0.1 cells a step.
* 32 cells between the walls at the Rayleigh number 10⁴, 48 at 10⁵ and 80 at 10⁶.
* The run goes on until the heat that crosses the middle of the room changes by less than 10⁻⁵ of itself in the time that the
  fastest air takes from wall to wall.

## Results

The Nusselt number, which is how many times more heat goes across than through air at rest:

| room | Rayleigh number | cells between the walls | collision | Nusselt number | reference | error |
|---|---|---|---|---|---|---|
| square | 10⁴ | 32 | TRT | 2.241 | 2.243 | −0.1 % |
| | 10⁴ | 32 | cumulant | 2.226 | 2.243 | −0.8 % |
| | 10⁵ | 48 | TRT | 4.528 | 4.519 | +0.2 % |
| cube | 10⁴ | 32 | TRT | 2.046 | 2.054 | −0.4 % |
| | 10⁴ | 32 | cumulant | 2.030 | 2.054 | −1.2 % |
| | 10⁵ | 48 | TRT | 4.351 | 4.337 | +0.3 % |
| | 10⁵ | 48 | cumulant | 4.272 | 4.337 | −1.5 % |

The cube at the Rayleigh number 10⁶ (full tier) has not been run yet.

## Tolerances
Within 3 % of the reference. The tests assert it.

## Known limitations
Laminar flow and flat walls that lie along the cells. The model's turbulent spread is held against measurements in
[`lbm-prairie-grass`](../lbm-prairie-grass/README.md).

## How to run
`cargo xtask validate lbm-heated-cavity --tier quick` (seconds) runs the square room, `--tier standard` the cube (40 minutes with
two threads), and `--tier full` the cube with the thinnest layers of warm air at its walls.
