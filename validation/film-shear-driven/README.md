# Liquid film driven by the gas's shear: the Couette film (exact) (`film-shear-driven`)

## Purpose
A film on a level wall moved only by the gas over it: the case where the coupling between the
flow and the film matters most. The flow's wall shear stress goes to the film after every
iteration; the film's velocity across its thickness is then linear (a Couette flow), and its mean
velocity τh/(2μ). The case checks the hand-over of the gas's shear face by face, and the film
leaving the wall at an open edge where the gas pushes it.

## Reference
Exact solution of the lubrication equations with a shear τ on the film's surface and no force
along the wall (Oron, Davis & Bankoff 1997, Rev. Mod. Phys. 69, 931–980, §II): u(y) = τy/μ, so

    q = τ h² / (2μ),   h = (2 μ q / τ)^(1/2),   Ū = τ h / (2μ),   u_s = τ h / μ

Kind of reference: exact. reference.csv holds the values for τ = 0.5 Pa and q = 2 × 10⁻⁶ m²/s.

## Set-up
* Geometry: a 2D channel 1.2 m × 0.3 m, 0.1 m deep, on 12 × 6 cells; air in at 1 m/s on the
  left, a pressure outlet on the right, the floor (*Liquid film* ticked, 0.1 mm at the start)
  below and the roof above.
* Physics: air, steady laminar, gravity off (only the gas moves the film); water film.
* Run: 20 iterations; the film's velocity is compared with τh/(2μ) on every floor face, with the
  wall shear stress of the flow on that face; then the film is settled.
* A second run takes the film alone: a level plate 5 cm long on 5, 20 and 80 faces, 0.5 Pa of
  shear given on every face and 2 × 10⁻⁶ m²/s fed in at one end, settled.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (12 faces) | mean film velocity on every face | within 10⁻³ of τh/(2μ) | exact |
| quick | where the settled film goes | out at the outlet | – |
| given shear, on 5, 20 and 80 faces | h, Ū, u_s for τ = 0.5 Pa, q = 2 × 10⁻⁶ m²/s, on every face | within 10⁻⁵ | 8.94427 × 10⁻⁵ m, 0.0223607 m/s, 0.0447214 m/s |

The number of faces makes no difference: a film of even thickness has no error of its own to lose.

## Tolerances
10⁻³: the gas's pressure, which falls along the channel, pushes the film as well as its shear
(the film's driving force includes the pressure gradient along the wall); here that part is a
few parts in ten thousand of the shear's. With the shear given nothing else pushes, and 10⁻⁵ is
the settling tolerance of a steady film.

## Known limitations
The film does not act on the gas: its surface moves, but the gas sees a wall at rest, so the
shear it gives is that over a dry wall. For films much slower than the gas, as here, this is a
small error; the run with a given shear tests the film alone. A film under a gas whose wall
shear is known (Blasius's plate) is a planned run.

## How to run
`cargo xtask validate film-shear-driven` (quick tier, under a second), or
`cargo test -p fluidcraft-fv --test film gas_shear_drives_the_film` and
`cargo test -p fluidcraft-fv --test film a_given_shear_settles_the_couette_film`.

## Sources (clean-room)
Oron, Davis & Bankoff (1997) as above; the depth-averaged film equations of the Eulerian wall
film (ANSYS Fluent Theory Guide) and of O'Rourke & Amsden (1996), SAE 961961, as concepts. No
code of other CFD programs was used.
