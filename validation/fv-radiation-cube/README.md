# Radiation in a cubic enclosure of hot absorbing gas (`fv-radiation-cube`)

## Purpose
Three-dimensional radiation in a participating medium: the classical benchmark of a cube of hot
gray gas inside cold black walls, which discrete-ordinates and finite-volume radiation methods
are measured on. It checks FluidCraft's 3D sweeps over unstructured cells, the level-symmetric
S4 and S8 sets, P-1 in 3D, and energy conservation between the gas and the walls.

## Reference
* Fiveland, W. A. (1984), *Discrete-ordinates solutions of the radiative transport equation for
  rectangular enclosures*, J. Heat Transfer 106(4), 699–706: S_N solutions for the cube and
  comparisons with exact results.
* Kim, S. H. & Huh, K. Y. (2000), *A new angular discretization scheme of the finite volume
  method for 3-D radiative heat transfer in absorbing, emitting and anisotropically scattering
  media*, Int. J. Heat Mass Transfer 43, 1233–1242: the same cube, centreline wall fluxes
  against a reference solution.
* Kind: numerical benchmark against exact (integral) solutions. The centreline profiles are in
  figures and are **still to be digitised** into reference.csv.

## Set-up
* Cube of side 1 m; gray gas, κ = 1 1/m, no scattering, n = 1, at 1000 K; walls black at 0 K.
* Mesh: 7 × 7 × 7 uniform hexahedra (quick tier), so that a face sits at each wall's centre.
* Models: P-1 (Marshak's condition), discrete ordinates S4 (24 directions) and S8 (80).
* Test: `cubic_enclosure_of_hot_gas` in `fv/tests/radiation.rs`.

## Results
7³ cells, q/(σT⁴):

| Model | Mean over a wall | At a wall's centre |
|---|---|---|
| P-1 | 0.4722 | 0.5498 |
| S4 | 0.4406 | 0.5264 |
| S8 | 0.4397 | 0.5133 |

All six walls agree to round-off, the walls take what the gas emits net, and the centre flux
stays below the isothermal slab's 0.78062 at the same optical thickness. P-1 gives about 7 %
more at the centre than S8.

## Tolerances
Symmetry to 1e-9, energy to 1e-5, and the bounds in tolerances.toml. No accuracy tolerance until
the reference profile is digitised.

## Known limitations
* No comparison with the published centreline flux yet.
* 7³ cells is coarse: the step scheme's false scattering and the ray effect of S4 both show at
  this resolution (see the advisor rules `bp.radiation.ray_effect` and
  `bp.radiation.false_scattering`).

## How to run
`cargo xtask validate fv-radiation-cube` (quick tier; well under a second of solving).

## Sources (clean-room)
Fiveland (1984) and Kim & Huh (2000), above; Modest (2013), *Radiative Heat Transfer*, 3rd ed.
(the discrete ordinates method; the P_N approximation); Chai, Lee & Patankar (1993), *Ray effect
and false scattering in the discrete ordinates method*, Numer. Heat Transfer B 24(4), 373–389.
