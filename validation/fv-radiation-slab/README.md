# Radiation through a gray slab: isothermal emission and radiative equilibrium (`fv-radiation-slab`)

## Purpose
The radiative transfer of a gray, absorbing and emitting medium in one dimension: how close the
discrete ordinates (S4, S8) and P-1 models of FluidCraft's finite-volume solver come to exact
solutions, before radiation is coupled to a flow. The slab is the simplest participating-medium
problem with a known answer, and the one where the angular quadrature's error shows plainly.

## Reference
* **Isothermal slab (exact).** A gray gas at temperature T between cold black walls: the flux
  reaching a wall is q = σT⁴ (1 − 2 E₃(τ)), τ = κ L (Modest, *Radiative Heat Transfer*, 3rd ed.,
  Academic Press 2013, one-dimensional gray media; Siegel & Howell, *Thermal Radiation Heat
  Transfer*). The values in reference.csv are computed from the exponential integral; no data
  uncertainty.
* **Radiative equilibrium.** A non-conducting gray gas between black walls at T₁ and T₂: the
  non-dimensional flux Ψ(τ) = q/(σ(T₁⁴ − T₂⁴)) and the temperature slip at the walls, from
  Heaslet, M. A. & Warming, R. F. (1965), *Radiative transport and wall temperature slip in an
  absorbing planar medium*, Int. J. Heat Mass Transfer 8(7), 979–994,
  doi:10.1016/0017-9310(65)90083-9 (also tabulated in Modest 2013). Still to be digitised.

## Set-up
* Slab 0 < x < 1 m between two walls, symmetry planes on the sides, one cell deep (2D): the
  2D discrete ordinates use the half of the S_N set above the plane, with doubled weights.
* Gray medium, κ = 0.1, 1 and 2 1/m (τ = 0.1, 1, 2), no scattering, n = 1.
* Isothermal: gas at 1000 K, walls black at 0 K. Measured: q/(σT⁴) at the wall.
* Radiative equilibrium: walls black at 1000 K and 500 K, τ = 1; the gas temperature is iterated
  to 4σT⁴ = G (400 radiation solves). Measured: Ψ at both walls.
* Mesh: 40 uniform cells across. Step (upwind) scheme along each ordinate.
* Test: `gray_slab_against_the_exact_solution` in `fv/tests/radiation.rs`.

## Results
40 cells:

| τ | S4 q/σT⁴ | S8 q/σT⁴ | exact | S8 error |
|---|---|---|---|---|
| 0.1 | 0.1758 | 0.1706 | 0.16742 | +1.9 % |
| 1 | 0.7803 | 0.7732 | 0.78062 | −0.95 % |
| 2 | 0.9282 | 0.9352 | 0.93973 | −0.49 % |

Radiative equilibrium, τ = 1, S8: Ψ = 0.5585 at both walls (the flux is the same through the
slab). P-1 at τ = 1 gives 0.894 against the exact 0.781 (its own analytic solution, which the
unit test `radiation::tests::gray_slab_wall_flux_is_close_to_the_exact_solution` checks to
1 %): P-1 overshoots at intermediate optical thickness.

## Tolerances
S8 within 3 % of the exact wall flux at each τ (see tolerances.toml). The test asserts it.

## Known limitations
* Ψ(τ) is not compared yet: Heaslet & Warming's table is still to be digitised.
* The step scheme is first order in space; the thin slab's error comes mostly from the angular
  set (few directions near the wall's tangent).

## How to run
`cargo xtask validate fv-radiation-slab` (quick tier; well under a second of solving).

## Sources (clean-room)
Modest (2013), *Radiative Heat Transfer*, 3rd ed. (one-dimensional gray media; the discrete
ordinates method; the P_N approximation); Siegel & Howell, *Thermal Radiation Heat Transfer*;
Heaslet & Warming (1965), above. Level-symmetric quadrature: Fiveland (1984), J. Heat Transfer
106(4), 699–706, and Modest (2013).
