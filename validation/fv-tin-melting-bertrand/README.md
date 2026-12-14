# Melting of tin in a side-heated square cavity (`fv-tin-melting-bertrand`)

## Purpose
Melting driven by natural convection in a liquid metal at a small Stefan number: the front
moves slowly, the melt forms several convection rolls whose number changes as the melting
goes on, and the result depends strongly on the mesh. The case tests the enthalpy–porosity
method with buoyancy on the second case of the comparison exercise of Bertrand et al. (1999),
the benchmark most later enthalpy–porosity codes report.

## Reference
Bertrand, O., Binet, B., Combeau, H., Couturier, S., Delannoy, Y., Gobin, D., Lacroix, M.,
Le Quéré, P., et al. (1999), Melting driven by natural convection. A comparison exercise:
first results, *Int. J. Thermal Sciences* 38, 5–26.
Numerical: the contributions of several groups for melting from a vertical wall, two paraffin
(high-Prandtl) and two metal (low-Prandtl) cases; this is case 2, tin. Gobin & Le Quéré (2000),
Melting from an isothermal vertical wall. Synthesis of a numerical comparison exercise,
*Computer Assisted Methods in Engineering and Science* 7, 289–306, sum the exercise up. The
contributors disagreed on the front at 1000 s (one bump or two); Hannoun, Alexiades & Mai
(2003), *Numer. Heat Transfer B* 44, 253–276, and Alexiades, Hannoun & Mai (2003), Tin melting:
effect of grid size and scheme on the numerical solution, *Electron. J. Differ. Equ.*,
Conference 10, 55–69, show with grids up to 400 × 400 that the coarse grids miss rolls. What
to compare: the melted fraction and the mean Nusselt number at the hot wall against time, and
the front at 1000 s. The data are not in reference.csv yet: they are still to be digitised
from the figures, naming each figure and the tool.

## Set-up
As Alexiades, Hannoun & Mai (2003, Table 1) give case 2: a square cavity H = W = 0.1 m, the
left wall suddenly at T_h = 508 K, the right wall held at the melting point T_f = 505 K, top and
bottom insulated; the tin starts solid at T_f. Tin: ρ = 7500 kg/m³, ν = 8 × 10⁻⁷ m²/s,
c = 200 J/(kg·K), k = 60 W/(m·K), β = 2.67 × 10⁻⁴ 1/K, L = 6 × 10⁴ J/kg, g = 10 m/s². These
give Ra = 2.5 × 10⁵, Pr = 0.02 and Ste = 0.01. Alexiades et al. melt it over a small numerical
range above T_f; FluidCraft's automatic range for a pure substance is 0.01 K. Run to 1000 s;
the papers' time steps were 1 s down to 0.1 s. Meshes: 100 × 100 is the coarsest grid of the
grid study above, which needed 400 × 400 to come close to convergence. In Studio: the tin
material with its phase change, heat with buoyancy on (reference temperature 505 K, gravity
10 m/s² down), laminar transient physics on the finite-volume solver.

## Results
None yet against the reference. The quick-tier smoke test runs 10 × 10 cells for five steps of
1 s: the column at the hot wall starts to melt, the rest stays solid, and the run reports the
melted mass. It melts 0.4 mm in 5 s where Neumann's conduction front is at 2 mm: while the
front is inside the first cell, the wall's heat flux follows the temperature difference over
half a cell, k ΔT / (Δx/2), so a mesh this coarse melts too slowly at first (the advisor's
`bp.phase_change.mesh` asks for at least 20 cells across).

## Tolerances
None yet (tolerances.toml). Planned: the melted fraction within a few per cent of the
reference over 1000 s and the hot-wall Nusselt number within the spread of the converged
contributions.

## Known limitations
The reference data are to be digitised, and 1000 s of melting on a 100 × 100 to 400 × 400
grid family is a full-tier case still to be set up.

## How to run
`cargo xtask validate fv-tin-melting-bertrand` runs the smoke test (seconds), or
`cargo test -p fluidcraft-fv --test phase_change tin_starts_to_melt_in_the_comparison_cavity`.

## Sources (clean-room)
Bertrand et al. (1999), Gobin & Le Quéré (2000), Hannoun, Alexiades & Mai (2003) and
Alexiades, Hannoun & Mai (2003), as above.
