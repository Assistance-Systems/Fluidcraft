# Lid-driven cavity of power-law fluids (`fv-power-law-cavity`)

## Purpose
A power-law fluid in a recirculating flow: the viscosity varies by orders of magnitude between
the corners under the lid, where the shear rate is unbounded, and the core of the vortex,
where it is small. Checks the shear-rate dependent viscosity of the pressure-based solver, its
bounds and its relaxation away from the simple shear of a channel.

## Reference
Neofytou, P. (2005), A 3rd order upwind finite volume method for generalised Newtonian fluid
flows, *Advances in Engineering Software* 36(10), 664–680. Numerical (finite volume): the
square lid-driven cavity with shear-thinning and shear-thickening power-law fluids, compared
with earlier published results. What to compare: u on the vertical centreline and v on the
horizontal centreline for each power-law index and generalised Reynolds number of the paper.
The data are not in reference.csv yet: they are still to be digitised, from the paper's tables
where it has them, else from its figures (naming the figure and the tool).

## Set-up
Unit square, lid at U along x, no-slip walls, 2D. Power law μ = K γ̇ⁿ⁻¹ with ρ, U, L = 1 and
K set by the generalised Reynolds number Re = ρ U^(2−n) Lⁿ / K. Take n and Re from the paper.
Meshes: a family of square cells (for example 32², 64², 128²) for the grid study. Automatic
viscosity bounds: the lid's corners have unbounded shear rates, so a few cells sit at the
lowest viscosity of a shear-thinning fluid. In Studio: a material with the viscosity model
"Power law (Ostwald–de Waele)", laminar steady physics on the finite-volume solver.

## Results
None yet against the reference. The quick-tier smoke test runs n = 0.5 and n = 1.5 at Re = 100
on 16 × 16 cells: both converge (243 and 104 iterations), the minimum of u on the vertical
centreline is −0.099 U and −0.25 U, under 1 % of the cells sits at a viscosity bound.

## Tolerances
None yet (tolerances.toml). Planned: centreline velocities within 2.5 % of the lid speed of the
paper's profiles, about the agreement the paper reports with earlier results.

## Known limitations
The reference data are to be digitised, and the case then needs a test or example that runs
the paper's indices and Reynolds numbers on a grid family.

## How to run
`cargo xtask validate fv-power-law-cavity` runs the smoke test (about a second).

## Sources (clean-room)
Neofytou (2005), as above. Bird, R.B., Armstrong, R.C. & Hassager, O. (1987), *Dynamics of
Polymeric Liquids*, vol. 1, 2nd ed., ch. 4 (the power law).
