# Shear-thinning flow through a planar sudden expansion (`fv-shear-thinning-expansion`)

## Purpose
A non-Newtonian fluid in a separated internal flow: past a symmetric sudden expansion the two
recirculation zones are equal at low Reynolds numbers and turn unequal (the flow attaches to
one wall) above a critical Reynolds number. Where that happens depends on the viscosity law,
which makes the bifurcation a sharp test of a shear-rate dependent viscosity.

## Reference
Neofytou, P. & Drikakis, D. (2003), Non-Newtonian flow instability in a channel with a sudden
expansion, *J. Non-Newtonian Fluid Mech.* 111(2–3), 127–150. Numerical (finite volume): the
critical parameters at which the flow turns asymmetric for three blood models, Casson, power
law and Quemada. FluidCraft has the first two. What to compare: the critical generalised
Reynolds number for each model and parameter set, and the lengths of the recirculation zones
past it. The values are not in reference.csv yet: they are still to be digitised.

A Carreau fluid (blood, Cho & Kensey 1991) in the same expansion has no published reference
chosen yet; that comparison is open.

## Set-up
2D channel with a symmetric sudden expansion, the expansion ratio, upstream and downstream
lengths and the inlet profile as in the paper; no-slip walls; outlet at p = 0. Power-law and
Casson fluids with the paper's parameters; the generalised Reynolds number as the paper defines
it. Laminar, steady, on a mesh family fine enough to place the bifurcation (it is sensitive to
the mesh). In Studio: a material with the viscosity model "Power law (Ostwald–de Waele)" or
"Casson".

## Results
None yet against the reference. The quick tier runs a smoke test of the non-Newtonian path
through the solver contract (a Carreau fluid in a small channel).

## Tolerances
None yet (tolerances.toml). Planned: the critical Reynolds number within 5 % of the paper's.

## Known limitations
The reference data are to be digitised, the geometry built (a block mesh with the expansion,
or a mesh file), and a test or example written that sweeps the Reynolds number to find the
bifurcation. The Quemada model is not in FluidCraft.

## How to run
`cargo xtask validate fv-shear-thinning-expansion` runs the smoke test (under a second).

## Sources (clean-room)
Neofytou & Drikakis (2003), as above. Cho, Y.I. & Kensey, K.R. (1991), Effects of the
non-Newtonian viscosity of blood on flows in a diseased arterial vessel. Part 1: Steady flows,
*Biorheology* 28, 241–262 (Carreau parameters of blood).
