# Two-dimensional U-duct: a 180° bend with the flow separating behind its inner wall (`fv-u-bend`)

## Purpose
The check of the curvature correction on curved streamlines without system rotation. In a
sharp bend the convex inner wall steadies the boundary layer and the concave outer wall stirs
it up (the flow's angular momentum grows away from the centre of the bend along the inner
wall and falls along the outer one). Plain eddy-viscosity models see neither: they keep too much
turbulence along the inner wall, which tends to put the separation behind the bend in the
wrong place. The case
exercises the convective rate of change of the strain rate (DS/Dt) along curved streamlines,
the r̃ term of the correction, on a mesh of the kind users make.

## Reference
* D. J. Monson, H. L. Seegmiller and P. K. McConnaughey (1990), "Comparison of experiment with
  calculations using curvature-corrected zero and two equation turbulence models for a
  two-dimensional U-duct", AIAA Paper 90-1484. Experiment: wall pressure, skin friction and
  velocity profiles through a 180° bend of a two-dimensional channel at a high Reynolds number,
  with calculations by curvature-corrected models.

reference.csv holds no values yet: they are to be digitised from the paper's figures (the tool
named in the file) when the case is built; no value is entered from memory.

## Set-up
The U-duct of the paper: a straight inflow channel, a 180° bend of constant width and a
straight outflow channel, two-dimensional (one cell deep), dimensions, Reynolds number and
inflow from the paper. No-slip smooth walls; a developed inflow (a long straight channel
upstream, or the measured profile); a pressure outlet far downstream. Wall-resolved meshes
(y+ ≈ 1) refined by 1.4 in each direction. k-ω SST and Spalart–Allmaras, steady, with and
without *Curvature correction* (strength 1). In Studio: a block mesh of the duct, an inlet,
an outlet, and *Curvature correction* ticked under the turbulence model.

## Results
None recorded yet as a validation run. The quick tier stands in with circular Couette flow,
whose curved streamlines have a known answer. The first test asserts that the discrete factor
matches its closed form within 1 % of f − 1 seen from a frame at rest and within 2 % seen from
a frame that turns (256 × 12 cells), with the factor above 1 for the inner cylinder turning and
below 1 for the outer one (Rayleigh's criterion). The second runs turbulent Taylor–Couette flow
(32 × 8 cells, 300 steps): with the inner cylinder turning the factor is above 1 in most cells
and the eddy viscosity rises; with the outer one turning it is below 1 in most cells, its mean
below 0.5, and the eddy viscosity falls below half its plain value; for SST and
Spalart–Allmaras.

## Tolerances
See tolerances.toml (planned, not asserted yet).

## Known limitations
Couette flow is not a bend: the quick tier checks the correction's response to curved
streamlines, not the separation the U-duct is about. In nearly irrotational parts of a flow
the SST form of the factor can jump between its limits from cell to cell (see the user page);
the duct's core is such a region.

## How to run
`cargo xtask validate fv-u-bend` (quick tier), or directly
`cargo test --profile fast -p fluidcraft-fv --test curvature -- couette turning_the_inner`
(about 10 s).

## Sources (clean-room)
* Monson, Seegmiller & McConnaughey (1990).
* Lord Rayleigh (1917), "On the dynamics of revolving fluids", *Proc. R. Soc. Lond. A* 93,
  148–154; P. Bradshaw (1969), "The analogy between streamline curvature and buoyancy in
  turbulent shear flow", *J. Fluid Mech.* 36(1), 177–191.
* Spalart & Shur (1997), *Aerosp. Sci. Technol.* 1(5), 297–302; Shur et al. (2000), *AIAA J.*
  38(5), 784–792; Smirnov & Menter (2009), *J. Turbomach.* 131(4), 041010.
* docs/models/curvature-correction.md.
