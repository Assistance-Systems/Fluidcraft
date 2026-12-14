# Drag of a porous plate against its resistance (`fv-porous-plate`)

## Purpose
Checks a thin porous zone used as a porous plate, screen or perforated baffle in an open
stream: part of the flow goes through the plate, the rest around it, and the split sets the
drag. Unlike a zone that fills a channel, nothing forces the flow through: the case tests the
coupling of the zone's resistance with the flow around it, which is what matters for porous
fences, screens and nets.

## Reference
Steiros, K. and Hultmark, M. (2018), Drag on flat plates of arbitrary porosity, Journal of
Fluid Mechanics 853, R3, doi:10.1017/jfm.2018.621. A momentum model of a 2D porous plate
normal to a uniform stream, with water-channel measurements of perforated plates (open area
ratio 0 to 60 %, Re = 6000 on the plate's net width, blockage 6.5 %, corrected).

The model's drag coefficient, eq. (2.12b),

    C_D = (4/3) (1 - u*) (2 + u*) / (2 - u*),   u* = u / U

with u the speed through the plate and U the free stream, combined with the plate's resistance
k = C_D U^2 / u^2 (defined in the paper after eq. 2.15), gives C_D and u* for each k
(reference.csv: model values for k = 1, 2, 4 and 8). The solid plate's limit is C_D = 4/3. The
paper relates k to the open area ratio beta of a perforated plate (k = 1/beta^2 - 1 for a
plate across a whole channel, after Taylor and Davies), which links the k values to the
measured plates of its Fig. 5; those measurements are still to be digitised.

## Set-up
Still to be built as a runnable case:
- A 2D plate of width w normal to the stream: a box zone 3 to 5 cells thick (t), model porous
  with the inertial resistance C2 = k / t along the stream and no viscous resistance; large
  transverse resistances so the flow crosses the plate straight.
- Domain at least 20 w across (blockage below 5 %), 10 w upstream and 30 w downstream;
  refinement around the plate and its wake.
- Re = 6000 on the plate width; k-omega SST, steady at first; the plates with low porosity shed
  vortices (the paper places the boundary near beta = 0.23, k = 18), so stay well below that k
  or run transient.
- Compare C_D (the zone's force x over 1/2 rho U^2 w) and u* (the zone's flow rate over U w)
  with reference.csv.

## Results
None yet. The quick tier checks the building block: a zone across a channel takes the exact
pressure drop of its resistance law (see fv-porous-channel).

## Tolerances
To be set when the case runs: the model ignores the wake's mixing and the plate's own
thickness, so a few percent are expected between model and CFD.

## Known limitations
- A plate whose cells each take several dynamic pressures (k / cells across it above about 2)
  takes too little drag at its faces: use 3 to 5 cells across and moderate k, or refine
  (`bp.porous.cell_loss`, fv-packed-bed-ergun).
- The model is 2D; a 3D plate needs another reference.

## How to run
`cargo xtask validate fv-porous-plate` (quick tier, a few seconds). The full case is a
follow-up.

## Sources (clean-room)
- Steiros, K. and Hultmark, M. (2018), Drag on flat plates of arbitrary porosity, J. Fluid Mech.
  853, R3, doi:10.1017/jfm.2018.621 (accepted manuscript via par.nsf.gov).
