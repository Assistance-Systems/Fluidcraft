# Plane Poiseuille flow with SIMPLEC (`fv-poiseuille`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

2D channel L = 2, H = 1, Re = 10, meshes 16 × 8 and 32 × 16 in quadrilaterals, distorted
quadrilaterals, polygons and triangles. The velocity converges at second order on all of them, and the
pressure gradient is within 1 % on the finer mesh (0.07 % on triangles).

The status was partial up to 0.14.0. On triangles the pressure gradient in the core was off by 1.5 % on
the finer mesh and did not come nearer with more cells. What the pressure pushes on a cell with goes
through the cell's faces now, on every shape.

`cargo xtask validate fv-poiseuille`.
