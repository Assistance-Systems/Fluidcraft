# Plane Poiseuille flow with SIMPLEC (`fv-poiseuille`)

Full write-up: [VALIDATION.md, SIMPLEC](../../VALIDATION.md#finite-volume-solver-laminar-flow-with-simplec).

2D channel L = 2, H = 1, Re = 10, meshes 16 × 8 and 32 × 16 in quadrilaterals, distorted
quadrilaterals, polygons and triangles. Velocity converges at second order everywhere.
**Known limitation (why the status is partial):** on triangles the core pressure gradient is
off by 1–2 % and does not converge; the wall shear does.

`cargo xtask validate fv-poiseuille`.
