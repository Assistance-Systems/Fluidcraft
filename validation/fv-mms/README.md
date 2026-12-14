# Manufactured solutions (`fv-mms`)

Full write-up: [VALIDATION.md, FV verification](../../VALIDATION.md#finite-volume-solver-verification-of-the-discretisation).

Verification of the finite-volume operators: an exact field is chosen, its source term added,
and the L2 error measured on three meshes per cell shape (refinement ratio 2). Diffusion with
over-relaxed non-orthogonal correction and convection–diffusion with linear upwind must be
second order on hexahedra, tetrahedra, prisms and polyhedra, also when distorted 30 %.

`cargo xtask validate fv-mms` (about 30 s).
