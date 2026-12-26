# Manufactured solutions across a non-conformal interface (`fv-interface-mms`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Verifies the mesh interface of the pressure-based finite-volume solver (`fv_rans`; STAR-CCM+:
*interface*, Fluent: *mesh interface* / *non-conformal interface*): two blocks that touch but
whose faces do not match are joined by clipping the faces of one side against those of the
other; every overlap becomes an internal face (a "piece") between the two cells. The case
checks that the joined mesh is exact for linear fields, conserves what crosses it, keeps the
discretisation second order for diffusion and convection–diffusion, and that an interface set
up in a case (`interface.add`) reaches the solver. Users rely on this when parts are meshed
apart, a refined block sits next to a coarse one, or a rotating zone is meshed on its own.

## Reference
Kind: exact and manufactured. The method of manufactured solutions (P. J. Roache, "Code
verification by the method of manufactured solutions", *Journal of Fluids Engineering* 124(1),
4–10, 2002; P. J. Roache, *Verification and Validation in Computational Science and
Engineering*, Hermosa, 1998): pick φ, derive the source S that makes it satisfy
−∇·(Γ∇φ) + ∇·(uφ) = S, solve on refined meshes and measure the order at which the error falls.
A second-order scheme gives order 2. A linear field is reproduced exactly by a second-order
finite-volume scheme with least-squares gradients. No data files; reference.csv holds the
exact values.

## Set-up
* Two blocks, 1 × 1 × 0.5 m each, side by side along x: block A on x ∈ [0, 1] with
  4r × 3r × 2r hexahedra, block B on x ∈ [1, 2] with 3r × 5r × 3r, for r = 1, 2, 4 (quick tier)
  and 4, 8, 16 (standard tier; refinement ratio 2). Their faces at x = 1 match nowhere (3r against 5r cells in y, 2r against 3r in z);
  the interface joins them (side A: block A's face, side B: block B's).
* Linear field (r = 1): Laplace's equation with φ = 1 + 2x − 0.5y + 0.75z fixed on the outside.
* Manufactured solution: φ = sin(2x + 0.5) cos(1.5y + 0.3) exp(0.7z), fixed on the outside;
  diffusion with Γ = 1, and convection–diffusion with Γ = 0.05, u = (1, 0.6, 0.3), linear
  upwind; outer iterations until the explicit corrections stop changing φ (1e-11).
* Case-level run: uniform flow at 1 m/s along x through the two blocks (r = 1), inlet at x = 0,
  pressure outlet at x = 2, slip walls on the other sides, the interface added by
  `interface.add {"name": "Joint", "side_a": ["Left/joint"], "side_b": ["Right/joint"]}`.
* In Studio: region → *Periodic pairs and interfaces* → *New periodic pair or interface* →
  *Mesh interface (faces that do not match)*; pick the two touching surfaces as side A and B.

## Results
| Test | Metric | Reference | Observed (2026-12-04) | The test asserts |
|---|---|---|---|---|
| linear field | largest cell error | 0 | below 1e-9 | below 1e-9 |
| linear field | Γ∇φ·S through the interface | 1 | 1 to 1e-9 | within 1e-9 |
| diffusion | L2 error r = 1, 2, 4 | — | 5.90e-3, 1.81e-3, 5.10e-4 | — |
| diffusion | observed order | 2 | 1.70, then 1.83 | above 1.75 |
| convection–diffusion | L2 error r = 1, 2, 4 | — | 9.70e-3, 2.59e-3, 6.27e-4 | — |
| convection–diffusion | observed order | 2 | 1.91, then 2.05 | above 1.75 |
| diffusion, fine | L2 error r = 4, 8, 16 (2026-12-26) | — | 5.10e-4, 1.33e-4, 3.38e-5 | — |
| diffusion, fine | observed order | 2 | 1.93, then 1.98 | above 1.9 |
| convection–diffusion, fine | L2 error r = 4, 8, 16 | — | 6.27e-4, 1.53e-4, 4.07e-5 | — |
| convection–diffusion, fine | observed order | 2 | 2.03, then 1.91 | above 1.9 |
| case, uniform flow | largest velocity error | 0 | below 1e-12 | below 1e-12 |

The order rises towards 2 as the meshes are refined. The pieces are skewed (their centres lie
off the line between the two cells' centres), which costs a little on the coarse meshes.

## Tolerances
Exactness checks use round-off bounds (1e-9 for linear fields solved to 1e-14, 1e-12 for the
uniform flow). The quick tier's order bound, 1.75, sits below the 1.83 observed from r = 2 to 4,
where the order is still rising; from r = 4 on (standard tier) it has to be above 1.9.

## Known limitations
* The interface demands that the two sides cover each other (no more than 0.1 % of a face's
  area uncovered or covered twice); partly overlapping interfaces are not supported.
* As at any abrupt change of cell size, accuracy suffers where the cells on the two sides
  differ much in size.

## How to run
`cargo xtask validate fv-interface-mms` (quick tier, seconds once built), `--tier standard`
adds the fine meshes (about a minute) and the case-level run. Directly: `cargo test -p fluidcraft-fv --test periodic interface --
--nocapture` prints the errors and orders.

## Sources (clean-room)
* P. J. Roache, "Code verification by the method of manufactured solutions", *Journal of Fluids
  Engineering* 124(1), 4–10, 2002.
* P. J. Roache, *Verification and Validation in Computational Science and Engineering*,
  Hermosa Publishers, Albuquerque, 1998.
* I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", *Communications of the ACM*
  17(1), 32–42, 1974 (the clipping of the faces).
* M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation calculations",
  *Journal of Computational Physics* 62(2), 472–503, 1986 (fluxes through patched zone
  boundaries that conserve).
