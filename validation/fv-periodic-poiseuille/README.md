# Plane Poiseuille flow through a periodic pair (`fv-periodic-poiseuille`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the translational periodic pair of the pressure-based finite-volume solver (`fv_rans`):
the two ends of a channel are joined as one, so a single short length stands for an infinitely
long channel, and the flow drive (Fluent: *specified mass flow rate*; STAR-CCM+: *fully
developed flow*) holds the bulk velocity by a uniform pressure gradient along the period. The
case also checks that a case set up with `periodic.add` and a mass-flow drive reaches the
solver, that the pair is reported against the case's node, and that scenes draw the mesh as it
was read. Users rely on this for fully developed flow in channels, pipes and ducts, and as the
basis of the periodic hill (`fv-periodic-hill`).

## Reference
Exact solution of fully developed laminar flow between two parallel plates a distance H apart,
at bulk velocity U_b (plane Poiseuille flow; F. M. White, *Viscous Fluid Flow*, 3rd ed.,
McGraw-Hill, 2006, sec. 3-3):

* u(y) = 6 U_b (y/H)(1 − y/H), v = 0;
* −dp/dx = 12 μ U_b / H², the same at every x;
* wall shear stress τ_w = (H/2)(−dp/dx).

The streamwise-periodic pressure is split into the mean gradient along the period and a part
that repeats (S. V. Patankar, C. H. Liu and E. M. Sparrow, *Journal of Heat Transfer* 99(2),
180–186, 1977): for this flow the repeating part is uniform. Kind: exact. No data files; the
values in reference.csv follow from the formulas above.

## Set-up
* Channel of height H = 1 m and length 1 m (one period), 2D (one cell, 0.1 m, across the third
  direction, with empty sides), walls at y = 0 and y = 1 (no-slip), the ends x = 0 and x = 1
  joined by a translational periodic pair (shift found from the mesh: 1 m along x).
* Solver-level run (`4x16`): ν = 0.01 m²/s, ρ = 1, drive: bulk velocity 1 m/s (Re_H = 100);
  4 × 16 quadrilaterals; SIMPLEC, steady, velocity under-relaxation 0.7, at rest at the start.
  The study of the order takes 2 cells along and 8, 16, 32 and 64 across.
* Case-level run (`case-3x16`): the wind tunnel template made laminar and steady, its inlet and
  outlet deleted, the side walls on `domain/y-` and `domain/y+`, and
  `periodic.add {"name": "Channel", "side_a": ["domain/x-"], "side_b": ["domain/x+"],
  "transform": {"type": "translation"}, "drive": {"type": "mass_flow", "mass_flow": 80}}`
  with ρ = 800 kg/m³, ν = 0.01 m²/s (80 kg/s through 1 m × 0.1 m is U_b = 1 m/s); 3 × 16 cells.
* In Studio: region → *Periodic pairs and interfaces* → *New periodic pair or interface* →
  *Periodic pair, shifted (translation)*; side A the inflow end, side B the outflow end;
  *Flow drive* → *Mass flow* or *Bulk velocity*.

## Results
| Run | Metric | Reference | The test asserts |
|---|---|---|---|
| 4x16 | bulk velocity | 1 m/s | within 1e-9 |
| 4x16 | −dp/dx / ρ | 0.12 m/s² | within 1 % |
| 4x16 | largest error of u | 0 | below 0.01 m/s |
| case-3x16 | −dp/dx | 96 Pa/m | within 1 % |
| case-3x16 | mean wall shear stress | 48 Pa | within 5 % |

The error of the pressure gradient is the second-order error of 16 cells across the channel;
on a skewed mesh one period gives the same discrete solution as two periods (test
`a_periodic_pair_is_an_ordinary_face_in_disguise`, to 1e-8), so the pair adds no error of its
own.

Finer and finer cells across the channel (`the_periodic_channel_converges_at_second_order`):

| Cells across | Error of −dp/dx | order | L2 error of u | order |
|---|---|---|---|---|
| 8 | 3.03e-2 | | 1.52e-2 m/s | |
| 16 | 7.75e-3 | 1.97 | 3.95e-3 m/s | 1.94 |
| 32 | 1.95e-3 | 1.99 | 9.97e-4 m/s | 1.99 |
| 64 | 4.88e-4 | 2.00 | 2.50e-4 m/s | 2.00 |

## Tolerances
The tests carry their tolerances (see tolerances.toml): 1 % on the pressure gradient is the
discretisation error on 16 cells across the channel with margin; 5 % on the wall shear stress
covers the one-sided gradient at the wall; 1e-9 on the bulk velocity is the drive's own
convergence. The observed order has to be within 0.1 of 2 on every pair of meshes.

## Known limitations
* In fully developed parallel flow the normalised residuals of the cross-stream velocity and of
  pressure compare round-off with round-off and stop falling; the tests stop on the bulk
  velocity and the streamwise residual instead.

## How to run
`cargo xtask validate fv-periodic-poiseuille` (quick tier, seconds once built), `--tier
standard` adds the case-level run. Directly: `cargo test -p fluidcraft-fv --test periodic` and
`cargo test -p fluidcraft-fv --test periodic_case`.

## Sources (clean-room)
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, sec. 3-3 (plane Poiseuille
  flow).
* S. V. Patankar, C. H. Liu and E. M. Sparrow, "Fully developed flow and heat transfer in ducts
  having streamwise-periodic variations of cross-sectional area", *Journal of Heat Transfer*
  99(2), 180–186, 1977 (the periodic pressure and the drive).
