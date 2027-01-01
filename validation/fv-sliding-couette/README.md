# Circular Couette flow across a sliding interface and a rotational pair (`fv-sliding-couette`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks the two ways the pressure-based finite-volume solver (`fv_rans`) joins surfaces of a
turning flow:

* the **sliding mesh** (`fluidcraft_fv::interface::SlidingMesh`; STAR-CCM+: *rigid body
  motion* with an *interface*, Fluent: *sliding mesh*): a zone of cells turns about an axis in a
  transient run and its interface with the resting cells is glued again every time step;
* the **rotational periodic pair** (STAR-CCM+: *rotational periodic interface*, Fluent:
  *rotational periodic boundary*): one sector of a ring stands for the whole ring, the velocity
  turned by the sector's angle across the pair;
* the **sliding mesh set up from a case** (a rotating zone whose rotor motion is *Sliding
  mesh*, with a mesh interface around it; `fluidcraft_fv::interface::case`): the same Couette
  flow through the solver contract, with the torque on the turning cylinder, the automatic 1°
  time step, a flow that crosses the sliding interface, a restart that goes on bit for bit, and
  a sliding run started from a frozen-rotor run.

Circular Couette flow has an exact solution that is steady in the resting frame, so a sliding
mesh must leave it where it is while the cells turn underneath, and a sector must reproduce
the full ring. Users rely on this for stirred tanks, fans and pumps (sliding meshes) and for
one blade passage or one burner sector (rotational pairs).

## Reference
Kind: exact. Steady laminar flow between an inner cylinder of radius r1 turning at Ω and an
outer cylinder of radius r2 at rest (L. D. Landau and E. M. Lifshitz, *Fluid Mechanics*,
2nd ed., Pergamon, 1987, sec. 18; F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill,
2006, ch. 3):

* u_θ = A r + B / r, u_r = 0, with A = −Ω r1² / (r2² − r1²) and B = Ω r1² r2² / (r2² − r1²);
* for r1 = 1 m, r2 = 2 m, Ω = 1 rad/s: A = −1/3 1/s, B = 4/3 m²/s;
* the fluid's torque on the inner cylinder, T = −4π μ Ω r1² r2² / (r2² − r1²) per unit length
  (G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967,
  ch. 4): −167.55 N·m on the 0.1 m deep annulus with μ = 100 Pa·s.

The conservation checks are exact as well: a zone turning rigidly keeps every cell's volume
and its faces sweep nothing net (space conservation law; P. D. Thomas and C. K. Lombard,
*AIAA Journal* 17(10), 1030–1037, 1979), and what crosses a patched, sliding zone boundary
leaves one side and enters the other in full (M. M. Rai, *Journal of Computational Physics*
62(2), 472–503, 1986). No data files; reference.csv holds the exact values.

## Set-up
* Annulus about z between r1 = 1 m and r2 = 2 m, one cell thick (0.1 m, empty front and back),
  ν = 0.1 m²/s (Re = Ω r1 (r2 − r1) / ν = 10); inner cylinder turning at Ω = 1 rad/s, outer at
  rest.
* Sliding run (`sliding-4x96-4x80`): the inner half of the gap (r 1–1.5 m, 4 × 96 cells)
  turns with the cylinder; the outer half (r 1.5–2 m, 4 × 80 cells) rests; they meet at
  r = 1.5 m without shared points, joined by a sliding interface. Transient, implicit Euler,
  Δt = 0.05 s, 6 steps (the zone turns 0.3 rad), SIMPLEC outer iterations to 1e-9 per step
  (at most 40), velocity under-relaxation 0.9, starting from the exact solution; the inner
  wall moves with the zone (Ω × r).
* Sector run (`sector-12x4`): a 30° sector, 12 cells across the gap and 4 round, closed by a
  rotational periodic pair about z (angle found from the mesh), steady SIMPLEC to 1e-9; the
  same flow on the full ring of the same cells (12 × 48) for comparison.
* Studies of the order: the sliding rings with 2 + 2 cells across the gap and 48 and 40 round, all
  doubled and doubled again, turned by 0.3 rad in steps of 0.1, 0.05 and 0.025 s with BDF2; the
  sector with 2, 4 and 8 cells across and 6, 12 and 24 round.
* Case runs (`case-*`, `fv/tests/sliding_case.rs`): the same rings (r 1–1.5 m in 4 × 96 cells,
  r 1.5–2 m in 4 × 80) as a case: ρ = 1000 kg/m³, μ = 100 Pa·s (ν = 0.1 m²/s), laminar,
  transient; zone *Rotor zone* (a cylinder of radius 1.5 m about z) with rotor motion *Sliding
  mesh* at Ω = 1 rad/s; wall *Rotor* (r = 1 m) turning with the zone, wall *Casing* (r = 2 m) at
  rest; interface *Slide* between the rotor's and the stator's rings at r = 1.5 m. Starting
  from the exact solution, 12 steps of 0.05 s (the zone turns 34.4°), at most 40 outer
  iterations per step. The automatic time step is checked to turn the rotor 1°.
  * `case-duct`: flow along an annular duct (r 1–2 m, 0.5 m long, 3 cells along, 40 and 32 cells
    round), in at 1 m/s through the rotor's end and out through the stator's other end, the
    rotor half turning at 30 rpm, 4° per step: what comes in leaves, and all of it crosses the
    sliding interface, every step.
  * `case-restart`: 3 × 40 and 3 × 32 cells, Δt = 0.1 s; 6 steps straight against 3 steps, a
    checkpoint, a new solver loading it and 3 more steps.
  * `case-frozen-start`: the steady frozen rotor on the same mesh (250 iterations), then the
    sliding mesh loading its checkpoint (no rotor angle in it) and running 10 steps at 1°.
* In Studio: rotational pairs from region → *Periodic pairs and interfaces* → *New periodic
  pair or interface* → *Periodic pair, turned about z (rotation)*; a sliding mesh from the
  region's *Physics zones* → *Rotating frame* with *Rotor motion* *Sliding mesh* and a mesh
  interface between the rotor's and the stator's surfaces.

## Results
| Run | Metric | Reference | The test asserts |
|---|---|---|---|
| sliding | cell volume swept per step | 0 | below 1e-12 of the cell's volume |
| sliding | total volume | kept | to 1e-12 |
| sliding | net flux of a cell | 0 | below 1e-8 of its through-flow |
| sliding | net flow across the interface | 0 | below 1e-9 |
| sliding | largest velocity error after 0.3 rad | 0 | below 0.01 m/s (0.007 m/s measured, 0.006 m/s at rest on the same mesh) |
| sector | sector minus ring | 0 | below 1e-7 |
| sector | u_θ against A r + B / r | 0 | below 0.01 m/s |
| sector | u_r | 0 | below 0.01 m/s |
| case | net flux of a cell, every step | 0 | below 1e-7 of its through-flow |
| case | volume a cell's faces sweep, every step | 0 | below 1e-12 of the cell's volume |
| case | largest velocity error after 34.4° | 0 | below 0.01 m/s (0.0054 m/s measured) |
| case | torque on the inner cylinder | −167.55 N·m | within 2 % (0.65 % low measured) |
| case | relative swirl next to the rotor | u_θ − Ω r | within 0.02 m/s |
| case-duct | flow in, out and across the interface | equal | to 1e-6, every step |
| case-restart | velocity, pressure, fluxes, points, torque | as without the restart | bit for bit |
| case-frozen-start | (u_r, u_θ) of every cell against the frozen rotor | 0 | below 0.005 m/s (0.0006 m/s measured) |
| case-frozen-start | torque against the frozen rotor's | equal | within 2 % (0.03 % measured) |

The velocity errors are the meshes' own discretisation errors: on the sliding mesh the error
is 0.007 m/s, against 0.006 m/s for the steady flow on the same mesh at rest; the sector's
error is that of 12 cells across the gap and 7.5° per cell.

Cells and time step halved together, L2 error of the velocity:

| Run | Coarse | Middle | Fine | Orders |
|---|---|---|---|---|
| sliding rings, 0.3 rad (BDF2) | 7.44e-3 m/s | 2.07e-3 | 5.29e-4 | 1.85, 1.97 |
| sector closed by the rotational pair | 2.33e-2 m/s | 5.34e-3 | 1.28e-3 | 2.12, 2.06 |

Both fall at the second order. Under a sliding mesh the time step counts although the flow is
steady, because the cells that turn carry the velocity's components through directions that change:
with implicit Euler the error on the middle rings goes from 5.2e-3 to 2.2e-3 m/s as the step goes
from 0.1 to 0.0125 s.

Until version 0.14.0 the errors under the sliding mesh were twice as large (1.85e-2, 4.91e-3 and
1.03e-3 m/s), and it moved the flow of a frozen rotor by 0.012 m/s. The rules for the slopes and
for the pressure beside walls are new since then.

## Tolerances
Conservation checks use round-off bounds. The velocity bounds are the discretisation error of
the steady flow on the same mesh at rest with margin; they show the sliding and the turning
add no error of their own. The observed order of the L2 error has to be above 1.8 (on both pairs of
meshes under the sliding interface, on the finest pair in the sector).

## Known limitations
* Sliding meshes glue the whole interface again every step and slide along surfaces of
  revolution about the axis only; a laminar run keeps the wall distance of its start. One
  sliding zone per region, not beside frozen rotors or periodic pairs.
* The case runs start from the exact solution and run 12 steps: they check that the sliding
  mesh keeps the flow, not how fast it gets there.
* Across a rotational pair the Barth–Jespersen limiter and the wall shear in the cells next to
  the pair use plain (unturned) gradients.

## How to run
`cargo xtask validate fv-sliding-couette` (quick tier). Directly: `cargo test -p fluidcraft-fv
--test sliding`, `cargo test -p fluidcraft-fv --test periodic circular_couette` (both studies are
among them) and
`cargo test -p fluidcraft-fv --profile fast --test sliding_case` (all five case tests, a few
seconds).

## Sources (clean-room)
* L. D. Landau and E. M. Lifshitz, *Fluid Mechanics* (Course of Theoretical Physics, vol. 6),
  2nd ed., Pergamon Press, 1987, sec. 18 (flow between rotating cylinders).
* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967, ch. 4
  (the torque of circular Couette flow).
* I. Demirdžić and M. Perić, "Space conservation law in finite volume calculations of fluid
  flow", *International Journal for Numerical Methods in Fluids* 8(9), 1037–1050, 1988.
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, ch. 3.
* P. D. Thomas and C. K. Lombard, "Geometric conservation law and its application to flow
  computations on moving grids", *AIAA Journal* 17(10), 1030–1037, 1979.
* M. M. Rai, "A conservative treatment of zonal boundaries for Euler equation calculations",
  *Journal of Computational Physics* 62(2), 472–503, 1986.
* I. E. Sutherland and G. W. Hodgman, "Reentrant polygon clipping", *Communications of the ACM*
  17(1), 32–42, 1974.
