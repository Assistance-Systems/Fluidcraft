# Closed tank turning as a solid body: the paraboloid free surface (exact) (`vof-rotating-tank-paraboloid`)

## Purpose
The simplest flow with a free surface in a rotating zone: a closed tank turning at a constant
rate with everything in it. Once the liquid has spun up it turns as a solid body, and its free
surface is the paraboloid h(r) = h0 + w^2 r^2/(2g). The case checks the frozen rotor of
free-surface runs (frame forces with the mixture's density, the centrifugal force balanced
against the pressure, the fraction carried by the flow relative to the frame) and the sliding
mesh (the surface carried across a sliding interface glued again every step, with the mesh's
own motion taken out of the flux). Model page: docs/models/free-surface-rotation.md.

## Reference
Exact solution of the Navier–Stokes equations for solid-body rotation with a free surface:
the pressure p = p0 + rho (w^2 r^2/2 - g z), the free surface an isobar (H. P. Greenspan, The
Theory of Rotating Fluids, Cambridge University Press, 1968, ch. 1). h0 follows from the volume
of liquid. reference.csv holds the exact heights for the tank of case.toml; no uncertainty.

## Set-up
* Annular tank, inner radius 0.04 m, outer 0.1 m, height 0.08 m, axis vertical (z), closed at
  top and bottom; liquid 0.04 m deep at rest (density 1000 kg/m3, viscosity 2 Pa s so it
  settles within tenths of a second), air above (1 kg/m3).
* w = 9 rad/s, g = 9.81 m/s2: the surface rises 0.0347 m from the inner to the outer wall,
  from 0.0227 m to 0.0573 m, clear of bottom and lid.
* Start: the fluid already turning as a solid body, the surface flat at 0.04 m; every wall
  turns with the tank.
* Frozen rotor: the whole tank is one rotating zone (Studio: Rotating frame, rotor motion
  frozen rotor), its walls turning with it.
* Sliding mesh: the tank meshed in two rings joined at r = 0.07 m by a mesh interface; the
  inner ring is the rotating zone, rotor motion sliding mesh, transient. The surface crosses
  the interface on purpose: the worst case for it.
* The tank full of water (1000 kg/m3, 2 Pa s), its inner ring the same sliding mesh: the pressure must
  rise outwards by rho w^2 r from the first step on, and nothing moves outwards.
* No zone: the whole mesh turns with the tank (steps of 5 ms, 2.6 degrees), with the full viscous
  stress at the interface (without it the surface of so thick a liquid drives it round). So does the mesh
  of a square box of 1 m full of water without friction, at 5 rad/s: its walls push the water round, and
  nothing may move in it.
* Quick tier: 4 x 24 x 8 cells (frozen rotor, and the whole mesh), 3 x 24 and 3 x 30 by 12 (sliding
  mesh), 4 x 32 and 4 x 40 by 16 (full), 16 x 16 (box).

## Results
Quick tier (fv/tests/vof_rotation.rs): frozen rotor, worst ring height 1.1 % of the rise off the
paraboloid, liquid slip 0.004 m/s; sliding mesh, 1.0 % of the rise after 0.45 s, the liquid's
angular momentum 0.997 of the solid body's. In the full tank the pressure rises from ring to ring by
0.984 to 1.006 of the exact, and the water keeps its speed within 0.02 %. With the whole mesh turning the
surface is 0.7 % of the rise off after 0.5 s and the angular momentum is 0.998 of the solid body's. The water
in the box is at most 0.0014 m/s off it after 57 degrees, where its corners move at 3.5 m/s.

On other grids and steps (the worst ring height over the rise, and the angular momentum):

| | Cells | Step | Surface off | Angular momentum |
|---|---|---|---|---|
| Frozen rotor | 4 x 24 x 8 | 5 ms | 1.1 % | 0.998 |
| | 8 x 48 x 16 | 5 ms | 1.4 % | 0.998 |
| Sliding ring, after 0.45 s | 2 x 16 and 2 x 20 by 8 | 2 ms | 3.4 % | 0.998 |
| | 3 x 24 and 3 x 30 by 12 | 2 ms | 1.0 % | 0.997 |
| | 4 x 32 and 4 x 40 by 16 | 2 ms | 1.2 % | 0.997 |
| Whole mesh | 4 x 24 x 8 | 10, 5, 2.5, 1.25 ms | 2.5, 0.7, 2.2, 3.1 % | 1.003, 0.998, 0.996, 0.995 |
| | 8 x 48 x 16 | 5, 2.5, 1.25 ms | 3.1, 1.0, 0.4 % | 1.002, 1.000, 0.999 |

(Up to 0.14.0 a face between a full and an empty cell counted as air all the way, "The face between water and air" in
VALIDATION.md. With that alone the surface was 1.5 % off in the frozen rotor, 3.0 % with the sliding ring and 2.4 % where
the whole mesh turns.)

Up to 0.14.0 a sliding mesh had the fluxes of the last step made divergence free on the turned mesh before
the solver solved for the pressure, and that took away what the pressure had to do: in the full tank it rose by
19 to 26 % of the exact near the axis in the first step, and by 77 to 128 % from ring to ring after 40 steps.
The cells beside the curved walls got about half of the force that turns them. And where the whole mesh turned,
the flux of the step before the last stayed on the faces as they had been: the box's water was 1.3 m/s off it
after 57 degrees, with a fraction up to 0.38 off 1, and in the half-full tank the surface was off by 84 % of its
rise. All three are corrected.

## Tolerances
2 % (frozen rotor) and 2.5 % (sliding mesh, whole mesh) of the rise on the tiny quick meshes, which
hold the rise in three to five cell heights; tolerances.toml says what each test asserts.

## Known limitations
The air, with almost no viscosity, keeps the swirl it gets as the surface moves; the checks are on
the liquid. Where the mesh turns, the pressure turns the fluids from step to step, and how exactly it does so beside a
steep surface hangs on the step and the cells together: on the quick mesh a shorter step is no better.

## How to run
`cargo xtask validate vof-rotating-tank-paraboloid` (quick tier, seconds), or
`cargo test -p fluidcraft-fv --profile fast --test vof_rotation`.

## Sources (clean-room)
* H. P. Greenspan, The Theory of Rotating Fluids, Cambridge University Press, 1968.
* J. H. Ferziger, M. Perić and R. L. Street, Computational Methods for Fluid Dynamics, 4th ed.,
  Springer, 2020 (moving reference frames, the space conservation law).
* M. M. Rai, A conservative treatment of zonal boundaries for Euler equation calculations,
  Journal of Computational Physics 62(2), 472–503, 1986.
* I. Demirdžić and M. Perić, Space conservation law in finite volume calculations of fluid flow,
  International Journal for Numerical Methods in Fluids 8(9), 1037–1050, 1988.
