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
* Quick tier: 4 x 24 x 8 cells (frozen rotor), 2 x 16 and 2 x 20 by 8 (sliding mesh).

## Results
Quick tier on fbc96cb + this branch (fv/tests/vof_rotation.rs): frozen rotor, worst ring
height 1.4 % of the rise off the paraboloid, liquid slip 0.003 m/s; sliding mesh, 2.5 % of the
rise, the liquid's angular momentum 0.962 of the solid body's. No mesh study yet.

## Tolerances
3 % (frozen rotor) and 5 % (sliding mesh) of the rise on the tiny quick meshes, which hold the
rise in two or three cell heights; tolerances.toml says what each test asserts.

## Known limitations
On a sliding mesh the walls take the solver's zero-gradient pressure, so cells along the curved
walls of the fixed ring miss part of the centripetal pressure gradient: the liquid's angular
momentum comes out about 4 % low on the quick mesh. The air, with almost no viscosity, keeps
the swirl it gets as the surface moves; the checks are on the liquid.

## How to run
`cargo xtask validate vof-rotating-tank-paraboloid` (quick tier, seconds), or
`cargo test -p fluidcraft-fv --profile fast --test vof_rotation paraboloid`.

## Sources (clean-room)
* H. P. Greenspan, The Theory of Rotating Fluids, Cambridge University Press, 1968.
* J. H. Ferziger, M. Perić and R. L. Street, Computational Methods for Fluid Dynamics, 4th ed.,
  Springer, 2020 (moving reference frames, the space conservation law).
* M. M. Rai, A conservative treatment of zonal boundaries for Euler equation calculations,
  Journal of Computational Physics 62(2), 472–503, 1986.
* I. Demirdžić and M. Perić, Space conservation law in finite volume calculations of fluid flow,
  International Journal for Numerical Methods in Fluids 8(9), 1037–1050, 1988.
