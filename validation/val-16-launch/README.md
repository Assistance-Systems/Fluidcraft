# VAL-16: launch calculator

The launch calculator (WP-MOT-05) computes the free-fall lifeboat's state just above the water
from physical inputs: ramp angle, ramp end height, slide length, friction, mass, CG, pitch
inertia and skid line. The CFD run starts from this hand-off state, so the user never types an
impact speed.

## What is checked

| Check | Reference | Tolerance |
|---|---|---|
| Speed when the CG passes the ramp end | v = √(2g(sin β − μ cos β)L), exact | 1e-9 m/s |
| Energy over the whole launch with μ = 0 and no drag (skid, tipping with the contact force solved as a constraint, free fall) | Conservation | 1e-6 relative |
| Free fall after lift-off | a_z = −g, constant v_x and pitch rate | 1e-6 m/s² |
| Step convergence | Δt = 0.2 ms vs 0.1 ms | 1e-4° pitch, 1e-5 m/s speed |
| Friction and drag | Both lower the hand-off speed | qualitative |

## Results (2026-11-28)

All checks pass (`cargo test -p fluidcraft-motion --test val16`). For the generic boat in
`case.toml` the calculator gives:

| Event | Time |
|---|---|
| Release | 0.000 s |
| CG over the ramp end (5.47 m/s) | 1.097 s |
| Stern leaves the ramp | 1.685 s |
| Hand-off, lowest point 0.40 m above water | 2.779 s |

Hand-off: speed 18.69 m/s, path angle 72.7° below horizontal, pitch 66.2° bow-down, pitch
rate 21.9 °/s.

## Still open

The comparison with **published launch data** (pitch, pitch rate and speed at water contact
from model tests or 3D CFD of the ramp phase) is not done yet: it needs a data set with the
boat's mass properties and ramp geometry. Until then this case is marked `partial`, and the
calculator is verified (it solves its equations correctly) but not validated (the equations
match a real launch). The model also leaves out the hook/release dynamics, ramp elasticity and
the 3D roll of a boat on a ship with heel or trim.

Sources: planar rigid-body dynamics with a sliding unilateral contact (Meriam & Kraige,
*Engineering Mechanics: Dynamics*, ch. 6), Baumgarte (1972) constraint stabilisation; phase
split as in the free-fall lifeboat literature (e.g. Boef 1992, Ocean Engineering).
