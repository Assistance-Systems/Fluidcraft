# Actuator disk in open flow: Rankine-Froude momentum theory (`fv-disk-momentum-theory`)

## Purpose
The classic check of an actuator disk (propeller disk, "virtual disk" in STAR-CCM+, fan zone or
actuator disk in Fluent): a uniformly loaded disk in a wide stream accelerates the flow through
it to the mean of the free stream and the far wake, and its slipstream reaches √(1 + C_T) U far
behind it. A braking disk (a wind turbine or porous screen) slows its wake to √(1 − |C_T|) U.
It checks the disk's force, its pressure jump and the slipstream it makes, and the momentum-theory
advance speed the open-water mode takes off the disk's own average speed.

## Reference
Momentum theory (exact within the theory: inviscid, no swirl, unbounded):
Rankine (1865), Froude (1889); textbook form in Glauert (1947) and, for braking disks, Burton,
Jenkins, Sharpe & Bossanyi (2011). With C_T = T/(½ρU²A): far wake u_w = U√(1 + C_T), at the disk
u_d = (U + u_w)/2, pressure jump Δp = T/A. A braking disk with axial induction a has
C_T = 4a(1 − a) and u_w = (1 − 2a)U; momentum theory holds up to a = ½ (C_T = 1), beyond which
the turbulent wake state sets in (Glauert 1926). reference.csv holds the theory's values for
C_T = 0.5, 1, 2 and the braking −0.5 and −8/9 (Betz optimum, a = 1/3).

## Set-up
A disk of diameter D and thickness D/20 at the origin, axis along x, uniform load, no swirl
(torque 0). The domain runs 10 D upstream, 20 D downstream and 10 D to each side (blockage
below 1 %), slip sides, inflow U, outlet at 0 Pa, laminar and steady with a small viscosity.
Mesh: a refinement zone around the disk and its slipstream with at least 10 cells along the
radius and 5 through the thickness (ITTC 7.5-03-03-01 asks for 10 along the radius). Measured:
axial velocity on the axis at the disk and 5–10 D behind it, the pressure jump across the disk.

## Results
Not run yet. The quick tier runs the channel smoke test (`fv-disk-channel`'s flow), which checks
that the disk's thrust goes into the momentum balance exactly.

## Tolerances
Targets in tolerances.toml: 2 % on the far-wake speed and the pressure jump, 3 % on the speed at
the disk (the smeared disk and the viscous wake take a little off). Not yet asserted.

## Known limitations
The open-flow runs need a 3D mesh refined around the disk (about 10⁵ cells): too large for the
quick tier and not built yet. A finite domain adds blockage (Glauert's tunnel correction); the
domain above keeps it below 1 %. Momentum theory has no swirl: run with the torque at zero.

## How to run
`cargo xtask validate fv-disk-momentum-theory` (quick tier: the smoke test, seconds).

## Sources (clean-room)
* Rankine, W. J. M. (1865), On the mechanical principles of the action of propellers,
  Transactions of the Institution of Naval Architects 6, 13–39.
* Froude, R. E. (1889), On the part played in propulsion by differences of fluid pressure,
  Transactions of the Institution of Naval Architects 30, 390–405.
* Glauert, H. (1926), A general theory of the autogyro, Aeronautical Research Council R&M 1111.
* Glauert, H. (1947), The Elements of Aerofoil and Airscrew Theory, 2nd ed., Cambridge
  University Press.
* Burton, T., Jenkins, N., Sharpe, D. & Bossanyi, E. (2011), Wind Energy Handbook, 2nd ed.,
  Wiley, ch. 3.
* ITTC (2024), Practical guidelines for ship self-propulsion CFD, Recommended procedure
  7.5-03-03-01.
