# Enclosed rotating disk: moment coefficient (`fv-rotating-disk-enclosed`)

## Purpose
A disk turning inside a closed casing (a pump's impeller shroud, a turbine disk, a viscous
coupling) is the classic check of the torque a rotating wall feels, from fully laminar Couette
flow in a thin gap to turbulent boundary layers on disk and casing with a core of fluid turning
at about half the disk's rate. It exercises rotating walls (or a rotating zone around the disk),
the rotor torque report and, in regimes III and IV, the turbulence model in strongly swirling
flow.

## Reference
J. W. Daily and R. E. Nece (1960): experiments on disks of radius a in closed cylindrical
casings with axial gaps s on both faces, over a range of gap ratios G = s/a and Reynolds numbers
Re = ω a²/ν up to about 1e7. They identified four flow regimes (I laminar with merged boundary
layers, II laminar with separate boundary layers, III turbulent merged, IV turbulent separate),
measured the torque and fitted the moment coefficient C_M = 2 T / (ρ ω² a⁵) in each regime.

reference.csv holds only the exact laminar small-gap limit (regime I): with torsional Couette
flow across each gap, τ = μ ω r / s, and with T the torque on both faces, C_M = 2π / (G Re).
Later references quote Daily and Nece's correlations both for both faces and per face (half as
large), and not always with the same exponents: the measured coefficients of regimes II to IV
are to be transcribed from the original paper (figure and equation numbers) before the case is
run.

## Set-up
To be set up: a disk of radius a and thickness t, axial gaps s on both faces, a small radial
clearance at the rim, in a closed casing; axisymmetric (a thin wedge with periodic sides, or a
2D axisymmetric mesh when FluidCraft has one) or full 3D. The disk's faces and rim turn
(wall motion *rotating* about the shaft, or *turns with zone* inside a rotating zone around the
disk, whose surface stays a cylinder about the shaft); the casing is at rest. Report: the
torque on the disk about the shaft; the run's summary gives the torque, the shaft power and the
moment coefficient with R the disk's radius. Suggested points: G = 0.02, 0.06 and 0.2 at
Re = 1e3 (laminar), 1e5 and 1e6 (k-ω SST on low-y+ meshes), placed in their regimes with
Daily and Nece's regime map.

## Results
None yet. The quick tier runs the rotating-wall torque check on circular Couette flow
(`fv-couette-rotating`), which the disk builds on.

## Tolerances
See tolerances.toml (targets, not yet asserted).

## Known limitations
Not run yet. In regimes III and IV, eddy-viscosity models without rotation or curvature
corrections are known to misplace transition and the core's swirl in rotor–stator cavities;
expect the turbulent regimes to need care.

## How to run
`cargo xtask validate fv-rotating-disk-enclosed` (quick tier: the Couette torque check).

## Sources (clean-room)
* J. W. Daily and R. E. Nece, "Chamber dimension effects on induced flow and frictional
  resistance of enclosed rotating disks", *Journal of Basic Engineering* 82(1), 217–230, 1960.
* H. Schlichting and K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017 (flows on
  rotating disks).
* docs/models/rotating-frames.md.
