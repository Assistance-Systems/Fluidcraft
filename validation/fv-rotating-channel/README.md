# Channel rotating about its spanwise axis: turbulence damped on the stable side (`fv-rotating-channel`)

## Purpose
The basic check of the curvature correction in system rotation. A fully developed channel flow
that turns about its spanwise axis stays a parallel flow, but the Coriolis force acts on the
turbulence: on the side where the shear's vorticity runs against the frame's rotation (the
unstable or pressure side) the eddies grow, on the other (the stable or suction side) they are
damped and, at higher rotation, the flow there turns nearly laminar. The mean profile becomes
asymmetric, with a core whose absolute vorticity is nearly zero. Plain eddy-viscosity models
do not see any of this (SST gives a symmetric profile; Spalart–Allmaras, which takes the
absolute vorticity, even leans the wrong way). It exercises the frame term of the correction,
r* = S/W with the frame's rotation in W, and the factor on the production of k and ω (SST-CC)
and of ν̃ (SA-RC).

## Reference
* R. Kristoffersen and H. I. Andersson (1993), "Direct simulations of low-Reynolds-number
  turbulent flow in a rotating channel", *J. Fluid Mech.* 256, 163–197. DNS at several rotation
  numbers: mean velocity, friction velocity on both sides, Reynolds stresses.
* J. P. Johnston, R. M. Halleen and D. K. Lezius (1972), "Effects of spanwise rotation on the
  structure of two-dimensional fully developed turbulent channel flow", *J. Fluid Mech.* 56(3),
  533–557. Experiment: the wall friction on the two sides and the stabilisation of the suction
  side.

reference.csv holds no values yet: none are certain enough to enter without digitising the
paper's figures, which is left for when the case is built.

## Set-up
A plane channel of height 2h turning at Ω about the spanwise axis z with the fluid in it (a
rotating zone holding the whole channel, the walls turning with it), at the DNS's bulk
Reynolds number and rotation numbers Ro = 2Ωh/U_b. Wall-resolved mesh (y+ ≈ 1), about 100
cells across, refinement 50/100/200. k-ω SST and Spalart–Allmaras with and without *Curvature
correction* (strength 1, ticked under the turbulence model in Studio).

FluidCraft's rotating zones solve for the absolute velocity, and in a channel turning about a
spanwise axis that velocity is not periodic along the flow (the frame's Ω × r grows along it).
So the channel cannot simply be a periodic cell inside a rotating zone: the case needs either a
channel long enough for the flow to develop, with an inlet and an outlet inside the zone, or a
Coriolis body force on the velocity relative to the frame in a periodic cell, which FluidCraft
does not have yet.

## Results
None recorded yet as a validation run. The quick tier's test holds a fully developed profile
(a 1/7 power law) fixed in the turning frame (Ro ≈ 0.2, 40 cells across) and lets the
turbulence models settle on it. It asserts: without the correction SST's eddy viscosity is the
same on both sides (within 5 %), Spalart–Allmaras's leans to the stable side; with it the
stable side's eddy viscosity falls below half its plain value and the unstable side's is more
than 1.2 times the stable side's, for both models; a frame at rest leaves them as they were (to
one part in 10⁶).

## Tolerances
See tolerances.toml (planned, not asserted yet).

## Known limitations
The quick tier does not solve the momentum equation: it checks the models' response to a given
flow, not the asymmetric profile the correction leads to. The full case waits for a periodic
rotating channel (see Set-up). The DNS is at a low Reynolds number; wall functions are out of
place there, so the case needs a wall-resolved mesh.

## How to run
`cargo xtask validate fv-rotating-channel` (quick tier), or directly
`cargo test --profile fast -p fluidcraft-fv --test curvature a_rotating_channel` (a few
seconds).

## Sources (clean-room)
* Kristoffersen & Andersson (1993); Johnston, Halleen & Lezius (1972).
* Spalart & Shur (1997), *Aerosp. Sci. Technol.* 1(5), 297–302; Shur et al. (2000), *AIAA J.*
  38(5), 784–792; Smirnov & Menter (2009), *J. Turbomach.* 131(4), 041010.
* docs/models/curvature-correction.md.
