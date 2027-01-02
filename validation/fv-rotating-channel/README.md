# Channel rotating about its spanwise axis: turbulence damped on the stable side (`fv-rotating-channel`)

Also in [VALIDATION.md](../../VALIDATION.md#rotating-parts-a-channel-that-turns-about-its-span).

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
and of ν̃ (SA-RC), together with a rotating zone and rotational periodic sides.

## Reference
G. Brethouwer (2017), "Statistics and structure of spanwise rotating turbulent channel flow at
moderate Reynolds numbers", *J. Fluid Mech.* 828, 424–458: direct simulations at the Reynolds
number 20 000 of the mean velocity U and half the height h. friction.csv has the friction Reynolds
numbers u_τ h/ν of both walls for six rotation numbers 2Ωh/U from 0 to 1.2, copied from the
paper's table 1.

Background: Kristoffersen and Andersson (1993) simulated the same flow at a lower Reynolds number,
Johnston, Halleen and Lezius (1972) measured it.

## Set-up
`fv/tests/rotating_channel.rs`. Half the height is 1 m, the mean velocity 1 m/s. The channel is bent
round the axis it turns about with a radius of 1000 m, so large that the bend is nothing beside the
turning. The rotating zones solve for the absolute velocity, which grows along a straight channel
with the frame's Ω × r. Round the axis it is the same in every slice, so one slice of two cells
between rotational periodic sides holds the flow. A rotating zone holds the whole of it, and the
walls turn along. A force round the axis keeps the mean velocity at 1 m/s.

200 cells from wall to wall, the first one wall unit high where the friction is highest (50, 100
and 200 for the grids). Steady, until the friction moves by less than 0.1 % in 500 iterations, or
for 12 000 iterations at the longest, which is where the run at the rotation number 1.2 ends.

## Results
The version after 0.14.0. k-ω SST with the curvature correction, 200 cells, friction Reynolds
numbers of the two walls:

| 2Ωh/U | Unstable wall | simulated | | Stable wall | simulated | | Slope in the middle over 2Ω |
|---|---|---|---|---|---|---|---|
| 0 | 1017 | 1000 | +1.7 % | 1013 | 1000 | +1.3 % | |
| 0.15 | 1044 | 1107 | −5.7 % | 776 | 825 | −6.0 % | 0.67 |
| 0.45 | 919 | 964 | −4.7 % | 579 | 594 | −2.5 % | 1.00 |
| 0.65 | 796 | 851 | −6.4 % | 499 | 505 | −1.2 % | 1.00 |
| 0.9 | 628 | 677 | −7.2 % | 410 | 365 | +12.3 % | 0.98 |
| 1.2 | 435 | 501 | −13.2 % | 316 | 326 | −3.1 % | 0.96 |

Up to 0.65 both walls are within 6.5 % of the simulations. At 0.9 the stable wall, where only
patches of the simulated flow are turbulent, keeps too much friction, and at 1.2 the unstable wall
has too little. Status **partial**, for those two. From 0.45 up the velocity in the middle has the
slope 2Ω, as in the simulations: the fluid's absolute vorticity is nearly zero there.

At 0.45 the walls get 921 and 585 on 50 cells, 919 and 581 on 100, 919 and 579 on 200.

Without the correction k-ω SST gives both walls the same whether the channel turns or not: 1016 and
1015 at 0 and at 0.45, on 100 cells. That is how it has to be, for a scalar eddy viscosity cannot
feel a turning frame. 0.14.0 gave 940 and 1119 at 0.45. Its turbulent stress was ν_t ∇u without the
transposed half, so that the fluid's own turning counted as shear.

What other models give, on 100 cells:

| | At rest | 0.15 | 0.45 |
|---|---|---|---|
| Direct simulation | 1000, 1000 | 1107, 825 | 964, 594 |
| Spalart–Allmaras | 1008, 1009 | 978, 1056 | 1015, 1132 |
| Spalart–Allmaras with the curvature correction | 1012, 1004 | 954, 831 | 802, 644 |
| k-ω EARSM | 985, 983 | 1020, 932 | 1036, 822 |

Spalart–Allmaras alone leans the wrong way, since its vorticity is the absolute one. With the
correction it leans the right way, but the unstable wall gets 14 to 17 % too little. The EARSM model
feels the turning by itself, though less than it should.

The quick tier also holds a fixed profile in the turning frame and looks at the models alone
(`fv/tests/curvature.rs`, 40 cells, rotation number 0.2). Without the correction SST's eddy
viscosity is the same on both sides and Spalart–Allmaras's leans to the stable side. With it the
stable side's falls below half its plain value. A frame at rest leaves the models as they were.

## Tolerances
See tolerances.toml (the tests assert them).

## Known limitations
* At 0.15 and 0.45 the simulations have large rolls along the channel on the unstable side. A steady
  run of a slice has none, so what they carry must come from the model.
* On the stable side the simulated turbulence is there only in patches from 0.45 up. A steady model
  spreads it evenly.

## How to run
`cargo xtask validate fv-rotating-channel` (about 15 seconds of processor time), `--tier standard`
(six rotation numbers and three grids, about 4 minutes), `--tier full` (the other models, about a
minute more).

## Sources (clean-room)
* G. Brethouwer, "Statistics and structure of spanwise rotating turbulent channel flow at moderate
  Reynolds numbers", *J. Fluid Mech.* 828 (2017), 424–458, <https://arxiv.org/pdf/1612.00254>.
* R. Kristoffersen and H. I. Andersson, "Direct simulations of low-Reynolds-number turbulent flow in
  a rotating channel", *J. Fluid Mech.* 256 (1993), 163–197.
* J. P. Johnston, R. M. Halleen and D. K. Lezius, "Effects of spanwise rotation on the structure of
  two-dimensional fully developed turbulent channel flow", *J. Fluid Mech.* 56 (1972), 533–557.
* Spalart & Shur (1997), *Aerosp. Sci. Technol.* 1(5), 297–302; Shur et al. (2000), *AIAA J.*
  38(5), 784–792; Smirnov & Menter (2009), *J. Turbomach.* 131(4), 041010.
* docs/models/curvature-correction.md.
