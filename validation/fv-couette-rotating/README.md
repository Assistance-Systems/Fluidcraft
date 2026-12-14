# Circular Couette flow: a rotating inner cylinder, and a rotating frame around it (`fv-couette-rotating`)

## Purpose
The flow between a turning inner cylinder and a fixed outer one has an exact solution, for the
velocity and for the torque. The same flow is solved three ways, and must come out the same:

1. the inner wall turns on its own (wall motion *rotating*: a shaft, a rotating cylinder);
2. a rotating zone out to r = 0.75 m turns with the inner wall (a *frozen rotor*, the moving
   reference frame of STAR-CCM+ and Fluent's MRF): inside it the flow is solved as seen from the
   rotor, outside as seen from the casing, and the zone's surface (a cylinder about the axis)
   joins the two;
3. the zone holds the whole gap, with the casing at rest inside it: a wall at rest that is a
   surface of revolution about the axis is right inside a rotating zone.

The absolute velocity does not depend on the frame. The case also checks the rotor torque
report (torque about the axis, shaft power, moment coefficient), which needs the shear stress
of a turning wall, μ ∂(u − Ω × r)/∂n.

## Reference
Exact solution (verification): u_θ(r) = A r + B / r, u_r = 0, with
A = −Ω R1² / (R2² − R1²) and B = Ω R1² R2² / (R2² − R1²); the fluid's torque on the inner
cylinder per unit length T' = −4π μ Ω R1² R2² / (R2² − R1²), against its rotation
(e.g. Batchelor 1967, ch. 4; Schlichting & Gersten 2017, ch. 5). reference.csv lists u_θ at three
radii, the torque on the 0.1 m deep annulus (−263.19 N·m) and the shaft power P = −T Ω (1653.7 W).

## Set-up
Annulus between R1 = 0.5 m and R2 = 1 m about z, 0.1 m deep and one cell deep (2D); 32 cells
round, 8 across (also run on 48 × 12). Inner cylinder *Rotor*: no-slip, 60 rpm about +z
(anticlockwise seen from +z). Outer cylinder *Casing*: no-slip, at rest. Fluid ρ = 1000 kg/m³,
μ = 100 Pa·s (laminar, Ω R1 (R2 − R1)/ν = 16, well below the onset of Taylor vortices).
Steady SIMPLEC, 250 iterations from rest. The zone of run 2 is a cylinder about z of radius
0.75 m (60 rpm, frozen rotor), with *Rotor* turning with it; in run 3 its radius is 2 m.

## Results
32 × 8 cells: largest velocity error 1.7 to 2.5 % of the wall speed and torque within 1 % in all
three runs; 48 × 12 cells: 0.8 to 1.2 % and 0.4 % (second order). Without the turning wall's
shear correction μ Ω × n the torque would miss μ u_θ / r, 3/8 of the exact torque here.

## Tolerances
See tolerances.toml: 3 % on the velocity and 2 % on the torque on 32 × 8 cells, above the
measured errors so that round-off does not trip them, below what a lost term would give.

## Known limitations
Laminar and two-dimensional; no turbulence model with rotation or curvature corrections is
exercised. The status stays *not validated* until `cargo xtask validate fv-couette-rotating`
has been run on the reference machine; the case then becomes *verified*.

## How to run
`cargo xtask validate fv-couette-rotating` (quick tier), or directly
`cargo test -p fluidcraft-fv --test rotating`. Seconds.

## Sources (clean-room)
* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967 (ch. 4,
  flow between rotating cylinders).
* H. Schlichting and K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017 (ch. 5, exact
  solutions of the Navier–Stokes equations).
* J. Y. Luo, R. I. Issa and A. D. Gosman, "Prediction of impeller-induced flows in mixing vessels
  using multiple frames of reference", IChemE Symposium Series 136, 549–556, 1994.
* docs/models/rotating-frames.md and the module documentation of `fluidcraft_fv::mrf`.
