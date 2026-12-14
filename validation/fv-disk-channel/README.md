# Propeller disk filling a slip channel: exact pressure jump (`fv-disk-channel`)

## Purpose
The simplest exact check of the propeller disk (body-force propeller, "virtual disk" in
STAR-CCM+, actuator disk or fan zone in Fluent): a disk that fills a channel with slip walls
cannot change the velocity (continuity), so all its thrust goes into a pressure jump T/A. It
checks that the force the disk puts in its cells integrates to the thrust exactly, that the
finite-volume solver takes the momentum source into its pressure–velocity coupling without
losing any of it, and that the run shows the force field and reports the disk's operating point.

## Reference
Exact solution (no measured data). For a control volume around the disk with plug flow in and
out, the steady momentum balance gives p_down − p_up = T/A. Momentum theory of the actuator
disk: Rankine (1865), Froude (1889); textbook form in Glauert (1947), The Elements of Aerofoil
and Airscrew Theory, 2nd ed., Cambridge University Press. reference.csv holds the exact values
for the set-up below.

## Set-up
Channel 1 m long and 0.1 m × 0.1 m, slip walls on all four sides, 40 × 2 × 2 hexahedra. Water
(ρ = 1000 kg/m³, μ = 1e-3 Pa·s) comes in at 1 m/s; the outlet is at 0 Pa; laminar, steady.
The disk is a cylinder at x = 0.5 m with the channel's area (radius 0.1/√π m = 0.0564 m, so it
holds all 2 × 2 cells of each layer), 0.1 m thick (4 cell layers, 16 cells), thrust 5 N
(C_T = T/(½ρU²A) = 1), torque 0.05 N·m, uniform load. In Studio: a block mesh, a region with
inlet, outlet and symmetry sides, and a physics zone "Propeller disk" with these settings.

## Results
The quick test (fv/tests/actuator_disk.rs) finds the upstream pressure within 1 % of −500 Pa
and the volume integral of the "Propeller force" field equal to the thrust to 1e-9 N. The cell
velocities wiggle by up to about 1–3 % next to the disk's faces (a step in a body force on a
collocated grid); the face fluxes stay at plug flow to 1e-4.

## Tolerances
1 % on the pressure jump: the steady iteration is stopped after 300 outer iterations; the jump
itself is exact. The thrust integral is exact by construction (round-off).

## Known limitations
One mesh only; no grid family. The velocity wiggle next to the disk's faces is a property of
the collocated discretisation of a stepped body force (Mencinger & Žun 2007); it shrinks with
more cells through the disk and a lighter load.

## How to run
`cargo xtask validate fv-disk-channel` (quick tier, seconds).

## Sources (clean-room)
* Rankine, W. J. M. (1865), On the mechanical principles of the action of propellers,
  Transactions of the Institution of Naval Architects 6, 13–39.
* Froude, R. E. (1889), On the part played in propulsion by differences of fluid pressure,
  Transactions of the Institution of Naval Architects 30, 390–405.
* Glauert, H. (1947), The Elements of Aerofoil and Airscrew Theory, 2nd ed., Cambridge
  University Press.
* Mencinger, J. & Žun, I. (2007), On the finite volume discretization of discontinuous body
  force field on collocated grid: application to VOF method, Journal of Computational Physics
  221(2), 524–538.
