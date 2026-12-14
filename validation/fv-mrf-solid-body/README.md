# Solid-body rotation in a closed rotating drum (`fv-mrf-solid-body`)

## Purpose
The simplest flow a rotor can make: a closed drum turning steadily, whose fluid ends up turning
with it as a solid body. It checks the two ways FluidCraft turns walls, each against the exact
answer:

* **walls that turn on their own** (wall motion *rotating*, rpm about an axis): the flow is
  solved in the fixed frame, and the swirl is carried by the convection term;
* **a rotating frame** (a rotating zone, *frozen rotor*, "Moving reference frame" in STAR-CCM+,
  "Frame motion" in Fluent) whose walls *turn with the zone*: the flow is solved as seen from
  the drum, where it is at rest, through the frame's flux and the Coriolis force.

A fluid at rest in the turning frame must stay at rest there, with the pressure holding the
centripetal acceleration (p = ρ Ω² r² / 2 + const): no spurious swirl, no torque.

## Reference
Exact solution (verification, no experiment): u = Ω × r everywhere; zero rate of strain, so
zero wall shear stress and zero torque on either cylinder (e.g. Greenspan 1968, ch. 1).

## Set-up
Annulus between R1 = 0.5 m and R2 = 1 m about the z axis, 0.1 m deep and one cell deep
(2D, front and back empty); 32 cells round and 8 across. Both cylinders no-slip, turning at
60 rpm about +z (right-handed: anticlockwise seen from +z). Fluid ρ = 1000 kg/m³,
μ = 100 Pa·s (laminar, Ω R2²/ν = 63). Steady SIMPLEC, 150 iterations from rest.

1. Walls turning on their own: both boundaries with wall motion `rotating`, 60 rpm, origin
   (0, 0, 0), axis (0, 0, 1).
2. Walls turning with a zone: a rotating zone *Drum* (cylinder about z, radius 2 m, so it holds
   the whole gap), 60 rpm, frozen rotor; both boundaries with wall motion `with_zone` *Drum*.

## Results
Largest |u − Ω × r| over the casing's speed Ω R2, and the torque on the inner cylinder over
the circular Couette torque of the same drum (`fv-couette-rotating`, 263 N·m), 32 × 8 cells:

| Run | velocity error | torque |
|---|---|---|
| walls turning on their own | 2.5 % | 0.7 % |
| walls turning with the zone | 0.23 % | 0.5 % |

Seen from the turning frame the fluid is at rest and nothing is convected, so the frame gives
the solid body ten times more closely than the fixed frame on the same coarse mesh.

## Tolerances
See tolerances.toml: about twice the measured errors on this mesh, so that a regression shows
and round-off does not.

## Known limitations
One coarse mesh, no refinement study yet. The status stays *not validated* until
`cargo xtask validate fv-mrf-solid-body` has been run on the reference machine; the case then
becomes *verified*.

## How to run
`cargo xtask validate fv-mrf-solid-body` (quick tier), or directly
`cargo test -p fluidcraft-fv --test rotating a_drum_whose_walls_all_turn_turns_its_fluid_as_a_solid_body`.
A few seconds.

## Sources (clean-room)
* H. P. Greenspan, *The Theory of Rotating Fluids*, Cambridge University Press, 1968 (ch. 1).
* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967
  (the equation of motion relative to rotating axes).
* docs/models/rotating-frames.md and the module documentation of `fluidcraft_fv::mrf`
  (formulation and its sources).
