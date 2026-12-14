# Far-field noise: rotating monopole and dipole through fixed and turning FW-H surfaces (exact solution) (`acoustics-rotating-sources`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated (skeleton).** The quick run is an exact-solution check of the
far-field solver that passes (code verification). What is not set up yet is the same check
through a run of a rotating body.

## Purpose
Moving sources are where formulation 1A earns its keep: the Doppler factor 1/(1 − M_r), the
retarded times of sources that move, and the terms in the surface's acceleration. A monopole
and a dipole turn on a rotor arm at Mach 0.3; their sound is sampled on a permeable sphere at
rest round the rotor, and the monopole's also on a small sphere turning with it (panels up to
Mach 0.45), so both the moving sources and the moving-surface terms of the formulation are
checked. The advanced-time algorithm sends each panel's samples forward to the receivers, so
the turning surface costs no more than the fixed one.

## Reference
Exact solutions (code verification): the retarded potential of a monopole moving on a circle,
φ = −[q(τ) / (4π r (1 − M_r))]_ret with τ solving t − τ = |x − s(τ)|/c₀ (Dowling & Ffowcs
Williams 1983, *Sound and Sources of Sound*, moving sources), and a dipole as two such
monopoles of opposite sign close together, computed by
`fluidcraft_acoustics::analytic::Rotating` (acoustics/src/analytic.rs). The checks follow the
rotating-source tests of formulation 1A in Brentner & Farassat (2003, Prog. Aerosp. Sci. 39,
83–120). No uncertainty; the error is the solver's.

## Set-up
* Still air, c₀ = 340 m/s, ρ₀ = 1.2 kg/m³.
* Rotor: sources on a circle of radius 0.3 m about the z axis, Ω = 340 rad/s (54 rev/s),
  source Mach number 0.3.
* Monopole q(τ) = q₀ sin ωτ, q₀ = 4π/(ρ₀ω), f = 150 Hz; dipole: two monopoles of opposite
  sign 0.02 m apart along the arm, q₀ = 40π/(ρ₀ω).
* Fixed permeable sphere of radius 1 m at the origin, panels of about 0.1 m; turning sphere of
  radius 0.15 m round the monopole, panels of about 0.03 m, turning with the rotor.
* Record: 48 samples a period of 150 Hz, 200 samples.
* Receivers at (10, 0, 0), (0, 6, 8) and (−4, −4, −6) m.
* Error: the largest difference between the computed and the exact pressure through time at a
  receiver, over the largest exact pressure there.

## Results
Measured on 2026-12-04 (`cargo test -p fluidcraft-acoustics --test exact rotating_sources -- --nocapture`):

| Receiver (m) | Monopole, fixed sphere | Dipole, fixed sphere | Monopole, turning sphere | Tolerance |
| --- | --- | --- | --- | --- |
| (10, 0, 0) | 0.10 % | 0.10 % | 0.03 % | 0.5 % |
| (0, 6, 8) | 0.08 % | 0.10 % | 0.03 % | 0.5 % |
| (−4, −4, −6) | 0.06 % | 0.09 % | 0.02 % | 0.5 % |

## Tolerances
The test asserts an error below 0.5 % at every receiver, five times the largest error
measured, as for the sources at rest: a wrong Doppler factor or a missing acceleration term
gives errors of tens of per cent.

## Known limitations
* Permeable surfaces in a run must be at rest in the mesh's frame today; the turning surface
  here is fed with exact data. Solid walls of a moving body are recorded with their motion.
* Subsonic sources only (M_r < 1).

## How to run
`cargo xtask validate acoustics-rotating-sources` (seconds once built), or
`cargo test -p fluidcraft-acoustics --test exact rotating_sources -- --nocapture` to see the
errors.

## Sources (clean-room)
Ffowcs Williams & Hawkings (1969), Phil. Trans. R. Soc. A 264, 321–342; Farassat (2007),
NASA/TM-2007-214853; Brentner & Farassat (2003), Prog. Aerosp. Sci. 39, 83–120; Casalino
(2003), J. Sound Vib. 261, 583–612; Dowling & Ffowcs Williams (1983), Sound and Sources of
Sound, Ellis Horwood. See docs/models/acoustics.md.
