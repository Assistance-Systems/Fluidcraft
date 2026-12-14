# Far-field noise: a monopole and a dipole through a permeable FW-H surface (exact solution) (`acoustics-monopole-dipole`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: not validated (skeleton).** The quick run is an exact-solution check of the
far-field solver that passes (code verification). What is not set up yet is the same check
through a run: a source in the flow solver, recorded on a permeable surface by the run, and
its far field against the exact one.

## Purpose
The basic check of the permeable Ffowcs Williams–Hawkings surface: the density, velocity and
pressure of a known sound field, sampled on a closed surface round its source, must give back
the source's own pressure outside the surface. A monopole checks the thickness (mass flux)
term, a point force the loading (momentum flux) term; the sphere is off-centre so the panels
see different delays. It is the check every far-field result in FluidCraft rests on.

## Reference
Exact solutions of the linear wave equation (code verification): the field of a point volume
source (monopole) and of a point force on the fluid (compact dipole, Curle 1955) in still
fluid, computed by `fluidcraft_acoustics::analytic` (acoustics/src/analytic.rs). The method is
that of the permeable-surface checks of Di Francescantonio (1997, J. Sound Vib. 202,
491–509) and Brentner & Farassat (2003, Prog. Aerosp. Sci. 39, 83–120). No uncertainty; the
error is the solver's (panelling, time sampling, interpolation to reception times).

## Set-up
* Still air, c₀ = 340 m/s, ρ₀ = 1.2 kg/m³.
* Monopole of volume flow q(t) = q₀ sin ωt at the origin, q₀ = 4π/(ρ₀ω) (1/r Pa far away),
  f = 100 Hz; point force F(t) = (0.3, 1.0, −0.5) sin ωt N at the origin.
* Permeable sphere of radius 1 m centred at (0.1, −0.05, 0.08) m, panels of about 0.1 m
  (λ/34).
* Record: 32 samples a period, 128 samples (4 periods), as a run would write it.
* Receivers at (10, 0, 0), (0, −7, 7) and (−3, 2, −8) m.
* Error: the largest difference between the computed and the exact pressure through time at a
  receiver, over the largest exact pressure there.

## Results
Measured on 2026-12-04 (`cargo test -p fluidcraft-acoustics --test exact permeable_sphere -- --nocapture`):

| Receiver (m) | Monopole error | Dipole error | Tolerance |
| --- | --- | --- | --- |
| (10, 0, 0) | 0.06 % | 0.04 % | 0.5 % |
| (0, −7, 7) | 0.03 % | < 0.01 % | 0.5 % |
| (−3, 2, −8) | 0.09 % | 0.03 % | 0.5 % |

A record of 8 samples, too short for the sound to cross the sphere (2R/c₀), is refused with
an error rather than giving a wrong signal. The monopole in a Mach 0.3 stream (same test
file) is heard within 0.08 % upstream, downstream and to the side; without the stream's frame
change the error upstream exceeds 10 %.

## Tolerances
The test asserts an error below 0.5 % at every receiver, five times the largest error
measured: room for changes to the panelling and the sampling, tight enough that a wrong sign
or a missing term, which give errors of order one, fails.

## Known limitations
* The exact fields are fed in directly; the recorder (sampling a run's cells onto the panels)
  is checked by its own unit tests, not here.
* Both sources are at rest; moving sources are `acoustics-rotating-sources`, a source in a
  stream is `a_monopole_in_a_stream_is_heard_up_and_downstream` in the same test file.

## How to run
`cargo xtask validate acoustics-monopole-dipole` (seconds once built), or
`cargo test -p fluidcraft-acoustics --test exact permeable_sphere -- --nocapture` to see the
errors.

## Sources (clean-room)
Ffowcs Williams & Hawkings (1969), Phil. Trans. R. Soc. A 264, 321–342; Farassat (2007),
NASA/TM-2007-214853; Brentner & Farassat (2003), Prog. Aerosp. Sci. 39, 83–120;
Di Francescantonio (1997), J. Sound Vib. 202, 491–509; Casalino (2003), J. Sound Vib. 261,
583–612; Curle (1955), Proc. R. Soc. Lond. A 231, 505–514. See docs/models/acoustics.md.
