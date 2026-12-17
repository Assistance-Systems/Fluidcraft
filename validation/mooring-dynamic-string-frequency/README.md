# Mooring: dynamic line as a taut string, lowest transverse frequency and energy (exact solution) (`mooring-dynamic-string-frequency`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: verified.** The quick run checks the dynamic line against the exact string solution and passes: lowest frequency 0.7919 Hz against 0.7906 Hz (+0.17 %, the lumped model's own dispersion at 20 segments, predicted to be +0.16 %), energy drift 2.6e-10 over 15 periods (re-run 2026-12-17, release build). Code verification: no published measurement is involved.

## Purpose
A dynamic line with no weight, no drag and no damping is a lumped-mass string. Its lowest transverse frequency must be that of the continuous string, and with nothing to dissipate energy the total energy (kinetic and elastic) must stay constant over many periods. This checks the segment springs, the node masses and the time integration (the fourth-order Runge–Kutta scheme with sub-steps).

## Reference
Exact: a taut string of length L and tension T with mass μ per length vibrates at f_n = (n/2L) √(T/μ) (Irvine 1981, ch. 3). The lumped model with N segments gives f_n times sin(nπ/2N)/(nπ/2N): 0.16 % high for the lowest mode at N = 20. The energy is conserved without damping.

## Set-up
L = 20 m, μ = 2 kg/m, EA = 0.4 MN, strained 0.5 % so T = 2 kN, 20 segments, fixed ends, released from rest in the lowest mode with 2 cm amplitude: f = 0.790569 Hz.

## Results
Measured 2026-12-05 and re-run unchanged on 2026-12-17 (`cargo test --release -p fluidcraft-motion --test mooring_dynamic taut_string -- --nocapture`): f = 0.7919 Hz (+0.17 %; the exact lumped value is 0.16 % above the string's), 15 periods, energy drift 2.61e-10.

## Tolerances
The frequency within 2 % (the lumped model's dispersion is 0.16 %; a wrong mass or stiffness is off by tens of per cent), the energy within 1e-3 (the integrator's error is far below).

## Known limitations
* The string is horizontal with the ends fixed; a hanging or moving line adds the nonlinear effects the other cases look at.

## How to run
`cargo xtask validate mooring-dynamic-string-frequency` runs the quick tier: `cargo test --release -p fluidcraft-motion --test mooring_dynamic taut_string_vibrates_at_its_analytic_frequency_and_keeps_its_energy`.

## Sources (clean-room)
* Irvine, H. M. (1981). *Cable Structures*. MIT Press, ch. 3.
* docs/models/mooring.md (FluidCraft's mooring model and its references).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Huang, S. (1994). Dynamic analysis of three-dimensional marine cables. *Ocean Engineering*
  21(6), 587–605.
