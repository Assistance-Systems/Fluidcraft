# Mooring: dynamic (lumped-mass) line at rest against the elastic catenary (exact solution) (`mooring-dynamic-static-catenary`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

**Status: verified.** The quick run compares the settled dynamic line with the exact elastic catenary (code verification, no measurement involved) and passes: the fairlead tensions agree to 0.11 % or better and the shape to 0.14 % of the depth with 40 segments (re-run 2026-12-17, release build). The run through a free-surface case is not set up; the moving line is compared with measurements in `mooring-dynamic-oscillated-cable`.

## Purpose
A dynamic line starts on the quasi-static elastic catenary of the same line and is settled onto the lumped model's own equilibrium. If the lumped model is right, that equilibrium must be the catenary's: the same tension at the fairlead and the same shape, up to the error of cutting the line into segments. This case checks that, for a line with part of it on the seabed, a taut line and a fully suspended one.

## Reference
Exact (code verification): the elastic catenary (Irvine 1981, *Cable Structures*, ch. 2): with H and V the horizontal and vertical tension at the fairlead and V_A = V − wL at the anchor,

    x = H/w [asinh(V/H) − asinh(V_A/H)] + H L/EA,
    z = H/w [√(1 + (V/H)²) − √(1 + (V_A/H)²)] + (V L − w L²/2)/EA.

reference.csv evaluates these for w = 1000 N/m, L = 1000 m, EA = 1 GN, H = 1 MN, V = 1.2 MN, in double precision, and gives x and z as the run's input.

## Set-up
* The fully suspended line: 1000 m, 1000 N/m in water, EA 1 GN, 40 segments, mass 113 kg/m (it does not enter the statics), anchor 818.283 m out and 542.946 m below the fairlead.
* A slack line: 230 m of the OC4-DeepCwind chain (1065.3 N/m, EA 753.6 MN), anchor 200 m out and 50 m below, with part on the seabed; a taut one: 205 m, 200 N/m, EA 50 MN.
* In Studio: a body's **Mooring lines** node, *Add a dynamic line (lumped mass)*, then the *Line segments*; the panel's *Line shapes at the start* shows the shape and `body.mooring_curve` the pretension.

## Results
Measured 2026-12-05 and re-run unchanged on 2026-12-17 (`cargo test --release -p fluidcraft-motion --test mooring_dynamic static_equilibrium -- --nocapture`, 40 segments):

| Line | H (dynamic / catenary) | V (dynamic / catenary) | Shape, largest difference |
| --- | --- | --- | --- |
| Slack, part on the seabed (OC4 chain, 230 m) | 18 051.3 / 18 070.9 N (-0.108 %) | 68 976.8 / 69 005.9 N (-0.042 %) | 0.070 m of 50 m depth (0.14 %) |
| Taut (205 m, 200 N/m) | 305 506.1 / 305 522.7 N (-0.005 %) | 96 983.5 / 96 987.7 N (-0.004 %) | below 0.001 m of 50 m |
| Fully suspended (1000 m, 1000 N/m) | 999 686.0 / 1 000 000.0 N (-0.031 %) | 1 199 782.6 / 1 200 000.0 N (-0.018 %) | 0.027 m of 542.9 m (0.005 %) |

The test asserts 1 % on H and V and 1 % of the depth on the shape. The 0.1 % is the lumped model's own discretisation (chords instead of arcs; it is expected to fall with the square of the segment length, which this case does not test separately).

## Tolerances
The test asserts 1 % on H and V and 1 % of the depth on the shape (the brief of the case), well above the measured 0.1 % so as not to depend on the discretisation's last digit; a missing term (weight of the half segment at the fairlead, the stretch) gives errors of several per cent.

## Known limitations
* The comparison is of a settled line with the catenary of the same line; the dynamic line's behaviour in motion is the subject of the other cases.
* The seabed is level at the anchor's height; clump weights are not in the catenary.

## How to run
`cargo xtask validate mooring-dynamic-static-catenary` runs the quick tier: `cargo test --release -p fluidcraft-motion --test mooring_dynamic static_equilibrium_matches_the_elastic_catenary_slack_and_taut` (a second once built).

## Sources (clean-room)
* Irvine, H. M. (1981). *Cable Structures*. MIT Press (Dover reprint 1992), ch. 2.
* docs/models/mooring.md (FluidCraft's mooring model and its references).
* Hall, M. & Goupee, A. (2015). Validation of a lumped-mass mooring line model with DeepCwind
  semisubmersible model test data. *Ocean Engineering* 104, 590–603.
* Huang, S. (1994). Dynamic analysis of three-dimensional marine cables. *Ocean Engineering*
  21(6), 587–605.
