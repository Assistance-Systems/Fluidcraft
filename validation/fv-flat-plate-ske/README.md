# Standard k-ε (two-layer) on the zero-pressure-gradient flat plate (`fv-flat-plate-ske`)

Status: **not validated.** A smoke test on TMR's coarse layout runs in seconds and sits within
4 % of TMR's SST; the resolved-sublayer runs on the full meshes are still to do.

## Purpose

The standard k-ε model (`Model::StandardKEpsilon`, `fv/src/turbulence/ke.rs`) on the simplest
wall-bounded turbulent flow: skin friction of a turbulent boundary layer at zero pressure
gradient. It checks the model's equations and constants (Launder & Spalding 1974 with Launder
& Sharma's constants), its two-layer near-wall form shared with realizable k-ε, wall functions,
the turbulent onset behind TMR's symmetry plane, and that Kato–Launder production leaves a
boundary layer alone (strain and vorticity are equal in a thin shear layer).

## Reference

* NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat plate (Rumsey, Smith
  & Huang, AIAA 2010-4742), incompressible codes on the finest grid (545 × 385 points): C_f at
  x = 0.970084 is 0.0027174 with SST (FUN3D) and 0.0027291 with SA (FUN3D), code-to-code. TMR
  has no standard k-ε results; the two models, which agree within 0.4 %, are the reference, as
  for [fv-flat-plate-rke](../fv-flat-plate-rke/README.md).
* White's correlation C_f = 0.455 / ln²(0.06 Re_x) (F. M. White, Viscous Fluid Flow):
  0.0028745 at x = 0.97, 5–6 % above TMR's codes.

`reference.csv` holds the values `fv-flat-plate-rke` uses (typed in from TMR's files there).

## Set-up

Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible SIMPLEC, k and ε convected by
limitedLinear, TMR's free stream (k = 2.25e-7, ε = C_μ k ω = 2.53e-6, ν_t/ν = 0.009). TMR's
layout: a symmetry plane for −1/3 < x < 0 ahead of the plate (16 columns) and the plate from 0
to 2 (60 columns), 2e-3 at the leading edge, 30 rows with the first cell at y+ 40–50
(`tmr_mesh(16, 60, 30, y+)` in `fv/tests/common/mod.rs`).

## Results

Smoke runs (`fv/tests/turbulence_zoo.rs`), C_f at x = 0.97 against TMR's SST (0.0027174):

| Mesh | y+ | Wall treatment | Production | C_f(0.97) | against SST | C_f(0.05) | Converged |
|---|---|---|---|---|---|---|---|
| TMR layout, 30 rows | 50 | WallFunctions | ν_t S² | 0.002806 | +3.3 % | 0.00387 | yes |
| TMR layout, 30 rows | 40 | AllYPlus | Kato–Launder | 0.002791 | +2.7 % | 0.00434 | yes |

The boundary layer is turbulent from the leading edge (C_f at x = 0.05 about 3 times the
laminar 0.664/√Re_x). The standard model's log layer has κ = 0.433 (κ² = σ_ε (C2 − C1) √C_μ),
5 % above the 0.41 of the log law, and its C_f lands about 3 % above SST here, where realizable
k-ε lands 0–2 % below.

Since 2026-12-23 ν_t is bounded where the strain is strong (Durbin 1996). Less turbulence comes
off the leading edge with the bound: without it C_f was 0.6–0.7 % higher at x = 0.97, and 5–13 %
at x = 0.05.

## Tolerances

None in the harness yet (`tolerances.toml` says what the smoke test asserts: within 8 % of
TMR's SST, turbulent at x = 0.05, converged). The planned checks follow fv-flat-plate-rke:
within 5 % of TMR's SST and SA, the log law within 1.0 in u+.

## Known limitations

* No runs with the sublayer resolved (y+ ≈ 1) on the 80-row meshes yet; the two-layer form is
  the realizable model's, whose resolved runs lie 1–3 % below TMR's SST.
* The free stream of the two-layer form behaves as described for realizable k-ε: with TMR's
  free stream (k²/(νε) = 0.1) k decays to nothing ahead of the plate and the near-wall layer's
  ν_t takes over in the free stream; the boundary layer does not notice.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo standard_k_epsilon_on_the_plate -- --nocapture`
(about 20 s; the quick tier of `cargo xtask validate fv-flat-plate-ske`). Other meshes and wall
treatments: the ignored `survey` test, e.g.
`ZOO_MODEL=ske ZOO_WT=all ZOO_YP=1 ZOO_NY=80 ZOO_KL=1 cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo survey -- --ignored --nocapture`.

## Sources (clean-room)

* B. E. Launder & D. B. Spalding (1974), The numerical computation of turbulent flows, Comput.
  Methods Appl. Mech. Eng. 3, 269–289; B. E. Launder & B. I. Sharma (1974), Lett. Heat Mass
  Transfer 1(2), 131–137 (the constants).
* M. Kato & B. E. Launder (1993), The modelling of turbulent flow around stationary and
  vibrating square cylinders, Proc. 9th Symposium on Turbulent Shear Flows, Kyoto, 10.4.
* P. A. Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow 17(1), 89–90
  (the bound on ν_t).
* W. Rodi (1991), AIAA Paper 91-0216; M. Wolfstein (1969), Int. J. Heat Mass Transfer 12,
  301–318; T. Jongen (1998), PhD thesis, EPF Lausanne (the two-layer form).
* Simcenter STAR-CCM+ User Guide, theory: Standard K-Epsilon Two-Layer; ANSYS Fluent Theory
  Guide: standard k-ε model, enhanced wall treatment, standard wall functions.
* NASA TMR flat-plate pages and the data files named in fv-flat-plate-rke (numbers typed in, no
  files copied); F. M. White, Viscous Fluid Flow.
