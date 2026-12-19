# EARSM k-ω (Hellsten 2005) on the zero-pressure-gradient flat plate (`fv-flat-plate-earsm`)

Status: **not validated.** Smoke tests on TMR's coarse layout run in seconds: −0.9 % against
TMR's SST at y+ 40 with all y+, −7.0 % with the sublayer resolved on a 30-row mesh (where SST
itself gave −7.6 % until 2026-12-19, before it took the cell mean of its ω sources next to
walls; this model keeps its sources at the cell centre); the runs on TMR's grids are still to
do.

## Purpose

The explicit algebraic Reynolds stress model (`Model::Earsm`, `fv/src/turbulence/earsm.rs`;
Hellsten 2005 on Wallin & Johansson 2000) on the simplest wall-bounded turbulent flow: skin
friction of a turbulent boundary layer at zero pressure gradient, and the anisotropy of its
stresses in the log layer. It checks Hellsten's k-ω equations and blended coefficients, the
anisotropy and its self-consistent N, the extra stress in the momentum equation (explicit, with
the wall-normal normal stress left to the pressure), the three wall treatments and the
turbulent onset behind TMR's symmetry plane.

## Reference

* NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat plate (Rumsey, Smith
  & Huang, AIAA 2010-4742), incompressible codes on the finest grid (545 × 385 points): C_f at
  x = 0.970084 is 0.0027174 with SST (FUN3D) and 0.0027291 with SA (FUN3D), code-to-code. TMR
  has no results of Hellsten's EARSM; the two models, which agree within 0.4 %, are the
  reference, as for [fv-flat-plate-rke](../fv-flat-plate-rke/README.md).
* The model's own log-layer equilibrium: −u'v'/k = −a12 = 0.2953 at P/ε = 1 (exact for the
  algebraic equation; Wallin & Johansson 2000).

`reference.csv` holds the TMR values `fv-flat-plate-rke` uses (typed in from TMR's files
there) and the equilibrium value.

## Set-up

Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible SIMPLEC, k and ω convected by
limitedLinear, TMR's free stream (k = 2.25e-7, ω = 125, ν_t/ν = 0.009). TMR's layout: a
symmetry plane for −1/3 < x < 0 ahead of the plate (16 columns) and the plate from 0 to 2 (60
columns), 2e-3 at the leading edge, 30 rows with the first cell at y+ 40 (all y+) or y+ 1 (low
y+) (`tmr_mesh(16, 60, 30, y+)` in `fv/tests/common/mod.rs`).

## Results

Smoke runs (`fv/tests/reynolds_stress.rs`), C_f at x = 0.97 against TMR's SST (0.0027174):

| Mesh | y+ | Wall treatment | C_f(0.97) | against SST | k-ω SST on the same mesh | C_f(0.05) | Iterations |
|---|---|---|---|---|---|---|---|
| TMR layout, 30 rows | 40 | AllYPlus | 0.002693 | −0.9 % | | 0.00454 | 322 |
| TMR layout, 30 rows | 1 | LowYPlus | 0.002528 | −7.0 % | −7.6 % | 0.00407 | 419 |
| TMR layout, 50 rows | 1 | LowYPlus | 0.002606 | −4.1 % | −5.4 % | 0.00417 | |
| TMR layout, 80 rows | 1 | LowYPlus | 0.002638 | −2.9 % | −4.3 % | 0.00422 | |

The resolved-sublayer runs converge towards TMR's value as the rows are added, and lie
slightly above SST's on the same mesh (the SST column is from before 2026-12-19; SST now gives
−0.4 % on 80 rows at y+ 1, and the EARSM, which keeps its sources at the cell centre, is
below it). The boundary layer is turbulent from the leading edge
(C_f at x = 0.05 well above the laminar 0.664/√Re_x). In the log layer (y+ 60–260 at x = 0.97)
−a12 = 0.295–0.297, a11 = 0.25, a22 = −0.25 and a33 = 0.000 (the model puts no anisotropy in
the spanwise stress of a two-dimensional mean flow), C_μ = 0.080–0.086.

## Tolerances

None in the harness yet (`tolerances.toml` says what the smoke test asserts: C_f within 3 % at
y+ 40 and within 10 % on the coarse resolved mesh, turbulent at x = 0.05, −a12 within 3 % of the
equilibrium, a33 ≈ 0). Planned: within 5 % of TMR's SST and SA on TMR's grids, the log law
within 1.0 in u+.

## Known limitations

* No runs on TMR's grid family yet. On the coarse 30-row mesh the resolved sublayer
  under-predicts C_f by 7 %, as SST did there until 2026-12-19.
* The choices recorded in the model's notes (σ ν_t with the model's own ν_t, no Kolmogorov
  bound on τ, no limit on C_μ, C_diff on) are to be checked against published results of the
  model.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test reynolds_stress earsm_on_the_plate -- --nocapture`
(about 10 s; the quick tier of `cargo xtask validate fv-flat-plate-earsm`).

## Sources (clean-room)

* A. Hellsten (2005), New advanced k-ω turbulence model for high-lift aerodynamics, AIAA J.
  43(9), 1857–1869.
* S. Wallin & A. V. Johansson (2000), An explicit algebraic Reynolds stress model for
  incompressible and compressible turbulent flows, J. Fluid Mech. 403, 89–132.
* C. L. Rumsey, B. R. Smith & G. P. Huang (2010), Description of a website resource for
  turbulence modeling verification and validation, AIAA Paper 2010-4742; NASA Turbulence
  Modeling Resource, 2D zero-pressure-gradient flat plate (grids and results).
