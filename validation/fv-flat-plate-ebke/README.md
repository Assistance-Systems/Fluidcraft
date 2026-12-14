# Elliptic-blending k-ε on the zero-pressure-gradient flat plate (`fv-flat-plate-ebke`)

Status: **not-validated** (skeleton). A smoke test runs at the quick tier; the skin friction at
x = 0.97 is 19 % above TMR's SST value, and the cause is not yet understood.

## Purpose

Checks the elliptic-blending k-ε model of Billard & Laurence (2012) in the finite-volume solver
(`elliptic_blending_k_epsilon`, `fv/src/turbulence/ebke.rs`) on the developing turbulent
boundary layer of the NASA Turbulence Modeling Resource (TMR): the skin friction of a
boundary layer resolved to the wall (first cell at y⁺ ≈ 1) at Re_x up to 10⁷, the turbulent
onset behind the leading edge from the free stream, and the full solver (SIMPLE, the
symmetry plane ahead of the leading edge, inlet and outlet) with the model's four equations.
It complements `fv-channel-ebke`, which checks the near-wall model alone at Re_τ 395 and 590.

## Reference

* NASA Turbulence Modeling Resource, 2D zero-pressure-gradient flat plate (Rumsey, Smith &
  Huang, AIAA 2010-4742), incompressible codes on the finest grid (545 × 385 points): C_f at
  x = 0.970084 is 0.0027174 with SST (FUN3D; SC/Tetra 0.0027212, GHOST 0.0027109) and 0.0027291
  with SA (FUN3D; SC/Tetra 0.0027294); the rows of validation/fv-flat-plate-rke/reference.csv,
  typed in from TMR's files `cf_incomp_results_sstv.dat` and `cf_incomp_results_sa.dat`
  (code-to-code). TMR has no elliptic-blending k-ε results; two well-converged models that
  agree within 0.4 % are the reference.
* White's correlation C_f = 0.455 / ln²(0.06 Re_x) (F. M. White, Viscous Fluid Flow):
  0.0028745 at x = 0.97, 5–6 % above TMR's codes.
* Still to be digitised: C_f along the plate and the velocity profile at x = 0.97 from the same
  TMR files.

## Set-up

* Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible SIMPLE (α_u 0.7, α_p 0.3).
* TMR's layout (`tmr_mesh` in `fv/tests/common/mod.rs`): a symmetry plane for −1/3 < x < 0
  ahead of the plate, the plate from 0 to 2, domain 1 high with a symmetry plane on top,
  fixed pressure at the outlet; columns growing from 2e-3 at the leading edge; rows with the
  first cell at y⁺ ≈ 1 near x = 1 (0.7–2.2 along the plate).
* The test's mesh: 12 columns ahead of the plate, 40 along it, 50 rows; at most 1500
  iterations (it converges, all residuals below 1e-7, in about 900). `EBKE_PLATE=nx_up,nx,ny`
  takes another.
* Elliptic-blending k-ε with the low-y⁺ wall treatment (the only one it has). Free stream:
  1 % turbulence intensity at ν_t/ν = 10. TMR's free stream for the k-ω models (ν_t/ν = 0.009)
  is available with `EBKE_TMR_FREESTREAM=1`, but the boundary layer then stays laminar (Known
  limitations).

## Results

C_f along the plate with 1 % free-stream turbulence; "laminar" is Blasius, 0.664/√Re_x.

| x | 0.02 | 0.05 | 0.1 | 0.2 | 0.5 | 0.97 | 1.5 |
|---|---|---|---|---|---|---|---|
| (12 + 40) × 50, the test | 0.002077 | 0.001284 | 0.005108 | 0.004322 | 0.003628 | 0.003246 | 0.003031 |
| (16 + 60) × 60 | 0.002074 | 0.001326 | 0.005131 | 0.004304 | 0.003607 | 0.003226 | 0.003012 |
| C_f / laminar (the test) | 1.0 | 1.0 | 5.4 | 6.5 | 8.6 | 10.8 | 12.5 |

At x = 0.97: +19.5 % against TMR's SST, +18.9 % against SA and +12.9 % against White on the
test's mesh; +18.7 % against SST on (16 + 60) × 60. The boundary layer is laminar to x ≈ 0.05
(Re_x 2.5·10⁵) and turbulent by x = 0.1, then C_f falls along the plate as it should. No
refinement study yet.

## Tolerances

tolerances.toml, asserted by the test: C_f(0.97) within 25 % of TMR's SST (a wide smoke-test
limit around the measured +19.5 %, to be tightened once the excess is understood); turbulent at
x = 0.97 (C_f above 5 × laminar) and falling along the plate (C_f(0.5) > C_f(0.97) > C_f(1.5)).

## Known limitations

* **The skin friction is high**: 19 % above SST at x = 0.97 (Re_x = 4.85·10⁶). The channel
  (`fv-channel-ebke`) shows the same trend with the Reynolds number: C_f +0.9 % against Dean's
  correlation at Re_τ 395, +2.4 % at 590, +15.5 % at 5200, the log-law intercept falling from
  5.0 to 4.1, because k and ν_t next to the wall grow with the Reynolds number (see
  `fv-channel-ebke`; an independent one-dimensional solver of the same equations agrees). The
  near-wall sink E is FluidCraft's reading of the published model
  (docs/models/elliptic-blending-k-epsilon.md, *Where the sources differ*).
* **Apparent transition with a quiet free stream.** With TMR's free stream for the k-ω models
  (ν_t/ν = 0.009) the boundary layer stays laminar over the whole plate (to Re_x = 10⁷); with
  1 % at ν_t/ν = 10 it turns turbulent between x = 0.05 and 0.1. Models resolved to the wall
  show this (Rumsey 2007); the advisor's `bp.boundary.ebke_free_stream` warns below an inlet
  ratio of 1 and sets 10.
* Coarse mesh (the smoke test); the (16 + 60) × 60 run differs by 0.8 % at x = 0.97.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test ebke tmr_flat_plate -- --nocapture` (about
20 s); it prints C_f along the plate and the wall y⁺. `EBKE_PLATE=nx_up,nx,ny` takes another
mesh, `EBKE_TMR_FREESTREAM=1` TMR's free stream. `cargo xtask validate fv-flat-plate-ebke` runs
the same test.

## Sources (clean-room)

* Billard, F. and Laurence, D. (2012), "A robust k–ε–v²/k elliptic blending turbulence model
  applied to near-wall, separated and buoyant flows", Int. J. Heat Fluid Flow 33(1), 45–58.
* Manceau, R. and Hanjalić, K. (2002), "Elliptic blending model: a new near-wall
  Reynolds-stress turbulence closure", Phys. Fluids 14(2), 744–754.
* Simcenter STAR-CCM+ User Guide, theory: Elliptic Blending K-Epsilon model (equations only).
* NASA TMR flat-plate pages and the data files named above (numbers typed in, no files
  copied); Rumsey, C. L., Smith, B. R. and Huang, G. P. (2010), "Description of a website
  resource for turbulence modeling verification and validation", AIAA Paper 2010-4742.
* Rumsey, C. L. (2007), "Apparent transition behavior of widely-used turbulence models",
  Int. J. Heat Fluid Flow 28(6), 1460–1471.
* F. M. White, Viscous Fluid Flow, McGraw-Hill.
