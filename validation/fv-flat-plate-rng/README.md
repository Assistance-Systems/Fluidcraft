# RNG k-ε (two-layer) on the zero-pressure-gradient flat plate (`fv-flat-plate-rng`)

Status: **not validated.** A smoke test on TMR's coarse layout runs in seconds and sits within
1 % of TMR's SST; the resolved-sublayer runs on the full meshes are still to do.

## Purpose

The RNG k-ε model (`Model::RngKEpsilon`, `fv/src/turbulence/ke.rs`) on the simplest
wall-bounded turbulent flow: skin friction of a turbulent boundary layer at zero pressure
gradient. It checks the model's constants and its R term (Yakhot et al. 1992) in a boundary
layer, where the strain parameter η = S k/ε is near 1/√C_μ = 3.44 in the log layer and the R
term raises the sink of ε (C2* = 2.18 there), the two-layer near-wall form shared with the
other k-ε models, wall functions and the turbulent onset behind TMR's symmetry plane.

## Reference

* NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat plate (Rumsey, Smith
  & Huang, AIAA 2010-4742), incompressible codes on the finest grid (545 × 385 points): C_f at
  x = 0.970084 is 0.0027174 with SST (FUN3D) and 0.0027291 with SA (FUN3D), code-to-code. TMR
  has no RNG k-ε results; the two models, which agree within 0.4 %, are the reference, as for
  [fv-flat-plate-rke](../fv-flat-plate-rke/README.md).
* White's correlation C_f = 0.455 / ln²(0.06 Re_x) (F. M. White, Viscous Fluid Flow):
  0.0028745 at x = 0.97, 5–6 % above TMR's codes.

`reference.csv` holds the values `fv-flat-plate-rke` uses (typed in from TMR's files there).

## Set-up

As [fv-flat-plate-ske](../fv-flat-plate-ske/README.md): Re = 5 million per unit length, TMR's
layout with 30 rows and the first cell at y+ 40–50, TMR's free stream (ε = C_μ k ω with the
model's C_μ = 0.0845).

## Results

Smoke runs (`fv/tests/turbulence_zoo.rs`), C_f at x = 0.97 against TMR's SST (0.0027174):

| Mesh | y+ | Wall treatment | C_f(0.97) | against SST | C_f(0.05) | Converged |
|---|---|---|---|---|---|---|
| TMR layout, 30 rows | 50 | WallFunctions | 0.002710 | −0.3 % | 0.00389 | yes |
| TMR layout, 30 rows | 40 | AllYPlus | 0.002693 | −0.9 % | 0.00432 | yes |

The boundary layer is turbulent from the leading edge. The RNG model's log layer has κ = 0.398
(κ² = σ_ε (C2* − C1) √C_μ with C2* = 2.18 at η = 3.44), close to the log law's 0.41.

Since 2026-12-23 ν_t is bounded where the strain is strong (Durbin 1996). Less turbulence comes
off the leading edge with the bound: without it C_f was 0.7–0.8 % higher at x = 0.97, and 6–13 %
at x = 0.05.

Where the boundary layer turns turbulent ε rises by orders of magnitude along the plate, and
the bounded (TVD) convection then takes more ε out of a cell than it holds. The ε equation of
the standard and RNG models makes that explicit net loss implicit in the cell value (Patankar's
rule, as the other transport equations of the solver do); without it the RNG model's ε fell to
its floor at x ≈ 0.4, ν_t jumped by ten orders of magnitude and the run diverged.

## Tolerances

None in the harness yet (`tolerances.toml` says what the smoke test asserts: within 8 % of
TMR's SST, turbulent at x = 0.05, converged). The planned checks follow fv-flat-plate-rke.

## Known limitations

* No runs with the sublayer resolved (y+ ≈ 1) on the 80-row meshes yet.
* The model runs in its high-Reynolds-number form; the theory's differential viscosity
  relation for low Reynolds numbers is replaced by the two-layer treatment near walls, and the
  swirl modification some codes add is not included.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo rng_k_epsilon_on_the_plate -- --nocapture`
(about 20 s; the quick tier of `cargo xtask validate fv-flat-plate-rng`). Other meshes and wall
treatments: the ignored `survey` test, e.g.
`ZOO_MODEL=rng ZOO_WT=low ZOO_YP=1 ZOO_NY=80 cargo test --profile fast -p fluidcraft-fv --test turbulence_zoo survey -- --ignored --nocapture`.

## Sources (clean-room)

* V. Yakhot, S. A. Orszag, S. Thangam, T. B. Gatski & C. G. Speziale (1992), Development of
  turbulence models for shear flows by a double expansion technique, Phys. Fluids A 4(7),
  1510–1520.
* P. A. Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow 17(1), 89–90
  (the bound on ν_t).
* S. V. Patankar (1980), Numerical Heat Transfer and Fluid Flow, Hemisphere (linearising a
  source so that the variable stays positive).
* W. Rodi (1991), AIAA Paper 91-0216; M. Wolfstein (1969), Int. J. Heat Mass Transfer 12,
  301–318; T. Jongen (1998), PhD thesis, EPF Lausanne (the two-layer form).
* ANSYS Fluent Theory Guide: RNG k-ε model, enhanced wall treatment, standard wall functions.
* NASA TMR flat-plate pages and the data files named in fv-flat-plate-rke (numbers typed in, no
  files copied); F. M. White, Viscous Fluid Flow.
