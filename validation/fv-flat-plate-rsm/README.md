# SSG/LRR-ω Reynolds stress model on the zero-pressure-gradient flat plate (`fv-flat-plate-rsm`)

Status: **not validated.** The model is experimental. A smoke test on TMR's coarse layout with
the sublayer resolved runs in seconds and gives C_f 6.5 % below TMR's SST (SST itself was 7.6 %
below on that mesh until 2026-12-19, before it took the cell mean of its ω sources next to
walls; this model keeps its sources at the cell centre); the comparison with TMR's results of
this model is still to do.

## Purpose

The SSG/LRR-ω Reynolds stress model (`Model::SsgLrrRsm`, `fv/src/turbulence/rsm.rs`; Eisfeld,
Rumsey & Togiti 2016) on the simplest wall-bounded turbulent flow, the case its authors use to
verify it: skin friction of a turbulent boundary layer at zero pressure gradient and the
stresses of its log layer. It checks the six stress equations and ω, the blending of the LRR
and SSG coefficient sets, the wall conditions for a resolved sublayer, realizability, and the
stress in the momentum equation (apparent viscosity k/ω implicit, the rest explicit).

## Reference

* NASA Turbulence Modeling Resource (TMR), "SSG/LRR-RSM-w2012 Expected Results – 2D Zero
  Pressure Gradient Flat Plate": CFL3D and TAU on five grids up to 545 × 385 points, C_f along
  the plate, C_f at x = 0.97 and the drag (files named in `reference.csv`, to be typed in);
  grid-convergence index of C_f at x = 0.97 on the finest grids 0.26 % (CFL3D) and 0.25 % (TAU).
* B. Eisfeld, C. Rumsey & V. Togiti (2016), Verification and validation of a second-moment
  closure model, AIAA J. 54(5), 1524–1541 (the same verification).
* Until those values are in: TMR's SST result, C_f(0.97) = 0.0027174 (FUN3D, 545 × 385,
  code-to-code), the value of fv-flat-plate-rke.

## Set-up

Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible SIMPLEC, the stresses and ω
convected by limitedLinear, TMR's free stream (k = 2.25e-7, ω = 125, the stresses isotropic).
TMR's layout: a symmetry plane for −1/3 < x < 0 ahead of the plate (16 columns), the plate from
0 to 2 (60 columns), 2e-3 at the leading edge, 30 rows with the first cell at y+ 1 (low y+,
`tmr_mesh(16, 60, 30, 1.0)` in `fv/tests/common/mod.rs`).

## Results

Smoke runs (`fv/tests/reynolds_stress.rs` and a survey of the same layout with more rows), C_f
at x = 0.97 against TMR's SST (0.0027174):

| Mesh | y+ | C_f(0.97) | against SST | k-ω SST on the same mesh | C_f(0.05) | Iterations |
|---|---|---|---|---|---|---|
| TMR layout, 30 rows | 1 | 0.002541 | −6.5 % | −7.6 % | 0.00409 | 698 |
| TMR layout, 50 rows | 1 | 0.002608 | −4.0 % | −5.4 % | 0.00417 | |
| TMR layout, 80 rows | 1 | 0.002630 | −3.2 % | −4.3 % | 0.00421 | |

In the log layer (y+ 60–260 at x = 0.97): u'²/k = 0.908, v'²/k = 0.436, w'²/k = 0.656,
−u'v'/k = 0.305, the same at every y+ there.

## Tolerances

None in the harness yet (`tolerances.toml` says what the smoke test asserts: C_f within 10 % of
TMR's SST on the coarse mesh, turbulent at x = 0.05, the order of the normal stresses and
−u'v'/k ≈ 0.3). Planned: C_f within 2 % of TMR's results of the same model on the same grid.

## Known limitations

* The model is experimental (see `docs/models/reynolds-stress-models.md`): simple diffusion of
  the stresses only, no w2019 length-scale correction, no calibrated wall functions.
* No runs on TMR's grid family yet; the coarse 30-row mesh under-predicts C_f as SST does there.

## How to run

`cargo test --profile fast -p fluidcraft-fv --test reynolds_stress rsm_on_the_plate -- --nocapture`
(about 20 s; the quick tier of `cargo xtask validate fv-flat-plate-rsm`).

## Sources (clean-room)

* B. Eisfeld, C. Rumsey & V. Togiti (2016), Verification and validation of a second-moment
  closure model, AIAA J. 54(5), 1524–1541.
* T. Cécora, R. Radespiel, B. Eisfeld & A. Probst (2015), Differential Reynolds-stress modeling
  for aeronautics, AIAA J. 53(3), 739–755.
* NASA Turbulence Modeling Resource: the SSG/LRR-RSM-w2012 model page (equations and
  constants) and its 2D zero-pressure-gradient flat plate results page.
