# Realizable k-ε (two-layer) on the zero-pressure-gradient flat plate (`fv-flat-plate-rke`)

Full write-up: [VALIDATION.md, realizable k-ε flat plate](../../VALIDATION.md#realizable-k-ε-two-layer-zero-pressure-gradient-flat-plate).

## Purpose

The realizable k-ε model (`Model::RealizableKEpsilon`, `fv/src/turbulence/rke.rs`) on the
simplest wall-bounded turbulent flow: skin friction and the velocity profile of a turbulent
boundary layer at zero pressure gradient. It checks the model's equations and constants, its
two-layer near-wall form (LowYPlus, AllYPlus), the wall-law production of AllYPlus on coarse
meshes, standard wall functions (WallFunctions), the turbulent onset behind a symmetry plane
from a nearly laminar free stream, and the model's behaviour with two free streams.

## Reference

* NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat plate (Rumsey, Smith
  & Huang, AIAA 2010-4742), incompressible codes on the finest grid (545 × 385 points):
  C_f at x = 0.970084 is 0.0027174 with SST (FUN3D; SC/Tetra 0.0027212, GHOST 0.0027109) and
  0.0027291 with SA (FUN3D; SC/Tetra 0.0027294). Typed in from TMR's files
  `FlatPlate/validation/cf_incomp_results_sstv.dat` and `cf_incomp_results_sa.dat`
  (code-to-code). TMR has no realizable k-ε results; two well-converged models that agree
  within 0.4 % are the reference, and the brief for this model was "within about ±5 % of the
  k-ω models".
* White's correlation C_f = 0.455 / ln²(0.06 Re_x) (F. M. White, Viscous Fluid Flow):
  0.0028745 at x = 0.97. It lies 5–6 % above TMR's codes.
* Kármán–Schoenherr in terms of the momentum-thickness Reynolds number, 1/C_f =
  17.08 (log Re_θ)² + 25.11 log Re_θ + 6.012 (Hopkins & Inouye 1971), at the Re_θ of each run
  (0.0027579 at Re_θ = 7813).
* The log law u+ = ln(y+)/0.41 + 5.0 in the profile at x = 0.97, 30 < y+ < 300. TMR's own SST
  profile lies between −0.71 (y+ 30) and +0.30 (y+ 300) from it, its SA profile between +0.08
  and +0.25.

## Set-up

Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible SIMPLEC with k and ε
convected by limitedLinear. Two free streams at the inlet:

| Free stream | k | ε | ν_t/ν | k²/(νε) |
|---|---|---|---|---|
| TMR's (k = 9e-9 a², ω = 1e-6 a²/ν, a = U/0.2; ε = β* k ω) | 2.25e-7 | 2.53e-6 | 0.009 | 0.1 |
| 1 % intensity, ν_t/ν = 10 | 1.5e-4 | 1.01e-3 | 10 | 111 |

Meshes (the helpers in `fv/tests/common/mod.rs`, and `inlet_plate` in the test file):

* the plate from the inlet, 2 × 1, 60 × 80 cells, x-grading 10, first cell at y+ 1
  (`block_plate`, as the SST test) or 0.25;
* TMR's layout: a symmetry plane for −1/3 < x < 0 ahead of the plate (16 columns) and the
  plate from 0 to 2 (60 columns), 2e-3 at the leading edge, 80 rows with the first cell at
  y+ 1, or 30 rows with the first cell at y+ 30–100 for the wall laws.

## Results

C_f at x = 0.97; differences against TMR's SST (0.0027174), TMR's SA (0.0027291), White
(0.0028745) and Kármán–Schoenherr at the computed Re_θ; |Δu+| the largest deviation from the
log law for 30 < y+ < 300. Rows marked † are the five tests; the others come from the ignored
`survey` test (see How to run).

| Mesh | y+ | Wall treatment | Free stream | C_f | SST | SA | White | K-S | max \|Δu+\| | Converged |
|---|---|---|---|---|---|---|---|---|---|---|
| plate from the inlet † | 1 | LowYPlus | TMR | 0.002681 | −1.3 % | −1.8 % | −6.7 % | −3.8 % | 0.81 | 1140 it. |
| plate from the inlet † | 0.25 | LowYPlus | TMR | 0.002665 | −1.9 % | −2.4 % | −7.3 % | −4.5 % | 0.94 | 1324 it. |
| TMR layout † | 1 | LowYPlus | TMR | 0.002635 | −3.0 % | −3.4 % | −8.3 % | −4.4 % | 0.78 | yes (p 1.7e-6) |
| TMR layout † | 1 | LowYPlus | 1 % | 0.002637 | −3.0 % | −3.4 % | −8.3 % | −4.4 % | 0.78 | yes (p 3.1e-6) |
| TMR layout | 0.25 | LowYPlus | TMR | 0.002622 | −3.5 % | −3.9 % | −8.8 % | −5.1 % | 0.84 | **no** (p 6e-5) |
| TMR layout † | 1 | AllYPlus | TMR | 0.002635 | −3.0 % | −3.4 % | −8.3 % | −4.4 % | 0.78 | yes (p 1.5e-6) |
| TMR layout, 60 rows | 5 | AllYPlus | 1 % | 0.002819 | +3.7 % | +3.3 % | −1.9 % | +3.6 % | 1.02 | 527 it. |
| TMR layout, 70 rows | 3 | AllYPlus | TMR | 0.002735 | +0.7 % | +0.2 % | −4.9 % | +0.0 % | 0.46 | **no** (p 2.2e-4) |
| TMR layout, 60 rows | 5 | AllYPlus | TMR | 0.002818 | +3.7 % | +3.3 % | −2.0 % | +3.6 % | 1.02 | **no** (p 1.4e-4) |
| TMR layout, 50 rows | 10 | AllYPlus | TMR | 0.002860 | +5.2 % | +4.8 % | −0.5 % | +5.0 % | 1.71 | yes (p 1.4e-6) |
| TMR layout, 30 rows | 30 | AllYPlus | TMR | 0.002648 | −2.5 % | −3.0 % | −7.9 % | −3.8 % | 0.31 | 327 it. |
| TMR layout, 30 rows † | 40 | AllYPlus | TMR | 0.002664 | −2.0 % | −2.4 % | −7.3 % | −3.2 % | 0.35 | 331 it. |
| TMR layout, 30 rows | 50 | AllYPlus | TMR | 0.002671 | −1.7 % | −2.1 % | −7.1 % | −3.0 % | 0.23 | 333 it. |
| TMR layout, 30 rows | 100 | AllYPlus | TMR | 0.002701 | −0.6 % | −1.0 % | −6.0 % | −2.1 % | 0.01 | 334 it. |
| TMR layout, 30 rows | 30 | WallFunctions | TMR | 0.002718 | +0.0 % | −0.4 % | −5.5 % | −0.9 % | 0.43 | 704 it. |
| TMR layout, 30 rows † | 50 | WallFunctions | TMR | 0.002706 | −0.4 % | −0.9 % | −5.9 % | −1.6 % | 0.23 | 564 it. |
| TMR layout, 30 rows † | 100 | WallFunctions | TMR | 0.002717 | −0.0 % | −0.5 % | −5.5 % | −1.5 % | 0.01 | 349 it. |

y+ is that of the first cell centre near x = 1. "n it." means all residuals fell below 1e-7 in
n iterations; "yes" that the run ended (1500–2500 iterations) with velocity residuals below
1e-6 and pressure below 1e-5, the criterion of `solve_plate`.

The five tests (†) were run again on 2027-01-02, with the solver's new rules for the pressure's
push: 0.002682 and 0.002665 for the plate from the inlet, 0.002636 on TMR's layout at y+ 1 (with
all y+ too, and 0.002637 with the 1 % free stream), 0.002665 at y+ 40 with all y+, and 0.002706
and 0.002722 at y+ 50 and 100 with wall functions. Each is within 0.2 % of the table.

**Turbulent onset.** On TMR's layout the boundary layer is turbulent from the leading edge
with either free stream: C_f(0.05) = 0.00429, 3.2 times the laminar 0.664/√Re_x (White's
turbulent value is 3.7 times), and C_f(0.01) = 0.0068 against White's 0.0071.

**Against SST and SA.** With the sublayer resolved C_f is 1.3–3.5 % below TMR's SST, and
FluidCraft's own SST was 1.3 % lower still on the same meshes until 2026-12-19 (−2.7 % from
the inlet, −4.3 % on TMR's layout at y+ 1; it is now +1.4 % and −0.4 %, VALIDATION.md). The profile shows why: u+ lies above the log law by 0.25 at
y+ 30, 0.40 at y+ 100 and 0.78 at y+ 300, against +0.08 to +0.25 for TMR's SA. The ε sink
C2 ε²/(k + √(νε)) is the cause: √(νε)/k = √C_μ/√(κ y+) is 5 % at y+ 100 and lowers the log
layer's κ from 0.41 to about 0.37 there; 0.3–0.5 more in u+ at the edge of the layer is the
3 % in C_f. Kármán–Schoenherr at the computed Re_θ is 3.8–4.5 % above the resolved runs.

**Wall treatments.** AllYPlus at y+ 1 equals LowYPlus (to 4 digits). With the first cell in
the log layer (y+ 30–100) AllYPlus is 0.6–2.5 % below SST and 0.5–2.5 % above the resolved
result, and the standard wall functions are within 0.5 % of SST (3 % above the resolved
result, inside the expected 5–10 %). With the first cell in the buffer layer (y+ 5–10)
AllYPlus gives C_f 4–5 % high: Spalding's law, which carries the wall shear there, is not the
model's own profile, the known weak spot of all-y+ treatments.

**Free streams.** With TMR's free stream k²/(νε) = 0.1: √(νε) dominates the sink of ε, ε
hardly decays and k, decaying at the rate ε, reaches zero about 0.1 behind the inlet
(x ≈ −0.23). The two-layer blend then holds k where Re_y ≈ 20–60 (k ≈ 1e-10), because ε of
the near-wall layer is negligible for so small a k, and the near-wall layer's
ν_t = C_μ √k l_μ, whose length grows with the wall distance, gives ν_t/ν ≈ 1–5 in the free
stream (4.5 at x = 1, y = 1) instead of 0.009. With wall functions, which have no two-layer
blend, k falls to its floor and ν_t to zero. The boundary layer does not notice: C_f is the
same as with the 1 % free stream (ν_t/ν = 11 at x = 1, y = 1) to 0.1 %.

## Tolerances

* C_f within 5 % of TMR's SST and SA: the brief's "within about ±5 % of the k-ω models"; the
  resolved runs measure −1.3 to −3.4 %, the wall laws −0.0 to −2.4 %.
* Within 10 % of White and 7 % of Kármán–Schoenherr: the correlations are themselves 5–6 %
  (White) and 1.5 % (K-S) above TMR's codes; measured −5.5 to −8.3 % and −1.5 to −4.5 %.
* Log law within 1.0 in u+ for 30 < y+ < 300: measured up to 0.94 (resolved) and 0.35 (wall
  laws); TMR's SST profile itself is up to 0.71 off.
* Turbulent at x = 0.05: C_f above 2.5 times laminar (measured 3.1–3.3).
* AllYPlus at y+ 40 within 3 % of y+ 1 (measured +1.1 %); the plate from the inlet at y+ 0.25
  within 1.5 % of y+ 1 (measured −0.6 %).

## Known limitations

* **TMR's layout at y+ 0.25 does not converge** (velocity and pressure residuals stall at
  6e-5; C_f −3.5 %). The cell velocities in the flat cells of the
  symmetry plane just ahead of the leading edge (aspect ratio about 700) oscillate from column
  to column (v up to ±0.04 where it should vanish), an odd-even mode of the flow solver's
  pressure–velocity coupling. It appears wherever ν_t there is a few times ν: FluidCraft's SST
  shows it too on the same mesh with the 1 % free stream (residuals stall at 3e-5), but not
  with TMR's free stream, where its ν_t/ν is 0.009; this model has ν_t/ν = 0.3–6 there with
  TMR's free stream (the free-stream behaviour above). The y+ 0.25 check therefore runs on the
  plate from the inlet, which has no symmetry plane ahead of the wall.
* **AllYPlus at y+ 3–5 on TMR's layout with TMR's free stream does not converge** (pressure
  residual about 2e-4): ν_t and λ swing in the cells where the free-stream k collapses
  (x ≈ −0.23) and just ahead of the leading edge. With the 1 % free stream the y+ 5 mesh
  converges in 527 iterations to the same C_f.
* **The free stream of the two-layer form** when k²/(νε) < 1 at the inlet (above). From an
  inflow given as k and ν_t, k²/(νε) = (ν_t/ν)/0.09: TMR's ν_t/ν = 0.009 gives 0.1. With this
  model an inflow ν_t/ν of 1 or more (k²/(νε) ≳ 10) gives the usual decay of free-stream
  turbulence (with 1 % and ν_t/ν = 10, k falls to 8.5e-6 at x = 1 and ν_t/ν stays near 11).
* **C_f 3 % below SST** with the sublayer resolved, a property of the model at this Reynolds
  number (√(νε) in the ε sink, above), not of the mesh.
* **Buffer-layer first cells (y+ 5–10) give C_f 4–5 % high** with AllYPlus.

## How to run

`cargo test --release -p fluidcraft-fv --test turbulence_rke -- --nocapture --test-threads=1`
runs the five tests (about 4 minutes one after another; each under 90 s) and prints every
row marked †. `cargo xtask validate fv-flat-plate-rke` runs the quick test (wall functions);
`--tier standard` all five. The other rows: the ignored `survey` test with environment
variables, e.g.
`RKE_MESH=tmr RKE_YP=5 RKE_NY=60 RKE_WT=all RKE_FS=1pct cargo test --release -p fluidcraft-fv --test turbulence_rke survey -- --ignored --nocapture`
(`RKE_MESH` = tmr | inlet, `RKE_YP` first-cell y+, `RKE_NY` rows, `RKE_NX` columns on the
plate, `RKE_WT` = low | all | wf, `RKE_FS` = tmr | 1pct, `RKE_IT` iterations); it also prints
C_f along the plate and the profile (u+, k+, ε+, ν_t/ν, λ, C_μ) at x = 0.97.

## Sources (clean-room)

* T.-H. Shih, W. W. Liou, A. Shabbir, Z. Yang & J. Zhu (1995), A new k-ε eddy viscosity model
  for high Reynolds number turbulent flows, Computers & Fluids 24(3), 227–238.
* W. Rodi (1991), Experience with two-layer models combining the k-ε model with a one-equation
  model near the wall, AIAA Paper 91-0216; M. Wolfstein (1969), Int. J. Heat Mass Transfer 12,
  301–318; T. Jongen (1998), PhD thesis, EPF Lausanne (the blending function).
* Simcenter STAR-CCM+ User Guide, theory: K-Epsilon models, Realizable K-Epsilon Two-Layer,
  two-layer formulation (Re_y* = 60, ΔRe_y = 10); wall treatment overview.
* ANSYS Fluent Theory Guide: realizable k-ε model; enhanced wall treatment (two-layer model,
  ∂k/∂n = 0, production from the wall law's velocity gradient); standard wall functions.
* B. E. Launder & D. B. Spalding (1974), Comput. Methods Appl. Mech. Eng. 3, 269–289;
  D. B. Spalding (1961), J. Appl. Mech. 28, 455–458.
* NASA TMR flat-plate pages and the data files named above (numbers typed in, no files
  copied); F. M. White, Viscous Fluid Flow; E. J. Hopkins & M. Inouye (1971), AIAA J. 9(6),
  993–1003.
