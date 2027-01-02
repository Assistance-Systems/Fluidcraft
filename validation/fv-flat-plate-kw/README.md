# Wilcox 2006 k-ω on the zero-pressure-gradient flat plate (`fv-flat-plate-kw`)

Full write-up: [VALIDATION.md, Wilcox 2006 k-ω flat plate](../../VALIDATION.md#wilcox-2006-k-ω-zero-pressure-gradient-flat-plate).

## Purpose

Checks Wilcox's 2006 k-ω model in the finite-volume solver (`fv/src/turbulence/kw.rs`) in a
turbulent boundary layer, with each of the three wall treatments:

* **low y+**: the mesh resolves the viscous sublayer, the model's own near-wall solution;
* **all y+**: any first-cell height, blending the sublayer and the wall law;
* **wall functions**: the first cell centre in the log layer.

It also checks that the boundary layer turns turbulent by itself behind a free leading edge, and
that the result hardly depends on the free-stream ω, the weakness of Wilcox's 1988 model that
the 2006 version set out to remove.

## Reference

NASA Turbulence Modeling Resource (TMR), 2D zero-pressure-gradient flat plate, Wilcox2006
model: skin friction at x = 0.970084 on the finest grid (545 × 385 points, 208 896 cells),
CFL3D 0.00271510, FUN3D 0.00271770. Code-to-code, typed in from TMR's file
`FlatPlate/W06/cf_convergence_w06.dat` (see [references.md](../references.md)); no TMR file is
copied. TMR's own estimate of the remaining discretisation error on that grid (ASME GCI) is
0.3 % (CFL3D 0.31 %, FUN3D 0.23 %).

Two things to know about this reference:

* **It is compressible.** TMR runs the plate at M = 0.2 and has no incompressible Wilcox2006
  set. For SST and Spalart–Allmaras, where it has both, the incompressible codes come out about
  1 % higher (SST: FUN3D incompressible 0.0027174 against CFL3D 0.0026909, +1.0 %; SA:
  0.0027291 against 0.0027056, +0.9 %). The like-for-like incompressible value is therefore
  probably near 0.00274, and every result below is about 1 % lower against it than against
  CFL3D.
* **TMR ran "Wilcox2006-klim-m"**: the k production limited to 20 β* k ω, which the published
  model does not have. TMR finds it makes very little difference; here it makes none:
  switching it on (`KOmega2006::production_limit = true`) changes C_f by 8e-7 (relative) on
  TMR's layout at y+ 1, and ν_t nowhere by more than 2e-5 of its largest value.

## Set-up

* Re = 5 million per unit length: U = 1 m/s, ν = 2e-7 m²/s, plate from x = 0 to 2, top at
  y = 1 (symmetry), pressure outlet.
* TMR's free stream: k = 9e-9 a², ω = 1e-6 a²/ν with a = U/0.2, so k = 2.25e-7 m²/s²,
  ω = 125 1/s and ν_t/ν = 0.009. The free-stream checks use 10 × ω (ν_t/ν = 0.0009) and ω/100
  (ν_t/ν = 0.9).
* Two layouts. The plate from the inlet: a 60 × 80 block on 2 × 1, graded 10 along x and 1e4
  in y (first cell y+ ≈ 1 at x = 1). TMR's layout: a symmetry plane for −1/3 < x < 0 ahead of
  the plate (16 columns), 60 columns on the plate, both refined to 0.002 at the leading edge,
  and ny rows graded geometrically from a first cell sized for the target y+ at x = 1.
* The model as published (stress limiter, cross diffusion, no production limiter). k and ω are
  convected with limitedLinear (TVD); SIMPLEC with α_u = 0.7, α_p = 0.3; every run converged to
  residuals below 1e-6 (velocity) and 1e-5 (pressure), all but the y+ 0.25 run (2000
  iterations, residuals below 8e-7) to 1e-7, and so did the runs with the 1988 constants and
  the two variants below.

## Results

C_f at x = 0.97 against CFL3D (finest grid):

| Mesh | Cells | y+ at x = 1 | Wall treatment | C_f | vs CFL3D |
|---|---|---|---|---|---|
| plate from the inlet, 60 × 80 | 4 800 | 1 | low y+ | 0.002663 | −1.90 % |
| TMR layout, 76 × 80 | 6 080 | 1 | low y+ | 0.002640 | −2.76 % |
| same, 10 × TMR's free-stream ω | 6 080 | 1 | low y+ | 0.002633 | −3.02 % |
| same, TMR's free-stream ω / 100 | 6 080 | 1 | low y+ | 0.002676 | −1.43 % |
| TMR layout, 76 × 80 | 6 080 | 0.25 | low y+ | 0.002698 | −0.63 % |
| TMR layout, 76 × 80 | 6 080 | 1 | all y+ | 0.002640 | −2.76 % |
| TMR layout, 76 × 70 | 5 320 | 2 | all y+ | 0.002608 | −3.95 % |
| TMR layout, 76 × 60 | 4 560 | 5 | all y+ | 0.002691 | −0.90 % |
| TMR layout, 76 × 50 | 3 800 | 10 | all y+ | 0.002642 | −2.70 % |
| TMR layout, 76 × 40 | 3 040 | 20 | all y+ | 0.002700 | −0.54 % |
| TMR layout, 76 × 30 | 2 280 | 40 | all y+ | 0.002732 | +0.62 % |
| TMR layout, 76 × 25 | 1 900 | 100 | all y+ | 0.002789 | +2.73 % |
| TMR layout, 76 × 80 | 6 080 | 1 | wall functions | 0.002640 | −2.76 % |
| TMR layout, 76 × 70 | 5 320 | 2 | wall functions | 0.002609 | −3.90 % |
| TMR layout, 76 × 60 | 4 560 | 5 | wall functions | 0.002866 | +5.55 % |
| TMR layout, 76 × 50 | 3 800 | 10 | wall functions | 0.002714 | −0.03 % |
| TMR layout, 76 × 40 | 3 040 | 20 | wall functions | 0.002713 | −0.09 % |
| TMR layout, 76 × 30 | 2 280 | 40 | wall functions | 0.002741 | +0.94 % |
| TMR layout, 76 × 25 | 1 900 | 100 | wall functions | 0.002791 | +2.79 % |
| CFL3D on TMR's 69 × 49 grid | 3 264 | | | 0.002651 | −2.35 % |
| CFL3D on TMR's 137 × 97 grid | 13 056 | | | 0.002691 | −0.87 % |

The runs of 76 × 80 cells that the suite repeats were taken again on 2027-01-01, with the solver's
new rules for the pressure's push: 0.002642 at y+ 1 with low y+ and with all y+, 0.002699 at
y+ 0.25, 0.002635 and 0.002678 with ten times and a hundredth of TMR's free-stream ω. Each is 0.04
to 0.08 % more than in the table.

Along the plate the offset is uniform (TMR layout, y+ 1: −2.84 %, −2.84 %, −2.76 %, −2.70 % at
x = 0.25, 0.5, 1, 1.5; at y+ 0.25: −0.44 %, −0.58 %, −0.65 %, −0.65 %), so the boundary layer
turns turbulent at the leading edge as CFL3D's does, and the difference is the near-wall
resolution.

**Profiles at x = 0.97** (TMR layout, low y+) against CFL3D's, each in its own wall units
(u_τ from its own C_f at x = 0.97), interpolated in log y+:

| y+ | k+ (y+ 0.25) | k+ (y+ 1) | k+ CFL3D | ω+ (y+ 0.25) | ω+ (y+ 1) | ω+ CFL3D | ν_t/ν (y+ 0.25) | ν_t/ν (y+ 1) | ν_t/ν CFL3D |
|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.361 | 0.301 | 0.406 | 4.47 | 5.40 | 4.17 | 0.084 | 0.069 | 0.097 |
| 10 | 1.61 | 1.52 | 1.64 | 1.63 | 1.77 | 1.56 | 1.02 | 0.93 | 1.05 |
| 30 | 2.91 | 2.91 | 2.90 | 0.380 | 0.392 | 0.374 | 7.72 | 7.52 | 7.72 |
| 100 | 3.20 | 3.20 | 3.20 | 0.0951 | 0.0959 | 0.0943 | 33.9 | 33.6 | 33.8 |

With the first cell at y+ 0.25 the profiles agree with CFL3D's to 2 % from y+ 30 outwards and
to 2–4 % at y+ 10; at y+ 5, where ν_t/ν is below 0.1, ν_t is 13 % low. At y+ 1 only four cells
lie below y+ 10 (12 % growth), ω comes out 13–30 % high and ν_t 11–29 % low at y+ 5–10, and
C_f 2.1 % lower than at y+ 0.25, the same pattern as SST had on this mesh until 2026-12-19
(SST's ω sources now take the cell mean next to walls, which removed it there; this model keeps
them at the cell centre, a follow-up).

**Free stream.** The cross diffusion of the 2006 model is there to remove the 1988 model's
dependence on the free-stream ω. The same code with the 1988 constants (γ = 5/9, β₀ = 0.075,
σ = σ* = 1/2, no cross diffusion, no stress limiter; a temporary change, not kept) shows the
difference, on TMR's layout at y+ 1 with low y+:

| Free-stream ω | ν_t/ν at the inlet | C_f, Wilcox 2006 | change | C_f, 1988 constants | change |
|---|---|---|---|---|---|
| 10 × TMR | 0.0009 | 0.002633 | −0.27 % | 0.002725 | −0.46 % |
| TMR | 0.009 | 0.002640 | | 0.002738 | |
| TMR / 10 | 0.09 | 0.002661 | +0.80 % | 0.002779 | +1.52 % |
| TMR / 100 | 0.9 | 0.002676 | +1.36 % | 0.002930 | +7.01 % |

(Changes from TMR's free stream, from the unrounded C_f.) Lowering the free-stream ω a
hundredfold raises C_f by 7.0 % with the 1988 constants, five times as much as with the 2006
model, and leaves it 7.9 % above CFL3D: outside the 4 % of `low_free_stream_omega`, which the
2006 model passes at −1.4 %. That 1988 run converges slowly (9 600 iterations to residuals of
1e-7; after 3 000 its C_f is still 0.2 % short). Raising the free-stream ω tenfold changes
either by less than 0.5 %. At TMR's free stream the 1988 constants give 3.7 % more than the
2006 model on the same mesh; that is the difference between the two models (other constants,
no stress limiter), not checked against a 1988 reference here.

**Wall functions and all y+.** In the wall cell the model is put in local equilibrium with
Spalding's law, the law that already gives the wall shear: ω = (1/√β*) dU/dy, the production
τ_t dU/dy with τ_t = u_τ² − ν dU/dy, both with dU/dy from Spalding's law, and no k flux into
the wall. In the log layer this is the classic ω = u_τ/(√β* κ y) and production u_τ³/(κ y);
nearer the wall it follows the model better, because TMR's resolved Wilcox2006 velocity profile
(CFL3D's) keeps within 1 % of Spalding's law up to y+ ≈ 60, and its slope within 3 % at
y+ 10–20 and 5–6 % at y+ 30–50, while the slope of the log law is 16–25 % lower than
Spalding's at y+ 30–50 and half of it at y+ 10. Wall functions take
ω = max(ω_vis, ω_log) and the wall-law form of the k equation at every y+, so on a fine mesh
they return to the sublayer value of ω and give the low-y+ result (0.002640 at y+ 1). All y+
takes ω = √(ω_vis² + ω_log²) and moves the k equation from the sublayer form to the wall-law
form with the weight 1/(1 + (11.06/y+)⁴); at y+ 1 it gives low y+'s result to four digits.

Wall functions miss at one height: with the first cell at y+ 5 they give C_f 5.5 % high, where
all y+ gives −0.9 %. That is where ω_vis and ω_log cross (y+ ≈ 5.4), so that
max(ω_vis, ω_log) is there 25 % below √(ω_vis² + ω_log²) and 19 % below CFL3D's ω at that
height, while the k equation has the wall-law form. At y+ 2 they match all y+ (−3.9 %), at
y+ 10 and 20 they come within 0.1 % of CFL3D (all y+: −2.7 % and −0.5 %), and at y+ 40 and 100
they are 0.1–0.3 points above all y+.

The wall cell at x = 0.97 on the y+ 40 and y+ 100 meshes, with the two variants that show why
it is set up this way (temporary changes, not kept): the classic log-law form, dU/dy = u_τ/(κ y)
and τ_t = u_τ² in place of Spalding's law, and the stress limiter on the cell's own strain in
place of the wall law's:

| Wall cell | y+ | ω+ | k+ | ν_t/ν | C_f vs CFL3D |
|---|---|---|---|---|---|
| wall functions | 40.1 | 0.251 | 3.14 | 12.5 | +0.94 % |
| all y+ | 40.1 | 0.257 | 3.16 | 12.3 | +0.62 % |
| wall functions, log law | 40.9 | 0.199 | 3.37 | 17.0 | +4.87 % |
| all y+, log law | 40.8 | 0.206 | 3.41 | 16.6 | +4.38 % |
| wall functions, limiter on the cell's strain | 39.7 | 0.255 | 3.18 | 5.67 | −1.23 % |
| all y+, limiter on the cell's strain | 39.6 | 0.261 | 3.14 | 5.60 | −1.56 % |
| CFL3D, resolved | 40.1 | 0.264 | 3.03 | 11.4 | |
| wall functions | 101.2 | 0.0872 | 3.30 | 37.8 | +2.79 % |
| all y+ | 101.2 | 0.0876 | 3.29 | 37.5 | +2.73 % |
| wall functions, log law | 101.9 | 0.0798 | 3.37 | 42.3 | +4.15 % |
| all y+, log law | 101.9 | 0.0802 | 3.36 | 41.9 | +4.07 % |
| wall functions, limiter on the cell's strain | 100.1 | 0.0882 | 3.36 | 12.9 | +0.54 % |
| all y+, limiter on the cell's strain | 100.1 | 0.0887 | 3.35 | 12.9 | +0.49 % |
| CFL3D, resolved | 101.2 | 0.0931 | 3.20 | 34.2 | |

(Each in its own wall units, so the wall cell's y+ moves a little with C_f.)

* **Log law.** At y+ 40 the wall cell gets a fifth less ω and a third more ν_t than with
  Spalding's law (at y+ 100, 8 % and 12 %), and C_f comes out 4–5 % high at both heights. With
  the first cell at y+ 10 (all y+) it is 16 % high: the wall cell's k+ is 8.3 instead of 1.3.
* **Limiter on the cell's strain.** The least-squares velocity gradient of a wall cell takes in
  the wall value u = 0 half a cell below and comes out 2.5 times the wall law's dU/dy at y+ 40
  and 3.4 times at y+ 100, so the stress limiter cuts the wall cell's ν_t to half the resolved
  model's at y+ 40 and 38 % of it at y+ 100. C_f moves to −1.2 to −1.6 % at y+ 40 and +0.5 % at
  y+ 100: closer at y+ 100, but only because the low ν_t offsets the wall law's u+ gap described
  next. At y+ 10 it changes nothing (−2.70 % either way).

From y+ 5 to 100 all y+ stays within 3 % of CFL3D; its weakest point is y+ 1–2 (−2.8 % and
−4.0 %), the low-Re resolution above, not the blend. At y+ 40 and 100, C_f is high by about
twice the gap between Spalding's u+ and the resolved model's at the wall cell's height: CFL3D's
u+ is 0.5 % above Spalding's at y+ 40 and 1.4 % above at y+ 100, and C_f comes out +0.6 to
+0.9 % and +2.7 to +2.8 %. The wall cell's ν_t, 8–11 % above the resolved model's at the same
height, has the same cause: in equilibrium ν_t = τ_t/(dU/dy), and the resolved profile is 6–7 %
steeper than Spalding's law there.

## Tolerances

From `tolerances.toml`, against CFL3D, with today's measurement:

| Run | Tolerance | Measured |
|---|---|---|
| plate from the inlet, y+ 1, low y+ | 3 % | −1.90 % |
| TMR layout, y+ 1, low y+ | 4 % | −2.76 % |
| same, change from 10 × the free-stream ω | 1 % | −0.27 % |
| TMR layout, y+ 1, low y+, free-stream ω / 100 | 4 % | −1.43 % |
| TMR layout, y+ 0.25, low y+ | 2 % | −0.63 % |
| TMR layout, y+ 1, all y+ | 4 % | −2.76 % |
| TMR layout, y+ 10, all y+ | 4 % | −2.70 % |
| TMR layout, y+ 40, all y+ | 3 % | +0.62 % |
| TMR layout, y+ 40, wall functions | 3 % | +0.94 % |
| TMR layout, y+ 100, wall functions | 5 % | +2.79 % |

The tolerances leave 0.7–2.6 points of room over today's error. Wall functions get more at
y+ 100, where Spalding's u+ is 1.4 % below the resolved model's (2.8 % in C_f).

## Known limitations

* **y+ 1–2 with the low-Re treatment.** C_f is 2.8–4.0 % below CFL3D (about 4–5 % below the
  likely incompressible value) on TMR's layout (at y+ 2 all y+ is still almost the low-Re
  form). The cause is the resolution of the buffer layer (see the profiles), not the model: put
  the first cell at y+ 0.25 or below, or use all y+ with the first cell at y+ 5–100. This is why
  the status is partial; the target for "validated" is within 3 % of a like-for-like reference
  at y+ 1, as for SST.
* **Wall functions at y+ ≈ 5.** Where ω_vis and ω_log cross, wall functions give C_f 5.5 %
  high (all y+: −0.9 %). Use all y+ unless the first cell is at y+ 10 or more.
* **Low y+ needs a resolved sublayer.** On TMR's layout with the first cell at y+ 40 it gives
  C_f 40 % low (0.001637); all y+, the default, gives +0.62 % on the same mesh.
* **No incompressible reference.** The ~1 % compressibility offset is inferred from SST and SA.
* **Pope's correction** (χ_ω, round jets) is zero in 2D. It is unit-tested
  (`pope_correction_vanishes_in_2d`) but not validated on a 3D flow.
* **The wall law at very high y+.** `friction_velocity` (Spalding's law, `wall.rs`) stops after
  50 Newton steps from the laminar estimate and does not reach the root when u d/ν is above
  about 2e4 (y+ above about 900): u_τ comes out 10 % low at u d/ν = 2e4 and 58 % low at 3e4.
  Wall functions beyond that get a wrong u_τ. Not reached on this plate (y+ ≤ 155).

## How to run

```sh
cargo test --release -p fluidcraft-fv --test turbulence_kw -- --nocapture
cargo xtask validate fv-flat-plate-kw                    # quick tier: block plate, coarse meshes
cargo xtask validate fv-flat-plate-kw --tier standard    # all runs
```

Run time on a 4-core machine shared with other jobs: 7–10 s for each coarse-mesh test (two runs
each), 35–70 s for each fine-mesh run
(`free_leading_edge_turns_turbulent_whatever_the_free_stream_omega` runs two, about 95 s).

## Sources (clean-room)

No CFD code was read. The equations, constants and wall values come from TMR's pages and the
Fluent theory guide (the first and last items); the papers and the book are cited as the primary
references of the model and of the wall treatments.

* NASA TMR: "The Wilcox k-omega Turbulence Model" (turbmodels.larc.nasa.gov/wilcox.html,
  equations, constants and wall conditions of Wilcox2006 and Wilcox2006-klim), "Wilcox2006-klim-m
  Expected Results – 2DZP Flat Plate" (flatplate_w06.html: free stream, codes, data files),
  "Menter Shear Stress Transport Model" (sst.html: Menter's ω wall value). Read from TMR's
  mirror on GitHub (tmbwg/turbmodels), the NASA site being out of reach here.
* Wilcox, D. C., *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
* Wilcox, D. C., "Formulation of the k-ω Turbulence Model Revisited", AIAA J. 46(11), 2008,
  2823–2838.
* Wilcox, D. C., "Reassessment of the Scale-Determining Equation for Advanced Turbulence
  Models", AIAA J. 26(11), 1988, 1299–1310 (the 1988 constants of the free-stream comparison,
  as TMR lists them).
* Menter, F. R., "Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications",
  AIAA J. 32(8), 1994, 1598–1605 (ω wall value).
* Menter, F. R., Esch, T., "Elements of Industrial Heat Transfer Prediction", 16th Brazilian
  Congress of Mechanical Engineering (COBEM), 2001 (√(ω_vis² + ω_log²) blending).
* Launder, B. E., Spalding, D. B., "The Numerical Computation of Turbulent Flows", Comput.
  Methods Appl. Mech. Eng. 3, 1974, 269–289 (wall functions: zero k flux, log-law production).
* Spalding, D. B., "A Single Formula for the Law of the Wall", J. Appl. Mech. 28, 1961, 455–458.
* ANSYS Fluent 6.3 Theory Guide, §4.5.3, k-ω wall boundary conditions (ω+ = (1/√β*) du+/dy+ in
  the log layer, ω+ = 6/(β y+²) in the sublayer, blended between).
