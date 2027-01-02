# Spalart–Allmaras on the zero-pressure-gradient flat plate (`fv-flat-plate-sa`)

Full write-up: [VALIDATION.md, Spalart–Allmaras flat plate](../../VALIDATION.md#spalartallmaras-zero-pressure-gradient-flat-plate).

## Purpose

Checks the Spalart–Allmaras model of the finite-volume solver (`fv/src/turbulence/sa.rs`) on
the simplest turbulent wall flow, with all three wall treatments: the skin friction of a
turbulent boundary layer, its natural onset behind a free leading edge, and how the result
depends on the height of the first cell, from the viscous sublayer through the buffer layer to
the log layer.

## Reference

NASA Turbulence Modeling Resource (TMR; Rumsey, Smith & Huang, AIAA 2010-4742), 2D
zero-pressure-gradient flat plate, Spalart–Allmaras. Code-to-code.

* **C_f at x = 0.97:** 0.0027291 from FUN3D, incompressible, on the finest grid (545 × 385
  points, 208 896 cells); SC/Tetra gives 0.0027294 on the same grid (0.01 % apart). File
  `FlatPlate/validation/cf_incomp_results_sa.dat`, with FUN3D and SC/Tetra on four coarser grids.
* **C_f along the plate:** CFL3D on the finest grid, compressible at M = 0.2 (TMR's own runs),
  file `FlatPlate/SA/cf_plate.dat`, interpolated linearly to the x of the comparison. At
  x = 0.97 CFL3D is 0.87 % below the incompressible codes (`FlatPlate/SA/cf_convergence.dat`).
* **Velocity profile u+(y+) at x = 0.97:** TMR's SA solution on the finest grid, file
  `FlatPlate/SA/flatplate_u+y+.dat`. It checks the model's own law of the wall, which the wall
  treatments use (unit test `law_of_the_wall` in `sa.rs`).

The values are typed into `reference.csv` with their source; no TMR files are copied.

## Set-up

* Re = 5 million per unit length (U = 1, ν = 2e-7), incompressible.
* Free stream ν̃ = 3ν (TMR's value; ν_t/ν = 0.21), fixed at the inlet and used as the
  starting field.
* Model: SA-noft2 (no trip term f_t2), S̃ kept positive as in Allmaras, Johnson & Spalart
  (2012), r capped at 10. ν̃ convected with limitedLinear (bounded).
* Momentum equation: the eddy viscosity on a face is the harmonic mean of ν + ν_t along the line
  between the two cell centres, with ν̃ varying linearly along it (the exact flux of SA's
  constant-stress inner layer, where ν̃ = κ u_τ y).
* Wall treatments: low y+ (ν̃ = 0 on the wall); all y+ and wall functions (ν̃ = 0 on the wall,
  the wall cell held at ν̃ = κ u_τ d, u_τ from SA's own law of the wall,
  u+ = ∫ dy+/(1 + κ y+ f_v1(κ y+)), which also gives the momentum wall flux).
* Meshes (built by the test, `fv/tests/common/mod.rs`):
  * plate from the inlet: 2 × 1, 60 × 80 cells, graded 10 along and 1e4 across, y+ ≈ 1 at
    x = 1;
  * TMR's layout: a symmetry plane for −1/3 < x < 0 ahead of the plate (16 columns), the plate
    for 0 < x < 2 (60 columns, 0.002 long at the leading edge), the top at y = 1; 80 rows for
    y+ 1 and 0.25 at x = 1, 50 rows for y+ 10, 40 rows for y+ 20, 30 rows for y+ 30 to 100.
* Boundaries: uniform inflow, pressure 0 at the outlet, symmetry on top.
* SIMPLEC, relaxation 0.7 (velocity, ν̃) and 0.3 (pressure), run until the velocity residual is
  below 1e-6 and the pressure residual below 1e-5.

## Results

| Mesh | Cells | y+ of the first cell at x = 1 | Wall treatment | C_f at x = 0.97 | vs TMR |
|---|---|---|---|---|---|
| plate from the inlet, 60 × 80 | 4 800 | 1 | low y+ | 0.002792 | +2.3 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 1 | low y+ | 0.002745 | +0.6 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 0.25 | low y+ | 0.002736 | +0.25 % |
| TMR layout, (16 + 60) × 80 | 6 080 | 1 | all y+ | 0.002745 | +0.6 % |
| TMR layout, (16 + 60) × 50 | 3 800 | 10 | all y+ | 0.002861 | +4.9 % |
| TMR layout, (16 + 60) × 40 | 3 040 | 20 | all y+ | 0.002771 | +1.5 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 40 | all y+ | 0.002749 | +0.7 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 30 | wall functions | 0.002752 | +0.85 % |
| TMR layout, (16 + 60) × 30 | 2 280 | 100 | wall functions | 0.002754 | +0.9 % |

Every run of the table was made again on 2027-01-02, with the solver's new rules for the
pressure's push: 0.002792, 0.002747, 0.002737, 0.002747, 0.002863, 0.002772, 0.002750, 0.002754
and 0.002750, in the table's order. Each is within 0.15 % of the table.

Along the plate (y+ 0.25) C_f is 0.8–1.3 % above CFL3D (most at x = 0.05, where it was 2.1 %
before those rules), which itself is 0.87 % below the incompressible codes at x = 0.97. More results, the C_f distribution and the
discussion: [VALIDATION.md](../../VALIDATION.md#spalartallmaras-zero-pressure-gradient-flat-plate).

## Tolerances

`tolerances.toml` lists them; the tests in `fv/tests/turbulence_sa.rs` assert them. Each sits
about 1 % above the measured error: 1.5 % for TMR's layout at y+ 1 (low y+ and all y+), 1 % at
y+ 0.25, 3.5 % for the plate from the inlet (a different mesh, with the leading edge on the
inlet; it sits about 1.8 % above TMR's layout with SST too), 3 % along the plate against the
compressible CFL3D result, 2 % for the wall laws at y+ 30–100 (all y+ at y+ 40, wall functions
at y+ 30 and 100), and in the buffer layer with all y+ 3 % at y+ 20 and 6 % at y+ 10. The
tests at y+ 10–100 also check that u_τ, y+ and the wall viscosity on every wall face satisfy
SA's law of the wall.

## Known limitations

* **Why the status is partial:** C_f at x = 0.97 is within 0.6 % of TMR with the first cell at
  y+ ≤ 1, within 1 % at y+ 30–100, 1.5 % at y+ 20 and 4.9 % at y+ 10, but 2–8 % high with the
  first cell at y+ 3–8 (next point). "Validated" needs that range within about 3 %.
* **First cell at y+ 3–8:** C_f is 2–8 % high (all y+: +2.1 % at y+ 3, +8.3 % at y+ 5, +7.6 %
  at y+ 7; low y+ at y+ 5: +7.4 %). The velocity gradient of the second cell (least squares, the
  mean of the slopes below and above it) overstates the sharply bending profile there (by 44 %
  for SA's exact profile with the first cell at y+ 5), S̃ multiplies that error by up to 1.65
  (f_v2 < 0 there), and ν̃ in that cell comes out about 20 % high. No documented remedy is known
  to us; keep the first cell at y+ ≤ 2 or y+ ≥ 10 with this model.
* Velocity and eddy-viscosity profiles of the solution are not compared yet (TMR has both at
  x = 0.97); TMR's velocity profile is used only to check the law of the wall.

## How to run

`cargo test --release -p fluidcraft-fv --test turbulence_sa -- --nocapture` prints every result
(the slowest test takes about a minute in release on a 4-core machine).
`cargo xtask validate fv-flat-plate-sa` runs the quick tier (TMR's layout at y+ 1 and the wall
functions), `--tier standard` all six runs.

## Sources (clean-room)

* P. R. Spalart & S. R. Allmaras, "A one-equation turbulence model for aerodynamic flows",
  La Recherche Aérospatiale 1 (1994) 5–21 (AIAA-92-0439).
* S. R. Allmaras, F. T. Johnson & P. R. Spalart, "Modifications and clarifications for the
  implementation of the Spalart–Allmaras turbulence model", ICCFD7-1902 (2012).
* P. R. Spalart & C. L. Rumsey, "Effective inflow conditions for turbulence models in
  aerodynamic calculations", AIAA J. 45 (2007) 2544–2553.
* NASA TMR: "The Spalart-Allmaras Turbulence Model" (turbmodels.larc.nasa.gov/spalart.html),
  the flat-plate verification pages and their data files (numbers typed in).
* Simcenter STAR-CCM+ user guide: "Spalart-Allmaras Turbulence" and "Wall Treatment for RANS
  and DES" (ν̃ = 0 on the wall, an imposed production in the wall cell).
* G. Kalitzin, G. Medic, G. Iaccarino & P. Durbin, "Near-wall behavior of RANS turbulence
  models and implications for wall functions", J. Comput. Phys. 204 (2005) 265–291 (wall
  functions from the model's own inner-layer solution).
* S. V. Patankar, "Numerical Heat Transfer and Fluid Flow", Hemisphere (1980), §4.2-3 (the
  harmonic interface diffusivity).
* D. B. Spalding, "A single formula for the law of the wall", J. Appl. Mech. 28 (1961) 455–458
  (the default wall law of the other models).

No source code of other CFD programs was used.
