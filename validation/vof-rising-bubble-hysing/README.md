# Rising bubble benchmark of Hysing et al. (2009), test cases 1 and 2 (`vof-rising-bubble-hysing`)

Status: **not validated** — a skeleton. The quick tier runs a coarse smoke test of test case 1
(the bubble rises and keeps its area); the full runs and the transcription of the benchmark's
tables are still to do.

## Purpose
A bubble rising through a heavier liquid under gravity, held together by surface tension, is
the standard quantitative benchmark of two-phase solvers with surface tension: buoyancy, the
viscous drag and the surface tension together set how fast it rises and how it deforms. Test
case 1 (density ratio 10, Eötvös number 10) stays compact and nearly elliptic; test case 2
(density ratio 1000, Eötvös number 125) deforms into a skirted bubble with thin trailing
filaments. The case tests the surface tension of the free-surface solver
(docs/models/surface-tension.md) together with the volume fraction transport, the
balanced-force gravity and pressure, and the density ratio.

## Reference
S. Hysing, S. Turek, D. Kuzmin, N. Parolini, E. Burman, S. Ganesan, L. Tobiska, *Quantitative
benchmark computations of two-dimensional bubble dynamics*, Int. J. Numer. Methods Fluids 60
(2009) 1259–1288, doi:10.1002/fld.1934. Code-to-code: three groups' results (finite elements
with level set and with interface tracking) on refined grids, which agree closely for test case
1 and for test case 2 until the filaments thin out. The benchmark quantities are the bubble's
centre of mass y_c, its rise velocity v_c (the mean vertical velocity over the bubble) and its
circularity (the perimeter of the circle of the bubble's area over the bubble's perimeter),
over 0 ≤ t ≤ 3 s, with their extrema and times in the paper's tables. They are not in
reference.csv yet (it says what to transcribe); no value is entered from memory.

## Set-up
* Domain: a 2D box [0, 1] × [0, 2] m; no-slip floor and roof, free-slip side walls.
* Bubble: a circle of radius 0.25 m centred at (0.5, 0.5), everything at rest at t = 0;
  gravity 0.98 m/s² downwards.
* Fluids (1: the liquid around, 2: the bubble):

| | ρ1 | ρ2 | μ1 | μ2 | σ | Re | Eo |
|---|---|---|---|---|---|---|---|
| TC1 | 1000 | 100 | 10 | 1 | 24.5 | 35 | 10 |
| TC2 | 1000 | 1 | 10 | 0.1 | 1.96 | 35 | 125 |

  in kg/m³, Pa·s and N/m, with Re = ρ1 √(g d) d / μ1 and Eo = ρ1 g d² / σ for the bubble's
  diameter d = 0.5 m.
* Grids: uniform square cells of h = 1/40, 1/80 and 1/160 m (10, 20 and 40 across the
  radius); the time step below the capillary limit √(ρ_avg h³/(2πσ)) and the Courant limit.
* In Studio: two materials with the densities and viscosities above; a free-surface physics
  with the liquid as fluid 1 and the bubble as the gas, gravity −0.98 m/s² along y, surface
  tension on with the coefficient set; the box's floor and roof walls, its sides slip walls.
  The bubble start is a circle of gas in the liquid: the smoke test sets it through the solver,
  as the case contract has no start region for a single bubble yet.
* Measured each step: y_c = ∫ y (1 − α) dV / ∫ (1 − α) dV, v_c likewise with the vertical
  velocity, the circularity from the bubble's area and the length of its α = 0.5 contour.

## Results
Quick tier (coarse TC1, 20 × 40 cells, 0.5 s): the bubble's centre of mass rises at a mean
0.104 m/s and its area is kept to 10⁻³; the benchmark's bubble accelerates to about 0.24 m/s
near t = 0.9 s. The grid study is still to run.

## Tolerances
No checks yet (tolerances.toml gives the targets: on h = 1/80 for TC1 the maximum rise velocity
within 2 %, the minimum circularity within 1 %, y_c at t = 3 s within 1 %). The smoke test
checks only that the bubble rises at a plausible speed and keeps its area.

## Known limitations
The curvature comes from a smoothed volume fraction (continuum surface force), which smears the
thin filaments of TC2; the benchmark's groups track the interface sharply. A single bubble
cannot be set up from a case yet (a circular start region of the gas is a follow-up), so the
runs go through the solver directly.

## How to run
`cargo xtask validate vof-rising-bubble-hysing` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_surface_tension a_bubble_of_hysing_s_first_test_case_rises`
(a few seconds with `--profile fast` or `--release`).

## Sources (clean-room)
* S. Hysing, S. Turek, D. Kuzmin, N. Parolini, E. Burman, S. Ganesan, L. Tobiska, *Quantitative
  benchmark computations of two-dimensional bubble dynamics*, Int. J. Numer. Methods Fluids 60
  (2009) 1259–1288.
* J. U. Brackbill, D. B. Kothe, C. Zemach, *A continuum method for modeling surface tension*,
  J. Comput. Phys. 100 (1992) 335–354.
* M. M. Francois, S. J. Cummins, E. D. Dendy, D. B. Kothe, J. M. Sicilian, M. W. Williams, *A
  balanced-force algorithm for continuous and sharp interfacial surface tension models within a
  volume tracking framework*, J. Comput. Phys. 213 (2006) 141–173.
* R. Clift, J. R. Grace, M. E. Weber, *Bubbles, Drops, and Particles*, Academic Press, 1978
  (the shape regimes of rising bubbles against the Eötvös and Reynolds numbers).
