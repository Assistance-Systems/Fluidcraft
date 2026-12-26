# Batch settling of a suspension (Kynch 1952; Richardson & Zaki 1954) (`fv-mixture-batch-settling`)

## Purpose
Verification of the mixture (drift-flux) model with settling particles: sand in a closed column
of water settles; clear water appears at the top, a bed builds up at the floor. Kynch's theory
gives the exact position of the top of the suspension for the hindered settling law the model
uses, so the case checks the drift flux (slip, hindrance, the Godunov flux of the fraction),
conservation of the solids and the packing limit, without any turbulence or empirical tuning.
Settling tanks, thickeners, sediment and slurry runs rest on these parts.

## Reference
Exact solution of the model's own equations (verification, no measurement):
* Kynch, G. J. (1952), A theory of sedimentation, *Trans. Faraday Soc.* 48, 166–176: in batch
  settling the fraction obeys a 1D conservation law with the batch flux f(α) = α u(α); the top
  of a uniform suspension of fraction α₀ is a shock between clear liquid and α₀ that falls at
  f(α₀)/α₀ = u(α₀) until it meets the waves rising from the sediment.
* Richardson, J. F. & Zaki, W. N. (1954), Sedimentation and fluidisation: Part I, *Trans. Instn
  Chem. Engrs* 32, 35–53: the hindered settling velocity u(α) = u_t (1 − α)^n with n = 4.65
  for terminal Reynolds numbers below 0.2 (wide vessel), down to 2.39 above Re_t = 500.

From the floor the bed rises to meet that top. Each fraction between the suspension's and the bed's
travels up at −F'(α) of the lower convex envelope of the settling flux F(α) = u_t α (1 − α) H(α) between
the two, H the slip's hindrance with its ramp to nothing at the packing limit: a jump where the envelope
is a chord, a fan where it follows F (the entropy solution of a scalar conservation law; LeVeque 2002,
ch. 16). For a suspension of 10 % the envelope is one chord: a jump from 0.1 to 0.62 that rises at
0.2562 mm/s and meets the falling top after 63.0 s. For one of 30 % it is a jump from 0.3 to 0.383 at
0.4342 mm/s with a fan under it down to the bed; it meets the top after 117.9 s. When all has settled the
bed is α₀ H/α_max high, 16.129 and 48.387 mm.

reference.csv holds the exponent of the Stokes regime, the speed ratio of the quick run,
(1 − 0.1)^4.65 = 0.61267, and the heights of the settled beds, computed from the formulas. Richardson & Zaki derived n from the
measured rate of fall of the top of uniform suspensions; measured settling rates or batch
settling curves (height of the top against time) for a validation proper are still to be chosen
and digitised.

## Set-up
* Column 0.1 m tall, one cell wide (2 mm), 50 cells over the height (2 mm cells); all walls. In the
  grid study 25, 50, 100, 200 and 400 cells.
* Water from the material library, gravity 9.80665 m/s² downward.
* Mixture model, dispersed particles "Sand" of 2650 kg/m³, diameter 50 µm, Schiller–Naumann
  drag (Re_t ≈ 0.11: u_t = 2.17 mm/s, 3 % below Stokes' value), hindered settling on with the
  automatic Richardson–Zaki exponent (4.65), packing limit 0.62, starting fraction 0.1
  everywhere (the grid study: 0.3 as well).
* Transient, 0.25 s time steps, 80 steps (20 s), laminar. In the grid study the time step goes with the
  cells, 0.5 s on 25 to 0.03125 s on 400.
* Measured: the height where the fraction crosses α₀/2 = 0.05 (linear interpolation between cell
  centres, from the top down) after 20 s; the solids in the column at every step; the fraction
  and slip velocity inside the suspension. In the grid study: the share of the sand that is not where the
theory puts it, Σ|α − α_exact| Δy/(α₀ H) with the theory's mean over each cell, over nine moments from
0.1 to 0.9 of the time until the top meets the first wave from below, in the whole column and round the
falling top alone; and the bed after 1000 s on 25 and 50 cells.

## Results
The whole column against the theory (26 December 2026):

| α₀ | Cells | Time step | Sand elsewhere | Order | Round the top | Order |
|---|---|---|---|---|---|---|
| 0.1 | 25 | 0.5 s | 10.40 % | | 2.86 % | |
| | 50 | 0.25 s | 6.26 % | 0.73 | 1.56 % | 0.88 |
| | 100 | 0.125 s | 3.47 % | 0.85 | 0.82 % | 0.92 |
| | 200 | 0.0625 s | 1.85 % | 0.91 | 0.44 % | 0.92 |
| | 400 | 0.03125 s | 0.93 % | 1.00 | 0.22 % | 0.98 |
| 0.3 | 25 | 0.5 s | 6.38 % | | 0.60 % | |
| | 50 | 0.25 s | 4.33 % | 0.56 | 0.28 % | 1.12 |
| | 100 | 0.125 s | 2.87 % | 0.59 | 0.12 % | 1.20 |
| | 200 | 0.0625 s | 1.86 % | 0.62 | 0.05 % | 1.39 |
| | 400 | 0.03125 s | 1.21 % | 0.62 | 0.01 % | 1.69 |

0.13.0 had 5.46 % and 3.60 % of the sand elsewhere on 100 cells and 1.52 % and 1.54 % on 400, with the same
orders.

The falling top comes to the theory at first order, the order of the Godunov flux at a jump. Most of
what is left is at the rising bed: with 10 % of sand its top is a jump of 0.52 that stands inside one
cell, and with 30 % the fan ends in a corner at the bed, where a first-order flux gains less by finer
cells. After 1000 s the sand lies in full cells at the packing limit to six digits, the uppermost one
holds the rest, and the beds are 16.129 and 48.387 mm high.

Quick run (column of 50 cells, 20 s): u_t = 2.1745 mm/s, hindered settling velocity
1.3322 mm/s; top of the suspension at 0.07332 m against Kynch's 0.07336 m (0.04 mm, 2 % of a
cell); solids conserved to round-off; the fraction stays between 0 and the packing limit; a bed
forms at the floor.

## Tolerances
The test asserts: the top of the suspension within 1.5 cells of Kynch's height (the upwind
Godunov flux smears the shock over a few cells but keeps its speed), solids conserved to 1e-12
of their amount at every step (the update is conservative), 0 ≤ α ≤ packing limit + 1e-3, the
slip inside the suspension within 2 % of u_t (1 − α₀)^(n−1) (the relative velocity; the
mixture moves up as the solids move down). The grid study asserts that the share of the sand elsewhere
falls from mesh to mesh with an order above 0.45, round the top above 0.8, and the settled bed to 1e-6
in every cell.

## Known limitations
* The theory is compared until the falling top meets the first wave from below. What follows, the last
  sand coming to rest, is checked by the bed it ends in.
* The sediment is held at the packing limit by the model, not computed (no compression or
  consolidation): long-time bed heights from compressible-sediment theory are out of scope.
* One set of particles, in the Stokes regime.

## How to run
`cargo xtask validate fv-mixture-batch-settling` (quick tier, seconds; `--tier standard` adds 200 and 400
cells, a minute), or `cargo test --release -p fluidcraft-fv --test mixture settling -- --nocapture`.

## Sources (clean-room)
* Kynch (1952), Trans. Faraday Soc. 48, 166–176 (theory of batch sedimentation).
* Richardson & Zaki (1954), Trans. Instn Chem. Engrs 32, 35–53 (hindered settling exponent).
* Schiller & Naumann (1933), Z. Ver. Dtsch. Ing. 77, 318–320 (drag correction).
* Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT
  Publications 288 (the algebraic slip mixture model).
* LeVeque (2002), *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press
  (Godunov flux for the non-convex batch flux).
