# Population balance: coalescence at a constant rate against Smoluchowski's exact solution (`eulerian-pb-smoluchowski-constant`)

**Status: verified.** Monodisperse 2 mm air bubbles coalescing at a constant rate in a closed box follow Smoluchowski's exact solution: bubble number within 0.17 % at tau = beta N0 t / 2 = 1, 3 and 10 (the first-order time error of the explicit sub-stepping, which halves with the step), gas volume conserved to 2e-15, Sauter diameter within 0.6 to 2.0 %, volume-weighted mean volume 11 to 24 % too high with classes of volume ratio 2 (4.1 % at tau = 3 with classes of ratio sqrt(2); a property of fixed-pivot classes, see below). Measured 2026-12-17, release build, about 5 s for the five tests of `eulerian_pop_exact`. Exact solution of the equation, not a measurement: it checks the class discretisation and the event bookkeeping, not a coalescence closure against bubble data.

## Purpose
Checks the population balance of the Eulerian model against a solution that is exact and needs
no closure: with the coalescence rate independent of the bubble sizes (Smoluchowski's constant
kernel) the number, the moments and the whole size distribution have closed forms. It tests the
fixed-pivot treatment of Kumar & Ramkrishna (1996) (what a collision of two classes puts into the
neighbouring classes), the number and volume bookkeeping, and the sub-stepping of the sources.
The turbulent kernels of the model (Prince & Blanch, Luo & Svendsen) are not checked here; they
need measured bubble size data (`eulerian-pipe-bubble-size-evolution`).

## Reference
Smoluchowski (1917), Z. Phys. Chem. 92, 129-168, for a constant kernel beta and monodisperse
particles of volume x0 and number density N0, tau = beta N0 t / 2:

* N(t) = N0 / (1 + tau);
* the number of k-mers (volume k x0): n_k = N0 tau^(k-1) / (1 + tau)^(k+1) (Scott 1968, J. Atmos.
  Sci. 25, 54-65);
* the first moment (volume) is constant; the second moment grows as M2 = M2(0) + beta M1^2 t, so
  the volume-weighted mean volume M2/M1 is x0 (1 + 2 tau);
* the Sauter diameter follows from the sum of Scott's distribution, d32/d0 = 1 / sum_k k^(2/3) n_k/N0.

`reference.csv` holds the values at tau = 1, 3 and 10 (closed forms, computed, nothing
digitised; the Sauter sums were evaluated numerically to 6000 terms).

## Set-up
* Box: closed 2-D box 0.04 m on a side, 4 x 4 cells, walls, no gravity, laminar, still water.
* Bubbles: air, 2 mm, volume fraction 0.01 everywhere (N0 = 2.4 x 10^6 per m^3); 21 size classes
  of volume ratio 2 (the largest about 20 mm), the first class (2 mm) holds all bubbles at the start.
* Kernel: `Coalescence::Constant` with beta N0 = 1 per second, no break-up (the new verification
  kernel, the constant counterpart of the Prince-Blanch and Luo-Svendsen kernels); no dissipation
  rate is needed, and the laminar-flow advisory no longer fires for it.
* Time: step 0.01 s, sources integrated by explicit Euler sub-steps limited to 20 % of the fastest loss rate.

## Results
| Metric | tau | FluidCraft | Exact | Error |
|---|---|---|---|---|
| N/N0 | 1 | 0.49913 | 0.5 | -0.17 % |
| N/N0 | 3 | 0.24957 | 0.25 | -0.17 % |
| N/N0 | 10 | 0.09081 | 0.09091 | -0.11 % |
| Gas volume / start | all | 1 | 1 | 2e-15 |
| Mean volume M2/(M1 x0) | 1, 3, 10 | | 3, 7, 21 | +11.3 %, +18.9 %, +23.6 % (ratio 2) |
| Same at ratio sqrt(2), 40 classes | 3 | | 7 | +4.1 % |
| Sauter diameter d32/d0 | 1, 3, 10 | | 1.3161, 1.7021, 2.4315 | +0.63 %, +1.35 %, +2.00 % (ratio 2) |
| Same at ratio sqrt(2) | 3 | | 1.7021 | +0.33 % |

The number error is the explicit time stepping alone: it halves with the step (3.47e-3, 1.73e-3,
8.67e-4 at 0.02, 0.01, 0.005 s for tau = 1), is independent of the classes (40 classes of ratio
sqrt(2) give the same number), and the model's number equals the explicit Euler recursion of the
same step to 1e-9.

## Tolerances
In `tolerances.toml` with the reason of each: number within 0.3 % (measured 0.17 %), Sauter
diameter within 3 %, mean volume within 27 % (measured 23.6 %, the coarse class grid), volume to
1e-12, first-order convergence. The mean-volume bound is wide on purpose: that error belongs to the class
grid and the test shows it falling with finer classes; do not read the 27 % as accuracy of the second moment.

## Known limitations
* The time integration is explicit Euler: first order in the step. A smaller `dt` or an
  implicit/second-order sub-integrator would remove the 0.1 to 0.2 % number error; none is built.
* Fixed pivots with classes of volume ratio 2 overshoot the second moment (11 to 24 % here).
  Finer classes (ratio sqrt(2) or less) reduce it; a moment-conserving scheme of higher order
  (cell average, finite volume) is not built.
* A constant kernel is a verification kernel: it does not say how well Prince-Blanch or
  Luo-Svendsen coalescence predicts real bubble sizes.
* Only the number, two moments and the Sauter diameter are compared; the distribution n_k itself
  is not compared class by class.

## How to run
`cargo xtask validate eulerian-pb-smoluchowski-constant` (quick tier), or
`cargo test --release -p fluidcraft-fv --test eulerian_pop_exact`.

## Sources (clean-room)
* Smoluchowski (1917), Versuch einer mathematischen Theorie der Koagulationskinetik kolloider
  Loesungen, Z. Phys. Chem. 92, 129-168.
* Scott (1968), Analytical studies of cloud droplet coalescence I, J. Atmos. Sci. 25, 54-65 (the
  distribution of k-mers).
* Kumar & Ramkrishna (1996), On the solution of population balance equations by discretization I,
  Chem. Eng. Sci. 51, 1311-1332 (the fixed-pivot technique).
