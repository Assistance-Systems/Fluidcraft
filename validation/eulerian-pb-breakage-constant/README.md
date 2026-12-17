# Population balance: break-up at a constant frequency against McCoy and Madras's exact solution (`eulerian-pb-breakage-constant`)

**Status: verified.** Air bubbles of 6 mm breaking at a constant frequency into uniformly distributed daughters follow the exact solution at gamma t = 2: bubble number -1.55 % (explicit-Euler time error), volume-weighted second moment +1.9 %, Sauter diameter +0.43 %, the number in the largest class +3.4 % against the closed form of the fixed-pivot weights, gas volume kept to 2e-15 (measured 2026-12-17, release build, under 5 s). Exact solution of the equation, not a measurement: it checks the break-up side of the class discretisation and the bookkeeping, not a break-up closure against bubble data.

## Purpose
The mirror of `eulerian-pb-smoluchowski-constant`: with a break-up frequency independent of
the size and uniform daughters (any fragment size equally likely), the number and the moments of
the size distribution have closed forms. It tests the daughter distribution (the fixed-pivot
weights into the classes below), the number and volume bookkeeping and the sub-stepping of the
sources. The Luo-Svendsen break-up of the model needs measured bubble sizes
(`eulerian-pipe-bubble-size-evolution`).

## Reference
Ziff & McGrady (1985), J. Phys. A 18, 3027-3037, and McCoy & Madras (2003), Chem. Eng. Sci. 58,
3049-3059: binary break-up at the constant frequency gamma into two daughters of volumes (f, 1 - f) with f
uniform on (0, 1), monodisperse start of volume 1:

* the number N(t) = N0 exp(gamma t);
* the moment of order k (of the volume) changes as exp(-gamma t (k - 1)/(k + 1)): the volume (k = 1)
  is conserved; the volume-weighted second moment falls as exp(-gamma t / 3) and the Sauter
  diameter as exp(-gamma t / 5);
* the distribution c(x, t) = N0 exp(-gamma t) [delta(x - 1) + sqrt(2 gamma t / (-ln x)) I1(2 sqrt(-2 gamma t ln x))]
  (I1 the modified Bessel function; its volume integral is exp(gamma t) - 1 plus the unbroken part; checked numerically when the case was prepared).

`reference.csv` holds the values at gamma t = 2 (closed forms). The number in the largest class
has no clean exact value on classes: the exact solution has a delta peak of unbroken bubbles
(exp(-gamma t) = 0.135 N0) and the fixed-pivot weights put the daughters just below the top class
into it as well; the reference is the hat-weighted sum of the exact distribution (0.218415 N0, from the
integral of c over the top class's weight function).

## Set-up
* Box and fluid: as in `eulerian-pb-smoluchowski-constant` (closed 4 x 4 box, no gravity, laminar).
* Bubbles: air, 6 mm in the largest of 40 size classes spanning a volume ratio of 1e5, volume fraction 0.02.
* Kernel: `Breakup::Constant` with gamma = 1 per second (uniform daughters), no coalescence; time step 0.005 s.

## Results
| Metric (gamma t = 2) | FluidCraft | Exact | Error |
|---|---|---|---|
| N/N0 | 7.2748 | 7.3891 | -1.55 % |
| Second moment over start | 0.5233 | 0.5134 | +1.92 % |
| Sauter diameter over start | 0.6732 | 0.6703 | +0.43 % |
| Number in the largest class / N0 | 0.2258 | 0.2184 | +3.38 % |
| Gas volume / start | 1 | 1 | 2e-15 |

## Tolerances
In `tolerances.toml` with the reasons: number within 2.5 % (explicit Euler, first order), second moment within 3 %,
Sauter diameter within 1 %, largest class within 5 %, volume to 1e-12.

## Known limitations
* First-order explicit time stepping (the number error is -1.55 % at a step of 0.005 s).
* Uniform daughters of a binary break-up only; the other daughter distributions (Luo-Svendsen's
  model law, a beta distribution) have no exact solution to compare with.
* The largest class is compared against the fixed-pivot sum, not the continuous distribution:
  the distribution itself is not compared class by class.

## How to run
`cargo xtask validate eulerian-pb-breakage-constant` (quick tier), or
`cargo test --release -p fluidcraft-fv --test eulerian_pop_exact constant_frequency_breakage_follows_mccoy_and_madras`.

## Sources (clean-room)
* Ziff & McGrady (1985), The kinetics of cluster fragmentation and depolymerisation, J. Phys. A 18, 3027-3037.
* McCoy & Madras (2003), Analytical solution for a population balance equation with aggregation
  and fragmentation, Chem. Eng. Sci. 58, 3049-3059.
* Kumar & Ramkrishna (1996), Chem. Eng. Sci. 51, 1311-1332 (the fixed-pivot technique).
