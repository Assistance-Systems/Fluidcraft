# Single-impact DEM benchmarks of Chung & Ooi (2011): Hertz contacts, restitution, oblique impacts (`dem-chung-ooi-benchmarks`)

## Purpose
A discrete element model (DEM) is only as good as its contact law at the level of one impact:
how long two spheres touch, how far they overlap, how hard they push, how much energy they lose
and how friction turns sliding into spin. Chung and Ooi (2011) collected eight benchmark tests
at that level, each with an analytic solution or a published reference, to verify DEM codes.
The case checks FluidCraft's DEM (Hertz–Mindlin contacts with Tsuji's damping, Coulomb
friction, rolling resistance and sphere–wall contacts; see `docs/models/dem.md`) against them.

**Status: partial** (December 2026). Tests 1 and 2 (elastic normal impacts) match Hertz's exact
solution for all four materials. The restitution of normal impacts (what Test 3 checks) and the
gross-sliding regime of oblique impacts are covered by unit tests against exact values, not by the
paper's own inputs. Tests 4–8 as the paper sets them are **not run**: their inputs and reference
data are in the paper, which needs a subscription and was not read.

## Reference
* Chung, Y.C. and Ooi, J.Y. (2011). Benchmark tests for verifying discrete element modelling
  codes at particle impact level. Granular Matter 13(5), 643–656. The eight tests: (1) elastic
  normal impact of two identical spheres; (2) elastic normal impact of a sphere with a rigid
  plane; (3) normal contact with different coefficients of restitution; (4) oblique impact of a
  sphere with a rigid plane at a constant resultant speed and different incident angles; (5) the
  same at a constant normal speed and different tangential speeds; (6) impact of a sphere with a
  rigid plane at a constant normal speed and different angular speeds; (7) and (8) impacts of two
  identical, and of two differently sized, spheres at a constant normal speed and different
  angular speeds. Kind of reference: analytic for Tests 1–3 (Hertz's theory, the definition of
  restitution), measurements and analytic regimes for the oblique tests.
* Hertz's theory of elastic impact: Johnson, K.L. (1985). Contact Mechanics. Cambridge
  University Press, ch. 11. reference.csv evaluates it for the inputs of Tests 1 and 2.
* Maw, N., Barber, J.R. and Fawcett, J.N. (1976). The oblique impact of elastic spheres. Wear
  38(1), 101–114: the regimes of an oblique impact (sticking, micro-slip, gross sliding).
* Kharaz, A.H., Gorham, D.A. and Salman, A.D. (2001). An experimental study of the elastic
  rebound of spheres. Powder Technology 120(3), 281–291: oblique impacts of aluminium oxide
  spheres on a glass anvil, the measurements of Test 4.

Data in reference.csv: the exact values of Hertz's theory for Tests 1 and 2, computed for this
case from the formulas given in the file's comments. The paper tabulates the same quantities;
the tests assert the tabulated values as quoted in a secondary source, which agree with the
exact ones to 0.02 %. The paper's own tables and the data of Tests 3–8 are still to be copied,
with their table and figure numbers.

**What to compare:** Tests 1–2: contact duration, largest overlap and largest force. Test 3: the
rebound speed against the restitution set. Tests 4–8: tangential restitution, recoil angle and
rebound spin against the incident angle (or the spin), normalised as in the paper.

## Set-up
Each test is one or two spheres in an otherwise empty box (any mesh: the DEM finds contacts on
its own grid), without gravity and dry (Particles → *Dry (no drag or buoyancy)*, `dry = true` in
`[setup.physics.particles.dem]`).

| Test | Bodies | Radius | Speed | Materials (E, ν, ρ) |
|---|---|---|---|---|
| 1 | two equal spheres, head on | 0.010 m | 10 m/s each | glass 48 GPa, 0.20, 2800 kg/m³; limestone 20 GPa, 0.25, 2500 kg/m³ |
| 2 | a sphere on a rigid plane | 0.1 m | 0.2 m/s | aluminium alloy 70 GPa, 0.30, 2699 kg/m³; magnesium alloy 40 GPa, 0.35, 1800 kg/m³ |
| 3–8 | from the paper | | | |

* Particles: the DEM on (Particles → *DEM (colliding spheres)*), the sphere's material as the
  *Particle contact material*, restitution 1 (elastic) for Tests 1 and 2, friction as the test
  asks. Two point injectors of one sphere each, aimed at each other, or one aimed at the floor.
* Walls: Test 2's rigid plane is a wall whose *Wall contact material* is far stiffer than the
  sphere (the tests use E = 10³⁰ Pa).
* Time step: set the *DEM step* to a 2000th of the contact duration for the 0.2 % of the tests.
  The automatic step, a fifth of the Rayleigh time, resolves these contacts in some 15 (Test 1,
  glass) to 35 (Test 2, aluminium) steps: enough for the rebound, but the duration is then known
  only to a step.

## The quick run
`elastic_impacts_follow_hertz` (particles/tests/dem.rs): Test 1 with glass and limestone and
Test 2 with aluminium and magnesium alloy, on a 2 × 2 × 2 mesh of a 1 m box; Test 2's sphere hits the floor where four of its
faces meet (one contact however the floor is cut). It checks Hertz's formulas in the code
against the benchmark's values, then the DEM's contact duration, largest overlap, largest force
and rebound speed against them.

## Results
Quick run, release build (the difference from Hertz's value in brackets):

| Case | Contact duration | Largest overlap | Largest force | Rebound speed |
|---|---|---|---|---|
| Test 1, glass | 4.03400e-5 s (+0.001 %) | 2.74113e-4 m (+0.000 %) | 1.06969e4 N (+0.000 %) | 10.000000 m/s |
| Test 1, limestone | 5.42000e-5 s (−0.002 %) | 3.68304e-4 m (−0.000 %) | 7.10824e3 N (−0.000 %) | 10.000000 m/s |
| Test 2, aluminium alloy | 7.31590e-4 s (−0.009 %) | 4.97172e-5 m (+0.000 %) | 1.13699e4 N (+0.000 %) | 0.200000 m/s |
| Test 2, magnesium alloy | 7.66990e-4 s (−0.010 %) | 5.21233e-5 m (+0.000 %) | 7.23268e3 N (+0.000 %) | 0.200000 m/s |

The duration is counted in whole DEM steps of a 2000th of the contact, so it is known to 0.05 %.

| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| unit tests: Test 1 (glass, limestone) | contact duration, largest overlap, largest force, rebound speed | within 0.2 % | Hertz (exact) |
| unit tests: Test 2 (aluminium, magnesium), over a corner of four wall faces | the same, and the impulse on the wall | within 0.2 % | Hertz (exact), 2 m v |
| unit test: restitution 0.5 and 0.9 at 0.2 and 2 m/s, pair and wall | rebound speed / impact speed | 0.49995 and 0.90000 (within 0.01 %) | e (exact) |
| unit test: oblique impacts at 1 m/s normal and 3 and 5 m/s tangential speed, e = 0.8 (gross sliding) | rebound, tangential speed lost, spin gained | 0.79999 m/s, 0.54000 m/s, spin ω R 1.34882 m/s (0.001 %, 0.000 %, 0.09 % from exact) | e V_n, μ (1 + e) V_n, ω R = 2.5 μ (1 + e) V_n (exact) |
| Tests 3–8 as the paper sets them | tangential restitution, recoil angle, spin | not run | to be copied |

The unit tests are `cargo test --profile fast -p fluidcraft-particles dem::` (a few seconds).

## Tolerances
See tolerances.toml: the quick run's tolerances are the errors of the time integration and of
sampling the contact at a step of a 2000th of its duration; the measured errors are at least ten
times smaller. The planned tolerances of the
oblique tests are to be set from the first runs.

## Known limitations
The tangential spring is Mindlin's no-slip stiffness, 8 G* √(R* δ), capped by Coulomb's law; the
micro-slip of Mindlin and Deresiewicz is not modelled, so the regime between sticking and gross
sliding of Tests 4–8 is approximated. There is no twisting resistance. The restitution does not
depend on the impact speed (Tsuji's damping); real materials lose more at higher speeds, where
they yield. No adhesion.

## How to run
`cargo xtask validate dem-chung-ooi-benchmarks` (quick tier: the quick run above, seconds), or
`cargo test -p fluidcraft-particles --test dem elastic_impacts_follow_hertz`.

## Sources (clean-room)
Chung and Ooi (2011) and Johnson (1985) as above; the contact law of the DEM from Tsuji, Y.,
Tanaka, T. and Ishida, T. (1992). Lagrangian numerical simulation of plug flow of cohesionless
particles in a horizontal pipe. Powder Technology 71(3), 239–250; Mindlin, R.D. (1949).
Compliance of elastic bodies in contact. Journal of Applied Mechanics 16, 259–268; Maw, Barber
and Fawcett (1976) as above; for the micro-slip not modelled, Mindlin, R.D. and Deresiewicz, H.
(1953). Elastic spheres in contact under varying oblique forces. Journal of Applied Mechanics
20, 327–344. No code of other DEM programs was used.
