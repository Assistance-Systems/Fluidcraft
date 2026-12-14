# Tracer gas decay and the age of air in ideal ventilation (exact solutions) (`fv-ventilation-tracer-decay`)

## Purpose
Verifies the local mean age of air, the transported scalar behind FluidCraft's ventilation
results (air change index, air change effectiveness, air exchange efficiency), against the exact
results of ideal ventilation and against the measurement it stands for: the decay of a tracer
gas. An age that is right in these limits is solved with the right source, inlet and outlet
conditions and time term; what is left for a real room is the flow itself, which the
`fv-ventilation-annex20` and `fv-ventilation-displacement-office` cases check.

## Reference
Exact results (verification), from Sandberg (1981), *What is ventilation efficiency?*, Building
and Environment 16(2), 123–135; Sandberg & Sjöberg (1983), *The use of moments for assessing air
quality in ventilated rooms*, Building and Environment 18(4), 181–197; Etheridge & Sandberg
(1996), *Building Ventilation: Theory and Measurement*, Wiley.

* In any steady flow the air leaving a room is on average as old as the nominal time constant
  τn = V/Q: every second the room's air grows V seconds older in all, and all of that leaves
  with Q.
* **Step-down (decay) method**: a room full of tracer at the start that takes in clean air keeps
  at a point the share of its air older than t, c_p(t)/c_p(0) = P(age > t). The area under the
  point's decay curve is therefore its local mean age, τ_p = ∫₀^∞ c_p/c_p(0) dt, and the area up
  to t is E[min(age, t)], the age of a run that counts it from the start (zero at t = 0). The
  area under the exhaust's curve is τn, as all of the tracer leaves with Q.
* **Piston flow** at U along a duct of length L: τ(x) = x/U, the transient age min(x/U, t),
  each decay curve a step at x/U; the mean age is τn/2 and the air exchange efficiency
  τn/(2⟨τ⟩) is 100 %.
* **Full mixing**: the age is τn everywhere, the air exchange efficiency 50 %, the air change
  effectiveness 1 (ASHRAE Standard 129-1997), and the tracer decays as c(t)/c(0) = e^(−t/τn): to
  37 % after τn and 5 % after 3τn; an age counted from the start is τn (1 − e^(−t/τn)).

reference.csv lists these values (exact, no measurement). The tests evaluate the piston-flow
values on their own cells.

## Set-up
* Duct 2 m long, slip (symmetry) sides, 40 cells along it; supply at x = 0 at U = 0.5 m/s,
  outlet at x = 2 m at zero pressure; laminar. τn = L/U = 4 s.
* Step-down run (`a_tracer_flushed_out_of_a_duct_takes_the_age_with_it`, one cell across): a
  passive scalar ("Tracer") at 1 everywhere at the start and 0 in the supply, with the age's
  diffusivity (2·10⁻⁵ m²/s); transient, BDF2 (Euler on the first step), Δt = 0.05 s (Courant
  number 0.5), 120 steps of 5 outer iterations, to t = 6 s = 1.5 τn. The decay curves are
  integrated in time the way the solver steps (x¹ = Δt c¹, then 3xⁿ⁺¹ − 4xⁿ + xⁿ⁻¹ = 2Δt cⁿ⁺¹),
  for which the step-down identities hold step by step for a linear convection scheme.
* Steady run (`plug_flow_ages_as_it_goes`, four cells across): 120 SIMPLEC iterations.

## Results
Step-down run (measured on the reference machine; the test prints them):

| Check | Measured | Bound |
|---|---|---|
| age against min(x/U, t) at t = 2 s (worst cell, at the corner x = Ut) | 0.051 s | 0.1 s |
| age against the areas under the decay curves at t = 2 s | 0.038 s | 0.05 s |
| age against x/U at t = 6 s | 0.043 s | 0.05 s |
| age against the areas at t = 6 s | 0.023 s | 0.05 s |
| area under the exhaust's decay curve (τn = 4 s) | 3.99990 s | ±0.004 s |
| mean area (τn/2 = 2 s) | 2.0073 s | ±0.04 s |
| tracer in the duct plus tracer gone out, every step | within 3·10⁻⁵ of the volume | 10⁻⁴ |

Steady run: the age is x/U within half a cell's transit time, the age at the faces between
neighbouring cells within 0.005 s, and the air leaving is τn old (the notes say they agree).

## Tolerances
None in tolerances.toml: the tests assert their own bounds (listed there and above), set from
the cell size. The corner of min(x/U, t) at x = Ut is rounded over about a cell, hence a cell's
transit time Δx/U = 0.1 s; the outlet takes the last cell's value, first order, which the age's
linear profile carries back as an alternation between neighbours of half a cell's transit,
0.05 s. The step-down identities would hold to round-off with a linear convection scheme; the
scheme's limiter treats the tracer's step and the age's corner a little differently, within half
a cell's transit. What the tracer loses is what diffuses out through the supply against the
clean air in the first steps.

## Known limitations
* Piston flow only so far. The planned standard run takes the 2D room of the solver tests
  (3 m × 2.5 m, a supply slot under the ceiling, the exhaust low on the opposite wall), which
  recirculates: the area under the exhaust's curve must still be τn (by conservation), the area
  under each point's curve its steady age (to the scheme's limiter), and the decay lies between
  piston flow and the exponential of full mixing, or below it where air short-circuits.
* Full mixing is a limit, not a flow a CFD run can make exactly: a supply held at zero
  concentration also takes tracer out by diffusion, so a very large diffusivity does not mix
  the room the way the model of a stirred tank does. The full-mixing values serve to compare.
* No grid or time-step refinement study yet, hence not-validated rather than verified.

## How to run
`cargo xtask validate fv-ventilation-tracer-decay` (quick tier: the two tests, a few seconds),
or `cargo test -p fluidcraft-fv --test ventilation plug_flow` and `... a_tracer`.

## Sources (clean-room)
* Sandberg (1981), Building and Environment 16(2), 123–135.
* Sandberg & Sjöberg (1983), Building and Environment 18(4), 181–197.
* Etheridge & Sandberg (1996), *Building Ventilation: Theory and Measurement*, Wiley.
* ANSI/ASHRAE Standard 129-1997, Measuring Air-Change Effectiveness.
* ASTM E741, Standard Test Method for Determining Air Change in a Single Zone by Means of a
  Tracer Gas Dilution (the decay method for whole rooms).
