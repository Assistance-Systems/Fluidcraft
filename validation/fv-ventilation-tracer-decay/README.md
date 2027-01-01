# Tracer gas decay and the age of air in ideal ventilation (exact solutions) (`fv-ventilation-tracer-decay`)

## Purpose
Verifies the local mean age of air, the transported scalar behind FluidCraft's ventilation
results (air change index, air change effectiveness, air exchange efficiency), against the exact
results of ideal ventilation and against the measurement it stands for: the decay of a tracer
gas. An age that is right in these limits is solved with the right source, inlet and outlet
conditions and time term; what is left for a real room is the flow itself, which the
`fv-ventilation-annex20` and `fv-ventilation-displacement-office` cases check.

**Status: verified** (January 2027): the duct converges on its exact values with cells and time
steps halved together. In a room whose air goes round the areas under the decay curves come to within
0.6 % of the time constant of the age the same run counts. They come to within 1.1 % of a steady run's
age, and to 0.1 % on average over the cells.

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
* Study in the duct (`the_age_of_the_air_converges_with_the_cells_and_the_time_steps`): the
  step-down on 20, 40 and 80 cells with Δt = 0.1, 0.05 and 0.025 s, next to no diffusion.
* Room (`the_decay_of_a_tracer_in_a_room_gives_the_age_everywhere` on 12 × 10 and 24 × 20 cells,
  `the_decay_of_a_tracer_in_a_room_on_fine_cells` on 48 × 40): 3 m × 2.5 m in 2D, supply slot of
  0.25 m under the ceiling at 2 mm/s, exhaust of 0.25 m low on the opposite wall, laminar and so
  slow that the flow settles; τn = 15 000 s. A steady run first, until the age moves by less than
  10⁻⁴ τn in 50 iterations. A transient one goes on from its flow with the room full of tracer
  and the age counted from nought, for 8 τn in steps of 60, 30 and 15 s; what is left of the areas
  after that is the last steps' exponential.

## Results
Step-down run (measured on the reference machine; the test prints them):

| Check | Measured | Bound |
|---|---|---|
| age against min(x/U, t) at t = 2 s (worst cell, at the corner x = Ut) | 0.051 s | 0.1 s |
| age against the areas under the decay curves at t = 2 s | 0.038 s | 0.05 s |
| age against x/U at t = 6 s | 0.043 s | 0.05 s |
| age against the areas at t = 6 s | 0.023 s | 0.05 s |
| area under the exhaust's decay curve (τn = 4 s) | 3.99989 s | ±0.004 s |
| mean area (τn/2 = 2 s) | 2.0074 s | ±0.04 s |
| tracer in the duct plus tracer gone out, every step | within 3·10⁻⁵ of the volume | 10⁻⁴ |

Steady run: the age is x/U within half a cell's transit time, the age at the faces between
neighbouring cells within 0.005 s, and the air leaving is τn old (the notes say they agree).

Cells and time steps halved together, mean error over the duct:

| | 20 cells | 40 cells | 80 cells | Orders |
|---|---|---|---|---|
| age against min(x/U, t) at t = 2 s | 0.0209 s | 0.0095 s | 0.0041 s | 1.13, 1.22 |
| age against x/U at t = 6 s | 0.0203 s | 0.0089 s | 0.0039 s | 1.18, 1.21 |
| mean area against τn/2 | 0.0202 s | 0.0074 s | 0.0028 s | 1.44, 1.42 |

First order is what a step carried by a limited scheme and a corner in the age allow.

The room, in shares of τn:

| | 12 × 10 | 24 × 20 | 48 × 40 |
|---|---|---|---|
| area under the exhaust's decay curve (exact: 1, less what spreads out through the supply) | 0.9977 | 0.9964 | 0.9955 |
| area under a cell's decay curve against its steady age, worst cell | 0.12 | 0.030 | 0.011 |
| the same, mean over the cells | 0.038 | 0.008 | 0.0009 |
| the worst cell in 0.14.0 (0.13.0) | 0.093 (0.044) | 0.040 (0.026) | 0.022 (0.0072) |
| area under a cell's decay curve against the age the transient run counted, worst cell | 0.012 | 0.014 | 0.0057 |
| mean age (no reference: it is the flow's; 1.457 on 96 × 80 cells) | 1.40 | 1.40 | 1.44 |

A mean age above 1 is a room that air crosses without stirring it well, with an air exchange
efficiency of 35 % on the finest cells (100 % is piston flow, 50 % full mixing). It still grows a little
with the cells: the step-down identities hold for the flow a mesh gives, whichever it is, and do not
say how well that flow is resolved.

What the areas are off the steady age is the flow and not the age. A steady run and a run in time that
has come to rest stop at flows that differ a little on every mesh, as the pressure smooths the two by
different amounts. Since 0.13.0 runs in time smooth less, so that they keep their small eddies
([`fv-les-decaying-isotropic`](../fv-les-decaying-isotropic/README.md)), and the two flows were further
apart in 0.14.0. They are nearer again on all but the coarsest mesh since the fall of the speed to a wall no
longer counts as a slope of the flow in the cells beside it (`fv/src/grad/walls.rs`). Neither is the better one
here. Against a steady run on 96 × 80 cells the velocities of the steady run are 7.1, 4.3 and 1.3 % of the
supply's speed off on the three meshes (root mean square), and those of the run in time 8.7, 4.3 and 1.4 %. The
age on the coarsest mesh is off by 0.11 of τn in the steady run and by 0.12 in the one in time, and the mean age
of the room by 4 and 3 %; in 0.14.0 it was 0.30, 0.26 and 15 %.

## Tolerances
None in tolerances.toml: the tests assert their own bounds (listed there and above), set from
the cell size. The corner of min(x/U, t) at x = Ut is rounded over about a cell, hence a cell's
transit time Δx/U = 0.1 s; the outlet takes the last cell's value, first order, which the age's
linear profile carries back as an alternation between neighbours of half a cell's transit,
0.05 s. The step-down identities would hold to round-off with a linear convection scheme; the
scheme's limiter treats the tracer's step and the age's corner a little differently, within half
a cell's transit. What the tracer loses is what diffuses out through the supply against the
clean air in the first steps.

The study in the duct asks for an order above 0.9 from the last halving. In the room the exhaust's
area must be within 1 % of τn on every mesh, as the supply is slow enough for half a per cent of
the tracer to spread out against it, and the worst cell's area within 2 % of τn of the age that the
same run counts. The worst cell's area must be within 13 % of τn of its steady age on the coarsest
cells, at most 0.4 times as far on the next, and within 1.8 % on the finest. In 0.14.0 that was 10 %, 0.7 times
and 3 %, in 0.13.0 5 % and 1 %: the flows of the two runs differ more on the coarsest cells (see Results), and
come together faster. The mean over the cells is held as well: within 4.5 % on the coarsest cells, at most 0.3
times as far on the next, and within 0.2 % on the finest.

## Known limitations
* The room is laminar and in 2D. The age in a turbulent room also depends on the turbulent
  Schmidt number (0.7 without a mixture), which these exact results do not test.
* Full mixing is a limit, not a flow a CFD run can make exactly: a supply held at zero
  concentration also takes tracer out by diffusion, so a very large diffusivity does not mix
  the room the way the model of a stirred tank does. The full-mixing values serve to compare.
* The age is the mean over all the air at a point. Nothing here checks a flow that never settles.

## How to run
`cargo xtask validate fv-ventilation-tracer-decay` (quick tier: the duct and the room on its two
coarser meshes, half a minute; `--tier standard` adds the finest, some minutes), or
`cargo test --release -p fluidcraft-fv --test ventilation` with a test's name.

## Sources (clean-room)
* Sandberg (1981), Building and Environment 16(2), 123–135.
* Sandberg & Sjöberg (1983), Building and Environment 18(4), 181–197.
* Etheridge & Sandberg (1996), *Building Ventilation: Theory and Measurement*, Wiley.
* ANSI/ASHRAE Standard 129-1997, Measuring Air-Change Effectiveness.
* ASTM E741, Standard Test Method for Determining Air Change in a Single Zone by Means of a
  Tracer Gas Dilution (the decay method for whole rooms).
