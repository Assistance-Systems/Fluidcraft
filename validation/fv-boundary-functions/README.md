# Pulsating channel flow and a swinging wall temperature, given as functions (`fv-boundary-functions`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
Checks boundary values that follow a function of the time (`boundary.function`, *Given as > Function*)
where they drive the whole solution: a total pressure that swings drives the flow between two plates,
and a wall's temperature or heat flux that swings sends a wave of heat into a medium at rest. In both,
the answer lags behind the boundary and changes across the depth, so a function that is worked out at
the wrong time, or a boundary that follows it too late, shows as an error in the phase.

## Reference
* **Pulsating flow.** Between plates 2h apart the pressure gradient ρ G cos ωt drives
  u = Re{ −i (G/ω) (1 − cosh(λy) / cosh(λh)) e^{iωt} } with λ = √(iω/ν) and y from the middle. J. R.
  Womersley, *Journal of Physiology* 127, 553–563, 1955, solves the round pipe; the flow between plates
  is in F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, chapter 3.
* **Swinging heat.** Under a surface at T₀ + A cos ωt a medium at rest has
  T = T₀ + A e^{−kx} cos(ωt − kx), k = √(ω / 2α); a heat flux q cos ωt gives the same wave with
  A = q / (√2 λ k), an eighth of a turn later. H. S. Carslaw & J. C. Jaeger, *Conduction of Heat in
  Solids*, 2nd ed., Oxford University Press, 1959, sec. 2.6 and 2.9.

Kind: exact. No data files; the values in reference.csv follow from the formulas above.

## Set-up
* **Pulsating flow.** 2h = 0.1 m, 0.2 m long, ν = 10⁻³ m²/s, ρ = 1000 kg/m³, a Womersley number h √(ω/ν)
  of 5, no slip on the walls, 0 Pa at the outlet. The inlet's total pressure is the function
  `G * L * (0.2 + cos(omega * t))` of the parameters G = 1 Pa/m, L and omega. The mean part keeps the
  flow in one direction, and the run starts from the flow it drives alone. The flow is slow enough that
  the dynamic pressure is less than a thousandth of the total one. 8 cells along and 40 across with 100
  time steps to the period, and 20 across with 50.
* **Swinging heat.** A slab 0.12 m deep with α = 10⁻⁴ m²/s, period 10 s. The surface's temperature is
  `value + 10 K * cos(2 * pi * t / 10 s)`, or its heat flux `value * cos(2 * pi * t / 10 s)`. 60 cells
  with 100 time steps to the period, and 20 with 34.
* Second order in space and time (BDF2), 64-bit numbers. Amplitude and phase are those of the first
  harmonic over the fourth period, when the start has died away.

## Results
| Quantity | Computed | Exact |
|---|---|---|
| Pulsating flow, middle: amplitude over G/ω, lag | 1.0493, 91.18° | 1.0542, 91.19° |
| Pulsating flow, a quarter down: amplitude, lag | 1.0481, 82.11° | 1.0513, 82.07° |
| Swinging temperature at 21 mm: amplitude over the swing, lag | 0.3075, 67.59° | 0.3082, 67.44° |
| Swinging heat flux at 21 mm: amplitude, lag | 0.3070, 112.44° | 0.3082, 112.44° |

The worst error anywhere, amplitude and phase together (the distance of the two waves as pointers):

| Run | Coarser | Finer | Order |
|---|---|---|---|
| Pulsating flow (half the cells and time steps, all of them) | 2.40 % | 0.69 % | 1.8 |
| Swinging temperature (a third, all) | 2.36 % | 0.30 % | 1.9 |
| Swinging heat flux (a third, all) | 0.88 % | 0.14 % | 1.7 |

23 December 2026, on the CPU; all of it takes 3 seconds.

## Tolerances
1 % of the scale everywhere, which leaves room for other computers' rounding and not for a function
that is a time step late: at 100 steps to the period that is 3.6°, or 6 % of the scale. The errors must
fall with the mesh and the time step as a second-order scheme's do.

## Known limitations
* Functions of the position are checked by the other tests in `fv/tests/boundary_functions.rs`: a
  developed laminar profile at an inlet, a heat flux that varies along a wall.
* The flow is laminar and two-dimensional. Womersley's round pipe is not part of the case.

## How to run
`cargo xtask validate fv-boundary-functions` (quick tier), or directly
`cargo test --release -p fluidcraft-fv --test boundary_functions -- --nocapture`. Each run prints its
amplitudes and phases.

## Sources (clean-room)
* J. R. Womersley, "Method for the calculation of velocity, rate of flow and viscous drag in arteries
  when the pressure gradient is known", *Journal of Physiology* 127, 553–563, 1955.
* F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006, chapter 3 (flow under an oscillating
  pressure gradient).
* H. S. Carslaw & J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford University Press, 1959,
  sec. 2.6 and 2.9.
