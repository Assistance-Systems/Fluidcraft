# Helium–air interdiffusion in a closed tube (exact solution) (`fv-species-binary-diffusion`)

## Purpose
Verifies species transport with variable density at low Mach number: two gases of very
different molar mass (helium, 4.0 g/mol, and air, 29.0 g/mol) mix by molecular diffusion in a
closed tube at constant pressure and temperature. The density falls by a factor of seven across
the interface, so the mixing drives a flow (the mass-average velocity is not zero) even though
nothing else moves. Both the composition and that induced velocity have an exact solution, which
checks the mass-fraction equation, the ideal-gas density of the mixture, the variable-density
continuity (pressure) equation and their coupling.

## Reference
Exact solution (verification), from Bird, Stewart & Lightfoot (2002), *Transport Phenomena*,
2nd ed., Wiley, §17.7 (mass and molar fluxes, reference velocities) and §19.1 (equations of
continuity for a binary mixture). At fixed p and T the molar concentration c = p/(R_u T) is the
same everywhere, so the molar-average velocity is zero in a closed tube and the mole fraction of
helium obeys ∂X/∂t = D ∂²X/∂x²:

    X(x, t) = ½ erfc((x − x₀) / (2 √(D t)))

The mass-average velocity, which the solver uses, follows from the difference between the two
reference velocities:

    v(x, t) = −D (M_He − M_air) / M(x, t) ∂X/∂x,    M = X M_He + (1 − X) M_air

No data file: the reference is the formula, evaluated in the test.

## Set-up
* Tube 0 ≤ x ≤ 1 m, walls at both ends, one cell high with symmetry planes above and below
  (one-dimensional); 200 cells.
* Helium in air at 101 325 Pa and 293.15 K; D = 1e-3 m²/s (a large value, so that the profile
  spans many cells in a short run; the solution scales with D t); air's density as the
  reference density; no gravity.
* Started from the exact solution at t₀ = 0.5 s (in mass fractions), run to t = 2.5 s with
  BDF2, Δt = 0.02 s, 20 outer iterations per step.
* Measured: the largest error in mole fraction and in velocity over the cells at t = 2.5 s.
* The study of the order: 50, 100, 200 and 400 cells with 25, 50, 100 and 200 steps to the same
  time, the L2 errors over the cells.

## Results
The quick run (the test `helium_air_interdiffusion_follows_the_erf_solution`) asserts a mole
fraction error below 3e-3 and a velocity error below 5 % of the largest velocity
(about 1e-2 m/s). It gives 9.4e-5 and 1.7e-5 m/s.

Cells and time step halved together (`helium_air_interdiffusion_converges_at_second_order`):

| Cells | Δt | L2 error, mole fraction | order | L2 error, velocity | order |
|---|---|---|---|---|---|
| 50 | 0.08 s | 5.10e-4 | | 5.72e-5 m/s | |
| 100 | 0.04 s | 1.33e-4 | 1.94 | 1.51e-5 m/s | 1.92 |
| 200 | 0.02 s | 3.31e-5 | 2.00 | 3.82e-6 m/s | 1.98 |
| 400 | 0.01 s | 8.28e-6 | 2.00 | 9.57e-7 m/s | 2.00 |

Both go to the exact solution at the second order of the scheme, also the velocity, which only the
change of density drives.

## Tolerances
None in tolerances.toml: the test asserts its own bounds (above). They are set from the
discretisation error of 200 cells and Δt = 0.02 s, a few times what the run gives. The observed
order of both errors has to be above 1.8 on the finest pair.

## Known limitations
One gas against one carrier: the test does not check multicomponent diffusion (FluidCraft uses
Fick's law of each gas against the carrier, exact for two gases only).

## How to run
`cargo xtask validate fv-species-binary-diffusion` (quick tier: the tests above, some ten seconds),
or `cargo test -p fluidcraft-fv --test species helium_air_interdiffusion`.

## Sources (clean-room)
* Bird, Stewart & Lightfoot (2002), *Transport Phenomena*, 2nd ed., §17.7, §19.1.
* Abramowitz & Stegun (1964), *Handbook of Mathematical Functions*, eq. 7.1.26 (erfc in the
  test).
