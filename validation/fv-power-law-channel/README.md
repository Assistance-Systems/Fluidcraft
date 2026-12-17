# Plane channel flow of a power-law fluid (`fv-power-law-channel`)

**Status: verified.** Against the exact Poiseuille solution of a power-law fluid in a plane channel the velocity profile is within 0.92 % (n = 0.5) and 0.47 % (n = 1.5) of the mean speed and the pressure gradient within 0.33 % and 0.24 % (re-run 2026-12-17). Exact solution: no measurement is involved.


## Purpose
Checks the non-Newtonian viscosity of the pressure-based finite-volume solver
(`fv/src/viscosity.rs`): the shear rate γ̇ = √(2 S:S) from the velocity gradients, the law
evaluated on every face at the face's own shear rate and on the walls at the wall shear rate,
the relaxation of the viscosity in its logarithm, and the coupling with SIMPLEC. A power-law
fluid with n = 0.5 has a viscosity that grows without bound towards the centreline; one with
n = 1.5 a viscosity that vanishes there, so both ends of the law are exercised.

## Reference
Exact solution of fully developed laminar flow of a power-law fluid (μ = K γ̇ⁿ⁻¹) between
parallel plates 2H apart (Bird, Armstrong & Hassager 1987, *Dynamics of Polymeric Liquids*,
vol. 1, 2nd ed., ch. 4; Chhabra & Richardson 2008, *Non-Newtonian Flow and Applied Rheology*,
2nd ed., ch. 3):

u(y) = U [1 − (|y − H| / H)^((n+1)/n)],  G = −dp/dx = K (U (n+1)/n)ⁿ / H^(n+1).

Kind: exact. No uncertainty. reference.csv holds G for the two indices.

## Set-up
Channel L = 2 m, 2H = 1 m, 8 × 16 cells (2D, one cell thick), K = 0.5 Pa·sⁿ, n = 0.5 and 1.5,
ρ = 1 kg/m³, centreline speed U = 1 m/s. The inlet gets the exact profile, so the flow is fully
developed from the start; outlet at p = 0; no-slip walls. Automatic viscosity bounds (the law at
10⁻³ and 10⁵ 1/s), viscosity and momentum relaxation 0.7, steady SIMPLEC until the residuals
fall below 10⁻⁸. Compared over the middle half of the channel (0.5 < x < 1.5 m), where the flow
is fully developed. In Studio: a material with the viscosity model "Power law (Ostwald–de
Waele)", laminar steady physics on the finite-volume solver.

## Results
| n | velocity error (max, % of U) | G | exact G | error |
|---|---|---|---|---|
| 0.5 | 0.92 | 2.4576 | 2.4495 | +0.33 % |
| 1.5 | 0.47 | 6.1004 | 6.0858 | +0.24 % |

No cell reaches a viscosity bound. The largest velocity error sits at the first cell off the
wall, from the wall gradient over half a cell, as for a Newtonian fluid.

**On the GPU** (`fv/tests/gpu_non_newtonian.rs`, `the_power_law_channel_on_the_device`, software Vulkan with
64-bit numbers): the device's first six iterations equal the CPU's to 2e-13 in the velocity, 9e-13 in the pressure
and 1.7e-11 in the face viscosity, and the case run to convergence on the device (440 and 52 iterations) gives
the same errors as the table: velocity 0.92 % and 0.47 % of U, G +0.33 % and +0.24 %, no cell at a bound.

## Tolerances
Asserted by the test: velocity within 1.5 % of U and G within 2 % on 8 × 16 cells, about
twice what is measured, so that the test catches a broken viscosity and not round-off.

## Known limitations
Status not-validated only because the case is new: the test compares with the exact solution
and passes, so it can become `verified` once reviewed. Next to the inlet the solver's
pressure–velocity coupling leaves a wiggle of a few per cent of U with any viscosity, Newtonian
too, so the comparison is over the middle half.

## How to run
`cargo xtask validate fv-power-law-channel` (quick tier, about a second with optimisation).

## Sources (clean-room)
Bird, R.B., Armstrong, R.C. & Hassager, O. (1987), *Dynamics of Polymeric Liquids*, vol. 1,
2nd ed., Wiley, ch. 4 (generalised Newtonian fluids, flow between plates). Chhabra, R.P. &
Richardson, J.F. (2008), *Non-Newtonian Flow and Applied Rheology*, 2nd ed.,
Butterworth-Heinemann, ch. 3. Ferziger, J.H. & Perić, M. (2002), *Computational Methods for
Fluid Dynamics*, 3rd ed., Springer, ch. 8 (the velocity gradient on a face).
