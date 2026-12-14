# Stefan tube: evaporation through a stagnant gas (exact solution) (`fv-species-stefan-tube`)

## Purpose
Verification of diffusion with the convective (Stefan) flow it drives at a surface that gives
off one gas and is impermeable to the other: a liquid evaporating at the bottom of a tube into
a gas that does not dissolve in it, with the vapour swept away at the top. It checks the
species equation with variable density together with a boundary that releases one gas, the
model of an evaporating pool or a wet wall.

**Status: not yet run.** FluidCraft has no evaporating-surface boundary yet (a wall that lets
out one gas and holds back the carrier, with the velocity that this implies). The quick run
points at the binary-diffusion verification test, the nearest that exists, so that the suite
keeps the case listed; it does not test the Stefan tube.

## Reference
Exact solution (verification): Bird, Stewart & Lightfoot (2002), *Transport Phenomena*, 2nd
ed., Wiley, §18.2 ("Diffusion through a stagnant gas film"). In steady state, at constant p and
T, with gas B stagnant (N_B = 0) between the liquid surface z = z₁ and the top z = z₂:

    N_A = c D_AB / (z₂ − z₁) · ln(x_B2 / x_B1),        x_B = 1 − x_A
    (x_B / x_B1) = (x_B2 / x_B1)^((z − z₁)/(z₂ − z₁))

No data file: the reference is the formula.

## Set-up (planned)
* Tube of length L (z₁ = 0 to z₂ = L), one-dimensional; the liquid surface at z = 0 holds the
  vapour at its saturation mole fraction x_A1, the top holds x_A2 (0: dry sweep gas).
* For example water vapour in air at 101 325 Pa and 298 K with x_A1 = 0.031 (saturation) or
  a volatile liquid with x_A1 = 0.5, where the Stefan flow is strong.
* Measured: the evaporation rate N_A against the formula, and the profile x_B(z).

## Results
None yet.

## Tolerances
None yet.

## Known limitations
Needs the evaporating-surface boundary (see Purpose).

## How to run
`cargo xtask validate fv-species-stefan-tube` runs the stand-in quick test.

## Sources (clean-room)
* Bird, Stewart & Lightfoot (2002), *Transport Phenomena*, 2nd ed., §18.2.
