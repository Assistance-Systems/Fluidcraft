# Fully rough flat plate: skin friction (Mills and Hang 1983) (`fv-rough-flat-plate`)

## Purpose
A boundary layer growing along a rough plate: unlike a channel, k_s+ falls along the plate as
the boundary layer thickens, and the friction depends on x/k_s alone once the flow is fully
rough. It exercises the rough law of the wall in a developing boundary layer, its transition
from fully to transitionally rough, and the wall-shear and k_s+ outputs.

## Reference
A. F. Mills and X. Hang (1983), "On the skin friction coefficient for a fully rough flat
plate", *Journal of Fluids Engineering* 105(3), 364–365: a correlation of the local and average
skin friction coefficients against x/k_s and L/k_s for the fully rough regime, fitted to the
boundary-layer measurements available then. An older fit of the same kind is in Schlichting &
Gersten, *Boundary-Layer Theory*, 9th ed. 2017, ch. 17. reference.csv holds no values yet: the
coefficients and range of validity are to be transcribed from the paper before the case runs.

## Set-up
To be set up from the NASA TMR flat plate of `fv-flat-plate` (Re_L = 1e7, slip floor ahead of
the plate), with the plate's *Wall roughness* set to *Sand-grain height*: k_s = 1e-5, 1e-4 and
1e-3 L, so that x/k_s spans about 1e2 to 1e6. Report C_f(x) along the plate and the average
C_F, against the correlation where the flow is fully rough (k_s+ above 90: the run's
*Roughness Reynolds number* field shows where).

## Results
None yet.

## Tolerances
See tolerances.toml (planned).

## Known limitations
Not run yet. The leading edge is turbulent from the start in RANS without transition, as a
rough plate's boundary layer nearly is.

## How to run
`cargo xtask validate fv-rough-flat-plate` (quick tier: the fully rough channel test).

## Sources (clean-room)
* Mills & Hang (1983); Schlichting & Gersten (2017), ch. 17; Nikuradse (1933).
* NASA Turbulence Modeling Resource, 2D zero-pressure-gradient flat plate (the set-up).
* docs/models/wall-roughness.md.
