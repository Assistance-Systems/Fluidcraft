# Cantilever elastica (`solid-cantilever-elastica`)

**Status: verified.** The tip of the cantilever at PL^2/EI = 1 is within the quick run's limits of the exact elastica (y/L within 2 % of 0.3017, x/L within 0.01 of 0.9436; passes, re-run 2026-12-17), and the unit tests of the fsi crate give 0.3 % at both PL^2/EI = 1 and 3. Exact solution: no measurement is involved.


## Purpose
Checks the solid's geometric nonlinearity against the exact large-deflection (elastica) solution of a cantilever with a load normal to its free end.

## Reference
- Bisshopp, K. E. and Drucker, D. C. (1945), Large deflection of cantilever beams, Quarterly of Applied Mathematics 3, 272-275. Exact (elliptic integral) solution; the test integrates the elastica equation numerically in fluidcraft-fsi's unit tests (`solid::tests`).

## Set-up
Block 1 m x 0.025 m x 0.025 m, 12 x 1 x 1 quadratic hexahedra, E = 1e7 Pa, nu = 0, clamped at x min, tip traction giving P L^2 / (E I) = 1 (and 3 in the unit test), 8 load steps.

## What to compare
Tip position: y/L = 0.3017, x/L = 0.9436 for P L^2/EI = 1.

## Results
Unit tests: 0.3 % (alpha 1) and 0.3 % (alpha 3) in the tip deflection on this mesh.

## Known limitations
A thick beam differs from the inextensible elastica by shear and axial strain (below 1 % at L/h = 40).

## How to run
`cargo xtask validate solid-cantilever-elastica`.

## Sources (clean-room)
- Bisshopp and Drucker (1945), as above.
