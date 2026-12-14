# Batch settling of a suspension (Kynch 1952; Richardson & Zaki 1954) (`fv-mixture-batch-settling`)

## Purpose
Verification of the mixture (drift-flux) model with settling particles: sand in a closed column
of water settles; clear water appears at the top, a bed builds up at the floor. Kynch's theory
gives the exact position of the top of the suspension for the hindered settling law the model
uses, so the case checks the drift flux (slip, hindrance, the Godunov flux of the fraction),
conservation of the solids and the packing limit, without any turbulence or empirical tuning.
Settling tanks, thickeners, sediment and slurry runs rest on these parts.

## Reference
Exact solution of the model's own equations (verification, no measurement):
* Kynch, G. J. (1952), A theory of sedimentation, *Trans. Faraday Soc.* 48, 166–176: in batch
  settling the fraction obeys a 1D conservation law with the batch flux f(α) = α u(α); the top
  of a uniform suspension of fraction α₀ is a shock between clear liquid and α₀ that falls at
  f(α₀)/α₀ = u(α₀) until it meets the waves rising from the sediment.
* Richardson, J. F. & Zaki, W. N. (1954), Sedimentation and fluidisation: Part I, *Trans. Instn
  Chem. Engrs* 32, 35–53: the hindered settling velocity u(α) = u_t (1 − α)^n with n = 4.65
  for terminal Reynolds numbers below 0.2 (wide vessel), down to 2.39 above Re_t = 500.

reference.csv holds the exponent of the Stokes regime and the speed ratio of the quick run,
(1 − 0.1)^4.65 = 0.61267, computed from the formulas. Richardson & Zaki derived n from the
measured rate of fall of the top of uniform suspensions; measured settling rates or batch
settling curves (height of the top against time) for a validation proper are still to be chosen
and digitised.

## Set-up
* Column 0.1 m tall, one cell wide (2 mm), 50 cells over the height (2 mm cells); all walls.
* Water from the material library, gravity 9.80665 m/s² downward.
* Mixture model, dispersed particles "Sand" of 2650 kg/m³, diameter 50 µm, Schiller–Naumann
  drag (Re_t ≈ 0.11: u_t = 2.17 mm/s, 3 % below Stokes' value), hindered settling on with the
  automatic Richardson–Zaki exponent (4.65), packing limit 0.62, starting fraction 0.1
  everywhere.
* Transient, 0.25 s time steps, 80 steps (20 s), laminar.
* Measured: the height where the fraction crosses α₀/2 = 0.05 (linear interpolation between cell
  centres, from the top down) after 20 s; the solids in the column at every step; the fraction
  and slip velocity inside the suspension.

## Results
Quick run (column of 50 cells, 20 s): u_t = 2.1745 mm/s, hindered settling velocity
1.3322 mm/s; top of the suspension at 0.07333 m against Kynch's 0.07336 m (0.03 mm, 1.5 % of a
cell); solids conserved to round-off; the fraction stays between 0 and the packing limit; a bed
forms at the floor.

## Tolerances
The test asserts: the top of the suspension within 1.5 cells of Kynch's height (the upwind
Godunov flux smears the shock over a few cells but keeps its speed), solids conserved to 1e-12
of their amount at every step (the update is conservative), 0 ≤ α ≤ packing limit + 1e-3, the
slip inside the suspension within 2 % of u_t (1 − α₀)^(n−1) (the relative velocity; the
mixture moves up as the solids move down).

## Known limitations
* Only the top of the suspension is checked. The bottom (bed) waves of a Richardson–Zaki flux
  with a packing ramp are a mix of shock and rarefaction and are not compared yet.
* The sediment is held at the packing limit by the model, not computed (no compression or
  consolidation): long-time bed heights from compressible-sediment theory are out of scope.
* A grid family (25, 50, 100 cells) for the observed order of the shock position is still to be
  added.

## How to run
`cargo xtask validate fv-mixture-batch-settling` (quick tier: the exact check, seconds), or
`cargo test -p fluidcraft-fv --profile fast --test mixture batch_settling`.

## Sources (clean-room)
* Kynch (1952), Trans. Faraday Soc. 48, 166–176 (theory of batch sedimentation).
* Richardson & Zaki (1954), Trans. Instn Chem. Engrs 32, 35–53 (hindered settling exponent).
* Schiller & Naumann (1933), Z. Ver. Dtsch. Ing. 77, 318–320 (drag correction).
* Manninen, Taivassalo & Kallio (1996), On the mixture model for multiphase flow, VTT
  Publications 288 (the algebraic slip mixture model).
* LeVeque (2002), *Finite Volume Methods for Hyperbolic Problems*, Cambridge University Press
  (Godunov flux for the non-convex batch flux).
