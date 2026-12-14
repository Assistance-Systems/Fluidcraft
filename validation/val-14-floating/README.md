# VAL-14: mass check and floating equilibrium

Before an expensive drop run, FluidCraft checks that the mass, the CG and the hull agree:

- Where does the boat float (draft, trim, heel)?
- Is it stable upright (GM > 0)?
- Does it right itself from any heel (GZ > 0 from 0° to 180°)?
- Does this match the boat's hydrostatic data?

Any mismatch beyond the tolerance stops the run, with a plain-language reason. This folder
holds the hydrostatic reference: a box barge, where the answers are exact.

| Check | Reference | Tolerance |
|---|---|---|
| Draft | T = m/(ρLB) | 1e-9 m |
| GZ at 2°, 5° and 10° heel | Wall-sided formula GZ = sin φ (GM + ½BM tan²φ) | 1e-6 m |
| GM | T/2 + B²/(12T) − KG | 1e-6 m |
| Trim with the CG 0.05 m forward | tan θ = x_G/GM_L | 0.1 % |
| Blocking rules | The boat sinks, is unstable upright, is not self-righting (a wide raft), or its draft disagrees with the booklet | Rule fires |

## Results (2026-11-28)

All checks pass (`cargo test -p fluidcraft-motion --test val14`):

| Check | Measured |
|---|---|
| Draft 0.487805 m | error 2.2e-13 m |
| GZ at 2°, 5°, 10° | errors ≤ 4.7e-13 m |
| GM 0.327236 m | error 5.3e-9 m |
| Trim 0.2708° | relative error 1.2e-5 |
| Self-righting barge, non-self-righting raft, sinking, unstable, draft mismatch | all rules fire as expected |

## Still open

The CFD part of VAL-14 is not done yet. In that case the boat settles in the VOF solver with
6-DOF and must reach the same draft, trim and heel. It is added when the VOF solver and the
motion coupling are joined.

Sources: Rawson & Tupper, *Basic Ship Theory*, ch. 3–4; Biran & López-Pulido, *Ship
Hydrostatics and Stability*, ch. 2–5.
