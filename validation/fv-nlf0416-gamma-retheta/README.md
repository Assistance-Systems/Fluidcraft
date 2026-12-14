# k-ω SST with the γ-Re_θ transition model on the NLF(1)-0416 airfoil (`fv-nlf0416-gamma-retheta`)

Status: **not validated; a skeleton.** The case does not run yet: it needs an airfoil grid
family in the harness. The quick tier runs the γ-Re_θ model's smoke test from a case.

## Purpose

Natural transition on an airfoil with the four-equation γ-Re_θ model of Langtry & Menter
(2009) (`k_omega_sst_gamma_re_theta`; docs/models/gamma-re-theta-transition.md): where the
laminar boundary layers on the two surfaces turn turbulent as the angle of attack changes, and
what that does to drag and lift. The NLF(1)-0416 is a natural-laminar-flow airfoil for general
aviation, designed for long runs of laminar flow; its low-drag range (the "drag bucket") comes
from those runs and ends where transition moves forward on one surface, so a fully turbulent
model overpredicts its drag there. It tests the onset correlation in a pressure gradient (the
λ_θ function), the transition length, and separation-induced transition if a laminar
separation bubble forms ahead of the turbulent flow. After the T3A and T3B flat plates
(`fv-t3a-gamma-retheta`, `fv-t3b-gamma-retheta`) it is the model's first case with curvature
and a pressure gradient that changes sign.

## Reference

* **Experiment:** Somers, D. M. (1981), "Design and experimental results for a
  natural-laminar-flow airfoil for general aviation applications", NASA Technical Paper 1861,
  NASA Langley Research Center (measured in the Langley Low-Turbulence Pressure Tunnel). Public
  (work of the US Government), from the NASA Technical Reports Server (19810015487).
* **Conditions:** case 2 of the 1st AIAA Transition Modeling and Prediction Workshop,
  "Description of test cases", rev. 1.2, 13 February 2020 (NASA Langley,
  transitionmodeling.larc.nasa.gov): M = 0.1, Re = 4 million per chord, free-stream turbulence
  intensity 0.15 % (or N_crit = 7.2 for e^N methods); a grid study at α = 0° and 5° (case 2A)
  and an angle sweep from −4° to 8° in steps of 2° (cases 2B and 2C). Quantities: lift, drag
  and pitching-moment coefficients, surface pressure and skin-friction distributions,
  transition locations.
* **Provenance:** nothing is in `reference.csv` yet. The lift, drag and moment against the angle
  of attack, the transition locations on both surfaces and the pressure distributions at 0°
  and 5° are still to be digitised from NASA TP-1861, each row with its table or figure.

## Set-up (planned)

* The NLF(1)-0416 (geometry: NASA TP-1861), chord 1, Re = 4 million per chord, M = 0.1
  run incompressible; α = −4° to 8°.
* Grids: a family of three C-grids (first cell at y⁺ below 1 everywhere, enough cells along the
  surfaces to resolve the transition region and a laminar separation bubble, the far field at
  about 100 chords), one cell thick with empty sides (2D).
* Physics: steady, k-ω SST with γ-Re_θ, low-y⁺ wall treatment. The inlet's turbulence intensity
  and eddy-viscosity ratio chosen so that 0.15 % reaches the leading edge after SST's
  free-stream decay (the advisor's `bp.boundary.transition_inlet_decay` checks the decay; the
  workshop leaves the viscosity ratio to each model's best practice).
* Results to read: the transition location on each surface (where the intermittency or the
  skin friction rises), C_l, C_d and C_m against α, C_p and C_f along the chord.

## Results

None yet.

## Tolerances

None yet (`tolerances.toml` lists the planned checks: transition locations within 0.05 chord,
lift within 3 %, drag within 10 %, the drag bucket's edges, grid convergence of the transition
locations).

## Known limitations

* No airfoil grid family in the harness; FluidCraft's automated mesh would need prism layers at
  y⁺ below 1 and a fine streamwise spacing along both surfaces.
* The model's onset correlation depends on the local turbulence intensity, so the free-stream
  decay between the inlet and the airfoil matters as much as the inlet values.

## How to run

`cargo xtask validate fv-nlf0416-gamma-retheta` runs the quick tier: the smoke test
`the_gamma_re_theta_model_runs_from_a_case` in `fv/tests/models_from_a_case.rs` (the model
built from a case on a tiny channel; under a second):
`cargo test --profile fast -p fluidcraft-fv --test models_from_a_case gamma`.

## Sources (clean-room)

* Langtry, R. B. and Menter, F. R. (2009), "Correlation-based transition modeling for
  unstructured parallelized computational fluid dynamics codes", AIAA Journal 47(12),
  2894–2906.
* Somers (1981), NASA TP-1861, above.
* 1st AIAA Transition Modeling and Prediction Workshop, description of test cases (2020),
  above.
