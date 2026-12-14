# Shear-driven film at a sharp edge: film separation against Friedrich et al. (2008) (`film-edge-separation`)

## Purpose
A film that the gas drives along a wall to a sharp edge either turns round the edge and runs on,
or tears off it as droplets: the film separates. Where it separates decides where liquid ends up
in an engine port, an air intake or a heat exchanger. The case checks a film at a sharp edge
against the measurements of Friedrich et al. (2008).

**Status: not run yet, and the physics is missing.** FluidCraft's film has no separation model:
it follows the walls round any edge. The full case will show that gap against the measurements
until a separation criterion (Friedrich et al.'s force ratio) is added. Until then the quick run
checks what the case rests on: a film driven over a sharp, convex edge runs round it onto the
face below and down it without losing liquid.

## Reference
* Friedrich, M.A., Lan, H., Wegener, J.L., Drallmeier, J.A. and Armaly, B.F. (2008). A
  separation criterion with experimental validation for shear-driven films in separated flows.
  Journal of Fluids Engineering 130(5), 051301. Experiment: water films driven by air along a
  horizontal plate to a sharp edge (a sudden expansion), the separated share of the film's mass
  measured against a force ratio of the film's inertia to the surface tension and gravity that
  hold it to the wall; separation starts where that ratio passes about one. Kind of reference:
  experiment and an empirical criterion.

Data: the separated share against the force ratio in the paper's figures, to be digitised with
their numbers recorded in reference.csv. The channel, film flow rates and air speeds are taken
from the paper when the case is set up; none are assumed here.

**What to compare:** the separated share of the film's mass and the onset of separation.

## Set-up (planned)
* Geometry: the paper's channel over the step, 2D; the plate, the step's face and the floor
  behind it with *Liquid film* ticked; *Liquid fed into the film here* at the boundary upstream
  of the plate.
* Physics: air, RANS (the paper's air speeds are turbulent); water film; transient, so the film
  follows the flow.
* Measure: the film's mass flow onto the step's face against what was fed; with a separation
  model, the separated share.

## The quick run: a film turns round a sharp edge
`a_film_runs_round_a_sharp_edge_without_separating` (fv/tests/film.rs): a 2D channel over a
backward-facing step on cells of 1 cm (1 cm deep): the plate at y = 2 cm up to its edge at
x = 10 cm, the step's face below it, the floor behind it at y = 0 to the outlet at x = 30 cm,
the roof at 6 cm. Air at 5 m/s, laminar, gravity down; a water film 0.2 mm thick on the plate at
the start; the plate, the step's face and the floor are film walls. After ten time steps of
0.05 s the film has run over the edge onto the step's face, the plate holds less than at the
start, and the liquid on the walls plus what left at the film's open edges is what was there, to
round-off.

## Results
| Run | Metric | FluidCraft | Reference |
|---|---|---|---|
| quick (2D step, 1 cm cells) | film over the edge, budget | on the step's face; closes to 10⁻¹² | qualitative |
| full | separated share against the force ratio | not run (no separation model) | Friedrich et al. (2008), to be digitised |

## Tolerances
Quick run: qualitative checks and the budget to round-off (see tolerances.toml). Full case
(planned): to be set once a separation model exists and the reference is digitised.

## Known limitations
No film separation: the film turns round any edge, so the separated share is zero. No
stripping of the film by the gas, no surface tension in the film. The film does not act on the
gas.

## How to run
`cargo xtask validate film-edge-separation` (quick tier: the quick run above, under a second), or
`cargo test -p fluidcraft-fv --test film a_film_runs_round_a_sharp_edge_without_separating`.

## Sources (clean-room)
Friedrich et al. (2008) as above; the film model of Oron, Davis & Bankoff (1997), Rev. Mod.
Phys. 69, 931–980, on the finite-area mesh of Tuković & Jasak (2012), Computers & Fluids 55,
70–84. No code of other CFD programs was used.
