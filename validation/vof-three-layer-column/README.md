# Three immiscible layers at rest: water, oil and air in a closed column (exact hydrostatics) (`vof-three-layer-column`)

Status: **not validated** — a skeleton with an exact reference. The smoke test compares the
column with the exact solution and asserts it; the owner has not reviewed the case yet.

## Purpose
The first check of any method for three or more fluids: water under oil under air at rest in a
closed column must stay at rest, keep every fluid's volume, keep the fractions summing to one,
and carry the exact hydrostatic pressure of the layered density. A scheme that does not
balance the pressure gradient against gravity at the interfaces drives spurious currents
there; one that does not keep the fractions summing to one makes or loses fluid. The case
tests the more-fluids model of the VOF solver (docs/models/multiphase-vof.md): the mixture's
density from the fractions, the hydrostatic start, the gravity term without the level-surface
form, and the placement of layers that end inside a cell.

## Reference
Exact: hydrostatics of a fluid at rest, p(z) = p(z_top) + ∫_z^{z_top} ρ(z′) g dz′ with ρ the
density of the layer at z′ (any fluid mechanics text, e.g. G. K. Batchelor, *An Introduction
to Fluid Dynamics*, Cambridge University Press, 1967, sec. 1.4). No uncertainty; reference.csv
lists the exact pressure differences at the interfaces and the bottom for both set-ups.

## Set-up
* Column: a closed 2D box 0.1 m wide and 1 m high (2 × 20 cells), walls all round, gravity
  9.81 m/s² down.
* Fluids: water (998.2 kg/m³, 1.002·10⁻³ Pa·s) at the bottom, oil (850 kg/m³, 0.03 Pa·s), air
  (1.204 kg/m³, 1.813·10⁻⁵ Pa·s) on top.
* Layers on cell faces: water to 0.3 m, oil to 0.6 m. Layers cutting cells: water to 0.33 m,
  oil to 0.62 m (each interface cuts a cell).
* Start at rest with the hydrostatic pressure; 20 steps of 10 ms; laminar.
* In Studio: a tank with water and air, calm water at the water level, *More fluids* with Oil
  (a material of 850 kg/m³) starting in a layer from the water level to the oil level. The
  case-contract version of this column is the smoke test
  `three_layers_build_from_the_setup_and_stay_at_rest`.

## Results
From the smoke test (`-- --nocapture` prints them): largest speed and largest pressure error
of the cells the interfaces do not cut. Asserted: speed < 10⁻⁸ m/s, pressure error < 10⁻⁶ Pa,
Σβ − 1 < 10⁻¹⁴, volumes to 10⁻¹² m³.

## Tolerances
Round-off and the linear solvers' tolerances: the column is in exact discrete balance on cells
aligned with gravity. The cut cells are left out of the pressure comparison because a cell
the interface cuts carries the weight of exactly what it holds, not the pressure the exact
profile has at its centre.

## Known limitations
On cells tilted against gravity the gravity term is the mixture form (the level-surface term
of the free surface knows two fluids only), which drives spurious currents at interfaces that
cut cells at an angle (of order 1 m/s in the gas for still water under air); this case does not
test that. A tilted-column variant is a follow-up, together with a level-surface term for
several interfaces.

## How to run
`cargo xtask validate vof-three-layer-column` runs the quick tier:
`cargo test -p fluidcraft-fv --test vof_multiphase three_layer_column` (about a second).

## Sources (clean-room)
* G. K. Batchelor, *An Introduction to Fluid Dynamics*, Cambridge University Press, 1967.
* C. W. Hirt, B. D. Nichols, *Volume of fluid (VOF) method for the dynamics of free
  boundaries*, J. Comput. Phys. 39 (1981) 201–225.
* J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed.,
  Springer, 2020.
