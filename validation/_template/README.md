# {{title}} (`{{id}}`)

<!-- Validation write-up in the style of a published validation manual. Keep every section. -->

## Purpose
What physics and which parts of FluidCraft this case checks, and why it matters for users.

## Reference
Full citation(s), what kind of reference (experiment / DNS / exact / manufactured /
code-to-code), quoted uncertainty, licence and provenance of the data in reference.csv
(published table, digitised figure, permission).

## Set-up
Geometry (sketch or dimensions), physical parameters (Re, ...), boundary conditions, mesh
family (cells per characteristic length, refinement ratio), numerics, time step and averaging
window. A user should be able to rebuild the case in Studio from this section alone.

## Results
Table per grid: metric, FluidCraft, reference, error, tolerance. Plots overlaid on the
reference. Observed order of convergence where there is a grid family.

## Tolerances
Why each tolerance in tolerances.toml has the value it has.

## Known limitations
What does not match and why; what would fix it.

## How to run
`cargo xtask validate {{id}}` (quick tier), `--tier full` for the published numbers.
Run time on the reference machine.

## Sources (clean-room)
Papers and public documents used to implement and set up this case.
