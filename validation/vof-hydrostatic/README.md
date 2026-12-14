# VAL-05b: hydrostatic tank (L0)

Water at rest in a 1 m × 1 m tank (20 × 20 cells, 2D), surface at 0.5 m (on a cell face) or
0.52 m (inside a cell row), closed lid or open to the atmosphere. Fifty steps of 0.01 s.
The fluid must stay at rest (brief: spurious velocities below 1e-3 m/s), the water volume must
not change, and away from the cells cut by the surface the pressure must equal
p = ρ_air g (1 − h) + ρ_water g (h − y).

Run: `cargo test -p fluidcraft-fv --release --test vof_flow hydrostatic -- --nocapture`.
Results: VALIDATION.md, section "Free surface (VOF): two-phase flow".
