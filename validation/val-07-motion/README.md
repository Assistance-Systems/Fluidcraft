# VAL-07 part 1: rigid-body motion without flow

Verifies the 6-DOF integrator (WP-MOT-02) and the implicit coupling loop (WP-MOT-03) against
exact solutions, before any flow solver is involved. Part 2 (whole-domain motion vs overset)
follows with stream S2c.

| Sub-case | What it checks | Reference | Tolerance |
|---|---|---|---|
| `free_fall` | Translation, gravity, time stepping | z = z₀ − ½gt², exact | 1e-9 m (round-off) |
| `heave_decay` | Loads that depend on the motion, passed through the Aitken-relaxed implicit coupling | Damped oscillator z(t) = z₀e^(−ζωₙt)(cos ω_d t + ζ/√(1−ζ²) sin ω_d t) | 2e-4 m at Δt = 5 ms, order ≥ 1.8 |
| `torque_free` | Rotation, quaternions, Euler's equations near the unstable intermediate axis | Kinetic energy and angular momentum are conserved | 1e-4 relative after 2 s |

Run with `cargo test -p fluidcraft-motion --test val07`. The test reads `reference.csv` and
`tolerances.toml` from this folder and prints the measured errors.

Sources: Newmark (1959) *A method of computation for structural dynamics*; Goldstein,
*Classical Mechanics* ch. 5 (Euler's equations); any vibration textbook for the damped
oscillator.

## Results (2026-11-28)

| Sub-case | Measured | Verdict |
|---|---|---|
| `free_fall` | max z error 1.4e-14 m, vz error 3.9e-14 m/s over 2 s | pass (round-off) |
| `heave_decay` | max z error 3.1e-4 / 7.7e-5 / 1.9e-5 m at Δt = 20 / 10 / 5 ms, observed order 2.00 | pass |
| `torque_free` | energy change 3.9e-10, angular momentum change 1.0e-8 after 2 s | pass |
