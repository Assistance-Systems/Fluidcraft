# overset-vs-wdm-drop: free fall into water, overset against whole-domain motion

This case checks that a moving overset body mesh (MOT-06) gives the same physics as moving
the whole mesh with the body (MOT-04). Here the body is free and falls into water.

A 2D cylinder (D = 0.1 m, half the density of water) starts at 1 m/s, a fifth of its radius
above calm water, and falls in under gravity. Its heave comes from the fluid force: a 6-DOF
body with heave only, coupled implicitly through `step_coupled`. The case is computed twice:

* **Overset.** A body ring out to r = 0.2 moves over a fixed uniform box of half width 0.6,
  whose cells match the ring's outer cells. A free-surface band of ±2R is set for the
  waterline checks.
* **Whole-domain motion.** One ring out to r = 0.6 moves rigidly with the body.

Both rings have the same wall cell and grow by 10 % per layer. The far field is a hydrostatic
outlet at the calm level.

The force is compared from t = 5 ms on. Contact is at 10 ms. The start itself (body at V0,
fluid at rest) gives each mesh its own short spike in air.

| Cells around | Peak F_y | RMS difference / peak | Speed / V0 | Position / fall |
|---|---|---|---|---|
| 32 (overset 4576, whole domain 864 cells) | −5.2 % | 1.63 % | 0.23 % | 0.15 % |
| 48 (overset 5268, whole domain 1488 cells) | +2.6 % | 1.03 % | 0.14 % | 0.06 % |
| 64 (overset 6673, whole domain 2176 cells) | +0.2 % | 1.36 % | 0.27 % | 0.04 % |

The tolerances are a peak within 6 %, an RMS difference within 2.5 %, speed within 0.5 % of V0 and
position within 0.3 % of the fall. All three meshes meet them. The slamming force is noisy in both
runs, so the peak is the weakest measure.

Up to 0.13.0 the two runs were further apart: 3.9 % in RMS, 2.2 % in speed and 0.8 % in position with 32
cells around, and with 64 a peak 8 % too high. The force on a body whose speed changes was wrong on
overset meshes, and by both ways of motion it jumped when the time step changed its length. See
VALIDATION.md, "Moving overset body with a free surface", and the test `overset/tests/body_force.rs`.

The preflight warns that only 2.2 cells lie between the hand-overs at the waterline (2.8 cells
at 64 around), where 4 are wanted.

The 64-cell histories are in `results/overset_cylinder_drop.csv`.

This case also found a bug that made a cell moving vertically through the surface carry a stale
pressure into the hand-over. It is described in VALIDATION.md, "Free fall into water".

How to run:

    cargo test --release -p fluidcraft-overset --test drop -- --nocapture             # 32 around, ~1 min
    cargo run --release -p fluidcraft-overset --example cylinder_drop -- 64 0.1 > drop64.csv   # ~3 min
