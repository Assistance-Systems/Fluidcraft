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
| 32 (overset 4576, whole domain 864 cells) | −0.45 % | 3.90 % | 2.17 % | 0.84 % |
| 64 (overset 6673, whole domain 2176 cells) | **+8.2 %** | **5.38 %** | 1.75 % | 0.60 % |

The tolerances are a peak within 6 %, an RMS difference within 4 %, speed within 2.5 % of V0 and
position within 1 % of the fall. 32 around, the test, meets all four. 64 around misses the peak
and the RMS difference: just after contact, at 10.5 ms, the overset force spikes to 176 N/m,
where the whole-domain force peaks at 162 N/m. With first-order time steps (Euler) 64 around
gives +4.8 % and 2.46 %, as before the second-order steps (BDF2) became the default; why the
overset run agrees less with BDF2 is not found yet. The slamming force is noisy in both runs, so
the peak is the weakest measure. The speed, the force's integral, agrees within 2.2 % of V0.

The preflight warns that only 2.2 cells lie between the hand-overs at the waterline (2.8 cells
at 64 around), where 4 are wanted. A finer background did not bring the two runs closer.

The 64-cell histories are in `results/overset_cylinder_drop.csv`.

This case found a bug that made a cell moving vertically through the surface carry a stale
pressure into the hand-over. It is described in VALIDATION.md, "Free fall into water".

How to run:

    cargo test --release -p fluidcraft-overset --test drop -- --nocapture             # 32 around, ~30 s
    cargo run --release -p fluidcraft-overset --example cylinder_drop -- 64 0.1 > drop64.csv   # ~2 min
