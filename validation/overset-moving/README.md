# VAL-07b-B: moving overset body against whole-domain motion

A cylinder (D = 0.1) oscillates in line in fluid at rest, starting from rest:
x = A (1 − cos 2πt/T), with A = 0.05 and T = 1, so KC = π and Re = 31. The same flow is
computed two ways:

* **Overset.** A body ring out to r = 0.15 moves over a fixed uniform background
  (`MovingOverset::place` each step). The assembly is redone, the mesh moves with
  swept-volume fluxes (GCL), cells the body uncovers are filled from their neighbours, and
  the new interpolation takes over.
* **Whole-domain motion.** One body-fitted ring out to r = 1 moves rigidly with the cylinder
  (`Simple::apply(MeshUpdate::Rigid)`). This is the M2 production path (MOT-04).

The far field has zero velocity, the cylinder wall moves with the mesh (`FlowBc::MovingWall`),
and time stepping is PIMPLE with BDF2.

| Mesh | Peak F_x, overset | Peak F_x, whole domain | Difference | RMS difference |
|---|---|---|---|---|
| 24 around, 16 steps/period | 3.2381e-2 | 3.2645e-2 | −0.81 % | 2.9 % |
| 48 around, 20 steps/period | 3.1717e-2 | 3.1690e-2 | +0.08 % | 0.63 % |

The requirement is a peak within 3 %. The 48-cell force history is in
`results/overset_oscillating_cylinder.csv`.

How to run:

    cargo test --release -p fluidcraft-overset --test moving -- --nocapture          # coarse, ~50 s
    cargo run --release -p fluidcraft-overset --example oscillating_cylinder -- 48 20 2   # ~2.5 min
