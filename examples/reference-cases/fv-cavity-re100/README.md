# Lid-driven cavity at Re = 100

Open `case.fluidcraft.toml` in FluidCraft Studio and select Run. The project includes a 64 × 64 quadrilateral mesh of a 1 m square cavity that FluidCraft extrudes by 0.1 m. Results go in `results/` alongside the case.

The lid moves in +X at 1 m/s. The other three walls are stationary and no-slip. The fluid has density 1 kg/m³ and dynamic viscosity 0.01 Pa·s, so the Reynolds number based on lid speed and cavity width is 100.

Compare the **Centreline velocity** plot of Ux at x = 0.5 m with the Re = 100 values in Table I of Ghia, Ghia & Shin (1982), *Journal of Computational Physics* 48, 387–411, as reproduced in [the solver validation](https://github.com/Assistance-Systems/fluidcraft/blob/main/fv/tests/simple.rs). The two point probes give Ux at y = 0.5 m and 0.8516 m. The respective reference velocities are −0.20581 m/s and 0.23151 m/s.

The full vertical centreline reference profile is included as the **Ghia et al. Re 100** table. The `expected.csv` file lists the point-report acceptance values and absolute tolerances.

Point reports sample the nearest cell. Their absolute tolerance is 0.01 m/s. The direct solver check reconstructs velocity at the reference points before comparing it with the benchmark.

The supplied project was checked through the Studio/API path on Linux with FluidCraft 0.10.0: cavity-centre Ux = −0.207307 m/s and upper-centreline Ux = 0.231095 m/s. This two-point check supplements the original full-profile solver validation.
