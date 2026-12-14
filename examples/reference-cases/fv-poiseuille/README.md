# Plane Poiseuille flow

Open `case.fluidcraft.toml` in FluidCraft Studio and select Run. The project includes a 32 × 16 quadrilateral mesh of a 2 m × 1 m channel that FluidCraft extrudes by 0.1 m. Results go in `results/` alongside the case.

The fluid has density 1 kg/m³ and dynamic viscosity 0.1 Pa·s. The inlet CSV supplies the analytical velocity at each inlet face centre with a peak of 1 m/s. The two channel walls are stationary and no-slip. The outlet is at 0 Pa gauge pressure.

Compare the **Centreline velocity** plot at x = 1 m with `Ux = 4y(1 − y)` in m/s, with y in metres. **Centreline pressure** spans x = 0.5–1.5 m, where the analytical pressure gradient is −0.8 Pa/m. The upstream and downstream pressure probes are 1 m apart, with an expected pressure drop of 0.8 Pa. The discrete mesh and the pressure condition at the inlet cause small deviations from the analytical values.

The setup follows the structured-hex Poiseuille case in [the solver validation](https://github.com/Assistance-Systems/fluidcraft/blob/main/fv/tests/simple.rs).

The analytical profile is also included as the **Analytical profile** table. The `expected.csv` file lists the point-report acceptance values and absolute tolerances.

Point reports sample the nearest cell. The pressure probes sit at cell centres. The direct solver check compares the velocity across all cells and fits the pressure gradient across the middle half of the channel.

The supplied project was checked through the Studio/API path on Linux with FluidCraft 0.10.0: centreline Ux = 0.994197 m/s and pressure drop = 0.795167 Pa. Both are within 1% of the exact values. The exact solution is described, for example, in White, *Viscous Fluid Flow*, 3rd edition, section 3-3.
