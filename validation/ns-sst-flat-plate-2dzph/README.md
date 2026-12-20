# k-ω SST on the supersonic flat plates of NASA TMR 2DZPH (`ns-sst-flat-plate-2dzph`)

Full write-up: [VALIDATION.md, compressible k-ω SST on supersonic flat plates](../../VALIDATION.md#compressible-k-ω-sst-supersonic-flat-plates-nasa-tmr-2dzph).

* **Purpose:** the turbulent boundary layer of the density-based solver's k-ω SST where the density and the viscosity
  change across the layer: skin friction and the velocity profile of a fully turbulent plate at Mach 2 and Mach 5 with
  hot and cool walls. It is the benchmark of model 1, as the incompressible plate (`fv-flat-plate-sst`) is for the
  pressure-based solver.
* **Reference:** the NASA Turbulence Modeling Resource's case 2DZPH (zero-pressure-gradient flat plate at high Mach
  number, [page](https://tmbwg.github.io/turbmodels/ZPGflatplateSS_val.html)): air at 300 K, 15 million per metre,
  c_f = τ_w / (½ρ∞U∞²) against Re_θ from 4000 to 13 000. Two references, both the Resource's own files
  ([reference.csv](reference.csv)): **van Driest II** (the compressible-flow correlation, which the model should
  follow within the scatter of turbulence models, a few per cent) and the results of the Resource's **CFL3D with
  SST-Vm** on its finest grid (the same model with the vorticity in its production; the files say `sstv`), c_f at seven
  stations and u⁺ = u/u_τ against y⁺ at Re_θ about 10 000. The test computes van Driest II from its formula and checks
  it against the Resource's file to 10⁻⁶ (quick tier).
* **Set-up:** three plates, a slip floor 0.05 m ahead of the leading edge, isothermal wall at the Resource's wall
  temperature, free stream with the Resource's k and ω at the inlet and the top, supersonic outflow, HLLC with the HLLE
  switch, Venkatakrishnan limiter, local time steps at Courant 0.8 until the friction changes by less than 2·10⁻⁴ per
  2000 iterations. The first cell is at y⁺ about 1 from Re_θ = 2000 on (0.9 to 1.2), the layer is 40 to 60 cells; the fourth run has a first cell a quarter as high (y⁺ 0.23 to 0.28, 80 rows).
  `fv/tests/compressible_sst_plate.rs`, all heavy runs `#[ignore]`d (four to nine minutes each on four cores).

| Plate | Cells | c_f against CFL3D, mean (worst) | against van Driest II, mean (worst) | u⁺ at y⁺ 10, 30, 100, 300 against CFL3D |
|---|---|---|---|---|
| Mach 2, T_w/T∞ 1.712 | 160 × 60 | +0.3 % (0.7 %) | −2.4 % (3.0 %) | −0.9, −0.6, −0.4, −0.2 % |
| Mach 5, T_w/T∞ 2.725 | 200 × 64 | −0.2 % (0.4 %) | +0.1 % (1.1 %) | −0.4, −0.1, +0.1, +0.3 % |
| Mach 5, T_w/T∞ 5.45 | 200 × 64 | −0.1 % (0.5 %) | −2.6 % (4.3 %) | −0.7, −0.2, 0.0, +0.2 % |
| Mach 2, T_w/T∞ 1.712, first cell a quarter as high | 160 × 80 | +0.3 % (0.7 %) | −2.4 % (3.0 %) | −0.5, −0.6, −0.4, −0.2 % |

* **Reading:** the skin friction is within 0.7 % of CFL3D's SST-Vm at every station of every plate, the same at every Reynolds
  number between Re_θ 5000 and 12 000, at Mach 2 and 5 and at wall temperatures from 1.7 to 5.5 times that of the free
  stream, and it does not depend on the height of the first cell: the Mach 2 plate with the first cell at y⁺ about 1 and
  with one a quarter as high give the same friction (+0.7 % at Re_θ 5000 on both, −0.2 % and −0.05 % at 12 000). The u⁺ profile
  is within 1 % of CFL3D's at every y⁺ from 10 to 300. **It was not like this before 2026-12-19:** with the first cell at
  y⁺ about 1 the friction was 4.7 to 5.2 % below CFL3D on all three plates (the Mach 2 plate with the finer wall 1.8 %) and
  u⁺ 3 to 4 % high. The offset changed with neither the Mach number nor the wall temperature but with the first cell,
  as in the pressure-based solver on the incompressible plate (`fv-flat-plate-sst`, 4.3 % low at y⁺ 1), so it was not the
  compressible part of the solver. It was the near-wall ω of both solvers: the source terms of ω (production and
  destruction) were taken at the cell centre, where in the viscous sublayer ω ∝ 1/y² falls so fast that the destruction
  at the centre of the second cell is only two thirds of the cell's mean, and the solution made up for it with an ω
  20 to 30 % too high in the buffer layer, an eddy viscosity too low and a skin friction 4 to 5 % too low. Both SST
  solvers now take the mean of the two sources over the cell for the profile of ω around it (VALIDATION.md, the k-ω SST
  flat plate). Against van Driest II the differences are larger than to CFL3D on the Mach 2 plate and the hot Mach 5 plate
  because the Resource's own CFL3D lies below the correlation there: 3.7, 0.8 and 3.7 % below at Re_θ 5000 on the three
  plates (Mach 2, warm, hot) and 2.0 % below, 1.2 % above and 1.6 % below at Re_θ 10 000.
* **Status: validated** (partial before 2026-12-19). The target is the incompressible plate's: within 3 % of CFL3D with the
  wall resolved. All four plates meet it (0.7 % worst), at the first-cell height the automated mesh and the advisor ask of
  this model (y⁺ about 1) and at a quarter of it. The fine wall on the Mach 5 plates, the cold Mach 5 plate
  (T_w/T∞ 1.09) and the transonic bump are not run.
* **Limits of this check:** the plates are fully turbulent from the leading edge (the model has no transition); the
  Resource's cold plate (T_w/T∞ 1.09 at Mach 5) and the transonic bump (Bachalo–Johnson) are not run; the CFL3D
  u⁺ is read at its own station (Re_θ about 10 350 at Mach 2 and 12 050 at Mach 5) where the solver's profile is taken
  at Re_θ = 10 000, which moves the log layer by less than half a per cent; one grid per plate, no grid-convergence
  study of the streamwise direction (the friction at y⁺ about 1 did not depend on the streamwise cells in the trial runs).
* **On the GPU:** the Mach 2 plate also runs on the device (`the_plate_at_mach_2_on_the_gpu_is_the_plate_of_the_cpu` in
  `fv/tests/compressible_sst_plate.rs`, ignored like the plates: `cargo test --release -p fluidcraft-fv --features gpu --test
  compressible_sst_plate the_plate_at_mach_2_on_the_gpu -- --ignored --nocapture`, `PLATE_MAX_ITERATIONS` cuts it short) and is
  compared with the CPU's run of the same iterations. After 20 000 iterations on an RTX 4070 Ti (64-bit numbers) c_f differs by
  1.8e-13, Re_θ by 1.2e-12 and y⁺ by 8.8e-14, the residual is down 6.7 orders, and the device's plate meets the CPU test's limits
  against CFL3D and van Driest II (c_f 4.7 % below CFL3D, worst 4.8 %; u⁺ 2.8 to 3.8 % high). The run takes 51 s on the card
  (2.6 ms an iteration) and about 138 s on the best CPU setting (4 threads, 6.9 ms an iteration).
* **Tolerances:** tolerances.toml (the tests assert them).

`cargo xtask validate ns-sst-flat-plate-2dzph` runs the quick check (van Driest's formula against the file);
`--tier standard` the three plates (about 15 minutes), `--tier full` the fine-wall plate as well (about 9 minutes more).
