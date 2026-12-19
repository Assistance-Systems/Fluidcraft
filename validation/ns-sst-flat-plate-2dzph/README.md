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
| Mach 2, T_w/T∞ 1.712 | 160 × 60 | −4.7 % (4.8 %) | −7.2 % (8.1 %) | +2.8, +3.8, +3.5, +3.2 % |
| Mach 5, T_w/T∞ 2.725 | 200 × 64 | −4.8 % (4.9 %) | −4.5 % (5.7 %) | +2.7, +3.9, +3.6, +3.2 % |
| Mach 5, T_w/T∞ 5.45 | 200 × 64 | −5.2 % (5.6 %) | −7.5 % (9.2 %) | +3.0, +4.0, +3.6, +3.3 % |
| Mach 2, T_w/T∞ 1.712, first cell a quarter as high | 160 × 80 | −1.8 % (2.1 %) | −4.5 % (5.2 %) | +1.1, +1.3, +1.2, +1.2 % |

* **Reading:** with the first cell at y⁺ about 1 the model is 4.7 to 5.2 % below CFL3D's SST-Vm on all three plates,
  almost the same at every Reynolds number, Mach number and wall temperature, and the u⁺ profile is 3 to 4 % high at
  every y⁺ (u⁺ goes as c_f^−½, so 5 % less friction is 2.5 % more u⁺; the log layer keeps its shape). A change with
  the Mach number or the wall temperature would point at what is new in this solver (the variation of density and
  viscosity, the heat conduction); this offset changes with neither. It changes with the first cell: the
  pressure-based solver, which has the same wall cells (ω held at 6ν/(β₁d²)), is 4.3 % low on the Resource's
  incompressible plate at y⁺ 1, 2.2 % at 0.25 and 0.8 % at 0.05 (`fv-flat-plate-sst`), and the Mach 2 plate with a
  first cell a quarter as high comes to 1.6 to 2.1 % below CFL3D (mean −1.8 %), u⁺ 1.1 to 1.3 % high. The evidence is
  therefore that the offset is the near-wall treatment of ω at y⁺ about 1, shared with the incompressible solver, and
  not the compressible part. Against van Driest II the differences are larger than to CFL3D on the Mach 2 plate
  and the hot Mach 5 plate because the Resource's own CFL3D lies below it: 3.7, 0.8 and 3.7 % below at Re_θ 5000 on the
  three plates (Mach 2, warm, hot) and 2.0 % below, 1.2 % above and 1.6 % below at Re_θ 10 000.
* **Status: partial.** The target for `validated` is the incompressible plate's: within 3 % of CFL3D with the wall
  resolved. The fine-wall plate meets it (2.1 % worst), the three plates at y⁺ about 1, which is the first-cell height
  the automated mesh and the advisor ask of this model, do not (4.7 to 5.2 %). The way to `validated` for the
  density-based solver is the wall treatment of ω that both solvers share (a follow-up for both), not a change in
  the compressible part; the fine-wall run on the two Mach 5 plates would show whether the offset really is the same
  there.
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
