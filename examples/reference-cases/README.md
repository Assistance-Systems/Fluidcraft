# Reference projects you can open and run

These are complete **FluidCraft 0.10.0** projects: the case file, mesh, boundary data,
reports and plots are provided together. They run on the CPU through the same finite-volume
solver and command layer that Studio uses.

| Project | Open this file in Studio | Comparison |
| --- | --- | --- |
| [Plane Poiseuille flow](fv-poiseuille/README.md) | [Channel case](fv-poiseuille/case.fluidcraft.toml) | Exact parabolic velocity profile and pressure gradient; 512 cells |
| [Lid-driven cavity, Re = 100](fv-cavity-re100/README.md) | [Cavity case](fv-cavity-re100/case.fluidcraft.toml) | Ghia et al. centreline velocities; 4,096 cells |
| [Cylinder in a channel, Re = 20](fv-cylinder-2d1/README.md) | [DFG case](fv-cylinder-2d1/case.fluidcraft.toml) | DFG 2D-1 drag coefficient; 2,808 cells |

## Run in Studio

1. Keep each project's folder intact: its case file, mesh and data files belong together. The
   projects are in `examples\reference-cases\` of the Windows package, and in
   `examples/reference-cases/` of a clone of the repository. You can copy a whole project
   folder elsewhere, as all its input paths are relative to its case file. That holds after
   you save the case in Studio (**File > Save case**) too: the paths inside the folder are
   written relative to the case file.
2. Start FluidCraft Studio. Use **File > Open case** and select `case.fluidcraft.toml` in
   one of the folders above.
3. Press **Run**. No CAD import, mesh generator installation, Rust toolchain or GPU is
   needed when using a built Studio package. The supplied 2D mesh is extruded one cell deep
   with empty front and back faces.
4. Follow **Residuals**, then open the project's field scenes and plots. The run should stop
   at **Residual limit**. Reaching the iteration limit alone is not evidence of convergence.
5. Compare the named reports with `expected.csv` and the instructions in the project's
   README. The channel and cavity also include a reference profile under `tables/`, loaded
   in Studio's Tables tool. XY plots currently show the computed profile separately from
   this reference table.

These small meshes use one CPU thread to avoid parallel scheduling overhead. You can change
the thread count under the solver's numerics. Runs normally take seconds to a few minutes
after loading, depending on the CPU. Results
are written inside the project folder (`results/` or `out/`); use a writable folder.
The Windows package also includes these three folders under `examples/reference-cases/`.

## Verify from source without opening a window

From the repository root, run the actual project files and check their numerical reports:

```sh
cargo test --release -p fluidcraft-api --test reference_projects -- --nocapture --test-threads=1
```

To check just one project, add `fv_poiseuille_project`, `fv_cavity_re100_project`, or
`fv_cylinder_2d1_project` before `--`. Each test copies the project's files that
`package-files.txt` lists (the ones the Windows package ships) to a temporary folder,
opens it with `case.open`, calls `run.start` directly, waits for its saved
stopping criteria, and checks `expected.csv`. It also checks the plots and renders the field
scenes. It does not construct a separate solver setup in Rust. Failed copies are left at the
printed path for diagnosis.

For an agent, use the MCP commands `case_open` with the absolute case-file path, `case_check`,
`run_start`, `run_status` and `report_get`. `fluidcraft run` currently supports LBM cases
only; use Studio, MCP or the test command above for these finite-volume projects.

## What is supplied and what is checked

- `case.fluidcraft.toml`: the user-editable setup, including material, boundaries, solver,
  stopping criteria, reports, plots and scenes.
- `*.msh`: the fixed mesh. No geometry download is needed for these three projects.
- `inlet.csv`, where needed: the analytical inlet evaluated at the supplied mesh's face
  centres. Keep that profile paired with its mesh; a different inlet mesh needs new samples.
- `expected.csv`: `report,expected,absolute_tolerance`, in the report's SI units or a
  dimensionless coefficient. These are acceptance checks, not saved simulation outputs.
- `tables/reference.csv`, where provided: the analytical or published comparison profile.
- `README.md`: physical setup, provenance and interpretation limits.

These projects cover specific grids and quantities. They do not replace the broader
[validation suite](https://github.com/Assistance-Systems/fluidcraft/tree/main/validation).
The cylinder's lift is under-resolved on this coarse mesh, and its nearest-cell pressure
probes differ from the gradient-extrapolated benchmark measurement; neither is claimed to
meet the drag tolerance. The cavity's point reports also use nearest-cell sampling, while
the original solver validation reconstructs the full centreline profile.

The other reference examples in the Windows package are presently standalone benchmark
programs. Converting them to openable projects is future work; they are not listed above as
complete Studio setups.
