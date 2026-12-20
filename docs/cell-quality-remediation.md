# Local cell quality remediation

This experimental option changes the reconstruction of velocity for momentum convection in the pressure-based SIMPLEC solver. It is off by default. Add the flag under the existing numerics table in a case file.

```toml
[solver.numerics]
cell_quality_remediation = true
```

To return to the original schemes, remove the flag or set it to `false`. In Rust set `Simple::cell_quality_remediation` before creating the GPU solver. Use `prepare_cell_quality()` to inspect the map and `try_iterate()` for a fallible step.

## Intervention

The solver reports the counts for each trigger and each treatment. Trigger counts overlap. Each cell gets one treatment, visible in `CellQuality::treatment` in cell order. The mask depends on geometry. Point motion and remeshing invalidate it.

| Cells | Convective velocity gradient |
| --- | --- |
| Core | Zero extrapolation in the upwind reconstruction |
| First ring of face neighbours | Barth–Jespersen limited gradient |
| Second ring | Half original, half limited gradient |
| Remaining cells | Original gradient |

The core contains cells marked by the existing roughness check (over 70° with the existing wall exemption), cells on either side of an internal face above 0.5 skewness, and the smaller cell of a volume ratio at or below 0.01. Growth follows internal faces only. During forced limiting the two outer groups also use the full limiter. On a mesh without any trigger, the original operator runs.

The shared face flux still contributes with opposite signs to the two cells. The pressure equation, wall values, viscous gradients, turbulence equations and their existing limiters are unchanged. Pure central and pure upwind schemes ignore the convective gradient. A hybrid scheme retains its central part. This mode does not apply to VOF, Eulerian multiphase, FSI, density-based solvers or rotational periodic faces.

Repair nonpositive volumes, nonpositive face projections and nonfinite geometry before solving. The check rejects these cases. It does not alter the mesh. A large core or many marked wall cells may add diffusion and change shear, pressure loss or drag. Compare the same mesh with the flag off and on. If accuracy or stability deteriorates, restore the original settings and improve the mesh.

## WSL checks

Use a separate checkout in the Linux filesystem. Run one command at a time, with other reference jobs stopped.

```bash
bash scripts/test-cell-quality.sh
bash scripts/test-cell-quality.sh --sphere
bash scripts/test-cell-quality.sh --gpu --sphere
```

The default runs CPU unit tests, a clean-channel control and checks for motion, skewness, volume jumps and an invalid boundary. The optional sphere test runs both configurations through 40 steps beyond the usual robust start on the 17.1 m/s SST case, checks matching geometry, velocity and pressure bounds, and prints drag, absolute cell flux imbalances and solver time. These are fixed-work measurements. Compare time to the same convergence separately before making performance claims.

The GPU option requires a hardware adapter. The GPU sphere also requires shader f64. A missing adapter or CPU fallback fails the requested hardware check. CPU/GPU parity uses the same selected cell in a channel, with forced limiting on and off. The script checks for other CFD processes in the visible Linux system and, when available, via Windows tasklist. It cannot guarantee exclusive use of hardware. It defaults to two build jobs and two Rayon threads, configurable through `CQR_JOBS` and `CQR_THREADS`. Logs go to a new temporary directory printed at startup.

## Background

* Simcenter STAR-CCM+ User Guide, Cell Quality Remediation (2023), for local treatment of cells and neighbours.
* [Ansys Fluent User’s Guide §37.23.5](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/flu_ug/flu_ug_sec_solve_conv_stab.html), for local changes of numerical order and mesh repair.
* [OpenFOAM v13 User Guide §4.5.4](https://doc.cfd.direct/openfoam/user-guide-v13/fvschemes), for non-orthogonal flux corrections. These remain separate from this feature.
