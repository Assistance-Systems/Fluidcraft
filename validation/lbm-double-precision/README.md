# Double precision lattice Boltzmann (`lbm-double-precision`)

## Purpose
The lattice Boltzmann solver can store and compute its populations in double precision
(64-bit, about 16 digits) instead of single precision (32-bit, about 7 digits). Single stays
the automatic choice: the populations are stored shifted (as their difference from the rest
state), which keeps single precision round-off far below the grid's own error in ordinary
runs. Double is for long runs, tight convergence and tiny changes of large values. This case
checks that double precision computes the same flow as single precision, and that what it
removes is round-off.

## Reference
Code-to-code against the same runs in single precision, plus two exact properties: the
lattice Boltzmann equation conserves mass exactly, and a checkpoint restores the state
exactly. The collision kernels (TRT on D3Q19, cumulant on D3Q27), the boundary conditions and
the coupling between refinement levels are one source compiled for both float types; the
level coupling (ghost layer, restriction, regrid fill) computes in f64 in both precisions.

## Set-up and results
All in `tests/precision.rs`, measured 2026-11-29. On the CPU:

| Check | Single | Double |
|---|---|---|
| Channel flow 16 cells high, u_max 0.02, 3000 steps: L2 error against the parabola | 8.1006e-3 | 8.1009e-3 |
| Cumulant collision, same channel, 500 steps | 2.643e-2 | 2.643e-2 |
| Taylor-Green vortex 32 × 32 periodic, u0 0.05, 4000 steps: relative mass drift | 7.0e-10 | 0 |
| Sphere in two refinement levels, three regrids, 120 steps: velocity difference | – | 1.1e-6 of U |
| Same: drag difference | – | 3.1e-6 relative |
| Checkpoint saved in double, loaded in double | – | bit for bit |

The channel's error against the parabola is the velocity inlet and pressure outlet, not
round-off, so both precisions give it. Sphere at Re = 100 in the wind tunnel with dynamic
refinement (`examples/tunnel_refine_check 16 2 2 2`, `DYN=vorticity WAKE=0`, with and without
`DOUBLE=1`): C_D = 1.2741 in both precisions, measured 2026-12-25.

On the GPU (`gpu::` tests, a GPU with 64-bit floats in shaders; here lavapipe), double
precision gives the CPU's double precision flow to double round-off, where single precision
on the GPU is 6e-7 off:

| Check | GPU double against CPU double |
|---|---|
| Channel, TRT, 300 steps | 6.9e-16 of u_max |
| Channel, cumulant, 300 steps | 2.7e-14 of u_max |
| Sphere in two refinement levels, two regrids, 70 steps, every level, TRT | 1.3e-15 to 2.1e-15 of U |
| The same with cumulants | 7.4e-15 to 8.5e-15 of U |

## Cost
Double precision needs 8 instead of 4 bytes per population, so 312 instead of 160 bytes per
cell for D3Q19 (440 instead of 224 for D3Q27). On the CPU it ran 30 against 40 MLUPS
(`examples/bench 64`, 4 cores). On a GPU the cost depends on its 64-bit units: gaming GPUs
(GeForce, Radeon) have few, so double can be several times slower there; `bench_gpu` prints
the double precision throughput next to single. A GPU without 64-bit floats in shaders (Apple
Metal) runs single precision, and the case shows a warning with a fix that runs on the CPU.

## Tolerances
See `tolerances.toml`: single against double within 1e-5 (channel L2 error), 1e-4 of U
(velocity) and 1e-3 (drag); mass drift in double below 1e-12.
