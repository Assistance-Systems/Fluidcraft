# FluidCraft against OpenFOAM on three classic cases

_Measured 2026-12-20. FluidCraft and OpenFOAM are both free; this page says where each is faster and where FluidCraft still loses._

OpenFOAM ESI v2412 was installed as a ready-made binary (apt) and used as a black box: its source code was never read and none of its tutorials were copied. Case files were written from general knowledge of the format. FluidCraft is main before (cb90282) and after (054a0fa, PR #76) the performance fixes found by this benchmark. Machine: i9-13900F (8 P + 16 E cores), RTX 4070 Ti, WSL2 Ubuntu 24.04. Solver wall time only, low priority.

## Wall time (FluidCraft = 1 thread, OpenFOAM = 1 and 8 processes)

| Case | Cells | OpenFOAM 1 / 8 proc | FluidCraft before | FluidCraft after | After / OpenFOAM 1 core |
|---|---|---|---|---|---|
| Lid cavity Re=1000, 64x64 (1e-8) | 4 096 | 5.3 s / 4.0 s | 8.0 s | 3.9 s | 0.7 |
| Lid cavity Re=1000, 128x128 (1e-8) | 16 384 | 23.9 s / 9.6 s | 151 s | 43 s | 1.8 |
| Backward step Re=400, coarse | 18 720 | 24.5 s / 9.7 s | 137 s | 23.3 s | 0.95 |
| Backward step Re=400, fine | 74 880 | 211 s / 56 s | 2587 s | 295 s | 1.4 |
| DFG 2D-2 cylinder Re=100, 8 s physical | FC 20 648 / OF 18 180 | 472 s / 286 s | 2439 s | 1084 s | 2.3 |
| DFG 2D-2, finer OpenFOAM mesh | OF 72 720 | 6695 s / 1768 s | not run | not run | - |

## Accuracy

| Case | FluidCraft | OpenFOAM | Reference |
|---|---|---|---|
| Cavity 64, max error u / v vs Ghia 1982 | 0.0158 / 0.0138 | 0.0186 / 0.0211 | Ghia et al. 1982 |
| Cavity 128, max error u / v | 0.0045 / 0.0137 | 0.0031 / 0.0126 | |
| Step x_r/h coarse / fine | 8.145 / 8.217 | 8.238 / 8.241 | no independent 2D value found (the experiment, about 12, is 3D-affected) |
| DFG Cd_max | 3.230 | 3.264 (18k), 3.242 (73k) | 3.22-3.24 |
| DFG Cl_max | 0.985 | 1.114 (18k), 1.038 (73k) | 0.99-1.01 |
| DFG Strouhal | 0.3007 | 0.2971 (18k), 0.3003 (73k) | 0.295-0.305 |

FluidCraft uses about one third of the iterations of OpenFOAM SIMPLEC in cavity and step. Answers did not change between before and after.

## What the benchmark found in FluidCraft (all fixed in PR #76)
1. Default 32 threads on small meshes: 4096 cells took 212 s instead of 7 s.
2. Pressure solver: AMG only from 200 000 cells; now from 4 000. Extra pressure pass skipped on orthogonal meshes.
3. The mesh script scripts/dfg_mesh.py with h=0.0037 made two folded cells that diverged; the solver now floors d.S and stops on NaN. h=0.0036 is clean.

## Where OpenFOAM is better
- 8 processes: step fine 56 s, DFG 73k 1768 s. FluidCraft multi-thread on the new main is not measured, and its examples still use rayon's global pool.
- Time step: OpenFOAM ran Co 0.5, FluidCraft Co about 12 (implicit), so wall time per step is not comparable but total time is.
- On the same cell count OpenFOAM is still faster in DFG (2.3x) and cavity 128 (1.8x) on one core.

## Caveats
- DFG meshes differ (FluidCraft gmsh quads, OpenFOAM blockMesh O-grid). Cavity and step use the same mesh in both.
- 8-process OpenFOAM runs shared the machine with other jobs (mixed P/E cores).
- Residual normalisation differs although both use 1e-8.
- Not measured: FluidCraft GPU on these cases (f64 128x128 cavity was 460 s before the fix, f32 did not converge), setup effort, pressure drop in DFG.

## Update: main 627922f (PR #78, cheaper iterations), 1 thread

| Case | OpenFOAM 1 core | FluidCraft cb90282 | 054a0fa | 627922f | 627922f / OpenFOAM |
|---|---|---|---|---|---|
| Cavity 128 | 23.9 s | 151 s | 43 s | 32.8 s | 1.4 |
| Step fine | 211 s | 2587 s | 295 s | 222 s | 1.05 |
| DFG 8 s | 472 s | 2439 s | 1084 s | 830 s | 1.76 |

Results unchanged (cavity u 0.0045, step x_r/h 8.217, DFG Cd 3.2302 Cl 0.9849 St 0.3007).

Threads on 627922f (answers bitwise identical): cavity 128: 1 thread 31.2 s, 2 threads 25.2 s, 4 threads 34.6 s, 8 threads 77.0 s. DFG 400 steps (s per step): 0.463 / 0.375 / 0.482 / 1.038. So 2 threads is best at 16-20k cells (1.24x) and more threads are slower: thread overhead per iteration still dominates. Examples set RAYON_NUM_THREADS by hand; the automatic choice in PR #76 was not tested through these examples.
