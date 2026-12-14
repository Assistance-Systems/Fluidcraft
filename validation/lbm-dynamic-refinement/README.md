# Solution-driven refinement (`lbm-dynamic-refinement`)

## Purpose
With dynamic refinement the lattice Boltzmann solver moves and resizes its refinement boxes
while the flow runs, so the fine cells follow the wake instead of a box length guessed
before the run. The criterion is the vorticity |ω|Δx/U (or the velocity gradient |∇u|Δx/U):
a cell of a level is covered by the next finer level while the criterion exceeds the
threshold. This case checks that moving boxes during the run does not change the answer:
the drag on a sphere must equal the drag on one uniform grid of the finest spacing, a box
moved through a uniform stream must leave it uniform, and the GPU must regrid exactly like
the CPU.

## Reference
Code-to-code against FluidCraft's own wind tunnel on one uniform grid (`reference.csv`), plus
the exact uniform-stream solution. The coupling between levels is the one of
[lbm-refinement](../lbm-refinement/README.md). Cells a moved box shares with its old
position keep their populations; new cells are filled from the parent like the ghost layer
(trilinear density, velocity and strain, regularised populations).

## Set-up
Sphere of diameter D = 1 in the FluidCraft wind tunnel, Re = 100, 16 cells across on the
finest of three levels (coarse dx = D/4). The boxes start around the sphere with no wake
(`wake = 0`) and are checked every 0.05 flow-throughs. Hysteresis: a box grows, with 15 %
spare on each side, only when flagged cells leave it, and shrinks only when it is more than
2.5 times the volume it needs. Every box keeps six parent cells between itself and its
parent's edge. Two flow-throughs; C_D is the mean over the last fifth.

## Results

| Run | C_D | Against uniform | Cells (all levels) |
|---|---|---|---|
| Uniform grid, 16 across | 1.2765 | – | 0.61 M |
| Fixed boxes, wake 1.5 D | 1.2785 | +0.16 % | 0.07 M |
| Dynamic, vorticity > 0.05 | 1.2751 | −0.11 % | 0.09 M |
| Dynamic, vorticity > 0.1 | 1.2775 | +0.08 % | 0.07 M |

Measured 2026-11-28 (`examples/tunnel_refine_check`, `DYN=vorticity THR=… WAKE=0`). The
boxes moved four times in the first 400 coarse steps, while the wake formed, and then stayed.

A margin of three parent cells between a box and its parent's edge gave C_D = 1.2997
(+1.8 %): the finest box then ended in the wake three coarse cells before its parent did, and
the two interfaces so close together cost accuracy. Six cells gave the fixed-box result; the
margin is now six.

GPU: after three regrids on a sphere case with three levels, the GPU and CPU fields agree to
single-precision round-off and the regrids changed the same levels.

## Limits
One box per level: a level covers the bounding box of what its criterion flags, so two
separate wakes share one box. The number of levels is fixed for the run. Regridding on the GPU
reads the coarser levels back to decide and the whole field when a box changes.
