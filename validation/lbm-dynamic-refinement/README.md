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
position keep their populations; new cells are filled from the parent like the ghost layer.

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
| Uniform grid, 16 across | 1.2793 | – | 0.57 M |
| Fixed boxes, wake 1.5 D | 1.2738 | −0.43 % | 0.09 M |
| Dynamic, vorticity > 0.05 | 1.2741 | −0.41 % | 0.11 M |
| Dynamic, vorticity > 0.1 | 1.2741 | −0.41 % | 0.11 M |

Measured 2026-12-25 (`examples/tunnel_refine_check`, `DYN=vorticity THR=… WAKE=0`). The
boxes moved five times while the wake formed, and then stayed.

The uniform grid gave 1.2765 until then. The sides of the tunnel have been moved by half a cell
since, to where the domain has them whatever the size of the cells, and the drag with them.

A margin of three parent cells between a box and its parent's edge gave a drag 1.8 % too high,
when it was tried in November 2026: the finest box then ended in the wake three coarse cells
before its parent did, and the two interfaces so close together cost accuracy. Six cells gave the
fixed-box result; the margin is six.

GPU: after three regrids on a sphere case with three levels, the GPU and CPU fields agree to
single-precision round-off and the regrids changed the same levels.

## Limits
One box per level: a level covers the bounding box of what its criterion flags, so two
separate wakes share one box. The number of levels is fixed for the run. Regridding on the GPU
reads the coarser levels back to decide and the whole field when a box changes.
