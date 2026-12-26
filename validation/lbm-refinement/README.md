# Local grid refinement (`lbm-refinement`)

## Purpose
The lattice Boltzmann solver can use nested grid levels: a coarse grid for the far field and
finer boxes around the body and its wake, each level taking its own time step (half the step
of its parent). No cells are spent on the far field at the fine spacing. This case checks
that the coupling between levels does not change the answer: the drag on a sphere computed
on two levels must equal the drag computed with the fine spacing everywhere, and a uniform
stream must pass through the level boundaries without picking up velocity or mass errors.

## Reference
Code-to-code against FluidCraft's own uniform grid (`reference.csv`), plus the exact
uniform-stream solution. The coupling follows the published overlapping-grid method:
Filippova & Hänel (1998) and Dupuis & Chopard (2003), with the acoustic scaling
dx_fine = dx/2, dt_fine = dt/2 and the non-equilibrium part rescaled through the strain rate.
Between the coarse cells the flow follows their values and gradients (Geier, Greiner & Korvink
2009), as [the guide](../../docs/models/lattice-refinement.md) tells.

## Set-up
Sphere of diameter D = 1 in the box [-3, 6] × [-3, 3]², Re = 20, inflow velocity on the
upstream and side faces, pressure outlet, u_lat = 0.05, TRT collision, interpolated
bounce-back. Uniform run: dx = D/n. Refined run: coarse dx = 2D/n, fine box
[-1.5, 3] × [-1.25, 1.25]² with dx = D/n. Two flow-throughs of the box; C_D is the mean over
the last fifth. The fine level's outer layer is filled from the coarse level (exact for a flow of
the second degree in space, linear in time); the coarse cells under the fine box get the flow in
the middle of their eight children in the same way.

## Results

| Grid | Uniform cells | C_D uniform | Refined cells | C_D refined | Difference |
|---|---|---|---|---|---|
| n = 8 | 165 888 | 2.9265 | 35 136 | 2.9325 | +0.21 % |
| n = 16 (1.5 flow-throughs) | 1 327 104 | 2.9118 | 281 088 | 2.9208 | +0.31 % |

The refined run uses 4.7 times fewer cells and, on the CPU, half the time.
Uniform stream: velocity error below 1e-3 of the stream, density within 1e-3.

Until December 2026 the outer layer was filled with straight lines between the coarse cells. The
difference was then −0.5 % at n = 8, and flows with a known answer were several per cent off: a
channel, and vortices that die away (`tests/refine_ground.rs`).

### In the wind tunnel (automatic boxes)

Sphere of diameter 1 in the tunnel that `fluidcraft tunnel` puts round a part (2 lengths
upstream, 5 downstream, 1.5 to each side), Re = 100, 16 cells across the sphere on the finest
level, two flow-throughs, boxes placed by `[tunnel.refinement]` (half a length around the part on
the finest level, wake 1.5 lengths, each coarser box twice as far).
`cargo run --release --example tunnel_refine_check -- 16 2 2`, and with `CUMULANT=1`:

| Grid | Cells in all | C_D, TRT | Difference | C_D, cumulants | Difference |
|---|---|---|---|---|---|
| uniform, dx = D/16 | 0.57 M | 1.2793 | | 1.2901 | |
| 2 levels (coarse D/8) | 0.13 M | 1.2780 | −0.10 % | 1.2905 | +0.03 % |
| 3 levels (coarse D/4) | 0.09 M | 1.2738 | −0.43 % | 1.2885 | −0.12 % |

### GPU against CPU

All levels run on one GPU, coupled by the kernels of `src/refine.wgsl` (the same algorithm
as `src/refine.rs`). Sphere in a box, coarse dx = 0.25 D, 30 to 40 coarse steps
(`tests/refine.rs`, `gpu_refined_matches_cpu`, run `gpu`), measured 2026-12-25 on lavapipe:

| Levels | Largest velocity difference (of the stream) | Drag difference |
|---|---|---|
| 2 | 6.0e-7 | 5.7e-8 |
| 3 | 6.7e-7 | 1.3e-7 |

Coarse levels carry the wake on a grid that under-resolves it. A coarse level at τ = 0.512
without a turbulence model blew up after about one flow-through, so levels below τ = 0.52 get
the Smagorinsky model (`refine::MIN_LAMINAR_TAU`); the finest level decides on LES as a
uniform grid would.

## Tolerances
1 % on the drag difference at n = 8 (measured 0.21 %). 1e-3 of the stream speed for the
uniform stream (the measured error is round-off).

## Known limitations
The levels are boxes, here fixed ones; boxes that follow the flow are in
[lbm-dynamic-refinement](../lbm-dynamic-refinement/README.md). The body must lie inside the finest
level, which may stand on the ground, a wall or a mirror with it. Checkpoint restarts of refined
runs are not supported yet, and VTK output holds the coarsest level.

## How to run
`cargo xtask validate lbm-refinement` (quick tier, about 15 s in release; add `--gpu` for
the GPU run).
The n = 16 row: `cargo run --release --example refine_check -- 16 1.5` (about 3 minutes).

## Sources (clean-room)
- O. Filippova, D. Hänel (1998), Grid refinement for lattice-BGK models, J. Comput. Phys. 147, 219–228.
- A. Dupuis, B. Chopard (2003), Theory and applications of an alternative lattice Boltzmann grid refinement algorithm, Phys. Rev. E 67, 066707.
- M. Geier, A. Greiner, J. G. Korvink (2009), Bubble functions for the lattice Boltzmann method and their application to grid refinement, Eur. Phys. J. Special Topics 171, 173–179.
- T. Krüger et al. (2017), The Lattice Boltzmann Method: Principles and Practice, Springer, ch. 13.
