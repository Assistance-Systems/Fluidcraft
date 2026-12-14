# Forces per named surface (`lbm-surface-forces`)

## Purpose
A force or moment report on named surfaces (`Wing/top`, `Ball/*`) gives the load on those
surfaces of a part. With the lattice Boltzmann solver each wall link, the line from a fluid
cell to a cell inside the body, is placed on the surface it crosses, and the momentum the
link exchanges goes to that surface. This case checks the bookkeeping: the surfaces of a body
add up to the force and moment on the whole body, every surface gets the links it should, a
fluid at rest loads no surface, asking for surfaces does not change the flow, and the GPU
gives the CPU's rows. It does not check that the force on a surface is physically right: the
force on the whole body is validated by [the sphere and cylinder cases](../../VALIDATION.md).

## Reference
Code-to-code and exact. The reference for the sum is FluidCraft's own force on the whole body,
which the step adds up from the same wall links (`tests/surface_loads.rs`). The reference for
the GPU is the CPU's rows. Two identities need no solver: a fluid at rest pushes on no surface
(gauge pressure), and a sphere and a stream symmetric about a plane give mirrored halves.
`reference.csv` holds these and the numbers measured on a real part, the wing of
`examples/parts/wing_study`. Nothing is taken from a measurement or a paper.

## Set-up
Single and double precision, TRT and cumulant collision, interpolated bounce-back.

* **One level.** The box [-3, 6] × [-3, 3]² at 4 cells per metre (36 × 24 × 24 cells), a stream
  of u = 0.05 along x on the inlet and the side faces, a pressure outlet, a sponge layer. A
  sphere of diameter 1 at
  (0.3, 0.2, -0.1) in two named halves, above and below its centre (`Ball/top`,
  `Ball/bottom`), 200 steps. A box of 1.4 × 1.1 × 0.9 with its six faces named: every link
  must run into the face it is on.
* **Mirror.** The sphere at the origin, double precision, 300 steps: the halves must carry
  mirrored forces and moments.
* **Several bodies.** Two bodies that name their surfaces and one that does not: the links of
  the third go to the row for links on no named surface.
* **Refined grids.** The sphere in the tunnel of `tests/refine.rs` on two and three levels
  (finest cell 0.125 and 0.0625), every coarse step, in chunks, and four rounds with the boxes
  following the vorticity (they moved), each time with the identity regrid after.
* **Next to the ghost layer.** The same sphere moved so that its upstream pole sits 0.4 cells
  in from the centre of the first cell of the finest level. That cell is fluid when the table
  of links is made and a ghost cell after it, so 70 of 1168 links (two levels) and 140 of 4602
  (three) start in cells the step skips. The surfaces must leave them out, as the step does.
* **GPU.** The same cases against the CPU: SoA and AoS memory layouts, five chunks of 15 to 90
  steps in flight at once, and after regrids.

## Results

CPU, surfaces against the body's force, worst over 200 steps (lattice units, per step):

| Collision | Precision | Wall links | Worst difference | Allowed |
|---|---|---|---|---|
| TRT | single | 272 | 1.4e-7 | 2.7e-6 |
| cumulant | single | 430 | 1.8e-7 | 4.3e-6 |
| TRT | double | 272 | 1.8e-15 | 1e-9 |
| cumulant | double | 430 | 1.6e-15 | 1e-9 |

In single precision the step adds the constant 2 w_d to every link, and the surfaces do not
(they use the pressure relative to the density 1), so they differ by the rounding of that
constant: at most half an ulp, 7.5e-9 a link. In double precision one missing or doubled link
would show as 1e-4. Three bodies, one without names: 7.0e-15. Mirrored halves: 4.1e-16 of
|F|. At rest: exactly 0. With and without named surfaces the populations are equal bit for bit.

Refined grids (CPU): the surfaces add up to the finest level's force at every coarse step and
in chunks, with 1e-8 a link allowed. A body next to the ghost layer has the constants 2 w_d of
its remaining links in the force, 4.667 (two levels) and 9.333 (three), and the rows do not;
with them taken out the difference is 1.1e-7 and 3.7e-7 (allowed 1.2e-5 and 4.6e-5). A surface
pass that kept the ghost links would add the gauge exchange of those links to the rows: 0.27 (two
levels) and 0.24 (three) after the test's 20 steps, which is far above the allowance, and the
test fails then. The constants 4.667 and 9.333 are what the test takes out of the force, not the
size of that error.

GPU rows against CPU rows, worst over five chunks, relative to |F| (the per-link sums on the
GPU are single precision in every row):

| Collision | Precision | Rows against the CPU's: force | moment | Rows against the GPU's own force on the body: force | moment |
|---|---|---|---|---|---|
| TRT | single | 4.2e-7 | 3.7e-7 | 7.1e-8 | 4.2e-7 |
| cumulant | single | 1.7e-6 | 7.4e-7 | 6.2e-8 | 4.7e-7 |
| TRT | double | 1.8e-8 | 1.1e-8 | 7.1e-8 | 6.0e-8 |
| cumulant | double | 1.1e-8 | 1.7e-8 | 4.6e-8 | 1.1e-7 |

SoA and AoS give the same digits. Refined grids on the GPU, per chunk, also after regrids:
at most 6.7e-7 (two levels) and 4.0e-7 (three). Next to the ghost layer: 4.0e-8 (two levels) and 3.5e-8 (three).
The links that start in ghost cells are marked in the GPU's table and skipped by its kernel.

### A real part
The wing of `examples/parts/wing_study` (parametric, chord 100 mm, -4 deg, 3.0 M cells, 14160
steps, six named surfaces), reports on `Wing/*` and on three of its surfaces. `Wing/*` against
the force on the whole part: 3.0e-7 (drag) and 3.7e-7 (lift) of the value on the GPU; equal in
every printed digit on the CPU. CPU against GPU on the whole part: 2.4e-5. No wall link was
left without a surface.

### Cost
Without surface reports a run computes as before. CPU `examples/bench.rs`, a sphere of 1.77 M
cells, single precision, 14 pairs run alternately: 165.8 MLUPS before this feature,
165.3 after (-0.28 %, the pairs differ by about 2 %). GPU `examples/bench_gpu.rs`, 8.2 M cells,
desktop graphics card: every configuration within 0.2 % (the SoA kernel 1829.5 against 1828 MLUPS). With
eight surface reports the wing took 42.43 s on the GPU against 42.36 s without them (+0.16 %,
within the spread); the CPU run took 415 s.

## Tolerances
The per-link bound for single precision is the rounding of the constant 2 w_d, the only
difference between what the step sums and what the surfaces sum (D3Q27: 2 w_d is at most 0.148,
half an ulp of that in single precision is 7.5e-9; the tests allow 1e-8). In double precision
the bound is 1e-9, six orders above the measured round-off and five below one wrong link. The
GPU tolerance is 1e-4 of |F|, two orders above the measured difference between the two
backends in single precision, and well below the 0.4 % of |F| that one wall link of 272
carries on average. At rest the rows must be exactly 0 on both backends.

## Known limitations
* The values are gauge pressure, and each is an average over the steps of a sample. The force
  on the whole part on the CPU still adds the constant 2 w_d to every link, so for a body cut
  by a symmetry plane, standing on a wall or reaching the ghost layer it differs from the sum
  of the surfaces (tunnel parts are closed within the fluid).
* Where two closed parts overlap, the wall links lie on the outer surface of the combined
  solid, so a surface inside the other part gets no force.
* A link whose segment crosses no triangle takes the surface of another link of the same cell
  that points at the same body, or goes to a row for links on no named surface. The run says
  how many there were; none in the wing.
* The GPU table needs 12 bytes for each wall link in one storage buffer. A part with more
  links than the adapter allows runs on the CPU.
* A report on named surfaces added while a run goes has no value until the next run if the
  run started with none.
* Whether the force on a surface is physically right is not checked here: there is no
  reference for it. The sum of all surfaces is the force on the part, which is validated.

## How to run
`cargo xtask validate lbm-surface-forces` (quick tier, a few seconds once built); add `--gpu`
for the GPU run. A test that finds no adapter skips itself and counts as passed, so read the
log for "skipped". The wing figures come from `fluidcraft` runs of
`examples/parts/wing_study.fluidcraft.toml` with reports on `Wing/*`.

## Sources (clean-room)
- A. J. C. Ladd (1994), Numerical simulations of particulate suspensions via a discretized
  Boltzmann equation. Part 1. Theoretical foundation, J. Fluid Mech. 271, 285-309 (momentum
  exchange on a wall link).
- M. Bouzidi, M. Firdaouss, P. Lallemand (2001), Momentum transfer of a Boltzmann-lattice fluid
  with boundaries, Phys. Fluids 13, 3452-3459 (interpolated bounce-back).
- W. Kahan (1965), Further remarks on reducing truncation errors, Commun. ACM 8, 40 (the
  compensated sum of the GPU's per-link accumulators).
