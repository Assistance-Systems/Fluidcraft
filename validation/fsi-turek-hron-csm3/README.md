# Turek & Hron CSM3 (`fsi-turek-hron-csm3`)

**Status: validated.** The released flag oscillates about the benchmark's mean with the benchmark's amplitude and frequency. With the benchmark's time step of 0.01 s on the 16 x 2 mesh the frequency is 1.0979 Hz against the benchmark's 1.0978 Hz at the same time step, the means and amplitudes are within 0.9 %; on the finer 32 x 4 mesh with the finest time step 0.005 s the frequency lies between those of the two straight roots that bracket the benchmark's arc root (1.0949 and 1.1008 Hz against 1.0995 Hz) and the means and amplitudes are within 2.2 % (the block 0.35101 m long) and 1.1 % (0.35 m).

## Purpose
Structure-only dynamic test: gravity suddenly switched on, undamped oscillation of the tip about its static value. It tests the mass matrix, the generalized-alpha time integration and the nonlinear stiffness together, in an oscillation of twice the static deflection, where the tip travels 0.13 m, over a third of the flag's length.

## Reference
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Values: FeatFlow benchmark page, CSM tests (https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_csm_tests.html), finest level (4+0) and time step 0.005: ux(A) = -14.305e-3 +- 14.305e-3 m, uy(A) = -63.607e-3 +- 65.160e-3 m, frequency 1.0995 Hz; the same level at time steps 0.01 and 0.02 gives 1.0978 and 1.0956 Hz. Read on 2026-12-17.
- Definitions (the page's list of quantities): mean = (max + min) / 2, amplitude = (max - min) / 2 and frequency = 1 / T, T the period of the oscillation of the point. The bracketed number in the CSM3 rows of the page is that frequency in Hz (1.0956, 1.0978 and 1.0995 for the three time steps): the earlier reading of this case, which left it to be confirmed, is settled by the page's definitions and by FluidCraft's own 1.098 Hz.

## Set-up
The flag alone: 0.35101 m x 0.02 m (from the cylinder's surface to point A at its tip), clamped at its root, plane strain, rho_s 1000 kg/m3, nu_s 0.4, gravity 2 m/s2 along -y switched on at t = 0 (on the solid only), mu_s = 0.5e6 Pa (E = 1.4 MPa). FluidCraft: `Structure::Solid`, quadratic hexahedra, St. Venant-Kirchhoff, generalized-alpha with rho_inf 1 (no numerical damping). Quick: 16 x 2 x 1 elements, dt 0.01 s, 1.3 s. Standard: the same for 6 s. Full: 32 x 4 x 1 elements, dt 0.005 s, 6 s, for a block 0.35101 m long and one 0.35 m long (see Results).

## What to compare
ux(A) = -14.305e-3 +- 14.305e-3 m, uy(A) = -63.607e-3 +- 65.160e-3 m (mean +- amplitude), frequency 1.0995 Hz, from the series of the six seconds by the benchmark's definitions (the frequency from the crossings of the mean, six of them).

## Results
Measured 2026-12-17, release build (`cargo test --release -p fluidcraft-fsi --test solid_csm csm3 -- --ignored --nocapture`), error against the benchmark's finest level:

| Run | ux(A) mean +- amplitude [mm] | uy(A) mean +- amplitude [mm] | Frequency [Hz] |
| --- | --- | --- | --- |
| Benchmark, dt 0.005 (dt 0.01, 0.02) | -14.305 +- 14.305 | -63.607 +- 65.160 | 1.0995 (1.0978, 1.0956) |
| 16 x 2, dt 0.01, block 0.35101 m | -14.430 +- 14.434 (+0.87 %, +0.90 %) | -63.385 +- 65.267 (-0.35 %, +0.16 %) | 1.0979 (-0.15 %) |
| 32 x 4, dt 0.005, block 0.35101 m | -14.615 +- 14.616 (+2.17 %, +2.17 %) | -64.377 +- 65.182 (+1.21 %, +0.03 %) | 1.0949 (-0.42 %) |
| 32 x 4, dt 0.005, block 0.35 m | -14.344 +- 14.344 (+0.27 %, +0.27 %) | -63.728 +- 64.471 (+0.19 %, -1.06 %) | 1.1008 (+0.12 %) |

The quick run (130 steps of 0.01 s) finds the first minimum of uy(A) at -128.65 mm (benchmark: -63.607 - 65.160 = -128.77 mm, -0.1 %), half a period in.

The finer run does not come closer in the means: it is the geometry. The benchmark's flag is clamped on the cylinder's arc, 0.35 m long on its centre line and 0.35101 m on its two edges, and a straight-rooted block cannot be both. A longer flag is softer, so the 0.35101 m block has the lower frequency (-0.42 %) and larger displacements; the 0.35 m block the higher frequency (+0.12 %). The benchmark's frequency lies between the two (22 % of the way from the short to the long block); the static tip displacements of `fsi-turek-hron-csm1` and `-csm2` lie 87 % of the way on 64 x 8 and 78 % on 128 x 16. The two fractions differ, and the static one still moves with the mesh. A likely reason, which is a reading of the geometry and was not tested (the arc is not meshed), is that the arc root changes the stiffness (carried by the edges, where the bending stress is largest) and the mass (the area-weighted mean length is 0.35033 m) of the flag differently, so no single straight block reproduces every quantity. The 16 x 2 run is closer to the benchmark in the means only because its coarse mesh is stiff (-1.5 % in the static ux of CSM1), which offsets the longer block's softness: it is a cancellation, and the finer run is the one to read.

## Tolerances
Quick: the minimum of uy(A) within 10 % of the benchmark's, half a period in. Standard: means and amplitudes within 2 %, frequency within 1 %. Full: the benchmark's frequency between the two blocks', uy(A) within 2 % and ux(A) within 3 % of the benchmark's for both blocks. The limits follow the spread between the two blocks (up to 2.2 % in ux), not the solver's accuracy; tighter ones would test the root geometry. A wrong mass matrix or a missing term in the time integration moves the frequency by tens of per cent, the numerical damping of a generalized-alpha with rho_inf below 1 would show in the amplitude over six seconds.

## Known limitations
* The root is straight and the cylinder is not meshed, so the arc root is bracketed, not reproduced (above).
* Six seconds and six crossings: the frequency is the mean over five periods.
* The benchmark's reference is the FeatFlow solution at level 4+0, not an analytic result; its time-step dependence (1.0956, 1.0978, 1.0995 Hz for dt 0.02, 0.01, 0.005) is of the same size as FluidCraft's difference to it (0.1 to 0.4 %).
* Structure only; the coupled cases (FSI1 to FSI3) are not run.

## How to run
`cargo xtask validate fsi-turek-hron-csm3` (quick tier, 10 s); `--tier standard` adds the 6 s run on the 16 x 2 mesh (50 s); `--tier full` the 32 x 4 run with both roots (297 s on two threads).

## Sources (clean-room)
- Turek, S. and Hron, J. (2006), Proposal for numerical benchmarking of fluid-structure interaction between an elastic object and laminar incompressible flow, in: Bungartz, H.-J. and Schaefer, M. (eds.), Fluid-Structure Interaction: Modelling, Simulation, Optimisation, Lecture Notes in Computational Science and Engineering 53, Springer, 371-385.
- Bathe, K.-J. (2014), Finite Element Procedures, 2nd ed., KJ Bathe; Bonet, J. and Wood, R. D. (2008), Nonlinear Continuum Mechanics for Finite Element Analysis, 2nd ed., Cambridge University Press (FluidCraft's solid, docs/models/fsi.md).
