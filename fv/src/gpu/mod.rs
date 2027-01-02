//! The finite-volume solver on the GPU (cargo feature `gpu`).
//!
//! Work packages 1 and 2 of running the solver on the device: the foundation (context, mesh topology,
//! matrix and vector kernels), the Krylov solvers built on it, and the aggregation multigrid
//! cycle as the conjugate-gradient preconditioner. Work package 3 adds the operators (gradients,
//! face interpolation, convection, Laplacian, time term, sources) on fields that stay on the device,
//! and a scalar transport step that runs entirely there (see "The operators" below). Work package 4
//! runs the SIMPLEC flow iteration there ([`GpuSimple`], see "The flow solver" below) and gives
//! matrices made on the device the AMG preconditioner. Work package 5b puts k-ω SST there
//! ([`GpuTurbulence`], see "Turbulence" below), work package 6a time stepping (see "Transient runs"
//! below) and work package 6b the VOF phase-fraction transport ([`GpuAlpha`], [`GpuMixture`], see
//! "The phase fraction" below) and work package 7 the mixed-precision pressure solve ([`DeviceMethod::PcgAmgMixed`], see
//! "The mixed-precision pressure solve" below), and the Eulerian two-fluid solver ([`GpuTwoFluid`], see "The Eulerian two-fluid
//! solver" below), closed boxes of laminar flow (work package E1), their inlets, pressure outlets, degassing surfaces and ledger
//! (work package E2), the lift force, wall lubrication and time-step control (work package E3), the k-ω SST turbulence of the
//! continuous phase with the bubble-induced viscosity and the turbulent dispersion (work package E4), and 32-bit numbers, the
//! mixed-precision pressure solve, the ladder of pressure solvers and the cost of a step (work package E5), the transport of the size
//! classes of a population balance with the Sauter mean diameter in the forces (work package E6), their break-up and coalescence
//! (work package E7), the heat between the phases (work package E8) and the gas that expands with the pressure (work package E9), and the
//! compressible ideal gas of the pressure-based solver (model 2, see "The pressure-based gas" below). Nothing here is
//! used unless asked for: a default build has no GPU code, and [`crate::solve::SymSolver::Auto`]
//! never picks the GPU.
//!
//! * [`GpuContext`]: the device. The wgpu instance is made from the environment, so
//!   `WGPU_BACKEND=vulkan` (a software Vulkan device such as lavapipe works), `WGPU_ADAPTER_NAME`
//!   and `WGPU_POWER_PREF` apply. `SHADER_F64` is enabled when the adapter has it.
//! * [`GpuMesh`]: owner, neighbour and the cells' faces as 32-bit indices, uploaded once per mesh.
//! * [`Work`]: the matrix values and vectors on the device, and the kernels: matrix product by a
//!   gather over each cell's faces in increasing face order (no atomics, the order of the serial
//!   face loop), residual, `axpy`, `xpay`, scale, copy, and dot products by a two-pass workgroup
//!   reduction. The kernels are WGSL with `alias real = f32 | f64`.
//! * [`pcg`], [`bicgstab`], [`jacobi`], [`solve`], [`pcg_with`], [`solve_with`], [`pcg_amg`]: preconditioned
//!   conjugate gradients, BiCGStab and Jacobi sweeps with the scalars of the recurrences on the device and one
//!   read-back of the convergence scalars per block of iterations (see the `krylov` module), with
//!   the stopping rule and residual normalisation of [`crate::solve`]. The preconditioner of CG is
//!   [`Preconditioner::Jacobi`] (the inverse diagonal) or [`Preconditioner::Amg`].
//!
//! # The AMG preconditioner
//!
//! The set-up of the hierarchy (aggregation, coarse patterns, colouring, the Galerkin sums and the
//! coarsest factorisation) is the CPU's ([`crate::amg`]), with its caching by mesh: a solve on a
//! mesh it has seen makes only the Galerkin sums again. The device gets the structure once per
//! hierarchy (compressed rows, rows by colour, aggregate maps and member lists) and the values on
//! every solve, and runs the cycle itself: multicolour symmetric Gauss–Seidel sweeps (one dispatch
//! per colour, forward then backward), restriction (each aggregate sums the residuals of its
//! members, no atomics), prolongation by the aggregate map, V, W or F cycles, and a coarsest-level
//! solve as one dense matrix-vector product with the inverse the host makes from the CPU's Cholesky
//! factor (see the `amg` module for why not a read-back). The whole cycle is part of the same
//! command encoder as the CG iterations: no read-back between levels. With unequal pre- and
//! post-sweeps the CG is the flexible one, as on the CPU. The cycle is the CPU's, operation for operation:
//! the iteration counts agree with [`crate::solve::pcg`] under [`crate::solve::SymSolver::Amg`] and the answers
//! to round-off (the tests compare them to 1e-10 relative in 64-bit numbers).
//!
//! # The operators (work package 3)
//!
//! * [`GpuGeom`]: the mesh's geometry on the device (cell volumes and centres, face area vectors,
//!   face centres, the owner-to-neighbour vectors, interpolation weights, the patch of each boundary
//!   face), in 32- or 64-bit numbers, cached per mesh geometry ([`geom_key`]: the topology key plus
//!   a sample of volumes, weights and distances, and what the sides are to the fluid, so a mesh whose
//!   points moved, or that has other conditions, is uploaded again).
//!   The periodic pairs of a translation are on the device (the face centres as the cell across the pair sees them are
//!   a second array, [`GpuGeom::fcn`], and exist only for such meshes); rotational pairs and non-conformal interfaces are
//!   refused with an error that says to run the case on the CPU ([`coupled_check`]).
//! * [`GpuArray`] and [`GpuField`]: arrays and scalar fields on the device. A vector array is
//!   stored in component planes (all x, then all y, then all z): loads are coalesced, there is no
//!   `vec3<f64>` padding, and the same code serves 32- and 64-bit numbers. A [`GpuField`] holds the
//!   cell values, the boundary values, the old and old-old values (for [`FvDevice::ddt`]) and the
//!   boundary conditions as a per-patch table (fixed value, zero gradient, fixed gradient, empty).
//! * [`FvDevice`]: the operators ([`crate::grad`], [`crate::ops`]), as steps of a [`Plan`]
//!   (see the `fvops` module). A kernel is a gather over a cell's faces in increasing face order
//!   or a loop over faces: no float atomics, and the arithmetic is the CPU's operation for
//!   operation, so the 64-bit results agree to round-off (the tests check 1e-10; 32-bit: 1e-4).
//! * [`DeviceMatrix`]: an LDU matrix on the device, the output of the operators. [`Work::solve_device`]
//!   solves it with [`DeviceMethod::Pcg`] or [`DeviceMethod::BiCgStab`] (Jacobi preconditioner) with
//!   no host round trip; the host API ([`solve`], [`pcg`], ...) is unchanged.
//! * [`Transport`]: a scalar transport equation (convection by a given face flux, diffusion with
//!   the non-orthogonal correction, Euler or BDF2 time term, a source), in the steps of the CPU's
//!   scalar equation: gradients and limiter, matrix, solve, boundary update. A step reads back only
//!   the solver's convergence scalars.
//!
//! # The AMG preconditioner for matrices on the device (work package 4)
//!
//! [`FvDevice::solve`] with [`DeviceMethod::PcgAmg`] (and [`Work::solve_device_amg`]) solves a
//! [`DeviceMatrix`] by CG with the aggregation multigrid cycle. The pressure matrix of a flow solver
//! is made on the device every iteration, so the hierarchy is split in two: the *structure*
//! (aggregation, coarse patterns, colouring, the lists of fine slots every coarse number sums) is the
//! CPU's, built from one read-back copy of the first matrix with the CPU's set-up and uploaded once
//! (the host needs the mesh's owner and neighbour lists: [`FvDevice::attach_topology`], done by
//! [`FvDevice::new`] and [`with_fv`], or else read back from the device once); the *values* are made on the device at every solve by the
//! kernels of `amgfill.wgsl` (the fine entries, the Galerkin sums of the coarse entries, the row sums
//! and diagonals, the inverse diagonals). The CPU's rule for building the structure again (more than
//! `FLIP_LIMIT` (3 %) of the fine entries changed from strong to weak or back, or a row lost
//! or gained its last coupling) is evaluated on the device and read back with the solve's
//! convergence scalars. The coarsest matrix comes back with them: the host factorises and inverts it
//! and writes the inverse (see the `amgdev` module). Limits: the values of the fine level are bound
//! whole by the sum kernels (so a mesh whose level-0 entries exceed one binding, about 2.3 M hexahedra in 64-bit numbers at 128 MiB,
//! gets an error and uses the host-matrix path or the CPU); a 32-bit fine row sum within 1e-6 of its
//! diagonal is taken to be zero (the constants stay in the null space of a closed pressure
//! matrix).
//!
//! # The flow solver (work package 4)
//!
//! [`GpuSimple`] is [`crate::simple::Simple::iterate`] on the device for incompressible flow, steady or
//! transient (see "Transient runs" below), laminar or with k-ω SST, Spalart–Allmaras or realizable k-ε (see "Turbulence" below): the momentum matrices and BiCGStab solves, HbyA, the Rhie-Chow face flux, the
//! pressure equation (AMG-CG on the device-made matrix, with the non-orthogonal correctors), the flux
//! and velocity correction and the residuals, with the velocity, pressure and fluxes staying on the
//! device. The case is built on the host as always and handed over: [`GpuSimple::new`] returns an
//! error naming what the device does not have ([`Simple::gpu_blockers`](crate::simple::Simple::gpu_blockers):
//! moving walls that follow the mesh, total-pressure inlets, flow-split outlets and outlets with
//! backflow prevention or a target flow, turbulence models other than k-ω SST, its detached-eddy variants, Spalart–Allmaras, realizable k-ε and the
//! LES models WALE and Smagorinsky, scalars, buoyancy, momentum sources other than the fixed pressure gradient of a
//! periodic channel, overset constraints, a viscosity or other property that follows the temperature, variable density, the mixture
//! model, radiation, phase change, moving meshes, frozen equations, timed boundary values,
//! rotational periodic pairs and non-conformal interfaces), and the caller runs the case on the CPU. A viscosity that follows the
//! shear rate (a non-Newtonian fluid, [`Simple::set_non_newtonian`](crate::simple::Simple::set_non_newtonian)) is on the device,
//! laminar and with the turbulence models ([`GpuViscosity`]; see "Non-Newtonian viscosity" below). The velocity is three scalar
//! [`GpuField`]s, one per component with its own conditions (see the `simple` module). The tests
//! (`gpu_simple`) compare iteration histories and fields with the CPU's, to 1e-8 (32-bit: 1e-3), and
//! the steady states; the example `gpu_simple_bench` times both.
//!
//! # Non-Newtonian viscosity
//!
//! [`GpuViscosity`] is [`crate::viscosity::LaminarViscosity::update`] on the device, once at the start of every outer iteration of a
//! [`GpuSimple`] made from a case with [`Simple::set_non_newtonian`](crate::simple::Simple::set_non_newtonian): the strain rate from the
//! device's own velocity gradients, the viscosity of each cell from any of the seven laws of `fluidcraft_case::rheology` (power law,
//! Carreau, Carreau-Yasuda, Cross, Herschel-Bulkley, Bingham, Casson; the Papanastasiou regularisation, the bounds and the relaxation in the
//! logarithm are in the kernels too), the viscosity of each face as the host does it (the strain rate of the gradients interpolated to the
//! face with the compact-difference correction; at a no-slip wall the face's own shear rate from the tangential velocity over the wall
//! distance) and the force `(∇u)ᵀ·∇ν` that a varying viscosity adds to the momentum equation. The turbulence models on the device
//! (k-ω SST, SST-DES, -DDES, -IDDES, WALE and Smagorinsky) take the viscosity of each cell and wall face from it where the host's do
//! ([`crate::local_viscosity`]): kernels with a `_v` suffix in `turb.wgsl` and `les.wgsl`, used only when the case has a law (a case without one
//! runs the kernels it ran before, unchanged). Not on the device: a viscosity that follows the temperature (the energy equation is not
//! on the device) and the host's diagnostic switch `turbulence_reference_viscosity`, which holds the models at the reference viscosity.
//! The tests are in `fv/tests/gpu_non_newtonian.rs`: the laws against the host's, the validation channels
//! `fv-power-law-channel` and `fv-bingham-channel` against their exact solutions, every iteration against the CPU's (1e-11 in 64-bit
//! numbers for the flow, 1e-8 for the viscosity of the nearly uniform core of a turbulent channel, which takes the round-off of the
//! velocity several orders of magnitude larger), SST, detached-eddy and large-eddy runs, the round trip of the host's state.
//!
//! # Transient runs (work package 6a)
//!
//! A [`GpuSimple`] made from a case with [`Simple::start_transient`](crate::simple::Simple::start_transient)
//! is `Simple::step` on the device: Euler and BDF2 time stepping with outer iterations to a residual tolerance,
//! the old and old-old levels of the velocity, the fluxes and (with SST) k and ω as device buffers, the time
//! term in the momentum and turbulence matrices, the transient Rhie-Chow term of the flux of HbyA, the
//! Courant number of the step's report from a device reduction, `set_dt`, and the state going to and from the
//! host's case (`to_host`, `load`) at any step. An outer iteration costs the host what the steady one does (5
//! submissions and 5 waits on a cavity, laminar), a step one submission more. The two k-ω equations are
//! solved side by side in one submission, with the assembly of both matrices before them and the floors and ν_t
//! after them ([`GpuTurbulence::step`]), which brought a turbulent iteration from 9.3 to 7.0 submissions and
//! from 7.3 to 6.7 waits. Not on the device: boundary values that follow time and moving meshes
//! ([`Simple::gpu_blockers`](crate::simple::Simple::gpu_blockers) names them). The tests (`gpu_transient`)
//! compare steps, reports and fields with the CPU's to 1e-8 in 64-bit numbers (reached: 1e-11 on cavities, channels, the DFG
//! cylinder and the flat plate with SST; 1e-3 in 32-bit) for both schemes, with a changed time step and
//! from a restart in either direction, and an impulsively started Couette flow against its series
//! solution.
//!
//! # Turbulence (work package 5b)
//!
//! [`GpuTurbulence`] is `Turbulence::update` of the CPU for k-ω SST, on the device, run by
//! [`GpuSimple::iterate`] after the flux and velocity correction: the velocity gradients and strain,
//! the wall state (friction velocity, y⁺, the wall viscosity) of every wall face, the near-wall values
//! of ω and k, the blending functions, the limited production, the k and ω equations assembled with the
//! device convection and Laplacian operators and solved by BiCGStab, the eddy viscosity, and the viscosity
//! `ν + ν_t` of the momentum faces (the wall treatment's on the wall faces) for the next iteration. The wall treatments of the CPU are
//! all there ([`crate::turbulence::WallTreatment`]: low-y+, all-y+, wall functions), with the inlet
//! values and wall values of k and ω of the case; the wall distance is the CPU's, uploaded once. Not
//! on the device ([`crate::turbulence::Turbulence::gpu_blockers`]): the other models, SST's transition
//! variants, SAS, detached-eddy simulation on Spalart–Allmaras (plain Spalart–Allmaras is on the device, see below), the dynamic Smagorinsky model, the curvature correction, QCR, rough walls. A 64-bit shader has no `exp`,
//! `log` or `tanh`, so the shaders carry their own (a few units in the last place). The tests
//! (`gpu_sst`) compare iteration histories and fields with the CPU's (64-bit: 1e-8, reached: 1e-10;
//! 32-bit: 1e-3 for U and p, 3e-3 for k, ω and ν_t on a mesh of aspect ratio 10⁴) and the steady states;
//! the example `gpu_simple_bench --case sst-plate` times both.
//!
//! [`GpuSa`] is the same for the Spalart–Allmaras model (SA-noft2): one transport equation for ν̃ with the production
//! and destruction (with f_w) linearised as the CPU's, the c_b2 diffusion term, ν_t = ν̃ f_v1, the model's own law of
//! the wall (Φ in closed form from logarithms and arctangents, which the shaders write from the operations they have) for the wall
//! state, the cells next to walls held at ν̃ = κ u_τ d with a wall law, and the model's own harmonic face value of ν + ν_t in the
//! momentum equations. It is a sibling of [`GpuTurbulence`] (`GpuSimple::sa`), shares its wall-state and freezing kernels, and has
//! the same steady and transient plans (`store_old`, `drop_old`, `set_time`, `load`, `to_host`). Not on the device: SA-DES, a
//! non-Newtonian fluid with this model, and the free-surface and two-fluid solvers. The tests (`gpu_sa`) compare histories and fields
//! with the CPU's (64-bit: 1e-8 required, 1e-10 reached; 32-bit: 2e-3 for U and p, 3e-3 for ν̃ and ν_t).
//!
//! [`GpuKe`] is the same for the realizable k-ε model with its two-layer wall treatment (Shih et al. 1995; Wolfstein's near-wall
//! lengths blended with Jongen's λ): the k equation, then the ε equation made from the new k with the blend in its matrix (the
//! couplings and the source of each cell scaled by λ, the near-wall layer's ε added with weight 1 − λ, the cells next to walls held at
//! it), the realizable C_μ from the invariants of the strain and rotation, the productions of the wall law in the cells next to walls (all
//! y+) or of the standard wall function, steady and transient, with the same entry points as the other models (`GpuSimple::ke`). The two
//! solves run in turn, each with the assembly of what follows in its submissions. The shaders have no `acos` and `cos` in 64-bit numbers,
//! so the prelude writes them. Not on the device: the standard, RNG and elliptic-blending k-ε models, a non-Newtonian fluid with this
//! model, and the free-surface and two-fluid solvers. The tests (`gpu_ke`) compare histories and fields with the CPU's (64-bit: 1e-8
//! required, 1e-10 reached for k, ε and λ; ν_t = C_μ k²/ε is held to a looser bound, see the test).
//!
//! # Scale-resolving turbulence (work package 10)
//!
//! * **Periodic pairs.** A translational pair (the x and z sides of a channel) is a pair of ordinary internal faces to the
//!   device operators: the mesh's topology, weights and owner-to-neighbour vectors already carry the translation. The
//!   only kernels that need the neighbour's view of a face centre (the least-squares gradient's boundary and the
//!   second-order upwind and hybrid convection and the flux of the mixture's volume fraction) read it from [`GpuGeom::fcn`]
//!   (the role [`Role::Fcn`]). A mesh without coupled faces binds the ordinary face centres there, so every other case is
//!   bit for bit what it was. The drive of a periodic channel by a fixed pressure gradient
//!   ([`MomentumSource::uniform_force`](crate::sources::MomentumSource::uniform_force)) is a uniform source of the momentum
//!   equations; the drives that hold a bulk velocity or a flow rate adjust the gradient from the flux of every iteration
//!   and stay on the CPU (named by [`Simple::gpu_blockers`](crate::simple::Simple::gpu_blockers)).
//! * **Large-eddy simulation** ([`GpuLes`]): WALE and Smagorinsky (with the van Driest damping next to walls) from the velocity
//!   gradient, the wall distance and the nearest wall face of each cell the host finds once; no transported field. The wall
//!   treatment is the SST's wall state (all-y+). The convection of momentum that a scale-resolving model
//!   selects ([`crate::scale_resolving::convection`]: central for LES) is the device's `convection(Convection::Central)`. The dynamic
//!   Smagorinsky model filters over the neighbours of every cell and stays on the CPU.
//! * **Detached-eddy simulation** ([`GpuDes`], inside [`GpuTurbulence`]): SST-DES, SST-DDES and SST-IDDES: the length-scale
//!   factor of the k equation's destruction, the shielding function, the LES region and the upwind weight of the hybrid
//!   convection of momentum (the weight of one update acts in the next momentum assembly, as on the CPU). In a free-surface
//!   run ([`GpuTwoPhase`]) the momentum is convected by the low-dissipation scheme away from the interface and by the VOF
//!   solver's own scheme in the interface cells and their neighbours ([`FvDevice::convection_split`]).
//! * **Time statistics.** [`GpuSimple::add_statistics`] reads the velocity and pressure back and adds them on the host with
//!   the CPU's own [`TimeStatistics`](crate::stats::TimeStatistics): one read-back per sample, which `every N steps` makes
//!   cheap, and the CPU's arithmetic, so the statistics need no second implementation.
//! * Tests: `gpu_les` (a periodic laminar channel, the 16 x 24 x 16 LES channel with WALE and Smagorinsky, the statistics, the
//!   refusals) and `gpu_des` (the three variants on a channel, the closed sloshing box of `vof_scale` through [`GpuTwoPhase`], the
//!   round trips, the refusals); the example `gpu_les_bench` times the coarse 48 x 64 x 48 channel.
//!
//! The kernels name their buffers by *role* (the owner array, the face areas, the first input, ...):
//! each role has one binding number and a kernel's layout holds only the roles it uses, so no
//! kernel binds more than 13 storage buffers. The device's limit per stage (the adapter's own
//! limits are requested; the WebGPU default of 8 would be too few) is checked when a pipeline is
//! made, with an error that names the kernel.
//!
//! Not on the device: rotational and non-conformal coupled faces, `ddt_moving` (the old volumes), `LduMatrix::freeze` (overset
//! couplings), and vector fields' boundary conditions (the CPU has none; the flow solver keeps the
//! velocity as three scalar fields).
//! The geometry and operator arrays are not cut into chunks: a vector over the faces is one
//! binding of three planes, so at 128 MiB per binding a mesh has at most about 5.6 M faces in 64-bit
//! numbers (11 M in 32-bit), and the upload says so when it does not fit.
//!
//! # The phase fraction (work package 6b)
//!
//! [`GpuAlpha`] is [`crate::vof::alpha`] on the device: [`advance`](GpuAlpha::advance),
//! [`advance_substeps`](GpuAlpha::advance_substeps) and [`advance_divergent`](GpuAlpha::advance_divergent) (the
//! bounded compressive scheme of [`InterfaceScheme`](crate::vof::InterfaceScheme), HRIC or CICSAM or upwind, the
//! Zalesak limiter, the CPU's sub-cycling and its [`AlphaStats`](crate::vof::AlphaStats)), the cells' and the
//! free surface's Courant numbers ([`cell_courant`](GpuAlpha::cell_courant),
//! [`interface_courant`](GpuAlpha::interface_courant): a two-pass reduction and one scalar read back) and the cells
//! at the free surface. The flux is a face array on the device (as [`GpuSimple`] holds it), α a [`GpuField`] with its
//! boundary values and conditions, the mean α flux of the step an array the mass flux of a momentum equation takes.
//! [`GpuMixture`] makes the mixture density and viscosity of [`Phases`](crate::vof::Phases) from α, for the cells and
//! the faces, and the mass flux ρ_air F + Δρ F_α. A sub-step is 6 dispatches with the limiter (4 without it and with
//! upwind: see the head of the `alpha` module); the number of sub-steps is decided on the device from the
//! Courant number, each sub-step does nothing when it is not needed, and a step is **one submission and one
//! read-back** (of the statistics) when the host's expectation of the count (the count asked for, else the last
//! step's) is not below the device's. The 64-bit answers are the CPU's to round-off (the tests compare alpha, the alpha flux and
//! the boundary values over 20 to 24 steps with sub-stepping on hexahedra, graded and skewed hexahedra, tetrahedra,
//! polyhedra and triangles: equal to the last bit on the software device, 1e-12 allowed), the volume balance is
//! 1e-16, and 32-bit numbers agree to 1e-4 (on triangles the scheme amplifies a rounding error of 1e-7 to 1e-4
//! within a revolution, so the 32-bit runs on them are shorter: see the `gpu_alpha` tests). Not on the device: the
//! multi-fluid transport, the Lee and cavitation sources around α (the divergent form is), and the CPU's
//! `relax_alpha` and the forcing zones. The example `gpu_alpha_bench` times both.
//!
//! # The two-phase step (work package 6c2)
//!
//! [`GpuTwoPhase`] is [`TwoPhase::step`](crate::vof::TwoPhase::step) on the device, in the order of the CPU's step: the phase
//! fraction ([`GpuAlpha`] with the BDF2-extrapolated flux), the mixture ([`GpuMixture`]), the momentum matrices with the
//! conservative time term and the variable-step BDF2 correction, the gravity flux, the optional momentum predictor,
//! the PISO correctors on p_rgh (non-orthogonal corrections, the level pinned where no patch fixes it, atmosphere and
//! hydrostatic-outlet patches), outer iterations with relaxation, and the k-ω SST model ([`GpuTurbulence`]). The case is
//! built and filled on the host; [`GpuTwoPhase::new`] checks [`TwoPhase::gpu_blockers`](crate::vof::TwoPhase::gpu_blockers) (a refusal names what the device does
//! not have: a moving mesh, overset constraints, cavitation, heat, more than two fluids, physics zones, surface
//! tension, rotating zones, forcing zones, wave inlets, a liquid outside a
//! pressure boundary, the turbulence models but k-ω SST, and level gravity without its module), uploads the mesh
//! and the state ([`GpuTwoPhase::load`]), and [`GpuTwoPhase::to_host`] brings the state back, so a run can go from the CPU to the
//! device and back at any step (BDF2's previous level and the mass-error monitor go with it). The gravity flux is
//! [`GravityFlux`]: `Plain` (the CPU's with `Settings::level_gravity` off) or `Level`, the level potential of a free
//! surface from a module that implements [`LevelGravityPlan`] (`GpuLevelGravity`; [`GpuTwoPhaseOptions::level_gravity`]
//! makes it for a case with the setting on, which is refused without it).
//!
//! A step is one submission and one read-back for the phase fraction (the old levels, the Courant numbers, the boundary
//! values, the transport and its statistics: the control block of [`GpuAlpha`] is what comes back), and for every
//! pressure solve one (Jacobi CG) or two (the multigrid cycle) with the assembly of the corrector before the first
//! block of iterations and the correction after the last in the same submissions ([`SolveAround`]); the report's
//! sums come back with the last solve's scalars. Each solve's first block of iterations is sized from what the same solve
//! of the step before needed ([`FvDevice::expect_iterations`]). The 64-bit steps equal the CPU's to the tolerance of the
//! linear solves when both take them to the same residual (`Settings::corrector_rel_tol` and `predictor_rel_tol` are the
//! 0.01 the CPU's correctors and predictor had built in, now settings): 1e-10 and better over the dam break, standing waves,
//! channels with an inlet level and a hydrostatic outlet, distorted hexahedra and polyhedra with non-orthogonal
//! correctors, three dimensions and the SST model; 32-bit numbers agree to 1e-3 (a few percent in the air of cut
//! cells in violent flows: see the `gpu_twophase` tests). The example `gpu_twophase_bench` times the CPU and both precisions.
//!
//! # A towing-tank run (work package 6d)
//!
//! What the `kcs` example (a ship hull in a tank, the hull locked) asks of the solver every step is on the device too:
//! damping zones (the CPU's implicit sink `σ (u - target)` in the momentum matrix and source, with the zone's rates
//! uploaded once and the target a step constant) and a frame acceleration (the body force ρ a per unit volume),
//! [`GpuTwoPhase::set_patch_velocity`] (the inlet ramp: a queued write of the patch's face values),
//! [`GpuTwoPhase::set_damping_target`], [`GpuTwoPhase::set_frame_acceleration`], and the numbers a step loop reads:
//! [`GpuTwoPhase::courant`] and [`GpuTwoPhase::stable_dt`], [`GpuTwoPhase::auto_alpha_substeps`], the maximum speed
//! in the step's report, [`GpuTwoPhase::mass_error`] and [`GpuTwoPhase::water_volume`], and the force on named wall patches
//! ([`GpuTwoPhase::set_force_patches`], [`GpuTwoPhase::wall_force_parts`]: the CPU's `wall_tractions`, the pressure
//! `p_f S` and the viscous `μ_w (u_c + ∇u_c·t - u_b)/d_n |S|` with the wall viscosity of the turbulence model,
//! summed over the patches' faces by two reduction kernels).
//!
//! The force and the Courant numbers of the state the step ends with are computed in the step's last submission (after the
//! last pressure solve, or after the turbulence step) and copied to the staging buffer that the solver's scalars come
//! back in, so reading them costs no submission and no read-back of its own, and the step's `courant`, `force` and
//! `stable_dt` are plain reads of what came with the step (the `gpu_twophase_kcs` tests count it: the same submissions
//! and read-backs with and without a force patch set). Called before the first step or after a `load`, the numbers are
//! computed on demand with one blocking submission. `to_host` is needed only where a file is written (the VTU output,
//! a restart, a failure diagnosis). Per-phase times of a profiled step: [`GpuTwoPhase::phase_times`] (the `outputs`
//! field is the force and Courant kernels).
//!
//! The `kcs` example takes `--gpu` (64-bit numbers where the device has them) and `--gpu-f32` with `--fixed`, builds the case
//! as the CPU run does, makes the [`GpuTwoPhase`] once and loops with the device calls above; a case it refuses (the
//! names are [`TwoPhase::gpu_blockers`](crate::vof::TwoPhase::gpu_blockers)) runs on the CPU with the reasons printed.
//! The fields come to the host only for a VTU file, a restart file and the end of the run (`to_host`); the log lines'
//! diagnostics that read them (the surface cell of the time step, the hull's wall cells, the water balance, y+) are
//! printed on the device only with `KCS_GPU_DIAG`. `--steps N` ends a run after N steps and `--gpu-profile N` times every
//! N-th step phase by phase ([`GpuTwoPhase::phase_times`]); the run's last lines are the milliseconds per step, the
//! per-phase means and the host's cost per step ([`stats`]).
//! Not on the device: forcing zones (wave making), wave inlets, a force on more than one set of patches at a time, and
//! the force of single faces (the traction field of a VTU file comes from the host after a `to_host`).
//! The `gpu_twophase_kcs` tests run the pattern of the example (inlet ramp, hydrostatic outlet, damping zones, a
//! submerged body whose wall is split into a wet and a dry patch, level gravity, the SST model with wall functions,
//! the adaptive step with α sub-steps) on hexahedra, polyhedra and prism layers with Euler and BDF2 in both precisions
//! against the CPU, step by step.
//!
//! # Latency (work package 5a)
//!
//! On a discrete GPU the time of a small solve is not arithmetic: every submission, every wait for
//! a read-back and every compute-pass boundary is a driver round trip (tens of µs, more under
//! D3D12 on top of Vulkan layers), and a kernel on a coarse level of 100 unknowns costs its launch.
//! This work package cut those counts, and nothing else: the answers are the ones before. The counts
//! are kept per thread ([`stats`], [`reset_stats`], [`GpuStats`]: submits, waits for read-backs,
//! compute passes, dispatches, buffer writes), so a test or a benchmark shows what a solve or an
//! iteration costs on any device, a software one included (`gpu_latency` tests them).
//!
//! * **Krylov kernels** ([`DeviceMethod`], see the `krylov` module). The scalar step after a
//!   reduction (`alpha = rho / (p, Ap)` and the like) is the tail of the reduction's last pass,
//!   and the first pass of a reduction is part of the vector or matrix kernel before it
//!   (`k_vmul_dot`, `k_axpy_l1`, `k_spmv_dot`, ...). Partial sums are the same, so the results are
//!   bit for bit the unfused ones. A CG iteration with Jacobi is 8 dispatches (was 14), BiCGStab
//!   14 (was 25).
//! * **The coarse levels of the AMG cycle** (see the `amg` module): the levels of at most
//!   [`DEFAULT_FUSE_ROWS`] unknowns (and the dense coarsest solve) are one dispatch of one workgroup
//!   that runs their whole part of the cycle, W visits included, with barriers between the steps. A
//!   zero start and the first colour of the first sweep of a level are one dispatch as well.
//!   [`Fuse`] switches them off for comparison (`--unfused` in the benchmarks).
//! * **One submission and one wait per solve.** The start of a solve (the residual `r0`, the norm and
//!   the decision that it is already converged) is made on the device, in the same submission as the
//!   first block of iterations, which is as long as the solve before in the same array took, and a
//!   few more ([`FvDevice`] keeps that history per solution array): a solve that needs no more
//!   iterations than predicted costs one submission, one wait and no buffer write. A prediction that
//!   is too short costs one more wait (with the next block queued before it is read), never a
//!   different answer: iterations after the convergence are switched off on the device.
//! * **Batched solves** ([`FvDevice::solve_with`], [`SolveJob`], [`SolveAround`]): the three
//!   momentum solves run side by side on their own workspaces (lanes) in one submission with one
//!   read-back, with the assembly of their matrices before them and the work that needs their
//!   solutions (the SIMPLEC coefficients, the pressure matrix) after them, in the same submission.
//!   The `after` plan is encoded again after every block of iterations, so it has to be repeatable:
//!   a plan that reads a boundary value and then rewrites it gives another answer the second time,
//!   and [`GpuSimple`] restores the values it overwrites at the start of its plans. A solve with
//!   the AMG preconditioner on a device matrix is two submissions and two waits (the first
//!   brings back the coarsest matrix for the host's inverse and the rebuild decision), and
//!   several of them run in turn.
//! * **The V cycle is the GPU's default** ([`crate::amg::AmgSettings::gpu`], used by
//!   [`Preconditioner::Amg`], [`Preconditioner::auto`] and [`GpuSimpleOptions`]): per iteration a V
//!   cycle has fewer dispatches than W or F on the levels above the fused part (the fused part
//!   makes the W visits of the small levels free), and it takes more iterations, so the
//!   comparison is the total: with one level above the fused part (up to about 6 000 cells) W is as
//!   cheap per iteration and wins by iterations; at 20 000 cells they are equal; at 110 000
//!   cells V needs 1 650 dispatches for a solve to 1e-8 and W 2 300 (the gap grows with the
//!   levels). The CPU's default is not changed (W). The GPU's hierarchy also stops at 128
//!   unknowns ([`crate::amg::AmgSettings::GPU_MAX_COARSE`]) instead of 500: the iterations are the same
//!   within one or two and the host's dense inverse of the coarsest matrix, which is done
//!   between the two phases of a device solve, is an order of magnitude cheaper (it grows with the cube of the size). `W` and `F` stay
//!   selectable with [`crate::solve::set_amg_settings`] and in [`GpuSimpleOptions`].
//!
//! Counts per SIMPLEC iteration of the cavity (software device, 64-bit, the solves of the
//! production controls, `gpu_simple_bench --iters 4`), before and after:
//!
//! | mesh | submits | read-backs | passes | dispatches | writes | dispatches per CG iteration |
//! |------|---------|------------|--------|------------|--------|-----------------------------|
//! | 12³, before | 39.0 | 14.0 | 28.0 | 707 | 14.0 | 21 (W) |
//! | 12³, after | 5.0 | 5.0 | 15 | 512 | 4.0 | 9 (V) |
//! | 20³, before | 40.8 | 15.8 | 29.8 | 1470 | 14.0 | 62 (W) |
//! | 20³, after | 5.0 | 5.0 | 15 | 668 | 4.0 | 15 (V) |
//!
//! The five read-backs are the momentum solves' one and two for each of the two pressure solves
//! (the coarsest matrix for the host's inverse, then the convergence scalars). The linear
//! iteration counts rose with the change of cycle (the pressure solves of the 12³ cavity: 5 to 7
//! each) and the dispatches still fell by a third to a half. What is not done: the coarsest
//! inverse on the device (it would take the pressure solve's first read-back away), and the
//! precomputed inverse of the least-squares gradient's 3 × 3 matrices.
//!
//! # The level gravity flux (work package 6c1)
//!
//! [`GpuLevelGravity`] is the CPU's `TwoPhase::level_gravity_flux` on the device: for every cut cell
//! (`1e-10 < α < 1 − 1e-10`) the local level of the horizontal plane that holds the water of the cell and of its face
//! neighbours above and below (`cut_level` and [`group_level`](crate::vof::init::group_level): regula falsi with the
//! Illinois step on the water volume, every cell of the group clipped exactly by the plane, on any cell shape), then on
//! every internal face the flux `(Φ_n − Φ_o) |S|²/(d·S) rAUf` of the hydrostatic potentials of the two cells for the face's
//! level (the mean of the cut cells' levels, or the α = ½ crossing between the centres). Two kernels, `k_lg_level` (the
//! cut cells of a workgroup are gathered into its first threads by a scan in shared memory: no atomics, and a thin
//! free surface through a large mesh does not leave warps running for one cell in thirty) and `k_lg_face`, encoded into
//! the caller's command encoder ([`GpuLevelGravity::plan`]) or as a [`Plan`] to append ([`GpuLevelGravity::steps`]):
//! no submission, no read-back, the bind groups made once per set of buffers. The groups, the cells' height ranges and
//! the volumes of the tetrahedra the clipping decomposes each cell into are made on the host once per mesh (the device
//! holds no points). A group lives in private arrays of at most [`LEVEL_MAX_GROUP`] distinct cells: a mesh with a larger
//! one is refused by naming the cell. Not on the device: overset (frozen) cells, which the CPU's `cut_level` treats
//! as boundaries; gravity zero (use the plain gravity flux). The tests (`gpu_levelgrav`) compare the flux with the
//! CPU's on flat, tilted, curved and slotted surfaces and noisy fields over hexahedra (uniform, graded, skewed,
//! rotated), tetrahedra, polyhedra and prisms with gravity along an axis and tilted: 3e-15 of the largest face flux in
//! 64-bit numbers, 5e-7 in 32-bit numbers; a flat surface gives every cut cell its plane's height (1e-14 of a cell
//! height in 64-bit numbers) and the balanced flux of that plane. The example `gpu_levelgrav_bench` times both.
//!
//! # The mixed-precision pressure solve (work package 7)
//!
//! A pressure equation of a free-surface flow (the p_rgh equation with a density ratio of 800) has to be solved to a
//! 64-bit tolerance, which a solver that runs entirely in 32-bit numbers cannot reach (its residual stops at about
//! 1e-7: the `--gpu-f32` run of the `kcs` example does not reproduce the CPU on the hull). Most of the time of such a
//! solve is the multigrid cycle that preconditions the CG, and the cycle is bound by the bytes it moves, so
//! [`DeviceMethod::PcgAmgMixed`] keeps everything that decides the answer in 64-bit numbers (the matrix, the solution,
//! the residual and the recurrences of the CG, the dot products, the stopping rule of [`crate::solve`]) and runs only
//! the cycle, `z = B r`, in 32-bit numbers on a 32-bit copy of the matrix and a 32-bit hierarchy. It stops on the
//! 64-bit residual, so the tolerances of the 64-bit solve (1e-12 in the examples' pressure solves) are the same ones,
//! and the answer agrees with the 64-bit cycle's solve to the tolerance, not to 1e-7. The CG is the flexible one
//! (Polak-Ribiere), because the 32-bit cycle is a symmetric operator only to the rounding of its arithmetic.
//!
//! The conversions are two kernels per iteration (the residual down, the correction up), and the cycle is scaled by the
//! residual's 1-norm that the CG's last pass left on the device, so that the 32-bit numbers are of order 1/n whatever
//! the units of the equation (a source scaled by 1e-30 and by 1e30 takes the same iterations). The 32-bit side is a
//! [`Work`] of the 32-bit kernels on the same mesh and device (the topology buffers are the 64-bit workspace's, nothing
//! is uploaded twice); its hierarchy is the one of "The AMG preconditioner for matrices on the device" in 32-bit numbers,
//! its structure made from the 32-bit copy of the first matrix and kept by the same rule. The coarsest matrix is made
//! exactly symmetric and its diagonal is rebuilt in 64-bit numbers from the row sums before it is factorised
//! (a closed domain's coarsest matrix is singular, and the rounding of its 32-bit entries must not make it look
//! otherwise: without that the correction of a singular problem carried a constant many times too large).
//!
//! What it costs on the host is what the 64-bit cycle costs: the same submissions and read-backs per solve (the first
//! solve one more compute pass and two buffer writes: the conversion and the side's set-up) and per step or
//! iteration of the flow solvers, the iterations of a solve within a few of the 64-bit cycle's (the flexible CG, the
//! rounding of the 32-bit cycle). What it costs on the device is three more dispatches per iteration where the two
//! hierarchies have the same levels (the two conversions and, for the flexible recurrence, a vector copy: 12 against 9
//! and 18 against 15 in the examples' V cycles; the 32-bit hierarchy may fuse more of its coarse levels than the
//! 64-bit one and then has fewer: 33 against 42 in one W-cycle case) and 0.65 to 0.95 of the memory (the hierarchy
//! alone 0.54 to 0.76, plus the 32-bit copy of the matrix and the cycle's vectors). The cycle moves 0.6 of the bytes of the 64-bit
//! cycle by the model of `Work::mixed_cycle_bytes`; an iteration as a whole, with the CG's 64-bit passes and the
//! conversions, moves roughly three quarters of the 64-bit iteration's (an estimate from the model). Whether
//! that is faster on a given card is for a run on the card to say, and it is the ratio of the 64-bit and 32-bit rates
//! of the arithmetic that sets how much the 64-bit CG's passes keep it back: nothing here was timed on a real GPU.
//!
//! Where it is wired: `FvDevice::solve` and `solve_with` take `DeviceMethod::PcgAmgMixed(settings)` like `PcgAmg`
//! ([`DeviceMethod::amg`] makes either from a `bool`), and so do `GpuTwoPhaseOptions::pressure` and
//! `GpuSimpleOptions::pressure`; the examples `gpu_solve_bench`, `gpu_twophase_bench` and `gpu_simple_bench` take
//! `--mixed` (one more row in 64-bit numbers, with the host's counts and the hierarchy's memory), and `kcs` takes
//! `--gpu-mixed` (the `--gpu` run with the mixed-precision pressure solve; it excludes `--gpu-f32`). The default is
//! unchanged: [`DeviceMethod::PcgAmg`]. In a 32-bit workspace there is nothing to mix, and `PcgAmgMixed` solves as
//! `PcgAmg` does. Limits: the 32-bit copy of the matrix holds the matrix's own entries, so they have to be in the range of
//! 32-bit numbers (an entry above 3e38 would be infinite, one below 1e-38 is lost; the units are free within that:
//! the test `the_matrix_may_be_in_other_units` takes the same iterations for the equation multiplied by 1e-20 to 1e20,
//! and a pressure matrix of 1/density coefficients is nowhere near the range's ends; the set-up of a new structure refuses a
//! non-finite entry of the 32-bit copy as unsuitable, the solves that keep the structure do not check);
//! the 32-bit side takes its memory besides the 64-bit hierarchy's if both methods are used on one workspace; a
//! matrix that is not an M-matrix of the AMG's kind is refused as for `PcgAmg` (the callers fall back as they do for it).
//! The tests (`gpu_mixed`, and the `mixed_` variants of `gpu_twophase` and `gpu_simple`) are in the 64-bit tolerances:
//! see the file headers.
//!
//! # Where the time of an AMG-PCG iteration goes, and what can be done about it (work package 8a)
//!
//! **The profile.** The example `gpu_amg_profile` (module `prof`: [`AmgProfile`], [`Work::profile_amg_iteration`]) makes a
//! pressure-like matrix (a box of hexahedra with a coefficient jump of `--jump`, 800 by default, or `--mesh kcs`: an octree
//! mesh of a box in a tank with two prism layers), solves it with the 64-bit cycle and with the mixed-precision solve, and
//! prints, for one CG iteration, one row per kernel and level: dispatches, the time of one and of all of them (replayed alone,
//! `--reps` repetitions in one compute pass, the slope between two repetition counts, so the submission cancels; on the GPU's
//! timestamp queries where the adapter has them, else on the host's clock), the model's bytes and the rate they imply, the sum of the rows
//! against the whole iteration replayed (what is not the kernels' own time), and the time of an empty dispatch replayed (the floor:
//! what the launch and the barrier before the next dispatch cost whatever the kernel does). It was run on the software device
//! only; **its times are not a GPU's**. What it says there is what the program is made of (below). The times are for the card.
//!
//! **What an iteration is made of** (a box of 120 cubed = 1.73 M cells, jump 800, V cycle with `AmgSettings::gpu()`, tolerance
//! 1e-10; 7 levels, the last two fused; colours 2, 2, 2, 8, 10 on the five unfused levels of the 64-bit hierarchy): 67 dispatches in
//! the 64-bit solve (59 of the cycle, 8 of the CG), 70 in the mixed one; the dispatches of a level are `2 c + 2` for `c` colours (6 on the
//! three fine levels, 18 and 22 on the next two), so that the two coarse unfused levels, which have 2 % of the entries,
//! are 40 of the cycle's 59 dispatches. A KCS-like octree mesh with prism layers of 1.2 M cells has 104 in the mixed solve
//! (the real KCS case of the brief: 128).
//!
//! **What was done, each optional and off by default** (every one of them leaves the default program as it was):
//! * `AmgSettings::smoother = Smoother::Chebyshev { degree, ratio, fuse_prolong }` (`Smoother::chebyshev(d)`): the levels above
//!   the fused coarse part smooth with a Chebyshev polynomial in `D⁻¹A` instead of colour sweeps: one dispatch per degree and
//!   no colour list ("The Chebyshev smoother" in the `amg` module). A level is `2 d + 2` dispatches, 3 for `d = 1` (the prolongation
//!   fused into the post step), against `2 c + 2`.
//! * `AmgSettings::fuse_convert`: in the mixed-precision solve, the conversion of the correction up, the copy of the old `z` of the flexible CG
//!   and its two dot products are one kernel (`m_up_dot2`): two dispatches and 24 bytes a cell less, the same numbers (tested: the same
//!   iterations and final residual to the last bit, the answers equal to 1e-14; on the software device they are equal bit for bit).
//!
//! What they gave, counted on the software device (the iterations are the arithmetic's, the dispatches and the model's bytes the
//! program's; the model counts the cycle's and the CG's passes per iteration, the gathers of neighbours' values taken from the cache):
//!
//! | 120³ box, jump 800, V | iterations | dispatches | model MiB | | iterations | dispatches | model MiB |
//! |---|---|---|---|---|---|---|---|
//! | | *64-bit cycle* | | | | *mixed* | | |
//! | Gauss–Seidel (default) | 98 | 67 | 1295 | | 122 | 70 | 1031 |
//! | + `fuse_convert` | | | | | 122 | 68 | 991 |
//! | Chebyshev 1 | 114 | 24 | 1009 | | 141 | 27 (25 with `fuse_convert`) | 842 (802) |
//! | Chebyshev 2 | 83 | 39 | 1688 | | 104 | 42 (40) | 1249 (1210) |
//! | Chebyshev 3 | 75 | 49 | 2329 | | 93 | 52 | 1637 |
//!
//! | KCS-like, 1.2 M cells, mixed, V | iterations | dispatches | model MiB |
//! |---|---|---|---|
//! | Gauss–Seidel (default) | 118 | 104 | 631 |
//! | + `fuse_convert` | 118 | 102 | 604 |
//! | Chebyshev 1 (+ `fuse_convert`) | 131 | 24 (22) | 544 (517) |
//! | Chebyshev 2 | 110 | 36 | 785 |
//! | Chebyshev 3 | 98 | 44 | 1014 |
//!
//! On the matrices of the tests (`gpu_smoother`: Poisson on hexahedra, tetrahedra and polyhedra, pinned Neumann, 4:1 and 40:1 flat
//! and graded cells, jumps of 800 and 1000, the p_rgh matrices of a dam break and a standing wave) the polynomial of degree 2 takes
//! 0.7 to 0.9 of Gauss–Seidel's iterations when nothing is fused (the smoother on every level but the coarsest), degree 3 0.55 to
//! 0.8, degree 1 1.0 to 1.2; with the coarse levels fused as by default, where only the larger matrices have a level to smooth,
//! degree 1 takes 1.0 to 1.06. Both reach the 64-bit tolerance and the same answer to 1e-10.
//!
//! **What the model says about time, and what it does not.** The iteration of the brief's measurement (5.5 ms for the 64-bit and
//! 4.3 ms for the mixed solve of a 1.73 M cell box, 81 dispatches) is not told apart by the V cycles alone: with the CG's passes counted
//! in the bytes (about 360 MiB of the box's 1295, from the profile's model) the 64-bit and the mixed iteration fit the bytes alone at 245 GB/s,
//! with only the cycle's bytes counted (the brief's 920 and 579 MiB) a cost of 28 µs a dispatch and 300 GB/s; the W cycle (599 more dispatches, 14.6 ms
//! more, about 0.7 GiB more bytes) says the dispatches cost about 20 µs each. If a share `f` of the iteration of
//! Gauss–Seidel is the dispatches and the rest the bytes at one rate, the relative time of a solve (iterations times the time
//! of an iteration) of the 120³ box is, from the table: Chebyshev 1 0.91 / 0.81 / 0.71 for `f` = 0 / 0.2 / 0.4 in the 64-bit solve and 0.94 / 0.84 / 0.74
//! in the mixed one (0.90 / 0.80 / 0.70 with `fuse_convert`); Chebyshev 2 1.10 / 0.98 / 0.86 and 1.03 / 0.93 / 0.82; Chebyshev 3 1.38 / 1.21 / 1.05 and
//! 1.21 / 1.08 / 0.95; `fuse_convert` alone 0.96 to 0.97; on the KCS-like case Chebyshev 1 0.96 / 0.82 / 0.68 (0.91 / 0.77 / 0.64 with
//! `fuse_convert`). `f` is what the empty-dispatch floor of the profile (the time of an empty dispatch times the dispatches, over the
//! iteration) measures on the card; the brief's own numbers put it at 0.3 to 0.4 for the box (20 to 28 µs, 81 dispatches, 5.5 ms)
//! and about a quarter for the KCS (24 µs, 128 dispatches, 12 ms).
//! These are predictions of a two-term model fitted to three numbers, not measurements: the replayed levels' data stay in the
//! cache of a card, the polynomial's out-of-place steps and its direction vectors are in the byte model but the model does not know
//! the cache, and the gathers of the neighbours may cost differently in the two smoothers. A card decides.
//!
//! **Other findings of the counts** (64³ box, mixed): the coarsest level at most 512 unknowns instead of the GPU's 128 takes
//! 57 iterations against 70 with Gauss–Seidel (62 against 72 with Chebyshev 1; the 120³ box 114 against 122, 135 against 141; a
//! 83 k cell KCS-like mesh 55 against 63), the same dispatches, a dense inverse of 1 MiB (32-bit) to read each cycle, and 5 to 9 ms
//! more host time per solve in two of the profile's runs (none in a third) (the inverse on the CPU; this includes the software device's fill, which is not
//! the host's cost on a card): `--max-coarse 512` in the example is the way to see it. The W and F cycles halve the iterations (32 and 33 against 70, 64³ box)
//! at four times the dispatches (196 and 203 against 46) and 1.45 to 1.7 times the bytes; with the Chebyshev degree 1 the W cycle
//! is 35 iterations of 78 dispatches and 182 MiB, which is fewer dispatches (2730 against 3220) and fewer bytes (6.2 GiB against 10.7)
//! in all than the V cycle of Gauss–Seidel (70 iterations of 46 and 156 MiB; the model's bytes are the iteration's, the CG's
//! passes included): the example prints these totals. `--fuse-rows` 512 to 4096 changes nothing on that box; with none fused (0) it
//! takes 20 dispatches more (66 against 46) and 65 iterations against 70.
//!
//! **Not done.** Colour-contiguous numbering of the rows (so that a colour's rows are a contiguous range and the sweeps read
//! `start`, `ei` and `b` in order, without the colour list's indirection) was analysed and not made: it permutes the level's
//! structure, the fine level's vectors in and out and the coarse levels' value fill; the Chebyshev smoother does not use a colour list at all. Workgroup
//! sizes other than 256 and vector loads were not tried (nothing in the counts decides them; a card does). The `kcs` example has no
//! `--gpu-profile-kernels` table: `gpu_amg_profile --mesh kcs` makes the pressure matrix of such a mesh
//! (the profile is of the pressure solve alone). Nothing here was timed on a real GPU.
//!
//! # What a two-phase step spends outside the pressure solves (work package 8b)
//!
//! The step of [`GpuTwoPhase`] was counted before it was cut. [`kernel_stats`] gives the dispatches of every kernel name
//! that the plans of a thread encoded since [`reset_kernel_stats`], with the bytes of the model of `FvDevice::traffic`
//! (every array a dispatch binds once, a face array of a boundary-face or inner-face kernel at its share of the faces, the
//! face arrays that a cell reads in a gather twice, a kernel over a list of cells at its share of the cells; no cache, so
//! an upper bound of the traffic and silent about the arithmetic); [`GpuTwoPhase::plans`] lists the plans of a step with
//! the runs of each; the bench `gpu_twophase_bench --kernels` prints the dispatches, copies and modelled MiB of every phase
//! of a profiled step and a table of the kernels with the replay time of each (`--reps`, as `gpu_simple_bench` does) and
//! the rate against the model, and `--case kcs` makes a mesh of the pattern of the towing-tank case (octree cells, prism
//! layers on a hull patch, SST, level gravity). The solves' own programs are counted in `gpu::stats()` only: of the
//! 5242 dispatches of a step on the pattern at n = 16 (38011 cells), 4934 were the pressure solves'.
//!
//! What the count found, and what was done about it:
//! - The least-squares gradient (19 calls per step, the largest item at 287 MiB of 1370) made the 3 x 3 matrix of every cell
//!   again in every call, with a division per face. The matrix is the mesh's (and the empty patches'), so the device keeps
//!   the weighted difference of every face and the inverse of every cell's matrix ([`FvDevice::grad_least_squares`],
//!   kernels `k_ls_wd`, `k_ls_inv`, `k_grad_lsi`): a gradient is three multiply-adds a face. They are made by two dispatches
//!   when the first gradient asks, [`FvDevice::refresh_geometry`] (and [`GpuTwoPhase::refresh_geometry`]) makes them again in
//!   place for a mesh whose geometry buffers changed, and a field with other empty patches than the mesh's, a binding too
//!   small for the arrays, or [`FvDevice::lsq_kept`] off give the old kernel. Kept by default in 64-bit numbers only: in
//!   32-bit numbers the stored inverse rounds differently from the solve of the matrix and took the pressure of the
//!   boundary-layer test of `gpu_transient` from 2.8e-3 to 3.5e-3 from the CPU's (its tolerance 3e-3); with 64-bit numbers
//!   the two agree to 1e-14 (`kept_least_squares_geometry`).
//! - After the boundary values were brought up to date with the first gradient the turbulence model made the whole gradient
//!   again for k and ω (and for the velocity of a single fluid); only the cells with a boundary face on a patch that is not empty can
//!   differ ([`FvDevice::grad_least_squares_again`], `k_grad_lsl`: each call over the list of the cells that have such a face).
//! - The p_rgh matrix's coefficients (zero, Laplacian, gather, 4 arrays cleared) were assembled for every one of the 6
//!   pressure solves of a step with the same face values: they are made once per outer iteration and the source they leave is
//!   the base of the others (`matrix_once`, `matrix`; the pin of a closed domain is split in two, `k_pin` modes 1 and 2;
//!   `k_tp_psrc` reads the base). The numbers are the same ones.
//! - The k and ω equations assembled two matrices of zero, upwind convection and Laplacian only for their boundary source:
//!   [`FvDevice::plain_boundary_source`] (`k_plain_src`) makes that source in one dispatch, the same numbers.
//! - The force reconstruction (`k_tp_recon_i`) reads the faces' areas and the inverse of the cells' matrices it kept, and the
//!   forces after turbulence reuse the model's velocity gradients (the same inputs).
//!
//! The counts of the plans of a profiled step (kernel dispatches, then the modelled MiB), before and after, on a software
//! device (nothing here was timed on a real card):
//!
//! | case | dispatches | copies | MiB model |
//! |---|---|---|---|
//! | pattern of the towing tank, n = 16, 38011 cells, SST, level gravity, 3 correctors, 1 non-orthogonal | 308 to 255 | 18 to 19 | 1369.5 to 1105.0 |
//! | tank 64 x 64, SST, 1 non-orthogonal | 274 to 221 | 17 to 18 | 325.4 to 256.3 |
//! | tank 24 x 24 x 24, no model, no non-orthogonal | 165 to 151 | 14 to 15 | 219.0 to 202.6 |
//!
//! They are from before the forces on slanted faces and the friction of thick liquids went in (2026-12-25): a step has some
//! more since.
//!
//! In the pattern case, by phase (dispatches, MiB): momentum assembly 57 and 259 to 57 and 248, pressure assembly 84 and 439
//! to 49 and 301, turbulence 81 and 376 to 63 and 250, the correction 49 and 117 to 49 and 128 (the kept inverse reads
//! more and computes less), the phase fraction 33 and 167 and the outputs 4 and 12 unchanged. The answers are the
//! same ones: the tests of the CPU comparisons are unchanged, and the bench's difference from the CPU of the pattern case
//! (7.3e-9 at n = 8) and of the tank with SST (1.9e-8 at n = 40) are the same as before.
//!
//! Counted and not done:
//! - The three momentum components share their off-diagonals and, where the conditions are the same, the diagonal: about
//!   4 % of the bytes, for an assembly that would then differ by component; not done.
//! - The kernels of the correctors that bind many arrays (`k_tp_hbya`, `k_tp_askew`, `k_tp_ddtcorr`) are held to the 13
//!   storage buffers a stage may bind: `k_tp_ddtcorr` binds 13, and one kernel for the three components of `k_tp_hbya`
//!   needs more than a stage has.
//! - The kept inverse for the phase fraction's gradient (`k_a_grad`, 3 calls, 45 MiB) was tried and left out: it needs the
//!   boundary values in a dispatch of its own, which makes 7 dispatches a sub-step where `gpu_alpha` counts 6, for the matrix
//!   it saves.
//! - Host round trips: 16.5 submissions and read-backs per step on the pattern at n = 4: one for the phase fraction, two
//!   for each of the 6 pressure solves (the multigrid cycle reads the coarsest matrix back for its inverse, then the
//!   convergence scalars) and one for the turbulence solves, the rest the first blocks of a solve that were too short. The
//!   two reads of a solve belong to the solver's two-phase start (`amgdev.rs`) and were not changed; the phase fraction's
//!   submission, the only one before the pressure solves, was not merged into theirs.
//! - The kernel of the level gravity flux (`k_lg_level`, one dispatch) took 11 % of the replay time of the plan kernels on the
//!   software device at n = 4: much arithmetic for few bytes, which a card with a slow 64-bit rate would show in the
//!   "momentum assembly" phase whatever is done about the bytes. Not touched (its file belongs to work package 6c).
//!
//! # The Eulerian two-fluid solver (work packages E1 to E10)
//!
//! [`GpuTwoFluid`] is [`TwoFluid::step`](crate::eulerian::TwoFluid::step) on the device (`eulerian.rs`, `eulerian.wgsl`, kernels `k_eu_*`;
//! the model is `docs/models/eulerian-multiphase.md`). The case is built on the host as always
//! and handed over: [`GpuTwoFluid::new`] uploads the mesh, compiles the kernels and loads the state, [`GpuTwoFluid::load`] and
//! [`GpuTwoFluid::to_host`] move a state either way (a checkpoint, a host step from the device's state, the fields for output), and
//! [`GpuTwoFluid::step`] takes one time step with the volume fractions, velocities, pressure and fluxes staying on the device.
//!
//! * **On the device, work package E1**: closed boxes (wall, slip and symmetry, and empty patches), laminar flow, one bubble or particle
//!   diameter at constant densities, the five drag laws (Schiller-Naumann, Ishii-Zuber, Tomiyama with its three contaminations, Wen-Yu,
//!   Gidaspow) with the packing limit's growth of the drag, virtual mass with its convective parts, the first step's projection of the
//!   starting fluxes, the sub-cycled volume-fraction transport (the monotone drift flux, the count of sub-steps decided on the device),
//!   the momentum operators of both phases, the partial elimination of drag, the phase-weighted pressure equation with the level of
//!   the pressure held in cell 0, three pressure correctors, and the statistics of the step (Courant number, volume fractions, the
//!   continuity error, a non-finite flag).
//! * **On the device, work package E2** (the open boundaries and the ledger): inlets, pressure outlets and degassing surfaces, see
//!   "The open boundaries" below.
//! * **On the device, work package E3** (the lateral forces and the time-step control): the lift force (none, a constant coefficient, or
//!   Tomiyama's), Antal's wall lubrication, [`GpuTwoFluid::max_dt`] and [`GpuTwoFluid::courant`], see "The lateral forces and the
//!   time-step control" below.
//! * **On the device, work package E4** (the turbulence): the k-ω SST model of the continuous phase, Sato's bubble-induced viscosity, the
//!   turbulent dispersion of Burns and of Lopez de Bertodano, and the continuous phase's eddy viscosity in the dispersed phase, see "The
//!   turbulence of the continuous phase" below.
//! * **On the device, work package E6** (the population balance's transport): the size classes of a population balance carried with the
//!   dispersed phase, with the inlets' own class shares, and the Sauter mean diameter of every cell in the interphase forces, see "The size
//!   classes of a population balance" below.
//! * **On the device, work package E7** (the population balance's sources): the break-up and the coalescence of the classes, Luo and
//!   Svendsen's and Prince and Blanch's kernels and the two constant ones, with the dissipation rate of the turbulence model, see "Break-up
//!   and coalescence of the population balance" below.
//! * **On the device, work package E8** (the heat between the phases): the temperatures of both phases and the interphase heat, with the
//!   implicit upwind convection and the conduction of each phase, the five thermal conditions of the patches, the Nusselt number of Ranz and
//!   Marshall or a constant one, and the exchange of heat integrated over the step, in 64-bit numbers (and with the mixed-precision pressure
//!   solve), see "Heat between the phases" below.
//! * **On the device, work package E9** (the expanding gas): the dispersed phase as an ideal gas whose density follows the absolute pressure and its
//!   temperature, its mass carried with the dispersed volume flux, the dilatation and the compressibility in the pressure equation, the pressure's level
//!   held in the cell highest against gravity where no outlet holds it, the degassing surface's level flux with the expansion in it, the bubbles'
//!   diameter that follows the density; with or without the population balance, the heat and the SST model; in 64-bit numbers, with the mixed-precision
//!   pressure solve and (without heat) in 32-bit numbers, see "Expanding gas" below.
//! * **Refused by name** ([`TwoFluid::gpu_blockers`](crate::eulerian::TwoFluid::gpu_blockers); [`GpuTwoFluid::new`] returns an `Err` that lists them,
//!   one entry each, and says to run the case on the CPU: what the case has and, in brackets, the setting to change and what to put there). What stays
//!   on the CPU by design says so in its entry ("stays on the CPU: ..."): any turbulence model of the continuous phase other than the plain k-ω SST (the
//!   k-ε family, Wilcox's k-ω, the detached-eddy and large-eddy variants), the SST's curvature correction, quadratic constitutive relation
//!   and rough walls, and periodic faces or interfaces. A limit of the device is named with the limit: more than [`NC_MAX`] (64) size classes of a
//!   population balance and, where it has a break-up or a coalescence kernel, more than [`POP_SRC_MAX`] (40), and thermal conditions that do not fit
//!   the case's patches or hold a number the device cannot take (the heat's table). By the precision it is built in and not by the case, heat
//!   between the phases in 32-bit numbers is refused by measurement (see the decision table), and a mesh whose face vectors do not fit one buffer of the
//!   driver by its size ("The final wording of the refusals" below has every text). Each later
//!   package of the port lifts its own entries from the list (package E1 refused the inlet, outlet and degassing patches too, and package E2
//!   lifted them; package E1 and E2 refused the lift force and the wall lubrication, and package E3 lifted them; package E1 to E3 refused
//!   every turbulence model, bubble-induced turbulence, turbulent dispersion and the continuous phase's eddy viscosity in the dispersed
//!   phase, and package E4 lifted the k-ω SST with those three; package E1 to E4 refused 32-bit numbers ([`Precision::F32`]) and
//!   [`DeviceMethod::PcgAmgMixed`], and package E5 lifted both: precision is a choice of how the solver is built, not a feature of the
//!   case, so it is not in the list; package E1 to E5 refused every population balance, package E6 lifted the ones with neither
//!   break-up nor coalescence, and package E7 the four kernels; package E1 to E7 refused heat between the phases and package E8 lifted it, in
//!   64-bit numbers; package E1 to E8 refused the gas that expands with the pressure and package E9 lifted it, with or without heat and the population
//!   balance, in 64-bit and in 32-bit numbers where there is no heat). A stopping rule or a first-choice budget that cannot work is refused by name as well
//!   ([`GpuTwoFluidOptions`]).
//! * **The step**: the transport (one submission, one read-back of the control block: the host encodes the last step's count of
//!   sub-steps plus one, each guarded on the device by `k < n`, and asks for more in a second submission only when the guess was
//!   low), then three correctors, each one [`FvDevice::solve_with`] whose first submission assembles the equation (the drag, virtual mass
//!   and viscosity of every cell, the operators of the phases with their boundary shares, the elimination, the predicted fluxes, the
//!   pressure matrix with its source and pin) and whose last one corrects the fluxes, the boundary pressures and the velocities. A
//!   step costs the host 7 to 8 submissions and as many read-backs (the transport's and the three solves' own), on a column of 120 cells
//!   as on one of 2000, and one more of each with turbulence (the solves of k and ω) and one more of each with heat between the phases (the two
//!   solves of the temperatures, work package E8); since work package E5 each corrector's solve is sized by
//!   the iterations the same corrector needed in the step before, which makes it 7 and 8 in steady state without heat (8 and 9 before), see below.
//! * **The kernels** bind at most [`MAX_BOUND_ARRAYS`] (13) arrays each, the limit of storage buffers a stage may bind on every device
//!   (the two velocities of both phases are packed in one array of six planes, the drag and virtual-mass factors in one of eight, the
//!   operators' sources and diagonals in planes of one array each); [`widest_kernel`] reports the widest this process built (the first of the kernels
//!   with 13 to be built: `k_eu_gas` since work package E9; `k_eu_gasadv`, `k_eu_force`, `k_eu_opcell` and `k_eu_pface` bind 13
//!   too, and [`kernel_bindings`] gives every kernel's number). A phase's operator is three kernels (faces, boundary faces, cells) that gather in increasing face order, so its sums are the
//!   CPU's, operation for operation. [`FvDevice::laplacian`] makes the pressure matrix from the face coefficient without the factor
//!   |S|²/(d·S), which it applies itself (diagonal the sum of the coefficients, off-diagonals their negatives, the CPU's convention).
//! * **Agreement with the CPU**, measured on a software Vulkan device (lavapipe, 64-bit numbers), `fv/tests/gpu_eulerian.rs`: the five
//!   drag laws (16016 values, both kinds of dispersed phase, with and without a packing limit, the fraction from 0 to beyond the limit,
//!   the slip speed from 0 to 100 m/s) to 1.8e-15 relative; the transport from the state of settling sand after five CPU steps with the
//!   same sub-step count (1, 3, 8, 24) and every fraction and mean flux equal to the last bit; the assembly of a corrector (every array
//!   of the operators, H, the elimination and the pressure matrix) to 1.1e-15 of its largest entry against a reference formed in the test
//!   from the CPU's formulas; one pressure correction from a common state to 1.7e-12 (fluxes), 2.8e-14 (pressure) and 4.6e-13
//!   (velocities); a swarm of bubbles for 40 steps to 9.2e-13, sedimenting sand for 100 steps to 1.1e-10 (the CPU's own pressure solves stop at
//!   an absolute residual of 1e-12), a column of 2000 cells with the multigrid-preconditioned solve for 10 steps to 8.2e-12, bubbles
//!   that stick to the walls for 30 steps to 9.5e-13, a distorted three-dimensional box of 160 cells under a tilted gravity for 20 steps
//!   to 6.5e-12. The CPU tests' own assertions hold on the device's state (the swarm's slip within
//!   1e-6 of the drag law's, each phase's volume to 3e-15, nothing clipped). **Not measured:** the speed on a real graphics card (lavapipe
//!   times mean nothing). The pressure matrices of the tests below 128 unknowns are solved directly by the multigrid set-up (one
//!   level); the 2000-cell column has several.
//!
//! ## The open boundaries (work package E2)
//!
//! * **What runs** (the CPU's formulas, `eulerian/mod.rs`): an *inlet* brings its patch's velocities and fraction (the mixture flux at the
//!   patch's fraction is its fixed flux, the phases' fluxes through it are the patch's own); a *pressure outlet* holds the pressure (a
//!   fixed value of the pressure field, so that the matrix needs no pin: the pin of cell 0 stays for a case without an outlet), predicts
//!   its fluxes from its cell's HbyA and weights the phases by the cell's fraction going out and the patch's coming back in (`k_eu_afb`
//!   decides it from the mixture flux of the last correction, as `TwoFluid::face_alpha` does); a *degassing surface* lets the dispersed
//!   phase out with its cell's velocity (never in) and the continuous phase cross it as the level flux of a surface that swells or
//!   settles, which a case without a pressure outlet shares over the surface by the continuous fraction of the cells (by area where
//!   there is none) from five sums over the boundary faces (the dispersed phase's outflow, the inlets' inflow, the level weight, the
//!   area and the gas's expansion, zero until the gas is on the device: `k_eu_bstar`, `k_eu_bsum`, `k_eu_lvl`, `k_eu_bfix`). The
//!   kernels of the three kinds are separate (`k_eu_obnd` and `k_eu_fout` for the outlets, `k_eu_bstar` and `k_eu_bfix` for the other
//!   two) so that none binds more than 13 arrays; the kinds of the boundary faces and their patches' fractions are two planes of one
//!   array (`ik`, role `Ik`) that every kernel that needs them binds in the same place.
//! * **The ledger**: the boundary faces' part of a sub-step (`k_eu_abnd`) books what crosses in per-face accumulators, in and out split by
//!   the sign of the face's flux in each sub-step as the CPU's ledger does (the dispersed phase's, the continuous phase's through the
//!   inlets, outlets and walls, and the continuous phase's through the degassing faces as the level flux in and out); the last
//!   submission of the transport sums them over the faces in a tree of fixed shape (no float atomics) into the control block, which the
//!   host reads anyway, and the host adds them to [`GpuTwoFluid::ledger`]. [`GpuTwoFluid::volumes`], [`GpuTwoFluid::holdup`] and
//!   [`GpuTwoFluid::imbalance`] are the CPU's (a submission and a read-back each); [`GpuTwoFluid::to_host`] fills the ledger and the level
//!   flux (`TwoFluid::level`, public and hidden for it). A step costs the same 7 to 8 submissions and read-backs as before.
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_open.rs`: the bubble column of
//!   `a_bubble_column_holds_up_what_the_slip_says` (8 x 32 cells, a sparger in the floor, a degassing top, 60 steps) has fields equal to
//!   5.6e-10 or better at steps 1, 5 and 60 (the largest, the continuous phase's flux relative to its own largest entry, is the
//!   CPU's linear-solver tolerance: a device that solves to 1e-15 still differs by that much in one correction), the hold-up equal to
//!   7.8e-16, the six entries of the ledger to 1.2e-14 of what crossed and the level flux to 1.2e-14, and each phase's volume is what the
//!   ledger says to 3e-15 of what came in (the CPU test's bound is 1e-12); the same column open through a pressure outlet 60 steps to 5.2e-10 (hold-up 1.8e-14, ledger 6.1e-11); gas in the water
//!   from the start so that the surface degasses 3.9e-10; closed but for a degassing top 2.3e-12; settling sand under an outlet that is
//!   fed both ways 7.0e-11; a distorted three-dimensional box with a sparger, a degassing side and an outlet (and, closed at the top,
//!   without the outlet) under a tilted gravity 20 steps to 5.7e-12; a column of 2000 cells, both ways, 10 steps to 1.5e-10 with the
//!   multigrid cycle. The stages from one state: the transport with the boundary fluxes of both signs, one to 108 sub-steps, twice in a
//!   row, fractions and fluxes of every face equal to the last bit and the six ledger entries to 1.3e-14; one correction for each kind of
//!   boundary (and the outlet fed both ways, and a degassing surface that is all gas, shared by area, and one with a billionth of
//!   water) to 6.7e-11 in the fluxes and 1.5e-12 in the pressure, the level flux to 3e-16 and the five sums of the level flux to 2e-16
//!   of the CPU's formulas formed in the test. The CPU tests' own assertions hold on the device's state: the longer run of the column
//!   (to t = 4 s) holds up 0.02012 against the drift-flux balance's 0.02008, and what came in left or is held up to 3e-15 of what came in.
//!   Where the pressure solve falls back from the multigrid cycle to Jacobi after a block of iterations of a corrector has run, the
//!   assembly runs again and the outlets' weighting of the phases (`k_eu_afb`) can be formed from the fluxes the failed attempt left, not
//!   the last correction's: a case of its own that the CPU does not have and the tests do not reach.
//!
//! ## The lateral forces and the time-step control (work package E3)
//!
//! * **The lift force** is the CPU's block of the first loop of `TwoFluid::correct`, term for term: `-C_L alpha_d rho_c (u_d - u_c) x (curl u_c)`
//!   on the dispersed phase and the opposite share on the continuous one, with the curl from the least-squares cell gradient of the
//!   continuous phase's velocity (the gradient arrays now exist for the lift force as well as for the virtual mass: the continuous phase's
//!   when either is on, the dispersed phase's for the virtual mass only). `C_L` is the pair's [`LiftModel`](fluidcraft_case::eulerian::LiftModel):
//!   none, a constant, or Tomiyama's, `min(0.288 tanh(0.121 Re), f(Eo_d))` below `Eo_d = 4` and `f(min(Eo_d, 10.7))` above, with the slip
//!   speed's Reynolds number formed on the device from the cell's own slip and `Eo_d` (the Eotvos number of the bubble's largest
//!   horizontal size) set on the host once. The 64-bit shaders have no `tanh`: the prelude's `rtanh` (made of `exp`) loses its relative
//!   accuracy at small arguments, so `eu_tanh` uses the series of `tanh` below 0.1 and `rtanh` above.
//! * **Antal's wall lubrication** takes the distance to the nearest no-slip wall and the unit normal away from it that the host computed
//!   (`TwoFluid::wall_y`, `wall_n`, public and hidden for it), uploaded once at construction in four planes of one array (`wall4`; a cell of
//!   a case without a no-slip wall has the distance 0 there, where the CPU has infinity, and the force is skipped).
//! * **The kernel** (`k_eu_force`) binds 12 arrays: the six velocity components (`u6`), the factors of the drag and virtual mass (`pair8`),
//!   the three gradient arrays of the continuous phase's velocity and the three of the dispersed phase's, the volume fraction, `wall4`,
//!   and the six force planes (`f6`); its eight constants (the densities, the diameter, the viscosity, the constant lift coefficient,
//!   `Eo_d` and Antal's two) are one scalar block, and three integers say which of the three forces are on. It binds the same arrays
//!   whatever the case: a gradient array the case does not need is bound to any array of the right kind and not read. Without a force
//!   on it is not dispatched at all and `f6` stays zero, as before. The kernel does the CPU's additions in the CPU's order.
//! * **The time step** is controlled on the device. `k_eu_cstat`, the statistics kernel of a step's last correction, makes a second plane,
//!   the Courant number of the fluxes at a step of 1 s (`TwoFluid::courant(1.0)`: half the larger of the two phases' summed volume fluxes
//!   over the cell's faces, the faces of empty patches left out, over the cell's volume), which is reduced to its largest into slot 13
//!   of the control block that the step reads back anyway. [`GpuTwoFluid::max_dt`] is the CPU's: the Courant setting over the larger of
//!   that number and the speed hint over the smallest cell spacing (`TwoFluid::speed_hint` and `h_min`, which [`GpuTwoFluid::load`] takes
//!   from the host). After a step it costs nothing (no submission, no read-back); on a state that was loaded, or after a single correction,
//!   it costs one submission and one read-back, once ([`GpuTwoFluid::courant`] is the same number at a step of `dt`). Everything
//!   [`StepStats`](crate::eulerian::StepStats) carries (the Courant number of the step, the sub-steps, the pressure solve's residuals
//!   and iterations, the range of the fraction, the continuity error) comes from the step's one read-back of the control block; a step still costs
//!   7 to 8 submissions and read-backs.
//! * **The fields**: [`GpuTwoFluid::to_host`] fills everything the laminar case's list of fields needs (`FieldSource::names`: the velocities,
//!   the pressure, both fractions, the slip velocity, the interphase drag force and the mixture density come from the fractions, the
//!   velocities, the pressure and the drag force it forms from the last correction's own velocities), and the pressure force on the walls
//!   (`EulerianRun::wall_force`, which needs the boundary pressures only and stays on the host). The turbulent viscosity, the kinetic
//!   energy and the bubble-induced viscosity come with the turbulence (work package E4, below), the Sauter mean diameter and the
//!   interfacial area density of a population balance with its classes (work package E6, below), the temperatures of both phases and the
//!   interphase heat transfer with the heat (work package E8, below), the gas's density, mass, dilatation and compressibility with the expanding
//!   gas (work package E9, below: the dispersed phase's density and the Sauter mean diameter of the cells, which follow it, are derived from the gas's
//!   density as the host's `pair_at` does).
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_forces.rs`: the three lift models
//!   (2941 values: constants of both signs, Tomiyama's for bubbles from 0.2 to 20 mm, three viscosities and three surface tensions, the
//!   slip speed from 0 to 100 m/s, every branch of the model in play) to 1.7e-15 relative; the assembly of a corrector from a swirling flow
//!   (the forces, the operators, H, the elimination and the pressure matrix, against a reference formed in the test from the CPU's formulas)
//!   to 3.9e-15 of each array's largest entry for the twelve combinations of virtual mass, lift model and lubrication, bubbles that stick
//!   to the walls and bubbles that slip, a box without a no-slip wall, and a distorted three-dimensional box under a tilted gravity; one
//!   pressure correction from there to 2.0e-13 in the fluxes, 3.0e-12 in the pressure and 1.2e-13 in the velocities. The bubble columns
//!   of `eulerian_drift_flux.rs` (8 x 32 cells, a sparger in the whole floor, a degassing top, bubbles of 6 mm, the lift force of Tomiyama's
//!   model, which pushes bubbles of this size towards the middle, and Antal's lubrication) for 100 steps at both superficial velocities:
//!   fields to 3.6e-12 at steps 1, 5 and 100, the hold-up to 7.9e-15, its 5 x 8 profile to 5.2e-13, the ledger to 1.3e-14, every field
//!   of the case's list to 2.7e-12 and the pressure force on the walls to 3e-15 N; the same steps without the two forces end 36 % (the
//!   profile) and 100 % (the liquid's velocity) away, so the forces are in play. With the forces off the column is one-dimensional and the
//!   CPU's to 1.8e-10 in 60 steps (the eighths of the width differ by 5e-4 in their hold-up, the wall layer of the liquid). A constant lift
//!   coefficient and Tomiyama's in a distorted three-dimensional box of 160 cells under a tilted gravity (the lateral force on the bubbles
//!   has all three components, 63, 13 and 24 % of its size) for 20 steps to 4.3e-12, the force on the walls to 2e-15 N. The CPU test's
//!   own assertions hold on the device alone, with the device's own time-step control (6 s, 411 and 467 steps): the hold-up is 7.0 % and
//!   8.5 % below Zuber and Findlay's with Ishii's constants (the CPU test allows 12 %) and 7.8 % and 10.3 % below the drag law's own balance
//!   (it allows 15 %), equal to the CPU run's to 1.2e-13, its state to 1.5e-10, the time steps of the two controls to 1.6e-12 of each other,
//!   what came in left or is held up to 7e-19 m3.
//!   `max_dt` of the device is the CPU's to the last bit on a state at rest with an inlet (the speed hint decides), on a developed column (the
//!   fluxes decide, and with the hint far below and far above), and on a state with fluxes a few hundred times the real ones on the empty
//!   faces (counting them would make the Courant number about 400 times larger); after each of the steps of the runs it is the CPU's to
//!   3.7e-13 (the two solvers' states differ by the solves' tolerance).
//!
//! ## The turbulence of the continuous phase (work package E4)
//!
//! * **What runs** (the CPU's formulas, `eulerian/mod.rs`; the plain k-ω SST is the one model): after the last corrector the update of
//!   `TwoFluid::update_turbulence`, [`GpuTurbulence`] (the code of the single-phase SST of [`GpuSimple`]) advancing k and ω by one Euler
//!   step of the step's `dt` with the mixture flux and the continuous phase's velocity of the last correction and the continuous phase's
//!   molecular viscosity. `store_old` of k and ω runs once per step in the first corrector's first submission (the CPU does it after the
//!   transport; the first step's projection stores once more, the same values, which an Euler term does not see), and the eddy viscosity is
//!   held through the three correctors, as on the CPU. The turbulence is made from the host's model by
//!   `GpuTurbulence::from_turbulence_as_given`, a second way in next to `from_turbulence`: it keeps the velocity's boundary values as the case
//!   holds them, where the plan of the single-phase solvers forms them from the gradient and takes the gradient again, which the two-fluid
//!   solver on the host does not do (the two differ on a mesh whose faces are not normal to the lines between the cells; the single-phase,
//!   two-phase and LES solvers are unchanged).
//! * **The viscosities**: `k_eu_pair` forms `nu_c = (molecular + nut) + nu_bit` and `nu_d = molecular (+ nut when Settings::dispersed_turbulent)`
//!   with Sato's `nu_bit = bit alpha d |u_r|` from the corrector's own velocities (it is not in the turbulence's equations, and it is added
//!   without a turbulence model too, as on the CPU, where a laminar case may set it; the dispersion and the eddy viscosity of the dispersed
//!   phase need a turbulence model on both sides); they stay in
//!   planes 4, 5 and 6 of `pair8`, whose eight planes are full. `k_eu_bnu` forms the viscosity of the momentum flux through each boundary
//!   face (`nub`): on a no-slip wall the turbulence's `wall_nu`, the wall treatment's (`TwoFluid::viscous`), elsewhere the owner cell's
//!   `nu_c`; `k_eu_opbnd` takes it from there. The kinds of the boundary faces (`ik`) gained a third plane, 1 on a no-slip wall.
//! * **The turbulent dispersion**: `k_eu_dcell` forms Burns' `nut / sigma / max(1 - alpha, 0.2)` or Lopez de Bertodano's
//!   `C rho_c k / (K / alpha)` in every cell (the drag per fraction from the drag kernel's own formulas; the continuous fraction's floor is
//!   the CPU's `TD_ALPHA_C_FLOOR`) from the eddy viscosity, k and the fractions and velocities at the start of the transport, and `k_eu_dface`
//!   the face's weighted mean times |S|^2/(d.S) (`dcf`), both in the transport's first submission, once per step as the CPU does.
//!   `k_eu_rate` adds `2 D |S|^2/(d.S)` to the rate of a face and `k_eu_aface` subtracts `D |S|^2/(d.S) (alpha_N - alpha_P)` from its flux in every
//!   sub-step, so the count of sub-steps is decided from the same rate as the CPU's.
//! * **The step**: the statistics of the end of the step (`k_eu_cstat` and its reductions) and the read-back of the control block ride on the
//!   read-back of the turbulence's solves, not on the last corrector's, so a turbulent step costs one submission and one read-back more
//!   than a laminar one (the k and ω solves run side by side in one submission, with the assembly of both matrices before them and the
//!   floors and the eddy viscosity after them: 9 against 8 on the test column), and `max_dt` after a step still costs nothing. The new
//!   arrays are `nub` (one number per boundary face), `dcell` and `dcf`; a case without turbulence or dispersion makes them one number long.
//! * **Binding counts**: no kernel binds more than 13 arrays as before (`k_eu_opcell` and `k_eu_cstat` 13; new or changed: `k_eu_dcell` 11,
//!   `k_eu_rate` 12, `k_eu_aface` 11, `k_eu_opbnd` 12, `k_eu_bnu` 5, `k_eu_pair` 5); the control slots 14, 15 and 31 are still free.
//! * **The fields**: [`GpuTwoFluid::to_host`] fills the eddy viscosity, k, ω and the wall state of the host's turbulence and the bubble-induced
//!   viscosity; [`GpuTwoFluid::load`] takes a host state with turbulence (a state of another turbulence setting than the device was built for
//!   is an error).
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_turb.rs` (the turbulence's own solves
//!   taken to the tightest tolerance on both sides, as the production stopping rule, a tenth of the initial residual, ends the two
//!   at different iterates): the dispersion's diffusivity of both models over a table of 192 cells (volume fractions from 0 to 1 on both
//!   sides of the floor, eddy viscosities up to 0.5 m2/s, k up to 4 m2/s2, slips up to 20 m/s) equal to the CPU's formula to the last bit in
//!   the cells and to 3.7e-16 on the faces; the transport with it (up to 149 sub-steps, two rounds) the same count, the same fractions to
//!   the last bit and the mean fluxes to 4e-21 of the largest; from a common state of a turbulent column the viscosities of the cells and of the boundary faces (the wall treatment's on
//!   the walls), the operators and H to the last bit, one pressure correction to 7.5e-12 (fluxes), 6.0e-12 (pressure) and 2.0e-13
//!   (velocities), and one update of k and ω to 4.5e-13 (eddy viscosity), 2.0e-14 (k) and 1.4e-13 (ω), the wall state's viscosity to 8.1e-14.
//!   The CPU test's own column (`a_turbulent_column_with_an_outlet_runs_and_keeps_its_gas`: 8 x 32 cells, k-ω SST, Burns' dispersion, Sato's
//!   viscosity, a sparger, walls, an outlet) for 40 steps on the CPU's time steps: the fields at step 40 to 6.3e-13 (volume fraction),
//!   1.7e-12 (velocities), 5.7e-13 (pressure), 2.7e-11 (the continuous phase's flux, against its own largest entry), 4.3e-12 (eddy
//!   viscosity), 1.2e-12 (k), 7.8e-13 (ω) and 6.6e-13 (the bubble-induced viscosity), the hold-up to 1.1e-15, the ledger to 3.3e-13, each phase's
//!   volume what the ledger says to 8e-19 m3, and the count of sub-steps the CPU's in every step; Lopez de Bertodano's dispersion with a
//!   coefficient of 1 and the eddy viscosity in the dispersed phase (30 steps) 4.6e-13 in the volume fraction and 4.7e-12 in the eddy
//!   viscosity; Burns' with a laminar dispersed phase (20 steps) 3.0e-13 and 5.4e-12; the lift force and the wall lubrication with the
//!   turbulence (30 steps) 5.4e-13 and 8.7e-12; a distorted three-dimensional box (the faces not normal to the lines between the cells) under
//!   a tilted gravity with a sparger, an outlet, a symmetry side and walls (12 steps) 3.2e-13 and 1.9e-12; Sato's viscosity in a laminar
//!   column (15 steps) 2.4e-13 in the volume fraction; a longer run of the 40-step column (120 steps, 2.25 s) 7.5e-13 in the volume
//!   fraction, 1.0e-11 in the velocities and 1.5e-11 in the eddy viscosity at its end. With the production stopping rule of the turbulence's
//!   solves on both sides (the residual down to a tenth of its initial value, reached at different iterates by the two solvers) the 40
//!   steps agree to 8.6e-8 (volume fraction), 9.2e-7 (velocities) and 2.4e-5 (eddy viscosity), with the CPU's count of sub-steps in every
//!   step. The CPU alone shows how much each
//!   model matters: without Burns' dispersion its volume fraction differs by 8.4e-4 after 30 steps, without Sato's viscosity by 5.3e-3,
//!   without the dispersed phase's eddy viscosity by 7.7e-5 and without Lopez de Bertodano's dispersion by 9.2e-5, thousands of times the
//!   tolerance of the comparison (1e-8). A state goes to the host and the CPU goes on from it, and a CPU state with turbulence is loaded
//!   back, to 5e-12. **Not measured:** the speed on a real graphics card, and the number of read-backs per step with the production
//!   stopping rule of a case whose turbulence solves need a second block of iterations.
//!
//! ## Precision, the pressure solver and the cost of a step (work package E5)
//!
//! * **What runs**: [`GpuTwoFluid::new`], [`GpuTwoFluid::with_options`] and [`GpuTwoFluid::from_device`] take [`Precision::F32`] as well as
//!   [`Precision::F64`] (a precision the device lacks is refused with the device's name), and [`GpuTwoFluidOptions::pressure`] may be
//!   [`DeviceMethod::PcgAmgMixed`]. Every kernel, the packing of the arrays, the control block, the ledger's sums and the test helpers work in
//!   both: the two literals that needed the 64-bit range (`1e-300` in Antal's lubrication and in the kernel that shares the level flux over
//!   the degassing surface) are the prelude's `TINY` (1e-30 in 32-bit numbers, 1e-300 in 64-bit ones), and the time step is written into the
//!   control block in the run's own precision. The volume fraction keeps the CPU's floor of 1e-6 (`ALPHA_MIN`), which 32-bit numbers
//!   resolve to 6 percent in `1 - alpha`: it matters only above a gas fraction of 0.999.
//! * **The stopping rules** ([`GpuTwoFluid::default_pressure_controls`], [`GpuTwoFluidOptions::pressure_controls`]): in 64-bit numbers the
//!   CPU's (an absolute residual of 1e-12, at most 2000 iterations), in 32-bit numbers an absolute 1e-7 and at most 1000 iterations. The
//!   residual that a 32-bit conjugate-gradient solve reports is the recurrence's, which goes on falling below what 32-bit numbers resolve:
//!   a tighter rule is reachable and buys nothing (on the packed bed of 400 cells for 150 steps an absolute 1e-9 takes 45 percent more
//!   iterations and 1e-12 takes 110 percent more, and neither agrees better with the CPU: 7.9e-4 at 1e-7, 3.0e-4 at 1e-9, 2.0e-3 at 1e-12),
//!   and a rule relative to the initial residual does clearly worse (a thousandth of it leaves the bed 9.2e-2 away from the CPU's, because the
//!   solves stop where the velocities of the packed cells are still wrong). The linear solves of k and ω (BiCGStab) report a recurrence
//!   residual as well, so the tolerance of the 64-bit comparisons (an absolute 1e-18) is reached in 32-bit numbers too, at more iterations
//!   (the SST column of the comparisons below agrees with the CPU to 3.0e-5 after 40 steps either way, and closer in the first steps: a tight
//!   rule is possible and buys little). What the device uses is the CPU's production rule (a tenth of the initial residual, at most 200
//!   iterations) with the absolute tolerance floored at 1e-7 in 32-bit numbers, far above the CPU's 1e-14: in the SST column the relative
//!   part decides and the floor changes nothing (the CPU's own rule gives the same fields to the last bit); it is there so that the rule never
//!   asks for less than 32-bit numbers hold in fields of order one. The comparisons below take an absolute 1e-7 with no relative part (at
//!   most 400 iterations) unless they say otherwise.
//! * **The mixed-precision pressure solve** ([`DeviceMethod::PcgAmgMixed`]: the 64-bit state with the multigrid cycle in 32-bit numbers as the
//!   preconditioner of a 64-bit flexible conjugate gradient), `fv/tests/gpu_eulerian_f32.rs`: its pressure agrees with the 64-bit multigrid
//!   solve's to 1.3e-13 of its largest entry after each of six steps at a tight tolerance (1e-13; the bound is 1e-8), on a bubble column of
//!   256 cells and on the packed bed of 400, with the iteration counts within one of each other; runs of 20 steps agree with the CPU to
//!   6.2e-12 (a column with a degassing top), 1.4e-11 (with an outlet) and 4.2e-11 (the packed bed), the ledger to 1.4e-13, the hold-up to
//!   2e-15 and the volumes to 5e-15 (the bound is 1e-9). In a 32-bit workspace `PcgAmgMixed` is `PcgAmg`, bit for bit.
//! * **32-bit numbers against the CPU**, the same file, on the software Vulkan device (the fields are the worst over the volume fraction, both
//!   velocities, the pressure, the three flux arrays and, with turbulence, the eddy viscosity, k and ω, each against its own largest entry;
//!   the ledger is the worst of its nine entries against what crossed the boundaries, the hold-up is relative, and the imbalance is the
//!   distance of each phase's volume from what the start and the boundary fluxes say, against the domain's volume): the uniform swarm
//!   (2 x 60 cells, 40 steps) 5.2e-6, hold-up 3.0e-8, imbalance 6.5e-8, its slip within 1e-7 of the drag law's; settling sand (6 x 20, 100
//!   steps) 2.1e-4, imbalance 1.8e-8, nothing clipped; the bubble columns of work package E2 (8 x 32 cells, 60 steps) 3.6e-4 with a degassing
//!   top, 1.8e-4 with gas to start, 7.7e-4 with an outlet, the ledger 1.3e-8 to 1.0e-7, the hold-up 6.6e-9 to 7.1e-8; lift and lubrication of
//!   6 mm bubbles (100 steps) 2.5e-6, the unstable plume without them (jg 0.02 m/s) 5.1e-4, the ledger 5.0e-8; the SST column (40 steps)
//!   3.8e-5 (6.2e-6 with the lift force and the lubrication, 3.3e-5 with the production controls of the turbulence's solves, 3.0e-5 with the solves at an
//!   absolute 1e-18), the ledger 1.6e-7;
//!   the packed bed (400 cells, volume fractions up to 0.617) 1.1e-4 after 60 steps and 7.9e-4 after 150; a column of 2000 cells of sand 1.8e-4
//!   after 10 steps (the absolute 1e-7 is reached by every solve there too). The count of sub-steps is the CPU's in every step of every run.
//!   The 64-bit ledger and volumes are tested with the mixed runs above and in work package E2 (the imbalance 5e-15 or better).
//! * **The multigrid structure's rebuilds** (design risk R2): the host builds the structure of the hierarchy (the aggregation of the matrix and
//!   the dense inverse of the coarsest level) at the first solve of a run and again when more than 3 percent of the matrix's strong
//!   connections turned weak or the other way round (`FLIP_LIMIT`) or the settings changed; [`PressureReport::amg_builds`] counts them per step.
//!   Measured on the 8 x 32 bubble columns (degassing top, outlet, lift and lubrication, SST; 40 steps each, both precisions) and on the
//!   packed bed (400 cells, 150 steps, both precisions): exactly one build, in the first step. The premise of the risk, a face coefficient of
//!   the pressure equation that jumps by 1e3 to 1e6 where sand packs, does not occur in this formulation: the inner faces' coefficient of
//!   the packed bed after 150 steps goes from 9.6e-6 to 2.0e-5 (a factor of 2.1; the test asserts under 20), and beds loaded abruptly, rows of
//!   0.6 beside 0.02, and layers of gas of 0.5 beside 0.001 gave factors of 1.9 and 3.0 at most while this package was prepared, because the
//!   drag couples the two phases' velocities, so that the mixture's mobility follows the density of the mixture and not the dispersed fraction
//!   alone. What does rebuild is a mesh whose cells are twice as tall as wide (12 x 24 cells on 0.08 x 0.32 m): the coupling across a long face
//!   is a quarter of the other's, which is the aggregation's strength threshold (0.25), so the smallest change of the face coefficients moves
//!   connections across it, and the structure is built again in most steps (12 steps measured, a swarm and then gas loaded into it in three
//!   layered patterns: 2, 1, 2, 1, 1, 1, 1, 0, 0, 1, 1, 1 builds, never more than one per pressure solve) while the run keeps agreeing with the CPU's
//!   to 1.6e-10. Cells as tall as wide (10 x 40 on the same box) build once, and so do the tall ones with the threshold at 0.15
//!   (`AmgSettings::theta`). A rebuild costs the host the read-back of the matrix, the aggregation and the upload of the structure, once per
//!   pressure solve at most (three per step, four in the first); what that costs on a large mesh is not measured here.
//! * **The ladder of pressure solvers** ([`GpuTwoFluidOptions`], [`GpuTwoFluid::pressure_report`]): the solve of each corrector goes down three
//!   rungs, the options' choice (the multigrid-preconditioned CG), Jacobi-preconditioned CG and BiCGStab. A method that is refused before its
//!   first iteration (the hierarchy does not suit the matrix or does not fit the device: an `Err` of [`FvDevice::solve_with`]) gives way for
//!   the rest of the run ([`GpuTwoFluid::pressure_fallback`] says why; the assembly runs again in the next attempt's submission); one that
//!   ends without meeting its rule gives way for that solve only, and the next goes on from the pressure the last one left, and a solve that
//!   ends within ten times its rule (nearly converged) is kept as it is, counted as not converged. [`PressureReport`] counts per
//!   step the solves, their iterations, the rungs gone down, the solves that ended unconverged, the method each ended with, the structure
//!   builds and the worst final residual: the flags of the ladder are there, in a type of this solver, and the CPU's
//!   [`StepStats`](crate::eulerian::StepStats) is unchanged. A step whose last rung fails completes with the best pressure it has, as the CPU's
//!   does when its solve ends at its iteration limit, and is flagged. Tested on 10 steps of the packed bed: a multigrid solve given one
//!   iteration (`first_choice_iterations`) falls back to Jacobi CG in all 31 solves and the run agrees with the CPU to 1.0e-11 (4.6e-4 in
//!   32-bit numbers); CG given ten iterations hands all 31 solves to BiCGStab, 2.9e-10; with 30 iterations at most for every method all 31
//!   solves are flagged unconverged (the worst residual 7e-3) and the step completes; a hierarchy refused at its set-up (the host's copy of
//!   the topology is another mesh's) is refused once, the run goes on with CG and agrees to 1e-11.
//! * **The cost of a step for the host** (design risk R2), from `gpu::stats()` on the 8 x 32 column with an outlet over 8 steps after 3 of
//!   warming up: laminar 7.00 submissions and 7.00 read-backs per step in both precisions (803 dispatches in 64-bit numbers, 525 in 32-bit
//!   ones), with the k-ω SST model 8.00 and 8.00 (956 and 677), one submission and one read-back fewer than in work package E4. (Until
//!   2026-12-25 it was 724, 440, 864 and 582: the pressure solves take 57 iterations a step where they took 50, and a corrector has two kernels
//!   more. The counts in the sections below are from before.) A step is one submission for the transport (its read-back carries the ledger) and two for each
//!   pressure solve (the set-up of the multigrid solve, which its coarsest level needs the host for, with the assembly in it, and the block of
//!   iterations with the correction in it), 7; the turbulence's solves add one. The saving is the first block of iterations: the three
//!   correctors of a step need different numbers of iterations (the first starts from the pressure of the step before, the others from a
//!   nearly converged one), and the solver's history of the last solve into the same vector sized all three by the last corrector's count, so
//!   that the first one of the next step needed a second block; [`GpuTwoFluid`] now remembers each corrector's count of the step before
//!   (as [`GpuTwoPhase`] does for its solves), and a solve that went down the ladder leaves no memory. The first step costs 14 or 15 (15 or 16
//!   with k-ω SST: the projection of the starting fluxes and the first build of the multigrid structure); a run whose iteration counts change quickly
//!   (the packed bed) pays one more submission in a step now and then.
//!   **The turbulence's submission is not merged into the last corrector's final one** (the `after` plan of [`FvDevice::solve_with`], which
//!   would make a turbulent step cost what a laminar one does, one submission and one read-back less): the matrices of k and ω are made
//!   from the velocities and fluxes that the last corrector's correction writes in that same plan, and that plan runs again after every block
//!   of iterations of the pressure solve (the host learns whether another block is needed only from the block before), so what is queued
//!   behind the correction would run once per block, not once; the linear solves of k and ω continue from their last iterate in every block (they
//!   are not idempotent, as the correction is), so they cannot sit in a plan that runs again; and a multigrid solve takes a submission of its
//!   own for the set-up of its coarsest level, so k and ω cannot be later jobs of the same call. The saving is one submission and one
//!   read-back per step for new machinery in the solve loop: left undone.
//! * **Where the time of a step goes** ([`GpuTwoFluid::phase_times`], [`EulerianTimes`]): with [`GpuTwoFluid::profile`] set, a step waits for
//!   every phase and times it: the transport, the assembly (the work of the first submission of each solve), the pressure solve, the
//!   correction (the work of its last) and the turbulence. On the software device the 8 x 32 column with an outlet spends, in 64-bit numbers,
//!   4 percent of its step in the transport, 13 in the assembly, 74 in the pressure solve and 7 in the correction (a step of 80 ms); the
//!   turbulence adds 14 ms (15 percent of a step). The phases add up to the step's wall time to 0.5 percent, and a profiled run gives the
//!   unprofiled run's fields to the last bit. The times of a software device say nothing about a card; they show where the work is.
//! * **The decision** (design risk R4): which precision each class of case may use. The differences are those above, on a software device, in
//!   steps of at most 20 ms (1 to 3 s; the expanding gas's runs take steps of 50 to 100 ms over 2 to 4 s, and its deep column steps of up to 1 s over 150 s);
//!   a longer run of a flow that amplifies small differences needs a looser reading.
//!
//!   | Class of case | May use | Measured difference to the CPU | Reason |
//!   |---|---|---|---|
//!   | Dilute bubble column, laminar (a few percent gas: sparger, degassing top or outlet, the uniform swarm) | 32-bit, mixed or 64-bit | 32-bit 5.2e-6 (swarm, 40 steps) to 7.7e-4 (outlet, 60 steps) in every field; hold-up, volumes and ledger 1.0e-7 or better. Mixed 6e-12 to 1.4e-11 (20 steps), 64-bit 1e-9 and better | The pressure matrix is well conditioned (face coefficients within a factor of 3), so 32-bit gives the statistics a column is run for (hold-up, ledger, profiles) and the fields to a part in a thousand over seconds. Compare a field with the CPU or a reference below 1e-3 in 64-bit or mixed |
//!   | Dilute bubble column with k-ω SST | 32-bit, mixed or 64-bit | 32-bit 3.8e-5 in every field including the eddy viscosity, k and ω (40 steps; 3.3e-5 with the production controls of the turbulence's solves); 64-bit 3e-11 (work package E4) | The turbulence's solves keep an absolute floor of 1e-7 in 32-bit numbers (a tolerance of 1e-18 is reachable too and agrees as closely, see above); the eddy viscosity, k and ω come out within 4e-5 of the CPU's |
//!   | Columns with the lift force, wall lubrication or turbulent dispersion | 32-bit while the plume is steady, mixed or 64-bit for pointwise fields of a plume that meanders | Lift and lubrication of 6 mm bubbles 2.5e-6 (100 steps), with SST 6.2e-6 (40 steps). The unstable plume (jg 0.02 m/s, no lateral forces) 5.1e-4 at 100 steps, hold-up 4.2e-8 and ledger 5.0e-8; the column with an outlet grows from 6e-6 at step 20 to 7.7e-4 at step 60 | A meandering plume amplifies any difference in the last bits (about a factor of ten in 20 steps once it starts), so 32-bit holds the statistics and not the trajectory, which 64-bit and mixed hold as far as the CPU's own repeatability goes |
//!   | Bubble column with a population balance (the size classes carried with the gas, no break-up or coalescence), laminar or with SST, lift, lubrication and dispersion | 32-bit, mixed or 64-bit | 32-bit, 30 steps: classes 4.1e-7 (of the largest volume fraction), Sauter diameter 1.9e-7, every field 9.7e-5, hold-up 1.2e-7, ledger 1.5e-6; with SST, lift, lubrication and Lopez de Bertodano's dispersion (20 steps) 2.0e-7, 1.5e-7 and 5.6e-6. Mixed 3.6e-13 (classes, 20 steps), 64-bit 2.2e-13 (classes, 30 steps) and 1.0e-10 (every field) | The classes move with the volume fraction's flux by the same donor rule and are scaled to the cell's fraction in every sub-step, so they add up to it to 2.7e-9 in 32-bit numbers however many sub-steps ran; the Sauter diameter is a ratio of two sums over the classes, good to 2e-7 in 32-bit numbers, where the population moves the flow by 9e-2 (a column whose sparger makes larger bubbles than the water starts with). Compare the classes and the diameter as the volume fraction |
//!   | Bubble column whose population balance breaks up and coalesces (Luo and Svendsen's and Prince and Blanch's kernels or the constant ones, the dissipation rate from the SST's k and eddy viscosity or a floor), laminar or with SST | 32-bit, mixed or 64-bit | 32-bit, SST column of ten classes, 20 steps, with the SST's own dissipation rate and with a floor of 0.3 W/kg: classes 2.6e-7 (of the largest volume fraction), Sauter diameter 2.4e-7, the classes' sum 4.4e-9 off the volume fraction, every field 7.9e-6 (the eddy viscosity, k and ω 3.2e-6), hold-up 2.9e-8, ledger 3.6e-7; the sources alone from a CPU state 1.4e-7 (the dissipation rate 5.2e-8). Cell by cell, 27648 results of random classes (bubbles of 0.5 to 12 mm and of 10 microns to 1 mm, dissipation rates 1e-4 to 50 W/kg, volume fractions 1e-9 to 0.4, 6 to 40 classes, steps of 1 ms to 0.1 s): 27622 within 1e-4 of the cell's volume fraction (the single-kernel sets of the larger bubbles within 8.9e-6, typically 1e-7), 26 (14 different cells) 1e-4 to 2.4e-3 off; the classes' sum within 6.0e-7 of what went in. Mixed 3.6e-13 (constant kernels, 20 steps), 64-bit 3.0e-13 (classes, 30 steps) and 1.4e-11 (every field) | The sources are sums over the classes of one cell and a loop whose steps are a fifth of the fastest loss time, and the classes are scaled to the cell's volume fraction at the end, so the volume is kept to 32-bit round-off whatever happens inside. The number of bubbles in a cubic metre (7.6e14 for 10 microns at a volume fraction of 0.4) and its products stay far below the largest 32-bit number (3.4e38: the squares overflow below bubbles of about 0.3 micron), so the counts are not scaled. The 26 results are cells in which the CPU's own inner loop runs out its 400 steps (tens of W/kg at steps of 10 ms for the larger bubbles, small bubbles at a high volume fraction at 10 ms and 0.1 s) and takes what is left of the step in one explicit step several times the stable one: the round-off of the 32-bit classes grows into 1e-4 to 2.4e-3 there, and the host's own arithmetic in 32-bit numbers is as far from its 64-bit result in the same cells (2.44e-3 against the device's 2.44e-3 in the worst). The column's runs (dissipation rates up to 0.3 W/kg, steps of 20 ms) do not reach the guard. Compare the classes as the volume fraction |
//!   | Heat between the phases (the temperatures of both phases with their convection, conduction, the thermal conditions of the walls and inlets and the exchange of heat; with the flow of any row above, laminar or with SST, with or without a population balance) | 64-bit or mixed (a 64-bit state); **32-bit is refused by name** (`GpuTwoFluid::new`) | 32-bit, measured with the refusal lifted (`GpuTwoFluidOptions::measure_heat_in_32_bit`) on the flowing column of 6 x 16 cells (water at 330 K and air at 360 K coming in to a column at 300 K, at most 30 K of difference): the temperatures 1.2e-4 K from the CPU's after 1 step, 4.6e-4 after 20, 7.4e-4 after 40 and 1.3e-3 after 60 (about 2e-5 K a step); the heat balance (what the walls and inlets brought in against the change of the stored heat) off by 6.3e-2 J, 2.3e-4 of the heat that came in after 20 steps (5.1e-5 after 60 steps, 7.9e-2 J); the SST column over 30 steps 3.6e-4 K at most (3.1e-4 at the end) and a balance of 3.9e-5 (1.5e-2 J); the flow, the classes and the interphase heat as without heat (1.8e-5 and 2.4e-5 in the fields, 5.5e-7 in the classes, 2.4e-5 in the heat). 64-bit: 1e-10 K and better in a stage and 2.8e-10 K after 30 steps, the heat balance equal to the CPU's to 5.3e-12 | The decision asks the temperatures within 1e-3 K and the heat balance within 1e-4 of the heat that came in: the balance fails after 20 steps and the temperatures after 60, and both depend on the length of the run, since the error is a few hundredths of a joule however large the heat is. The temperatures sit near 300 K, where a 32-bit number is 3e-5 K, and every step rounds each cell's temperature and with it its heat (4e6 J/(m3 K) times the temperature) to that spacing: the drift is about one spacing a step. The solves' rule is not the limit (a 32-bit BiCGStab reports a recurrence residual of 1e-13 after 6 and 11 iterations, below what the numbers hold, as the CG of the pressure does). Not tried: the temperatures as differences from a reference, which is another scheme than the CPU's conservative one on absolute temperatures and would not be the CPU's operation for operation |
//!   | Gas that expands with the pressure (`gas_expansion`: an ideal gas whose density follows the absolute pressure and its temperature, its mass carried with the dispersed volume flux, the dilatation and the compressibility in the pressure equation, the bubbles' diameter that follows the density, the pressure's level held in the cell highest against gravity or the degassing surface's level flux with the expansion in it), without heat, laminar or with SST, with or without a population balance, closed, with a pressure outlet or a degassing surface | 32-bit, mixed or 64-bit | 32-bit: the kernels alone 2.5e-7 at the worst (the start of the gas: density 2.0e-7, mass 2.5e-7; the update: volume fraction 1.8e-7, density 2.0e-7, dilatation 1.1e-7, compressibility 1.7e-7; the mass transport 1.4e-7, what crossed the boundary 9.4e-8). The stage from the CPU's state (one step, 6 x 30 cells 6 m deep, the dilatation up to 5e-4 and in the closed column 1.7e-3 1/s): volume fraction 2.6e-7, density 1.8e-7, mass 1.0e-7, dilatation 2.1e-4, pressure 1.7e-5, velocities 1.8e-4, fluxes 4.7e-4, diameters 4.2e-7. Runs of 30 to 40 steps (the closed column with its level held in the top cell, the degassing surface, the classes with the constant kernels, SST with the turbulent kernels): volume fraction 9.7e-7 to 3.6e-6, every field 1.4e-4 to 2.9e-4, pressure 1.7e-5 to 3.0e-5, density 3.2e-7, mass 3.7e-6, dilatation 4.1e-4, classes 1.1e-6, the gas's ledger 8.4e-8, the sub-steps the CPU's in every step, **the gas mass kept to 4.6e-8 of itself at the worst** (the decision asks 1e-6), the volume fraction the mass over the density to 3.7e-9. The deep column of the CPU's test (20 m, 150 s, 158 steps) on the device alone: **the flux of the gas against the pressure ratio** 1.3788 against 1.3871 at 10 m and 2.1799 against 2.2474 at 18 m, **the CPU's own numbers (0.6 and 3.0 percent, the decision asks 5)**, the gas mass kept to 6.3e-8 of itself, the diameters' ratio to 3.6e-7 of `rho^(-1/3)`; step by step against the CPU: volume fraction 8.8e-6, the continuous phase's velocity 7.2e-4 and the dispersed phase's 4.0e-5, pressure 1.4e-4, density 5.6e-7, mass 1.5e-5, the ledger 6.7e-6, `max_dt` 9.3e-6, the sub-steps the CPU's in all 158 steps (the continuous phase's flux, which nearly cancels along the column, 2.1e-2). With the mixed-precision pressure solve (a 64-bit state): the deep column 1.1e-8 in the volume fraction, 5.7e-10 in the pressure, 3.4e-6 in the velocities, 7.6e-15 in the ledger; 64-bit: 1e-13 in a stage to 9.9e-9 (volume fraction) and 3.2e-6 (velocity) after the 158 steps of the deep column, which is the plume's amplification of the differences between the two sides' pressure solves (the CPU's own run with its solves stopped at 1e-12 and at 1e-17 differs from itself by as much, and both sides stopped at 1e-17 end 30 times closer), and 1e-11 and better in the runs of 30 to 40 steps | The density comes from a reference pressure of 1e5 Pa and the pressure the solve leaves, where a 32-bit number is 0.01 Pa apart: a relative 1e-7 in the density, which is what the kernels show. The volume fraction is the gas mass over the density (a ratio, good to a few 32-bit round-offs) and the mass moves by the donor rule with the fluxes: it is kept to 6e-8 of itself over 158 steps, so nothing drifts; the dilatation is the change of the volume fraction over the step plus the divergence of the dispersed flux, a difference that loses three or four of the seven digits of a 32-bit number (a few 1e-8 1/s against 5e-4 to 2e-3), so it is good to 1e-4 to 4e-4 of its largest value, and moves the pressure by 1e-5 and the velocities by 2e-4 and no more. The plume of the deep column keeps the CPU's flux ratios, which are the physics of the density (the pressure ratio), to four digits; the trajectory itself is held to 1e-3 in the velocities and 1e-5 in the volume fraction over 150 s, which the 64-bit and mixed runs hold to 3e-6 and 1e-8 (as far as the CPU's own repeatability goes). Compare a field with the CPU or a reference below 1e-3 in 32-bit numbers and 1e-5 in 64-bit or mixed ones, the gas mass and the flux ratios to 1e-4 in any |
//!   | Gas that expands, with the heat between the phases (the gas's temperature is the heat's `td` of the cell, the heat takes the gas's density and the diameters that follow it) | 64-bit or mixed (a 64-bit state); **32-bit is refused by name** (the heat's refusal, `GpuTwoFluid::new`) | 64-bit, 30 steps of the heated outlet column (water at 330 K, bubbles at 300 K to start with and 400 K from the sparger, the bubbles' temperature moving by 30 K and the water's by 0.13 K): volume fraction 4.3e-13, the temperatures 9.8e-11 K, the interphase heat 3.1e-12; the heated SST column with the turbulent population 7.5e-13, 1.4e-10 K and 6.0e-12; mixed pressure solve, 20 steps with the classes 4.2e-13, 9.4e-11 K. The kernels that read the heat's temperature in 32-bit numbers (the gas's start and update with the refusal lifted) 2.5e-7, as without heat | The refusal is the heat's (temperatures near 300 K are 3e-5 K apart in 32-bit numbers and drift by about 2e-5 K a step, see the row above), not the gas's: the gas's kernels hold in 32-bit numbers with the heat's temperatures as without. A heated column with gas runs in 64-bit numbers or with the mixed-precision pressure solve |
//!   | Packed or settling sand and particle beds (volume fraction above 0.5, towards the packing limit) | Mixed or 64-bit; 32-bit only with the default absolute pressure rule and for statistics | 32-bit 2.1e-4 (a box of sand, 100 steps), 1.1e-4 after 60 and 7.9e-4 after 150 steps of the packed bed (400 cells, 3 s), 1.8e-4 (2000 cells, 10 steps); 9.2e-2 with a relative pressure rule. Mixed 4.2e-11 (20 steps), 64-bit 1.1e-10 (100 steps) | The velocities of packed cells react to what the pressure solve leaves: a loose rule leaves 9 percent. At the absolute 1e-7 the 32-bit bed is within a part in a thousand, but the error grows with time (1e-4 at 60 steps, 8e-4 at 150) and the margin is thin, so the beds that matter use the mixed solve, which has the 64-bit answer |
//!
//!   Nothing in the table is about speed. The speed was measured on a real card with the example of work package E10 ("The benchmark and the final
//!   wording of the refusals" below, an RTX 4070 Ti): 32-bit numbers run a step of the 0.5-million-cell column 2.9 to 3.5 times faster than 64-bit ones
//!   and 2.3 to 2.8 times faster than the mixed solve, which is 1.16 to 1.35 times faster than 64-bit numbers; the measurement did not move the line
//!   between the rows (the agreement draws it).
//!
//! ## The size classes of a population balance (work package E6)
//!
//! * **What runs** (the CPU's formulas, `eulerian/popbal.rs` and `TwoFluid::transport`): the size classes of the dispersed phase are carried
//!   with its volume flux, scaled to each cell's volume fraction, and the Sauter mean diameter of every cell is the diameter of the
//!   interphase forces. A case whose population balance has no break-up and no coalescence is on the device, with up to [`NC_MAX`] (64) classes
//!   (the case file takes 2 to 40) and with inlets that bring bubbles of their own sizes; more classes are refused by name
//!   ([`TwoFluid::gpu_blockers`](crate::eulerian::TwoFluid::gpu_blockers): `a population balance of more than 64 size classes`). Package E6 refused the
//!   four kernels by name, as they move volume between the classes (package E7 lifted that, see below); the CPU's own step with both kernels
//!   none does what the device does (`PopBal::sources` then leaves the classes alone and makes the Sauter diameters). Gas expansion was refused
//!   in this package, so the volume scale of the gas was 1 and the diameter of the forces was the Sauter diameter itself; since work package E9 the
//!   diameter of the forces is the Sauter diameter times the cube root of the cell's volume scale of the gas (`k_eu_d32`, plane 1 of the cells'
//!   diameters), which is 1 without expanding gas.
//! * **The data**: the classes' volume fractions are kept eight to an array, `ceil(classes / 8)` arrays of eight planes of the cells
//!   (class `8 k + j` is plane `j` of chunk `k`; the planes of a last chunk past the last class are zero), so that a kernel works on one
//!   chunk with the eight changes of a cell in registers, and a kernel that needs every class of a cell reads `frac[k][j * nc + c]` for
//!   each. The scratch of a sub-step is one array of eight planes (the donors' class shares, `share`) and one number per cell (the
//!   running total of the classes, `tot`); `dia` holds four planes per cell (the Sauter diameter, the diameter of the forces, and the
//!   Eotvos number of that diameter and of the bubble's largest horizontal size for Tomiyama's lift); `poptab` is the class table (the
//!   settings' diameter, `g |rho_c - rho_d|` and the surface tension, the classes' diameters and volumes, the default shares, each patch's
//!   inlet shares and a flag for the patches that have their own). With `c` classes the population balance takes `8 ceil(c / 8) + 13`
//!   numbers per cell: 29 for ten classes, 77 for 64 (616 MB per million cells in 64-bit numbers for the most it carries, not measured on
//!   a large mesh). The diameters are a separate array (`dia`) and not a plane of `pair8`, whose eight planes are full.
//! * **A sub-step** is, after the fluxes of the volume fraction (`k_eu_aface`, `k_eu_abnd`) and before its update (`k_eu_aupd`),
//!   `k_eu_popshare` (each cell's class shares: the class over the cell's volume fraction, the default shares where that is not above
//!   1e-12) and `k_eu_popadv` (every cell gathers its faces in increasing face order, as the host's loop over the faces does: a flux
//!   takes the shares of its donor, the owner when the flux goes out of it and the neighbour when it comes in; through a boundary face
//!   what flows out takes the cell's shares and what flows in brings the inlet's own shares where the patch is an inlet with a bubble
//!   diameter and the default shares everywhere else; the new fraction is `max(0, fraction + h change / volume)`), once for each chunk, then
//!   after the update `k_eu_renorm` for each chunk (the classes scaled by the new volume fraction over their total, or, where the total is
//!   nothing and there is dispersed volume, the volume fraction times the default shares). The three kernels do nothing in a sub-step
//!   past the count `n` of the control block, as the transport's other kernels. `k_eu_d32` ends the transport (one dispatch for each chunk,
//!   with running sums in `dia`): the Sauter diameter is the sum of the fractions over the sum of the fractions over the diameters, the
//!   diameter of the settings where that sum is not above `TINY`, which is what `population_step` does after the host's transport.
//! * **The forces**: the drag laws (with the Eotvos number of the cell's own diameter), Sato's bubble-induced viscosity, the lift force
//!   (the diameter, and the Eotvos number of the bubble's largest horizontal size for Tomiyama's), Antal's wall lubrication and Lopez de
//!   Bertodano's dispersion (through the drag per fraction) read the cell's diameter from `dia`; a case without a population balance
//!   binds a dummy array there and takes its one diameter and Eotvos number from the constants as before. The kernels bind the same arrays
//!   whatever the case. The transport of a step uses the diameters the step before ended with, as the host does.
//! * **Binding counts**: `k_eu_popadv` binds 12 arrays, `k_eu_popshare` and `k_eu_renorm` 5 each, `k_eu_d32` 3; the three kernels that
//!   gained the diameters are `k_eu_pair` (6), `k_eu_dcell` (12) and `k_eu_force` (13, which was 12); no kernel binds more than 13. The
//!   control slots 14, 15 and 31 are still free (the population took none, and the sources of package E7 took none either).
//! * **The state**: [`GpuTwoFluid::to_host`] fills the host's classes and Sauter diameters (and with them the host's fields "Sauter mean
//!   diameter" and "Interfacial area density"); [`GpuTwoFluid::load`] takes them, with the inlets' shares and the default shares rebuilt
//!   from the host's population balance on every load (a state whose host changed them is the new truth), and the Sauter diameters as the
//!   host has them (they are not made again from the classes). A state with another number of classes or other class diameters, with a
//!   population balance where the device has none or the other way round, is refused by name before anything is written, and says to make
//!   a new [`GpuTwoFluid`].
//! * **The cost of a step** for the host (design risk R2): the same submissions and read-backs per step as without a population balance, 7.00
//!   and 7.00 laminar and 8.00 and 8.00 with SST, in both precisions, and dispatches only. The transport plans the last step's count of
//!   sub-steps plus one (a sub-step the step does not need stops at its first line) and the population adds three dispatches for each
//!   chunk and planned sub-step (the shares, the advection, the renormalisation) and one for each chunk in each run of the plan that
//!   ends the transport (two runs in a step that needed more sub-steps than it planned); the test counts them exactly, from one common
//!   state with 2, 8, 9, 17 and 64 classes (1 to 8 chunks). In the 8 x 32 column with ten classes (two chunks, two sub-steps and so
//!   three planned) that is 20 dispatches in a step: 752 against 732 laminar in 64-bit numbers and 894 against 874 with SST (462 and
//!   606 against 442 and 586 in 32-bit numbers), within the 784 and 924 of work package E4, and the first step costs the same 14 to 16
//!   submissions as without the classes. With [`GpuTwoFluid::profile`] set the classes' dispatches run as submissions of their own so that [`EulerianTimes::population`]
//!   can be told from the rest of the transport: on the software device 2 to 4 ms of a step of 105 to 175 ms in 64-bit numbers and 2 to 7
//!   ms of 80 to 120 ms in 32-bit numbers (2 to 4 percent of a step, up to 6 percent in single steps; the rest of the
//!   transport takes 3 to 11 ms), and the phases still add up to the step's time to 1.3 percent (the test asks for 80 percent).
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_pop.rs`. From one stirred state (two
//!   inlets whose bubbles have other sizes than the phase's, an outlet, a degassing face, fluxes of both signs on every face, cells with
//!   a volume fraction of 1e-14, with none, with none of the classes in it, and full ones that clip) the transport in 64-bit numbers
//!   gives the CPU's count of sub-steps (1 to 108, two transports in a row), and the volume fraction, every class and the Sauter diameter
//!   equal to the last bit (also with 2, 8, 9, 17 and 64 classes), the classes' sum within 6.7e-16 of the volume fraction and the ledger
//!   of what was clipped (7.7e-2 of the volume) to 2e-16; in 32-bit numbers the volume fraction to 9.2e-8, the classes 7.8e-8 (of the
//!   largest volume fraction), the Sauter diameter 3.1e-7 and the sum 1.1e-7. The bubble column of 8 x 32 cells (a sparger of 5.5 mm bubbles
//!   into 3 mm ones, ten classes from 1.5 to 9 mm) for 30 steps on the CPU's time steps: with a degassing top the fields to 5.1e-11 (the
//!   continuous phase's flux, against its own largest entry), the volume fraction 3.5e-13, the classes 2.1e-13, the Sauter diameter 1.8e-14,
//!   the classes' sum 6.9e-18 off the volume fraction, the ledger 1.7e-13 and the hold-up 3.8e-15; with an outlet 1.0e-10, 6.2e-13, 2.2e-13,
//!   4.6e-14, 3.5e-18, 2.8e-11 and 4.9e-15; the same with the mixed-precision pressure solve (20 steps) 6.4e-11 and 3.6e-13; in 32-bit
//!   numbers 6.1e-5 and 9.7e-5 in the fields, 3.2e-7 and 4.1e-7 in the classes, 1.9e-7 and 1.8e-7 in the Sauter diameter, 2.7e-9 and 2.6e-9
//!   in the sum, the ledger 9.3e-7 and 1.5e-6, the hold-up 2.8e-8 and 1.2e-7 (the bounds are 5e-3, 2e-3, 1e-5, 1e-5). With the k-ω SST
//!   model, Sato's viscosity, Tomiyama's lift (the sparger's 7 mm bubbles are past the size where it turns negative), Antal's lubrication and
//!   Lopez de Bertodano's dispersion, 20 steps: 9.6e-12 in the fields, 4.5e-13 in the volume fraction, 6.2e-12 in the eddy viscosity, k and
//!   ω, 3.6e-13 in the classes and 3.6e-14 in the Sauter diameter (the bound is 1e-9 for all, where the fourth work package's longer runs
//!   needed 1e-8 and 1e-7), in 32-bit numbers 5.6e-6, 2.1e-7, 2.4e-6, 2.0e-7 and 1.5e-7. In a distorted three-dimensional box of 160 cells under a
//!   tilted gravity (an inlet of 5.5 mm bubbles, an outlet, a symmetry side, Tomiyama's lift and Antal's lubrication), 12 steps: 1.8e-12 in the
//!   fields, 2.4e-13 in the volume fraction, 1.4e-13 in the classes and 1.0e-14 in the Sauter diameter. The population is in play: the same case without
//!   it on the same time steps ends 9.2e-2 (volume fraction, with a degassing top; 8.0e-2 in the continuous velocity), 1.3e-1 (with SST and
//!   the forces; 1.3 in the bubble-induced viscosity) away, with the Sauter diameter of the cells between 3.03 and 5.55 mm (7.05 mm with SST
//!   and the forces), and a population at the phase's own diameter (all the volume in the smallest class) changes nothing, to 4.4e-13 in
//!   30 steps. A state goes to the host and back unchanged bit for bit in both precisions, the host goes on from the device's state to
//!   1.1e-13 (classes) and 4.7e-15 (Sauter diameter), a loaded state's next step is the same, also when the host changed the inlet's
//!   shares (they move the classes by 1.3e-1 in that step on the CPU alone). **Not measured:** the speed on a real graphics card, the time
//!   and memory of 64 classes on a large mesh, and runs longer than 30 steps (the unstable plume's pointwise fields need the looser
//!   reading of the table).
//!
//! ## Break-up and coalescence of the population balance (work package E7)
//!
//! * **What runs** (the CPU's formulas, `eulerian/popbal.rs`: `PopBal::sources`, `PopBal::cell_sources`, `distribute`, `dissipation`, and
//!   `TwoFluid::population_step`): once in a step, after the transport of the classes and before the first corrector's assembly, in every
//!   cell the volume moves between the classes by coalescence (Prince and Blanch's kernel, or the constant rate) and break-up (Luo and
//!   Svendsen's kernel, or the constant frequency), and the Sauter mean diameters are made again, so the forces of the step's correctors have
//!   the diameters the sources left, as on the CPU. A case with neither kernel runs none of it (nothing is added to its step). Three kernels
//!   and the `k_eu_d32` dispatches of the chunks make a plan of `3 + chunks` dispatches:
//!   * `k_eu_popeps` (binds 3 arrays): the dissipation rate of every cell, `0.09 k^2 / nu_t` of the turbulence model's own fields where the
//!     eddy viscosity is above `TINY` and 0 where it is not and in a laminar case (`popbal::dissipation`), in an array of two planes whose
//!     second, the volume of a bubble against its reference volume, is 1 without expanding gas and the cell's own `rho_d,settings / rho` with it (work
//!     package E9). The floor of the settings is applied in the next kernel, as `PopBal::sources` does.
//!   * `k_eu_pop_src` (binds 9 arrays): one thread for each cell, `PopBal::cell_sources` of the host. A cell with less than 1e-12 of dispersed
//!     volume, or without a dissipation rate (after the floor) where a kernel needs one (`needs_dissipation`: Prince and Blanch's and Luo and
//!     Svendsen's, not the constant ones), is left alone to the bit, and so is one in which no rate is above zero (the host's early return).
//!     Else the cell's classes, the coalescence rate of every pair of classes (Prince and Blanch's from the cell's dissipation rate, the
//!     diameters and the film drainage and contact times, with the host's `exp(-sqrt(t_drain / tau))`, or the constant rate) and the break-up
//!     rate of every class at the ten nodes of the daughters' volume fraction (Luo and Svendsen's integral over the eddy size, a 10-point rule
//!     whose nodes are in the table, with the host's `xi_min >= 1` rule that leaves the small parents alone, or the constant frequency) live in
//!     private memory (one thread keeps 1520 numbers at the 40 classes it takes: 12 kB in 64-bit numbers), and the inner loop is the host's:
//!     the rates of change of the bubble numbers of the classes from the pairs and the nodes in the host's order, a step of a fifth of the
//!     fastest loss time or what is left of the step, at most 400 steps and the 400th takes all that is left, the classes kept above zero in
//!     every step, and at the end the classes are scaled to the cell's volume fraction. Where the new bubbles go (the fixed-pivot distribution:
//!     the two classes whose volumes enclose the new bubble's, with the weights that keep both its number and its volume) depends on the class
//!     volumes only, so the host makes it once (the table `popsrctab`: the destination of every pair of classes and of every daughter at every
//!     node, three numbers each) and the kernel reads it. Two of the host's expressions are written another way (`xi^(-11/3)` as
//!     `exp(-11 t / 3)` of the integration variable, and the Kolmogorov length as two square roots), which moves the result by round-off.
//!     The classes are read and written in place in five arrays of eight planes (the chunks of the transport: a case with fewer classes binds
//!     one-number arrays for the chunks it has none of, which the kernel never reads, so that the kernel's bindings are the same whatever the
//!     case), so the kernel is one for 2 to 40 classes.
//!   * `k_eu_popdone` (binds 1 array): sets the flag that says the sources ran in this step, which `k_eu_pop_src` reads first. The first
//!     corrector's plan can run twice in a step (a multigrid solve that is refused after its assembly has run and before its first iteration
//!     makes the next attempt's submission carry the assembly again, see `pressure_ladder`), and the sources are not repeatable; the
//!     transport's plan clears the flag at the start of every step. The tests cannot make that late refusal happen: the refusal they can make
//!     (the topology of the host's copy is that of another mesh) comes before the first submission, so the plan runs once there, and the run
//!     with it agrees with the CPU's as any other. The test of the flag queues the sources' plan twice after one clearing of the flag, which
//!     is what the late refusal makes of the first corrector's plan, and finds it the plan queued once, bit for bit; it fails when the kernel
//!     does not read the flag (checked by taking the reading out).
//! * **Where it is in the step**: the plan is in front of the first corrector's first submission (`before_first_src` is the plan of the
//!   first corrector's assembly with the sources before it), so it costs no submission and no read-back. A profiled step
//!   ([`GpuTwoFluid::profile`]) runs it in a submission of its own and counts it in [`EulerianTimes::population`]. [`GpuTwoFluid::population_sources`]
//!   (hidden) runs the plan alone from the current state for the stage tests (clearing the flag first), and [`GpuTwoFluid::sources_sweep`] (hidden) runs the
//!   kernel alone on a table of cells given by the test (its own arrays: the classes of each cell, the dissipation rate, the volume scale, the step,
//!   the class table of the host's population balance), which is what the cell-by-cell comparisons with `PopBal::cell_sources` are made on.
//! * **The limits**: the kernel takes 2 to [`POP_SRC_MAX`] (40) classes, the case file's own most (the transport alone takes up to
//!   [`NC_MAX`] (64)); a case that has a kernel and more is refused by name (`break-up or coalescence with more than 40 size classes
//!   (PopSettings::diameters: the kernels on the device take 40 at most; a population without a kernel carries 64)`), which a case made from a case file cannot be. A state loaded with other kernels than the solver was built
//!   for is refused by name like one with other classes; the source table is made again from the host's population balance on every load.
//! * **The cost of a step** for the host (design risk R2): the same submissions and read-backs per step as without the sources, 7.00 and 7.00
//!   laminar and 8.00 and 8.00 with SST in both precisions (the first step the same 14 to 16 submissions, the same buffer writes), and
//!   `3 + chunks` dispatches more whatever the number of sub-steps and pressure iterations (five with ten classes: 40 more in 8 steps in each
//!   of the four cases of the test, 757 against 752 dispatches a step laminar and 900 against 894 with SST in 64-bit numbers, 468 against 462
//!   and 612 against 606 in 32-bit numbers, as averages of the 8 steps, within the 784 and 924 of work package E4). The stage alone is one
//!   submission without a read-back and `3 + chunks` dispatches (4 for up to 8 classes, 8 for 40) against `chunks` for a case with no kernel.
//!   With [`GpuTwoFluid::profile`] set the sources take 10 to 15 ms of a laminar step of 85 to 120 ms in 64-bit numbers with the floor of the
//!   dissipation rate on in every cell that has gas (3.6 to 6.8 ms of 85 to 147 ms with SST, whose own dissipation rate is below 1e-3 W/kg,
//!   where break-up moves little) and 2.4 to 3.5 ms of 42 to 76 ms in 32-bit numbers; a profiled run gives the
//!   unprofiled run's classes, Sauter diameters and fields to the last bit. The times of a software device say where the work is, not how
//!   fast a card is.
//! * **The precision decision**: 32-bit numbers hold, see the row of the table above: the classes of the SST column are within 2.6e-7 of the
//!   CPU's after 20 steps, with the exception of the cells in which the CPU's inner loop gives up (400 steps) in the sweeps of random cells,
//!   which no step of the column's runs reached. The brief's worry that the counts of bubbles want scaling is measured, not assumed: bubbles of
//!   10 microns to 1 mm at volume fractions up to 0.4 give no overflow and no number that is not one in 9216 results, the same agreement as
//!   larger bubbles, so the counts are not scaled.
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_popsrc.rs`. The kernel alone, cell by cell
//!   (`PopBal::sources` against the device's kernel from the same classes, dissipation rate and step: 256 random cells a sweep, volume fractions
//!   from 1e-9 to 0.4 with cells below 1e-12, none, all in the first class and in the last, and without a dissipation rate; dissipation rates
//!   from 1e-4 to 50 W/kg; 6 to 40 classes; steps from 1e-4 to 1 s), 64-bit numbers, the largest difference of any class over the cell's volume
//!   fraction: the constant kernels (coalescence, break-up and both, rates up to the ones whose loop runs out its 400 steps) 0.0, that is
//!   bit for bit; Prince and Blanch's coalescence 7.6e-16; Luo and Svendsen's break-up 3.0e-15; both with a floor of the dissipation rate and a
//!   volume scale of the bubbles between 0.5 and 1.5 (the hook of the expansion of the gas) 1.3e-14; the cells whose loops are the guard's
//!   (a break-up frequency of 3000 per second asks for 15000 steps, a coalescence rate of 1e-6 m3/s in a cell of 0.4 of small bubbles for 30558)
//!   0.0, the device taking the same last step. The stage: the state of the CPU's column after 8 steps loaded onto the device, then the
//!   sources on both sides (`population_sources` against the host's `population_step`, the SST column with each turbulent kernel alone and both,
//!   with and without a floor of 0.3 W/kg, and the laminar column with the floor and with the constant kernels): the classes within 1.6e-16 of
//!   the largest volume fraction, the Sauter diameter 2.6e-16, the classes' sum 2.4e-17 off the volume fraction, the dissipation rate the host's
//!   to the bit (the sources moved the classes by 6.7e-3 to 4.8e-2 of the largest volume fraction); in 32-bit numbers 1.4e-7, 1.7e-7, 5.5e-9 and
//!   5.2e-8. The exact solutions on the device (the validation cases' own set-ups): coalescence alone in a closed box keeps the gas volume (+0.0)
//!   and grows the Sauter diameter 1.98 times, break-up alone makes 8.3 times the bubbles of 0.56 times the diameter in the same volume (+0.0),
//!   the constant coalescence kernel follows Smoluchowski's solution (the number of bubbles is the explicit Euler recursion's to 1e-9 and
//!   0.17, 0.17 and 0.11 percent from the exact solution at tau = 1, 3 and 10, the scheme's own departure, the CPU's: the volume
//!   is kept to 2.4e-15, the mean volume grows by 11.3, 18.9 and 23.6 percent, the Sauter diameter by 0.63, 1.35 and 2.00 percent), and the constant
//!   break-up frequency follows McCoy and Madras's (the number of bubbles 1.55 percent, the second moment 1.92, the Sauter diameter 0.43 and the
//!   largest class 3.38 percent from the exact values), and in each the device's classes are the CPU's to the last bit (0.0e0, per class
//!   over its own largest fraction). Runs on both sides on the CPU's time steps (the column of 8 x 32 cells, the sparger's 7 mm bubbles
//!   between classes 7 and 8 of ten from 1.5 to 9 mm, 3 mm bubbles to start with): the k-ω SST column with both turbulent kernels, 30 steps,
//!   with the SST's own dissipation rate (at most 9.5e-4 W/kg in the run, where Luo and Svendsen's break-up acts on the classes above 6.5 mm
//!   only and Prince and Blanch's coalescence moves the rest) and with a floor of 0.3 W/kg: the fields 1.4e-11 and 1.3e-11 (every one, the continuous phase's flux against its own
//!   largest entry), the volume fraction 4.1e-13 and 3.6e-13, the eddy viscosity, k and ω 1.0e-11 and 9.3e-12, the classes 3.0e-13 and 1.4e-13
//!   (of the largest volume fraction), the Sauter diameter 4.6e-14 and 3.8e-14, the classes' sum 1.0e-17 and 1.0e-17 off the volume fraction,
//!   the ledger 2.4e-13 and 7.8e-13, the hold-up 3.1e-15 and 7.3e-15, the count of sub-steps the CPU's in every step; the laminar column with a
//!   floor of 0.3 W/kg 1.5e-10 (fields), 6.2e-13 (volume fraction), 2.0e-13 (classes) and 5.8e-14 (Sauter diameter); the constant kernels with the
//!   mixed-precision pressure solve (20 steps) 6.3e-11, 4.8e-13, 3.6e-13 and 3.1e-14; the run in which a multigrid solve is refused
//!   (6 steps) 6.2e-14 in the classes; in 32-bit numbers (SST, 20 steps, both floors) 7.9e-6 in the fields, 2.8e-7 in the volume fraction, 3.2e-6 in the
//!   turbulence, 2.6e-7 in the classes, 2.4e-7 in the Sauter diameter, 4.4e-9 in the sum, 3.6e-7 in the ledger and 2.9e-8 in the hold-up (the
//!   bounds are 1e-3, 1e-4 and 1e-5). The sources are in play: the same case without them (no break-up, no coalescence) on the same time steps
//!   ends 4.7e-2 away in the classes and 1.3e-2 in the Sauter diameter of some cell with the SST's own dissipation rate (1.8e-3 in the
//!   volume fraction), 4.8e-1 and 1.4e-1 (2.7e-2) with the floor, 4.4e-1, 2.5e-1 and 7.6e-2 for the laminar column. **Not measured:** the speed
//!   on a real graphics card (the kernel keeps 12 kB of private memory a thread at 40 classes in 64-bit numbers, which a card may spill), the
//!   time of 40 classes on a large mesh, and runs longer than 30 steps (the coupling of the sources with gas expansion was measured in work package E9).
//! * **What the packages after this one must know**: the class table's slot 3 is still free (the control block's slots 14, 15 and 31 that this package
//!   left free are the gas's, work package E9).
//!   Gas expansion (E9) brought each cell's volume scale in at the second plane of `popeps` (`k_eu_popeps` wrote 1 there) and in the diameter of
//!   the forces (`k_eu_d32`): the kernel multiplies the class volumes and diameters by the cell's scale as the host
//!   does (its test passes volume scales between 0.5 and 1.5 and agrees to 1.3e-14), but the table's destinations of the new bubbles are made
//!   from the unscaled volumes, which the host's `distribute` of the scaled ones gives up to round-off (the weights are ratios of volumes and
//!   the destination of a bubble whose volume sits on a class boundary can differ by one class, with a weight of round-off size there, since
//!   the weights are continuous across the boundary). Heat between the phases (E8) reads the Sauter diameters the sources leave and runs after
//!   them, with them in its first submission when it is on. The flag `popdone` must stay
//!   cleared by the transport's plan, and the sources must stay in the first corrector's plan, which `pressure_ladder` may run again.
//!
//! ## Heat between the phases (work package E8)
//!
//! * **What runs** (the CPU's formulas, `eulerian/thermo.rs`: `TwoFluid::heat_step` and `interphase_coefficient`, whose references are Ranz and
//!   Marshall 1952 and Ishii and Hibiki 2011): the temperatures `tc` and `td` of the two phases and the heat `q` they exchanged in the last step (W/m^3)
//!   are arrays of the device, loaded by [`GpuTwoFluid::load`] and returned by [`GpuTwoFluid::to_host`] (so the fields of the case's output that
//!   come from them, which `FieldSource` takes from the host's state, are the device's too). In every step, after the transport and the
//!   population balance's sources, each phase's temperature moves by the implicit upwind convection with the phase's volume fluxes of the transport
//!   (`gc`, `gd`), the conduction between the cells (the continuous phase's `k_c / (rho_c c_pc)` plus the eddy viscosity over the turbulent Prandtl number
//!   in the face's weight of the phase, the dispersed phase's eddy part alone and only where the case lets it follow the eddies), the thermal conditions of the
//!   boundary faces, and a time term of the heat content (the phase's fraction before and after the transport, floored at `ALPHA_MIN`); the two
//!   systems are solved (BiCGStab, Jacobi preconditioner, the CPU's rule: a normalised residual of 1e-12, at most 1000 iterations; the CPU takes the
//!   conjugate gradients where a matrix is symmetric and the two agree to the tolerance) from the old temperatures; and in every cell the
//!   exchange follows, exact over the step: the mean of the two temperatures weighted by the phases' heat capacities stays, their difference decays as
//!   `exp(-dt H (1/C_c + 1/C_d))` with `H = Nu k_c 6 alpha / d^2` (Ranz and Marshall's `Nu = 2 + 0.6 Re^(1/2) Pr^(1/3)` of the particle Reynolds number of
//!   the slip, or the constant `Nu` of the settings, `d` the cell's Sauter mean diameter after the population balance's sources) and `q` is
//!   `C_d` times the dispersed phase's change over `dt`; a cell without dispersed phase takes the continuous temperature and has no heat. Six kernels
//!   make it, the sums in the CPU's order (the faces in increasing order, as the operators' kernels): `k_eu_hprep` (the cells' `H` and `rho_d c_pd`,
//!   10 arrays bound), `k_eu_hterm` (time terms, 7), `k_eu_hface` (inner faces: upwind convection and conduction, 11), `k_eu_hbnd` (the boundary
//!   faces' diagonal and source shares: what the phase's flux carries and the wall's conductance, 9), `k_eu_hcell` (a cell adds the faces' shares
//!   to its time term in increasing face order, 9) and `k_eu_hexch` (the exchange, 9); no kernel of the package binds more than 11 arrays and
//!   [`widest_kernel`] is still `k_eu_force` with 13.
//! * **The thermal conditions**: the host's table (one `ThermalPatch` for each patch) becomes a table of three planes of the boundary faces on
//!   load (`thermal_table`: the kind, then two numbers): an empty patch has none, an inlet's condition is an inlet's wherever it is (the inflowing
//!   phase brings its own temperature, the continuous phase's `tc` and the dispersed phase's `td` of the inlet), the temperature, the heat flux and
//!   the convection to the surroundings are a wall's only on a wall patch (the CPU takes them nowhere else) and then only on the continuous phase
//!   (the wall's conductance is the conductivity the wall treatment's viscosity gives, `k_c + rho_c c_pc max(nu_w - nu, 0) / Pr_t`, times the
//!   continuous fraction of the wall cell; the convection is the two resistances in series, `1 / (1/(h A) + 1/G)`), every other face only has
//!   what its phase's flux carries. The five kinds there are all on the device, so what [`TwoFluid::gpu_blockers`](crate::eulerian::TwoFluid::gpu_blockers)
//!   names is a table that does not fit the case (`thermal conditions for 3 patches (HeatSettings::patches), the case has 4 patches`), a
//!   condition with a number the device cannot take (not finite; a negative heat transfer coefficient) and heat properties that are not positive
//!   finite numbers; the `match` that tells them has no catch-all arm, so a kind added to the enum cannot get past it unnoticed.
//! * **Where it is in the step and the cost**: after the transport and before the first corrector, in the first submission of the heat's two solves:
//!   the population balance's sources (when it has them, with the flag that says they ran, cleared by the transport's plan as before) are its first
//!   dispatches, then the assembly of the two matrices, and the exchange is the plan that runs after the solves. With heat on the sources are no
//!   longer in the first corrector's plan (it takes the plan without them), so they run once and in front of the heat, as the CPU's step does.
//!   **The count for the host: a step with heat costs one submission and one read-back more than one without**, 8 and 8 laminar and 9 and 9 with SST
//!   in steady state (7 and 8 without; the first step 15 to 16 submissions against 14 to 15), the population balance's sources adding dispatches
//!   and nothing else (`gpu_eulerian_heat.rs`, 8 steps after 3 of warming up, the column of 6 x 16 cells with the sources, and without them). The first block
//!   of iterations of each solve is sized, as the pressure's, by the iterations of the step before (`n + 1 + n/8`; the default block of 12 for
//!   the first step), so a second submission comes only when a solve needs more: 6 and 10 iterations a step on average at the 1e-12 rule. The
//!   dispatches: 10 for the assembly and the exchange and the solves' blocks for the rest, 304 more a step laminar (559 against 255) and 312 with
//!   SST (712 against 399), 7 buffer writes against 5 and 12 against 9. With [`GpuTwoFluid::profile`] set the heat is its own share
//!   ([`EulerianTimes::heat`], the sources ahead of it in the population's): 41 to 47 percent of a laminar step (22 to 33 ms of 55 to 76 ms) and 33 to 36
//!   percent of an SST step (24 to 27 ms of 71 to 79 ms) on the software device in 64-bit numbers (steps 1 to 4 of one run), the phases adding up to the
//!   step's time to 0.4 percent, and a profiled run gives the unprofiled run's
//!   fields, classes and temperatures to the last bit (what it costs on a card is not measured; the solves are 300 dispatches a step of a few
//!   thousand cells' worth of work in each, which a card with a cheap dispatch takes in far less).
//!   [`GpuTwoFluid::heat_solves`] reports the two solves of the last step.
//! * **The precision decision**: heat between the phases is on the device in 64-bit numbers (and with the mixed-precision pressure solve, which
//!   keeps the 64-bit state) and **refused by name in 32-bit numbers**: the table of "Precision, the pressure solver and the cost of a step" has the
//!   row and the numbers. [`GpuTwoFluid::new`] and [`GpuTwoFluid::from_device`] return `the GPU solver does not have heat between the phases in 32-bit
//!   numbers`; the hidden option `GpuTwoFluidOptions::measure_heat_in_32_bit` lifts the refusal for the test that repeats the measurements.
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_heat.rs`, 64-bit numbers. The exchange
//!   kernel alone on a table of 28800 cells (volume fractions from 0 to 0.6 with exact zeros and 1e-9, particle Reynolds numbers 0 and 0.01 to 1e4
//!   through the slip, Prandtl numbers 1, 3 and 10, steps from 1e-4 to 100 s, the pair's diameter and each cell's own from 0.2 to 6 mm, the Nusselt
//!   number of Ranz and Marshall and the constants 2 and 7.5), `HeatTransfer::nusselt` and the closed-form exchange against the kernel: the temperatures
//!   within 1.2e-14 of the cell's temperature difference and the heat within 1.2e-14 of `C_d |dT| / dt` (bound 1e-12). The exact solution on the
//!   device (the second round's test of the CPU: uniform sand in water at 50 K more, Nu 2, 30 steps to 1.5 time constants): the difference of the
//!   temperatures is the analytic one to 1.4e-13 (bound 1e-6), the weighted mean stays to 3.0e-12 K (bound 1e-9) and the device's run is the
//!   CPU's to 0.0 K. The stage from the CPU's state after 8 steps loaded onto the device (the transport and `heat` against `transport` and `heat_step`),
//!   the closed laminar column of 3 mm sand settling at 5 percent: `tc` 9.1e-13 K, `td` 2.3e-13 K, `q` 2.5e-14 of its largest entry (bounds 1e-10 K and 1e-9;
//!   the stage moved the temperatures by 2.4 K and the solves took 4 and 10 iterations); each thermal condition on its own (a wall at 320 K, a heat flux
//!   of 4e4 and of -2e4 W/m2, convection of 250 W/m2K to 300 K, and the four sides with a temperature, a flux, convection and an adiabatic wall)
//!   within 8.5e-13 K, 4.0e-13 K and 5.0e-14 (each wall condition changes the continuous phase's temperature against the adiabatic column's by 2.0e-2 to
//!   2.4e-1 K, so none can be missing); an inlet of water at 330 K and air at 360 K with a pressure outlet and walls at 310 K 1.2e-11 K, 1.2e-11 K and
//!   1.3e-12; sand through an inlet (the dispersed phase 23 K from the continuous one) 3.8e-11 K, 2.4e-10 K and 4.5e-12, where the 2.4e-10 K is what the
//!   host's linear solve leaves (it stops at a normalised residual of 1e-12: with the tolerance of both sides at 1e-16, set once for the purpose, the two
//!   sides agree to 2.8e-13 K, 1.7e-13 K and 6.3e-14; this case's bound is 1e-9 K, the others' 1e-10 K); the same kind of stage (an inlet, a pressure outlet,
//!   a wall at 315 K and a convection wall) on a mesh of 4900 cells (70 x 70, 9660 inner and 10080 boundary faces, so that every kernel of the assembly runs
//!   in 20 to 40 workgroups of 256 threads) 2.6e-11 K, 2.6e-11 K and 1.9e-12, the solves taking 6 and 13 iterations; the k-omega SST column (the eddy diffusivity of heat
//!   82 times the molecular one, the wall treatment's viscosity 2.8 times) 4.1e-12 K, 4.1e-12 K and 1.6e-12 with the eddy diffusivity in the dispersed
//!   phase off and 9.1e-13 with it on (the two settings differ by 3.6e-7 K in the dispersed phase, so the setting is in the answer); the population
//!   balance with the sources before the heat (the constant kernels moved the Sauter diameters by 38 percent in a step of 0.4 s and the exchange is slowed
//!   to a relaxation time of 0.3 s by a constant Nusselt number of 0.01, so that the diameter is in the answer of a step: air bubbles in water would give
//!   their heat away in a millisecond whatever their size) 1.7e-13 K, 1.1e-13 K and 8.1e-15, and the host with the heat before the sources ends 6.4 K
//!   and 0.44 of the heat away, so the order is in the answer. Runs on both sides on the CPU's time steps (the column of 6 x 16 cells, water at 330 K and
//!   air at 360 K through the floor into a column at 300 K, a pressure outlet, 2 percent of 3 mm bubbles to start with, the population balance
//!   with ten classes or eight), 30 steps: the laminar column with a wall at 310 K, a heat flux of 2e4 W/m2 and the constant kernels, the fields 1.1e-12,
//!   the volume fraction 3.4e-14, the classes 2.2e-14 of the largest volume fraction, the temperatures 2.8e-10 K (1.0e-11 of the largest difference of
//!   temperature in the run, 28 K), `q` 7.0e-12; the k-omega SST column with a convection wall, a wall at 312 K and the turbulent kernels of
//!   Luo and Svendsen and Prince and Blanch, the fields 3.6e-13, the volume fraction 6.2e-14, the eddy viscosity, k and omega 1.1e-12, the classes 3.3e-14,
//!   the temperatures 9.6e-11 K and `q` 9.3e-12; the laminar column with the mixed-precision pressure solve (20 steps) 1.5e-12, 4.3e-14, 3.1e-14, 1.7e-10 K and
//!   7.4e-12; the counts of sub-steps the CPU's in every step of all three. **The heat balance**, from the states after each step (what the phases' stored
//!   heat is, `V (alpha_c rho_c c_c T_c + alpha_d rho_d c_d T_d)` summed over the cells, against what the faces brought in over the step: the phases' fluxes at the
//!   inlets' temperatures and at the cells' own where they leave, the walls' conditions of the continuous phase, the temperatures the solves left
//!   being those before the exchange, which the heat `q` gives back): the stored heat changed by 4.0e2 J in the laminar run and by what the boundaries brought in
//!   to 1.0e-12 of that on the device and 3.8e-12 on the CPU (the error of the balance, which is the solves' tolerance and the floor of the fractions), the
//!   SST run 1.9e-12 and 6.3e-13, and the device's three numbers (the change, the heat brought in and the error) are the CPU's to 5.3e-12 (laminar), 8.9e-13
//!   (SST) and 5.1e-12 (mixed solve) of the larger of the first two (bound 1e-9). **Not measured:** the speed on a real graphics card, runs on meshes larger than 96 cells
//!   (the runs are 96 cells; the stage is measured on 4900 cells above, and the solves' iterations grow with the size), runs longer than 30 steps in 64-bit numbers
//!   (60 in 32-bit), and a
//!   dispersed phase with a heat capacity so small that the exchange is finished within a step in every cell (air bubbles: then `td = tc`, which the
//!   runs above are, and `q` is the heat of the bubbles' own capacity).
//! * **What the packages after this one must know**: with expanding gas (work package E9, below) the gas's update runs at the head of the heat stage's first
//!   submission, ahead of the population balance's sources and of the assembly; the heat reads from the gas the dispersed phase's density of the cell
//!   (`k_eu_hprep`: plane 4 of the cells' diameters, in the heat capacity `C_d = alpha rho_d c_pd` of the exchange), the diameter the forces use
//!   (plane 1: the Sauter diameter times the cube root of the gas's volume scale, in `H`) and the volume fraction after the update (in both time terms);
//!   the gas takes from the heat the dispersed phase's temperature of the step before (`td`: the update reads it before the exchange writes the new one) and
//!   the volume fraction before the transport (`alpha_old`).
//!
//! ## Expanding gas (work package E9)
//!
//! * **What runs** (the CPU's formulas, `eulerian/thermo.rs`: `init_gas`, `gas_advect` and `gas_update`, and the gas's terms of `TwoFluid::correct`; the model
//!   is "Gas expansion" in `docs/models/eulerian-multiphase.md`): the dispersed phase is an ideal gas, `rho_d = p_abs M / (R T_d)` with `p_abs = p_ref + p +
//!   rho_c |g| (x_top - x.up)`, `T_d` the heat's temperature of the dispersed phase in the cell where the case has heat and the settings' temperature where it has
//!   not (the settings of the host's own gas state, which the host reads); its mass `alpha rho` is carried with the dispersed volume flux and the donor cell's
//!   density; the volume fraction follows from the mass; the dilatation and the compressibility enter the pressure equation; and the bubbles' diameter follows the
//!   density. The device's state is the host's: [`GpuTwoFluid::load`] and [`GpuTwoFluid::to_host`] carry the gas's density, mass, dilatation, compressibility,
//!   the pressure the density was taken at, the flag that says the gas has started and the ledger of its mass (`mass0`, `mass_in`, `mass_out`), bit for bit in
//!   64-bit numbers (`gpu_eulerian_gas.rs`), and [`GpuTwoFluid::gas_mass`] and [`GpuTwoFluid::gas_mass_imbalance`] are the host's.
//! * **Where it is in the step**: the host's order of a step is the transport (the gas's mass in every sub-step), `gas_update`, the classes' renormalisation,
//!   `population_step`, `heat_step`, then the correctors with the gas's terms, and the device's is the same. The *start* (`init_gas`: the density of every cell
//!   from the hydrostatic pressure of the first projection, the mass `alpha rho`, the gas mass in the domain; `k_eu_gasinit`, `k_eu_wsum`, `k_red_fin`, and the
//!   diameters again) is the head of the first transport's first plan, ahead of the count of sub-steps, and only when it is due (the step after the first
//!   projection of a state whose gas has not started: `decide_plan`); a loaded state whose gas has started starts nothing. The *mass* moves in each
//!   sub-step slot of the transport's plan after the fluxes and before the update of the volume fraction (`k_eu_gasadv`; the slots beyond the sub-steps the step
//!   needs return at once, as the other sub-step kernels do); the boundary faces book what the sub-steps carried in and out, which `k_eu_bsum` sums into the
//!   control block's slots 14 and 15 at the end of the step and the host adds to the ledger. The *update* (`k_eu_gas`) is the head of the first corrector's first
//!   submission, ahead of the population balance's sources, or of the heat's first submission where the case has heat, followed with a population balance by the
//!   totals and the renormalisation of the classes (`k_eu_ctot`, `k_eu_renorm`, one of each for a chunk of eight classes) and by the diameters again (`k_eu_d32`).
//!   It is idempotent from the same state (the plan that a pressure solve runs again after a block of iterations may run it more than once:
//!   `gpu_eulerian_gas.rs` runs it three times and gets the state of the first, to 1e-14). The *pressure equation*: after the face fluxes and the matrix, `k_eu_gasp`
//!   adds the dilatation the liquid has to make room for to the source (`source += dilatation V`) and the gas's response to the correction's own pressure change,
//!   implicitly (`diag += compress V / dt`, `source += compress V / dt p_used`, with the pressure the density was taken at); where no outlet holds the pressure its
//!   level is held in the cell highest against gravity (`k_eu_gpin`, the host's `held`, replaces the first cell's pin), and the degassing surface's level flux has
//!   the expansion in it, the sum of the dilatation times the cell volumes (`k_eu_wsum` and `k_red_fin` into the control block's slot 27), only where no outlet
//!   holds the pressure, as on the host. The kernels that have the dispersed phase's density use the cell's own (plane 4 of the cells' diameters): the pair's
//!   drag and virtual mass (`k_eu_pair`), the forces (`k_eu_force`), the elimination with the weight of the mixture (`k_eu_elim`) and the heat
//!   (`k_eu_hprep`); the diameters
//!   the forces use are `d_32 (rho_d,settings / rho)^(1/3)` and the Eotvos numbers follow (`k_eu_d32`; the cube root is the exponential of a third of the
//!   logarithm and one Newton step, 1e-16 to 2.4e-16 of the diameter from the host's `cbrt`), and the population balance's sources have the cell's volume scale
//!   in the second plane of `k_eu_popeps`.
//! * **The data**: `gst`, five planes of the cells (the gas mass, the dilatation, the compressibility, the pressure the density was taken at, the static
//!   pressure's offset), the cells' diameters `dia`, now six planes (the population balance's when it has one: the Sauter mean diameter, the diameter the forces
//!   use, the two Eotvos numbers, the dispersed phase's density of the cell, the flags: the gas has started, the compressibility's pressure is valid), the faces'
//!   accumulators of the gas mass that crossed the boundary (in, out), and the control block's slots 14, 15 (the gas mass that came in and went out in the step),
//!   27 and 31 (the gas mass at the start). [`GpuTwoFluid::internal`] names `alpha_old`, `gst`, `gasdia` (the six planes) and `gacc`.
//! * **The kernels bind** `k_eu_gas` 13 and `k_eu_gasadv` 13 (the widest there is, like `k_eu_force`, `k_eu_opcell` and `k_eu_pface`),
//!   `k_eu_gasinit` 6, `k_eu_gasp` 6, `k_eu_wsum` 3, `k_eu_gpin` 2 and `k_eu_ctot` 2; of those the gas changed `k_eu_pair` 6, `k_eu_elim` 12, `k_eu_obnd` 12,
//!   `k_eu_renorm` 5, `k_eu_d32` 4, `k_eu_popeps` 5 and `k_eu_hprep` 10 ([`kernel_bindings`] gives the number of every kernel built; `no_kernel_binds_more_arrays_
//!   than_the_limit_with_the_gas` runs the heated SST column with the population balance, the closed column, the degassing surface and the 32-bit ones).
//! * **The count for the host: the gas adds no submission and no read-back to a step**, with or without heat, SST and the classes, in both precisions
//!   (`gpu_eulerian_gas.rs`, 8 steps of 10 ms after 3 of warming up, the column of 6 x 16 cells, the pressure matrix solved directly, 2 sub-steps a step): 7 and 7
//!   laminar, 8 and 8 with SST, 8 and 8 and 9 and 9 with heat, as without the gas, and the first step 13, 14 and 15 submissions with it as without. It adds
//!   **9 dispatches a step, 11 with the eight classes of a population balance**, by name: `k_eu_gasadv` 3 (one for each sub-step slot: the last step's count plus
//!   one), `k_eu_bsum`, `k_eu_gas`, `k_eu_d32` and `k_eu_gasp` 3 (one for each of the three correctors), with the classes `k_eu_ctot` and `k_eu_renorm` as well,
//!   and one buffer copy (the volume fraction the transport starts from, which the heat keeps without the gas too): 264 dispatches a step against 255 laminar,
//!   280 against 269 with the classes, 408 against 399 with SST and 424 against 413 with both. With heat the totals differ by more (536 against 490, 686 against
//!   631: 46 to 57 a step) because the heat's solves iterate otherwise in a run with gas, which is another problem, not because of the gas's kernels (the named
//!   ones are the same 9 and 11).
//! * **Agreement with the CPU**, measured on the same software Vulkan device, `fv/tests/gpu_eulerian_gas.rs`. *64-bit numbers.* The kernels alone: the start of
//!   the gas on 576 cells (the static pressure from -2e4 to 5e5 Pa, the dispersed phase's temperature from 270 to 420 K with heat and a constant 345 K without,
//!   volume fractions from 0 to 0.6) the density and the mass 0.0 (bit for bit), the gas mass in the domain 1.8e-16 and 5.5e-16; the update on the same cells (85 of
//!   them at the clamp 1 - 1e-9, 83 empty, the dilatation from -329 to 411 1/s) every field 0.0; the transport of the mass on 72 x 72 cells (5184 cells, 20880
//!   faces, fluxes of both signs, two inlets with and without the thermal condition, an outlet, a wall, 2535 and 2468 cells at the clamp at 0) the mass 0.0 and
//!   what crossed the boundary 4.2e-16 and 3.5e-16 (in and out; 2.3e-16 and 4.1e-16 without heat). The stage (the CPU's state after 12 or 16 steps loaded onto the
//!   device: the transport, the update, the sources, the heat and one correction on the 6 x 30 cells of a column 6 m deep, so that the gas expands by 1.6 from the floor to
//!   the top): the volume fraction, density, mass, dilatation, compressibility and pressure of the density 0.0 (bit for bit) in the outlet column, the closed
//!   column with its level held in the top cell, the degassing surface, the heated column, the population balance, the SST column and the SST column with the
//!   turbulent population and heat; the pressure 2.1e-14 (heated) to 2.5e-13 (SST), the velocities to 3.2e-11 and the fluxes to 7.5e-11 (the bound is 1e-9: the two
//!   sides' pressure solves stop at a residual of 1e-12, and with both stopped at 1e-17, measured for the purpose, the seven stages agree to 2.3e-14 in the
//!   pressure, 4.5e-13 in the velocities and 1.8e-12 in the fluxes at the worst, the SST column's 1.4e-14, 4.5e-13 and 1.5e-12 against 2.5e-13, 3.2e-11 and 7.5e-11 with
//!   1e-12), the diameters and Eotvos numbers 1e-15, the temperatures 1.1e-13 K, `q` 5.1e-13,
//!   the classes 1.7e-16, the level flux of the degassing faces 1.3e-15 (6 faces, an expansion of 1.3e-5 m3/s). The terms are in play: without the gas's terms
//!   in the pressure equation the host's pressure of the same stage differs by 7 to 9 percent and the dispersed velocity by 1.0 to 2.9 percent. **Runs on both
//!   sides on the CPU's time steps**, 20 to 40 steps of at most 0.05 to 0.1 s: the closed column 7.9e-13 in the volume fraction, 2.5e-11 in the fields and 1.2e-13 in
//!   the pressure, the hold-up the host's to 10 digits (3.5307641984e-2) and the top cell's pressure the same to 9 digits (8.53446710 Pa), the gas density moving by
//!   1.5e-2; the degassing surface 1.2e-13, 2.7e-11 and a level flux of 5.1e-13 (the density moved by 1.1e-1); the population balance with the constant kernels
//!   1.4e-13, the classes 7.0e-14; the SST column with the turbulent kernels 2.8e-13, 4.8e-11 and the classes 2.4e-13; with heat 4.3e-13, the temperatures
//!   9.8e-11 K and `q` 3.1e-12; the heated SST column with the turbulent population 7.5e-13, the classes 6.8e-13, the temperatures 1.4e-10 K, `q` 6.0e-12; the volume
//!   fraction is the gas's mass over its density to 0.0 in all of them, the gas mass is kept to 4e-16 of itself and the sub-steps are the CPU's in every step.
//!   **The deep column** of the CPU's test (2 x 40 cells, 20 m, air bubbles of 4 mm sparged at 2 percent and 0.2 m/s, a pressure outlet, steps of at most 1 s, 150 s
//!   in 158 steps, a few seconds of wall time on the software device): the flux of the gas against the pressure ratio (the CPU's own 5 percent) 1.3788 against 1.3871 at 10 m
//!   and 2.1798 against 2.2474 at 18 m, the CPU's numbers to the last digit, the gas mass kept to 4.5e-16 of itself (the CPU's bound is 1e-9) and the bubbles'
//!   diameter ratio 1.30986 against `rho^(-1/3)` to 4.0e-8 (1e-3). Step by step against the CPU: the device's `max_dt` to 9.3e-12, the sub-steps 519 against 519 and the
//!   same in every step, the ledger to 2.1e-14, and the fields from 9e-14 in the pressure and 5.5e-16 in the volume fraction after the first step to the volume
//!   fraction 9.9e-9, the continuous phase's velocity 3.2e-6, the dispersed phase's 2.5e-7, the pressure 5.4e-10 and the continuous phase's flux 1.6e-4 at the end:
//!   **that growth is the plume's, not the scheme's**: the CPU's own run with its pressure solves stopped at 1e-12 and at 1e-17 (the same time steps) differs from
//!   itself by 9.5e-9, 3.1e-6, 2.4e-7, 5.1e-10 and 1.5e-4, as much as the device from the CPU, and with both sides' solves stopped at 1e-17 the device differs from
//!   the CPU by 3.4e-10, 1.1e-7, 8.6e-9, 1.9e-11 and 5.5e-6 (30 times closer; these probes changed the solves' stopping rule on both sides for the purpose and are not
//!   in the tests), so the plume reaching the top amplifies the differences of the two sides' solves (the volume fraction's grows from 5.5e-16 to 9.9e-9 over the
//!   run); the bounds of the test are those of the E-series (1e-9) up to step 30, 1e-8 up to step 60 and then 30 times what was measured. With the mixed-precision pressure solve
//!   the same run: the volume fraction 1.1e-8, the mass 1.0e-8, the velocities 3.4e-6, the pressure 5.7e-10, the density 2.7e-11, the dilatation 2.6e-7, the
//!   ledger 7.6e-15, `max_dt` 7.1e-12 and the CPU's sub-steps in all 158 steps, the flux ratios the CPU's and the gas mass kept to 1.2e-15; the heated outlet column
//!   with the classes (20 steps) 4.2e-13 in the volume fraction, 6.1e-13 in the pressure and 9.4e-11 K, the three solves taking 48 iterations of the multigrid,
//!   none falling back. *32-bit numbers* (without heat): see the decision table.
//! * **The precision decision**: the expanding gas is on the device in 64-bit numbers, with the mixed-precision pressure solve and **in 32-bit numbers
//!   where there is no heat**; with heat the earlier package's refusal stands (the temperatures near 300 K). The measurements and the reason are in the
//!   decision table of "Precision, the pressure solver and the cost of a step" above. [`GpuTwoFluid::new`] does not refuse the gas in any precision.
//! * **Not measured**: the speed on a real graphics card (nothing in this section is about speed), columns deeper than 20 m or with a pressure ratio above
//!   2.9 (floor to top of the deep column's), runs longer than 158 steps of the deep column (150 s) or 40 steps of the 6 x 30 cells, three-dimensional meshes and meshes of
//!   more than a few thousand cells with gas (the stages' are 180 cells, the deep column's 80, the kernel tables' 576 and 5184), the gas in 32-bit numbers
//!   on a card whose `exp` and `log` are not the software device's (the diameters' cube root and the density of a 32-bit run rest on them: a few ulp), a gas with
//!   heat in 32-bit numbers (refused), the dilatation of a gas that expands in a run with the heat's solves at a looser rule, and a fallback of the pressure
//!   solve down the ladder in a run with gas (only the mixed-precision run's report is looked at: 3 solves, 48 iterations, all with the multigrid cycle, none fell back;
//!   the corrector's plan zeroes the matrix and builds it again before `k_eu_gasp` adds the gas's terms, so a rerun adds them once, but no test makes it rerun with gas).
//! * **What the packages after this one must know** (work package E10): the case for a bench is the deep column (`gas_expansion` on, the mesh as deep as the
//!   test's 20 m or deeper, a pressure outlet, a sparger in the floor) in 64-bit numbers, with the mixed-precision pressure solve and in 32-bit ones, with and
//!   without the heat (64-bit and mixed only), the SST model and the classes of a population balance; the cost of the gas is 9 dispatches a step and a buffer copy
//!   on top of the step it is in (11 with eight classes, 3 more of `k_eu_ctot`, `k_eu_renorm` and `k_eu_d32` for each further chunk of eight), the first step
//!   adds none; the gas's update is idempotent and may be run again; the control block has no free slots left (14, 15, 27 and 31 are the gas's); the pair's
//!   `rho_d` of the settings is still the constant of the kernels' scalars (the scale of the gas is the ratio to the cell's own); `GpuTwoFluid::new` reads the
//!   gas settings from the host's gas state (`TwoFluid::gas`), as the host's own methods do, so a test that changes the temperature has to change that one;
//!   `TwoFluid::gpu_blockers` now names the turbulence models and options the device does not have, more classes than it carries, a table of thermal
//!   conditions that does not fit the patches and periodic faces or interfaces, nothing about the gas.
//!
//! ## The benchmark and the final wording of the refusals (work package E10)
//!
//! * **The example** (`fv/examples/gpu_eulerian_bench.rs`, feature `gpu`; its head lists the options): a three-dimensional bubble column of cells of 10 mm
//!   made from the case contract (64 x 64 x 128 = 524 288 cells by default, 96 x 96 x 160 = 1 474 560; water with 4 mm air bubbles at 2 percent to start with,
//!   walls on the sides, a sparger in the middle half of the floor made with `PolyMesh::split_patch` that brings in 2 percent air at 0.2 m/s, a degassing surface
//!   at the top or, with `--gas`, a pressure outlet), stepped on the CPU for `--cpu-steps` steps (2; 0 leaves the row out, which is what to do after the first
//!   run: a CPU step takes 18 s at 0.5 M cells on the machine of the software-device runs below) and on the device in 64-bit numbers (`--no-f64` leaves it out), with the
//!   mixed-precision pressure solve (`--mixed`) and in 32-bit numbers (`--f32`), with the physics chosen by `--sst`, `--classes N` with `--kernels turbulent|constant`
//!   (the case file takes 2 to 40 classes), `--heat` and `--gas`. A row has the set-up and the first step on their own, the mean, minimum and maximum of the `--steps`
//!   timed steps with the cell-steps per second and the multiple of the CPU's row, the differences of the volume fraction, both velocities and the pressure from
//!   the CPU's after the same steps (of the largest value), the host's cost of a step (`gpu::stats`: submissions, read-backs, compute passes, dispatches, buffer
//!   writes), the pressure solves ([`GpuTwoFluid::pressure_report`]), the device memory the library can name and the largest buffer a shader binds against the
//!   device's limit and the 128 MiB of a Direct3D 12 driver. `--profile` adds the phases of one more step ([`GpuTwoFluid::phase_times`], each waited for) and the
//!   ten kernels of that step with the most modelled bytes and the five with the most dispatches (the library counts the dispatches and the bytes its model says a
//!   kernel moves, not time; the multigrid's and the Krylov solvers' own dispatches are in the host's counts only). `--run T` goes on with the first row that works to T
//!   seconds and prints the hold-up, the volume imbalance (the gas mass imbalance with `--gas`), the largest Courant number and the pressure iterations every `--report`
//!   steps. An option the example does not know is a panic that says where they are described; a case the device does not take (a blocker, a binding or memory limit)
//!   is printed in full and the next row is tried. On a software device it says that the times mean nothing.
//! * **Run on the software device** (lavapipe, release; **the times mean nothing** and the agreement is the point; the card's rows are in "Run on the card" below). Every option once on
//!   16 x 16 x 32 cells (8192), 2 steps against the CPU's, the differences of the volume fraction, the continuous and the dispersed phase's velocity and the pressure
//!   (of the largest value):
//!
//!   | Options | Row | Volume fraction | Continuous velocity | Dispersed velocity | Pressure |
//!   |---|---|---|---|---|---|
//!   | laminar | 64-bit | 1.0e-14 | 4.0e-13 | 1.2e-14 | 1.1e-13 |
//!   | `--sst` | 64-bit | 3.9e-12 | 1.5e-11 | 1.8e-13 | 4.0e-13 |
//!   | `--sst` | mixed | 3.9e-12 | 1.5e-11 | 1.9e-13 | 5.1e-13 |
//!   | `--sst` | 32-bit | 8.8e-7 | 1.0e-5 | 3.8e-7 | 9.2e-7 |
//!   | `--sst --classes 6 --kernels turbulent` | 64-bit | 3.9e-12 | 1.5e-11 | 2.5e-13 | 4.1e-13 |
//!   | `--classes 6` (the constant kernels) | 64-bit | 1.2e-14 | 2.8e-13 | 9.2e-15 | 1.1e-13 |
//!   | `--heat` | 64-bit | 1.6e-14 | 5.8e-13 | 2.0e-14 | 1.8e-13 |
//!   | `--heat` | mixed | 1.1e-14 | 3.7e-13 | 1.7e-14 | 1.3e-13 |
//!   | `--heat` | 32-bit | refused by name, the text printed | | | |
//!   | `--gas --classes 4` | 64-bit | 9.2e-14 | 3.2e-12 | 8.6e-14 | 5.2e-13 |
//!   | `--heat --gas --sst --classes 4 --kernels turbulent --dt 0.005` | 64-bit | 9.5e-14 | 3.6e-12 | 1.4e-13 | 2.2e-13 |
//!   | the same | mixed | 7.7e-14 | 4.7e-12 | 1.6e-13 | 2.3e-13 |
//!   | the same | 32-bit | refused by name, the text printed | | | |
//!   | `--no-f64 --f32 --cpu-steps 1` | 32-bit | 9.7e-7 | 1.0e-5 | 4.0e-7 | 8.6e-7 |
//!
//!   The host's cost of a step is the one the sections above count: 7.0 submissions and 7.0 read-backs a step laminar (the first step 17 and 16, 3110 dispatches; 2081
//!   dispatches a step after it, 105 pressure iterations in 3 solves), 8.0 and 8.0 with SST or with heat (the heat's two solves took 2 and 9 iterations), 9.0 and 9.0 with
//!   both and the gas and the classes on. `--cpu-steps 0 --steps 3 --gas --run 0.5 --report 10` on the same mesh: 46 steps after the 4 timed ones, the hold-up 0.0185 at 0.14 s and
//!   0.0145 at 0.5 s, the gas mass imbalance 1.0e-14 of the gas at the worst, the largest Courant number 0.24 to 0.28, 85 to 93 pressure iterations a step, no fallback and nothing unconverged. `--n 130 130 130` is refused (see
//!   "Memory and the binding"), `--no-f64` alone is "no device configuration to run", `--classes 70` is the case file's refusal (2 to 40 classes) and an unknown
//!   option is a panic.
//! * **64 x 64 x 128 cells on the software device** (524 288 cells, laminar, 64-bit, `--steps 2 --profile`, on a machine busy with other jobs: what the example prints,
//!   not a speed of a card): the CPU 18.4 s a step, the device 51.7 s a step with its set-up 1.21 s and its first step 68.7 s; the host's cost of a step 7.0 submissions, 7.0
//!   read-backs, 14 compute passes, 19 854 dispatches and 6.5 buffer writes (the first step 23 submissions, 22 read-backs, 28 912 dispatches and 78 writes); 297 pressure
//!   iterations in 3 solves, no fallback; the fields after 2 steps within 6.4e-12 (volume fraction), 2.8e-11, 8.7e-13 and 4.5e-12 of the CPU's; the device memory the
//!   library names 795.7 MiB (geometry 137.4, mesh 51.7, flow state 151.0, 35 work arrays 350.7, multigrid 104.9), with the face area vectors the largest buffer at 36.5 MiB
//!   (28.5 percent of 128 MiB). The profiled step: the pressure solves 38.5 s of 39.6 s, the assembly 0.75 s, the correction 0.19 s, the transport 0.16 s; the kernels with
//!   the most modelled bytes `k_grad_lsi` (33.3 percent of 9562 MiB in 21 dispatches), `k_eu_opcell` (9.3) and `k_eu_opface` (6.7). The process held 2.2 GB of the host's
//!   memory at its peak (two copies of the case and the software device's buffers). That the pressure solves are 97 percent of a step here is the software device's: on a card
//!   the example is what shows the split.
//! * **Memory and the binding**: the library has no allocation counter, so the example adds up the buffers it can name (the geometry, the mesh, the flow state, the
//!   work arrays by `GpuTwoFluid::internal_bytes`, the multigrid's hierarchy): a lower bound, and `nvidia-smi` shows more. Per cell that is 1.59 kB laminar in 64-bit numbers
//!   (795.7 MiB at 0.5 M cells; about 2.3 GiB at 1.5 M cells, scaled by the number of cells: an estimate), 2.2 kB with SST, classes, heat and gas (17.4 MiB at 8192 cells) and
//!   0.95 kB laminar in 32-bit numbers (7.4 MiB at 8192). A case takes about 1.2 kB a cell on the host (2.69 GB at the peak for the one case of 2 197 000 cells without a
//!   device), twice that with the CPU row. The tightest binding is the face area vectors (3 numbers a face, about 3 faces a cell): at 24 bytes a face in 64-bit numbers a
//!   128 MiB binding holds 5.6 M faces, about 1.8 M hexahedra (96 x 96 x 160, 4 463 616 faces, takes 102.2 MiB, 80 percent), and in 32-bit numbers about 3.6 M; a larger mesh is
//!   refused by name (130 x 130 x 130, 2 197 000 cells and 6 641 700 faces, on the software device: the text below). A device that refuses a buffer or runs out of memory while
//!   the case is built answers with an `Err` as well, since `GpuTwoFluid::from_device` builds under the context's guard (not provoked here: the software device does not run out).
//! * **The final wording of the refusals** (plain words; the case's setting in brackets and what to put there; "stays on the CPU" for what the device does not have by design;
//!   no work package in any text): `GpuTwoFluid::new` and `from_device` return `the GPU solver does not have: ENTRY; ENTRY; run the case on the CPU` with an entry for each of
//!   (`TwoFluid::gpu_blockers`)
//!   - `periodic faces or interfaces (stays on the CPU: the two-fluid solver on the GPU has no periodic pairs; remove the region's periodic pairs and interfaces)`
//!   - `the turbulence model LABEL (stays on the CPU: the two-fluid solver on the GPU runs laminar flow and k-ω SST only; set the physics' turbulence to one of them)`
//!   - `the curvature correction of the turbulence model (stays on the CPU: k-ω SST runs on the GPU without it; remove the physics' curvature_correction)`
//!   - `the quadratic constitutive relation (QCR) of the turbulence model (stays on the CPU: k-ω SST runs on the GPU without it; remove the physics' qcr)`
//!   - `rough walls (stays on the CPU: the wall treatment of the two-fluid solver on the GPU takes smooth walls only; remove the roughness of the boundaries)`
//!   - `thermal conditions for A patches, the case has B (HeatSettings::patches: one for each patch)`
//!   - `a thermal condition of patch K that the device does not take (CONDITION; HeatSettings::patches: finite numbers, and a heat transfer coefficient of zero or more)`
//!   - `heat properties that are not positive finite numbers (HeatSettings::cp_c, k_c, cp_d, prandtl_t)`
//!   - `a population balance of more than 64 size classes (PopSettings::diameters: the device carries 64 at most)`
//!   - `break-up or coalescence with more than 40 size classes (PopSettings::diameters: the kernels on the device take 40 at most; a population without a kernel carries 64)`
//!
//!   and, from the precision and the options and not from the case: `the GPU solver does not have heat between the phases in 32-bit numbers (Precision::F32): the temperatures
//!   near 300 K are only 3e-5 K apart in them, so a heated column drifts from the CPU's by 1.3e-3 K in 60 steps and its heat balance is off by 2.3e-4 of the heat that came in
//!   after 20 steps, against the 1e-3 K and 1e-4 the GPU solver is held to (the measurements are in docs/models/eulerian-multiphase.md, On the GPU); use Precision::F64, with or
//!   without the mixed-precision pressure solve (DeviceMethod::PcgAmgMixed), or run the case on the CPU`;
//!   `ADAPTER has no 64-bit floats in shaders (SHADER_F64): use Precision::F32 or run the case on the CPU`;
//!   `the stopping rule of the pressure solves RULE is not usable (GpuTwoFluidOptions::pressure_controls): it needs a positive tolerance or relative tolerance and at least one iteration`;
//!   `the first choice of pressure solver needs at least one iteration (GpuTwoFluidOptions::first_choice_iterations; DeviceMethod::Pcg leaves the multigrid out)`;
//!   `the device operators were made for another mesh than the case's: make them from the case's mesh (FvDevice::new)`; from the mesh and the device:
//!   `the face vectors of this mesh (N cells, M faces) take X MiB in 8 bytes per number, over the 128 MiB a shader binds in one buffer on ADAPTER; use 32-bit numbers or a smaller mesh`,
//!   `NAME needs X MiB but the device allows buffers of Y MiB (use a smaller mesh)`,
//!   `mesh with N cells and M faces does not fit 32-bit indices on the GPU (stays on the CPU: the device solvers index with 32-bit integers)` (the same, with "the cells' faces", for the
//!   cell-face table) and `GPU out of memory: ERROR (a smaller mesh, or 32-bit numbers where the solver runs in 64-bit ones, takes less)`. The turbulence models that
//!   [`Turbulence::gpu_blockers`](crate::turbulence::Turbulence::gpu_blockers) names are not forwarded any more (that function is unchanged: the single-phase, the free-surface
//!   and the large-eddy solvers on the device use it); the two-fluid solver's entries are its own. The texts behind these (a state of another shape, `load` after a change of the case: "make a new
//!   GpuTwoFluid") are for a program that mixes a device and a case that do not belong together and were left as they were.
//! * **Run on the card** (an NVIDIA GeForce RTX 4070 Ti, 12 GB, through Direct3D 12 and Mesa's Dozen Vulkan layer 25.2.8 in WSL2, 2026-12-18, commit 62578cc, release build, one process at a
//!   time; the CPU is the same solver on the same machine's 32 threads at low priority). The example's column at 524 288 cells (1 474 560 where marked), a time step of 0.01 s; each entry is the
//!   mean time of a step over 20 timed steps after the first two (10 at 1.47 M cells) with the device alone in memory (`--cpu-steps 0 --steps 20`), and the multiple of the CPU's
//!   second step (its first costs 35 to 78 percent more, as it carries the set-up of the solvers and the projection of the starting state; the example's "CPU row" is the mean of the two, which would make
//!   every multiple 17 to 39 percent higher). The nine test files `gpu_eulerian*.rs` were run on the card in the same session (commit 62578cc, one process, `--test-threads=1`, no test
//!   skipped): the 118 tests of `gpu_eulerian`, `_open`, `_f32`, `_forces`, `_gas`, `_heat` and `_turb` passed, 64-bit and 32-bit, and so did all of `gpu_eulerian_pop` and
//!   `gpu_eulerian_popsrc` but three 32-bit assertions that took the software device's rounding for granted: that a column with and without a population (or the population's sources) takes the same
//!   pressure iterations in 32-bit numbers (the card took 37 against 36 in 8 steps, and an iteration is 9 dispatches) and that the host's own 32-bit arithmetic is within a factor of three of the device in the
//!   cells that disagree (3.08 in one cell, the device the closer). Those assertions now count the 32-bit steps one by one where the two cases took the same solves, and allow a factor of ten; they pass
//!   on the software device and on the card too (run again on 2026-12-19, the same machine, one process, no test skipped: `gpu_eulerian_pop` 18 tests in 131 s, `gpu_eulerian_popsrc` 25 tests in 244 s).
//!   In 32-bit numbers the laminar column took the same solves with and without the population in 6 of its 8 steps (the step whose pressure solve took 20 iterations in one case and 19 in the other is left out, and the step after it), the column
//!   with the SST model in all 8; in 64-bit numbers all 8 steps are the same. In the 13 cells where the 32-bit sweeps disagree by more than 1e-4 the host's own 32-bit arithmetic is within a factor of 3.79 of the device
//!   (3.08 on the first run: a factor of three was too tight, ten holds).
//!
//!   | Options | CPU step | 64-bit | mixed | 32-bit |
//!   |---|---|---|---|---|
//!   | laminar | 8.5 s | 781 ms (0.67 M cell-steps a second; 10.9 x) | 621 ms (13.7 x) | 270 ms (1.95 M; 31.6 x) |
//!   | `--sst` | 9.0 s | 854 ms (10.6 x) | 699 ms (12.9 x) | 283 ms (32.0 x) |
//!   | `--sst --classes 10 --kernels turbulent` | 9.0 s | 971 ms (9.3 x) | 789 ms (11.4 x) | 280 ms (32.2 x) |
//!   | the same with `--heat` | 13.1 s | 1021 ms (12.8 x) | 830 ms (15.7 x) | refused by name |
//!   | `--gas` | 9.4 s | 756 ms (12.4 x) | 587 ms (16.0 x) | 221 ms (42.3 x) |
//!   | `--gas --sst` | 8.0 s | 732 ms (10.9 x) | 543 ms (14.8 x) | 231 ms (34.7 x) |
//!   | 1.47 M cells, `--sst --classes 10 --kernels turbulent` | 24.8 s | 2380 ms (10.4 x) | 2050 ms (12.1 x) | no row made |
//!   | 1.47 M cells, `--gas --sst` | 15.3 s | 1651 ms (9.3 x) | 1286 ms (11.9 x) | 536 ms (28.5 x) |
//!
//!   9 to 13 times the CPU in 64-bit numbers, 11 to 16 with the mixed solve, 28 to 42 in 32-bit ones; 32-bit numbers are 2.9 to 3.5 times faster than 64-bit ones and 2.3 to 2.8 times faster than the
//!   mixed solve, which is 1.16 to 1.35 times faster than 64-bit numbers (the gain is far below the ratio of the card's arithmetic units: the pressure solve is 75 to 95 percent of a profiled 64-bit step).
//!   The same row in the run that had the CPU's case in memory too came out from 5 percent faster to 18 percent slower, and the slowest timed step of a row is 16 to 64 percent above the fastest:
//!   read the multiples to two figures. The fields after 2 steps against the CPU's 64-bit run: 64-bit 3.6e-13 to 4.2e-11 in the volume fraction, 1.0e-11 to 2.7e-10 in the continuous velocity, 4.8e-13 to
//!   7.5e-12 in the dispersed velocity and 1.1e-12 to 2.7e-11 in the pressure (the mixed solve's in the same ranges); 32-bit 6.2e-6 to 1.2e-5, 5.8e-5 to 1.2e-4, 1.8e-6 to 4.9e-6 and 5.6e-6 to 2.0e-5; no
//!   fallback of the pressure solve and nothing unconverged. A profiled step in 64-bit numbers (0.5 M cells): laminar 637 ms of which the pressure solve 602, SST 729 (671), ten classes 1038 (820; the
//!   population balance 165 ms, and 10 ms in 32-bit numbers), with heat 963 (725; heat 12 ms), gas 564 (523), gas with SST 702 (642); at 1.47 M cells 2369 (1771; population 471) and 1489 (1359);
//!   7 submissions and about 17 800 dispatches a step with 266 multigrid iterations in the three solves (laminar, 64-bit); `nvidia-smi` showed at most 4.7 GB (0.5 M cells) and 8.6 GB (1.47 M) of the
//!   card's 12, the desktop holding 3.4 GB before any run, against 795.7 MiB the library names for the laminar column in 64-bit numbers (453 MiB in 32-bit ones). The rows are in `VALIDATION.md`
//!   ("Eulerian multiphase on the GPU", tenth slice) and the user's reading in `docs/models/eulerian-multiphase.md` ("Speed on a card").
//! * **Not measured**: the speed on other cards and on a native Windows or Linux Vulkan driver; the memory a card really takes beyond the `nvidia-smi` figures above (the example's figure is a
//!   lower bound); the time of the kernels one by one (the profile ranks them by the bytes the model says they move; the phases of a step are timed); 32-bit numbers at 1.47 M cells with the size classes
//!   (no row was made); more than 10 classes with the turbulent kernels (the software-device rows had 6, the card's 10); and runs: a `--run` longer than 50 steps and any `--run` with a mesh above 8192
//!   cells (the card's rows are timed steps, at most 21 of a configuration).
//!
//! # The pressure-based gas (model 2, step 1)
//!
//! A compressible ideal gas in the pressure-based solver (`allmach`, Mach 0 to about 0.8) is an optional branch of [`GpuSimple`]
//! (`simple/gaspb.rs`, the kernels `k_pg_*` of `gaspb.wgsl`): the CPU's segregated iteration with the density from the absolute pressure and the
//! temperature (kinematic, `r = rho / rho_ref`), the face mass flux in the convection of the momentum, the dilatation stress, the
//! pressure equation with the upwind compressibility flux (its matrix is not symmetric, so the Jacobi-preconditioned BiCGStab solves it), the
//! time term (a steady run has the pseudo-time term of the CPU), the correction of the mass flux, the energy equation in the temperature (the
//! pressure work, the heating by the molecular and the eddy viscosity, the conduction at each face's own viscosity), and the density update
//! (relaxed in a steady run, at once in a transient one). Steady runs and Euler and BDF2 steps are on the device, and a state goes from the device to
//! the host and back (`to_host`, `load`) at any step with the levels a step of the second order needs.
//!
//! * **What it has**: one ideal gas with a constant, Sutherland or power-law viscosity; laminar or with k-ω SST with any of the three wall
//!   treatments (low y+, all y+, wall functions), whose k and ω stay kinematic as on the CPU, the model being given the gas's molecular viscosity of
//!   each cell and wall face (the non-Newtonian fluid's path, `GpuViscosity::for_gas`) and its eddy viscosity doing the work of the temperature's
//!   turbulent conduction (on a wall that is not resolved, Kader's temperature law of the wall, as on the CPU); a temperature that is a value or
//!   has zero gradient on every patch.
//! * **What it refuses** (`Simple::gpu_blockers`, named, and the run goes on the CPU): more than one species, other viscosity laws, gravity,
//!   a mass source, transported scalars besides the temperature, turbulence models other than k-ω SST (rough walls too), a given heat flux, a
//!   convective heat transfer condition or a backflow temperature, and a temperature that steps by Euler's formula.
//! * **Agreement with the CPU** (`tests/gpu_gas_pb.rs`, 21 tests, lavapipe): the heated duct, a nozzle from Mach 0.3 to 0.8 with a boundary layer, Sutherland's law and
//!   the power law, Couette friction heating, the pseudo-time term with the density relaxation, the sound wave of a closed tube (Euler, BDF2), a
//!   changed time step, a duct from rest, the turbulent nozzle with a hot wall (steady and in time), the temperature's wall law (all y+ and wall
//!   functions on a coarse mesh with a first-cell y+ of 600 and on a fine one with 0.7 to 8), a whole case through the run engine, laminar and
//!   turbulent, and the round trips. In 64-bit numbers the fields agree to 1e-11 or better (the turbulent nozzle 7e-13, k, ω and the eddy viscosity
//!   6e-11, the wall law 4e-12, the residuals to 2e-9); in 32-bit numbers to 2e-4 (the turbulent nozzle 2e-4, k and ω 5e-4; the wall law 3e-4 on the
//!   coarse mesh and 1e-3 on the fine one, which is stretched a thousand to one), the sound wave to 3e-3: **use 64-bit numbers for acoustics**. A whole
//!   turbulent case through the run engine agrees to the tolerance of the k and ω solves (2.5e-3), which the two sides set apart. The temperature's matrix is nearly
//!   triangular (upwind), and BiCGStab with the Jacobi preconditioner does not keep steady on it: its recurrence can claim convergence with a true residual of
//!   1e-3, stop after a few iterations with a residual of 1e13 or end a solve in 32-bit numbers with temperatures of plus and minus thousands of kelvin. Where a
//!   solve is asked for with no relative tolerance (the tests), the device repeats it until a repeat needs no iteration (`solve_verified`); where BiCGStab does not
//!   report convergence (or a residual that is a number) the solve is made again from the temperature it started from by Jacobi sweeps
//!   ([`DeviceMethod::Jacobi`]: the true residual falls at every sweep, a duct of n cells takes about n of them), which keep the next 25 solves before BiCGStab is
//!   tried again (`GpuPbGas::solve_temperature`, counted by [`GpuSimple::temperature_sweep_falls`]); the production settings of the temperature's solve are
//!   `LinearControls::scalar`, the same on both sides.
//! * **Speed** (`examples/gpu_gas_pb_bench.rs`, RTX 4070 Ti over Direct3D 12 against 32 CPU threads, a heated duct, the production linear solves, ms per iteration): in
//!   64-bit numbers the laminar steady duct takes 36 / 37 / 57 ms at 16 384 / 55 296 / 131 072 cells against the CPU's 246 / 527 / 813 (7× to 14×), with k-ω SST 44 / 35 / 53 ms
//!   against 351 / 776 / 1 324 (8× to 25×; 28× at 119 164 cells), a BDF2 step of four outer iterations 159 / 168 ms against 2 072 / 4 807 (13× and 29×); about half of an iteration
//!   is the temperature's matrix and solve, then the pressure's BiCGStab (20 iterations). 32-bit numbers are 8× to 19× on the same ducts, but on the long SST ducts (31 x 31 x 124,
//!   32 x 32 x 128) the temperature's BiCGStab loses the thread and the sweeps that take over (600) make an iteration as slow as a 64-bit one or slower; the run engine builds
//!   the device in 64-bit numbers only. With `--tight` the fields agree to 6e-10 (64-bit) and 2e-5 (32-bit) on the device (the CPU's own numbers).
//! * **A trap of the test**: a turbulent transient start with a Courant number of 8 lets k and ω reach the model's floors on the CPU, and the two solvers then part
//!   by amplified round-off; the tests run at a Courant number of 2.
//!
//! # Precision
//!
//! [`Precision::F64`] needs a device with `SHADER_F64` and gives the CPU solver's answer to
//! round-off (up to the difference in preconditioner: the Jacobi solver's iteration counts are not
//! the CPU DIC's, the AMG solver's are the CPU AMG's). With
//! [`Precision::F32`] the device works in 32-bit numbers, which reaches a normalised residual of
//! about 1e-6 and no further; ask for more and the solve runs to `max_iter` (that is the residual of the
//! solution itself: the residual a conjugate-gradient solve reports is its recurrence's and goes on falling, which is why the Eulerian solver's
//! 32-bit stopping rule is chosen by what the fields do, "The stopping rules" above). The 32-bit AMG solver
//! uses the hierarchy in 32-bit numbers and a matrix product in the form of the residual
//! (`e_i x_i + Σ a_ij (x_j − x_i)`, as the CPU's 32-bit cycle does), so that the constants of a
//! singular pressure matrix stay exact; its answers agree with the CPU's to about 1e-6 on the
//! test problems, stiff ones included. (The Jacobi solver's 32-bit matrix product is the plain
//! one, and stalls on stiff problems.) Between the two is the mixed-precision pressure solve (the 64-bit CG with the
//! 32-bit cycle, "The mixed-precision pressure solve" above), which has the 64-bit answer and tolerance. The Eulerian two-fluid solver
//! runs in both precisions and with the mixed solve; the table of "Precision, the pressure solver and the cost of a step" above says which
//! precision suits which class of case.
//!
//! # The CPU solver's hook
//!
//! `solve::set_sym_solver(SymSolver::Gpu)` makes [`crate::solve::pcg`] solve on the GPU when a
//! device with 64-bit floats exists: with the AMG cycle for systems of at least
//! [`AmgSettings::auto_min_cells`](crate::solve::AmgSettings) unknowns (that of this thread's
//! [`crate::solve::amg_settings`]), with the Jacobi preconditioner below, and on any error (no
//! device, the hierarchy or mesh does not fit, AMG does not suit the matrix) it runs the CPU path as `Auto`
//! would, without an error. The GPU context, the mesh upload, the work vectors and the hierarchy are
//! kept from solve to solve (per mesh and precision), so only the matrix values and the vectors
//! travel each time.
//!
//! # Limits
//!
//! The vectors are bound whole, so a mesh has at most as many cells as fit one storage buffer
//! binding (about 16 M cells in 64-bit numbers on a device with 128 MiB bindings, 4 times that on
//! Vulkan drivers that bind 2 GiB); the matrix product's entries and faces' coefficients are bound
//! in windows (see [`GpuMesh`]), and so are the entries of each level of the hierarchy (a level
//! over the limit is cut into chunks of rows, and the cycle runs one dispatch per colour and chunk).
//! The dense inverse of the coarsest matrix is bound whole (at most about 4000 unknowns in 64-bit
//! numbers at 128 MiB; the default coarsest level has 500). The AMG kernels bind 11 storage buffers
//! per stage, those of the Eulerian two-fluid solver at most 13. The tightest binding of the Eulerian solver is the face area vectors (3 numbers a face, about 3 faces a
//! cell): about 1.8 M hexahedra in 64-bit numbers and 3.6 M in 32-bit ones on a device with 128 MiB bindings, beyond which `GpuTwoFluid::new` refuses the mesh by name.
//! Overset extra couplings ([`crate::solve::bicgstab_with`]) are not supported on the device.

mod alpha;
mod amg;
mod amgdev;
mod amgmixed;
mod context;
mod edges;
mod eulerian;
mod field;
mod fvk;
mod fvops;
mod gas;
mod geom;
mod kernels;
mod krylov;
mod ke;
mod leaning;
mod les;
mod levelgrav;
mod mesh;
mod openings;
mod prof;
mod sa;
mod simple;
#[cfg(test)]
mod testing;
mod transport;
mod turb;
mod twophase;
mod viscosity;
mod work;

pub use alpha::{GpuAlpha, GpuMixture};
pub use amg::RowChunk;
pub use amgdev::HostTopology;
pub use context::{reset_stats, shared_instance, stats, GpuContext, GpuStats, Precision, LONGEST_PACKET};
pub use eulerian::{kernel_bindings, widest_kernel, EulerianTimes, GpuTwoFluid, GpuTwoFluidOptions, PressureReport, MAX_BOUND_ARRAYS, NC_MAX, POP_SRC_MAX};
pub use field::{bc_code, DeviceMatrix, GpuArray, GpuField};
pub use fvk::{FvKernels, Role, P};
pub use fvops::{kernel_stats, reset_kernel_stats, Ddt, COPY_NAME, FvDevice, KernelStat, Op as FvOp, Plan, SolveAround, SolveJob, Step};
pub use gas::{GasFailure, GpuGas, Snapshot as GasSnapshot, WallData};
pub use geom::{coupled_check, geom_key, mark, GeomKey, GpuGeom, GpuWarped};
pub use kernels::{slot, Kernels, N_SCALARS};
pub use krylov::DeviceMethod;
pub use les::GpuLes;
pub use levelgrav::{AsBuf, GpuLevelGravity, MAX_GROUP as LEVEL_MAX_GROUP};
pub use mesh::{mesh_key, Chunk, GpuMesh, MeshKey};
pub use ke::GpuKe;
pub use sa::GpuSa;
pub use prof::{AmgProfile, KernelRow, LevelInfo, ProfileOptions};
pub use simple::{GpuSimple, GpuSimpleOptions, IterationInfo, PhaseTimes};
pub use transport::{Transport, TransportOptions};
pub use turb::{GpuDes, GpuTurbulence};
pub use twophase::{GpuTwoPhase, GpuTwoPhaseOptions, GravityFlux, LevelGravityFactory, LevelGravityPlan, TwoPhaseTimes};
pub use viscosity::{evaluate_law, GpuViscosity};
pub use work::{dispatch_dims, AmgTimes, Fuse, Op, Params, Work, DEFAULT_FUSE_ROWS};

use crate::amg::AmgSettings;
use crate::matrix::LduMatrix;
use crate::solve::{Controls, SolveInfo};
use crate::FvMesh;
use std::cell::Cell;
use std::sync::{Arc, Mutex, MutexGuard};

/// Workspaces kept (each is a mesh's vectors on the device), mesh uploads kept, and geometries
/// and operator sets ([`FvDevice`]) kept.
const KEEP_WORK: usize = 2;
const KEEP_MESH: usize = 4;
const KEEP_GEOM: usize = 4;
const KEEP_FV: usize = 2;

struct Cache {
    kernels: Vec<(Precision, Arc<Kernels>)>,
    meshes: Vec<(MeshKey, Arc<GpuMesh>)>,
    works: Vec<((MeshKey, Precision), Work)>,
    fv_kernels: Vec<(Precision, Arc<FvKernels>)>,
    geoms: Vec<((GeomKey, Precision), Arc<GpuGeom>)>,
    fvs: Vec<((GeomKey, Precision), FvDevice)>,
}

static CACHE: Mutex<Cache> =
    Mutex::new(Cache { kernels: Vec::new(), meshes: Vec::new(), works: Vec::new(), fv_kernels: Vec::new(), geoms: Vec::new(), fvs: Vec::new() });

thread_local! {
    static SOLVES: Cell<usize> = const { Cell::new(0) };
    static AMG_SOLVES: Cell<usize> = const { Cell::new(0) };
}

fn cache() -> MutexGuard<'static, Cache> {
    CACHE.lock().unwrap_or_else(|e| e.into_inner())
}

/// The shared device, or why there is none.
pub fn context() -> Result<Arc<GpuContext>, String> {
    GpuContext::shared()
}

/// The shared device if there is one (the reason is dropped).
pub fn try_context() -> Option<Arc<GpuContext>> {
    GpuContext::shared().ok()
}

/// How many solves the GPU has run for the calling thread (through [`pcg`], [`bicgstab`],
/// [`solve`] or the [`SymSolver::Gpu`](crate::solve::SymSolver::Gpu) hook).
pub fn solves_run() -> usize {
    SOLVES.with(|c| c.get())
}

/// How many of those solves ran with the AMG preconditioner (see [`Preconditioner`]).
pub fn amg_solves_run() -> usize {
    AMG_SOLVES.with(|c| c.get())
}

/// Forget the cached uploads and work vectors (frees the device memory; the context stays).
pub fn clear_cache() {
    let mut c = cache();
    c.works.clear();
    c.meshes.clear();
    c.fvs.clear();
    c.geoms.clear();
}

/// Run `f` on the workspace of `m` in precision `prec`, made (and kept) on first use. A device error
/// (validation, out of memory) during the work is returned as an error, and the cached uploads are
/// dropped.
pub fn with_work<R>(m: &FvMesh, prec: Precision, f: impl FnOnce(&mut Work) -> Result<R, String>) -> Result<R, String> {
    let ctx = context()?;
    if !ctx.supports(prec) {
        return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
    }
    let mut c = cache();
    let r = ctx.guarded(|| with_work_in(&ctx, &mut c, m, prec, f));
    if r.is_err() {
        c.works.clear();
        c.meshes.clear();
        c.kernels.clear();
    }
    r
}

fn shared_kernels(ctx: &Arc<GpuContext>, c: &mut Cache, prec: Precision) -> Result<Arc<Kernels>, String> {
    match c.kernels.iter().find(|(p, _)| *p == prec) {
        Some((_, k)) => Ok(k.clone()),
        None => {
            let k = Arc::new(Kernels::new(ctx, prec)?);
            c.kernels.push((prec, k.clone()));
            Ok(k)
        }
    }
}

fn shared_mesh(ctx: &Arc<GpuContext>, c: &mut Cache, m: &FvMesh) -> Result<Arc<GpuMesh>, String> {
    let key = mesh_key(m);
    match c.meshes.iter().position(|(k, _)| *k == key) {
        Some(i) => Ok(c.meshes[i].1.clone()),
        None => {
            let g = Arc::new(GpuMesh::upload(ctx, m)?);
            c.meshes.push((key, g.clone()));
            if c.meshes.len() > KEEP_MESH {
                c.meshes.remove(0);
            }
            Ok(g)
        }
    }
}

fn with_work_in<R>(ctx: &Arc<GpuContext>, c: &mut Cache, m: &FvMesh, prec: Precision, f: impl FnOnce(&mut Work) -> Result<R, String>) -> Result<R, String> {
    let key = mesh_key(m);
    let at = match c.works.iter().position(|(k, _)| *k == (key, prec)) {
        Some(i) => i,
        None => {
            let kernels = shared_kernels(ctx, c, prec)?;
            let mesh = shared_mesh(ctx, c, m)?;
            let w = Work::new(ctx, &kernels, &mesh)?;
            c.works.push(((key, prec), w));
            if c.works.len() > KEEP_WORK {
                c.works.remove(0);
            }
            c.works.len() - 1
        }
    };
    // most recently used last
    let entry = c.works.remove(at);
    c.works.push(entry);
    let last = c.works.len() - 1;
    f(&mut c.works[last].1)
}

/// Run `f` on the device operators of `m` in precision `prec`: the geometry, the pipelines and the
/// solver workspace are made on first use and kept, per mesh geometry (a mesh whose points have
/// moved is a new key) and precision, so the next call on the same mesh uploads nothing. Fields and
/// matrices made by `f` stay valid after it returns; keep them for the next call.
pub fn with_fv<R>(m: &FvMesh, prec: Precision, f: impl FnOnce(&mut FvDevice) -> Result<R, String>) -> Result<R, String> {
    let ctx = context()?;
    if !ctx.supports(prec) {
        return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
    }
    let mut c = cache();
    let r = ctx.guarded(|| with_fv_in(&ctx, &mut c, m, prec, f));
    if r.is_err() {
        c.fvs.clear();
        c.geoms.clear();
    }
    r
}

fn with_fv_in<R>(ctx: &Arc<GpuContext>, c: &mut Cache, m: &FvMesh, prec: Precision, f: impl FnOnce(&mut FvDevice) -> Result<R, String>) -> Result<R, String> {
    let key = (geom_key(m), prec);
    let at = match c.fvs.iter().position(|(k, _)| *k == key) {
        Some(i) => i,
        None => {
            let geom = match c.geoms.iter().position(|(k, _)| *k == key) {
                Some(i) => c.geoms[i].1.clone(),
                None => {
                    let g = Arc::new(GpuGeom::upload(ctx, m, prec)?);
                    c.geoms.push((key, g.clone()));
                    if c.geoms.len() > KEEP_GEOM {
                        c.geoms.remove(0);
                    }
                    g
                }
            };
            let fvk = match c.fv_kernels.iter().find(|(p, _)| *p == prec) {
                Some((_, k)) => k.clone(),
                None => {
                    let k = Arc::new(FvKernels::new(ctx, prec)?);
                    c.fv_kernels.push((prec, k.clone()));
                    k
                }
            };
            let kernels = shared_kernels(ctx, c, prec)?;
            let mesh = shared_mesh(ctx, c, m)?;
            let mut dev = FvDevice::from_parts(ctx, fvk, kernels, mesh, geom)?;
            dev.attach_topology(m);
            c.fvs.push((key, dev));
            if c.fvs.len() > KEEP_FV {
                c.fvs.remove(0);
            }
            c.fvs.len() - 1
        }
    };
    let entry = c.fvs.remove(at);
    c.fvs.push(entry);
    let last = c.fvs.len() - 1;
    f(&mut c.fvs[last].1)
}

/// A device of its own on `m` in precision `prec`, made from the shared pieces (the compiled pipelines, the uploaded mesh and
/// geometry): for a solver that keeps its device for a whole run ([`GpuGas`]) and so cannot work inside [`with_fv`]'s closure.
pub(crate) fn owned_fv(m: &FvMesh, prec: Precision) -> Result<FvDevice, String> {
    let ctx = context()?;
    if !ctx.supports(prec) {
        return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32", ctx.adapter_name));
    }
    let mut c = cache();
    let r = ctx.guarded(|| {
        let key = (geom_key(m), prec);
        let geom = match c.geoms.iter().position(|(k, _)| *k == key) {
            Some(i) => c.geoms[i].1.clone(),
            None => {
                let g = Arc::new(GpuGeom::upload(&ctx, m, prec)?);
                c.geoms.push((key, g.clone()));
                if c.geoms.len() > KEEP_GEOM {
                    c.geoms.remove(0);
                }
                g
            }
        };
        let fvk = match c.fv_kernels.iter().find(|(p, _)| *p == prec) {
            Some((_, k)) => k.clone(),
            None => {
                let k = Arc::new(FvKernels::new(&ctx, prec)?);
                c.fv_kernels.push((prec, k.clone()));
                k
            }
        };
        let kernels = shared_kernels(&ctx, &mut c, prec)?;
        let mesh = shared_mesh(&ctx, &mut c, m)?;
        let mut dev = FvDevice::from_parts(&ctx, fvk, kernels, mesh, geom)?;
        dev.attach_topology(m);
        Ok(dev)
    });
    if r.is_err() {
        c.fvs.clear();
        c.geoms.clear();
    }
    r
}

pub(crate) const AMG_UNSUITABLE: &str = "AMG does not suit this matrix (a row with a negative diagonal or a non-finite value)";

/// The preconditioner of the GPU's conjugate gradients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Preconditioner {
    /// The inverse diagonal: every cell on its own, no set-up, many iterations on a big or
    /// stretched mesh.
    Jacobi,
    /// The aggregation multigrid cycle of [`crate::amg`] with these settings: the set-up on the CPU
    /// (shared with, and cached like, the CPU's), the cycle on the device.
    Amg(AmgSettings),
}

impl Preconditioner {
    /// AMG with the multigrid settings of this thread ([`crate::solve::amg_settings`]) if they were
    /// set, else [`AmgSettings::gpu`] (the V cycle).
    pub fn amg() -> Preconditioner {
        Preconditioner::Amg(crate::solve::gpu_amg_settings())
    }

    /// What [`SymSolver::Gpu`](crate::solve::SymSolver::Gpu) takes for a system of `n_cells`
    /// unknowns: AMG from [`AmgSettings::auto_min_cells`] of this thread's settings upwards (as the
    /// CPU's `Auto`), Jacobi below. The cycle is the thread's if its settings were set, else the V
    /// cycle ([`AmgSettings::gpu`]).
    pub fn auto(n_cells: usize) -> Preconditioner {
        let s = crate::solve::gpu_amg_settings();
        if n_cells >= s.auto_min_cells {
            Preconditioner::Amg(s)
        } else {
            Preconditioner::Jacobi
        }
    }
}

/// Solve the symmetric system `a x = a.source` on the GPU by Jacobi-preconditioned CG, from the
/// start vector `x`. The same controls and residual as [`crate::solve::pcg`].
pub fn pcg(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision) -> Result<SolveInfo, String> {
    pcg_with(a, m, x, c, prec, Preconditioner::Jacobi)
}

/// Solve the symmetric system `a x = a.source` on the GPU by conjugate gradients with the
/// preconditioner `pre`, from the start vector `x`: the same controls, residual and stopping rule as
/// [`crate::solve::pcg`], and with [`Preconditioner::Amg`] the same hierarchy as its AMG.
pub fn pcg_with(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision, pre: Preconditioner) -> Result<SolveInfo, String> {
    let info = match pre {
        Preconditioner::Jacobi => with_work(m, prec, |w| w.pcg(a, x, c))?,
        Preconditioner::Amg(s) => {
            // a matrix AMG refuses is not a device error: leave the uploads alone
            if !crate::amg::suitable(a) {
                crate::amg::note(|t| t.fallbacks += 1);
                return Err(AMG_UNSUITABLE.into());
            }
            let info = with_work(m, prec, |w| w.pcg_amg(a, m, x, c, &s))?;
            AMG_SOLVES.with(|c| c.set(c.get() + 1));
            info
        }
    };
    SOLVES.with(|c| c.set(c.get() + 1));
    Ok(info)
}

/// [`pcg_with`] with AMG and the given settings.
pub fn pcg_amg(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision, settings: &AmgSettings) -> Result<SolveInfo, String> {
    pcg_with(a, m, x, c, prec, Preconditioner::Amg(*settings))
}

/// Solve `a x = a.source` on the GPU by BiCGStab with the Jacobi preconditioner (any matrix). The
/// same controls and residual as [`crate::solve::bicgstab`].
pub fn bicgstab(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision) -> Result<SolveInfo, String> {
    let info = with_work(m, prec, |w| w.bicgstab(a, x, c))?;
    SOLVES.with(|c| c.set(c.get() + 1));
    Ok(info)
}

/// Solve `a x = a.source` on the GPU by Jacobi sweeps (see [`DeviceMethod::Jacobi`]; `c.max_iter` is the number of sweeps): the
/// method for a nearly triangular matrix (upwind convection), on which BiCGStab with the same preconditioner is not steady.
pub fn jacobi(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision) -> Result<SolveInfo, String> {
    let info = with_work(m, prec, |w| w.jacobi(a, x, c))?;
    SOLVES.with(|c| c.set(c.get() + 1));
    Ok(info)
}

/// Solve `a x = a.source` on the GPU: CG for a symmetric matrix and BiCGStab otherwise, as
/// [`crate::solve::solve`] picks, both with the Jacobi preconditioner (see [`solve_with`]).
pub fn solve(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision) -> Result<SolveInfo, String> {
    solve_with(a, m, x, c, prec, Preconditioner::Jacobi)
}

/// [`solve`] with the preconditioner `pre` for a symmetric matrix. A matrix that is not symmetric
/// goes to BiCGStab, which has the Jacobi preconditioner only (the multigrid cycle is made for the
/// symmetric pressure-type matrices).
pub fn solve_with(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, prec: Precision, pre: Preconditioner) -> Result<SolveInfo, String> {
    if a.is_symmetric() {
        pcg_with(a, m, x, c, prec, pre)
    } else {
        bicgstab(a, m, x, c, prec)
    }
}

/// The hook of [`crate::solve::pcg`] for `SymSolver::Gpu`: a GPU solve in 64-bit numbers with the
/// AMG cycle for systems of [`AmgSettings::auto_min_cells`] unknowns or more and Jacobi below, or
/// `None` (nothing done, no error) when there is no device, it has no 64-bit floats, the mesh or
/// the hierarchy does not fit it, or AMG does not suit the matrix, and the CPU path runs instead.
pub(crate) fn pcg_hook(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> Option<SolveInfo> {
    let ctx = try_context()?;
    if !ctx.f64 {
        return None;
    }
    pcg_with(a, m, x, c, Precision::F64, Preconditioner::auto(x.len())).ok()
}
