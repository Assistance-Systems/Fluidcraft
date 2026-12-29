//! The Eulerian two-fluid solver on the device: [`GpuTwoFluid`] runs [`TwoFluid::step`] (volume-fraction transport, the
//! momentum operators of both phases, the partial elimination of drag, the pressure equation with its three correctors, and the
//! turbulence of the continuous phase) on fields that stay on the device (work packages E1, the closed box, E2, the open
//! boundaries and the ledger, E3, the lateral forces and the time-step control, E4, the turbulence, E5, the precision and the
//! robustness of the pressure solve, E6, the size classes of a population balance, E7, their break-up and coalescence, E8, the heat
//! between the phases, and E9, the expanding gas, of the Eulerian port).
//!
//! What runs on the device: laminar flow or the k-ω SST model of the continuous phase, with wall, slip, empty, inlet, pressure-outlet
//! and degassing patches, one bubble or particle diameter at constant densities or the size classes of a population balance carried
//! with the dispersed phase (up to [`NC_MAX`] of them, with the inlets' own class shares) and the Sauter mean diameter of every cell in
//! the interphase forces, with the break-up and coalescence of the classes (Luo and Svendsen's and Prince and Blanch's kernels or the
//! constant ones, up to [`POP_SRC_MAX`] classes), the heat between the phases (the temperatures of both phases with their convection, conduction and
//! the five thermal conditions of the patches, and the exchange of heat of the Ranz and Marshall or a constant Nusselt number; 64-bit numbers only),
//! the dispersed gas that expands (an ideal gas whose density follows the absolute pressure and its temperature, its mass carried with the dispersed
//! volume flux, the dilatation and the compressibility in the pressure equation, the bubbles' diameter that follows the density, the pressure's level held
//! in the cell highest against gravity where no outlet holds it; with or without the population balance, the heat and the SST model; both precisions where
//! there is no heat), the five drag laws with the packing limit, virtual mass with its convective parts, the lift force (none, a
//! constant coefficient, or Tomiyama's) and Antal's wall lubrication, Sato's bubble-induced viscosity, the turbulent dispersion of Burns
//! and of Lopez de Bertodano, the continuous phase's eddy viscosity in the dispersed phase, the pinned pressure of a domain without a
//! pressure outlet and the pressure held by the outlets of one with, the level flux of the degassing surface, and the ledger of what
//! crosses the boundaries ([`GpuTwoFluid::ledger`], [`GpuTwoFluid::volumes`], [`GpuTwoFluid::holdup`], [`GpuTwoFluid::imbalance`]); the
//! time step is controlled on the device ([`GpuTwoFluid::max_dt`], [`GpuTwoFluid::courant`]). [`TwoFluid::gpu_blockers`] names everything
//! else (the other turbulence models and the options of the turbulence that the device does not have, more size classes than the device
//! carries and than its break-up and coalescence kernels take, thermal conditions that do not fit the patches or hold a number the device cannot
//! take, periodic faces) and
//! [`GpuTwoFluid::new`] refuses such a case. Both precisions run (`Precision::F64` and `Precision::F32`; heat between the phases only in the first,
//! [`GpuTwoFluid::new`] refuses it in 32-bit numbers by name), and the pressure equation can be
//! solved with the mixed-precision multigrid ([`DeviceMethod::PcgAmgMixed`]); which precision suits which case is the decision table of
//! the module documentation of `gpu` (work package E5).
//!
//! A time step is the CPU's, operation for operation (the equations and their discretisation are those of `eulerian/mod.rs`,
//! which is the specification):
//!
//! 1. the first step makes the starting fluxes divergence free with one correction;
//! 2. the volume fraction moves with the fluxes of the last step, in sub-steps of a Courant number of 0.45 whose count the device
//!    decides itself (`k_eu_rate` and `k_eu_nsub`): the host encodes the count of the last step plus one with every
//!    sub-step guarded by `k < n` and reads the control block back once, a second submission follows only when the guess was low.
//!    A sub-step is the inner faces' flux (`k_eu_aface`), the boundary faces' (`k_eu_abnd`: an inlet's own phase fluxes, an outlet's
//!    upwind flux and drift, a degassing face's dispersed outflow) with the booking of what crossed in per-face accumulators, split by
//!    sign per face and sub-step as the CPU's ledger does, and the update of the cells (`k_eu_aupd`); the step's last submission sums the
//!    accumulators over the faces into the control block, which the host adds to the ledger. With a population balance the size classes
//!    move in the same sub-steps (`k_eu_popshare` and `k_eu_popadv` after the fluxes and before the update, `k_eu_renorm` after it, once
//!    for each chunk of eight classes) and the Sauter mean diameters of the cells are made again (`k_eu_d32`) at the end of the transport.
//!    With turbulent dispersion the diffusivity of the volume fraction (Burns': the eddy viscosity over the turbulent Prandtl number and
//!    the larger of the continuous fraction and 0.2; Lopez de Bertodano's: the coefficient times the density and k over the drag per
//!    fraction) is formed once per step from the eddy viscosity, k, the fractions and the velocities of its start (`k_eu_dcell`, then
//!    `k_eu_dface` with the face's geometry factor), adds `- D |S|^2/(d.S) (alpha_N - alpha_P)` to each inner face's flux in every
//!    sub-step and `2 D |S|^2/(d.S)` to the face's rate in the count of sub-steps (`k_eu_rate`), so that the device decides the CPU's
//!    count;
//! 3. with a population balance that has a break-up or a coalescence kernel (work package E7), once in the step, after the transport and
//!    before the first corrector (`TwoFluid::population_step`): the dissipation rate of every cell (`k_eu_popeps`: `0.09 k^2 / nu_t` of the
//!    turbulence model's fields where the eddy viscosity is above zero, 0 where it is not and without turbulence), the sources of every
//!    cell (`k_eu_pop_src`, one thread a cell: the CPU's `PopBal::cell_sources` over the step, the coalescence rates of the pairs of
//!    classes (Prince and Blanch's from the dissipation rate or the constant one), the break-up rates at the quadrature's nodes (Luo and
//!    Svendsen's integral or the constant frequency), then the adaptive inner loop, at most 400 steps of a fifth of the fastest loss time,
//!    with the fixed-pivot distribution of the new bubbles read from the class table, and the classes scaled to the cell's volume
//!    fraction at the end; a cell with less than 1e-12 of dispersed volume, or without a dissipation rate where a kernel needs one, is
//!    left alone), the flag that says they ran (`k_eu_popdone`: the plan can run twice in a step when a multigrid solve is refused, and the
//!    sources must not) and the Sauter mean diameters again (`k_eu_d32`), which the forces of the step's correctors use, as on the CPU.
//!    These dispatches are the first ones of the first corrector's first submission, ahead of its assembly (they cost no submission and
//!    no read-back of their own: `3 + chunks` dispatches a step);
//! 4. with heat between the phases (work package E8), once in the step, after the transport and the population balance's sources and before
//!    the first corrector (`TwoFluid::heat_step`): the cells' interphase coefficient `H = Nu k_c / d 6 alpha / d` (`k_eu_hprep`: the Nusselt number
//!    of Ranz and Marshall of the particle Reynolds number of the slip, or a constant one, and the Sauter mean diameter of the cell **after**
//!    the sources, which is why the sources run ahead of the heat), the matrices of the two phases (`k_eu_hterm`: the time term with the
//!    dispersed fraction before the transport, which the transport's first command keeps, and after it; `k_eu_hface`: the implicit upwind convection
//!    with the phases' volume fluxes of the transport and the conduction `(1 - alpha_f) (k_c / rho_c c_pc + nu_t / Pr_t) |S|^2/(d.S)` of the
//!    continuous phase and `alpha_f nu_t / Pr_t` of the dispersed phase when it follows the continuous phase's eddies; `k_eu_hbnd`: the boundary
//!    faces' shares, the flux the phase carries out of the cell or in from the inlet at the inlet's temperature, and on a no-slip wall the
//!    continuous phase's conductance at a fixed temperature, a heat flux or convection to the surroundings (two resistances in series), with
//!    the conductivity the wall treatment's viscosity gives; `k_eu_hcell`: the cell gathers the faces in increasing face order, so the sums are
//!    the CPU's), the two solves side by side (BiCGStab with the Jacobi preconditioner, the CPU's rule of a normalised residual of 1e-12 and 1000
//!    iterations; the host takes the conjugate gradients where a matrix is symmetric, and the two agree to the solves' tolerance) and the exchange
//!    between the phases, exact over the step (`k_eu_hexch`: the heat-capacity-weighted mean of a cell stays, the difference of the two
//!    temperatures decays as `exp(-dt H (1/C_c + 1/C_d))`, and `q` is the heat the dispersed phase took over the step). The population's
//!    sources (when it has them) are the first dispatches of the heat's first submission, the assembly follows them, and the exchange is
//!    the plan that runs after the solves: the heat is one submission and one read-back more than a step without it (the read-back carries
//!    the solves' residuals), a second submission only when a solve needs more iterations than its first block (sized, as the pressure's, by
//!    the iterations of the step before). With heat on the first corrector's plan has no sources in it. The temperatures `tc`, `td` and the
//!    heat `q` of the last step, in W/m^3, live on the device and are loaded by [`GpuTwoFluid::load`] and returned by [`GpuTwoFluid::to_host`];
//!    the thermal condition of every boundary face is a table of three planes made from the host's (`thermal_table`: an empty patch none, an
//!    inlet condition an inlet's, a wall's temperature, flux and convection a wall's only on a wall patch, as the host reads them);
//! 5. three pressure correctors (`TwoFluid::settings.correctors`): the drag, virtual-mass and viscosity of every cell
//!    (`k_eu_pair`: the continuous phase's is the molecular one plus the eddy viscosity plus Sato's `bit alpha d |u_r|` of the corrector's own
//!    velocities, the dispersed phase's the molecular one plus, when the setting is on, the eddy viscosity; with a population balance the
//!    diameter `d` and the Eotvos number of the drag laws are each cell's own, from `k_eu_d32`, in the drag, the viscosity, the lift force,
//!    the wall lubrication and the dispersion; `k_eu_bnu` makes the boundary
//!    faces' viscosity, the wall treatment's `wall_nu` of the turbulence on no-slip walls), the explicit forces (`k_eu_force`: the virtual mass's convective parts, the lift force from the curl of the continuous
//!    phase's velocity, Antal's wall lubrication from the wall distance and normal that the host uploads once), the momentum operators of the phases (`k_eu_opface`, `k_eu_opbnd`, `k_eu_opcell`: upwind
//!    convection in non-conservative form, diffusion, boundary shares, the diagonal and H), the elimination
//!    (`k_eu_elim`), the pressure difference that carries the mixture's weight across each face (`k_eu_carry`), the face fluxes and the
//!    pressure matrix (`k_eu_pface` for the inner faces; for the boundary faces `k_eu_afb`, the
//!    fraction the phases are weighted with, `k_eu_obnd` for the outlets, `k_eu_bstar`, `k_eu_bsum`, `k_eu_lvl` and `k_eu_bfix` for the
//!    inlets and the degassing surface with the five sums of its level flux; then [`FvDevice::laplacian`], `k_eu_psrc` and, when no
//!    outlet holds the pressure, the pin of its level), the solve (the pressure matrix is symmetric: [`DeviceMethod::PcgAmg`], or the
//!    mixed-precision [`DeviceMethod::PcgAmgMixed`], with Jacobi-preconditioned CG and then BiCGStab as the ladder it goes down when a solve
//!    is refused or does not meet its rule: see [`GpuTwoFluidOptions`]) and the correction of fluxes (`k_eu_flux`, `k_eu_fout`), boundary
//!    pressures (`k_eu_pbnd`) and, with the net force on the mixture in each cell (`k_eu_net`: from what the pressure differences across its
//!    faces have beside the weight), velocities (`k_eu_ucorr`). The assembly runs in the first submission of the solve and the correction in its last one, so a corrector
//!    costs the solve's own submissions and read-backs and nothing else. The first block of iterations of a corrector's solve is sized by
//!    what the same corrector needed in the step before (the three differ), so that one block is enough: a step is 7 submissions and
//!    read-backs, 8 with turbulence;
//! 6. with turbulence, the update of k and ω after the last corrector (`TwoFluid::update_turbulence`): [`GpuTurbulence`] (the k-ω SST of
//!    `gpu_sst`, made from the host's model without rebuilding its boundary values from the velocity gradient, which the CPU's two-fluid
//!    solver does not do) takes one Euler step of the step's `dt` with the mixture flux and the continuous phase's velocity of the last
//!    correction; k and ω shift their old levels once per step in the first corrector's first submission, as the CPU's `store_old`, and the
//!    eddy viscosity stays what the step began with through the correctors. The two linear solves run side by side in one submission and
//!    the statistics of the end of the step ride on their read-back, so a turbulent step costs one submission and one read-back more than a
//!    laminar one.
//!
//! No kernel binds more than 13 arrays (the six velocity components, the packed fields and the planes of the face arrays make
//! that possible: see `eulerian.wgsl`; the boundary faces' kernels split the kinds of boundary between them for the same reason; the heat's
//! kernels bind 7 to 11: `k_eu_hface` 11, `k_eu_hprep` 10, `k_eu_hcell`, `k_eu_hbnd` and `k_eu_hexch` 9, `k_eu_hterm` 7; the gas's below);
//! [`widest_kernel`] reports the widest kernel this process has built (the first of the kernels with 13 that it built).
//!
//! The cost of the heat for the host (work package E8, `gpu_eulerian_heat.rs`, on a software device): a step is 7 submissions and 7 read-backs
//! laminar and 8 and 8 with SST without heat (the same in both precisions), and **with heat 8 and 8, 9 and 9**: one more of each, the heat's one
//! submission with its read-back; the population balance's sources add dispatches and nothing else in either case. In steady state that is
//! `7 + 1` and `8 + 1` (the first step takes 15 to 16 submissions with heat against 14 to 15 without);
//! a solve that needs more iterations than its predicted block (the heat's blocks are sized by the step before's iterations: `n + 1 + n/8`)
//! costs a submission more. The dispatches: the assembly and the exchange are 10 (`k_eu_hprep`, four for each phase, `k_eu_hexch`) and the rest
//! of the 304 a step the laminar column takes more (312 with SST; 559 against 255 and 712 against 399 a step) are the two solves' blocks
//! (6 and 10 iterations a step on average at the 1e-12 rule). On the software device the heat takes 41 to 47 percent of a laminar step (22 to 33 ms of 55 to 76 ms) and 33 to 36 percent of an SST step in
//! 64-bit numbers ([`EulerianTimes::heat`]); what it costs on a card is not measured.
//!
//! **The expanding gas** (work package E9: the host's `init_gas`, `gas_advect` and `gas_update` of `eulerian/thermo.rs`, which are the specification, and the
//! gas's terms in `TwoFluid::correct`). The dispersed phase is an ideal gas, `rho_d = p_abs M / (R T_d)` with `p_abs = p_ref + p + rho_c |g| (x_top - x.up)` and
//! `T_d` the heat's `td` of the cell where the case has heat and the settings' temperature where it has not (the settings of the host's gas state, which the
//! host reads, not the case's). What lives on the device: the gas state `gst` (five planes of the cells: the gas mass `alpha rho`, the dilatation, the
//! compressibility `alpha / p_abs`, the pressure the density was taken at, the static pressure's offset), the cells' diameters `dia` (six planes, shared with the
//! population balance's: the Sauter mean diameter, the diameter the forces use, the two Eotvos numbers, the dispersed phase's density of the cell, the flags that
//! say the gas is started and the compressibility's pressure is valid), the faces' accumulators of the gas mass that crossed the boundary (in and out, summed
//! over the sub-steps) and the control block's slots 14 and 15 (the step's gas mass in and out), 27 (the expansion) and 31 (the gas mass at the start). What runs:
//!
//! * the **start** (`init_gas`, after the first projection: the density of every cell from the hydrostatic pressure and the temperature, the mass `alpha rho`,
//!   the mass in the domain) is the head of the first transport's first plan, ahead of the count of sub-steps, and only when it is due (`k_eu_gasinit`,
//!   `k_eu_wsum` and `k_red_fin`, then the diameters again); [`GpuTwoFluid::load`] of a state whose gas has started does not run it again;
//! * the **mass** is carried in every sub-step of the transport after the fluxes and before the update of the volume fraction (`k_eu_gasadv`: each cell
//!   gathers its faces in increasing face order, an inner face carries the density of the donor cell, a boundary face the cell's, times the cell's temperature
//!   over the inlet's on an inlet with a thermal condition; the mass is not below 0; the boundary faces book what they carried in and out), as `gas_advect`;
//! * the **update** (`gas_update`: the density from the present pressure, the volume fraction `clamp(mass / rho, 0, 1 - 1e-9)`, the dilatation
//!   `(alpha - alpha_old) / dt + div(gd) / V` with the divergence of the dispersed fluxes of the step gathered in the host's order, the compressibility, the
//!   pressure the density was taken at; `k_eu_gas`) is the head of the first corrector's first submission, or of the heat's with heat, followed with
//!   a population balance by the classes scaled to the new fraction (`k_eu_ctot`, `k_eu_renorm`: the host's `renormalise`, with the guard of the
//!   sub-steps' renormalisation off) and by the diameters again (`k_eu_d32`). It is idempotent from the same state, so that the plan that a pressure solve
//!   runs again after a block of iterations does no harm;
//! * the **pressure equation** has the dilatation the liquid must make room for (`source += dilatation V`) and the gas's response to the correction's own
//!   pressure change, implicitly (`diag += compress V / dt`, `source += compress V / dt p_used`; `k_eu_gasp` after `k_eu_psrc`); where no outlet holds the
//!   pressure its level is held in the cell highest against gravity (`k_eu_gpin` in place of the first cell's pin), and the degassing surface's level flux
//!   has the gas's expansion in it, the sum of the dilatation times the cell volumes (`k_eu_wsum`, `k_red_fin`; only where no outlet holds the pressure);
//! * every kernel that has the dispersed phase's density takes the **cell's own** (plane 4 of `dia`): the drag's and virtual mass's pair (`k_eu_pair`), the
//!   forces (`k_eu_force`), the elimination (`k_eu_elim`: with it the slip that the weight gives the phases and the weight of the mixture, which the
//!   kernels after it take from there) and the heat's volumetric heat capacity (`k_eu_hprep`: from `rho`);
//! * the **bubbles' diameter** follows the density, `d = d_32 (rho_d,settings / rho)^(1/3)` (the host's `pair_at`; `eu_cbrt`: the exponential of a third of the
//!   logarithm and a Newton step, 1e-16 to 2.4e-16 of the diameter from the host's `cbrt`), and so do the Eotvos numbers; the population balance's sources take the
//!   volume scale of the cell's gas (the second plane of `k_eu_popeps`).
//!
//! The gas costs the host nothing: **no submission and no read-back** (a step is 7 and 7 laminar, 8 and 8 with SST, 8 and 8 and 9 and 9 with heat, with and
//! without the gas, in both precisions, and the first step the same number of submissions), and by name 9 dispatches a step (11 with the one chunk of eight
//! classes of a population balance): `k_eu_gasadv` in each of the sub-step slots of the transport's plan (the count of the last step plus one: 3 for a step of
//! 2 sub-steps; the slots a step does not use return at once), `k_eu_bsum` for the mass at the boundaries, `k_eu_gas`, `k_eu_d32`, `k_eu_gasp` in each of the three
//! correctors, and with the classes `k_eu_ctot` and `k_eu_renorm`; and one buffer copy (the volume fraction the transport starts from, which the heat keeps without
//! the gas as well). With heat a step with gas takes more dispatches than without (the heat's solves iterate otherwise: another problem). The kernels bind
//! 13 arrays (`k_eu_gas`, `k_eu_gasadv`, the widest there is; `k_eu_force`, `k_eu_opcell` and `k_eu_pface` bind 13 too),
//! `k_eu_gasinit` and `k_eu_gasp` 6, `k_eu_wsum` 3, `k_eu_gpin` and `k_eu_ctot` 2 ([`kernel_bindings`] gives the tally of every kernel built).
//!
//! The expanding gas runs in both precisions where there is no heat (heat stays 64-bit): the kernels alone agree with the host to 2.5e-7, the stages to 2e-4
//! in the dilatation, 2e-4 in the velocities and 5e-4 in the fluxes, the runs of 30 to 40 steps to 3e-4 in every field, and the deep column of the CPU's test
//! (20 m, 150 s) has the CPU's flux ratios, a gas mass that is kept to 6e-8 and diameters that follow the density to 4e-7: the decision table of the module
//! documentation of `gpu` has the numbers.
//!
//! Precision (work package E5): every kernel, the packing of the arrays, the control block, the ledger's sums and the constants run in 64-bit
//! numbers (`Precision::F64`, the CPU's to round-off) and in 32-bit ones (`Precision::F32`, which needs no 64-bit floats in shaders; the
//! literals that need a 64-bit range are the prelude's `TINY`). The stopping rule of the pressure solves is [`GpuTwoFluid::default_pressure_controls`]
//! unless the options set one; the turbulence's linear solves have the CPU's controls with the absolute tolerance floored at 1e-7 in 32-bit
//! numbers (the SST column stops on the relative part and the floor changes nothing there; a tolerance of 1e-18 is reached in 32-bit
//! numbers as well and agrees no closer after 40 steps). [`GpuTwoFluid::pressure_report`] says what the pressure solves of the last step did
//! (the iterations, the rungs of the ladder, the solves that did not meet their rule, the builds of the multigrid structure) and
//! [`GpuTwoFluid::phase_times`] where the time of a step went.
//!
//! The step's Courant number comes from the control block the step reads anyway; [`GpuTwoFluid::max_dt`] is the CPU's `max_dt` (the
//! Courant number of the fluxes at a step of 1 s, taken from that read-back, or from one submission of its own when the state was just
//! loaded, against the host's speed hint over the smallest cell spacing; no longer than the time before it).
//!
//! **Thick phases** (glycerol, oil): the CPU ends a long step with a solve of the whole friction in them (`eulerian::friction`). The device has
//! not got that. Where a step would leave out more than a hundredth of the friction, [`GpuTwoFluid::max_dt`] gives the longest one that does not and
//! [`GpuTwoFluid::step`] refuses a longer one.
//!
//! The 64-bit results are the CPU's to round-off in the stages (the same state in, the same arithmetic in the same order: the
//! transport and its ledger to 1e-13, an operator and its elimination to 1e-12 of the largest entry, the five sums of the level flux
//! to 1e-13, the dispersion's diffusivity to 1e-12) and to 1e-9 over a run (the linear solves stop at a tolerance, and the CPU's and the
//! device's agree to that, not to the bit; the volume fraction to 1e-8 and the turbulence's fields to 1e-7 with the turbulence).

use super::context::{read_staging, GpuContext, Precision};
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role;
use super::fvk::Role::*;
use super::fvops::{FvDevice, Op, Plan, SolveAround, SolveJob, Step};
use super::geom::{pack, unpack};
use super::krylov::DeviceMethod;
use super::turb::GpuTurbulence;
use crate::amg::AmgSettings;
use crate::eulerian::friction::thick_phases;
use crate::eulerian::popbal::{PopBal, PopSettings};
use crate::eulerian::thermo::{HeatSettings, ThermalPatch};
use crate::eulerian::{up_of, Ledger, PatchBc, Settings, StepStats, TwoFluid, GPU_POP_CLASSES_MAX, GPU_POP_SOURCES_CLASSES_MAX};
use crate::field::{Bc, ScalarField};
use crate::ops::TimeScheme;
use crate::solve::{Controls, SolveInfo};
use fluidcraft_case::eulerian::{Contamination, DragLaw, LiftModel, Pair, TurbulentDispersion, WallLubrication, G0, PACKING_DRAG, PACKING_RAMP};
use fluidcraft_case::eulerian_pop::{Breakup, Coalescence, HeatTransfer};
use fluidcraft_mesh::geom::{dot, norm};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// The most arrays a kernel of this solver binds (the parameters aside): what every device with the usual limit of storage buffers
/// per shader stage can run.
pub const MAX_BOUND_ARRAYS: usize = 13;

/// A pressure solve that ends without meeting its stopping rule but within this factor of the rule's residual is kept as it is (it is counted
/// as not converged); a worse one goes down the ladder of methods.
const LADDER_GRACE: f64 = 10.0;

/// The most sub-steps of the volume fraction's transport in a step (the CPU's; their Courant number, 0.45, is in `eulerian.wgsl`).
const MAX_SUBSTEPS: usize = 1000;

/// The most size classes of a population balance the device carries (work package E6). The classes are kept 8 to an array of 8 planes of the
/// cells (`ceil(classes / 8)` arrays, 8 bytes a class and cell in 64-bit numbers), and the class table, the shares and the diameters of the
/// cells add a few numbers per cell; a case with more classes is refused by name ([`TwoFluid::gpu_blockers`]). The case file takes 2 to 40.
pub const NC_MAX: usize = GPU_POP_CLASSES_MAX;

/// The classes in one array of the population balance's fractions (the planes of one chunk).
const POP_CHUNK: usize = 8;

/// The most size classes the break-up and coalescence kernels take (work package E7): the case file's own most, 40. The kernel of a cell keeps the
/// classes, the coalescence rates of their pairs and the break-up rates at the quadrature's nodes in private memory, which grows with the square of
/// the classes (820 pairs, 400 break-up rates, 280 numbers of one per class and a few more at 40: about 1500 numbers a thread, 12 kB in 64-bit
/// numbers); a case that has a kernel and more classes is refused by name ([`TwoFluid::gpu_blockers`]), and one without carries [`NC_MAX`].
pub const POP_SRC_MAX: usize = GPU_POP_SOURCES_CLASSES_MAX;

/// The arrays of classes the source kernel binds: it reads and writes every class of a cell, `POP_SRC_MAX / POP_CHUNK` chunks of them (the
/// kernel's layout is the same whatever the case: chunks the case has no classes for are one-number arrays that it never reads).
const SRC_CHUNKS: usize = POP_SRC_MAX / POP_CHUNK;

/// The nodes of the quadrature of the daughters' volume fraction on (0, 1/2) (the host's `PopBal` nodes: a 10-point Gauss rule).
const SRC_NODES: usize = 10;

/// The first entry of the source table after its constants (see the head of the section in `eulerian.wgsl`).
const SRC_HEAD: usize = 16;

/// The molar gas constant of the host's ideal gas (`thermo.rs`, private there): J/(mol K).
const R_UNIVERSAL: f64 = 8.314_462_618_153_24;

/// The planes of the cells' diameters `dia` (the population balance's, or the expanding gas's alone): the Sauter mean diameter, the diameter the interphase forces
/// use, the Eotvos numbers of that diameter and of the bubble's largest horizontal size, the dispersed phase's density of the cell (work package E9) and the
/// flags of the expanding gas (number 0: started, number 1: the compressibility's pressure is valid).
const DIA_PLANES: usize = 6;

static WIDEST: Mutex<(usize, &'static str)> = Mutex::new((0, ""));

/// The most arrays each kernel has had bound in this process (work package E9: the tally of every kernel, `widest_kernel` is the largest of them).
static BINDINGS: Mutex<Vec<(&'static str, usize)>> = Mutex::new(Vec::new());

/// The most arrays one kernel of this solver has bound in this process (the storage buffers: the geometry, the arrays and the
/// constants, as the device's limit counts them) and its name.
pub fn widest_kernel() -> (usize, &'static str) {
    *WIDEST.lock().unwrap_or_else(|e| e.into_inner())
}

/// The most arrays each kernel of this solver has had bound in this process, by the kernel's name in the order they were first built (the tally behind
/// [`widest_kernel`]; the kernels' own header comments in `eulerian.wgsl` give the same numbers).
#[doc(hidden)]
pub fn kernel_bindings() -> Vec<(&'static str, usize)> {
    BINDINGS.lock().unwrap_or_else(|e| e.into_inner()).clone()
}

/// One op, refused when it binds more arrays than [`MAX_BOUND_ARRAYS`] (whatever the device would allow), noting the widest.
fn eop(dev: &FvDevice, kernel: &'static str, geo: &[Role], io: &[(Role, &wgpu::Buffer)], scalars: &[f64], ints: &[u32], threads: usize) -> Result<Op, String> {
    let bound = geo.len() + io.len() + usize::from(!scalars.is_empty());
    {
        let mut w = WIDEST.lock().unwrap_or_else(|e| e.into_inner());
        if bound > w.0 {
            *w = (bound, kernel);
        }
        let mut b = BINDINGS.lock().unwrap_or_else(|e| e.into_inner());
        match b.iter_mut().find(|(k, _)| *k == kernel) {
            Some(e) => e.1 = e.1.max(bound),
            None => b.push((kernel, bound)),
        }
    }
    if bound > MAX_BOUND_ARRAYS {
        return Err(format!("the kernel {kernel} binds {bound} arrays; the Eulerian kernels bind at most {MAX_BOUND_ARRAYS} so that they run on every device"));
    }
    dev.op(kernel, geo, io, scalars, ints, threads)
}

fn push(plan: &mut Plan, op: Result<Op, String>) -> Result<(), String> {
    plan.push(Step::Dispatch(op?));
    Ok(())
}

/// How the device solves the pressure equation.
#[derive(Clone, Copy, Debug)]
pub struct GpuTwoFluidOptions {
    /// The pressure equation's solver (symmetric): [`DeviceMethod::PcgAmg`] with the GPU's multigrid settings by default, or
    /// [`DeviceMethod::PcgAmgMixed`] (in a 64-bit run the multigrid cycle in 32-bit numbers and everything else in 64-bit ones, so that the
    /// answer is the 64-bit solve's to its tolerance; in a 32-bit run it is `PcgAmg`). When the hierarchy does not suit the matrix or fit
    /// the device the solve goes on with [`DeviceMethod::Pcg`] for the rest of the run and says so in [`GpuTwoFluid::pressure_fallback`]; when
    /// a solve ends without meeting its stopping rule the next method takes it on from where it stopped (Jacobi-preconditioned CG, then
    /// BiCGStab), and [`GpuTwoFluid::pressure_report`] counts it.
    pub pressure: DeviceMethod,
    /// The stopping rule of every pressure solve; `None` is [`GpuTwoFluid::default_pressure_controls`] of the run's precision.
    pub pressure_controls: Option<Controls>,
    /// The most iterations the first choice of method may take before the next one goes on from where it stopped (`None`: the stopping
    /// rule's own `max_iter`). A multigrid solve takes tens of iterations; a budget of a few hundred bounds what a hierarchy that does not
    /// suit the matrix costs before the ladder takes over.
    pub first_choice_iterations: Option<usize>,
    /// Lifts the refusal of heat between the phases in 32-bit numbers ([`GpuTwoFluid::new`] names it: the decision table of the module
    /// documentation of `gpu` has the measurements), so that the tests that made the measurements can repeat them. Not for runs.
    #[doc(hidden)]
    pub measure_heat_in_32_bit: bool,
}

impl Default for GpuTwoFluidOptions {
    fn default() -> Self {
        GpuTwoFluidOptions { pressure: DeviceMethod::PcgAmg(AmgSettings::gpu()), pressure_controls: None, first_choice_iterations: None, measure_heat_in_32_bit: false }
    }
}

/// What the pressure solves of the last step did ([`GpuTwoFluid::pressure_report`]): the three correctors (and the projection of the first
/// step), each of them a solve down the ladder of methods (the options' choice, Jacobi-preconditioned CG, BiCGStab).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PressureReport {
    /// Solves of the step (one per corrector, whatever method they ended with).
    pub solves: usize,
    /// Iterations of all of them, whatever the method.
    pub iterations: usize,
    /// Times a solve went down a rung: the first choice was refused by the matrix or the device, or it ended without meeting its rule and
    /// the next method took the solve on from there.
    pub fallbacks: usize,
    /// Solves whose last method ended without meeting the rule (the step went on with the best pressure it had, as the CPU's does).
    pub unconverged: usize,
    /// How many solves ended with each method: the multigrid-preconditioned CG (64-bit or mixed-precision cycle), Jacobi-preconditioned CG,
    /// BiCGStab. The three add up to `solves`.
    pub with_multigrid: usize,
    pub with_cg: usize,
    pub with_bicgstab: usize,
    /// Times the structure of the multigrid hierarchy was built on the host in the step (the aggregation of the matrix and the dense inverse of
    /// its coarsest level): the first solve of a run builds one, and more than 3 percent of the strong connections turning weak or
    /// the other way round build another ([`crate::amg`]).
    pub amg_builds: usize,
    /// The largest final residual of the step's solves (normalised as [`crate::solve`] does).
    pub worst_residual: f64,
}

impl PressureReport {
    /// This report with `other` added (the counts summed, the worst residual the larger one).
    pub fn plus(&self, other: &PressureReport) -> PressureReport {
        PressureReport {
            solves: self.solves + other.solves,
            iterations: self.iterations + other.iterations,
            fallbacks: self.fallbacks + other.fallbacks,
            unconverged: self.unconverged + other.unconverged,
            with_multigrid: self.with_multigrid + other.with_multigrid,
            with_cg: self.with_cg + other.with_cg,
            with_bicgstab: self.with_bicgstab + other.with_bicgstab,
            amg_builds: self.amg_builds + other.amg_builds,
            worst_residual: self.worst_residual.max(other.worst_residual),
        }
    }
}

/// Wall time of the phases of one step in seconds, from [`GpuTwoFluid::phase_times`]: filled by a step run with [`GpuTwoFluid::profile`] set,
/// which waits for every phase (the submissions that a normal step merges are then separate: the sum is more than the unprofiled step's time).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EulerianTimes {
    /// The transport of the volume fraction: its sub-steps with the ledger and the read-back of the control block (the population balance's
    /// part of them is in `population`).
    pub transport: f64,
    /// The population balance's part of the step: the size classes' advection and renormalisation in every sub-step and the Sauter mean
    /// diameter of the transport's end, and, with a break-up or a coalescence kernel (work package E7), the dissipation rate, the sources and the
    /// Sauter mean diameters after them (in a profiled step they run as a submission of their own, ahead of the first corrector); 0 without a
    /// population balance.
    pub population: f64,
    /// The assembly of the correctors: the phase pair's terms, the forces, the momentum operators, the elimination of drag and the pressure
    /// matrix (all correctors, and the projection of the first step).
    pub assembly: f64,
    /// The pressure solves (all correctors): the matrix's copy, the multigrid set-up and the iterations, the ladder's later rungs included.
    pub pressure_solve: f64,
    /// The correction of the fluxes, the boundary values and the velocities, and the statistics of the end of the step with the read-back.
    pub correction: f64,
    /// The turbulence update (k and omega, their solves, the eddy viscosity) with the statistics of the end of the step; 0 for laminar flow.
    pub turbulence: f64,
    /// The heat transfer between the phases (work package E8): the matrices of the two phases, their solves and the exchange, one submission (the
    /// population balance's sources that run ahead of it are in `population`); 0 without heat.
    pub heat: f64,
    /// The expanding gas's update after the transport (work package E9: the density, the volume fraction and the dilatation from the mass, the classes' scaling
    /// and the diameters again; in a profiled step a submission of its own, ahead of the first corrector); 0 without expanding gas.
    pub gas: f64,
    /// The whole step, from the first command to the last result (the phases and what the host does between them).
    pub step: f64,
}

/// The slots of the control block (see the head of `eulerian.wgsl`).
const CTL_DT: usize = 0;
const CTL_N: usize = 2;
const CTL_MIN: usize = 4;
const CTL_MAX: usize = 5;
const CTL_CLIPPED: usize = 9;
const CTL_COURANT: usize = 10;
const CTL_CONTINUITY: usize = 11;
const CTL_BAD: usize = 12;
/// The Courant number of the face fluxes at a step of 1 s (`TwoFluid::courant(1.0)`), which the time-step control takes the largest of.
const CTL_COURANT1: usize = 13;
const CTL_ALPHA_MAX: u32 = 16;
/// The gas mass that came in and went out through the boundaries in the step's sub-steps (work package E9), the gas mass at the start, and the expansion of
/// the gas (the sum of dilatation times volume, which the level flux of the degassing surface takes in).
const CTL_GAS: usize = 14;
const CTL_GAS_START: usize = 31;
const CTL_EXPANSION: usize = 27;
/// The first of six slots with the volumes that crossed the boundaries in the step's sub-steps (dispersed in, dispersed out, continuous in,
/// continuous out, level in, level out), the first of the six sums of the level flux (see the head of `eulerian.wgsl`) and the two volumes.
const CTL_LEDGER: usize = 17;
const CTL_LEVEL: usize = 23;
const CTL_VOLUMES: usize = 29;
const CTL_LEN: usize = 32;

/// The ops of one sub-step of the volume fraction's transport, in the order they run: the fluxes (the inner faces', and the boundary faces' when
/// the case has open ones), the advection of the size classes (a population balance: per chunk the donors' shares, then the advection, which need
/// the fractions the sub-step began with), the update of the volume fraction and the renormalisation of the classes to the new fraction.
struct SubOps {
    flux: Vec<Op>,
    advect: Vec<Op>,
    /// The gas mass's advection (work package E9): one op, after the classes' and before the update of the fractions; empty without expanding gas.
    gas: Vec<Op>,
    update: Op,
    renormalise: Vec<Op>,
}

impl SubOps {
    fn push_to(&self, plan: &mut Plan) {
        for op in self.flux.iter().chain(&self.advect).chain(&self.gas) {
            plan.push(Step::Dispatch(op.clone()));
        }
        plan.push(Step::Dispatch(self.update.clone()));
        for op in &self.renormalise {
            plan.push(Step::Dispatch(op.clone()));
        }
    }
}

/// The population balance on the device (work package E6): the volume fractions of the size classes and what the transport and the interphase
/// forces make of them. The classes are kept in chunks of [`POP_CHUNK`] (see the head of `eulerian.wgsl`).
struct PopDev {
    classes: usize,
    patches: usize,
    /// The class diameters of the case the device was made from (a state with other classes is refused).
    diameters: Vec<f64>,
    /// The volume fraction of the classes: chunk k holds classes 8 k to 8 k + 7 in 8 planes of the cells (planes past the last class stay zero).
    frac: Vec<GpuArray>,
    /// The donors' class shares of the chunk in the sub-step (8 planes of the cells), and the running total of a cell's classes.
    share: GpuArray,
    total: GpuArray,
    /// The cells' diameters ([`DIA_PLANES`] planes): the Sauter mean diameter, the diameter of the interphase forces, the Eotvos numbers of that diameter
    /// and of the bubble's largest horizontal size, and (work package E9) the dispersed phase's density of the cell and the expanding gas's flags.
    dia: GpuArray,
    /// The class table (the diameter of the settings, the constants of the Eotvos numbers, the classes' diameters and volumes, the default
    /// and the inlet shares, the patches' flags).
    tab: GpuArray,
    /// Tomiyama's lift is on: the cells' Eotvos number of the bubble's largest horizontal size is wanted.
    tomiyama: bool,
    /// The Sauter mean diameters of the cells from the classes (one op per chunk), which the end of every transport runs.
    d32: Plan,
    /// The break-up and coalescence (work package E7); `None` when the case has neither kernel.
    src: Option<SrcDev>,
}

/// The acceleration of the Eotvos numbers (`Pair::g`, private there): gravity, or standard gravity without it.
fn eotvos_g(pr: &Pair) -> f64 {
    if pr.gravity > 0.0 {
        pr.gravity
    } else {
        G0
    }
}

/// The constants of `k_eu_d32` that the cell's own density needs: rho_c, the acceleration of the Eotvos numbers and the settings' rho_d.
fn d32_scalars(pr: &Pair) -> Vec<f64> {
    vec![pr.rho_c, eotvos_g(pr), pr.rho_d]
}

/// The cells' diameters `dia` ([`DIA_PLANES`] planes) as the host has them, made with its `pair_at` (the Sauter mean diameter of the classes, or the settings'
/// diameter without a population balance, the diameter the forces use and its Eotvos numbers, which follow the gas's density once it is started), the dispersed
/// phase's density of the cell, and the expanding gas's two flags.
fn dia_planes(s: &TwoFluid, tomiyama: bool) -> Vec<f64> {
    let n = s.m.n_cells();
    let pr = s.settings.pair;
    let mut dia = vec![0.0; DIA_PLANES * n];
    for c in 0..n {
        let q = s.pair_at(c);
        dia[c] = s.pop.as_ref().map_or(pr.diameter, |p| p.d32_ref[c]);
        dia[n + c] = q.diameter;
        dia[2 * n + c] = q.eotvos();
        dia[3 * n + c] = if tomiyama { q.eotvos_horizontal() } else { 0.0 };
        // the gas's density as the host holds it (zero before the gas is started), else the pair's
        dia[4 * n + c] = s.gas.as_ref().map_or(q.rho_d, |g| g.rho[c]);
    }
    if let Some(g) = &s.gas {
        dia[5 * n] = f64::from(u8::from(g.started));
        dia[5 * n + 1] = f64::from(u8::from(g.p_used.len() == n));
    }
    dia
}

/// The 10-point Gauss-Legendre rule on [-1, 1], the half of it with positive nodes (the host's `GL10` in `popbal.rs`, which is private there).
const SRC_GL10: [(f64, f64); 5] = [
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

/// The nodes and weights of the 10-point rule on [a, b] in the order of the host's `gauss` (`popbal.rs`): for each of the five the node below the
/// middle, then the one above it.
fn src_gauss(a: f64, b: f64) -> Vec<(f64, f64)> {
    let (h, m) = (0.5 * (b - a), 0.5 * (a + b));
    let mut v = Vec::with_capacity(2 * SRC_GL10.len());
    for (x, w) in SRC_GL10 {
        v.push((m - h * x, h * w));
        v.push((m + h * x, h * w));
    }
    v
}

/// Where a new bubble of volume `v` goes among the classes of volumes `x` (the host's `distribute`: the two classes either side take it, in shares of
/// the number that keep its volume): the first class and the weights of the bubble in it and in the next class (0 where there is no next one).
fn src_destination(x: &[f64], v: f64) -> (usize, f64, f64) {
    let n = x.len();
    if v <= x[0] {
        (0, v / x[0], 0.0)
    } else if v >= x[n - 1] {
        (n - 1, v / x[n - 1], 0.0)
    } else {
        let i = x.partition_point(|&xi| xi <= v) - 1;
        let hi = (v - x[i]) / (x[i + 1] - x[i]);
        (i, 1.0 - hi, hi)
    }
}

/// The kernels of the population balance as the source kernels number them: coalescence (0 none, 1 the constant rate, 2 Prince and Blanch's) and
/// break-up (0 none, 1 the constant frequency, 2 Luo and Svendsen's).
fn src_kinds(ps: &PopSettings) -> (u32, u32) {
    let coalescence = match ps.coalescence {
        Coalescence::None => 0,
        Coalescence::Constant { .. } => 1,
        Coalescence::PrinceBlanch { .. } => 2,
    };
    let breakup = match ps.breakup {
        Breakup::None => 0,
        Breakup::Constant { .. } => 1,
        Breakup::LuoSvendsen { .. } => 2,
    };
    (coalescence, breakup)
}

/// The numbers in the source table of `nc` classes (see the head of the section in `eulerian.wgsl`): the constants, the classes' volumes and
/// diameters, the quadrature's numbers, and the destination (three numbers) of every pair of classes and of every daughter of every class at every
/// node.
fn src_table_len(nc: usize) -> usize {
    SRC_HEAD + 2 * nc + 4 * SRC_NODES + 3 * (nc * (nc + 1) / 2) + 3 * nc * SRC_NODES * 2
}

/// The source table from the host's population balance and the continuous phase's density, kinematic viscosity and the surface tension (what the
/// host's `population_step` hands to `PopBal::sources`).
fn src_table(pop: &PopBal, rho_c: f64, nu_c: f64, sigma: f64) -> Result<Vec<f64>, String> {
    let nc = pop.n_classes();
    if nc == 0 || nc > POP_SRC_MAX || pop.s.diameters.len() != nc {
        return Err(format!("the source kernels take 1 to {POP_SRC_MAX} size classes, the population balance has {nc}"));
    }
    let ps = &pop.s;
    let mut t = vec![0.0; src_table_len(nc)];
    t[0] = rho_c;
    t[1] = sigma;
    t[2] = sigma.max(1e-12);
    t[3] = nu_c;
    t[4] = ps.eps_floor;
    if let Coalescence::PrinceBlanch { initial_film, final_film, factor } = ps.coalescence {
        t[5] = (initial_film / final_film).ln();
        t[6] = factor;
    }
    if let Coalescence::Constant { rate } = ps.coalescence {
        t[7] = rate;
    }
    if let Breakup::Constant { frequency } = ps.breakup {
        t[8] = frequency;
    }
    if let Breakup::LuoSvendsen { coefficient, beta } = ps.breakup {
        t[9] = coefficient;
        t[10] = beta;
    }
    t[SRC_HEAD..SRC_HEAD + nc].copy_from_slice(&pop.x);
    t[SRC_HEAD + nc..SRC_HEAD + 2 * nc].copy_from_slice(&ps.diameters);
    // the quadrature of the daughters' volume fraction f on (0, 1/2): f, the weight, f^(2/3) + (1 - f)^(2/3) - 1; then the inner rule's half nodes
    let nodes = SRC_HEAD + 2 * nc;
    let rule = src_gauss(0.0, 0.5);
    for (m, &(f, w)) in rule.iter().enumerate() {
        t[nodes + m] = f;
        t[nodes + SRC_NODES + m] = w;
        t[nodes + 2 * SRC_NODES + m] = f.powf(2.0 / 3.0) + (1.0 - f).powf(2.0 / 3.0) - 1.0;
    }
    for (q, &(x, w)) in SRC_GL10.iter().enumerate() {
        t[nodes + 3 * SRC_NODES + q] = x;
        t[nodes + 3 * SRC_NODES + SRC_GL10.len() + q] = w;
    }
    // the destination of the bubble two classes make when they coalesce, row by row for j <= k
    let pairs = nodes + 4 * SRC_NODES;
    let mut at = pairs;
    for j in 0..nc {
        for k in j..nc {
            let (i, w0, w1) = src_destination(&pop.x, pop.x[j] + pop.x[k]);
            t[at..at + 3].copy_from_slice(&[i as f64, w0, w1]);
            at += 3;
        }
    }
    // and of the two daughters (f x_k, then (1 - f) x_k) of every class at every node
    for k in 0..nc {
        for (m, &(f, _)) in rule.iter().enumerate() {
            for (side, v) in [f * pop.x[k], (1.0 - f) * pop.x[k]].into_iter().enumerate() {
                let (i, w0, w1) = src_destination(&pop.x, v);
                let at = at + 3 * ((k * SRC_NODES + m) * 2 + side);
                t[at..at + 3].copy_from_slice(&[i as f64, w0, w1]);
            }
        }
    }
    Ok(t)
}

/// The break-up and coalescence of the population balance on the device (work package E7): per step the dissipation rate of the cells, the sources
/// of every cell and the Sauter mean diameters again, in one plan that rides on the first corrector's.
struct SrcDev {
    /// The kernels the plan was made for (see [`src_kinds`]): a state with other kernels needs a new solver.
    kinds: (u32, u32),
    /// The dissipation rate of the cells and the volume of their bubbles against the reference volume (two planes).
    eps: GpuArray,
    /// The source table, from the host's classes and the continuous phase (see the head of the section in `eulerian.wgsl`).
    table: GpuArray,
    /// 1 once the sources ran in this step (the transport's first command clears it): the plan can run again in a step (a refused pressure solve
    /// runs the assembly again) and the sources are not repeatable.
    done: GpuArray,
    /// The arrays of classes the kernel binds in place of the chunks the case's classes do not fill.
    _spare: Vec<GpuArray>,
    /// The dissipation rate, the sources, the flag and the Sauter mean diameters.
    plan: Plan,
}

impl PopDev {
    fn new(dev: &FvDevice, s: &TwoFluid) -> Result<PopDev, String> {
        let pop = s.pop.as_ref().ok_or("the case has no population balance")?;
        let classes = pop.n_classes();
        if classes > NC_MAX {
            return Err(format!("a population balance of {classes} size classes (the device carries at most {NC_MAX})"));
        }
        let (n, patches) = (dev.n_cells(), s.bcs.len());
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let chunks = classes.div_ceil(POP_CHUNK);
        let frac = (0..chunks).map(|k| GpuArray::new(&ctx, prec, &format!("pop-fractions-{k}"), n, POP_CHUNK)).collect::<Result<Vec<_>, _>>()?;
        let share = GpuArray::new(&ctx, prec, "pop-shares", n, POP_CHUNK)?;
        let total = GpuArray::new(&ctx, prec, "pop-total", n, 1)?;
        let dia = GpuArray::new(&ctx, prec, "pop-diameters", n, DIA_PLANES)?;
        let tab = GpuArray::new(&ctx, prec, "pop-table", Self::table_len(classes, patches), 1)?;
        let tomiyama = matches!(s.settings.pair.lift, LiftModel::Tomiyama);
        let mut pd = PopDev { classes, patches, diameters: pop.s.diameters.clone(), frac, share, total, dia, tab, tomiyama, d32: Plan::new(), src: None };
        let mut d32 = Plan::new();
        let pr = &s.settings.pair;
        let scalars = d32_scalars(pr);
        for ch in 0..chunks {
            let flags = u32::from(ch + 1 == chunks) | (u32::from(tomiyama) << 1) | (u32::from(s.gas.is_some()) << 2);
            let mut ints = pd.ints(ch, 0);
            ints[5] = flags;
            push(&mut d32, eop(dev, "k_eu_d32", &[], &[(Ia, &pd.frac[ch].buf), (Ic, &pd.tab.buf), (Oa, &pd.dia.buf)], &scalars, &ints, n))?;
        }
        pd.d32 = d32;
        Ok(pd)
    }

    /// The break-up and coalescence of the case's population balance (work package E7): the arrays and the plan that run once in a step, after the
    /// transport and before the first corrector (`TwoFluid::population_step`): the cells' dissipation rate from the turbulence's k and eddy viscosity
    /// (`k_eu_popeps`), the sources of every cell (`k_eu_pop_src`), the flag that says they ran, and the Sauter mean diameters again. Nothing when the
    /// case has neither kernel.
    fn attach_sources(&mut self, dev: &FvDevice, s: &TwoFluid, turb: Option<&GpuTurbulence>, ctl: &GpuArray, dummy: &GpuArray) -> Result<(), String> {
        let pop = s.pop.as_ref().ok_or("the case has no population balance")?;
        let kinds = src_kinds(&pop.s);
        if kinds == (0, 0) {
            return Ok(());
        }
        if self.classes > POP_SRC_MAX {
            return Err(format!("break-up and coalescence of {} size classes (the device's kernels take at most {POP_SRC_MAX})", self.classes));
        }
        let n = dev.n_cells();
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let eps = GpuArray::new(&ctx, prec, "pop-dissipation", n, 2)?;
        let table = GpuArray::new(&ctx, prec, "pop-source-table", src_table_len(self.classes), 1)?;
        let done = GpuArray::new(&ctx, prec, "pop-sources-done", 1, 1)?;
        let spare = (self.chunks()..SRC_CHUNKS).map(|k| GpuArray::new(&ctx, prec, &format!("pop-spare-{k}"), 1, 1)).collect::<Result<Vec<_>, _>>()?;
        let (k_buf, nut_buf) = match turb {
            Some(t) => (&t.k.cells.buf, &t.nut.buf),
            None => (&dummy.buf, &dummy.buf),
        };
        let mut plan = Plan::new();
        // the volume scale of the bubbles (plane 2) is the settings' density over the cell's own once the expanding gas is started (work package E9)
        let eps_io = [(Ia, k_buf), (Ib, nut_buf), (Ic, &self.dia.buf), (Oa, &eps.buf)];
        push(&mut plan, eop(dev, "k_eu_popeps", &[], &eps_io, &[s.settings.pair.rho_d], &[u32::from(turb.is_some()), u32::from(s.gas.is_some())], n))?;
        let chunk = |k: usize| if k < self.frac.len() { &self.frac[k].buf } else { &spare[k - self.frac.len()].buf };
        let io = [(Oa, chunk(0)), (Ob, chunk(1)), (Oc, chunk(2)), (Od, chunk(3)), (Oe, chunk(4)), (Ia, &eps.buf), (Ib, &table.buf), (Ic, &ctl.buf), (Id, &done.buf)];
        push(&mut plan, eop(dev, "k_eu_pop_src", &[], &io, &[], &[self.classes as u32, kinds.0, kinds.1, u32::from(pop.s.needs_dissipation())], n))?;
        push(&mut plan, eop(dev, "k_eu_popdone", &[], &[(Oa, &done.buf)], &[], &[], 1))?;
        plan.extend(&self.d32);
        self.src = Some(SrcDev { kinds, eps, table, done, _spare: spare, plan });
        Ok(())
    }

    fn chunks(&self) -> usize {
        self.frac.len()
    }

    /// The first class of chunk `ch` and how many classes it holds.
    fn span(&self, ch: usize) -> (usize, usize) {
        let first = ch * POP_CHUNK;
        (first, POP_CHUNK.min(self.classes - first))
    }

    /// The integers of the population kernels (see the head of the section in `eulerian.wgsl`): the chunk's first class and class count, the
    /// number of classes and of patches, the sub-step `k`, the flags (0).
    fn ints(&self, ch: usize, k: u32) -> [u32; 6] {
        let (first, m) = self.span(ch);
        [first as u32, m as u32, self.classes as u32, k, self.patches as u32, 0]
    }

    fn table_len(classes: usize, patches: usize) -> usize {
        4 + 3 * classes + patches * classes + patches
    }

    /// The class table from the host's state: the settings' diameter (what a cell without dispersed volume has), g |rho_c - rho_d| and the surface
    /// tension (the Eotvos numbers, in the host's order of operations), the classes' diameters and volumes, the default shares, and the shares of the
    /// patches that bring their own (an inlet whose bubbles have a diameter of their own) with a flag each.
    fn table(s: &TwoFluid, pop: &PopBal) -> Result<Vec<f64>, String> {
        let (ncl, np) = (pop.n_classes(), s.bcs.len());
        if pop.inlet.len() != np || pop.default_share.len() != ncl || pop.x.len() != ncl {
            return Err("the population balance's shares do not fit its classes and the case's patches".into());
        }
        let pr = &s.settings.pair;
        let g = if pr.gravity > 0.0 { pr.gravity } else { G0 };
        let mut t = vec![0.0; Self::table_len(ncl, np)];
        t[0] = pop.s.diameter;
        t[1] = g * (pr.rho_c - pr.rho_d).abs();
        t[2] = pr.surface_tension;
        t[4..4 + ncl].copy_from_slice(&pop.s.diameters);
        t[4 + ncl..4 + 2 * ncl].copy_from_slice(&pop.x);
        t[4 + 2 * ncl..4 + 3 * ncl].copy_from_slice(&pop.default_share);
        for (k, share) in pop.inlet.iter().enumerate() {
            // the host takes a patch's own shares only on an inlet (`PopBal::advect`)
            if matches!(s.bcs[k], PatchBc::Inlet { .. }) && !share.is_empty() {
                if share.len() != ncl {
                    return Err(format!("the inlet shares of patch {k} are for {} classes, the population has {ncl}", share.len()));
                }
                let at = 4 + 3 * ncl + k * ncl;
                t[at..at + ncl].copy_from_slice(share);
                t[4 + 3 * ncl + np * ncl + k] = 1.0;
            }
        }
        Ok(t)
    }

    /// The population balance of the host must be the device's: the same classes.
    fn check(&self, pop: &PopBal) -> Result<(), String> {
        if pop.n_classes() != self.classes {
            return Err(format!("the population balance has {} size classes and the device's has {}: make a new GpuTwoFluid", pop.n_classes(), self.classes));
        }
        if pop.s.diameters != self.diameters {
            return Err("the population balance's class diameters differ from the device's: make a new GpuTwoFluid".into());
        }
        // the kinds of break-up and coalescence are built into the plans (their rates and the film thicknesses are not: they are in the table)
        let kinds = src_kinds(&pop.s);
        if kinds != self.src.as_ref().map_or((0, 0), |src| src.kinds) {
            return Err("the population balance's break-up and coalescence kernels differ from the device's: make a new GpuTwoFluid".into());
        }
        Ok(())
    }

    /// Write the host's classes, the Sauter mean diameters as they are and what the interphase forces make of them, and the class table.
    fn load(&self, s: &TwoFluid) -> Result<(), String> {
        let pop = s.pop.as_ref().ok_or("the device has a population balance and the case has none")?;
        self.check(pop)?;
        let n = self.dia.len;
        if pop.d32_ref.len() != n || pop.frac.iter().any(|f| f.len() != n) {
            return Err("the population balance's fields do not fit the mesh".into());
        }
        self.tab.upload(&Self::table(s, pop)?)?;
        if let Some(src) = &self.src {
            // what `population_step` hands to `PopBal::sources`
            let pr = &s.settings.pair;
            src.table.upload(&src_table(pop, pr.rho_c, pr.mu_c / pr.rho_c, pr.surface_tension)?)?;
        }
        for (ch, a) in self.frac.iter().enumerate() {
            let (first, m) = self.span(ch);
            let mut v = vec![0.0; POP_CHUNK * n];
            for j in 0..m {
                v[j * n..(j + 1) * n].copy_from_slice(&pop.frac[first + j]);
            }
            a.upload(&v)?;
        }
        // the Sauter mean diameter as the host has it (it is not made again: a state between the transport and the host's update of the diameter
        // keeps its own), then the diameter of the forces and the Eotvos numbers as `pair_at` has them
        self.dia.upload(&dia_planes(s, self.tomiyama))
    }

    /// Copy the classes and the Sauter mean diameters to the host's population balance.
    fn to_host(&self, s: &mut TwoFluid) -> Result<(), String> {
        let pop = s.pop.as_mut().ok_or("the device has a population balance and the case has none")?;
        self.check(pop)?;
        let n = self.dia.len;
        if pop.d32_ref.len() != n || pop.frac.iter().any(|f| f.len() != n) {
            return Err("the population balance's fields do not fit the mesh".into());
        }
        for (ch, a) in self.frac.iter().enumerate() {
            let (first, m) = self.span(ch);
            let v = a.download()?;
            for j in 0..m {
                pop.frac[first + j].copy_from_slice(&v[j * n..(j + 1) * n]);
            }
        }
        let d = self.dia.download()?;
        pop.d32_ref.copy_from_slice(&d[..n]);
        Ok(())
    }
}

// ---- heat between the phases (work package E8) ---------------------------------------------------------------------------------

/// The kinds of the thermal condition of a boundary face as the heat kernels read them (the first plane of the table, see the head of the section in
/// `eulerian.wgsl`): nothing at all (an empty patch), only what the phase's flux carries, a wall at a temperature, a wall with a heat flux, a wall with
/// convection to the surroundings, an inlet.
const TK_NONE: f64 = 0.0;
const TK_FLUX_ONLY: f64 = 1.0;
const TK_TEMPERATURE: f64 = 2.0;
const TK_HEAT_FLUX: f64 = 3.0;
const TK_CONVECTION: f64 = 4.0;
const TK_INLET: f64 = 5.0;

/// The constants of the heat kernels from the phase pair and the heat settings, made as the host's `heat_step` and `interphase_coefficient` make them.
#[derive(Clone, Copy, Debug)]
struct HeatConsts {
    /// rho_c c_pc, J/(m^3 K), and the continuous phase's diffusivity per unit heat capacity k_c / (rho_c c_pc).
    rcp_c: f64,
    kdiff: f64,
    /// The continuous phase's kinematic viscosity (what the wall treatment's viscosity is measured against).
    nu_c: f64,
    /// The cube root of the Prandtl number of the continuous phase, mu_c c_pc / k_c (Ranz and Marshall's).
    cbrt_pr: f64,
    /// rho_d c_pd of the dispersed phase, J/(m^3 K): the pair's density (with expanding gas, work package E9, each cell's own once the gas is started).
    rcp_d: f64,
    /// The Nusselt number of the constant model (0 for Ranz and Marshall's) and the model (0 Ranz and Marshall, 1 constant).
    nusselt: f64,
    model: u32,
}

impl HeatConsts {
    fn new(pr: &Pair, hs: &HeatSettings) -> HeatConsts {
        let rcp_c = pr.rho_c * hs.cp_c;
        let (nusselt, model) = match hs.model {
            HeatTransfer::RanzMarshall => (0.0, 0),
            HeatTransfer::Constant { value } => (value, 1),
        };
        HeatConsts { rcp_c, kdiff: hs.k_c / rcp_c, nu_c: pr.mu_c / pr.rho_c, cbrt_pr: (pr.mu_c * hs.cp_c / hs.k_c).max(0.0).cbrt(), rcp_d: pr.rho_d * hs.cp_d, nusselt, model }
    }

    /// The constants of `k_eu_hprep` (see the head of the kernel).
    fn prep(&self, pr: &Pair, hs: &HeatSettings) -> Vec<f64> {
        vec![pr.rho_c, pr.mu_c, hs.k_c, self.cbrt_pr, pr.diameter, self.nusselt, self.rcp_d, hs.cp_d]
    }
}

/// The thermal condition of every boundary face for the heat kernels (three planes of the boundary faces, see the head of the section in `eulerian.wgsl`),
/// from the host's thermal conditions of the patches and the kinds of the patches: an empty patch has none, an inlet condition is an inlet's wherever it is,
/// a wall's temperature, flux and convection are a wall's only on a wall patch (the host takes them nowhere else), and the rest only has its flux carry the
/// temperature out.
fn thermal_table(s: &TwoFluid) -> Result<Vec<f64>, String> {
    let hs = &s.heat.as_ref().ok_or("the case has no heat transfer")?.s;
    if hs.patches.len() != s.bcs.len() {
        return Err(format!("thermal conditions for {} patches, the case has {}", hs.patches.len(), s.bcs.len()));
    }
    let nb = s.m.mesh.n_faces() - s.m.n_internal();
    let mut t = vec![0.0; 3 * nb];
    for b in 0..nb {
        let patch = s.m.face_patch[b];
        let (kind, x, y) = match (&s.bcs[patch], hs.patches[patch]) {
            (PatchBc::Empty, _) => (TK_NONE, 0.0, 0.0),
            (_, ThermalPatch::Inlet { tc, td }) => (TK_INLET, tc, td),
            (PatchBc::Wall, ThermalPatch::Temperature(tw)) => (TK_TEMPERATURE, tw, 0.0),
            (PatchBc::Wall, ThermalPatch::Flux(q)) => (TK_HEAT_FLUX, q, 0.0),
            (PatchBc::Wall, ThermalPatch::Convection { htc, ambient }) => (TK_CONVECTION, htc, ambient),
            _ => (TK_FLUX_ONLY, 0.0, 0.0),
        };
        t[b] = kind;
        t[nb + b] = x;
        t[2 * nb + b] = y;
    }
    Ok(t)
}

/// The arrays of the solver the heat plans read.
struct HeatLinks<'a> {
    alpha: &'a GpuArray,
    gc: &'a GpuArray,
    gd: &'a GpuArray,
    uc: &'a [GpuField; 3],
    ud: &'a [GpuField; 3],
    ctl: &'a GpuArray,
    coef: &'a GpuArray,
    /// The cells' diameters of the population balance or of the expanding gas (any array without either: `pop` says whether they are read, `gas` whether the
    /// dispersed phase's density of the cell is).
    dia: &'a wgpu::Buffer,
    pop: bool,
    gas: bool,
    /// The dispersed fraction before the transport (shared with the expanding gas).
    alpha_old: &'a GpuArray,
    /// The turbulence's eddy viscosity of the cells and wall viscosity of the boundary faces (any arrays without turbulence).
    nut: &'a wgpu::Buffer,
    wall_nu: &'a wgpu::Buffer,
    turbulent: bool,
}

/// The heat transfer between the phases on the device (work package E8): the temperatures of the two phases and the heat of the last step, the matrices of
/// the two phases and the two plans of a step's heat (the assembly, run in the first submission of the solves, and the exchange that follows them).
struct HeatDev {
    /// The temperatures of the continuous and the dispersed phase and the interphase heat of the last step, W/m^3 (cells).
    tc: GpuArray,
    td: GpuArray,
    q: GpuArray,
    /// The unknowns of the two solves: they start from the old temperatures (the assembly copies them) and the exchange reads what they hold.
    xc: GpuArray,
    xd: GpuArray,
    /// The matrices of the continuous and the dispersed phase.
    a: [DeviceMatrix; 2],
    /// The conduction coefficient of every inner face (one phase at a time) and the shares of the boundary faces (see the head of the section in `eulerian.wgsl`).
    dface: GpuArray,
    shares: GpuArray,
    /// The thermal condition of every boundary face and the cells' H and rho_d c_pd.
    tpar: GpuArray,
    hcell: GpuArray,
    /// The start vectors, the cells' coefficients and the two phases' matrices.
    before: Plan,
    /// The exchange between the phases, from the solutions to the temperatures and the heat of the step.
    after: Plan,
}

impl HeatDev {
    fn new(dev: &FvDevice, s: &TwoFluid, l: &HeatLinks) -> Result<HeatDev, String> {
        let hs = &s.heat.as_ref().ok_or("the case has no heat transfer")?.s;
        let pr = &s.settings.pair;
        let (n, ni, nb) = (dev.n_cells(), dev.n_internal(), dev.n_boundary());
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let arr = |label: &str, len: usize, comps: usize| GpuArray::new(&ctx, prec, label, len, comps);
        let (tc, td, q) = (arr("heat-tc", n, 1)?, arr("heat-td", n, 1)?, arr("heat-q", n, 1)?);
        let alpha_old = l.alpha_old.clone();
        let (xc, xd) = (arr("heat-xc", n, 1)?, arr("heat-xd", n, 1)?);
        let a = [dev.matrix()?, dev.matrix()?];
        let dface = arr("heat-conduction", ni.max(1), 1)?;
        let shares = arr("heat-shares", nb, 3)?;
        let tpar = arr("heat-boundary", nb, 3)?;
        let hcell = arr("heat-cell", n, 2)?;
        let k = HeatConsts::new(pr, hs);
        let (turbulent, dispersed_turbulent) = (u32::from(l.turbulent), u32::from(l.turbulent && s.settings.dispersed_turbulent));
        let mut before = Plan::new();
        // the solves start from the old temperatures, which the time terms' sources read too
        dev.copy(&mut before, &tc, &xc)?;
        dev.copy(&mut before, &td, &xd)?;
        let vel = [
            (Ia, &l.uc[0].cells.buf),
            (Ib, &l.uc[1].cells.buf),
            (Ic, &l.uc[2].cells.buf),
            (Id, &l.ud[0].cells.buf),
            (Ie, &l.ud[1].cells.buf),
            (Ig, &l.ud[2].cells.buf),
            (Ih, &l.alpha.buf),
            (Ii, l.dia),
            (Oa, &hcell.buf),
        ];
        push(&mut before, eop(dev, "k_eu_hprep", &[], &vel, &k.prep(pr, hs), &[u32::from(l.pop), k.model, u32::from(l.gas)], n))?;
        for (ph, m) in a.iter().enumerate() {
            let (flux, told) = if ph == 0 { (l.gc, &tc) } else { (l.gd, &td) };
            push(
                &mut before,
                eop(
                    dev,
                    "k_eu_hterm",
                    &[Vol],
                    &[(Ia, &l.alpha.buf), (Ib, &alpha_old.buf), (Ic, &told.buf), (Id, &l.ctl.buf), (Oa, &m.diag.buf), (Ob, &m.source.buf)],
                    &[],
                    &[ph as u32],
                    n,
                ),
            )?;
            let face_io = [(Ia, &l.alpha.buf), (Ib, &flux.buf), (Ic, &l.coef.buf), (Id, l.nut), (Oa, &m.upper.buf), (Ob, &m.lower.buf), (Oc, &dface.buf)];
            push(&mut before, eop(dev, "k_eu_hface", &[Own, Nbr, Wt], &face_io, &[k.kdiff, hs.prandtl_t], &[ph as u32, turbulent, dispersed_turbulent], ni))?;
            let bnd_io = [(Ia, &l.alpha.buf), (Ib, &flux.buf), (Ic, &l.coef.buf), (Id, &tpar.buf), (Ie, l.wall_nu), (Oa, &shares.buf)];
            push(&mut before, eop(dev, "k_eu_hbnd", &[Own, Sf], &bnd_io, &[k.rcp_c, hs.k_c, hs.prandtl_t, k.nu_c], &[ph as u32, turbulent], nb))?;
            push(
                &mut before,
                eop(dev, "k_eu_hcell", &[Own, Nbr, Cst, Cfc], &[(Ia, &flux.buf), (Ib, &dface.buf), (Ic, &shares.buf), (Oa, &m.diag.buf), (Ob, &m.source.buf)], &[], &[], n),
            )?;
        }
        let mut after = Plan::new();
        let exch_io = [(Ia, &xc.buf), (Ib, &xd.buf), (Ic, &l.alpha.buf), (Id, &hcell.buf), (Ie, &l.ctl.buf), (Oa, &tc.buf), (Ob, &td.buf), (Oc, &q.buf)];
        push(&mut after, eop(dev, "k_eu_hexch", &[], &exch_io, &[k.rcp_c], &[], n))?;
        Ok(HeatDev { tc, td, q, xc, xd, a, dface, shares, tpar, hcell, before, after })
    }

    /// Write the host's temperatures and heat and the thermal conditions of the patches (the dispersed fraction before the transport is the solver's: a
    /// state between steps has no other, the host's `heat_step` takes `alpha_old` as an argument).
    fn load(&self, s: &TwoFluid) -> Result<(), String> {
        let hs = s.heat.as_ref().ok_or("the device has heat transfer and the case has none")?;
        let n = self.tc.len;
        if hs.tc.len() != n || hs.td.len() != n || hs.q.len() != n || s.alpha.len() != n {
            return Err("the case's temperatures do not fit the mesh".into());
        }
        self.tpar.upload(&thermal_table(s)?)?;
        self.tc.upload(&hs.tc)?;
        self.td.upload(&hs.td)?;
        self.q.upload(&hs.q)
    }

    /// Copy the temperatures and the heat of the last step to the host's state.
    fn to_host(&self, s: &mut TwoFluid) -> Result<(), String> {
        let hs = s.heat.as_mut().ok_or("the device has heat transfer and the case has none")?;
        if hs.tc.len() != self.tc.len {
            return Err("the case's temperatures do not fit the mesh".into());
        }
        hs.tc = self.tc.download()?;
        hs.td = self.td.download()?;
        hs.q = self.q.download()?;
        Ok(())
    }
}

/// The stopping rule of the heat solves of a step: the host's (a normalised residual of 1e-12 and at most 1000 iterations, `TwoFluid::heat_step`).
fn heat_controls(_prec: Precision) -> Controls {
    Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 1000 }
}

// ---- expanding gas (work package E9) ---------------------------------------------------------------------------------------------

/// The offset of the static pressure of every cell, rho_c |g| (top - x.up) (the host's `static_pressure` without the pressure: `top` and the cells' places are
/// the host's), and the cell highest against gravity, where the pressure's level is held without a pressure outlet (`top_cell`). Both are the host's expressions,
/// which are private there.
fn gas_geometry(s: &TwoFluid) -> (Vec<f64>, usize) {
    let g = s.settings.gravity;
    let up = up_of(g);
    let rho = s.settings.pair.rho_c;
    let gn = norm(g);
    let cc = s.m.mesh.cell_centres();
    let top = s.m.mesh.points().iter().map(|x| dot(*x, up)).fold(f64::NEG_INFINITY, f64::max);
    let hyd = cc.iter().map(|x| rho * gn * (top - dot(*x, up))).collect();
    let held = (0..cc.len()).max_by(|&a, &b| dot(cc[a], up).total_cmp(&dot(cc[b], up))).unwrap_or(0);
    (hyd, held)
}

/// The arrays of the solver the gas plans read.
struct GasLinks<'a> {
    alpha: &'a GpuArray,
    alpha_old: &'a GpuArray,
    gd: &'a GpuArray,
    p: &'a GpuArray,
    ctl: &'a GpuArray,
    /// The heat's temperature of the dispersed phase (any array without heat: `heat` says whether it is read).
    td: &'a GpuArray,
    heat: bool,
    part: &'a GpuArray,
    dummy: &'a GpuArray,
    groups: usize,
    /// The cells' diameters with the gas's density and flags: the population balance's, or the gas's own.
    dia: &'a GpuArray,
    pop: Option<&'a PopDev>,
}

/// The expanding gas on the device (work package E9): the ideal gas's density in every cell, the mass that is carried, the dilatation and the compressibility the
/// pressure equation takes, the flags, the ledger of what crossed the boundaries, and the plans that start the gas, update it after the transport and sum the
/// expansion for the level flux of the degassing surface.
struct GasDev {
    /// The gas state of the cells, 5 planes (see `eulerian.wgsl`): the mass, the dilatation, the compressibility, the pressure the density was taken at, and the
    /// static pressure's offset.
    gst: GpuArray,
    /// The cells' diameters with the density and flags (planes 4 and 5): the population balance's array when the case has one.
    dia: GpuArray,
    /// The mass that crossed each boundary face in the step's sub-steps: carried in, carried out (2 planes of the boundary faces).
    gacc: GpuArray,
    /// The class table of a case without a population balance (its diameter and Eotvos constants), kept for the kernel that makes the diameters.
    _tab: Option<GpuArray>,
    /// The static pressure's offset of every cell and the cell that holds the pressure's level (the host's geometry).
    hyd: Vec<f64>,
    held: usize,
    /// The cells' volumes (the host's, for the gas mass).
    vol: Vec<f64>,
    tomiyama: bool,
    /// The start of the gas (`init_gas`), run once at the head of the first transport, and the update after every transport (`gas_update`, the classes' renormalisation
    /// and the diameters again); `expansion` sums the dilatation times the volume into the control block for the level flux of the degassing surface.
    init: Plan,
    update: Plan,
    expansion: Plan,
    /// The host's view of what the device did: the gas is started, the start is due in the next transport, the gas mass at the start and what crossed the
    /// boundaries since.
    started: bool,
    due: bool,
    mass0: f64,
    mass_in: f64,
    mass_out: f64,
}

impl GasDev {
    fn new(dev: &FvDevice, s: &TwoFluid, l: &GasLinks) -> Result<GasDev, String> {
        // the state's own settings are what the host's methods read (`gas_density`, `td_at`); they are the case's, unless a test changed them
        let gs = s.gas.as_ref().map(|g| g.s).or(s.settings.gas).ok_or("the case has no expanding gas")?;
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let pr = &s.settings.pair;
        let gst = GpuArray::new(&ctx, prec, "gas-state", n, 5)?;
        let gacc = GpuArray::new(&ctx, prec, "gas-ledger-terms", nb, 2)?;
        let (hyd, held) = gas_geometry(s);
        let tomiyama = matches!(pr.lift, LiftModel::Tomiyama);
        let heat = u32::from(l.heat);
        let scalars = [gs.p_ref, gs.molar_mass, R_UNIVERSAL, gs.temperature];
        // the diameters again from the cells' density: the population balance's own plan, or the same kernel with no classes
        let mut refresh = Plan::new();
        let mut tab = None;
        match l.pop {
            Some(pd) => refresh.extend(&pd.d32),
            None => {
                let t = GpuArray::new(&ctx, prec, "gas-table", 4, 1)?;
                t.upload(&[pr.diameter, eotvos_g(pr) * (pr.rho_c - pr.rho_d).abs(), pr.surface_tension, 0.0])?;
                let flags = 1 | (u32::from(tomiyama) << 1) | 4;
                push(&mut refresh, eop(dev, "k_eu_d32", &[], &[(Ia, &l.dummy.buf), (Ic, &t.buf), (Oa, &l.dia.buf)], &d32_scalars(pr), &[0, 0, 0, 0, 0, flags], n))?;
                tab = Some(t);
            }
        }
        let mut init = Plan::new();
        push(&mut init, eop(dev, "k_eu_gasinit", &[], &[(Ia, &l.p.buf), (Ib, &l.td.buf), (Ic, &l.alpha.buf), (Oa, &gst.buf), (Ob, &l.dia.buf)], &scalars, &[heat], n))?;
        push(&mut init, eop(dev, "k_eu_wsum", &[Vol], &[(Ia, &gst.buf), (Oa, &l.part.buf)], &[], &[0], n))?;
        push(&mut init, eop(dev, "k_red_fin", &[], &[(Ia, &l.part.buf), (Oa, &l.ctl.buf)], &[], &[CTL_GAS_START as u32, l.groups as u32], 256))?;
        init.extend(&refresh);
        let mut update = Plan::new();
        let upd_io = [(Ia, &l.p.buf), (Ib, &l.td.buf), (Ic, &l.alpha_old.buf), (Id, &l.gd.buf), (Ie, &l.ctl.buf), (Oa, &l.dia.buf), (Ob, &l.alpha.buf), (Og, &gst.buf)];
        push(&mut update, eop(dev, "k_eu_gas", &[Own, Cst, Cfc, Vol], &upd_io, &scalars, &[heat], n))?;
        if let Some(pd) = l.pop {
            // the classes scaled to the new fraction (`PopBal::renormalise`): the totals of every cell first, then the chunks
            for ch in 0..pd.chunks() {
                push(&mut update, eop(dev, "k_eu_ctot", &[], &[(Ia, &pd.frac[ch].buf), (Oa, &pd.total.buf)], &[], &pd.ints(ch, 0), n))?;
            }
            for ch in 0..pd.chunks() {
                let mut ints = pd.ints(ch, 0);
                ints[3] = u32::MAX;
                let norm_io = [(Ia, &l.alpha.buf), (Ib, &pd.total.buf), (Ic, &pd.tab.buf), (Ig, &l.ctl.buf), (Oa, &pd.frac[ch].buf)];
                push(&mut update, eop(dev, "k_eu_renorm", &[], &norm_io, &[], &ints, n))?;
            }
        }
        update.extend(&refresh);
        let mut expansion = Plan::new();
        push(&mut expansion, eop(dev, "k_eu_wsum", &[Vol], &[(Ia, &gst.buf), (Oa, &l.part.buf)], &[], &[1], n))?;
        push(&mut expansion, eop(dev, "k_red_fin", &[], &[(Ia, &l.part.buf), (Oa, &l.ctl.buf)], &[], &[CTL_EXPANSION as u32, l.groups as u32], 256))?;
        let vol = s.m.mesh.cell_volumes().to_vec();
        Ok(GasDev {
            gst,
            dia: l.dia.clone(),
            gacc,
            _tab: tab,
            hyd,
            held,
            vol,
            tomiyama,
            init,
            update,
            expansion,
            started: false,
            due: false,
            mass0: 0.0,
            mass_in: 0.0,
            mass_out: 0.0,
        })
    }

    /// Write the host's gas state: the mass, the dilatation, the compressibility and the pressure the density was taken at (when the host has one), and the
    /// geometry; the density and the flags are in the cells' diameters, which `PopDev::load` writes with a population balance and this does without.
    fn load(&mut self, s: &TwoFluid, pop: bool) -> Result<(), String> {
        let g = s.gas.as_ref().ok_or("the device has expanding gas and the case has none")?;
        let n = self.hyd.len();
        let valid = g.p_used.len() == n;
        if g.rho.len() != n || g.mass.len() != n || g.dilatation.len() != n || g.compress.len() != n || !(valid || g.p_used.is_empty()) {
            return Err("the case's gas state does not fit the mesh".into());
        }
        let mut st = vec![0.0; 5 * n];
        st[..n].copy_from_slice(&g.mass);
        st[n..2 * n].copy_from_slice(&g.dilatation);
        st[2 * n..3 * n].copy_from_slice(&g.compress);
        if valid {
            st[3 * n..4 * n].copy_from_slice(&g.p_used);
        }
        st[4 * n..].copy_from_slice(&self.hyd);
        self.gst.upload(&st)?;
        if !pop {
            self.dia.upload(&dia_planes(s, self.tomiyama))?;
        }
        self.started = g.started;
        self.due = false;
        self.mass0 = g.mass0;
        self.mass_in = g.mass_in;
        self.mass_out = g.mass_out;
        Ok(())
    }

    /// Copy the gas state to the host's.
    fn to_host(&self, s: &mut TwoFluid) -> Result<(), String> {
        let g = s.gas.as_mut().ok_or("the device has expanding gas and the case has none")?;
        let n = self.hyd.len();
        let (st, dia) = (self.gst.download()?, self.dia.download()?);
        g.mass = st[..n].to_vec();
        g.dilatation = st[n..2 * n].to_vec();
        g.compress = st[2 * n..3 * n].to_vec();
        g.p_used = if dia[5 * n + 1] > 0.5 { st[3 * n..4 * n].to_vec() } else { Vec::new() };
        g.rho = dia[4 * n..5 * n].to_vec();
        g.started = dia[5 * n] > 0.5;
        g.mass0 = self.mass0;
        g.mass_in = self.mass_in;
        g.mass_out = self.mass_out;
        Ok(())
    }
}

/// The arrays and plans of the solver that the tests and the host do not address by name.
struct Inner {
    u6: GpuArray,
    old6: GpuArray,
    ub6: GpuArray,
    pair8: GpuArray,
    f6: GpuArray,
    e2: GpuArray,
    h6: GpuArray,
    hbya6: GpuArray,
    d4: GpuArray,
    net3: GpuArray,
    up: [GpuArray; 2],
    lo: [GpuArray; 2],
    star_c: GpuArray,
    star_d: GpuArray,
    gam: GpuArray,
    phat: GpuArray,
    gface: GpuArray,
    clipc: GpuArray,
    afb: GpuArray,
    ffix: GpuArray,
    level: GpuArray,
    bpar: GpuArray,
    bsum: GpuArray,
    bacc: GpuArray,
    ctl: GpuArray,
    ctl_stage: wgpu::Buffer,
    wall4: GpuArray,
    /// The continuous phase's viscosity of the momentum flux on every boundary face (turbulence: the wall treatment's on no-slip walls), the
    /// dispersion's diffusivity in the cells, and its face value times |S|^2/(d.S) on the inner faces (one number when the case has none).
    nub: GpuArray,
    dcell: GpuArray,
    dcf: GpuArray,
    ap: DeviceMatrix,
    decide: Plan,
    finish: Plan,
    before: Plan,
    before_first: Plan,
    /// `before_first` with the expanding gas's update (work package E9) and the population balance's sources (work package E7) ahead of it: the first corrector
    /// of a step runs this one when the case has either; `None` without them.
    before_first_src: Option<Plan>,
    after: Plan,
    after_last: Plan,
    /// The statistics of the end of the step (the part of `after_last` after `after`): with a turbulence model they ride on the turbulence's solves.
    stats: Plan,
    volumes: Plan,
    /// The Courant number of the current fluxes at a step of 1 s, into the control block (for the time-step control of a state that no
    /// step has just ended in).
    courant: Plan,
    /// The boundary kinds of the case: some inlet, some pressure outlet, some degassing patch.
    has_inlet: bool,
    has_outlet: bool,
    has_degassing: bool,
    /// The case has turbulent dispersion (its diffusivity enters the sub-steps' count and fluxes).
    dispersion: bool,
    /// The ops of each sub-step (the fluxes, the classes' advection, the update of the cells and the classes' renormalisation).
    sub_ops: Vec<SubOps>,
    sub_scalars: [f64; 2],
    /// The population balance's classes, when the case has one.
    pop: Option<PopDev>,
    /// The heat transfer between the phases (work package E8), when the case has it.
    heat: Option<HeatDev>,
    /// The expanding gas (work package E9), when the case has it.
    gas: Option<GasDev>,
    /// The dispersed fraction before the transport (the host's `alpha_old`): copied by the transport's first command with heat or expanding gas, else one number.
    alpha_old: GpuArray,
    /// An array of one number for the roles a case does not use.
    dummy: GpuArray,
}

/// The two-fluid solver on one mesh, on the device.
pub struct GpuTwoFluid {
    /// The operators and the solver workspace.
    pub dev: FvDevice,
    pub options: GpuTwoFluidOptions,
    /// The settings of the case the device was made from (the pair, gravity and the number of correctors).
    pub settings: Settings,
    /// The velocities of the continuous and the dispersed phase, with their boundary values and conditions.
    pub uc: [GpuField; 3],
    pub ud: [GpuField; 3],
    /// The pressure less the continuous phase's hydrostatic pressure. Its conditions are the device's own (zero gradient, empty
    /// on empty patches, a fixed value on the pressure outlets, which hold it); the values on the other boundary faces are the ones
    /// the cell gradient uses, as on the CPU.
    pub p: GpuField,
    /// The dispersed phase's volume fraction of the cells.
    pub alpha: GpuArray,
    /// Volume fluxes of each phase and the mixture's of the last correction, and the phase fluxes that moved the fractions (the
    /// inlets', outlets' and degassing faces' among them: the boundary faces' entries are the CPU's).
    pub phi_c: GpuArray,
    pub phi_d: GpuArray,
    pub flux: GpuArray,
    pub gc: GpuArray,
    pub gd: GpuArray,
    /// The k-ω SST model of the continuous phase (`None` for laminar flow): the turbulence update of [`GpuTwoFluid::step`] after the
    /// correctors, and the eddy viscosity and kinetic energy the viscosities and the dispersion read. Its `controls` are those of the linear
    /// solves of k and ω (the CPU's by default).
    pub turb: Option<GpuTurbulence>,
    /// Set when the AMG pressure solve was refused (the hierarchy does not suit the matrix or fit the device) and Jacobi took over for the
    /// rest of the run (the reason). A solve that only ends without meeting its rule does not set it: the next method takes that one on
    /// ([`GpuTwoFluid::pressure_report`]).
    pub pressure_fallback: Option<String>,
    /// Time the phases of the next steps ([`GpuTwoFluid::phase_times`]): every phase is waited for, so a step costs more than usual.
    pub profile: bool,
    /// The volumes of each phase that entered and left through the boundaries since the start (the CPU's `TwoFluid::ledger`): the
    /// transport books them on the device, split by sign per face and sub-step, and adds each step's to this one; `clipped` is the volume
    /// added or removed by keeping the fraction between 0 and 1.
    pub ledger: Ledger,
    pub last: StepStats,
    pub time: f64,
    /// The face fluxes come from a pressure solve (else the first step makes them so).
    pub projected: bool,
    key: String,
    nsub_last: usize,
    pair_ready: bool,
    /// What the pressure solves of the last step did, and the phases' wall times of the last profiled step.
    report: PressureReport,
    times: EulerianTimes,
    /// The two heat solves of the last step (continuous, dispersed phase), `None` before the first.
    heat_info: Option<[SolveInfo; 2]>,
    /// The iterations the pressure solve of each corrector of a step needed the step before (they differ: the first corrector starts from the
    /// pressure of the step before, the later ones from an almost converged one), to size the first block of its solve ([`FvDevice::expect_iterations`]).
    expected: Vec<usize>,
    /// The host's speed the flow will reach and the smallest cell spacing (`TwoFluid::speed_hint`, `h_min`), for the time-step control.
    speed_hint: f64,
    h_min: f64,
    /// The host's longest first step, s (`TwoFluid::first_step`), and the kinematic viscosity times the time step, m², from which a phase is
    /// thick (`TwoFluid::thick_rule`).
    first_step: f64,
    thick_from: f64,
    /// The Courant number of the current face fluxes at a step of 1 s: known from the read-back of the last step, else read from the device.
    courant1: Mutex<Option<f64>>,
    w: Inner,
}

fn key_of(s: &TwoFluid) -> String {
    // the heat's constants are built into the kernels' scalars (the temperatures, the thermal conditions of the patches and the initial temperatures are
    // data that `load` writes: they are not part of the key)
    let heat = s.heat.as_ref().map(|h| (h.s.model, h.s.cp_c, h.s.k_c, h.s.cp_d, h.s.prandtl_t));
    // the gas's constants are built into the kernels' scalars too
    format!(
        "{:?}|{:?}|{}|{:?}|{}|{:?}|{}|{}|{:?}|{:?}",
        s.settings.pair,
        s.settings.gravity,
        s.settings.dispersed_no_slip,
        s.bcs,
        s.m.n_cells(),
        s.settings.bit,
        s.settings.dispersed_turbulent,
        s.turbulence.is_some(),
        heat,
        s.gas.as_ref().map(|g| g.s).or(s.settings.gas)
    )
}

/// The constants of the phase pair's kernels (the twelve numbers of the scalar block of `k_eu_pair`) and the drag law's code and
/// contamination (the integers of the op): see the head of `eu_drag` in `eulerian.wgsl`.
fn pair_constants(pr: &Pair, bit: f64) -> (Vec<f64>, [u32; 2]) {
    let (law, contamination) = match pr.drag {
        DragLaw::SchillerNaumann => (0u32, 0u32),
        DragLaw::IshiiZuber => (1, 0),
        DragLaw::Tomiyama { contamination } => (
            2,
            match contamination {
                Contamination::Pure => 0,
                Contamination::Slightly => 1,
                Contamination::Fully => 2,
            },
        ),
        DragLaw::WenYu => (3, 0),
        DragLaw::Gidaspow => (4, 0),
    };
    let scalars = vec![
        pr.rho_c,
        pr.mu_c,
        pr.rho_d,
        pr.mu_d,
        pr.diameter,
        pr.eotvos(),
        pr.packing,
        PACKING_RAMP.min(0.5 * pr.packing),
        pr.virtual_mass,
        bit,
        if pr.fluid { 1.0 } else { 0.0 },
        1.0 / PACKING_DRAG,
    ];
    (scalars, [law, contamination])
}

/// The constants of `k_eu_dcell`: the pair's (see [`pair_constants`]) with the model's own in slot 12 (Burns' turbulent Prandtl number or Lopez
/// de Bertodano's coefficient), and the integers of the op (the drag law's two and the model, 1 Burns, 2 Lopez de Bertodano); `None` without
/// turbulent dispersion.
fn dispersion_constants(pr: &Pair, bit: f64) -> Option<(Vec<f64>, [u32; 3])> {
    let (mut scalars, [law, contamination]) = pair_constants(pr, bit);
    let (model, constant) = match pr.dispersion {
        TurbulentDispersion::None => return None,
        TurbulentDispersion::Burns { prandtl } => (1u32, prandtl),
        TurbulentDispersion::LopezDeBertodano { coefficient } => (2, coefficient),
    };
    scalars.push(constant);
    Some((scalars, [law, contamination, model]))
}

/// The constants of the explicit forces' kernels (the eight numbers of the scalar block of `k_eu_force` and `k_eu_liftsweep`: the two
/// densities, the diameter, the continuous phase's viscosity, the constant lift coefficient, the Eotvos number of the bubble's largest
/// horizontal size, and Antal's two constants) and the integers of the op: whether the virtual mass is on, the lift model (0 none, 1 constant,
/// 2 Tomiyama's) and whether the wall lubrication is on. See the head of the force kernel in `eulerian.wgsl`.
fn force_constants(pr: &Pair) -> (Vec<f64>, [u32; 3]) {
    let (lift, coefficient, eod) = match pr.lift {
        LiftModel::None => (0u32, 0.0, 0.0),
        LiftModel::Constant { coefficient } => (1, coefficient, 0.0),
        // a host number of the pair (it needs the bubble's size and the fluid's properties, nothing of the flow)
        LiftModel::Tomiyama => (2, 0.0, pr.eotvos_horizontal()),
    };
    let (lubrication, c1, c2) = match pr.lubrication {
        WallLubrication::None => (0u32, 0.0, 0.0),
        WallLubrication::Antal { c1, c2 } => (1, c1, c2),
    };
    (vec![pr.rho_c, pr.rho_d, pr.diameter, pr.mu_c, coefficient, eod, c1, c2], [u32::from(pr.virtual_mass > 0.0), lift, lubrication])
}

impl GpuTwoFluid {
    /// The case `s` on the device in precision `prec` (`Precision::F64`, the CPU's to round-off, or `Precision::F32`: the decision table
    /// of the module documentation of `gpu` says which cases may use which): uploads the mesh and its geometry, compiles the kernels and
    /// loads the state. `Err` names what the device does not have ([`TwoFluid::gpu_blockers`]).
    pub fn new(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision) -> Result<GpuTwoFluid, String> {
        Self::with_options(ctx, s, prec, GpuTwoFluidOptions::default())
    }

    /// [`GpuTwoFluid::new`] with the options.
    pub fn with_options(ctx: &Arc<GpuContext>, s: &TwoFluid, prec: Precision, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
        Self::check(s)?;
        Self::check_options(&options)?;
        Self::check_precision(s, prec, &options)?;
        if !ctx.supports(prec) {
            return Err(format!("{} has no 64-bit floats in shaders (SHADER_F64): use Precision::F32 or run the case on the CPU", ctx.adapter_name));
        }
        let dev = FvDevice::new(ctx, &s.m, prec)?;
        Self::from_device(dev, s, options)
    }

    /// The case on the operators `dev` of the same mesh (kernels and the uploaded mesh shared: see [`FvDevice::from_parts`]), in the
    /// precision of `dev`.
    pub fn from_device(mut dev: FvDevice, s: &TwoFluid, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
        Self::check(s)?;
        Self::check_options(&options)?;
        Self::check_precision(s, dev.prec, &options)?;
        if dev.n_cells() != s.m.n_cells() || dev.n_faces() != s.m.mesh.n_faces() {
            return Err("the device operators were made for another mesh than the case's: make them from the case's mesh (FvDevice::new)".into());
        }
        // a device that is out of memory or refuses a buffer answers with an error here, not with a panic of the graphics library
        let ctx = dev.ctx.clone();
        ctx.guarded(|| {
            dev.attach_topology(&s.m);
            let mut g = Self::build(dev, s, options)?;
            g.load(s)?;
            Ok(g)
        })
    }

    /// The stopping rule of the pressure solves when the options give none. In 64-bit numbers it is the CPU's (a normalised residual of
    /// 1e-12 and at most 2000 iterations): the device and the host then agree to the round-off of their different solvers. In 32-bit
    /// numbers it is an absolute 1e-7 and at most 1000 iterations. The residual a 32-bit conjugate-gradient solve reports is the
    /// recurrence's, which goes on falling below what 32-bit numbers resolve, so a tighter rule is reachable and buys nothing: on the
    /// packed bed of `gpu_eulerian_f32.rs` (150 steps) an absolute 1e-9 costs 45 percent more iterations and 1e-12 costs 110 percent more,
    /// and neither agrees better with the host (7.9e-4 at 1e-7, 3.0e-4 at 1e-9, 2.0e-3 at 1e-12: what is left is the 32-bit arithmetic of
    /// the rest of the step). A rule relative to the initial residual does clearly worse: stopped at a thousandth of it (a few 1e-6, where
    /// the velocities of the packed cells are still wrong) the same run is 9 percent off the host. `rel_tol` stays available through
    /// [`GpuTwoFluidOptions::pressure_controls`]. A solve that ends within ten times its rule is kept, counted as not converged
    /// ([`PressureReport::unconverged`]), and not sent down the ladder.
    pub fn default_pressure_controls(prec: Precision) -> Controls {
        match prec {
            Precision::F64 => Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 2000 },
            Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 1000 },
        }
    }

    fn check_options(options: &GpuTwoFluidOptions) -> Result<(), String> {
        if let Some(c) = options.pressure_controls {
            let ok = c.tolerance.is_finite() && c.rel_tol.is_finite() && c.tolerance >= 0.0 && c.rel_tol >= 0.0 && (c.tolerance > 0.0 || c.rel_tol > 0.0) && c.max_iter >= 1;
            if !ok {
                return Err(format!(
                    "the stopping rule of the pressure solves {c:?} is not usable (GpuTwoFluidOptions::pressure_controls): it needs a positive tolerance or relative tolerance and at least one iteration"
                ));
            }
        }
        if options.first_choice_iterations == Some(0) {
            return Err(
                "the first choice of pressure solver needs at least one iteration (GpuTwoFluidOptions::first_choice_iterations; DeviceMethod::Pcg leaves the multigrid out)".into(),
            );
        }
        Ok(())
    }

    /// The cases the precision `prec` does not hold (the decision table of the module documentation of `gpu`): heat between the phases is
    /// 64-bit only. The temperatures sit near 300 K, where 32-bit numbers are 3e-5 K apart, and the matrices are in the conservative form on
    /// absolute temperatures, so every step rounds each cell's temperature and its share of the continuity defect times 300 K to them: a heated
    /// column drifts from the CPU's by about 2e-5 K a step (1.3e-3 K after 60 steps) and its heat balance is off by a few hundredths of a joule
    /// (2.3e-4 of the heat that came in after 20 steps), against the 1e-3 K and 1e-4 that a precision for heat has to hold (`gpu_eulerian_heat.rs`
    /// repeats the measurements with `GpuTwoFluidOptions::measure_heat_in_32_bit`). The expanding gas (work package E9) is not refused in 32-bit numbers: the
    /// kernels agree with the host's to 2.5e-7, the runs to 3e-4 in every field, the deep column keeps its gas mass to 6e-8 of itself and has the CPU's flux
    /// ratios, against the 1e-6 and the 5 percent the decision asked (`gpu_eulerian_gas.rs`); with heat it is the heat's refusal that applies.
    fn check_precision(s: &TwoFluid, prec: Precision, options: &GpuTwoFluidOptions) -> Result<(), String> {
        if s.heat.is_some() && prec == Precision::F32 && !options.measure_heat_in_32_bit {
            return Err("the GPU solver does not have heat between the phases in 32-bit numbers (Precision::F32): the temperatures near 300 K are only 3e-5 K apart in them, so a heated column drifts from the CPU's by 1.3e-3 K in 60 steps and its heat balance is off by 2.3e-4 of the heat that came in after 20 steps, against the 1e-3 K and 1e-4 the GPU solver is held to (the measurements are in docs/models/eulerian-multiphase.md, On the GPU); use Precision::F64, with or without the mixed-precision pressure solve (DeviceMethod::PcgAmgMixed), or run the case on the CPU".into());
        }
        Ok(())
    }

    fn check(s: &TwoFluid) -> Result<(), String> {
        let b = s.gpu_blockers();
        if b.is_empty() {
            Ok(())
        } else {
            Err(format!("the GPU solver does not have: {}; run the case on the CPU", b.join("; ")))
        }
    }

    fn build(dev: FvDevice, s: &TwoFluid, options: GpuTwoFluidOptions) -> Result<GpuTwoFluid, String> {
        let (n, nf, ni, nb) = (dev.n_cells(), dev.n_faces(), dev.n_internal(), dev.n_boundary());
        let prec = dev.prec;
        let ctx = dev.ctx.clone();
        let arr = |label: &str, len: usize, comps: usize| GpuArray::new(&ctx, prec, label, len, comps);
        let groups = n.div_ceil(256).max(1);
        let pr = s.settings.pair;

        // ---- fields and arrays ------------------------------------------------------------------------------------------------------
        let uc = [dev.field_from(&s.uc[0])?, dev.field_from(&s.uc[1])?, dev.field_from(&s.uc[2])?];
        let ud = [dev.field_from(&s.ud[0])?, dev.field_from(&s.ud[1])?, dev.field_from(&s.ud[2])?];
        let mut p = dev.field_uniform("p", 0.0, Bc::ZeroGradient)?;
        // the pressure outlets hold the pressure (a fixed value of the matrix and of the gradient); everywhere else it has no condition
        // of its own (zero gradient, empty where the mesh is): the boundary values the gradient uses are made by `k_eu_pbnd`
        for (k, b) in s.bcs.iter().enumerate() {
            if matches!(b, PatchBc::Outlet { .. }) {
                p.set_condition(k, Bc::Fixed);
            }
        }
        let has_inlet = s.bcs.iter().any(|b| matches!(b, PatchBc::Inlet { .. }));
        let has_outlet = s.bcs.iter().any(|b| matches!(b, PatchBc::Outlet { .. }));
        let has_degassing = s.bcs.iter().any(|b| matches!(b, PatchBc::Degassing));
        let open = has_inlet || has_outlet || has_degassing;
        let alpha = arr("alpha", n, 1)?;
        let heat_on = s.heat.is_some();
        let gas_on = s.gas.is_some();
        let (phi_c, phi_d, flux, gc, gd) = (arr("phi-c", nf, 1)?, arr("phi-d", nf, 1)?, arr("flux", nf, 1)?, arr("gc", nf, 1)?, arr("gd", nf, 1)?);
        // the continuous phase's turbulence: the k-ω SST model on the velocity and the mixture's flux, with the velocity's boundary values as the
        // host's update takes them (the cells' on a boundary that holds no velocity); the dispersion, when the case has it, needs its eddy viscosity
        // and kinetic energy
        let turbulent = s.turbulence.is_some();
        let dispersion = turbulent && !matches!(pr.dispersion, TurbulentDispersion::None);
        let mut turb = match &s.turbulence {
            Some(t) => Some(GpuTurbulence::from_turbulence_as_given(&dev, t, pr.mu_c / pr.rho_c, Some((1.0, TimeScheme::Euler)), &uc, &flux)?),
            None => None,
        };
        if let (Some(t), Precision::F32) = (turb.as_mut(), prec) {
            // the CPU's default absolute tolerance of the turbulence's solves (1e-14) is far below what 32-bit numbers hold. In the cases measured
            // (`gpu_eulerian_f32.rs`, the SST column) the relative part, a tenth of the initial residual, decides, and the floor changes nothing; it is
            // there so that the rule never asks for less than 32-bit numbers hold in fields of order one. 1e-7 is the tolerance `gpu_twophase.rs`
            // takes for its transport equations in 32-bit numbers.
            t.controls.tolerance = t.controls.tolerance.max(1e-7);
        }
        let u6 = arr("u6", n, 6)?;
        let old6 = arr("old6", n, 6)?;
        let ub6 = arr("ub6", nb, 6)?;
        let pair8 = arr("pair8", n, 8)?;
        let f6 = arr("f6", n, 6)?;
        let e2 = arr("e2", n, 2)?;
        let h6 = arr("h6", n, 6)?;
        let hbya6 = arr("hbya6", n, 6)?;
        let d4 = arr("d4", n, 4)?;
        let net3 = arr("net-force", n, 3)?;
        let up = [arr("upper-c", ni, 1)?, arr("upper-d", ni, 1)?];
        let lo = [arr("lower-c", ni, 1)?, arr("lower-d", ni, 1)?];
        let bt2 = arr("boundary-diagonal", nb, 2)?;
        let bs6 = arr("boundary-source", nb, 6)?;
        let star_c = arr("star-c", nf, 1)?;
        let star_d = arr("star-d", nf, 1)?;
        let gam = arr("pressure-gamma", nf, 1)?;
        let phat = arr("pressure-phi", nf, 1)?;
        let coef = arr("coef", nf, 1)?;
        let ffix = arr("fixed-flux", nb, 1)?;
        let carried = arr("carried", nf, 1)?;
        let afb = arr("boundary-alpha", nb, 1)?;
        let level = arr("level-flux", nb, 1)?;
        let bpar = arr("boundary-kind", nb, 3)?;
        let nub = arr("boundary-viscosity", if turbulent { nb } else { 1 }, 1)?;
        let dcell = arr("dispersion-cells", if dispersion { n } else { 1 }, 1)?;
        let dcf = arr("dispersion-faces", if dispersion { ni.max(1) } else { 1 }, 1)?;
        let bsum = arr("level-terms", nb, 4)?;
        let bacc = arr("ledger-terms", nb, 6)?;
        let gface = arr("alpha-flux", nf, 1)?;
        let clipc = arr("clipped", n, 1)?;
        let ctl = arr("control", CTL_LEN, 1)?;
        let part = arr("partial", groups, 1)?;
        let part3 = arr("partial-stats", 3 * groups, 1)?;
        let part2 = arr("partial-volumes", 2 * groups, 1)?;
        let rate = arr("sub-step-rate", n, 1)?;
        let co = arr("courant", n, 1)?;
        let co1 = arr("courant-1", n, 1)?;
        let cont = arr("continuity", n, 1)?;
        let bad = arr("non-finite", n, 1)?;
        let dummy = arr("dummy", 1, 1)?;
        // the dispersed fraction before the transport (the host's `alpha_old`), which the heat's time terms and the gas's dilatation need
        let alpha_old = arr("alpha-old", if heat_on || gas_on { n } else { 1 }, 1)?;
        // the population balance (work package E6): the classes, and the cells' diameters the interphase kernels read (any array of the right kind
        // without a population: they take the pair's diameter then)
        let mut pop = if s.pop.is_some() { Some(PopDev::new(&dev, s)?) } else { None };
        if let Some(pd) = pop.as_mut() {
            // break-up and coalescence (work package E7), when the case has them
            pd.attach_sources(&dev, s, turb.as_ref(), &ctl, &dummy)?;
        }
        // the cells' diameters, which carry each cell's own diameter and Eotvos numbers: the population balance's, or, with expanding gas alone (work package E9),
        // the gas's own (the diameter follows the density); with the gas they also carry the density and the flags the kernels read
        let gas_dia = if gas_on && pop.is_none() { Some(arr("gas-diameters", n, DIA_PLANES)?) } else { None };
        let dia_arr: Option<GpuArray> = pop.as_ref().map(|pd| pd.dia.clone()).or(gas_dia);
        let dia_buf = dia_arr.as_ref().map_or(&dummy.buf, |a| &a.buf);
        let pop_on = u32::from(dia_arr.is_some());
        let gas_flag = u32::from(gas_on);
        let ap = dev.matrix()?;
        let ctl_stage = ctx.staging("eulerian-control", ctl.bytes());
        // the explicit forces: the cell gradients of the continuous phase's velocity (the virtual mass's convective part and the lift force's curl
        // read them) and of the dispersed phase's (the virtual mass only), and the wall distance and unit normal of every cell for the wall lubrication
        let vm_on = pr.virtual_mass > 0.0;
        let lift_on = !matches!(pr.lift, LiftModel::None);
        let lubrication_on = !matches!(pr.lubrication, WallLubrication::None);
        let grads_c: Vec<GpuArray> = if vm_on || lift_on { (0..3).map(|i| dev.cell_vector(&format!("grad-uc{i}"))).collect::<Result<_, _>>()? } else { Vec::new() };
        let grads_d: Vec<GpuArray> = if vm_on { (0..3).map(|i| dev.cell_vector(&format!("grad-ud{i}"))).collect::<Result<_, _>>()? } else { Vec::new() };
        let wall4 = arr("wall-distance", if lubrication_on { n } else { 1 }, 4)?;
        if lubrication_on {
            // planes: the distance to the nearest no-slip wall (0 where the case has none: the CPU's infinity), then the unit normal away from it
            let mut w = vec![0.0; 4 * n];
            for c in 0..n {
                w[c] = if s.wall_y[c].is_finite() { s.wall_y[c] } else { 0.0 };
                for k in 0..3 {
                    w[(1 + k) * n + c] = s.wall_n[c][k];
                }
            }
            wall4.upload(&w)?;
        }

        // |S|^2 / (d.S) of every face, once
        {
            let mut plan = Plan::new();
            push(&mut plan, eop(&dev, "k_eu_coef", &[Sf, Dlt], &[(Oa, &coef.buf)], &[], &[], nf))?;
            dev.run(&plan);
            dev.wait();
        }
        // the heat transfer between the phases (work package E8): its arrays and the two plans of a step's heat
        let heat = if heat_on {
            let nut_buf = turb.as_ref().map_or(&dummy.buf, |t| &t.nut.buf);
            let wall_nu_buf = turb.as_ref().map_or(&dummy.buf, |t| &t.wall_nu.buf);
            let links = HeatLinks {
                alpha: &alpha,
                gc: &gc,
                gd: &gd,
                uc: &uc,
                ud: &ud,
                ctl: &ctl,
                coef: &coef,
                dia: dia_buf,
                pop: dia_arr.is_some(),
                gas: gas_on,
                alpha_old: &alpha_old,
                nut: nut_buf,
                wall_nu: wall_nu_buf,
                turbulent,
            };
            Some(HeatDev::new(&dev, s, &links)?)
        } else {
            None
        };
        // the expanding gas (work package E9): its state, the plans that start it and update it after the transport
        let gas = if gas_on {
            let dia = dia_arr.as_ref().ok_or("the expanding gas has no array of the cells' diameters")?;
            let (td, with_heat) = match &heat {
                Some(hd) => (&hd.td, true),
                None => (&dummy, false),
            };
            let links =
                GasLinks { alpha: &alpha, alpha_old: &alpha_old, gd: &gd, p: &p.cells, ctl: &ctl, td, heat: with_heat, part: &part, dummy: &dummy, groups, dia, pop: pop.as_ref() };
            Some(GasDev::new(&dev, s, &links)?)
        } else {
            None
        };
        // the kind of every boundary face (0 closed, 1 inlet, 2 pressure outlet, 3 degassing, 4 empty), the fraction its patch carries and whether it
        // is a no-slip wall (the continuous phase's turbulence has its wall treatment there)
        {
            let mut kinds = vec![0.0; 3 * nb];
            for b in 0..nb {
                let (kind, a) = match &s.bcs[s.m.face_patch[b]] {
                    PatchBc::Inlet { alpha, .. } => (1.0, *alpha),
                    PatchBc::Outlet { alpha, .. } => (2.0, *alpha),
                    PatchBc::Degassing => (3.0, 0.0),
                    PatchBc::Wall | PatchBc::Slip => (0.0, 0.0),
                    PatchBc::Empty => (4.0, 0.0),
                };
                kinds[b] = kind;
                kinds[nb + b] = a;
                kinds[2 * nb + b] = if s.bcs[s.m.face_patch[b]] == PatchBc::Wall { 1.0 } else { 0.0 };
            }
            bpar.upload(&kinds)?;
        }

        // ---- constants ----------------------------------------------------------------------------------------------------------------
        let (pair_scalars, [law, contamination]) = pair_constants(&pr, s.settings.bit);
        let pk = pr.packing.clamp(0.0, 1.0);
        let sub_scalars = [pk, PACKING_RAMP.min(0.5 * pk).max(1e-6)];
        let g = s.settings.gravity;

        // ---- the volume fraction's transport: the count of sub-steps, then the sub-steps and the finish -------------------------------
        let mut decide = Plan::new();
        if heat_on || gas_on {
            // the heat's time terms and the gas's dilatation need the dispersed fraction before it moves (the host's `alpha_old`)
            dev.copy(&mut decide, &alpha, &alpha_old)?;
        }
        decide.push(Step::Clear(gd.buf.clone()));
        decide.push(Step::Clear(clipc.buf.clone()));
        if let Some(src) = pop.as_ref().and_then(|pd| pd.src.as_ref()) {
            // the sources of the step to come have not run
            decide.push(Step::Clear(src.done.buf.clone()));
        }
        if open {
            // the boundary faces' means of the continuous phase's flux and the ledger's accumulators of the step start from nothing
            decide.push(Step::Clear(gc.buf.clone()));
            decide.push(Step::Clear(bacc.buf.clone()));
            if let Some(gd) = &gas {
                // the gas mass that crossed the boundary faces in the step's sub-steps
                decide.push(Step::Clear(gd.gacc.buf.clone()));
            }
        }
        push(&mut decide, eop(&dev, "k_red_max", &[], &[(Ia, &alpha.buf), (Oa, &part.buf)], &[], &[], n))?;
        push(&mut decide, eop(&dev, "k_red_maxfin", &[], &[(Ia, &part.buf), (Oa, &ctl.buf)], &[], &[CTL_ALPHA_MAX, groups as u32], 256))?;
        if let (Some(tb), Some((dscalars, [dlaw, dcont, dmodel]))) = (&turb, dispersion_constants(&pr, s.settings.bit)) {
            // turbulent dispersion: the diffusivity of the cells from the start of the step's eddy viscosity, kinetic energy, fractions and velocities
            // (the host forms it once per step, before the sub-steps), then the inner faces' times |S|^2/(d.S)
            push(
                &mut decide,
                eop(
                    &dev,
                    "k_eu_dcell",
                    &[],
                    &[
                        (Ia, &uc[0].cells.buf),
                        (Ib, &uc[1].cells.buf),
                        (Ic, &uc[2].cells.buf),
                        (Id, &ud[0].cells.buf),
                        (Ie, &ud[1].cells.buf),
                        (Ig, &ud[2].cells.buf),
                        (Ih, &alpha.buf),
                        (Ii, &tb.nut.buf),
                        (Ij, &tb.k.cells.buf),
                        (Ik, dia_buf),
                        (Oa, &dcell.buf),
                    ],
                    &dscalars,
                    &[dlaw, dcont, dmodel, pop_on],
                    n,
                ),
            )?;
            push(&mut decide, eop(&dev, "k_eu_dface", &[Own, Nbr, Wt], &[(Ia, &dcell.buf), (Ib, &coef.buf), (Oa, &dcf.buf)], &[], &[], ni))?;
        }
        push(
            &mut decide,
            eop(
                &dev,
                "k_eu_rate",
                &[Own, Cst, Cfc, Vol],
                &[(Ia, &flux.buf), (Ib, &phi_c.buf), (Ic, &phi_d.buf), (Id, &dcf.buf), (Ig, &ctl.buf), (Ik, &bpar.buf), (Oa, &rate.buf)],
                &sub_scalars,
                &[u32::from(dispersion)],
                n,
            ),
        )?;
        push(&mut decide, eop(&dev, "k_red_max", &[], &[(Ia, &rate.buf), (Oa, &part.buf)], &[], &[], n))?;
        push(&mut decide, eop(&dev, "k_eu_nsub", &[], &[(Ia, &part.buf), (Oa, &ctl.buf)], &[], &[groups as u32], 256))?;
        let mut finish = Plan::new();
        push(&mut finish, eop(&dev, "k_eu_gc", &[], &[(Ia, &flux.buf), (Ib, &gd.buf), (Oa, &gc.buf)], &[], &[], ni))?;
        push(&mut finish, eop(&dev, "k_a_stat", &[Vol], &[(Ia, &alpha.buf), (Oa, &part3.buf)], &[], &[groups as u32], n))?;
        push(&mut finish, eop(&dev, "k_a_statfin", &[], &[(Ia, &part3.buf), (Ib, &dummy.buf), (Oa, &ctl.buf)], &[], &[groups as u32, 0, 0], 256))?;
        push(&mut finish, eop(&dev, "k_eu_rsum", &[], &[(Ia, &clipc.buf), (Oa, &part.buf)], &[], &[], n))?;
        push(&mut finish, eop(&dev, "k_red_fin", &[], &[(Ia, &part.buf), (Oa, &ctl.buf)], &[], &[CTL_CLIPPED as u32, groups as u32], 256))?;
        if open {
            // what crossed the boundaries in the step: the six sums of the faces' accumulators
            push(&mut finish, eop(&dev, "k_eu_bsum", &[], &[(Ia, &bacc.buf), (Oa, &ctl.buf)], &[], &[nb as u32, 6, CTL_LEDGER as u32], 256))?;
            if let Some(gd) = &gas {
                // the gas mass that came in and went out (control slots 14 and 15)
                push(&mut finish, eop(&dev, "k_eu_bsum", &[], &[(Ia, &gd.gacc.buf), (Oa, &ctl.buf)], &[], &[nb as u32, 2, CTL_GAS as u32], 256))?;
            }
        }
        // the volumes of the two phases (the host's `volumes`)
        let mut volumes = Plan::new();
        push(&mut volumes, eop(&dev, "k_eu_vsum", &[Vol], &[(Ia, &alpha.buf), (Oa, &part2.buf)], &[], &[groups as u32], n))?;
        push(&mut volumes, eop(&dev, "k_eu_vfin", &[], &[(Ia, &part2.buf), (Oa, &ctl.buf)], &[], &[groups as u32, CTL_VOLUMES as u32], 256))?;

        // ---- the correctors ----------------------------------------------------------------------------------------------------------
        let mut snapshot = Plan::new();
        push(
            &mut snapshot,
            eop(
                &dev,
                "k_eu_pack",
                &[],
                &[(Ia, &uc[0].cells.buf), (Ib, &uc[1].cells.buf), (Ic, &uc[2].cells.buf), (Id, &ud[0].cells.buf), (Ie, &ud[1].cells.buf), (Ig, &ud[2].cells.buf), (Oa, &u6.buf)],
                &[],
                &[],
                n,
            ),
        )?;
        dev.copy(&mut snapshot, &u6, &old6)?;
        // the turbulence's levels shift once per step, before the correctors (`Turbulence::store_old`)
        if let Some(tb) = turb.as_mut() {
            tb.store_old(&dev, &mut snapshot)?;
        }
        let mut before = Plan::new();
        push(
            &mut before,
            eop(
                &dev,
                "k_eu_pack",
                &[],
                &[(Ia, &uc[0].cells.buf), (Ib, &uc[1].cells.buf), (Ic, &uc[2].cells.buf), (Id, &ud[0].cells.buf), (Ie, &ud[1].cells.buf), (Ig, &ud[2].cells.buf), (Oa, &u6.buf)],
                &[],
                &[],
                n,
            ),
        )?;
        push(
            &mut before,
            eop(
                &dev,
                "k_eu_packb",
                &[],
                &[
                    (Ia, &uc[0].boundary.buf),
                    (Ib, &uc[1].boundary.buf),
                    (Ic, &uc[2].boundary.buf),
                    (Id, &ud[0].boundary.buf),
                    (Ie, &ud[1].boundary.buf),
                    (Ig, &ud[2].boundary.buf),
                    (Oa, &ub6.buf),
                ],
                &[],
                &[],
                nb,
            ),
        )?;
        // the dispersed fraction on the boundary faces, from the mixture flux of the last correction (an outlet's depends on its direction)
        push(&mut before, eop(&dev, "k_eu_afb", &[Own], &[(Ia, &alpha.buf), (Ib, &flux.buf), (Ik, &bpar.buf), (Oa, &afb.buf)], &[], &[], nb))?;
        // the viscosities of the cells with the eddy viscosity of the turbulence (the host's `nu_c`, `nu_d`), then the boundary faces' of the continuous
        // phase (the wall treatment's on no-slip walls)
        let nut_in = match &turb {
            Some(tb) => &tb.nut.buf,
            None => &nub.buf,
        };
        let td = u32::from(turbulent && s.settings.dispersed_turbulent);
        push(
            &mut before,
            eop(
                &dev,
                "k_eu_pair",
                &[],
                &[(Ia, &u6.buf), (Ib, &alpha.buf), (Ic, nut_in), (Id, dia_buf), (Oa, &pair8.buf)],
                &pair_scalars,
                &[law, contamination, u32::from(turbulent), td, pop_on, gas_flag],
                n,
            ),
        )?;
        if let Some(tb) = &turb {
            push(&mut before, eop(&dev, "k_eu_bnu", &[Own], &[(Ia, &tb.wall_nu.buf), (Ib, &pair8.buf), (Ik, &bpar.buf), (Oa, &nub.buf)], &[], &[], nb))?;
        }
        if vm_on || lift_on || lubrication_on {
            for i in 0..3 {
                if vm_on || lift_on {
                    dev.grad_least_squares(&mut before, &uc[i], &grads_c[i])?;
                }
                if vm_on {
                    dev.grad_least_squares(&mut before, &ud[i], &grads_d[i])?;
                }
            }
            // the kernel always binds the same arrays: a gradient it does not read in this case (the dispersed phase's without virtual mass, both
            // without it and without lift) is any array of the right kind
            let (gcb, gdb) = (|i: usize| &grads_c.get(i).unwrap_or(&net3).buf, |i: usize| &grads_d.get(i).unwrap_or(&net3).buf);
            let (force_scalars, force_ints) = force_constants(&pr);
            // the explicit forces read the factors of k_eu_pair
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_force",
                    &[],
                    &[
                        (Ia, &u6.buf),
                        (Ib, &pair8.buf),
                        (Ic, gcb(0)),
                        (Id, gcb(1)),
                        (Ie, gcb(2)),
                        (Ig, gdb(0)),
                        (Ih, gdb(1)),
                        (Ii, gdb(2)),
                        (Ij, &alpha.buf),
                        (Ik, &wall4.buf),
                        (Il, dia_buf),
                        (Oa, &f6.buf),
                    ],
                    &force_scalars,
                    &[force_ints[0], force_ints[1], force_ints[2], pop_on, gas_flag],
                    n,
                ),
            )?;
        }
        let phase_flux = [&gc, &gd];
        // the operator's conditions, one for the three components (`operator_conditions`), on fields of one cell
        let conditions = |u: &[ScalarField; 3]| GpuField::new(&ctx, prec, "operator-conditions", 1, 1, crate::eulerian::operator_conditions(u));
        let phase_conditions = [conditions(&s.uc)?, conditions(&s.ud)?];
        for ph in 0..2usize {
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_opface",
                    &[Own, Nbr, Wt],
                    &[(Ia, &alpha.buf), (Ib, &pair8.buf), (Ic, &phase_flux[ph].buf), (Id, &coef.buf), (Oa, &up[ph].buf), (Ob, &lo[ph].buf)],
                    &[],
                    &[ph as u32],
                    ni,
                ),
            )?;
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_opbnd",
                    &[Own, Fpat],
                    &[
                        (Ia, &alpha.buf),
                        (Ib, &pair8.buf),
                        (Ic, &phase_conditions[ph].bc_table),
                        (Id, &phase_flux[ph].buf),
                        (Ie, &coef.buf),
                        (Ig, &ub6.buf),
                        (Ih, &afb.buf),
                        (Ii, &nub.buf),
                        (Oa, &bt2.buf),
                        (Ob, &bs6.buf),
                    ],
                    &[],
                    &[ph as u32, u32::from(turbulent)],
                    nb,
                ),
            )?;
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_opcell",
                    &[Own, Nbr, Cst, Cfc, Vol],
                    &[(Ia, &up[ph].buf), (Ib, &lo[ph].buf), (Ic, &bt2.buf), (Id, &bs6.buf), (Ie, &u6.buf), (Ig, &ctl.buf), (Oa, &e2.buf), (Ob, &h6.buf)],
                    &[],
                    &[ph as u32],
                    n,
                ),
            )?;
        }
        push(
            &mut before,
            eop(
                &dev,
                "k_eu_elim",
                &[Vol],
                &[(Ia, &h6.buf), (Ib, &e2.buf), (Ic, &pair8.buf), (Id, &old6.buf), (Ie, &f6.buf), (Ig, &ctl.buf), (Ih, dia_buf), (Ii, &alpha.buf), (Oa, &hbya6.buf), (Ob, &d4.buf)],
                &[pr.rho_c, pr.rho_d, g[0], g[1], g[2]],
                &[gas_flag],
                n,
            ),
        )?;
        push(&mut before, eop(&dev, "k_eu_carry", &[Own, Nbr, Wt, Dlt], &[(Ia, &d4.buf), (Oa, &carried.buf)], &g, &[], nf))?;
        push(
            &mut before,
            eop(
                &dev,
                "k_eu_pface",
                &[Own, Nbr, Wt, Sf],
                &[(Ia, &hbya6.buf), (Ib, &d4.buf), (Ic, &alpha.buf), (Id, &carried.buf), (Ie, &coef.buf), (Oa, &star_c.buf), (Ob, &star_d.buf), (Oc, &gam.buf), (Od, &phat.buf)],
                &[],
                &[],
                ni,
            ),
        )?;
        if has_outlet {
            // the pressure outlets: the predicted fluxes from the cells' velocities and the coefficient of the pressure equation on their faces
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_obnd",
                    &[Own, Sf],
                    &[
                        (Ia, &hbya6.buf),
                        (Ib, &d4.buf),
                        (Ic, &afb.buf),
                        (Id, &carried.buf),
                        (Ie, &coef.buf),
                        (Ik, &bpar.buf),
                        (Oa, &star_c.buf),
                        (Ob, &star_d.buf),
                        (Oc, &gam.buf),
                        (Od, &ffix.buf),
                    ],
                    &[],
                    &[],
                    nb,
                ),
            )?;
        }
        if open {
            // the inlets and degassing faces: the predicted fluxes, the five sums of the level flux, the fixed fluxes, and the phase fluxes through
            // these faces (they do not depend on the pressure)
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_bstar",
                    &[Own, Sf],
                    &[(Ia, &u6.buf), (Ib, &ub6.buf), (Ic, &alpha.buf), (Ik, &bpar.buf), (Oa, &star_c.buf), (Ob, &star_d.buf), (Oc, &bsum.buf)],
                    &[],
                    &[],
                    nb,
                ),
            )?;
            push(&mut before, eop(&dev, "k_eu_bsum", &[], &[(Ia, &bsum.buf), (Oa, &ctl.buf)], &[], &[nb as u32, 4, CTL_LEVEL as u32], 256))?;
            // the level flux of the degassing surface: only without a boundary that holds the pressure; the expanding gas's volume is part of it (the sum of
            // the dilatation times the volume of the cells, which the update of the gas leaves in the arrays)
            if let (Some(gd), true) = (&gas, has_degassing && !has_outlet) {
                before.extend(&gd.expansion);
            }
            push(&mut before, eop(&dev, "k_eu_lvl", &[], &[(Oa, &ctl.buf)], &[], &[u32::from(!has_outlet)], 1))?;
            push(
                &mut before,
                eop(
                    &dev,
                    "k_eu_bfix",
                    &[Own, Sf],
                    &[
                        (Ia, &alpha.buf),
                        (Ib, &star_c.buf),
                        (Ic, &star_d.buf),
                        (Ie, &ctl.buf),
                        (Ik, &bpar.buf),
                        (Oa, &ffix.buf),
                        (Ob, &level.buf),
                        (Oc, &phi_c.buf),
                        (Od, &phi_d.buf),
                        (Oe, &flux.buf),
                    ],
                    &[],
                    &[],
                    nb,
                ),
            )?;
        }
        dev.zero_matrix(&mut before, &ap);
        dev.laplacian(&mut before, &ap, &gam, &p, None)?;
        push(&mut before, eop(&dev, "k_eu_psrc", &[Own, Cst, Cfc, Fpat], &[(Ia, &phat.buf), (Ib, &ffix.buf), (Ic, &p.bc_table), (Oa, &ap.source.buf)], &[], &[], n))?;
        if let Some(gd) = &gas {
            // the expanding gas's terms: the dilatation the liquid makes room for, and the gas's response to the correction's pressure change, implicitly
            let io = [(Ia, &gd.gst.buf), (Ib, &gd.dia.buf), (Ic, &ctl.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)];
            push(&mut before, eop(&dev, "k_eu_gasp", &[Vol], &io, &[], &[], n))?;
        }
        if !has_outlet {
            match &gas {
                // no boundary holds the pressure: with expanding gas its level matters, and the cell highest against gravity holds it at 0 (the host's `held`)
                Some(gd) => push(&mut before, eop(&dev, "k_eu_gpin", &[], &[(Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[gd.held as u32], 1))?,
                // its level is held in cell 0 where it is (the pinned value is the pressure before the solve, which `before` runs ahead of)
                None => push(&mut before, eop(&dev, "k_pin", &[], &[(Ia, &p.cells.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[0], 1))?,
            }
        }
        let mut before_first = snapshot.clone();
        before_first.extend(&before);
        // the step's first corrector begins with the population balance's sources, when the case has them: after the transport, before the
        // velocities are kept as the old ones and the phase pair's terms are made (the host's `population_step` is there)
        // and, with expanding gas (work package E9), the gas's update ahead of them: the host's order is the transport, the gas, the classes' renormalisation,
        // the population balance's sources
        let src_plan = pop.as_ref().and_then(|pd| pd.src.as_ref()).map(|src| src.plan.clone());
        let before_first_src = if gas.is_some() || src_plan.is_some() {
            let mut plan = Plan::new();
            if let Some(gd) = &gas {
                plan.extend(&gd.update);
            }
            if let Some(sp) = &src_plan {
                plan.extend(sp);
            }
            plan.extend(&before_first);
            Some(plan)
        } else {
            None
        };

        let mut after = Plan::new();
        push(
            &mut after,
            eop(
                &dev,
                "k_eu_flux",
                &[Own, Nbr, Wt],
                &[(Ia, &p.cells.buf), (Ib, &star_c.buf), (Ic, &star_d.buf), (Id, &d4.buf), (Ie, &alpha.buf), (Ig, &coef.buf), (Oa, &phi_c.buf), (Ob, &phi_d.buf), (Oc, &flux.buf)],
                &[],
                &[],
                ni,
            ),
        )?;
        if has_outlet {
            push(
                &mut after,
                eop(
                    &dev,
                    "k_eu_fout",
                    &[Own],
                    &[
                        (Ia, &p.cells.buf),
                        (Ib, &p.boundary.buf),
                        (Ic, &star_c.buf),
                        (Id, &star_d.buf),
                        (Ie, &d4.buf),
                        (Ig, &coef.buf),
                        (Ih, &afb.buf),
                        (Ik, &bpar.buf),
                        (Oa, &phi_c.buf),
                        (Ob, &phi_d.buf),
                        (Oc, &flux.buf),
                    ],
                    &[],
                    &[],
                    nb,
                ),
            )?;
        }
        push(
            &mut after,
            eop(
                &dev,
                "k_eu_pbnd",
                &[Own, Sf],
                &[
                    (Ia, &p.cells.buf),
                    (Ib, &ffix.buf),
                    (Ic, &d4.buf),
                    (Id, &hbya6.buf),
                    (Ie, &old6.buf),
                    (Ig, &alpha.buf),
                    (Ih, &carried.buf),
                    (Ii, &coef.buf),
                    (Ik, &bpar.buf),
                    (Oa, &p.boundary.buf),
                ],
                &[],
                &[],
                nb,
            ),
        )?;
        let differences = [(Ia, &p.cells.buf), (Ib, &p.boundary.buf), (Ic, &p.bc_table), (Id, &carried.buf), (Oa, &net3.buf)];
        push(&mut after, eop(&dev, "k_eu_net", &[Own, Nbr, Cst, Cfc, Fpat, Sf, Dlt], &differences, &[], &[], n))?;
        push(
            &mut after,
            eop(
                &dev,
                "k_eu_ucorr",
                &[],
                &[
                    (Ia, &hbya6.buf),
                    (Ib, &d4.buf),
                    (Ic, &net3.buf),
                    (Id, &p.cells.buf),
                    (Oa, &uc[0].cells.buf),
                    (Ob, &uc[1].cells.buf),
                    (Oc, &uc[2].cells.buf),
                    (Od, &ud[0].cells.buf),
                    (Oe, &ud[1].cells.buf),
                    (Og, &ud[2].cells.buf),
                    (Oh, &bad.buf),
                ],
                &[],
                &[],
                n,
            ),
        )?;
        for i in 0..3 {
            dev.update_boundary(&mut after, &uc[i], None)?;
            dev.update_boundary(&mut after, &ud[i], None)?;
        }
        // the statistics of the end of the step: the Courant number of the step (the dt of the control block), the same at a step of 1 s (what the
        // time-step control needs: the CPU's `courant(1.0)`), the mass imbalance of the cells and the non-finite flag
        let cstat = eop(
            &dev,
            "k_eu_cstat",
            &[Own, Cst, Cfc, Fpat, Vol],
            &[(Ia, &phi_c.buf), (Ib, &phi_d.buf), (Ic, &p.bc_table), (Id, &flux.buf), (Ig, &ctl.buf), (Oa, &co.buf), (Ob, &cont.buf), (Oc, &co1.buf)],
            &[],
            &[],
            n,
        )?;
        let mut stats = Plan::new();
        stats.push(Step::Dispatch(cstat.clone()));
        for (src, slot) in [(&co, CTL_COURANT), (&cont, CTL_CONTINUITY), (&bad, CTL_BAD), (&co1, CTL_COURANT1)] {
            push(&mut stats, eop(&dev, "k_red_max", &[], &[(Ia, &src.buf), (Oa, &part.buf)], &[], &[], n))?;
            push(&mut stats, eop(&dev, "k_red_maxfin", &[], &[(Ia, &part.buf), (Oa, &ctl.buf)], &[], &[slot as u32, groups as u32], 256))?;
        }
        let mut after_last = after.clone();
        after_last.extend(&stats);
        // the same for a state that no step has just ended in (loaded, or after one correction): the Courant number of the fluxes at a step of 1 s
        // alone, into its slot of the control block
        let mut courant = Plan::new();
        courant.push(Step::Dispatch(cstat));
        push(&mut courant, eop(&dev, "k_red_max", &[], &[(Ia, &co1.buf), (Oa, &part.buf)], &[], &[], n))?;
        push(&mut courant, eop(&dev, "k_red_maxfin", &[], &[(Ia, &part.buf), (Oa, &ctl.buf)], &[], &[CTL_COURANT1 as u32, groups as u32], 256))?;

        let inner = Inner {
            u6,
            old6,
            ub6,
            pair8,
            f6,
            e2,
            h6,
            hbya6,
            d4,
            net3,
            up,
            lo,
            star_c,
            star_d,
            gam,
            phat,
            gface,
            clipc,
            afb,
            ffix,
            level,
            bpar,
            bsum,
            bacc,
            ctl,
            ctl_stage,
            wall4,
            nub,
            dcell,
            dcf,
            ap,
            decide,
            finish,
            before,
            before_first,
            before_first_src,
            after,
            after_last,
            stats,
            volumes,
            courant,
            has_inlet,
            has_outlet,
            has_degassing,
            dispersion,
            sub_ops: Vec::new(),
            sub_scalars,
            pop,
            heat,
            gas,
            alpha_old,
            dummy,
        };
        Ok(GpuTwoFluid {
            dev,
            options,
            settings: s.settings.clone(),
            uc,
            ud,
            p,
            alpha,
            phi_c,
            phi_d,
            flux,
            gc,
            gd,
            turb,
            pressure_fallback: None,
            profile: false,
            ledger: s.ledger,
            last: s.last,
            time: s.time,
            projected: s.projected,
            key: key_of(s),
            nsub_last: 0,
            pair_ready: false,
            report: PressureReport::default(),
            times: EulerianTimes::default(),
            heat_info: None,
            expected: Vec::new(),
            speed_hint: s.speed_hint,
            h_min: s.h_min,
            first_step: s.first_step(),
            thick_from: s.thick_rule().1,
            courant1: Mutex::new(None),
            w: inner,
        })
    }

    // ---- state ------------------------------------------------------------------------------------------------------------------------

    /// Write the state of `s` to the device: the fractions, the velocities with their boundary values and conditions, the pressure
    /// (its cell and boundary values), the fluxes, the turbulence model's fields and wall state, the time, the ledger and the `projected`
    /// flag. `s` must be the case the device was made from or one with the same mesh, patches, pair, gravity and turbulence model.
    pub fn load(&mut self, s: &TwoFluid) -> Result<(), String> {
        Self::check(s)?;
        if s.m.n_cells() != self.dev.n_cells() || s.m.mesh.n_faces() != self.dev.n_faces() {
            return Err("the case has another mesh than the device".into());
        }
        // the population balance's classes are built into the device: another number of classes or other diameters need a new solver
        match (self.w.pop.as_ref(), s.pop.as_ref()) {
            (Some(pd), Some(pop)) => pd.check(pop)?,
            (None, None) => {}
            (Some(_), None) => return Err("the device has a population balance of the dispersed phase and the case has none".into()),
            (None, Some(_)) => return Err("the case has a population balance of the dispersed phase and the device has none".into()),
        }
        if key_of(s) != self.key {
            return Err("the case differs from the one the device was made from in a setting that is built into the device's plans (the phase pair, gravity, the patches): make a new GpuTwoFluid".into());
        }
        self.settings = s.settings.clone();
        self.speed_hint = s.speed_hint;
        self.h_min = s.h_min;
        self.first_step = s.first_step();
        self.thick_from = s.thick_rule().1;
        self.forget_courant();
        self.alpha.upload(&s.alpha)?;
        if self.w.heat.is_some() || self.w.gas.is_some() {
            // a state between steps has no other dispersed fraction before the transport (the host's `heat_step` and `gas_update` take `alpha_old` as an argument)
            self.w.alpha_old.upload(&s.alpha)?;
        }
        for i in 0..3 {
            self.uc[i].load(&s.uc[i])?;
            self.ud[i].load(&s.ud[i])?;
        }
        self.p.cells.upload(&s.p.cells)?;
        self.p.boundary.upload(&s.p.boundary)?;
        self.phi_c.upload(&s.phi_c)?;
        self.phi_d.upload(&s.phi_d)?;
        self.flux.upload(&s.flux)?;
        self.gc.upload(&s.gc)?;
        self.gd.upload(&s.gd)?;
        self.w.level.upload(&s.level)?;
        match (self.turb.as_mut(), s.turbulence.as_ref()) {
            (Some(tb), Some(t)) => tb.load_turbulence(&self.dev, t)?,
            (None, None) => {}
            _ => return Err("the case has a turbulence model and the device does not (or the other way round)".into()),
        }
        if let Some(pd) = &self.w.pop {
            pd.load(s)?;
        }
        // the temperatures and the heat of the last step, the thermal conditions of the patches
        match (self.w.heat.as_ref(), s.heat.as_ref()) {
            (Some(hd), Some(_)) => hd.load(s)?,
            (None, None) => {}
            (Some(_), None) => return Err("the device has heat transfer between the phases and the case has none".into()),
            (None, Some(_)) => return Err("the case has heat transfer between the phases and the device has none".into()),
        }
        // the expanding gas: its state, the density and the flags (the cells' diameters), and the ledger of its mass
        match (self.w.gas.as_mut(), s.gas.as_ref()) {
            (Some(gd), Some(_)) => gd.load(s, self.w.pop.is_some())?,
            (None, None) => {}
            (Some(_), None) => return Err("the device has expanding gas and the case has none".into()),
            (None, Some(_)) => return Err("the case has expanding gas and the device has none".into()),
        }
        self.heat_info = None;
        self.time = s.time;
        self.ledger = s.ledger;
        self.last = s.last;
        self.projected = s.projected;
        self.nsub_last = s.last.substeps;
        self.pair_ready = false;
        self.pressure_fallback = None;
        self.report = PressureReport::default();
        self.expected.clear();
        Ok(())
    }

    /// Copy the device's state into `s` (the inverse of [`GpuTwoFluid::load`]), so that the host can go on from here
    /// (`TwoFluid::step`), write a checkpoint or read the fields. The drag force and the bubble-induced viscosity are those of the
    /// last corrector (formed here from the velocities it was made from); the turbulence model's fields (k, ω, the eddy viscosity and the
    /// wall state) are the last update's.
    pub fn to_host(&self, s: &mut TwoFluid) -> Result<(), String> {
        let n = self.dev.n_cells();
        s.alpha = self.alpha.download()?;
        for i in 0..3 {
            self.uc[i].to_host(&mut s.uc[i])?;
            self.ud[i].to_host(&mut s.ud[i])?;
        }
        s.p.cells = self.p.cells.download()?;
        s.p.boundary = self.p.boundary.download()?;
        s.phi_c = self.phi_c.download()?;
        s.phi_d = self.phi_d.download()?;
        s.flux = self.flux.download()?;
        s.gc = self.gc.download()?;
        s.gd = self.gd.download()?;
        s.level = self.w.level.download()?;
        // the turbulence: k, ω and the eddy viscosity (with the wall state), as of the last step's update
        let ni = s.m.n_internal();
        if let (Some(tb), Some(t)) = (self.turb.as_ref(), s.turbulence.as_mut()) {
            tb.to_host_turbulence(t, ni)?;
        }
        // the population balance: the classes and the Sauter mean diameters (what the Sauter diameter and interfacial area fields of the host read)
        if let Some(pd) = &self.w.pop {
            pd.to_host(s)?;
        }
        // the temperatures of the two phases and the heat of the last step
        if let Some(hd) = &self.w.heat {
            hd.to_host(s)?;
        }
        // the expanding gas: the density, the mass, the dilatation, the compressibility and the pressure of the density, with the ledger of its mass
        if let Some(gd) = &self.w.gas {
            gd.to_host(s)?;
        }
        s.time = self.time;
        s.ledger = self.ledger;
        s.last = self.last;
        s.projected = self.projected;
        if self.pair_ready {
            let pair = self.w.pair8.download()?;
            let u6 = self.w.u6.download()?;
            for c in 0..n {
                let k = pair[7 * n + c] * s.alpha[c];
                s.drag[c] = [(u6[c] - u6[3 * n + c]) * k, (u6[n + c] - u6[4 * n + c]) * k, (u6[2 * n + c] - u6[5 * n + c]) * k];
                s.nu_bit[c] = pair[6 * n + c];
            }
        }
        Ok(())
    }

    // ---- running ----------------------------------------------------------------------------------------------------------------------

    fn set_dt(&self, dt: f64) {
        self.dev.ctx.write(&self.w.ctl.buf, (CTL_DT * self.dev.prec.bytes()) as u64, &pack(self.dev.prec, &[dt]));
    }

    /// The Courant number of the face fluxes is not known any more (the fluxes changed without a step that read it back).
    fn forget_courant(&self) {
        *self.courant1.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }

    /// The Courant number of the current face fluxes at a step of 1 s (`TwoFluid::courant(1.0)`): after a step the one its read-back of the
    /// control block brought, else (a loaded state) one submission and read-back of its own, kept until the fluxes change.
    fn courant_unit(&self) -> Result<f64, String> {
        let mut known = self.courant1.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(c) = *known {
            return Ok(c);
        }
        let ctl = self.dev.ctx.guarded(|| self.run_read_control(&self.w.courant))?;
        let c = *ctl.get(CTL_COURANT1).ok_or("the control block of the Courant number did not come back")?;
        *known = Some(c);
        Ok(c)
    }

    /// The Courant number of the current face fluxes at a time step of `dt` s (`TwoFluid::courant`): the largest over the cells of half the
    /// larger of the two phases' volume fluxes added up over the cell's faces (the empty patches' left out) times `dt` over the cell's volume.
    /// Free after a step; the first call on a loaded state costs one submission with a read-back.
    pub fn courant(&self, dt: f64) -> Result<f64, String> {
        Ok(self.courant_unit()? * dt)
    }

    /// The largest time step at the Courant number of the settings, from the flow, or before it moves from the speed it will reach (terminal
    /// slip, inlets), and no longer than all the time before it: `TwoFluid::max_dt` on the device. The Courant number is the one the last step
    /// read back with its control block, so the time-step control costs no read-back of its own between steps. A thick phase takes shorter
    /// steps here than on the host ([`GpuTwoFluid::step`]).
    pub fn max_dt(&self) -> Result<f64, String> {
        let c = self.courant_unit()?;
        let hint = self.speed_hint / self.h_min.max(1e-300);
        let before = if self.time > 0.0 { self.time } else { self.first_step };
        let dt = (self.settings.courant / c.max(hint).max(1e-300)).min(before);
        Ok(self.friction_dt(dt)?.unwrap_or(dt))
    }

    /// Where a step of `dt` s leaves out too much of the friction inside a thick phase, the longest step that does not. The host finishes the
    /// friction of such a step at its end (`eulerian::friction`), which the device does not have. Waits for the device only when a phase would
    /// be thick if there were enough of it.
    fn friction_dt(&self, dt: f64) -> Result<Option<f64>, String> {
        let pair = &self.settings.pair;
        let thick = |volumes| thick_phases(pair, dt, self.thick_from, volumes);
        if thick((1.0, 1.0)) == [false; 2] {
            return Ok(None);
        }
        let [c, d] = thick(self.volumes()?);
        let nu = f64::max(if c { pair.mu_c / pair.rho_c } else { 0.0 }, if d { pair.mu_d / pair.rho_d } else { 0.0 });
        // a hair under the limit, which itself counts as thin
        Ok((c || d).then(|| 0.999 * self.thick_from / nu))
    }

    /// Run `plan` with the control block copied to the staging buffer, wait, read it: one submission.
    fn run_read_control(&self, plan: &Plan) -> Result<Vec<f64>, String> {
        let ctx = &self.dev.ctx;
        let ctl = &self.w.ctl;
        let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("two-fluid control") });
        self.dev.encode(&mut enc, &plan.steps);
        enc.copy_buffer_to_buffer(&ctl.buf, 0, &self.w.ctl_stage, 0, ctl.bytes());
        ctx.submit(enc);
        let bytes = read_staging(ctx, &self.w.ctl_stage, ctl.bytes() as usize)?;
        Ok(unpack(ctl.prec, &bytes))
    }

    /// The ops of sub-steps up to `n` (every sub-step's ops have their own index): the face fluxes (the inner faces', the boundary faces' when
    /// the case has an inlet, an outlet or a degassing patch: they also book the ledger), with a population balance the advection of the size
    /// classes (their donors' shares and the advection, which read the fractions as the sub-step begins), the update of the cells and the
    /// renormalisation of the classes to the new fractions.
    fn ensure_sub_ops(&mut self, n: usize) -> Result<(), String> {
        let (nc, ni, nb) = (self.dev.n_cells(), self.dev.n_internal(), self.dev.n_boundary());
        let open = self.w.has_inlet || self.w.has_outlet || self.w.has_degassing;
        while self.w.sub_ops.len() < n {
            let k = self.w.sub_ops.len() as u32;
            let w = &self.w;
            let mut flux = vec![eop(
                &self.dev,
                "k_eu_aface",
                &[Own, Nbr],
                &[
                    (Ia, &self.alpha.buf),
                    (Ib, &self.flux.buf),
                    (Ic, &self.phi_c.buf),
                    (Id, &self.phi_d.buf),
                    (Ig, &w.ctl.buf),
                    (Ih, &w.dcf.buf),
                    (Oa, &w.gface.buf),
                    (Ob, &self.gd.buf),
                ],
                &w.sub_scalars,
                &[k, u32::from(w.dispersion)],
                ni,
            )?];
            if open {
                flux.push(eop(
                    &self.dev,
                    "k_eu_abnd",
                    &[Own],
                    &[
                        (Ia, &self.alpha.buf),
                        (Ib, &self.flux.buf),
                        (Ic, &self.phi_c.buf),
                        (Id, &self.phi_d.buf),
                        (Ig, &w.ctl.buf),
                        (Ik, &w.bpar.buf),
                        (Oa, &w.gface.buf),
                        (Ob, &self.gd.buf),
                        (Oc, &self.gc.buf),
                        (Od, &w.bacc.buf),
                    ],
                    &w.sub_scalars,
                    &[k],
                    nb,
                )?);
            }
            let update = eop(&self.dev, "k_eu_aupd", &[Own, Cst, Cfc, Vol], &[(Ia, &w.gface.buf), (Ig, &w.ctl.buf), (Oa, &self.alpha.buf), (Ob, &w.clipc.buf)], &[], &[k], nc)?;
            let (mut advect, mut renormalise) = (Vec::new(), Vec::new());
            if let Some(pd) = &w.pop {
                for ch in 0..pd.chunks() {
                    let ints = pd.ints(ch, k);
                    let share_io = [(Ia, &self.alpha.buf), (Ib, &pd.frac[ch].buf), (Ic, &pd.tab.buf), (Ig, &w.ctl.buf), (Oa, &pd.share.buf)];
                    advect.push(eop(&self.dev, "k_eu_popshare", &[], &share_io, &[], &ints, nc)?);
                    let adv_io = [(Ia, &w.gface.buf), (Ib, &pd.share.buf), (Ic, &pd.tab.buf), (Ig, &w.ctl.buf), (Oa, &pd.frac[ch].buf), (Ob, &pd.total.buf)];
                    advect.push(eop(&self.dev, "k_eu_popadv", &[Own, Nbr, Cst, Cfc, Fpat, Vol], &adv_io, &[], &ints, nc)?);
                    let norm_io = [(Ia, &self.alpha.buf), (Ib, &pd.total.buf), (Ic, &pd.tab.buf), (Ig, &w.ctl.buf), (Oa, &pd.frac[ch].buf)];
                    renormalise.push(eop(&self.dev, "k_eu_renorm", &[], &norm_io, &[], &ints, nc)?);
                }
            }
            // the gas mass moves with the same fluxes (work package E9)
            let mut gas_ops = Vec::new();
            if let Some(gd) = &w.gas {
                let (td, tpar) = match &w.heat {
                    Some(hd) => (&hd.td.buf, &hd.tpar.buf),
                    None => (&w.dummy.buf, &w.dummy.buf),
                };
                let io = [(Ia, &w.gface.buf), (Ib, &gd.dia.buf), (Ic, td), (Ie, tpar), (Ig, &w.ctl.buf), (Ik, &w.bpar.buf), (Oa, &gd.gst.buf), (Ob, &gd.gacc.buf)];
                gas_ops.push(eop(&self.dev, "k_eu_gasadv", &[Own, Nbr, Cst, Cfc, Vol], &io, &[], &[k, u32::from(w.heat.is_some())], nc)?);
            }
            self.w.sub_ops.push(SubOps { flux, advect, gas: gas_ops, update, renormalise });
        }
        Ok(())
    }

    /// `plan` followed by the ops of the sub-steps `from..to` of the transport, its finish and, with a population balance, the Sauter mean
    /// diameters of the end of it.
    fn transport_plan(&self, mut plan: Plan, from: usize, to: usize) -> Plan {
        for sub in &self.w.sub_ops[from..to] {
            sub.push_to(&mut plan);
        }
        plan.extend(&self.w.finish);
        if let Some(pd) = &self.w.pop {
            plan.extend(&pd.d32);
        }
        plan
    }

    /// Add what crossed the boundaries and what clipping took in the step's sub-steps (the control block of the transport's last submission) to the
    /// ledger.
    fn book_transport(&mut self, ctl: &[f64]) {
        let l = &mut self.ledger;
        l.clipped += ctl[CTL_CLIPPED];
        if self.w.has_inlet || self.w.has_outlet || self.w.has_degassing {
            // what crossed the boundaries in this step's sub-steps, summed on the device over the faces (the last submission's block is the whole step's)
            l.dispersed_in += ctl[CTL_LEDGER];
            l.dispersed_out += ctl[CTL_LEDGER + 1];
            l.continuous_in += ctl[CTL_LEDGER + 2];
            l.continuous_out += ctl[CTL_LEDGER + 3];
            l.level_in += ctl[CTL_LEDGER + 4];
            l.level_out += ctl[CTL_LEDGER + 5];
        }
        // the gas mass at the start (the first transport made it) and what crossed the boundaries in this step's sub-steps
        if let Some(gd) = self.w.gas.as_mut() {
            if gd.due {
                gd.mass0 = ctl[CTL_GAS_START];
                gd.started = true;
                gd.due = false;
            }
            gd.mass_in += ctl[CTL_GAS];
            gd.mass_out += ctl[CTL_GAS + 1];
        }
    }

    /// The first plan of a transport: the start of the expanding gas when it is due (the host's `init_gas`, after the first projection), then the count of
    /// sub-steps and the housekeeping of the step.
    fn decide_plan(&self) -> Plan {
        let mut head = Plan::new();
        if let Some(gd) = self.w.gas.as_ref().filter(|g| g.due) {
            head.extend(&gd.init);
        }
        head.extend(&self.w.decide);
        head
    }

    /// Move the volume fractions over `dt` with the fluxes of the last step (`TwoFluid::transport`); returns the number of
    /// sub-steps. The device decides the count; the host encodes last step's plus one and asks for more when that is too few. With a
    /// population balance the size classes move with them, and the Sauter mean diameters of the cells are made again at the end (what the
    /// host's `population_step` does after its transport when break-up and coalescence are off).
    #[doc(hidden)]
    pub fn transport(&mut self, dt: f64) -> Result<usize, String> {
        if self.profile && self.w.pop.is_some() {
            return self.transport_timed(dt);
        }
        self.set_dt(dt);
        let guess = (self.nsub_last + 1).clamp(1, MAX_SUBSTEPS);
        self.ensure_sub_ops(guess)?;
        let plan = self.transport_plan(self.decide_plan(), 0, guess);
        let mut ctl = self.run_read_control(&plan)?;
        let n = (ctl[CTL_N] as usize).clamp(1, MAX_SUBSTEPS);
        if n > guess {
            self.ensure_sub_ops(n)?;
            let more = self.transport_plan(Plan::new(), guess, n);
            ctl = self.run_read_control(&more)?;
        }
        self.nsub_last = n;
        self.book_transport(&ctl);
        Ok(n)
    }

    /// The transport of a profiled step with a population balance: the same operations as [`GpuTwoFluid::transport`], in submissions of their own
    /// per sub-step and group (the volume fraction's fluxes, the classes' advection, the update, the classes' renormalisation), so that the time of
    /// the classes' share can be told from the rest ([`EulerianTimes::population`]).
    fn transport_timed(&mut self, dt: f64) -> Result<usize, String> {
        self.set_dt(dt);
        let ctl = self.run_read_control(&self.decide_plan())?;
        let n = (ctl[CTL_N] as usize).clamp(1, MAX_SUBSTEPS);
        self.ensure_sub_ops(n)?;
        let run_timed = |ops: &[Op]| -> f64 {
            if ops.is_empty() {
                return 0.0;
            }
            let mut plan = Plan::new();
            for op in ops {
                plan.push(Step::Dispatch(op.clone()));
            }
            let t = Instant::now();
            self.dev.run(&plan);
            self.dev.wait();
            t.elapsed().as_secs_f64()
        };
        let mut classes = 0.0;
        for sub in &self.w.sub_ops[..n] {
            run_timed(&sub.flux);
            classes += run_timed(&sub.advect);
            run_timed(&sub.gas);
            run_timed(std::slice::from_ref(&sub.update));
            classes += run_timed(&sub.renormalise);
        }
        let finish = self.run_read_control(&self.w.finish)?;
        if let Some(pd) = &self.w.pop {
            let t = Instant::now();
            self.dev.run(&pd.d32);
            self.dev.wait();
            classes += t.elapsed().as_secs_f64();
        }
        self.times.population += classes;
        self.nsub_last = n;
        self.book_transport(&finish);
        Ok(n)
    }

    /// The population balance's break-up and coalescence over `dt` s from the current state (the host's `population_step`: the dissipation rate of
    /// the cells from the turbulence's k and eddy viscosity as they are, the sources of every cell, the Sauter mean diameters again), for the stage
    /// tests. A step runs the same plan ahead of its first corrector's assembly ([`GpuTwoFluid::step`]); without break-up and coalescence only the
    /// diameters are made again.
    #[doc(hidden)]
    pub fn population_sources(&mut self, dt: f64) -> Result<(), String> {
        self.population_sources_runs(dt, 1)
    }

    /// [`GpuTwoFluid::population_sources`] with the plan queued `runs` times after the one clearing of the flag that says the sources ran in this
    /// step (what the pressure ladder does to the first corrector's plan when a multigrid solve is refused after the assembly has run): the
    /// sources must take effect once, whatever `runs` is. For the tests.
    #[doc(hidden)]
    pub fn population_sources_runs(&mut self, dt: f64, runs: usize) -> Result<(), String> {
        let pd = self.w.pop.as_ref().ok_or("the solver has no population balance")?;
        let mut plan = Plan::new();
        match &pd.src {
            Some(src) => {
                plan.push(Step::Clear(src.done.buf.clone()));
                for _ in 0..runs {
                    plan.extend(&src.plan);
                }
            }
            None => plan.extend(&pd.d32),
        }
        self.set_dt(dt);
        self.dev.exec(|p| {
            p.extend(&plan);
            Ok(())
        })
    }

    /// The expanding gas's start from the current state (the host's `init_gas`: the density of every cell from the hydrostatic pressure, the mass alpha rho, the
    /// gas mass at the start), for the stage tests; a step does it at the head of its first transport, after the first projection. Does nothing when the gas
    /// has started.
    #[doc(hidden)]
    pub fn init_gas(&mut self) -> Result<(), String> {
        let gd = self.w.gas.as_ref().ok_or("the solver has no expanding gas")?;
        if gd.started {
            return Ok(());
        }
        let plan = gd.init.clone();
        let ctx = self.dev.ctx.clone();
        let ctl = ctx.guarded(|| self.run_read_control(&plan))?;
        let gd = self.w.gas.as_mut().ok_or("the solver has no expanding gas")?;
        gd.mass0 = ctl[CTL_GAS_START];
        gd.started = true;
        gd.due = false;
        Ok(())
    }

    /// The expanding gas's update over `dt` s from the current state (the host's `gas_update` with the dispersed fraction before the transport that the transport's
    /// first command kept, or that `load` and [`GpuTwoFluid::set_alpha_old`] set, and with a population balance the classes' renormalisation and the diameters
    /// again): the density of every cell from the present pressure and temperature, the volume fraction from the mass, the dilatation and the compressibility.
    /// A step runs the same plan ahead of its first corrector's assembly (after the heat stage's start when there is heat); for the stage tests.
    #[doc(hidden)]
    pub fn gas_update(&mut self, dt: f64) -> Result<(), String> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(format!("the time step must be a positive number, not {dt}"));
        }
        let plan = self.w.gas.as_ref().ok_or("the solver has no expanding gas")?.update.clone();
        self.set_dt(dt);
        self.dev.exec(|p| {
            p.extend(&plan);
            Ok(())
        })
    }

    /// The gas mass carried over `h` s with the dispersed volume fluxes `g` (one number per face, as `TwoFluid::transport`'s sub-step makes them; the boundary
    /// faces' as the host's `gas_advect` takes them) from the current state: the host's `thermo::gas_advect`, one sub-step. Returns what crossed the boundary
    /// faces, the mass that came in and the mass that went out, kg. For the stage tests; the state's fluxes of the transport (`gface`) are overwritten.
    #[doc(hidden)]
    pub fn gas_advect_stage(&mut self, g: &[f64], h: f64) -> Result<(f64, f64), String> {
        let gd = self.w.gas.as_ref().ok_or("the solver has no expanding gas")?;
        if g.len() != self.dev.n_faces() {
            return Err(format!("{} face fluxes for a mesh of {} faces", g.len(), self.dev.n_faces()));
        }
        let acc = gd.gacc.clone();
        self.ensure_sub_ops(1)?;
        self.w.gface.upload(g)?;
        // one sub-step of h s in the control block
        let prec = self.dev.prec;
        self.dev.ctx.write(&self.w.ctl.buf, (CTL_N * prec.bytes()) as u64, &pack(prec, &[1.0, h]));
        let mut plan = Plan::new();
        plan.push(Step::Clear(acc.buf.clone()));
        for op in &self.w.sub_ops[0].gas {
            plan.push(Step::Dispatch(op.clone()));
        }
        let nb = self.dev.n_boundary();
        push(&mut plan, eop(&self.dev, "k_eu_bsum", &[], &[(Ia, &acc.buf), (Oa, &self.w.ctl.buf)], &[], &[nb as u32, 2, CTL_GAS as u32], 256))?;
        let ctx = self.dev.ctx.clone();
        let ctl = ctx.guarded(|| self.run_read_control(&plan))?;
        Ok((ctl[CTL_GAS], ctl[CTL_GAS + 1]))
    }

    /// The gas mass in the domain, kg (the host's `gas_mass`, from the device's mass: `None` without expanding gas) and how far it is from the start plus what the
    /// boundaries carried (`gas_mass_imbalance`): round-off.
    pub fn gas_mass(&self) -> Result<Option<f64>, String> {
        let Some(gd) = &self.w.gas else { return Ok(None) };
        let n = self.dev.n_cells();
        let st = gd.gst.download()?;
        Ok(Some(st[..n].iter().zip(&gd.vol).map(|(m, v)| m * v).sum()))
    }

    /// See [`GpuTwoFluid::gas_mass`]: the gas mass less the start's and what crossed the boundaries since, kg.
    pub fn gas_mass_imbalance(&self) -> Result<Option<f64>, String> {
        let (Some(gd), Some(mass)) = (&self.w.gas, self.gas_mass()?) else { return Ok(None) };
        Ok(Some(mass - (gd.mass0 + gd.mass_in - gd.mass_out)))
    }

    /// The heat transfer between the phases over `dt` s from the current state (the host's `heat_step`, with the dispersed fraction before the transport
    /// that the transport's first command kept, or that `load` and [`GpuTwoFluid::set_alpha_old`] set): the population balance's sources first when the
    /// case has them (the Sauter mean diameters the Nusselt number reads are the ones after them: the host's order), then the matrices of the two phases,
    /// their two solves side by side and the exchange between the phases, in one submission and one read-back when the first block of iterations is
    /// enough. A step runs the same stage between the transport and its first corrector ([`GpuTwoFluid::step`]); for the stage tests.
    #[doc(hidden)]
    pub fn heat(&mut self, dt: f64) -> Result<(), String> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(format!("the time step must be a positive number, not {dt}"));
        }
        let ctx = self.dev.ctx.clone();
        self.set_dt(dt);
        ctx.guarded(|| self.heat_stage())
    }

    /// The dispersed fraction before the transport as the heat stage takes it, for the stage tests that run it without a transport before it (`load`
    /// sets it to the loaded fraction, the transport to the one it started from).
    #[doc(hidden)]
    pub fn set_alpha_old(&self, alpha_old: &[f64]) -> Result<(), String> {
        if self.w.heat.is_none() && self.w.gas.is_none() {
            return Err("the solver has neither heat transfer nor expanding gas".into());
        }
        self.w.alpha_old.upload(alpha_old)
    }

    /// What the two heat solves of the last step did (the continuous and the dispersed phase's: iterations, residuals), `None` before the first or without heat.
    pub fn heat_solves(&self) -> Option<[SolveInfo; 2]> {
        self.heat_info
    }

    /// The heat stage of a step (`dt` is in the control block): the population balance's sources, the assembly of the two matrices in the first
    /// submission of the solves, the solves (BiCGStab: the matrices are not symmetric, the host's `solve` takes the conjugate gradients only when they
    /// are, and the two agree to the solves' tolerance) and the exchange after them. A profiled step runs the sources in a submission of their own.
    fn heat_stage(&mut self) -> Result<(), String> {
        let mut before = Plan::new();
        // the expanding gas's update comes first (the host's order: the transport, the gas, the classes' renormalisation, the population balance's sources, the
        // heat): the heat's coefficients take the gas density and the diameters it leaves
        if let Some(gd) = &self.w.gas {
            if self.profile {
                let t = Instant::now();
                self.dev.run(&gd.update);
                self.dev.wait();
                self.times.gas += t.elapsed().as_secs_f64();
            } else {
                before.extend(&gd.update);
            }
        }
        if let Some(src) = self.w.pop.as_ref().and_then(|pd| pd.src.as_ref()) {
            // the sources have not run in this step (the transport's first command cleared the flag, and a stage test starts from a state that no step ended in)
            let mut sources = Plan::new();
            sources.push(Step::Clear(src.done.buf.clone()));
            sources.extend(&src.plan);
            if self.profile {
                let t = Instant::now();
                self.dev.run(&sources);
                self.dev.wait();
                self.times.population += t.elapsed().as_secs_f64();
            } else {
                before.extend(&sources);
            }
        }
        let started_solves = Instant::now();
        let hd = self.w.heat.as_ref().ok_or("the solver has no heat transfer")?;
        before.extend(&hd.before);
        let c = heat_controls(self.dev.prec);
        let jobs = [SolveJob { a: &hd.a[0], x: &hd.xc, method: DeviceMethod::BiCgStab, c }, SolveJob { a: &hd.a[1], x: &hd.xd, method: DeviceMethod::BiCgStab, c }];
        let around = SolveAround { before: Some(&before), after: Some(&hd.after), read: &[] };
        let (infos, _) = self.dev.solve_with(&jobs, &around)?;
        self.heat_info = Some([infos[0], infos[1]]);
        if self.profile {
            self.times.heat = started_solves.elapsed().as_secs_f64();
        }
        Ok(())
    }

    /// The stopping rule of the pressure solves: the options' or the precision's default.
    fn pressure_rule(&self) -> Controls {
        self.options.pressure_controls.unwrap_or_else(|| Self::default_pressure_controls(self.dev.prec))
    }

    /// The numbers of the structures the multigrid hierarchies in the workspace were made from now (the 64-bit cycle's, then the 32-bit
    /// cycle's of the mixed-precision solve): they change when the structure is built again.
    fn amg_structures(&self) -> [Option<u64>; 2] {
        self.dev.work.as_ref().map_or([None, None], |w| [w.damg_structure(), w.mixed_structure()])
    }

    /// The pressure solve of one corrector down the ladder of methods: the options' choice, Jacobi-preconditioned CG, BiCGStab. A method that
    /// is refused (an `Err` before the first iteration: the multigrid hierarchy does not suit the matrix or does not fit the device) gives
    /// way for the rest of the run ([`GpuTwoFluid::pressure_fallback`]); one that ends without meeting the stopping rule gives way for this
    /// solve only, and the next goes on from the pressure the last one left (the matrix is assembled by then, so the work done counts).
    /// `before` (the assembly) runs in the first submission and `after` (the correction) in the submission of the last block of iterations of
    /// every rung (it gives the same result run again: see [`SolveAround`]); the returned numbers are the solve's whole: the iterations of every
    /// rung, the first rung's initial residual and the last one's final residual. Counts what happened in [`GpuTwoFluid::pressure_report`].
    fn pressure_ladder(&mut self, before: Option<&Plan>, after: Option<&Plan>, with_read: bool) -> Result<(SolveInfo, Vec<Vec<f64>>), String> {
        let rule = self.pressure_rule();
        let structures = self.amg_structures();
        let rungs = |first: DeviceMethod| {
            let mut v = vec![first];
            for m in [DeviceMethod::Pcg, DeviceMethod::BiCgStab] {
                if !v.contains(&m) {
                    v.push(m);
                }
            }
            v
        };
        let mut ladder = rungs(if self.pressure_fallback.is_some() { DeviceMethod::Pcg } else { self.options.pressure });
        let read: Vec<(&GpuArray, &wgpu::Buffer)> = if with_read { vec![(&self.w.ctl, &self.w.ctl_stage)] } else { Vec::new() };
        let mut assembled = before.is_none();
        let mut rung = 0;
        let mut fallbacks = 0;
        let mut total = SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: false };
        let mut started = false;
        let (total, reads, ended) = loop {
            let method = ladder[rung];
            let mut c = rule;
            if let (0, Some(budget)) = (rung, self.options.first_choice_iterations) {
                c.max_iter = c.max_iter.min(budget);
            }
            let around = SolveAround { before: if assembled { None } else { before }, after, read: &read };
            let job = SolveJob { a: &self.w.ap, x: &self.p.cells, method, c };
            match self.dev.solve_with(&[job], &around) {
                Ok((mut infos, reads)) => {
                    let info = infos.remove(0);
                    if !started {
                        total.initial_residual = info.initial_residual;
                        started = true;
                    }
                    total.iterations += info.iterations;
                    total.final_residual = info.final_residual;
                    total.converged = info.converged;
                    assembled = true;
                    // a solve that stopped within a factor of ten of what it was asked for (out of iterations just short of its rule) is nearly
                    // converged: another method started from there would cost a solve more for a pressure that is no better, so it is not tried
                    let target = rule.tolerance.max(rule.rel_tol * total.initial_residual);
                    if info.converged || info.final_residual <= LADDER_GRACE * target || rung + 1 == ladder.len() {
                        break (total, reads, method);
                    }
                    rung += 1;
                    fallbacks += 1;
                }
                Err(e) if method.is_amg() => {
                    // refused before any iteration: the assembly may have run in its submission and the correction has not, so `before` runs again
                    // in the next attempt's (it makes the same matrix from the same state)
                    self.pressure_fallback = Some(e);
                    ladder = rungs(DeviceMethod::Pcg);
                    rung = 0;
                    fallbacks += 1;
                }
                Err(e) => return Err(e),
            }
        };
        if fallbacks > 0 {
            // the iterations of the last rung are not what the multigrid solve of the next corrector will need: no prediction for its first block
            self.dev.expect_iterations(&self.p.cells, 0);
        }
        let now = self.amg_structures();
        let r = &mut self.report;
        r.solves += 1;
        r.iterations += total.iterations;
        r.fallbacks += fallbacks;
        r.unconverged += usize::from(!total.converged);
        match ended {
            m if m.is_amg() => r.with_multigrid += 1,
            DeviceMethod::Pcg => r.with_cg += 1,
            _ => r.with_bicgstab += 1,
        }
        r.amg_builds += (0..2).filter(|&k| now[k].is_some() && now[k] != structures[k]).count();
        r.worst_residual = r.worst_residual.max(total.final_residual);
        Ok((total, reads))
    }

    /// The pressure solve of one corrector with the work around it: the assembly in its first submission and the correction (with the read-back
    /// of the control block when `with_read`) in its last. A profiled step ([`GpuTwoFluid::profile`]) runs the three one after the other and
    /// times them.
    fn solve_pressure(&mut self, before: &Plan, after: &Plan, with_read: bool) -> Result<(SolveInfo, Vec<Vec<f64>>), String> {
        if !self.profile {
            return self.pressure_ladder(Some(before), Some(after), with_read);
        }
        let t = Instant::now();
        self.dev.run(before);
        self.dev.wait();
        self.times.assembly += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let (info, _) = self.pressure_ladder(None, None, false)?;
        self.times.pressure_solve += t.elapsed().as_secs_f64();
        let t = Instant::now();
        let reads = if with_read {
            vec![self.run_read_control(after)?]
        } else {
            self.dev.run(after);
            self.dev.wait();
            Vec::new()
        };
        self.times.correction += t.elapsed().as_secs_f64();
        Ok((info, reads))
    }

    /// One pressure correction (`TwoFluid::correct`): `snapshot` makes the old velocities the current ones first, `last` reads back
    /// the control block with the statistics of the end of the step. `index` is the corrector's place in the step (`None` for a correction
    /// outside the steps' pattern): the solve's first block of iterations is sized by what the corrector of that place needed the step before.
    /// `sources` is the first corrector of a step: the expanding gas's update (work package E9) and the population balance's break-up and coalescence
    /// (work package E7) run ahead of its assembly, in its first submission, when the case has them (a profiled step runs them in a submission of their own
    /// and times them).
    fn corrector(&mut self, st: &mut StepStats, snapshot: bool, last: bool, index: Option<usize>, sources: bool) -> Result<Vec<f64>, String> {
        let mut before = if snapshot { self.w.before_first.clone() } else { self.w.before.clone() };
        if sources && snapshot {
            if self.profile {
                if let Some(gd) = &self.w.gas {
                    let t = Instant::now();
                    self.dev.run(&gd.update);
                    self.dev.wait();
                    self.times.gas += t.elapsed().as_secs_f64();
                }
                if let Some(src) = self.w.pop.as_ref().and_then(|pd| pd.src.as_ref()) {
                    let t = Instant::now();
                    self.dev.run(&src.plan);
                    self.dev.wait();
                    self.times.population += t.elapsed().as_secs_f64();
                }
            } else if let Some(plan) = &self.w.before_first_src {
                before = plan.clone();
            }
        }
        let after = if last { self.w.after_last.clone() } else { self.w.after.clone() };
        self.forget_courant();
        let guess = index.and_then(|k| self.expected.get(k).copied());
        if let Some(n) = guess {
            self.dev.expect_iterations(&self.p.cells, n);
        }
        let fallbacks = self.report.fallbacks;
        let (info, mut reads) = self.solve_pressure(&before, &after, last)?;
        if let Some(k) = index {
            // what a solve that went down the ladder needed says nothing about the first rung's count: that corrector goes without a prediction
            let n = if self.report.fallbacks == fallbacks { info.iterations } else { 0 };
            if self.expected.len() <= k {
                self.expected.resize(k + 1, 0);
            }
            self.expected[k] = n;
        }
        st.pressure_initial = info.initial_residual;
        st.pressure_final = info.final_residual;
        st.pressure_iterations = info.iterations;
        self.pair_ready = true;
        Ok(reads.pop().unwrap_or_default())
    }

    /// The assembly of one corrector alone (the momentum operators, the elimination, the pressure matrix with its source and pin),
    /// from the current state, without solving: for the stage tests.
    #[doc(hidden)]
    pub fn assemble(&mut self, dt: f64) -> Result<(), String> {
        self.set_dt(dt);
        self.forget_courant();
        let plan = self.w.before_first.clone();
        self.dev.exec(|p| {
            p.extend(&plan);
            Ok(())
        })?;
        self.pair_ready = true;
        Ok(())
    }

    /// One pressure correction from the current state with the current velocities as the old ones (`TwoFluid::correct` with
    /// `old = now`), for the stage tests.
    #[doc(hidden)]
    pub fn correct(&mut self, dt: f64) -> Result<StepStats, String> {
        self.set_dt(dt);
        let mut st = StepStats::default();
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| self.corrector(&mut st, true, false, None, false).map(|_| ()))?;
        Ok(st)
    }

    /// The turbulence of the continuous phase over `dt` s with the fluxes and velocities of the last correction (`TwoFluid::update_turbulence`):
    /// the k and ω equations, the floors and the eddy viscosity. The two linear solves run side by side in one submission (the matrices
    /// before them, the floors and the eddy viscosity after them), so the update costs one submission and one read-back when the first block
    /// of iterations is enough, which a laminar step does not have. The statistics of the end of the step (the Courant numbers, the
    /// continuity error, the non-finite flag) and the read-back of the control block ride on that read-back and cost nothing more.
    /// Returns the control block.
    fn turbulence_step(&mut self, dt: f64) -> Result<Vec<f64>, String> {
        let tb = self.turb.as_mut().ok_or("the solver has no turbulence model")?;
        tb.set_time(dt, TimeScheme::Euler);
        let (_, mut reads) = tb.step_around(&mut self.dev, Some(&self.w.stats), &[(&self.w.ctl, &self.w.ctl_stage)])?;
        Ok(reads.pop().unwrap_or_default())
    }

    /// The turbulence update of a step alone, from the current state (`TwoFluid::update_turbulence`), for the stage tests.
    #[doc(hidden)]
    pub fn update_turbulence(&mut self, dt: f64) -> Result<(), String> {
        self.set_dt(dt);
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| self.turbulence_step(dt).map(|_| ()))
    }

    /// One time step of `dt` s (`TwoFluid::step`). A step so long that it leaves out part of the friction in a thick phase is refused: the
    /// message says how long it may be ([`GpuTwoFluid::max_dt`] stays under it).
    pub fn step(&mut self, dt: f64) -> Result<StepStats, String> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(format!("the time step must be a positive number, not {dt}"));
        }
        if let Some(longest) = self.friction_dt(dt)? {
            return Err(format!(
                "a fluid in this case is so thick that a time step of {dt:.3e} s leaves out part of its friction on the GPU: take steps of at most {longest:.3e} s (max_dt does), or run the case on the CPU"
            ));
        }
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| self.step_inner(dt))
    }

    fn step_inner(&mut self, dt: f64) -> Result<StepStats, String> {
        let started = Instant::now();
        let mut st = StepStats::default();
        self.set_dt(dt);
        self.report = PressureReport::default();
        if self.profile {
            self.times = EulerianTimes::default();
        }
        if !self.projected {
            // the starting velocities' fluxes need not balance: one correction makes them so before the volume fractions move with them
            self.corrector(&mut st, true, false, None, false)?;
            self.projected = true;
            // the expanding gas starts from the hydrostatic pressure of that projection, at the head of the transport (the host's `init_gas`)
            if let Some(gd) = self.w.gas.as_mut() {
                gd.due = !gd.started;
            }
        }
        let t = Instant::now();
        st.substeps = self.transport(dt)?;
        if self.profile {
            // the population balance's share of it is timed inside
            self.times.transport = t.elapsed().as_secs_f64() - self.times.population;
        }
        // the heat between the phases (after the transport and, with expanding gas and a population balance, after their updates, which the heat stage runs ahead
        // of its own assembly: the host's order), then the correctors
        let heat_on = self.w.heat.is_some();
        if heat_on {
            self.heat_stage()?;
        }
        let correctors = self.settings.correctors.max(1);
        let turbulent = self.turb.is_some();
        let mut ctl = Vec::new();
        for k in 0..correctors {
            // with a turbulence model the statistics of the end of the step ride on its solves, after the last correction, not on the correction's; the
            // gas's update and the population balance's sources are in the first corrector's plan unless the heat stage has run them
            ctl = self.corrector(&mut st, k == 0, k + 1 == correctors && !turbulent, Some(k), k == 0 && !heat_on)?;
        }
        if turbulent {
            let t = Instant::now();
            ctl = self.turbulence_step(dt)?;
            if self.profile {
                self.times.turbulence = t.elapsed().as_secs_f64();
            }
        }
        self.time += dt;
        if ctl.len() < CTL_LEN {
            return Err("the control block of the step did not come back".into());
        }
        // the Courant number at a step of 1 s came in the same read-back: the time-step control of the next step needs no read of its own
        *self.courant1.lock().unwrap_or_else(|e| e.into_inner()) = Some(ctl[CTL_COURANT1]);
        st.courant = ctl[CTL_COURANT];
        st.alpha_min = ctl[CTL_MIN];
        st.alpha_max = ctl[CTL_MAX];
        st.continuity = ctl[CTL_CONTINUITY];
        if self.profile {
            self.times.step = started.elapsed().as_secs_f64();
        }
        if ctl[CTL_BAD] > 0.0 {
            return Err(format!("the Eulerian solution diverged in cell {}", self.first_bad_cell()?));
        }
        self.last = st;
        Ok(st)
    }

    /// What the pressure solves of the last step did: how many, their iterations, how often the ladder of methods was used, how often the
    /// multigrid structure was built on the host.
    pub fn pressure_report(&self) -> PressureReport {
        self.report
    }

    /// Wall time of the phases of the last step that ran with [`GpuTwoFluid::profile`] set (all zero before one).
    pub fn phase_times(&self) -> EulerianTimes {
        self.times
    }

    /// Volume of each phase in the domain, m^3 (dispersed, continuous): `TwoFluid::volumes` summed on the device (waits for the device).
    pub fn volumes(&self) -> Result<(f64, f64), String> {
        let ctl = self.run_read_control(&self.w.volumes)?;
        Ok((ctl[CTL_VOLUMES], ctl[CTL_VOLUMES + 1]))
    }

    /// The volume-averaged dispersed fraction (a bubble column's gas hold-up): `TwoFluid::holdup` on the device.
    pub fn holdup(&self) -> Result<f64, String> {
        let (d, c) = self.volumes()?;
        Ok(d / (d + c).max(1e-300))
    }

    /// How far each phase's volume is from what the start and the boundary fluxes say, m^3 (dispersed, continuous): round-off
    /// (`TwoFluid::imbalance`, with this solver's [`GpuTwoFluid::ledger`]).
    pub fn imbalance(&self) -> Result<(f64, f64), String> {
        let (d, c) = self.volumes()?;
        let l = &self.ledger;
        let d_expect = l.dispersed0 + l.dispersed_in - l.dispersed_out + l.clipped;
        let c_expect = l.continuous0 + l.continuous_in - l.continuous_out + l.level_in - l.level_out - l.clipped;
        Ok((d - d_expect, c - c_expect))
    }

    /// The first cell with a number that is not finite (the CPU's message names it).
    fn first_bad_cell(&self) -> Result<usize, String> {
        let p = self.p.cells.download()?;
        let u: Vec<Vec<f64>> = self.uc.iter().chain(self.ud.iter()).map(|f| f.cells.download()).collect::<Result<_, _>>()?;
        let sane = |c: usize| u.chunks(3).all(|u| crate::sane([0, 1, 2].map(|i| u[i][c])));
        Ok((0..p.len()).find(|&c| !(p[c].is_finite() && sane(c))).unwrap_or(0))
    }

    // ---- reading the internals (the tests) ------------------------------------------------------------------------------------------

    /// An internal array by name, read back (waits): `pair8` (B_d, B_c, c_vm,d, c_vm,c, nu_c, nu_d, nu_bit, K), `u6`, `ub6`, `old6`, `f6`,
    /// `e2`, `h6`, `hbya6`, `d4` (D_c, D_d, the mixture's D, its weight beyond the continuous phase's), `net` (the net force on the mixture), `star_c`, `star_d`, `gamma`, `phi`, `upper_c`, `lower_c`, `upper_d`,
    /// `lower_d`, the pressure matrix `diag`, `upper`, `lower`, `source`, `ctl`, and the arrays of the open boundaries: `afb` (the dispersed
    /// fraction the pressure equation weights the phases with on each boundary face), `ffix` (the fluxes the pressure does not decide),
    /// `level` (the level flux of each degassing face), `bpar` (the kind of each boundary face, then its patch's fraction, then 1 on a no-slip wall), `bsum` (the
    /// faces' shares of the level flux's sums), `bacc` (the ledger's per-face accumulators of the last step), `gface` (the face fluxes
    /// of the volume fraction in the last sub-step) and `wall4` (the wall lubrication's distance of each cell from the nearest no-slip
    /// wall, 0 where there is none, then the unit normal away from it: four planes; one number only when the case has no lubrication), and
    /// with turbulence `nub` (the continuous phase's viscosity of the momentum flux through each boundary face: the wall treatment's on a
    /// no-slip wall, the owner cell's elsewhere), with turbulent dispersion `dcell` (the cells' diffusivity of the volume fraction of the last
    /// step's transport) and `dcf` (the inner faces' times |S|^2/(d.S)); one number each when the case has none. With a population balance
    /// (work package E6): `popfrac0`, `popfrac1`, ... (the chunks of 8 classes' volume fractions, 8 planes each), `popshare` (the donors'
    /// shares of the last chunk in the last sub-step), `poptotal` (the total of the classes), `popdia` (the cells' Sauter mean diameter, the
    /// diameter of the interphase forces and the Eotvos numbers of that diameter and of the largest horizontal size, then, since work package E9, the
    /// dispersed phase's density of the cell and the flags of the expanding gas: six planes) and `poptab`
    /// (the class table); with break-up or coalescence (work package E7) `popeps` (the cells' dissipation rate, then the volume scale of their
    /// bubbles: two planes), `popsrctab` (the source table) and `popdone` (the flag that says the sources ran in this step). With heat or expanding
    /// gas `alpha_old` (the volume fraction before the transport); with expanding gas (work package E9) `gst` (five planes of the cells: the gas mass, the
    /// dilatation, the compressibility, the pressure the density was taken at, the static pressure's offset), `gasdia` (the cells' diameters of the gas, the
    /// six planes of `popdia`; the same array with a population balance) and `gacc` (the boundary faces' gas mass carried in and out, summed over the
    /// step's sub-steps: two planes).
    #[doc(hidden)]
    pub fn internal(&self, name: &str) -> Result<Vec<f64>, String> {
        self.internal_array(name)?.download()
    }

    /// The bytes an internal array of [`GpuTwoFluid::internal`] takes on the device (no read-back); an error for a name the case has no array of.
    #[doc(hidden)]
    pub fn internal_bytes(&self, name: &str) -> Result<u64, String> {
        Ok(self.internal_array(name)?.bytes())
    }

    fn internal_array(&self, name: &str) -> Result<&GpuArray, String> {
        let w = &self.w;
        let a: &GpuArray = match name {
            "pair8" => &w.pair8,
            "u6" => &w.u6,
            "ub6" => &w.ub6,
            "old6" => &w.old6,
            "f6" => &w.f6,
            "e2" => &w.e2,
            "h6" => &w.h6,
            "hbya6" => &w.hbya6,
            "d4" => &w.d4,
            "net" => &w.net3,
            "star_c" => &w.star_c,
            "star_d" => &w.star_d,
            "gamma" => &w.gam,
            "phi" => &w.phat,
            "upper_c" => &w.up[0],
            "lower_c" => &w.lo[0],
            "upper_d" => &w.up[1],
            "lower_d" => &w.lo[1],
            "diag" => &w.ap.diag,
            "upper" => &w.ap.upper,
            "lower" => &w.ap.lower,
            "source" => &w.ap.source,
            "ctl" => &w.ctl,
            "afb" => &w.afb,
            "ffix" => &w.ffix,
            "level" => &w.level,
            "bpar" => &w.bpar,
            "bsum" => &w.bsum,
            "bacc" => &w.bacc,
            "gface" => &w.gface,
            "wall4" => &w.wall4,
            "nub" => &w.nub,
            "dcell" => &w.dcell,
            "dcf" => &w.dcf,
            "alpha_old" => &w.alpha_old,
            "gst" | "gasdia" | "gacc" => {
                let gd = w.gas.as_ref().ok_or("the solver has no expanding gas")?;
                match name {
                    "gst" => &gd.gst,
                    "gasdia" => &gd.dia,
                    _ => &gd.gacc,
                }
            }
            "tc" | "td" | "hq" | "hxc" | "hxd" | "hcell" | "hpar" | "hface" | "hshares" | "hdiag_c" | "hupper_c" | "hlower_c" | "hsource_c" | "hdiag_d" | "hupper_d"
            | "hlower_d" | "hsource_d" => {
                let hd = w.heat.as_ref().ok_or("the solver has no heat transfer")?;
                match name {
                    "tc" => &hd.tc,
                    "td" => &hd.td,
                    "hq" => &hd.q,
                    "hxc" => &hd.xc,
                    "hxd" => &hd.xd,
                    "hcell" => &hd.hcell,
                    "hpar" => &hd.tpar,
                    "hface" => &hd.dface,
                    "hshares" => &hd.shares,
                    "hdiag_c" => &hd.a[0].diag,
                    "hupper_c" => &hd.a[0].upper,
                    "hlower_c" => &hd.a[0].lower,
                    "hsource_c" => &hd.a[0].source,
                    "hdiag_d" => &hd.a[1].diag,
                    "hupper_d" => &hd.a[1].upper,
                    "hlower_d" => &hd.a[1].lower,
                    _ => &hd.a[1].source,
                }
            }
            "popdia" | "popshare" | "poptotal" | "poptab" => {
                let pd = w.pop.as_ref().ok_or("the solver has no population balance")?;
                match name {
                    "popdia" => &pd.dia,
                    "popshare" => &pd.share,
                    "poptotal" => &pd.total,
                    _ => &pd.tab,
                }
            }
            "popeps" | "popsrctab" | "popdone" => {
                let src = w.pop.as_ref().and_then(|pd| pd.src.as_ref()).ok_or("the solver has no break-up or coalescence")?;
                match name {
                    "popeps" => &src.eps,
                    "popsrctab" => &src.table,
                    _ => &src.done,
                }
            }
            _ if name.starts_with("popfrac") => {
                let pd = w.pop.as_ref().ok_or("the solver has no population balance")?;
                let k: usize = name["popfrac".len()..].parse().map_err(|_| format!("no internal array named {name}"))?;
                pd.frac.get(k).ok_or_else(|| format!("no internal array named {name}: the population balance has {} chunks", pd.frac.len()))?
            }
            _ => return Err(format!("no internal array named {name}")),
        };
        Ok(a)
    }

    /// K / α_d of the drag law of `pair` at the volume fractions `alpha` and slip speeds `ur` (one pair of numbers per item): the
    /// kernel the correctors use, alone, for the sweep of the laws. Any pair will do (the kernel's constants are the pair's).
    #[doc(hidden)]
    pub fn drag_sweep(&self, pair: &Pair, alpha: &[f64], ur: &[f64]) -> Result<Vec<f64>, String> {
        if alpha.len() != ur.len() {
            return Err("one slip speed per volume fraction".into());
        }
        let n = alpha.len();
        let ctx = &self.dev.ctx;
        let prec = self.dev.prec;
        let (a, u, k) = (GpuArray::new(ctx, prec, "sweep-alpha", n, 1)?, GpuArray::new(ctx, prec, "sweep-speed", n, 1)?, GpuArray::new(ctx, prec, "sweep-drag", n, 1)?);
        a.upload(alpha)?;
        u.upload(ur)?;
        let (scalars, law) = pair_constants(pair, self.settings.bit);
        self.dev.exec(|plan| push(plan, eop(&self.dev, "k_eu_dragsweep", &[], &[(Ia, &a.buf), (Ib, &u.buf), (Oa, &k.buf)], &scalars, &law, n)))?;
        k.download()
    }

    /// The lift coefficient C_L of the lift model of `pair` (none, constant, Tomiyama's) at the slip speeds `ur`: the kernel the correctors
    /// use, alone, for the sweep of the models (`Pair::lift_coefficient`). Any pair will do (the kernel's constants are the pair's).
    #[doc(hidden)]
    pub fn lift_sweep(&self, pair: &Pair, ur: &[f64]) -> Result<Vec<f64>, String> {
        let n = ur.len();
        let ctx = &self.dev.ctx;
        let prec = self.dev.prec;
        let (u, k) = (GpuArray::new(ctx, prec, "sweep-speed", n, 1)?, GpuArray::new(ctx, prec, "sweep-lift", n, 1)?);
        u.upload(ur)?;
        let (scalars, [_, lift, _]) = force_constants(pair);
        self.dev.exec(|plan| push(plan, eop(&self.dev, "k_eu_liftsweep", &[], &[(Ia, &u.buf), (Oa, &k.buf)], &scalars, &[0, lift, 0], n)))?;
        k.download()
    }

    /// The cells' diffusivity of the volume fraction from the turbulent dispersion of `pair` (`TwoFluid::dispersion_diffusivity` before its
    /// weighting onto the faces) at the volume fractions `alpha`, eddy viscosities `nut`, turbulent kinetic energies `k` and slip speeds `ur` (one
    /// number of each per item; the dispersed phase moves at `ur` along x, the continuous phase is at rest): the kernel the transport uses,
    /// alone, for the sweep of the models. Any pair with a model will do (the kernel's constants are the pair's).
    #[doc(hidden)]
    pub fn dispersion_sweep(&self, pair: &Pair, alpha: &[f64], nut: &[f64], k: &[f64], ur: &[f64]) -> Result<Vec<f64>, String> {
        let n = alpha.len();
        if [nut.len(), k.len(), ur.len()].iter().any(|&l| l != n) {
            return Err("one eddy viscosity, kinetic energy and slip speed per volume fraction".into());
        }
        let (scalars, ints) = dispersion_constants(pair, self.settings.bit).ok_or("the pair has no turbulent dispersion")?;
        let (ctx, prec) = (&self.dev.ctx, self.dev.prec);
        let made = |label: &str, v: &[f64]| -> Result<GpuArray, String> {
            let a = GpuArray::new(ctx, prec, label, n, 1)?;
            a.upload(v)?;
            Ok(a)
        };
        let zero = vec![0.0; n];
        let zero_dia = made("sweep-diameters", &zero)?;
        let (ucx, ucy, ucz, udy, udz) = (made("sweep-ucx", &zero)?, made("sweep-ucy", &zero)?, made("sweep-ucz", &zero)?, made("sweep-udy", &zero)?, made("sweep-udz", &zero)?);
        let (udx, a, nu_t, kk) = (made("sweep-speed", ur)?, made("sweep-alpha", alpha)?, made("sweep-nut", nut)?, made("sweep-k", k)?);
        let out = GpuArray::new(ctx, prec, "sweep-dispersion", n, 1)?;
        // the kernel's cells' diameters are not read (the pair's are)
        let io = [
            (Ia, &ucx.buf),
            (Ib, &ucy.buf),
            (Ic, &ucz.buf),
            (Id, &udx.buf),
            (Ie, &udy.buf),
            (Ig, &udz.buf),
            (Ih, &a.buf),
            (Ii, &nu_t.buf),
            (Ij, &kk.buf),
            (Ik, &zero_dia.buf),
            (Oa, &out.buf),
        ];
        self.dev.exec(|plan| push(plan, eop(&self.dev, "k_eu_dcell", &[], &io, &scalars, &[ints[0], ints[1], ints[2], 0], n)))?;
        out.download()
    }

    /// The exchange between the phases of the heat settings `hs` in the continuous phase of `pair` over `dt` s: each item has its dispersed volume fraction
    /// `alpha`, slip speed `ur` (the dispersed phase moves at `ur` along x, the continuous phase is at rest) and the temperatures `tc` and `td` the solves
    /// left, and its Sauter mean diameter `diameters` when given (the pair's otherwise): the kernels of the heat stage (`k_eu_hprep` for the interphase
    /// coefficient, `k_eu_hexch` for the exchange) alone, for the sweeps of the models (the host's `heat_step` on the same numbers). Returns the continuous
    /// phase's temperatures, the dispersed phase's and the heat, one number per item each. Any solver will do (the kernels' constants are the arguments).
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments)]
    pub fn exchange_sweep(
        &self,
        pair: &Pair,
        hs: &HeatSettings,
        dt: f64,
        alpha: &[f64],
        ur: &[f64],
        tc: &[f64],
        td: &[f64],
        diameters: Option<&[f64]>,
    ) -> Result<[Vec<f64>; 3], String> {
        let n = alpha.len();
        if [ur.len(), tc.len(), td.len()].iter().any(|&l| l != n) || diameters.is_some_and(|d| d.len() != n) {
            return Err("one slip speed, temperature of each phase and diameter per volume fraction".into());
        }
        let (ctx, prec) = (&self.dev.ctx, self.dev.prec);
        let made = |label: &str, v: &[f64]| -> Result<GpuArray, String> {
            let a = GpuArray::new(ctx, prec, label, v.len().max(1), 1)?;
            a.upload(v)?;
            Ok(a)
        };
        let zero = made("sweep-zero", &vec![0.0; n])?;
        let (udx, a, xc, xd, step) = (made("sweep-speed", ur)?, made("sweep-alpha", alpha)?, made("sweep-tc", tc)?, made("sweep-td", td)?, made("sweep-step", &[dt])?);
        let dia = GpuArray::new(ctx, prec, "sweep-diameters", n, 4)?;
        if let Some(d) = diameters {
            dia.upload(&[d, d, &vec![0.0; n], &vec![0.0; n]].concat())?;
        }
        let hcell = GpuArray::new(ctx, prec, "sweep-heat-cell", n, 2)?;
        let (oc, od, oq) = (GpuArray::new(ctx, prec, "sweep-tc-out", n, 1)?, GpuArray::new(ctx, prec, "sweep-td-out", n, 1)?, GpuArray::new(ctx, prec, "sweep-q", n, 1)?);
        let k = HeatConsts::new(pair, hs);
        let vel = [(Ia, &zero.buf), (Ib, &zero.buf), (Ic, &zero.buf), (Id, &udx.buf), (Ie, &zero.buf), (Ig, &zero.buf), (Ih, &a.buf), (Ii, &dia.buf), (Oa, &hcell.buf)];
        let exch = [(Ia, &xc.buf), (Ib, &xd.buf), (Ic, &a.buf), (Id, &hcell.buf), (Ie, &step.buf), (Oa, &oc.buf), (Ob, &od.buf), (Oc, &oq.buf)];
        self.dev.exec(|plan| {
            push(plan, eop(&self.dev, "k_eu_hprep", &[], &vel, &k.prep(pair, hs), &[u32::from(diameters.is_some()), k.model], n))?;
            push(plan, eop(&self.dev, "k_eu_hexch", &[], &exch, &[k.rcp_c], &[], n))
        })?;
        Ok([oc.download()?, od.download()?, oq.download()?])
    }

    /// The break-up and coalescence of the population balance `pop` (its kernels, classes and fractions `pop.frac[class][item]`; one item is one
    /// cell) over `dt` s with each item's dissipation rate `eps` (before the floor of the settings) and bubble volume scale `scale`, in the
    /// continuous phase of density `rho_c`, kinematic viscosity `nu_c` and surface tension `sigma`: the kernel the steps use, alone
    /// (`PopBal::sources` of the host on the same numbers), for the sweeps of the models. Returns the classes after it, `[class][item]`, the
    /// ones of the items the sources leave alone as they were. Any case will do (the kernel's constants are the arguments).
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments)]
    pub fn sources_sweep(&self, pop: &PopBal, dt: f64, eps: &[f64], scale: &[f64], rho_c: f64, nu_c: f64, sigma: f64) -> Result<Vec<Vec<f64>>, String> {
        let (nc, n) = (pop.n_classes(), eps.len());
        if scale.len() != n || pop.frac.len() != nc || pop.frac.iter().any(|f| f.len() != n) {
            return Err("one dissipation rate and one volume scale per item, and one fraction of every class per item".into());
        }
        let (ctx, prec) = (&self.dev.ctx, self.dev.prec);
        let table = GpuArray::new(ctx, prec, "sweep-source-table", src_table_len(nc), 1)?;
        table.upload(&src_table(pop, rho_c, nu_c, sigma)?)?;
        let chunks = (0..SRC_CHUNKS).map(|k| GpuArray::new(ctx, prec, &format!("sweep-classes-{k}"), n, POP_CHUNK)).collect::<Result<Vec<_>, _>>()?;
        for (ch, a) in chunks.iter().enumerate() {
            let mut v = vec![0.0; POP_CHUNK * n];
            for j in 0..POP_CHUNK.min(nc.saturating_sub(ch * POP_CHUNK)) {
                v[j * n..(j + 1) * n].copy_from_slice(&pop.frac[ch * POP_CHUNK + j]);
            }
            a.upload(&v)?;
        }
        let planes = GpuArray::new(ctx, prec, "sweep-dissipation", n, 2)?;
        planes.upload(&[eps, scale].concat())?;
        let (step, done) = (GpuArray::new(ctx, prec, "sweep-step", 1, 1)?, GpuArray::new(ctx, prec, "sweep-done", 1, 1)?);
        step.upload(&[dt])?;
        let kinds = src_kinds(&pop.s);
        let io = [
            (Oa, &chunks[0].buf),
            (Ob, &chunks[1].buf),
            (Oc, &chunks[2].buf),
            (Od, &chunks[3].buf),
            (Oe, &chunks[4].buf),
            (Ia, &planes.buf),
            (Ib, &table.buf),
            (Ic, &step.buf),
            (Id, &done.buf),
        ];
        let ints = [nc as u32, kinds.0, kinds.1, u32::from(pop.s.needs_dissipation())];
        self.dev.exec(|plan| push(plan, eop(&self.dev, "k_eu_pop_src", &[], &io, &[], &ints, n)))?;
        let mut out = vec![Vec::new(); nc];
        for (ch, a) in chunks.iter().enumerate() {
            let v = a.download()?;
            for j in 0..POP_CHUNK.min(nc.saturating_sub(ch * POP_CHUNK)) {
                out[ch * POP_CHUNK + j] = v[j * n..(j + 1) * n].to_vec();
            }
        }
        Ok(out)
    }
}
