//! The SIMPLEC iteration on the device: [`GpuSimple`].
//!
//! The incompressible flow solver of [`crate::simple::Simple`], steady or transient (time stepping with outer
//! iterations), laminar or with the k-ω SST model, its detached-eddy variants or the large-eddy models WALE and Smagorinsky
//! (periodic channels included), with its fields on the GPU. One [`GpuSimple::iterate`] is `Simple::iterate`, step for step, with the host seeing
//! nothing but the convergence scalars of the linear solvers and the residuals:
//!
//! 1. the momentum predictor: for each velocity component the boundary values and gradients, the
//!    convection (the scheme of the settings, with the gradient of [`grad::for_convection`](crate::grad::for_convection),
//!    or the Barth-Jespersen limited one),
//!    the diffusion with the non-orthogonal correction, with a turbulence model the transposed half of the
//!    turbulent stress (`simple/stress.rs`), the force of the pressure through the cells' faces (`simple/force.rs`), what holds
//!    a steady run back where a force pushes, implicit under-relaxation, and the solve by BiCGStab (Jacobi-preconditioned, on the device);
//! 2. `HbyA` with the largest diagonal of the components' matrices and the SIMPLEC coefficient
//!    `r_at = V / (a_P - Σ|a_nb|)` with the smallest (beside a symmetry plane or a slip wall they
//!    differ), the new velocity's boundary values, and the face flux of `HbyA` with the gradient
//!    corrected interpolation (Rhie-Chow style: the face flux does not interpolate the pressure
//!    gradient, so the pressure-velocity coupling has no checkerboard mode; the slopes of cells with few sides
//!    and of thin layers are put together from those of HbyA's parts, `simple/faces.rs`), in time with what the
//!    relaxation holds back of the flux;
//! 3. the pressure equation `-∇·(r_at ∇p) = -∇·(HbyA flux)` assembled with the non-orthogonal
//!    correctors, solved by CG with the aggregation multigrid cycle on the device
//!    ([`DeviceMethod::PcgAmg`]: the structure from a host copy of the first matrix, the values
//!    made by kernels every solve), the level pinned in the first cell when no patch fixes it;
//! 4. the corrected face flux, the relaxed pressure, its gradient and boundary values, the new
//!    velocity from `HbyA` and the pressure's force, the pressure on closed sides that turns the flow of the cells beside
//!    them (`simple/closed.rs`), and the continuity residual (sums over the cells and faces made by a two-pass reduction on the device);
//! 5. with a turbulence model ([`GpuTurbulence`]): the velocity gradients, the wall state, the
//!    blending functions, the k and ω equations assembled with the device operators and solved by
//!    BiCGStab, and the eddy viscosity, with the new flux and velocity; the viscosity of the next
//!    iteration's momentum faces is `ν + ν_t` (the wall treatment's on the wall faces). Spalart–Allmaras
//!    ([`GpuSa`]) has one equation for ν̃ instead of k and ω, with the model's own wall law and face viscosity; the realizable k-ε model
//!    ([`GpuKe`]) solves k and then ε (the ε equation is made from the new k, with the two-layer blend in its matrix). With a detached-eddy
//!    variant of SST the k equation's destruction carries the length-scale factor and the hybrid convection of
//!    the next momentum assembly the upwind weight of this update. With a large-eddy model ([`GpuLes`]) there is
//!    no transported field: the eddy viscosity is a function of the velocity gradient, the filter width and the
//!    wall distance.
//!
//! The arithmetic is the CPU's, operation for operation (the operators are those of
//! [`FvDevice`]; the kernels of `simple.wgsl` are the loops of `Simple::iterate`): with 64-bit
//! numbers and linear solves taken to the same tolerance, iteration histories agree to about 1e-8
//! (the tests compare them), with 32-bit numbers to about 1e-3.
//!
//! A compressible ideal gas of the pressure-based solver (model 2) is an optional branch of this iteration (`gaspb.rs`; "The
//! pressure-based gas" in the documentation of the [`crate::gpu`] module): the momentum takes the mass flux, the pressure equation the
//! density's response to the pressure (a matrix that is not symmetric, solved by BiCGStab), and the temperature's equation and the
//! density update follow the turbulence step.
//!
//! # Transient runs
//!
//! A solver made from a case with [`Simple::start_transient`] steps in time as the CPU does
//! ([`GpuSimple::begin_step`], [`GpuSimple::try_iterate`] for each outer iteration,
//! [`GpuSimple::end_step`], or [`GpuSimple::step`] with its [`StepReport`]; [`GpuSimple::set_dt`]; the names
//! and the semantics are `Simple`'s), Euler or BDF2:
//!
//! * the old and old-old levels of the velocity components (and k and ω with SST) are device buffers
//!   next to the fields ([`GpuField`]'s `old` and `old_old`), and so are the face fluxes of the previous two
//!   time levels. `begin_step` shifts them with copies in one submission (no wait: the copies run before the
//!   step's first outer iteration), as `Simple::begin_step` shifts its `Option`s: after the first
//!   step of a BDF2 run there is no old-old level and the term is Euler's. ν_t has no time levels (on the CPU
//!   neither: it is a function of k, ω and the strain rate);
//! * the time term `c0 V/Δt φ − (c1 φ_old − c2 φ_oldold) V/Δt` is a step ([`FvDevice::ddt`]) of the momentum
//!   assembly after the diffusion and before the relaxation, and of the k and ω assembly after the
//!   linearisation of the explicit parts, as in `Simple::iterate` and `solve_transport`; `set_dt` and
//!   `begin_step` write the constants of the ops (the step, the coefficients, whether the old-old level
//!   exists) with buffer writes, no pipeline or plan is made again;
//! * the transient Rhie-Chow correction of the flux of HbyA: the old time levels' share of HbyA,
//!   `(r_old/Δt)_f · c (F_old − F(u_old))` on the inner faces, with `F(u_old)` the flux of the old velocity with
//!   the same gradient-corrected face values and shifted boundary values as the flux of HbyA, is a few
//!   steps (`rc_common` and `rc_level` in the code) after the flux of HbyA (a level is in the plan when the run has
//!   it and its coefficient is not zero: Euler has one level, BDF2 two after its first step). `r_old` is how much
//!   of it a cell carries so (`Simple::old_share`), from the life of the fluxes' surplus in the cell, which goes by the mesh and
//!   is uploaded once. The share of the
//!   latest velocity that the relaxation puts into HbyA is carried in the same way, with the latest flux: what
//!   that has over the flux of the velocity is made before the momentum solves (`relaxed`);
//! * the pressure on closed sides is found twice (`simple/closed.rs`): before the pressure equation, with the pressure as it is, and with
//!   the fluxes that its solve leaves;
//! * the largest Courant number of a step's report is a reduction on the device (a cell gather of `½ Σ|F| Δt/V`
//!   and a two-pass maximum) in the last outer iteration's submission, read back with the
//!   residual sums: a step costs the host no read-back of its own.
//!
//! The host cost of an outer iteration is the steady iteration's (the counts of [`gpu::stats`](super::stats)
//! are in the tests, `gpu_transient`), plus one submission per step for the shift of the levels.
//! `to_host` and `load` carry the whole transient state (old levels, old fluxes, time, step, scheme) to and
//! from a host [`Simple`], so a run can go from the device to the CPU and back, and from the CPU to the device
//! at any step; [`GpuSimple::into_device`] keeps the mesh, kernels and workspace for a solver made later from
//! the host's case (a steady start on the device, [`Simple::start_transient`] on the host, then transient).
//! Not on the device: boundary values that follow time ([`Simple::follow_time`]) and moving meshes, which
//! [`Simple::gpu_blockers`] names.
//!
//! # What is on the device
//!
//! The case is built on the host as always ([`Simple::new`]: the boundary conditions of each patch
//! become the three velocity components' conditions and boundary values, and the pressure's),
//! and [`GpuSimple::new`] takes it over: fixed-value boundaries (an inlet's velocity profile, a
//! wall's velocity), zero-gradient velocity with fixed pressure (outlets), symmetry planes (the
//! normal component fixed at zero, the others with zero gradient, the faces closed), empty
//! patches (2D), and zero-gradient boundaries ([`FlowBc::Overset`] without a constraint). The
//! unsupported rest ([`Simple::gpu_blockers`]) makes `new` return an `Err` that names it, and the
//! caller runs the case on the CPU: moving walls ([`FlowBc::MovingWall`]), total-pressure inlets,
//! flow-split outlets, backflow prevention and target flows at outlets, turbulence
//! other than k-ω SST, SST-DES, SST-DDES, SST-IDDES, WALE and Smagorinsky (with the wall treatments [`WallTreatment`]: low-y+, all-y+ and wall functions;
//! not its transition variants, SAS, detached-eddy simulation on Spalart–Allmaras, the dynamic Smagorinsky model, the curvature
//! correction, QCR and rough walls), scalars, buoyancy, momentum sources other than the fixed pressure gradient of a periodic
//! channel (`MomentumSource::uniform_force`; a drive that holds the bulk velocity or the flow rate adjusts it from the flux of every iteration and stays on the CPU),
//! overset constraints, a viscosity or other property that follows the temperature (a viscosity that follows the shear rate is on the
//! device: see [`GpuViscosity`]), variable density, the mixture model, radiation, phase change, moving meshes, frozen
//! equations, boundary values that follow time (transient runs are on the device), and meshes with rotational
//! periodic pairs or non-conformal interfaces (a translational periodic pair is on the device: see the head of the `geom` module).
//!
//! # Vector fields
//!
//! The velocity is three [`GpuField`]s (one scalar field per component, each with its own
//! condition table, as the CPU's `[ScalarField; 3]`), not one array of component planes: a symmetry
//! patch's components have different conditions, and the kernels bind whole buffers. Vector
//! arrays that are not fields (gradients, face velocities) are in planes, as in the rest of this
//! module.

#![allow(clippy::needless_range_loop)]

use super::context::GpuContext;
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{Ddt, FvDevice, Op, Plan, SolveAround, SolveJob, Step};
use super::krylov::DeviceMethod;
use super::ke::GpuKe;
use super::les::GpuLes;
use super::openings::GpuOpenings;
use super::sa::GpuSa;
use super::turb::GpuTurbulence;
use super::viscosity::GpuViscosity;
use super::Precision;
use crate::amg::AmgSettings;
use crate::ops::{ddt_coefficients, Convection, TimeScheme};
use crate::simple::{LinearControls, Residuals, Settings, Simple, StepReport, Transient};
use crate::solve::SolveInfo;
#[allow(unused_imports)]
use crate::turbulence::WallTreatment;
use std::sync::Arc;
use std::time::Instant;

mod closed;
mod faces;
mod force;
mod gaspb;
mod stress;
#[cfg(test)]
mod tests;

use closed::{Beside, GpuClosed};
use faces::{Equations, Push, ToFaces};
use force::GpuForce;
use stress::{Eddy, GpuStress};

/// Which linear solvers the iteration uses on the device.
#[derive(Clone, Copy, Debug)]
pub struct GpuSimpleOptions {
    /// The momentum equations (not symmetric): [`DeviceMethod::BiCgStab`].
    pub momentum: DeviceMethod,
    /// The pressure equation (symmetric): [`DeviceMethod::PcgAmg`] by default, with the GPU's AMG
    /// settings ([`AmgSettings::gpu`]: the V cycle, which costs the fewest dispatches in all but the
    /// smallest meshes, and a coarsest level of 128 unknowns; `W` and `F` are one field away). When the hierarchy
    /// does not suit the matrix or does not fit the device, the iteration goes on with
    /// [`DeviceMethod::Pcg`] (Jacobi) and says so in [`GpuSimple::pressure_fallback`].
    pub pressure: DeviceMethod,
}

impl Default for GpuSimpleOptions {
    fn default() -> Self {
        GpuSimpleOptions { momentum: DeviceMethod::BiCgStab, pressure: DeviceMethod::PcgAmg(AmgSettings::gpu()) }
    }
}

/// What the linear solvers of the last iteration did.
#[derive(Clone, Copy, Debug, Default)]
pub struct IterationInfo {
    /// Iterations of the momentum solves (x, y, z).
    pub momentum_iterations: [usize; 3],
    /// Iterations of the pressure solves (one per corrector).
    pub pressure_iterations: [usize; 8],
    pub pressure_solves: usize,
}

/// Wall time of the phases of the last iteration, in seconds, when [`GpuSimple::profile`] is set
/// (every phase is then waited for, which costs some overlap).
#[derive(Clone, Copy, Debug, Default)]
pub struct PhaseTimes {
    /// Gradients, boundary values and the momentum matrices.
    pub momentum_assembly: f64,
    pub momentum_solve: f64,
    /// `r_at`, HbyA, the face flux of HbyA, its divergence.
    pub coefficients: f64,
    /// The pressure matrices (gradient, Laplacian, source) of all correctors.
    pub pressure_assembly: f64,
    pub pressure_solve: f64,
    /// The corrected flux, pressure, velocity and the residuals.
    pub correction: f64,
    /// The turbulence model: gradients, wall state, the k and ω equations and their solves, ν_t.
    pub turbulence: f64,
    /// A gas's density, energy source, temperature equation and solve.
    pub energy: f64,
}

/// The time stepping of a transient solver (see "Transient runs" in the module head): the time
/// level of the face flux, the time terms and the steps of the transient Rhie-Chow term.
struct TimeState {
    dt: f64,
    scheme: TimeScheme,
    time: f64,
    /// The face flux at the previous two time levels, and whether they hold one.
    flux_old: GpuArray,
    flux_old_old: GpuArray,
    has_flux_old: bool,
    has_flux_old_old: bool,
    /// The time terms of the momentum matrices (one per component in each of the two assembly plans).
    ddt: Vec<(usize, Ddt)>,
    /// The ops that read the time step: the coefficient of the Rhie-Chow term and the Courant number.
    dt_ops: Vec<Op>,
    /// The transient Rhie-Chow term: the face coefficient (with the op of the diagonal it comes from, `k_old_diag`), then for each time
    /// level the flux of the old velocity and its share of the flux of HbyA, with the op that carries the level's coefficient.
    old_diag: Op,
    rc_common: Plan,
    rc_level: [(Plan, Op); 2],
    /// Which levels the term has now (a flux level the run has and a coefficient that is not zero).
    rc_active: [bool; 2],
    /// The share of the latest velocity that the relaxation puts into HbyA, carried with the latest fluxes: what
    /// they have over it, made before the momentum solves (with the op that carries the share), and
    /// its addition to the flux of HbyA. Neither runs without relaxation.
    relaxed: [Plan; 2],
    relaxed_share: Op,
}

/// The velocity and pressure of a [`Simple`] case, iterated on the device.
pub struct GpuSimple {
    /// The operators and solver workspace (for timing and for the arrays below).
    pub dev: FvDevice,
    /// The velocity components, with their boundary values and conditions.
    pub u: [GpuField; 3],
    pub p: GpuField,
    /// Volume flux through every face, positive out of the owner.
    pub flux: GpuArray,
    pub settings: Settings,
    pub linear: LinearControls,
    pub options: GpuSimpleOptions,
    /// The k-ω SST model (with its detached-eddy variants), when the case has one ([`GpuTurbulence`]).
    pub turb: Option<GpuTurbulence>,
    /// The Spalart–Allmaras model, when the case has it ([`GpuSa`]).
    pub sa: Option<GpuSa>,
    /// The realizable k-ε model, when the case has it ([`GpuKe`]).
    pub ke: Option<GpuKe>,
    /// The subgrid model of a large-eddy simulation, when the case has one ([`GpuLes`]).
    pub les: Option<GpuLes>,
    /// The shear-rate-dependent viscosity of a non-Newtonian fluid, when the case has one ([`GpuViscosity`]).
    pub visc: Option<GpuViscosity>,
    /// The compressible gas of the case, when it has one (see the `gaspb` module).
    gas: Option<gaspb::GpuPbGas>,
    /// The case's pressure outlets, when it has any.
    openings: Option<GpuOpenings>,
    /// The pressure's force on the cells, with what it has on closed sides of its own.
    force: GpuForce,
    /// The rule that gives it that, on a mesh with closed sides.
    sides: Option<GpuClosed>,
    /// The half of the turbulent stress that the Laplacian leaves out, with an eddy viscosity.
    stress: Option<GpuStress>,
    /// What HbyA's parts need the time step for (cells with few sides, layers that bend).
    brought: Option<Op>,
    pub dims: usize,
    /// Limit the convection gradient by Barth-Jespersen even on a good mesh (as
    /// [`Simple::limit_convection`]).
    pub limit_convection: bool,
    /// Pressure correctors: the pressure equation is solved `non_orth_correctors + 1` times (at
    /// most 8) with the non-orthogonal correction from the latest pressure.
    pub non_orth_correctors: usize,
    /// Wait for each phase of an iteration and time it ([`GpuSimple::phase_times`]).
    pub profile: bool,
    pressure_fixed: bool,
    /// Set when the AMG pressure solve failed and Jacobi took over (the reason).
    pub pressure_fallback: Option<String>,
    // the matrices of the momentum equations (without the pressure gradient) and their
    // right-hand sides with it
    a: Vec<DeviceMatrix>,
    b: Vec<DeviceMatrix>,
    ap: DeviceMatrix,
    relax_ops: Vec<Op>,
    prelax: Op,
    nu: GpuArray,
    /// Time stepping, for a solver made from a case with [`Simple::start_transient`].
    tr: Option<TimeState>,
    /// The largest Courant number of the last iteration's flux (transient solvers).
    courant: f64,
    // plans
    /// From which side the stream comes over each sharp edge, at the start of every iteration.
    who_sends: Plan,
    assemble: [Plan; 2],
    /// HbyA and the flux of HbyA, and (after the transient terms of the flux, see
    /// [`GpuSimple::coefficients_plan`]) the divergence, the face coefficient and the pressure to start from.
    coefficients: Plan,
    coefficients_tail: Plan,
    /// The pressure's boundary values from the last solve, before the matrix of the next corrector
    /// ([`Settings::fresh_boundary`](crate::simple::Settings::fresh_boundary); nothing without it).
    fresh_boundary: Plan,
    pressure_matrix: Plan,
    pressure_flux: Plan,
    finish: Plan,
    res: GpuArray,
    // What the plans do in the submissions of the solves (see [`SolveAround`]): they run again after
    // every block of iterations, and the boundary values they read and write in place (the gradient of
    // a field is made with them, then they are updated with the gradient) are put back first.
    /// Copies of the velocity's and the pressure's boundary values that `after_momentum` and
    /// `after_pressure` start from, made by `save_u` and `save_p` after the matrices' assembly (`after_momentum`
    /// starts from both where a run in time finds the pressure on closed sides ahead).
    save_u: Plan,
    save_p: Plan,
    restore_u: Plan,
    after_pressure: Plan,
    /// Where the residual sums are copied to be read with the last pressure solve's scalars.
    res_stage: wgpu::Buffer,
    info: IterationInfo,
    times: PhaseTimes,
    iterations: usize,
}

fn view(f: &GpuField, cells: &GpuArray, boundary: &GpuArray) -> GpuField {
    GpuField {
        name: format!("{}-view", f.name),
        cells: cells.clone(),
        boundary: boundary.clone(),
        bcs: f.bcs.clone(),
        carried: f.carried,
        bc_table: f.bc_table.clone(),
        old: f.old.clone(),
        old_old: f.old_old.clone(),
        has_old: false,
        has_old_old: false,
    }
}

/// Append `r_at_f`, the pressure's coefficient on the faces: `r_at` interpolated, and at the lopsided
/// faces of the mesh the one of both cells' shares of the way (`pressure_coefficient` of the CPU).
pub(super) fn pressure_coefficient(dev: &FvDevice, plan: &mut Plan, r_at: &GpuArray, r_at_f: &GpuArray) -> Result<(), String> {
    dev.interpolate(plan, r_at, r_at_f)?;
    if dev.geom.lopsided {
        let op = dev.op("k_lopsided", &[Own, Nbr, Wt], &[(Ia, &r_at.buf), (Oa, &r_at_f.buf)], &[], &[], dev.n_internal())?;
        plan.push(Step::Dispatch(op));
    }
    Ok(())
}

/// The coefficient of the pressure equation on the faces from that of the cells, `r_at`, in `r_at_f`, and what the owner has of it on every face inside the mesh in
/// `owners` (`simple/coefficient.rs` of the CPU).
fn face_coefficient(dev: &FvDevice, plan: &mut Plan, r_at: &GpuArray, r_at_f: &GpuArray, owners: &GpuArray) -> Result<(), String> {
    dev.mean_by_way(plan, r_at, r_at_f)?;
    plan.push(Step::Dispatch(dev.op("k_owners_part", &[Own, Wt], &[(Ia, &r_at.buf), (Ib, &r_at_f.buf), (Oa, &owners.buf)], &[], &[], dev.n_internal())?));
    Ok(())
}

impl GpuSimple {
    /// The case `s` on the device in precision `prec`: uploads the mesh and its geometry, compiles the
    /// kernels and loads the velocity, pressure and fluxes. `Err` for what the device does not
    /// have ([`Simple::gpu_blockers`]), for a device without 64-bit floats when `prec` is
    /// [`Precision::F64`], and for a mesh that does not fit.
    pub fn new(ctx: &Arc<GpuContext>, s: &Simple, prec: Precision) -> Result<GpuSimple, String> {
        Self::check(s)?;
        let dev = FvDevice::new(ctx, &s.m, prec)?;
        Self::from_device(dev, s)
    }

    /// The case on the operators `dev` of the same mesh (several cases of one mesh, or tests, share
    /// the compiled kernels and the uploaded mesh through [`FvDevice::from_parts`]).
    pub fn from_device(mut dev: FvDevice, s: &Simple) -> Result<GpuSimple, String> {
        Self::check(s)?;
        if dev.n_cells() != s.m.n_cells() || dev.n_faces() != s.m.mesh.n_faces() {
            return Err("the device operators belong to another mesh than the case".into());
        }
        dev.attach_topology(&s.m);
        dev.attach_leaning(&s.leaning())?;
        dev.attach_edges(&s.m)?;
        let (n, nf) = (dev.n_cells(), dev.n_faces());
        Self::build(dev, s, n, nf, s.dims)
    }

    fn check(s: &Simple) -> Result<(), String> {
        let b = s.gpu_blockers();
        if b.is_empty() {
            Ok(())
        } else {
            Err(format!("the GPU solver does not have: {}; run the case on the CPU", b.join("; ")))
        }
    }

    fn build(dev: FvDevice, s: &Simple, n: usize, nf: usize, dims: usize) -> Result<GpuSimple, String> {
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let st = s.settings;
        let boundary_scalar = |label: &str| GpuArray::new(&ctx, prec, label, dev.n_boundary(), 1);
        // fields
        let u = [0, 1, 2].map(|i| dev.field_from(&s.u[i]));
        let [u0, u1, u2] = u;
        let u = [u0?, u1?, u2?];
        let p = dev.field_from(&s.p)?;
        let flux = dev.face_scalar("flux")?;
        flux.upload(&s.flux)?;
        // a non-Newtonian fluid's laminar flow takes the face viscosity of the law as it is, a turbulence model's
        // momentum viscosity is made from it (and from ν_t) every iteration
        let visc = match &s.laminar_viscosity {
            Some(v) => Some(GpuViscosity::new(&dev, v, &u)?),
            None => None,
        };
        let nu = match &visc {
            Some(v) if s.turbulence.is_none() => v.face.clone(),
            _ => {
                let nu = dev.face_scalar("nu")?;
                nu.upload(&vec![st.nu; nf])?;
                nu
            }
        };
        // a compressible gas: the density, the temperature and the energy equation (module `gaspb`)
        let mut gas = if s.density.as_ref().is_some_and(|d| d.compressible.is_some()) { Some(gaspb::GpuPbGas::new(&dev, s)?) } else { None };
        let openings = GpuOpenings::new(&dev, s)?;
        let gp = dev.cell_vector("grad-p")?;
        let gpk = dev.cell_vector("grad-p-corrector")?;
        let gtmp = dev.cell_vector("gradient")?;
        let gl = dev.cell_vector("gradient-limited")?;
        // what a scheme that weighs the whole velocity compares on the inner faces
        let change = if s.weighs_the_velocity() { Some(GpuArray::new(&ctx, prec, "change-of-the-velocity", dev.n_internal(), 2)?) } else { None };
        let hbya: Vec<GpuArray> = (0..3).map(|i| dev.cell_scalar(&format!("hbya{i}"))).collect::<Result<_, _>>()?;
        let force = GpuForce::new(&dev, s)?;
        let faces = ToFaces::new(&dev, s, &gtmp, &gl)?;
        let mut sides = GpuClosed::new(&dev, s)?;
        let mut stress = GpuStress::new(&dev, s)?;
        // what each component's equation keeps of the latest velocity, as a part of its diagonal, and what holds the cells back in a steady run
        let kept = dev.cell_vector("kept-of-the-velocity")?;
        let hold = match s.transient {
            Some(_) => None,
            None => {
                let size = dev.cell_scalar("cell-size")?;
                size.upload(s.m.cell_sizes())?;
                Some((size, dev.cell_scalar("held-back")?))
            }
        };
        let r_at = dev.cell_scalar("r_at")?;
        let rdiff = dev.cell_scalar("r_a-r_at")?;
        let r_at_f = dev.face_scalar("r_at-face")?;
        let owners = GpuArray::new(&ctx, prec, "owners-part-of-r_at", dev.n_internal(), 1)?;
        let flux_hbya = dev.face_scalar("flux-hbya")?;
        let div_hbya = dev.cell_scalar("div-hbya")?;
        let divc = dev.cell_scalar("div")?;
        let p_old = dev.cell_scalar("p-old")?;
        let p_before = dev.cell_scalar("p-before")?;
        let corr = dev.face_scalar("flux-pressure")?;
        let groups = n.max(nf).div_ceil(256).max(1);
        let partial = GpuArray::new(&ctx, prec, "partial-sums", groups, 1)?;
        // the sums |div F| and |F| of the continuity residual, and a transient run's largest Courant number
        let res = GpuArray::new(&ctx, prec, "residual-sums", 3, 1)?;

        let a: Vec<DeviceMatrix> = (0..dims).map(|_| dev.matrix()).collect::<Result<_, _>>()?;
        let bs: Vec<GpuArray> = (0..dims).map(|i| dev.cell_scalar(&format!("rhs{i}"))).collect::<Result<_, _>>()?;
        let b: Vec<DeviceMatrix> = (0..dims).map(|i| DeviceMatrix { diag: a[i].diag.clone(), upper: a[i].upper.clone(), lower: a[i].lower.clone(), source: bs[i].clone() }).collect();
        let ap = dev.matrix()?;
        let is_les = s.turbulence.as_ref().is_some_and(|t| t.les().is_some());
        let is_sa = s.turbulence.as_ref().is_some_and(|t| t.sa().is_some());
        let is_ke = s.turbulence.as_ref().is_some_and(|t| t.rke().is_some());
        // (a gas under k-ω SST: the model takes the molecular viscosity μ/ρ that the gas keeps up to date, as the host's does)
        let model_visc = visc.as_ref().or(gas.as_ref().and_then(|g| g.local.as_ref()));
        let mut turb = if s.turbulence.is_some() && !is_les && !is_sa && !is_ke { Some(GpuTurbulence::new(&dev, s, &u, &flux, model_visc)?) } else { None };
        let mut sa = if is_sa { Some(GpuSa::new(&dev, s, &u, &flux, visc.as_ref())?) } else { None };
        let mut ke = if is_ke { Some(GpuKe::new(&dev, s, &u, &flux, visc.as_ref())?) } else { None };
        let mut les = if is_les { Some(GpuLes::new(&dev, s, &u, visc.as_ref())?) } else { None };
        // the uniform forces of the sources (a periodic channel's pressure gradient), per unit mass
        let drive = s.sources.iter().filter_map(|src| src.uniform_force()).fold([0.0f64; 3], |a, f| [a[0] + f[0], a[1] + f[1], a[2] + f[2]]);

        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };

        // 1. the momentum matrices: [limit_convection] plans, with the time terms of a transient run
        let transient = s.transient.is_some();
        let mut ddts: Vec<(usize, Ddt)> = Vec::new();
        let mut relax_ops = Vec::new();
        let mut assemble = [Plan::new(), Plan::new()];
        // (from which side the stream comes over each sharp edge: all that goes to the faces in an iteration goes by it)
        let mut who_sends = Plan::new();
        dev.see_who_sends(&mut who_sends, &u)?;
        // the momentum is carried by the volume flux, a gas's by its mass flux
        let conv_flux = gas.as_ref().map_or(&flux, |g| &g.mass).clone();
        for (lim, plan) in assemble.iter_mut().enumerate() {
            // what comes in through the outlets has taken its speed from the pressure outside
            if let Some(o) = &openings {
                o.breathe(&dev, plan, &flux, gas.as_ref().map(|g| &g.rb), &p.boundary)?;
            }
            // a non-Newtonian viscosity follows the latest velocity (Simple::iterate: before the momentum equations)
            if let Some(v) = &visc {
                plan.extend(v.update_plan());
            }
            // with a turbulence model the viscosity of the faces is ν + ν_t of the latest update
            if let Some(t) = turb.as_mut() {
                plan.push(t.viscosity_step(&dev, &nu)?);
            } else if let Some(t) = sa.as_mut() {
                plan.push(t.viscosity_step(&dev, &nu)?);
            } else if let Some(t) = ke.as_mut() {
                plan.push(t.viscosity_step(&dev, &nu)?);
            } else if let Some(l) = les.as_mut() {
                plan.push(l.viscosity_step(&dev, &nu)?);
            }
            if let Some(c) = &sides {
                c.before(&dev, plan, &u, &conv_flux)?;
            }
            // the pressure's force of the iteration (the CPU computes it before the loop)
            force.plan(&dev, plan, &p, &gtmp, &gp)?;
            // a steady run goes no further in an iteration than what pushes the fluid takes it across its cell
            if let Some((size, hold)) = &hold {
                let r = gas.as_ref().map(|g| &g.r);
                let io = [(Ia, &size.buf), (Ib, &r.unwrap_or(size).buf), (Ie, &gp.buf), (Oa, &hold.buf)];
                step(plan, dev.op("k_hold", &[Vol], &io, &[], &[u32::from(r.is_some()), dims as u32], n))?;
            }
            // a gas: the face diffusivity, the continuity error and the velocity gradients before any boundary update
            if let Some(g) = gas.as_mut() {
                g.momentum_prepare(&dev, plan, &u, &flux, &nu)?;
            }
            dev.look_beside_walls(plan, [&u[0], &u[1], &u[2]], dims, &gtmp)?;
            dev.look_over_edges(plan, &u, &conv_flux)?;
            for i in 0..3 {
                // (a gas has the velocity gradients of the whole iteration's start, made above)
                let gu = match &gas {
                    Some(g) => g.gu[i].clone(),
                    None => gtmp.clone(),
                };
                if gas.is_none() {
                    dev.grad_least_squares(plan, &u[i], &gu)?;
                }
                let eddy = Eddy { nu: &nu, own: visc.as_ref().map(|v| &v.face), density: gas.as_ref().map(|g| &g.rf) };
                if let Some(t) = stress.as_mut() {
                    t.slopes(&dev, plan, i, &gu, eddy)?;
                    if let Some(g) = gas.as_ref().filter(|_| i == 2) {
                        t.growth(&dev, plan, &g.theta, eddy)?;
                    }
                }
                // (the slopes that take the velocity to the faces; the friction below has them whole again)
                if i < dims {
                    dev.take_walls_off(plan, i, &gu)?;
                }
                dev.update_boundary(plan, &u[i], Some(&gu))?;
                match &change {
                    // (a scheme that weighs them holds the slopes back itself)
                    Some(change) if i < dims => {
                        let slopes = dev.to_faces(plan, &u[i], &gu, false, &gl)?;
                        dev.weigh_change(plan, i, &conv_flux, &u[i], slopes, change)?;
                    }
                    Some(_) => {}
                    None if lim == 1 => dev.limited_for_convection(plan, &u[i], &gu, &gl)?,
                    None => dev.for_convection(plan, &u[i], &gu, st.convection, &gl)?,
                }
                if i >= dims {
                    continue;
                }
                dev.put_walls_back(plan, i, &gu)?;
                dev.zero_matrix(plan, &a[i]);
                dev.laplacian(plan, &a[i], gas.as_ref().map_or(&nu, |g| &g.gamma_mom), &u[i], Some(&gu))?;
                if let Some(c) = &sides {
                    c.friction(&dev, plan, i, &a[i])?;
                }
                // detached-eddy simulation blends central and upwind with the model's weights of the last update
                match (turb.as_ref().and_then(|t| t.sigma()).filter(|_| st.convection == Convection::Hybrid), &change) {
                    (Some(sigma), _) => dev.convection_hybrid_of(plan, Some(i), &a[i], &conv_flux, &u[i], &gl, sigma)?,
                    // (upwind, and what the scheme gives beyond it when it has weighed all components)
                    (None, Some(_)) => dev.convection(plan, &a[i], &conv_flux, &u[i], Convection::Upwind, None)?,
                    (None, None) => dev.convection_of(plan, Some(i), &a[i], &conv_flux, &u[i], st.convection, Some(&gl))?,
                }
                if let Some(g) = &gas {
                    g.dilatation_source(&dev, plan, i, &a[i])?;
                }
                if let Some(o) = &openings {
                    o.bring_in(&dev, plan, i, &conv_flux, &flux, &u[i].boundary, &a[i].source)?;
                }
                if drive[i] != 0.0 {
                    dev.add_source_uniform(plan, &a[i], drive[i])?;
                }
                // the force a varying viscosity adds, (∇u)ᵀ·∇ν
                if let Some(v) = &visc {
                    plan.push(v.transpose_step(&dev, i, &a[i].source)?);
                }
                if transient {
                    ddts.push((i, dev.ddt(plan, &a[i], &u[i])?));
                }
                if let Some(g) = gas.as_mut() {
                    g.density_terms(&dev, plan, i, &u[i].old, &u[i].old_old, &a[i])?;
                }
                relax_ops.push(dev.relax_held(plan, i, &a[i], &u[i].cells, st.alpha_u, hold.as_ref().map(|h| &h.1), &kept)?);
                dev.take_walls_off(plan, i, &gu)?;
                faces.keep(&dev, plan, i, &a[i], &u[i], &gu, &kept)?;
                dev.put_walls_back(plan, i, &gu)?;
            }
            for i in 0..dims {
                if let Some(change) = &change {
                    dev.convection_by_shares(plan, i, &a[i], &conv_flux, &u[i], change, st.convection)?;
                }
                if let Some(t) = &stress {
                    t.put(&dev, plan, i, &a[i].source)?;
                }
                step(plan, dev.op("k_bsrc", &[Vol], &[(Ia, &a[i].source.buf), (Ie, &gp.buf), (Oa, &bs[i].buf)], &[], &[i as u32], n))?;
            }
        }

        // 2. HbyA, the face flux of HbyA and its divergence
        let mut coefficients = Plan::new();
        let brought;
        let (most, least) = dev.diagonal_span(&mut coefficients, &s.u, &a)?;
        {
            let plan = &mut coefficients;
            step(
                plan,
                dev.op(
                    "k_ratat",
                    &[Own, Nbr, Cst, Cfc, Vol],
                    &[(Ia, &a[0].upper.buf), (Ib, &a[0].lower.buf), (Ic, &most.buf), (Id, &least.buf), (Oa, &r_at.buf), (Ob, &rdiff.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            for i in 0..dims {
                step(
                    plan,
                    dev.op(
                        "k_hbya",
                        &[Own, Nbr, Cst, Cfc],
                        &[
                            (Ia, &a[i].source.buf),
                            (Ib, &a[i].upper.buf),
                            (Ic, &a[i].lower.buf),
                            (Id, &a[i].diag.buf),
                            (Ie, &u[i].cells.buf),
                            (Ig, &rdiff.buf),
                            (Ih, &gp.buf),
                            (Ii, &most.buf),
                            (Oa, &hbya[i].buf),
                        ],
                        &[],
                        &[i as u32],
                        n,
                    ),
                )?;
            }
            brought = faces.begin(&dev, plan, &a[0], &most, &conv_flux, gas.as_ref().map(|g| &g.r), &flux_hbya)?;
            let eq = Equations { most: &most, kept: &kept, a: &a };
            // the boundary values of the new velocity, with its gradient
            dev.look_beside_walls(plan, [&u[0], &u[1], &u[2]], dims, &gtmp)?;
            for i in 0..dims {
                dev.grad_least_squares(plan, &u[i], &gtmp)?;
                dev.take_walls_off(plan, i, &gtmp)?;
                dev.update_boundary(plan, &u[i], Some(&gtmp))?;
                faces.given(&dev, plan, i, &u[i], &gtmp, eq, &flux_hbya)?;
            }
            faces.hbya(&dev, plan, &hbya, &u, eq, Push { r_at: &r_at, gp: &gp }, &force, &flux_hbya)?;
        }
        // (a transient run's Rhie-Chow term goes between the two)
        let mut coefficients_tail = Plan::new();
        // (the flux of a velocity from before, of use to the steps of a run in time one after the other)
        let fu = if transient { Some(dev.face_scalar("flux-of-a-velocity")?) } else { None };
        // what the rule for closed sides goes by
        let momentum_nu = gas.as_ref().map_or(&nu, |g| &g.gamma_mom).clone();
        let beside = Beside { u: &u, p: &p, nu: &momentum_nu, kept: &kept, r_at: &r_at, force: &force };
        {
            let plan = &mut coefficients_tail;
            // (of the volume's flux)
            let coefficient = gas.as_ref().map_or(&r_at_f, |g| g.coefficient());
            face_coefficient(&dev, plan, &r_at, coefficient, &owners)?;
            if let (Some(c), Some(fu)) = (sides.as_ref().filter(|c| c.foresees()), &fu) {
                // the push on the closed sides, with the pressure as it is
                dev.grad_least_squares(plan, &p, &gpk)?;
                dev.laplacian_flux_by(plan, &corr, coefficient, &p, Some(&gpk), &p.cells, Some(&owners))?;
                step(plan, dev.op("k_flux_corr", &[], &[(Ia, &flux_hbya.buf), (Ib, &corr.buf), (Ic, &faces.closed().buf), (Oa, &fu.buf)], &[], &[], nf))?;
                c.foresee(&dev, plan, beside, &hbya, &gp, fu, &flux_hbya)?;
            }
            match gas.as_mut() {
                Some(g) => g.tail(&dev, plan, &flux_hbya, &r_at_f, &div_hbya)?,
                None => dev.divergence(plan, &flux_hbya, &div_hbya)?,
            }
            dev.copy(plan, &p.cells, &p_old)?;
        }

        // 2b. transient: the old time levels' share of HbyA, carried on the inner faces with the old
        // fluxes (Simple::iterate: "transient Rhie-Chow"): for every level the flux of the old velocity,
        // with HbyA's boundary shift and gradient-corrected face values, and
        // flux_hbya += c (r_old / dt)_f (F_old - F(u_old))
        let mut tr: Option<TimeState> = None;
        if let Some(t) = &s.transient {
            let flux_old = dev.face_scalar("flux-old")?;
            let flux_old_old = dev.face_scalar("flux-old-old")?;
            if let Some(f) = &t.flux_old {
                flux_old.upload(f)?;
            }
            if let Some(f) = &t.flux_old_old {
                flux_old_old.upload(f)?;
            }
            let coef_c = dev.cell_scalar("rhie-chow-coefficient")?;
            let coef_f = dev.face_scalar("rhie-chow-coefficient-face")?;
            let fu = fu.ok_or("a run in time without a flux to work in")?;
            let life = dev.cell_scalar("life-of-the-surplus")?;
            life.upload(&crate::simple::surplus_life(&s.m))?;
            let diag = dev.cell_scalar("diagonal-of-the-old-share")?;
            let ratio = gas.as_ref().map(|g| g.r.clone());
            let mut rc_common = Plan::new();
            let old_diag = dev.op(
                "k_old_diag",
                &[Vol],
                &[(Ia, &most.buf), (Ib, &life.buf), (Ic, &ratio.as_ref().unwrap_or(&life).buf), (Oa, &diag.buf)],
                &[1.0, 1.0],
                &[ratio.is_some() as u32],
                n,
            )?;
            rc_common.push(Step::Dispatch(old_diag.clone()));
            let rdt = dev.op("k_rdt", &[Vol], &[(Ia, &diag.buf), (Oa, &coef_c.buf)], &[t.dt], &[], n)?;
            rc_common.push(Step::Dispatch(rdt.clone()));
            dev.mean_by_way(&mut rc_common, &coef_c, &coef_f)?;
            let mut levels = Vec::new();
            for level in 0..2 {
                let mut plan = Plan::new();
                faces.velocity(&dev, &mut plan, [0, 1, 2].map(|i| if level == 0 { &u[i].old } else { &u[i].old_old }), &u, true, &fu)?;
                let fl = if level == 0 { &flux_old } else { &flux_old_old };
                let add = dev.op("k_rc_add", &[], &[(Ia, &coef_f.buf), (Ib, &fl.buf), (Ic, &fu.buf), (Oa, &flux_hbya.buf)], &[0.0], &[], dev.n_internal())?;
                plan.push(Step::Dispatch(add.clone()));
                levels.push((plan, add));
            }
            let l1 = levels.pop().unwrap();
            let l0 = levels.pop().unwrap();
            // the share of the latest velocity that the relaxation puts into HbyA, carried with the latest fluxes
            let kept = dev.face_scalar("flux-over-the-latest-velocity")?;
            let (mut before, mut add) = (Plan::new(), Plan::new());
            faces.velocity(&dev, &mut before, [0, 1, 2].map(|i| &u[i].cells), &u, false, &fu)?;
            let relaxed_share = dev.op("k_relaxed", &[], &[(Ib, &flux.buf), (Ic, &fu.buf), (Oa, &kept.buf)], &[1.0 - st.alpha_u], &[], dev.n_internal())?;
            before.push(Step::Dispatch(relaxed_share.clone()));
            step(&mut add, dev.op("k_add", &[], &[(Ia, &kept.buf), (Oa, &flux_hbya.buf)], &[], &[], dev.n_internal()))?;
            if let Some(g) = gas.as_mut() {
                g.rc_levels(&dev, &diag, [&flux_old, &flux_old_old], &fu, &flux_hbya, t.dt)?;
            }
            tr = Some(TimeState {
                dt: t.dt,
                scheme: t.scheme,
                time: t.time,
                has_flux_old: t.flux_old.is_some(),
                has_flux_old_old: t.flux_old_old.is_some(),
                flux_old,
                flux_old_old,
                ddt: ddts,
                dt_ops: vec![rdt],
                old_diag,
                rc_common,
                rc_level: [l0, l1],
                rc_active: [false; 2],
                relaxed: [before, add],
                relaxed_share,
            });
        }

        // 3. one corrector of the pressure equation, and the flux of the last
        let mut fresh_boundary = Plan::new();
        if st.fresh_boundary {
            dev.update_boundary(&mut fresh_boundary, &p, Some(&gpk))?;
            force.put_on(&dev, &mut fresh_boundary, &p)?;
        }
        let mut pressure_matrix = Plan::new();
        {
            let plan = &mut pressure_matrix;
            // what the explicit part of the matrix is made with
            dev.copy(plan, &p.cells, &p_before)?;
            dev.grad_least_squares(plan, &p, &gpk)?;
            dev.zero_matrix(plan, &ap);
            dev.laplacian_by(plan, &ap, &r_at_f, &p, Some(&gpk), Some(&owners))?;
            step(plan, dev.op("k_sub", &[], &[(Ia, &div_hbya.buf), (Oa, &ap.source.buf)], &[], &[], n))?;
            // a gas: the density's response to the pressure (the matrix is not symmetric any more)
            if let Some(g) = gas.as_mut() {
                g.pressure_terms(&dev, plan, &ap, &p, &p_old, &gpk, &flux_hbya, &r_at, &r_at_f, &owners)?;
            }
            // (a transient gas has its mass in the time term: no level to pin)
            if !s.pressure_is_fixed() && !(gas.is_some() && transient) {
                step(plan, dev.op("k_pin", &[], &[(Ia, &p_old.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[], 1))?;
            }
        }
        let mut pressure_flux = Plan::new();
        dev.laplacian_flux_by(&mut pressure_flux, &corr, &r_at_f, &p, Some(&gpk), &p_before, Some(&owners))?;

        // 4. the corrected flux, the relaxed pressure, the velocity and the residuals
        let mut finish = Plan::new();
        let prelax;
        {
            let plan = &mut finish;
            match gas.as_ref() {
                Some(g) => g.finish_flux(&dev, plan, &p, &p_old, &flux_hbya, &corr, faces.closed(), &flux)?,
                None => step(plan, dev.op("k_flux_corr", &[], &[(Ia, &flux_hbya.buf), (Ib, &corr.buf), (Ic, &faces.closed().buf), (Oa, &flux.buf)], &[], &[], nf))?,
            }
            prelax = dev.op("k_prelax", &[], &[(Ia, &p_old.buf), (Oa, &p.cells.buf)], &[st.alpha_p], &[], n)?;
            plan.push(Step::Dispatch(prelax.clone()));
            plan.extend(&fresh_boundary);
            dev.grad_least_squares(plan, &p, &gtmp)?;
            dev.update_boundary(plan, &p, Some(&gtmp))?;
            force.put_on(&dev, plan, &p)?;
            force.plan(&dev, plan, &p, &gtmp, &gp)?;
            for i in 0..dims {
                step(plan, dev.op("k_ucorr", &[], &[(Ia, &hbya[i].buf), (Ib, &r_at.buf), (Ie, &gp.buf), (Oa, &u[i].cells.buf)], &[], &[i as u32], n))?;
            }
            // the closed sides hold the cells beside them to the velocity of the new fluxes
            if let Some(c) = &sides {
                c.hold(&dev, plan, beside, &flux)?;
            }
            // the continuity residual: sum |div F| over the cells and sum |F| over the faces (a gas's is of its mass flux, with the
            // density the temperature gives: made after the energy equation)
            if gas.is_none() {
                dev.divergence(plan, &flux, &divc)?;
                for (k, (src, count)) in [(&divc, n), (&flux, nf)].into_iter().enumerate() {
                    step(plan, dev.op("k_red_abs", &[], &[(Ia, &src.buf), (Oa, &partial.buf)], &[], &[], count))?;
                    step(plan, dev.op("k_red_fin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[k as u32, count.div_ceil(256) as u32], 256))?;
                }
            }
            // transient: the largest Courant number, for the step's report
            if let Some(t) = &s.transient {
                let co = dev.cell_scalar("courant")?;
                let op = dev.op("k_courant", &[Cst, Cfc, Vol], &[(Ia, &flux.buf), (Oa, &co.buf)], &[t.dt], &[], n)?;
                tr.as_mut().unwrap().dt_ops.push(op.clone());
                plan.push(Step::Dispatch(op));
                step(plan, dev.op("k_red_max", &[], &[(Ia, &co.buf), (Oa, &partial.buf)], &[], &[], n))?;
                step(plan, dev.op("k_red_maxfin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[2, n.div_ceil(256) as u32], 256))?;
            }
        }
        // the plans of the submissions of the solves
        let ub: Vec<GpuArray> = (0..dims).map(|i| boundary_scalar(&format!("u{i}-boundary-save"))).collect::<Result<_, _>>()?;
        let pb = boundary_scalar("p-boundary-save")?;
        let (mut save_u, mut restore_u, mut save_p, mut after_pressure) = (Plan::new(), Plan::new(), Plan::new(), Plan::new());
        for i in 0..dims {
            dev.copy(&mut save_u, &u[i].boundary, &ub[i])?;
            dev.copy(&mut restore_u, &ub[i], &u[i].boundary)?;
        }
        faces.look_behind(&dev, &mut save_u, &u)?;
        dev.copy(&mut save_p, &p.boundary, &pb)?;
        dev.copy(&mut after_pressure, &pb, &p.boundary)?;
        if let Some(c) = sides.as_mut() {
            c.save(&dev, &mut save_p, &force)?;
            c.restore(&dev, &mut after_pressure, &force)?;
            if let Some(t) = &tr {
                c.went(&dev, &mut save_u, &u, &t.flux_old, &p, gas.as_ref().map(|g| &g.r))?;
            }
            if c.foresees() {
                // (what is foreseen is put on the pressure's boundary values in the submissions of the momentum solves)
                dev.copy(&mut save_u, &p.boundary, &pb)?;
                c.save(&dev, &mut save_u, &force)?;
                dev.copy(&mut restore_u, &pb, &p.boundary)?;
                c.restore(&dev, &mut restore_u, &force)?;
            }
        }
        after_pressure.extend(&pressure_flux);
        after_pressure.extend(&finish);
        if let Some(g) = gas.as_mut() {
            g.build_transport(&dev, &u, &p, &flux, &res, turb.as_ref())?;
        }
        let mut g = GpuSimple {
            dev,
            u,
            p,
            flux,
            settings: st,
            linear: s.linear,
            options: GpuSimpleOptions::default(),
            turb,
            sa,
            ke,
            les,
            visc,
            gas,
            openings,
            force,
            sides,
            stress,
            brought,
            dims,
            limit_convection: s.limit_convection,
            non_orth_correctors: st.non_orth_correctors,
            profile: false,
            pressure_fixed: s.pressure_is_fixed(),
            pressure_fallback: None,
            a,
            b,
            ap,
            relax_ops,
            prelax,
            nu,
            tr,
            courant: 0.0,
            who_sends,
            assemble,
            coefficients,
            coefficients_tail,
            fresh_boundary,
            pressure_matrix,
            pressure_flux,
            finish,
            save_u,
            save_p,
            restore_u,
            after_pressure,
            res_stage: res.staging(),
            res,
            info: IterationInfo::default(),
            times: PhaseTimes::default(),
            iterations: 0,
        };
        g.set_time_terms();
        Ok(g)
    }

    /// Change the under-relaxation factors (momentum, pressure).
    pub fn set_relaxation(&mut self, alpha_u: f64, alpha_p: f64) {
        self.settings.alpha_u = alpha_u;
        self.settings.alpha_p = alpha_p;
        if let Some(t) = &self.tr {
            t.relaxed_share.set_scalars(&[1.0 - alpha_u]);
        }
        self.set_old_share();
        for op in &self.relax_ops {
            op.set_scalars(&[alpha_u]);
        }
        self.prelax.set_scalars(&[alpha_p]);
    }

    /// Change the kinematic viscosity.
    pub fn set_viscosity(&mut self, nu: f64) -> Result<(), String> {
        self.settings.nu = nu;
        if let Some(t) = self.turb.as_mut() {
            t.set_viscosity(nu);
        }
        if let Some(t) = self.sa.as_mut() {
            t.set_viscosity(nu);
        }
        if let Some(t) = self.ke.as_mut() {
            t.set_viscosity(nu);
        }
        if let Some(l) = self.les.as_mut() {
            l.set_viscosity(nu);
        }
        // a non-Newtonian fluid's face viscosity is the law's, whatever the reference value is
        if self.visc.is_some() {
            return Ok(());
        }
        if let Some(t) = self.stress.as_mut() {
            t.set_viscosity(nu);
        }
        self.nu.upload(&vec![nu; self.dev.n_faces()])
    }

    /// Replace the device's fields by those of `s` (velocity, pressure, flux), for a run that goes
    /// on from the host's state. The case must be the one this solver was made from.
    pub fn load(&mut self, s: &Simple) -> Result<(), String> {
        match (&self.tr, &s.transient) {
            (Some(_), None) => return Err("the solver is transient and the case is not: call Simple::start_transient first".into()),
            (None, Some(_)) => return Err("the case is transient and the solver was made from a steady one: make the GpuSimple after Simple::start_transient".into()),
            _ => {}
        }
        for i in 0..3 {
            self.u[i].load(&s.u[i])?;
        }
        self.p.load(&s.p)?;
        self.force.load(s)?;
        self.flux.upload(&s.flux)?;
        if let Some(o) = &self.openings {
            o.load(s)?;
        }
        if let Some(t) = self.turb.as_mut() {
            t.load(&self.dev, s)?;
        }
        if let Some(t) = self.sa.as_mut() {
            t.load(&self.dev, s)?;
        }
        if let Some(t) = self.ke.as_mut() {
            t.load(&self.dev, s)?;
        }
        if let Some(l) = self.les.as_mut() {
            l.load(&self.dev, s)?;
        }
        match (&self.visc, &s.laminar_viscosity) {
            (Some(g), Some(v)) => g.load(v)?,
            (None, None) => {}
            (Some(_), None) => return Err("the solver has a non-Newtonian viscosity and the case has none".into()),
            (None, Some(_)) => return Err("the case has a non-Newtonian viscosity and the solver was made from one without".into()),
        }
        match (self.gas.as_mut(), s.density.as_ref().is_some_and(|d| d.compressible.is_some())) {
            (Some(g), true) => g.load_state(&self.dev, s)?,
            (None, false) => {}
            (Some(_), false) => return Err("the solver has a compressible gas and the case has none".into()),
            (None, true) => return Err("the case has a compressible gas and the solver was made from one without".into()),
        }
        if let (Some(t), Some(h)) = (self.tr.as_mut(), &s.transient) {
            t.dt = h.dt;
            t.scheme = h.scheme;
            t.time = h.time;
            t.has_flux_old = h.flux_old.is_some();
            t.has_flux_old_old = h.flux_old_old.is_some();
            if let Some(f) = &h.flux_old {
                t.flux_old.upload(f)?;
            }
            if let Some(f) = &h.flux_old_old {
                t.flux_old_old.upload(f)?;
            }
        }
        self.set_time_terms();
        Ok(())
    }

    /// Give the boundary faces `first..first + v.len()` (indices among the boundary faces, [`FvMesh::n_internal`] less
    /// the face index) the velocities `v`: the values of an inlet that follow time, written before a step. The face
    /// fluxes of the step are made from them.
    pub fn set_boundary_velocity(&self, first: usize, v: &[crate::V3]) -> Result<(), String> {
        for i in 0..3 {
            let comp: Vec<f64> = v.iter().map(|x| x[i]).collect();
            self.u[i].set_boundary_range(first, &comp)?;
        }
        Ok(())
    }

    /// Copy the device's velocity, pressure and fluxes into `s`.
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        for i in 0..3 {
            self.u[i].to_host(&mut s.u[i])?;
        }
        self.p.to_host(&mut s.p)?;
        s.walls = self.force.walls.download()?;
        s.flux = self.flux.download()?;
        if let Some(t) = &self.turb {
            t.to_host(s)?;
        }
        if let Some(t) = &self.sa {
            t.to_host(s)?;
        }
        if let Some(t) = &self.ke {
            t.to_host(s)?;
        }
        if let Some(l) = &self.les {
            l.to_host(s)?;
        }
        if let (Some(g), Some(v)) = (&self.visc, s.laminar_viscosity.as_mut()) {
            g.to_host(v)?;
            // the turbulence model sees the viscosity of the last update, as the host's transport step leaves it
            s.sync_turbulence_viscosity();
        }
        if let Some(g) = &self.gas {
            g.to_host(s)?;
        }
        if let Some(t) = &self.tr {
            let level = |has: bool, a: &GpuArray| -> Result<Option<Vec<f64>>, String> { if has { a.download().map(Some) } else { Ok(None) } };
            s.transient = Some(Transient { dt: t.dt, scheme: t.scheme, time: t.time, flux_old: level(t.has_flux_old, &t.flux_old)?, flux_old_old: level(t.has_flux_old_old, &t.flux_old_old)? });
        }
        Ok(())
    }

    /// Add the fields at the end of the step just made to the time statistics `stats` (mean and second moments of the
    /// velocity and the pressure, [`TimeStatistics::add`](crate::stats::TimeStatistics::add) with the time and time
    /// step the solver is at): the velocity and pressure are read back (one wait, four cell arrays) and added on the
    /// host by the CPU's own code, so the statistics are the CPU's arithmetic on the device's fields. That is the simple
    /// way to it, and the cost is one read-back per sample: next to a step it is small, and `every` steps of a run can
    /// be skipped by calling this less often (a step of a statistic is weighted by the time step, so a sample every
    /// few steps is a coarser sampling of the same average). Accumulating on the device would save the read-back, not
    /// the arithmetic, which is trivial next to a step.
    pub fn add_statistics(&self, stats: &mut crate::stats::TimeStatistics) -> Result<(), String> {
        let t = self.tr.as_ref().ok_or("the solver is not transient: there is no time to average over")?;
        let u = self.velocity()?;
        let p = self.pressure()?;
        stats.add(t.time, t.dt, [&u[0], &u[1], &u[2]], &p);
        Ok(())
    }

    /// The operators and the uploaded mesh, to make another solver on them ([`GpuSimple::from_device`]:
    /// a case that goes from a steady start to a transient run, with [`GpuSimple::to_host`] and
    /// [`Simple::start_transient`] between, keeps the mesh, the compiled kernels and the workspace).
    pub fn into_device(self) -> FvDevice {
        self.dev
    }

    /// The cell values of the velocity components (read back).
    pub fn velocity(&self) -> Result<[Vec<f64>; 3], String> {
        Ok([self.u[0].cells.download()?, self.u[1].cells.download()?, self.u[2].cells.download()?])
    }

    /// The cell values of the pressure (read back).
    pub fn pressure(&self) -> Result<Vec<f64>, String> {
        self.p.cells.download()
    }

    /// The viscosity of the momentum flux on every face as the last iteration's momentum matrices had it:
    /// ν, or with a turbulence model ν + ν_t (read back).
    pub fn face_viscosity(&self) -> Result<Vec<f64>, String> {
        self.nu.download()
    }

    /// The face fluxes (read back).
    pub fn face_flux(&self) -> Result<Vec<f64>, String> {
        self.flux.download()
    }

    /// The matrix of the momentum equation of component `i` (before the pressure gradient is put in
    /// its source), as the last iteration left it.
    pub fn momentum_matrix(&self, i: usize) -> &DeviceMatrix {
        &self.a[i]
    }

    /// The pressure matrix of the last corrector.
    pub fn pressure_matrix(&self) -> &DeviceMatrix {
        &self.ap
    }

    /// Whether a pressure outlet fixes the pressure (otherwise its level is pinned in cell 0).
    pub fn pressure_is_fixed(&self) -> bool {
        self.pressure_fixed
    }

    /// What the linear solvers of the last iteration did.
    pub fn last_iteration(&self) -> IterationInfo {
        self.info
    }

    /// Wall time of the phases of the last iteration (zero unless [`GpuSimple::profile`] is set).
    pub fn phase_times(&self) -> PhaseTimes {
        self.times
    }

    /// Outer iterations made.
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    // ---- transient runs ---------------------------------------------------------------------------

    /// Whether the solver steps in time (it was made from a case with [`Simple::start_transient`]).
    pub fn is_transient(&self) -> bool {
        self.tr.is_some()
    }

    /// The time step, the scheme and the time of a transient solver.
    pub fn time_stepping(&self) -> Option<(f64, TimeScheme, f64)> {
        self.tr.as_ref().map(|t| (t.dt, t.scheme, t.time))
    }

    /// The largest cell Courant number of the last iteration's fluxes (`Simple::courant`, made on the
    /// device by the iteration; zero for a steady solver).
    pub fn courant(&self) -> f64 {
        self.courant
    }

    fn transient_state(&mut self) -> Result<&mut TimeState, String> {
        self.tr.as_mut().ok_or_else(|| "the solver is not transient: make it from a case with Simple::start_transient".to_string())
    }

    /// Write the constants of `k_old_diag`: the relaxation, and the coefficient of the time term.
    fn set_old_share(&self) {
        if let Some(t) = &self.tr {
            let (c0, ..) = ddt_coefficients(t.scheme, self.u[0].has_old_old);
            t.old_diag.set_scalars(&[self.settings.alpha_u, c0 / t.dt]);
            if let Some(op) = &self.brought {
                op.set_scalars(&[c0 / t.dt]);
            }
            if let Some(c) = &self.sides {
                c.set_time(t.dt, t.time == 0.0);
            }
        }
    }

    /// Write the constants that depend on the time step, the scheme and the old levels the fields have
    /// now into the ops: the time terms of the momentum (and turbulence) matrices, the Rhie-Chow term's
    /// coefficient and the levels it uses. Called wherever those change.
    fn set_time_terms(&mut self) {
        self.set_old_share();
        let Some(t) = self.tr.as_mut() else { return };
        for (i, d) in &t.ddt {
            d.set(t.dt, t.scheme, 1.0, self.u[*i].has_old_old);
        }
        for op in &t.dt_ops {
            op.set_scalars(&[t.dt]);
        }
        if let Some(tb) = &self.turb {
            tb.set_time(t.dt, t.scheme);
        }
        if let Some(tb) = &self.sa {
            tb.set_time(t.dt, t.scheme);
        }
        if let Some(tb) = &self.ke {
            tb.set_time(t.dt, t.scheme);
        }
        // ∂/∂t ≈ (c0 φ − c1 φ_old + c2 φ_oldold) / Δt: the Rhie-Chow term carries the old flux of each level
        // that has one, with c1 and −c2 (the second only for BDF2 with two levels)
        let (_, c1, c2) = ddt_coefficients(t.scheme, self.u[0].has_old_old);
        for (l, (c, has)) in [(c1, t.has_flux_old), (-c2, t.has_flux_old_old)].into_iter().enumerate() {
            t.rc_active[l] = has && c != 0.0;
            t.rc_level[l].1.set_scalars(&[c]);
        }
        // a gas: the density's levels, the pressure's and the temperature's time terms
        if let Some(g) = self.gas.as_mut() {
            g.set_time(t.dt, t.scheme, &self.u, &self.p, t.rc_active);
        }
    }

    /// Change the time step of a transient run, as [`Simple::set_dt`]: a new step drops the old levels
    /// (the velocity's, k's and ω's old level, the old flux), so the next step is Euler's whatever the
    /// scheme.
    pub fn set_dt(&mut self, dt: f64) -> Result<(), String> {
        let t = self.transient_state()?;
        if t.dt != dt {
            t.dt = dt;
            t.has_flux_old = false;
            for f in self.u.iter_mut() {
                f.has_old = false;
            }
            if let Some(g) = self.gas.as_mut() {
                g.drop_old(&mut self.p);
            }
            if let Some(tb) = self.turb.as_mut() {
                tb.drop_old();
            }
            if let Some(tb) = self.sa.as_mut() {
                tb.drop_old();
            }
            if let Some(tb) = self.ke.as_mut() {
                tb.drop_old();
            }
        }
        self.set_time_terms();
        Ok(())
    }

    /// Start a time step as [`Simple::begin_step`]: the current velocity, k, ω and fluxes become the old
    /// time level, the old one the old-old. One submission, no wait (the copies run on the device
    /// before the step's first iteration). Follow with [`GpuSimple::try_iterate`] (one outer
    /// iteration each) and [`GpuSimple::end_step`].
    pub fn begin_step(&mut self) -> Result<(), String> {
        self.transient_state()?;
        let mut plan = Plan::new();
        {
            let t = self.tr.as_mut().unwrap();
            if t.has_flux_old {
                self.dev.copy(&mut plan, &t.flux_old, &t.flux_old_old)?;
            }
            t.has_flux_old_old = t.has_flux_old;
            self.dev.copy(&mut plan, &self.flux, &t.flux_old)?;
            t.has_flux_old = true;
        }
        for f in self.u.iter_mut() {
            self.dev.store_old_plan(&mut plan, f)?;
        }
        if let Some(g) = self.gas.as_mut() {
            g.begin_step(&self.dev, &mut plan, &mut self.p)?;
        }
        if let Some(tb) = self.turb.as_mut() {
            tb.store_old(&self.dev, &mut plan)?;
        }
        if let Some(tb) = self.sa.as_mut() {
            tb.store_old(&self.dev, &mut plan)?;
        }
        if let Some(tb) = self.ke.as_mut() {
            tb.store_old(&self.dev, &mut plan)?;
        }
        self.set_time_terms();
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| {
            self.dev.run(&plan);
            Ok(())
        })
    }

    /// Finish a time step; returns the new time ([`Simple::end_step`]).
    pub fn end_step(&mut self) -> Result<f64, String> {
        let t = self.transient_state()?;
        t.time += t.dt;
        Ok(t.time)
    }

    /// Advance one time step: up to `max_outer` outer iterations, stopping early when all initial
    /// residuals are below `tol` ([`Simple::step`]).
    pub fn step(&mut self, max_outer: usize, tol: f64) -> Result<StepReport, String> {
        self.begin_step()?;
        let (mut first, mut last, mut outer) = (None, None, 0);
        for _ in 0..max_outer.max(1) {
            let r = self.try_iterate()?;
            outer += 1;
            first.get_or_insert(r);
            last = Some(r);
            if r.below(self.dims, tol) {
                break;
            }
        }
        let time = self.end_step()?;
        Ok(StepReport { time, outer_iterations: outer, first: first.unwrap(), last: last.unwrap(), courant: self.courant })
    }

    /// The steps that make HbyA's flux, in the order of [`Simple::iterate`]: HbyA and its face flux, a
    /// transient run's old-flux terms (for the levels it has now), the divergence and the face
    /// coefficient of the pressure equation.
    fn coefficients_plan(&self) -> Plan {
        let mut p = self.coefficients.clone();
        if let Some(t) = &self.tr {
            if t.rc_active.iter().any(|&a| a) {
                p.extend(&t.rc_common);
            }
            for (l, (plan, _)) in t.rc_level.iter().enumerate() {
                if t.rc_active[l] {
                    p.extend(plan);
                    // a gas: the share of the density's level, with the flux of the old velocity this level just made
                    if let Some(g) = &self.gas {
                        g.extend_level(&mut p, l);
                    }
                }
            }
            if self.settings.alpha_u < 1.0 {
                p.extend(&t.relaxed[1]);
            }
        }
        p.extend(&self.coefficients_tail);
        p
    }

    /// From which side the stream comes over the sharp edges, in a relaxed run in time what the fluxes have over the velocity the iteration starts from (before the
    /// assembly gives that velocity new boundary values), and the assembly of the momentum matrices.
    fn momentum_plan(&self) -> Plan {
        let mut p = self.who_sends.clone();
        if let Some(t) = self.tr.as_ref().filter(|_| self.settings.alpha_u < 1.0) {
            p.extend(&t.relaxed[0]);
        }
        p.extend(&self.assemble[self.limit_convection as usize]);
        p
    }

    /// The plans of an iteration in the order they run, for timing kernel by kernel
    /// ([`FvDevice::time_steps`]; the matrix terms add to what they find: timing is not a result).
    pub fn plans(&self) -> Vec<(&'static str, Plan)> {
        let mut v = vec![
            ("momentum matrices", self.momentum_plan()),
            ("HbyA and flux", self.coefficients_plan()),
            ("pressure matrix", self.pressure_matrix.clone()),
            ("pressure flux", self.pressure_flux.clone()),
            ("correction and residuals", self.finish.clone()),
        ];
        if let Some(t) = &self.turb {
            v.extend(t.plans());
        }
        if let Some(t) = &self.sa {
            v.extend(t.plans());
        }
        if let Some(t) = &self.ke {
            v.extend(t.plans());
        }
        if let Some(l) = &self.les {
            v.extend(l.plans());
        }
        if let Some(g) = &self.gas {
            v.extend(g.plans());
        }
        v
    }

    /// Iterate until all residuals are below `tol` or `max_iter` iterations have run, as
    /// [`Simple::solve`]: returns the iterations made and the last residuals. `log` sees every
    /// iteration's residuals.
    pub fn solve(&mut self, tol: f64, max_iter: usize, mut log: impl FnMut(usize, &Residuals)) -> Result<(usize, Residuals), String> {
        let mut r = Residuals { u: [1.0; 3], p: 1.0, continuity: 1.0, turbulence: [0.0; 2], scalars: 0.0 };
        for it in 1..=max_iter {
            r = self.try_iterate()?;
            log(it, &r);
            if r.below(self.dims, tol) {
                return Ok((it, r));
            }
        }
        Ok((max_iter, r))
    }

    /// One SIMPLEC outer iteration; panics on a device error (use [`GpuSimple::try_iterate`] to
    /// get it as an error and fall back to the CPU).
    pub fn iterate(&mut self) -> Residuals {
        match self.try_iterate() {
            Ok(r) => r,
            Err(e) => panic!("GPU iteration failed: {e}"),
        }
    }

    fn phase(&self, t: &mut Instant, slot: impl FnOnce(&mut PhaseTimes) -> &mut f64, times: &mut PhaseTimes) {
        if self.profile {
            self.dev.wait();
            *slot(times) += t.elapsed().as_secs_f64();
            *t = Instant::now();
        }
    }

    /// One SIMPLEC outer iteration, with a device error returned.
    pub fn try_iterate(&mut self) -> Result<Residuals, String> {
        let ctx = self.dev.ctx.clone();
        ctx.guarded(|| self.iterate_inner())
    }

    /// The pressure solve of one corrector, with its matrix's assembly `matrix` before it and, after
    /// the last one, the corrected flux, pressure and velocity and the residual sums after it, in the
    /// submissions of the solve (`merged`; the plans are idempotent: see [`SolveAround`]).
    /// `Some(sums)` when the correction has been made.
    fn solve_pressure(&mut self, matrix: &Plan, last: bool, merged: bool) -> Result<(SolveInfo, Option<Vec<f64>>), String> {
        let c = self.linear.pressure;
        // a gas's pressure matrix is not symmetric: BiCGStab, and the residual sums wait for the energy equation
        let gas = self.gas.is_some();
        let method = if gas {
            DeviceMethod::BiCgStab
        } else if self.pressure_fallback.is_some() {
            DeviceMethod::Pcg
        } else {
            self.options.pressure
        };
        let mut before = matrix.clone();
        before.extend(&self.save_p);
        let around = SolveAround { before: merged.then_some(&before), after: (merged && last).then_some(&self.after_pressure), read: if merged && last && !gas { &[(&self.res, &self.res_stage)] } else { &[] } };
        let job = |m| SolveJob { a: &self.ap, x: &self.p.cells, method: m, c };
        let (mut infos, mut read) = match self.dev.solve_with(&[job(method)], &around) {
            Err(e) if method.is_amg() => {
                self.pressure_fallback = Some(e);
                self.dev.solve_with(&[job(DeviceMethod::Pcg)], &around)?
            }
            r => r?,
        };
        Ok((infos.remove(0), if read.is_empty() { None } else { Some(read.remove(0)) }))
    }

    fn iterate_inner(&mut self) -> Result<Residuals, String> {
        if self.tr.is_some() && !self.u.iter().all(|f| f.has_old) {
            return Err("a transient iteration needs the old time level: call begin_step first".into());
        }
        let mut times = PhaseTimes::default();
        let mut t = Instant::now();
        let dims = self.dims;
        let mut info = IterationInfo::default();

        // The plans run in the submissions of the solves around them (the assembly of the matrices
        // before the momentum solves, the coefficients after them, ...), so an iteration is three
        // waits for the host when the solves' first blocks are enough; profiling runs them apart.
        let merged = !self.profile;

        // 1. momentum predictor
        let mut plan = self.momentum_plan();
        plan.extend(&self.save_u);
        if !merged {
            self.dev.run(&plan);
            self.phase(&mut t, |x| &mut x.momentum_assembly, &mut times);
        }
        let mut res_u = [0.0; 3];
        let jobs: Vec<SolveJob> = (0..dims).map(|i| SolveJob { a: &self.b[i], x: &self.u[i].cells, method: self.options.momentum, c: self.linear.momentum }).collect();
        let after_momentum = {
            let mut p = self.restore_u.clone();
            p.extend(&self.coefficients_plan());
            p
        };
        let around = SolveAround { before: merged.then_some(&plan), after: merged.then_some(&after_momentum), read: &[] };
        let rs = self.dev.solve_with(&jobs, &around)?.0;
        for (i, r) in rs.iter().enumerate() {
            res_u[i] = r.initial_residual;
            info.momentum_iterations[i] = r.iterations;
        }
        self.phase(&mut t, |x| &mut x.momentum_solve, &mut times);

        // 2. HbyA, r_at, the flux of HbyA
        if !merged {
            let plan = self.coefficients_plan();
            self.dev.run(&plan);
            self.phase(&mut t, |x| &mut x.coefficients, &mut times);
        }

        // 3. the pressure equation
        let mut res_p = 0.0;
        let last = self.non_orth_correctors.min(7);
        let mut sums = None;
        for k in 0..=last {
            let mut matrix = if k > 0 { self.fresh_boundary.clone() } else { Plan::new() };
            matrix.extend(&self.pressure_matrix);
            if !merged {
                self.dev.run(&matrix);
                self.phase(&mut t, |x| &mut x.pressure_assembly, &mut times);
            }
            let (r, s) = self.solve_pressure(&matrix, k == last, merged)?;
            sums = s;
            info.pressure_iterations[k] = r.iterations;
            info.pressure_solves += 1;
            if k == 0 {
                res_p = r.initial_residual;
            }
            if k == last && !merged {
                let plan = self.pressure_flux.clone();
                self.dev.run(&plan);
            }
            self.phase(&mut t, |x| &mut x.pressure_solve, &mut times);
        }

        // 4. correction
        let gas = self.gas.is_some();
        let mut sums = match sums {
            Some(s) => s,
            None => {
                // (a gas has made the correction in the solve's submissions, and leaves the sums to the energy equation)
                if !(merged && gas) {
                    let plan = self.finish.clone();
                    self.dev.run(&plan);
                }
                if gas {
                    vec![0.0; 3]
                } else {
                    self.res.download()?
                }
            }
        };
        self.phase(&mut t, |x| &mut x.correction, &mut times);
        // 4b. a gas: the state it takes from the corrected pressure and the temperature's source (the turbulence model, next, sees the
        // viscosity of this state; the density and the energy follow it, as on the host)
        let mut res_s = 0.0;
        if gas {
            self.gas_state()?;
        }

        // 5. turbulence, with the new fluxes and velocities
        let mut res_t = [0.0; 2];
        if let Some(tb) = self.turb.as_mut() {
            res_t = tb.step(&mut self.dev)?;
            self.phase(&mut t, |x| &mut x.turbulence, &mut times);
        } else if let Some(tb) = self.sa.as_mut() {
            res_t = tb.step(&mut self.dev)?;
            self.phase(&mut t, |x| &mut x.turbulence, &mut times);
        } else if let Some(tb) = self.ke.as_mut() {
            res_t = tb.step(&mut self.dev)?;
            self.phase(&mut t, |x| &mut x.turbulence, &mut times);
        } else if let Some(l) = self.les.as_mut() {
            res_t = l.step(&mut self.dev)?;
            self.phase(&mut t, |x| &mut x.turbulence, &mut times);
        }

        // 6. a gas: the temperature (with the eddy viscosity of the update just made) and the density, with the continuity residual of
        // the mass flux they leave
        if gas {
            res_s = self.gas_energy()?;
            sums = self.res.download()?;
            self.phase(&mut t, |x| &mut x.energy, &mut times);
        }
        let total = sums[1] * 0.5 + 1e-300;
        if self.tr.is_some() {
            self.courant = sums[2];
        }
        self.info = info;
        self.times = times;
        self.iterations += 1;
        Ok(Residuals { u: res_u, p: res_p, continuity: sums[0] / total, turbulence: res_t, scalars: res_s })
    }
}
