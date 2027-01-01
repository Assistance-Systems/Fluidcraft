//! The realizable k-ε turbulence model with the two-layer wall treatment on the device: [`GpuKe`].
//!
//! [`RealizableKEpsilon::update`](crate::turbulence::rke::RealizableKEpsilon) and the wall state it rests on
//! ([`WallState::update`](crate::turbulence::WallState::update), Spalding's law of the wall), step for step, on fields that stay on
//! the device. A sibling of [`GpuTurbulence`](super::GpuTurbulence) (k and ω) and [`GpuSa`](super::GpuSa) (ν̃): it shares their kernels of
//! the wall state (`k_t_wall_du`, `k_t_wall_state`, the velocity gradients, the operators of the matrices, the freezing of the held
//! cells and the face viscosity ν + ν_t of the momentum equations). One [`GpuKe::step`] is `Turbulence::update` of the CPU after a
//! SIMPLEC iteration's flux and velocity correction. Unlike SST's two equations, which do not depend on each other, the ε equation is
//! made from the k just solved, so the update has two solves in turn:
//!
//! 1. the velocity gradients (least squares, boundary values of the patches that are not fixed from them, the gradient again) and the
//!    invariants S² = 2 S_ij S_ij, Ω² = 2 W_ij W_ij and W = S_ij S_jk S_ki / (S_mn S_mn)^(3/2) of the trace-free strain, which the
//!    realizable C_μ is made from (`k_ke_inv`);
//! 2. the wall state of every wall face ([`WallTreatment`]: the sublayer's `√(ν u_t/d)` with `LowYPlus`, Spalding's law solved by
//!    Newton's method otherwise) and, per cell next to a wall, the mean over its wall faces of the wall law's velocity gradient, 1/(κ d)
//!    and the productions per √k (`k_ke_wall`); with a wall law the cells there take C_μ from that gradient as simple shear;
//! 3. the k equation assembled with the device operators (limited-linear convection by the latest flux, diffusion with the
//!    non-orthogonal correction, the explicit parts that take more out of a cell than they put in linearised in the cell value, the time
//!    term of a transient run, the production from the wall law in the cells next to walls and the dissipation linearised about the
//!    current k with the implicit coefficient max(ε/k, dε/dk) of the near-wall layer, implicit under-relaxation) and solved by BiCGStab to
//!    a tenth of the initial residual (the CPU's controls, which can be changed); the floor of k;
//! 4. from the new k the two layers: the blend λ (Jongen's, under-relaxed by a half from the last update's), ε and ν_t of Wolfstein's
//!    near-wall model; the cells next to walls hold ε at the near-wall layer's (with wall functions at C_μ^(3/4) k^(3/2)/(κ y));
//! 5. the ε equation: the same operators (without the linearisation of the explicit parts, as the CPU's `solve_blended`), the time term,
//!    the sources C1 S ε and C2 ε²/(k + √(νε)) with C1 = max(0.43, η/(η + 5)), the blend in the matrix (the couplings and the source of
//!    cell c scaled by λ_c, (1 − λ_c) a_c ε_2layer,c added to the source), implicit under-relaxation, the held cells frozen; solved the same way
//!    as k, the floor of ε;
//! 6. the eddy viscosity ν_t = λ C_μ k²/ε + (1 − λ) ν_t,2layer with the realizable C_μ.
//!
//! The k solve runs with the assembly of its matrix before it, the ε solve with steps 4 and 5 before it and step 6 after it, in the same
//! submissions. (Step 6 is a function of the solution only: it is repeated after each block of iterations and only the last run counts, see
//! [`SolveAround`].)
//!
//! The momentum equations take `ν + ν_t` on the faces (the linear interpolation of the cells' values, the owner's on boundary faces, the
//! wall treatment's ν_w on wall faces) from [`GpuKe::viscosity_step`], the first step of every iteration's momentum plan. The wall
//! distance is the CPU's, uploaded with the case.
//!
//! # Arithmetic
//!
//! The arithmetic is the CPU's, operation for operation, except for the functions a 64-bit shader does not have: [`prelude`](super::turb::prelude)
//! writes `exp`, `log`, `tanh`, `atan2`, and for C_μ an `acos` (from `atan2`, `√((1 − x)(1 + x))` keeping the digits near ±1) and a `cos`
//! (Taylor series on [0, π/3]); the `1 − exp(−x)` of Wolfstein's lengths is written as `−expm1(−x)` with a series for small arguments.
//! The tests compare the iteration histories and fields with the CPU's.
//!
//! # Not on the device
//!
//! The other k-ε models (standard, RNG, with Kato–Launder production, the elliptic-blending model), the curvature correction, QCR and
//! rough walls ([`Turbulence::gpu_blockers`](crate::turbulence::Turbulence::gpu_blockers) names them), a non-Newtonian fluid with this
//! model (the model takes the molecular viscosity of every cell and wall face there; the constructor returns an error), and the
//! free-surface and two-fluid solvers.

#![allow(clippy::needless_range_loop)]

use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{Ddt, FvDevice, Op, Plan, SolveAround, SolveJob, Step};
use super::krylov::DeviceMethod;
use super::turb::treatment_code;
use super::viscosity::GpuViscosity;
use crate::ops::{Convection, TimeScheme};
use crate::simple::Simple;
use crate::solve::{Controls, SolveInfo};
use crate::turbulence::rke::RealizableKEpsilon;
use crate::turbulence::wall::B;
use crate::turbulence::{Turbulence, WallTreatment, C_MU, KAPPA, ROW_LIMIT};

/// Realizable k-ε on the device: the fields, the wall state and the plans of one update.
pub struct GpuKe {
    /// Turbulent kinetic energy and its dissipation rate, with their boundary values and conditions.
    pub k: GpuField,
    pub epsilon: GpuField,
    /// Eddy viscosity ν_t (cells).
    pub nut: GpuArray,
    /// The realizable C_μ of the last update (cells).
    pub c_mu: GpuArray,
    /// The two-layer blend λ of the last update (cells): 0 near walls, 1 away from them (and with wall functions).
    pub lambda: GpuArray,
    /// Wall distance of every cell.
    pub y: GpuArray,
    /// S², Ω² and W of the last update (cells; in the cells next to walls with a wall law those of simple shear at the wall law's gradient).
    pub s2: GpuArray,
    pub w2: GpuArray,
    pub w3: GpuArray,
    /// The wall state of the last update, one number per boundary face (zero, or ν for `wall_nu`, on the faces that are not
    /// walls): friction velocity, y⁺, the viscosity of the momentum flux, the speed along the wall of the first cell.
    pub wall_u_tau: GpuArray,
    pub wall_y_plus: GpuArray,
    pub wall_nu: GpuArray,
    pub wall_u_t: GpuArray,
    /// 1 on the faces of wall patches, 0 on the others (one number per boundary face).
    pub wall_mask: GpuArray,
    /// 1 on the wall faces that say what the turbulence of their cell is ([`WallFace::governs`](crate::turbulence::WallFace::governs)), 0 on the others.
    governs: GpuArray,
    /// The controls of the linear solves of k and ε (the CPU's: a tenth of the initial residual, at most 200 iterations).
    pub controls: Controls,
    /// The initial residuals of the last k and ε solves.
    pub residuals: [f64; 2],
    /// What the last k and ε solves did (iterations, final residual).
    pub solves: [Option<SolveInfo>; 2],
    /// The velocity gradients, one cell vector per component (as of the last update), and the gradients of k and ε.
    pub grad_u: [GpuArray; 3],
    pub grad_k: GpuArray,
    pub grad_epsilon: GpuArray,
    pub k_matrix: DeviceMatrix,
    pub epsilon_matrix: DeviceMatrix,
    pub treatment: WallTreatment,
    alpha: f64,
    nu: f64,
    /// ν and the constants of the near-wall layer, what the kernels that need them have as their scalars.
    consts: Vec<f64>,
    relax: Vec<Op>,
    nu_ops: Vec<Op>,
    /// The time terms of the k and ε equations (in that order) when the case is transient.
    ddts: Vec<Ddt>,
    plan_a: Plan,
    plan_mid: Plan,
    plan_b: Plan,
    wall_faces: Vec<usize>,
}

impl GpuKe {
    /// The model of `s` on the device: k, ε, ν_t, λ, the wall distance and the wall state are those of the host's case, the
    /// equations use the velocity components `u` and the face flux `flux` of the flow solver (buffers the plans are bound to).
    /// `Err` for what the device does not have ([`Turbulence::gpu_blockers`]).
    pub fn new(dev: &FvDevice, s: &Simple, u: &[GpuField; 3], flux: &GpuArray, visc: Option<&GpuViscosity>) -> Result<GpuKe, String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        if visc.is_some() {
            return Err("the GPU solver does not have: the realizable k-ε model with a non-Newtonian fluid (the model takes the viscosity of every cell and wall face from the CPU's law; use k-ω SST or run the case on the CPU)".into());
        }
        Self::build(dev, t, s.settings.nu, s.transient.as_ref().map(|tr| (tr.dt, tr.scheme)), u, flux)
    }

    fn build(dev: &FvDevice, t: &Turbulence, nu: f64, time: Option<(f64, TimeScheme)>, u: &[GpuField; 3], flux: &GpuArray) -> Result<GpuKe, String> {
        let blockers = t.gpu_blockers();
        if !blockers.is_empty() {
            return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
        }
        let ke = t.rke().ok_or("the turbulence model is not the realizable k-ε model")?;
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let ctx = dev.ctx.clone();
        let prec = dev.prec;
        let ni = dev.n_internal();
        let k = dev.field_from(&ke.k)?;
        let epsilon = dev.field_from(&ke.epsilon)?;
        let nut = dev.cell_scalar("nut")?;
        let c_mu = dev.cell_scalar("c-mu")?;
        let lambda = dev.cell_scalar("two-layer-blend")?;
        let lambda_new = dev.cell_scalar("two-layer-blend-new")?;
        let eps_2l = dev.cell_scalar("epsilon-near-wall-layer")?;
        let nut_2l = dev.cell_scalar("nut-near-wall-layer")?;
        let y = dev.cell_scalar("wall-distance")?;
        let s2 = dev.cell_scalar("strain-squared")?;
        let w2 = dev.cell_scalar("vorticity-squared")?;
        let w3 = dev.cell_scalar("strain-invariant")?;
        let boundary = |label: &str| GpuArray::new(&ctx, prec, label, nb, 1);
        let wall_mask = boundary("wall-mask")?;
        let governs = boundary("wall-governs")?;
        let wall_u_tau = boundary("wall-u-tau")?;
        let wall_y_plus = boundary("wall-y-plus")?;
        let wall_nu = boundary("wall-nu")?;
        let wall_u_t = boundary("wall-u-t")?;
        let wall_faces: Vec<usize> = t.wall.faces.iter().map(|w| w.face - ni).collect();
        let grad_u = [dev.cell_vector("grad-ux")?, dev.cell_vector("grad-uy")?, dev.cell_vector("grad-uz")?];
        let grad_k = dev.cell_vector("grad-k")?;
        let grad_e = dev.cell_vector("grad-epsilon")?;
        let k_matrix = dev.matrix()?;
        let epsilon_matrix = dev.matrix()?;
        let plain = dev.cell_scalar("plain-source")?;
        // the coefficients of the equation being made without its sinks, and what its rows are scaled by (`tame_rows`)
        let own = dev.cell_scalar("own-coefficients")?;
        let share = dev.cell_scalar("row-shares")?;
        let gam_k = dev.cell_scalar("gamma-k")?;
        let gam_e = dev.cell_scalar("gamma-epsilon")?;
        let gam_kf = dev.face_scalar("gamma-k-face")?;
        let gam_ef = dev.face_scalar("gamma-epsilon-face")?;
        let held = dev.cell_scalar("held-cells")?;
        let shear = dev.cell_scalar("wall-law-shear")?;
        let inv_ky = dev.cell_scalar("inverse-kappa-d")?;
        let p_all = dev.cell_scalar("wall-production-all")?;
        let p_log = dev.cell_scalar("wall-production-log")?;
        let wdu = GpuArray::new(&ctx, prec, "wall-velocity-difference", nb, 3)?;

        let mut tb = GpuKe {
            k,
            epsilon,
            nut,
            c_mu,
            lambda,
            y,
            s2,
            w2,
            w3,
            wall_u_tau,
            wall_y_plus,
            wall_nu,
            wall_u_t,
            wall_mask,
            governs,
            controls: crate::turbulence::TRANSPORT_CONTROLS,
            residuals: [0.0; 2],
            solves: [None; 2],
            grad_u,
            grad_k,
            grad_epsilon: grad_e,
            k_matrix,
            epsilon_matrix,
            treatment: t.wall.treatment,
            alpha: ke.alpha,
            nu,
            consts: Vec::new(),
            relax: Vec::new(),
            nu_ops: Vec::new(),
            ddts: Vec::new(),
            plan_a: Plan::new(),
            plan_mid: Plan::new(),
            plan_b: Plan::new(),
            wall_faces,
        };
        tb.upload_host_state(t, ke, ni)?;
        tb.y.upload(&t.y)?;
        tb.c_mu.upload(&ke.c_mu)?;

        // [ν, exp(-κ B), c_l, A_ε, C_μ^(1/4), C_μ^(3/4), artanh(0.98)]: the constants of the host's near-wall layer, made by the host
        let c_l = KAPPA * C_MU.powf(-0.75);
        let consts = vec![nu, (-KAPPA * B).exp(), c_l, 2.0 * KAPPA * C_MU.powf(-0.75), C_MU.powf(0.25), C_MU.powf(0.75), 0.98f64.atanh()];
        tb.consts = consts.clone();
        let transient = time.is_some();
        let code = treatment_code(t.wall.treatment);
        let two_layer = t.wall.treatment != WallTreatment::WallFunctions;
        let scheme: Convection = t.convection;
        let spare = dev.spare_slopes()?;
        let mut nu_ops: Vec<Op> = Vec::new();
        let mut ddts: Vec<Ddt> = Vec::new();
        let mut a = Plan::new();
        let mut mid = Plan::new();
        let mut b = Plan::new();
        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        // the wall production of the treatment: the whole wall layer's (all y+) or the standard wall function's
        let wall_prod = if t.wall.treatment == WallTreatment::WallFunctions { &p_log } else { &p_all };
        {
            let plan = &mut a;
            // 1. the velocity gradients with the boundary values from them, and the invariants
            dev.look_beside_walls(plan, [&u[0], &u[1], &u[2]], 3, &tb.grad_u[0])?;
            for i in 0..3 {
                dev.grad_least_squares(plan, &u[i], &tb.grad_u[i])?;
                dev.take_walls_off(plan, i, &tb.grad_u[i])?;
                dev.update_boundary(plan, &u[i], Some(&tb.grad_u[i]))?;
                dev.grad_least_squares_again(plan, &u[i], &tb.grad_u[i])?;
            }
            step(plan, dev.op("k_ke_inv", &[], &[(Ia, &tb.grad_u[0].buf), (Ib, &tb.grad_u[1].buf), (Ic, &tb.grad_u[2].buf), (Oa, &tb.s2.buf), (Ob, &tb.w2.buf), (Oc, &tb.w3.buf)], &[], &[], n))?;
            // 2. the wall state, the wall law's values in the cells next to walls
            for i in 0..3 {
                step(
                    plan,
                    dev.op("k_t_wall_du", &[Own, Sf, Dlt], &[(Ia, &tb.wall_mask.buf), (Ib, &u[i].cells.buf), (Ic, &u[i].boundary.buf), (Ie, &tb.grad_u[i].buf), (Oa, &wdu.buf)], &[], &[i as u32], nb),
                )?;
            }
            let op = dev.op(
                "k_t_wall_state",
                &[Sf, Dlt],
                &[(Ia, &tb.wall_mask.buf), (Ib, &wdu.buf), (Oa, &tb.wall_u_tau.buf), (Ob, &tb.wall_y_plus.buf), (Oc, &tb.wall_nu.buf), (Od, &tb.wall_u_t.buf)],
                &[nu, consts[1]],
                &[code],
                nb,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            let op = dev.op(
                "k_ke_wall",
                &[Cst, Cfc, Sf, Dlt],
                &[(Ia, &tb.governs.buf), (Ib, &tb.wall_u_tau.buf), (Ic, &tb.wall_u_t.buf), (Oa, &held.buf), (Ob, &shear.buf), (Oc, &inv_ky.buf), (Od, &p_all.buf), (Oe, &p_log.buf)],
                &consts,
                &[],
                n,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            if t.wall.treatment != WallTreatment::LowYPlus {
                step(plan, dev.op("k_ke_wall_inv", &[], &[(Ia, &held.buf), (Ib, &shear.buf), (Oa, &tb.s2.buf), (Ob, &tb.w2.buf), (Oc, &tb.w3.buf)], &[], &[], n))?;
            }
            // 3. k: the gradient (boundary values from it), the diffusivities, the matrix and its sources
            dev.grad_least_squares(plan, &tb.k, &tb.grad_k)?;
            dev.update_boundary(plan, &tb.k, Some(&tb.grad_k))?;
            dev.carry_in(plan, &tb.k, flux, &t.wall.patches)?;
            dev.grad_least_squares_again(plan, &tb.k, &tb.grad_k)?;
            let op = dev.op("k_ke_gam", &[], &[(Ia, &tb.nut.buf), (Oa, &gam_k.buf), (Ob, &gam_e.buf)], &[nu], &[], n)?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            dev.interpolate(plan, &gam_k, &gam_kf)?;
            let along = dev.along_layers(plan, &tb.k, &tb.grad_k, &spare)?;
            dev.zero_matrix(plan, &tb.k_matrix);
            dev.convection(plan, &tb.k_matrix, flux, &tb.k, scheme, Some(along))?;
            dev.laplacian(plan, &tb.k_matrix, &gam_kf, &tb.k, Some(&tb.grad_k))?;
            dev.plain_boundary_source(plan, &plain, flux, &gam_kf, &tb.k)?;
            step(
                plan,
                dev.op("k_t_loss", &[], &[(Ia, &plain.buf), (Ib, &tb.k.cells.buf), (Oa, &tb.k_matrix.source.buf), (Ob, &tb.k_matrix.diag.buf), (Oc, &own.buf)], &[], &[], n),
            )?;
            if transient {
                ddts.push(dev.ddt_own(plan, &tb.k_matrix, &tb.k, &own)?);
            }
            let op = dev.op(
                "k_ke_src_k",
                &[Vol],
                &[(Ia, &tb.nut.buf), (Ib, &tb.s2.buf), (Ic, &tb.k.cells.buf), (Id, &tb.epsilon.cells.buf), (Ie, &tb.y.buf), (Ig, &held.buf), (Ih, &wall_prod.buf), (Oa, &tb.k_matrix.diag.buf), (Ob, &tb.k_matrix.source.buf)],
                &consts,
                &[code],
                n,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            let relax_k = dev.relax(plan, &tb.k_matrix, &tb.k.cells, tb.alpha)?;
            dev.tame_rows(plan, &tb.k_matrix, &own, &share, ROW_LIMIT)?;
            tb.relax.push(relax_k);
        }
        {
            // after the k solve (a function of the new k): the floor, the two layers, the cells held at ε, the ε matrix
            let plan = &mut mid;
            step(plan, dev.op("k_t_floor", &[], &[(Oa, &tb.k.cells.buf)], &[1e-16], &[], n))?;
            let op = dev.op(
                "k_ke_two_layer",
                &[],
                &[(Ia, &tb.k.cells.buf), (Ib, &tb.y.buf), (Ic, &tb.lambda.buf), (Oa, &lambda_new.buf), (Ob, &eps_2l.buf), (Oc, &nut_2l.buf)],
                &consts,
                &[code],
                n,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            step(plan, dev.op("k_ke_hold", &[], &[(Ia, &held.buf), (Ib, &tb.k.cells.buf), (Ic, &eps_2l.buf), (Id, &inv_ky.buf), (Oa, &tb.epsilon.cells.buf)], &consts, &[code], n))?;
            dev.grad_least_squares(plan, &tb.epsilon, &tb.grad_epsilon)?;
            dev.update_boundary(plan, &tb.epsilon, Some(&tb.grad_epsilon))?;
            dev.carry_in(plan, &tb.epsilon, flux, &t.wall.patches)?;
            dev.grad_least_squares_again(plan, &tb.epsilon, &tb.grad_epsilon)?;
            dev.interpolate(plan, &gam_e, &gam_ef)?;
            let along = dev.along_layers(plan, &tb.epsilon, &tb.grad_epsilon, &spare)?;
            dev.zero_matrix(plan, &tb.epsilon_matrix);
            dev.convection(plan, &tb.epsilon_matrix, flux, &tb.epsilon, scheme, Some(along))?;
            dev.laplacian(plan, &tb.epsilon_matrix, &gam_ef, &tb.epsilon, Some(&tb.grad_epsilon))?;
            dev.copy(plan, &tb.epsilon_matrix.diag, &own)?;
            if transient {
                ddts.push(dev.ddt_own(plan, &tb.epsilon_matrix, &tb.epsilon, &own)?);
            }
            let op = dev.op(
                "k_ke_src_e",
                &[Vol],
                &[(Ia, &tb.k.cells.buf), (Ib, &tb.epsilon.cells.buf), (Ic, &tb.s2.buf), (Oa, &tb.epsilon_matrix.diag.buf), (Ob, &tb.epsilon_matrix.source.buf)],
                &[nu],
                &[],
                n,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            if two_layer {
                step(plan, dev.op("k_ke_blend_faces", &[Own, Nbr], &[(Ia, &lambda_new.buf), (Oa, &tb.epsilon_matrix.upper.buf), (Ob, &tb.epsilon_matrix.lower.buf)], &[], &[], dev.n_internal()))?;
                step(plan, dev.op("k_ke_blend_cells", &[], &[(Ia, &lambda_new.buf), (Ib, &eps_2l.buf), (Oa, &tb.epsilon_matrix.diag.buf), (Ob, &tb.epsilon_matrix.source.buf)], &[], &[], n))?;
            }
            let relax_e = dev.relax(plan, &tb.epsilon_matrix, &tb.epsilon.cells, tb.alpha)?;
            dev.tame_rows(plan, &tb.epsilon_matrix, &own, &share, ROW_LIMIT)?;
            tb.relax.push(relax_e);
            step(
                plan,
                dev.op(
                    "k_t_freeze_rows",
                    &[Own, Nbr, Cst, Cfc],
                    &[(Ia, &held.buf), (Ib, &tb.epsilon_matrix.upper.buf), (Ic, &tb.epsilon_matrix.lower.buf), (Id, &tb.epsilon.cells.buf), (Oa, &tb.epsilon_matrix.diag.buf), (Ob, &tb.epsilon_matrix.source.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            step(plan, dev.op("k_t_freeze_faces", &[Own, Nbr], &[(Ia, &held.buf), (Oa, &tb.epsilon_matrix.upper.buf), (Ob, &tb.epsilon_matrix.lower.buf)], &[], &[], dev.n_internal()))?;
        }
        {
            // after the ε solve: the floor and the eddy viscosity from the new k and ε, the blend kept for the next update
            let plan = &mut b;
            step(plan, dev.op("k_t_floor", &[], &[(Oa, &tb.epsilon.cells.buf)], &[1e-20], &[], n))?;
            step(
                plan,
                dev.op(
                    "k_ke_nut",
                    &[],
                    &[(Ia, &tb.s2.buf), (Ib, &tb.w2.buf), (Ic, &tb.w3.buf), (Id, &tb.k.cells.buf), (Ie, &tb.epsilon.cells.buf), (Ig, &lambda_new.buf), (Ih, &nut_2l.buf), (Oa, &tb.nut.buf), (Ob, &tb.c_mu.buf), (Oc, &tb.lambda.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
        }
        // the face viscosity of the momentum equations is made on demand ([`GpuKe::viscosity_step`])
        tb.nu_ops = nu_ops;
        tb.ddts = ddts;
        tb.plan_a = a;
        tb.plan_mid = mid;
        tb.plan_b = b;
        if let Some((dt, scheme)) = time {
            tb.set_time(dt, scheme);
        }
        Ok(tb)
    }

    /// The step that makes the viscosity of the momentum flux on every face, `ν + ν_t` (see the module head), into
    /// `nu_face`: put it first in the plan that assembles the momentum matrices.
    pub fn viscosity_step(&mut self, dev: &FvDevice, nu_face: &GpuArray) -> Result<Step, String> {
        let op = dev.op(
            "k_t_nu_eff",
            &[Own, Nbr, Wt],
            &[(Ia, &self.nut.buf), (Ib, &self.wall_mask.buf), (Ic, &self.wall_nu.buf), (Oa, &nu_face.buf)],
            &[self.nu],
            &[],
            dev.n_faces(),
        )?;
        self.nu_ops.push(op.clone());
        Ok(Step::Dispatch(op))
    }

    /// The same update the CPU's does after the flow of an iteration: gradients, wall state, the matrix of k, its solve, the two
    /// layers, the matrix of ε, its solve, ν_t. Returns the initial residuals of the k and ε solves.
    pub fn step(&mut self, dev: &mut FvDevice) -> Result<[f64; 2], String> {
        let job = |a, x| SolveJob { a, x, method: DeviceMethod::BiCgStab, c: self.controls };
        let jobs = [job(&self.k_matrix, &self.k.cells)];
        let around = SolveAround { before: Some(&self.plan_a), after: None, read: &[] };
        let (mut infos, _) = dev.solve_with(&jobs, &around)?;
        let rk = infos.pop().ok_or("the solve of k returned nothing")?;
        // (before this solve and not after the last: ε's boundary values follow from its slopes, which follow from the last boundary
        // values where the cells are slanted, so that the plan run twice gives something else)
        let jobs = [job(&self.epsilon_matrix, &self.epsilon.cells)];
        let around = SolveAround { before: Some(&self.plan_mid), after: Some(&self.plan_b), read: &[] };
        let (mut infos, _) = dev.solve_with(&jobs, &around)?;
        let re = infos.pop().ok_or("the solve of ε returned nothing")?;
        self.residuals = [rk.initial_residual, re.initial_residual];
        self.solves = [Some(rk), Some(re)];
        Ok(self.residuals)
    }

    /// The plans of one update, for timing kernel by kernel: the part before the k solve (gradients, wall state, the matrix of k), the part
    /// between the solves (the two layers, the matrix of ε) and the part after them (floor, ν_t).
    pub fn plans(&self) -> [(&'static str, Plan); 3] {
        [("turbulence matrices", self.plan_a.clone()), ("turbulence epsilon matrix", self.plan_mid.clone()), ("turbulence eddy viscosity", self.plan_b.clone())]
    }

    /// Change the kinematic viscosity.
    pub fn set_viscosity(&mut self, nu: f64) {
        self.nu = nu;
        self.consts[0] = nu;
        for op in &self.nu_ops {
            op.set_scalars(&self.consts[..1]);
        }
    }

    /// Whether the equations have a time term ([`Simple::transient`] was set when the model was made).
    pub fn is_transient(&self) -> bool {
        !self.ddts.is_empty()
    }

    /// Set the time step and scheme of the time terms, with the old levels the fields have now (BDF2 needs the old-old level, else the
    /// term is Euler's, as on the host). A no-op for a model without a time term.
    pub fn set_time(&self, dt: f64, scheme: TimeScheme) {
        for (d, f) in self.ddts.iter().zip([&self.k, &self.epsilon]) {
            d.set(dt, scheme, 1.0, f.has_old_old);
        }
    }

    /// Start a time step: the levels of k and ε shift (as [`Turbulence::store_old`]), as steps of `plan`.
    pub fn store_old(&mut self, dev: &FvDevice, plan: &mut Plan) -> Result<(), String> {
        dev.store_old_plan(plan, &mut self.k)?;
        dev.store_old_plan(plan, &mut self.epsilon)
    }

    /// Forget the old levels of k and ε (the time step changed; [`Turbulence::drop_old`]).
    pub fn drop_old(&mut self) {
        for f in [&mut self.k, &mut self.epsilon] {
            f.has_old = false;
            f.has_old_old = false;
        }
    }

    /// Change the under-relaxation of the k and ε equations.
    pub fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
        for op in &self.relax {
            op.set_scalars(&[alpha]);
        }
    }

    /// The under-relaxation of the k and ε equations.
    pub fn relaxation(&self) -> f64 {
        self.alpha
    }

    /// Write the turbulence of the host's case to the device: k, ε, ν_t, the blend and the wall state.
    pub fn load(&mut self, dev: &FvDevice, s: &Simple) -> Result<(), String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        let ke: &RealizableKEpsilon = t.rke().ok_or("the turbulence model is not the realizable k-ε model")?;
        self.k.load(&ke.k)?;
        self.epsilon.load(&ke.epsilon)?;
        self.alpha = ke.alpha;
        for op in &self.relax {
            op.set_scalars(&[self.alpha]);
        }
        self.upload_host_state(t, ke, dev.n_internal())?;
        self.c_mu.upload(&ke.c_mu)?;
        if let Some(tr) = &s.transient {
            self.set_time(tr.dt, tr.scheme);
        }
        Ok(())
    }

    fn upload_host_state(&self, t: &Turbulence, ke: &RealizableKEpsilon, ni: usize) -> Result<(), String> {
        self.nut.upload(&ke.nut)?;
        self.lambda.upload(&ke.lambda)?;
        let nb = self.wall_mask.len;
        let mut mask = vec![0.0; nb];
        let mut governs = vec![0.0; nb];
        let mut u_tau = vec![0.0; nb];
        let mut y_plus = vec![0.0; nb];
        let mut nu_w = vec![self.nu; nb];
        let mut u_t = vec![0.0; nb];
        for (i, w) in t.wall.faces.iter().enumerate() {
            let b = w.face - ni;
            mask[b] = 1.0;
            governs[b] = if w.governs(&t.y) { 1.0 } else { 0.0 };
            u_tau[b] = t.wall.u_tau[i];
            y_plus[b] = t.wall.y_plus[i];
            nu_w[b] = t.wall.nu_w[i];
            u_t[b] = t.wall.u_t[i];
        }
        self.wall_mask.upload(&mask)?;
        self.governs.upload(&governs)?;
        self.wall_u_tau.upload(&u_tau)?;
        self.wall_y_plus.upload(&y_plus)?;
        self.wall_nu.upload(&nu_w)?;
        self.wall_u_t.upload(&u_t)
    }

    /// Copy k, ε, ν_t, the blend and the wall state of the device into the host's case (its C_μ output field is not copied).
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        let ni = s.m.n_internal();
        let t = s.turbulence.as_mut().ok_or("the case has no turbulence model")?;
        {
            let mut fields = t.model.fields_mut();
            self.k.to_host(fields[0])?;
            self.epsilon.to_host(fields[1])?;
        }
        *t.model.nut_mut() = self.nut.download()?;
        for (name, v) in t.model.state_mut() {
            if name == "two_layer_blend" {
                *v = self.lambda.download()?;
            }
        }
        let (u_tau, y_plus, nu_w, u_t) = (self.wall_u_tau.download()?, self.wall_y_plus.download()?, self.wall_nu.download()?, self.wall_u_t.download()?);
        for i in 0..t.wall.faces.len() {
            let b = t.wall.faces[i].face - ni;
            t.wall.u_tau[i] = u_tau[b];
            t.wall.y_plus[i] = y_plus[b];
            t.wall.nu_w[i] = nu_w[b];
            t.wall.u_t[i] = u_t[b];
        }
        Ok(())
    }

    /// The boundary faces (face index minus the number of inner faces) of the wall patches.
    pub fn wall_faces(&self) -> &[usize] {
        &self.wall_faces
    }

    /// The eddy viscosity in the cells (read back).
    pub fn eddy_viscosity(&self) -> Result<Vec<f64>, String> {
        self.nut.download()
    }
}
