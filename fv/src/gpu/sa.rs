//! The Spalart–Allmaras turbulence model on the device: [`GpuSa`].
//!
//! [`SpalartAllmaras::update`](crate::turbulence::sa::SpalartAllmaras) and the wall state it rests on
//! ([`WallState::update`](crate::turbulence::WallState::update), with the model's own law of the wall
//! [`SaWallLaw`](crate::turbulence::sa::SaWallLaw)), step for step, on fields that stay on the device. A sibling of
//! [`GpuTurbulence`](super::GpuTurbulence), which has two transported fields (k and ω) where this has one (ν̃), and it
//! shares its kernels of the wall state (`k_t_wall_du`, the velocity gradients, the operators of the matrices, the
//! freezing of the held cells). One [`GpuSa::step`] is `Turbulence::update` of the CPU after a SIMPLEC iteration's flux
//! and velocity correction:
//!
//! 1. the velocity gradients (least squares, boundary values of the patches that are not fixed from them, the gradient
//!    again) and the squared vorticity Ω² = 2 W_ij W_ij;
//! 2. the wall state of every wall face ([`WallTreatment`]): the speed along the wall at the first cell centre moved onto
//!    the wall normal, the friction velocity (the sublayer's `√(ν u_t/d)` with [`WallTreatment::LowYPlus`], the model's
//!    own law of the wall otherwise, solved by Newton's method in ln y⁺: Φ(χ) in closed form from logarithms and
//!    arctangents), y⁺ and the viscosity of the momentum flux through the face ν_w;
//! 3. with a wall law, the cells next to walls held at ν̃ = κ u_τ d (the mean over their wall faces);
//! 4. the gradient of ν̃ (boundary values from it, the gradient again), the face diffusivity (ν + ν̃)/σ;
//! 5. the equation assembled with the device operators (limited-linear convection by the latest flux, diffusion with the
//!    non-orthogonal correction, the explicit parts that take more out of a cell than they put in linearised in the cell
//!    value, the time term of a transient run, the sources with their slopes, implicit under-relaxation, the held cells
//!    frozen) and solved by BiCGStab to a tenth of the initial residual (the CPU's controls, which can be changed);
//! 6. the floor of ν̃ at zero and the eddy viscosity ν_t = ν̃ f_v1.
//!
//! The momentum equations take ν + ν_t on the faces from [`GpuSa::viscosity_step`], the first step of every iteration's
//! momentum plan: the model's own face value (the mean of ν + ν_t along the line between the cell centres with ν̃ linear
//! along it, taken harmonically with Φ; the owner's ν_t on boundary faces) and ν_w on wall faces, as the host's
//! [`RansModel::face_nut`](crate::turbulence::RansModel::face_nut) and its wall treatment. The wall distance is the
//! CPU's, uploaded with the case.
//!
//! # Arithmetic
//!
//! The arithmetic is the CPU's, operation for operation, except for the functions a 64-bit shader does not have:
//! [`prelude`](super::turb::prelude) writes `exp`, `log`, `pow`, `atan2` and a `ln(1 + x)` that keeps the digits of a
//! small `x` from the operations it has (the shared library of [`GpuTurbulence`](super::GpuTurbulence)). The tests
//! compare the iteration histories and fields with the CPU's.
//!
//! # Not on the device
//!
//! Detached-eddy simulation on this model (SA-DES, -DDES, -IDDES), the curvature correction, QCR and rough walls
//! ([`Turbulence::gpu_blockers`](crate::turbulence::Turbulence::gpu_blockers) names them), a non-Newtonian fluid with
//! this model (the model takes the molecular viscosity of every cell and wall face there; the constructor returns an error),
//! and the free-surface and two-fluid solvers.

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
use crate::turbulence::sa::SpalartAllmaras;
use crate::turbulence::{Turbulence, WallTreatment, ROW_LIMIT};

/// Spalart–Allmaras on the device: the field ν̃, the wall state and the plans of one update.
pub struct GpuSa {
    /// The working variable ν̃ (m²/s) with its boundary values and conditions.
    pub nu_tilde: GpuField,
    /// Eddy viscosity ν_t = ν̃ f_v1 (cells).
    pub nut: GpuArray,
    /// Wall distance of every cell.
    pub y: GpuArray,
    /// Ω² of the last update (cells).
    pub w2: GpuArray,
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
    /// The controls of the linear solve of ν̃ (the CPU's: a tenth of the initial residual, at most 200 iterations).
    pub controls: Controls,
    /// The initial residual of the last ν̃ solve.
    pub residual: f64,
    /// What the last ν̃ solve did.
    pub solve: Option<SolveInfo>,
    /// The velocity gradients, one cell vector per component (as of the last update), and the gradient of ν̃.
    pub grad_u: [GpuArray; 3],
    pub grad_nu_tilde: GpuArray,
    pub matrix: DeviceMatrix,
    pub treatment: WallTreatment,
    alpha: f64,
    nu: f64,
    /// ν and the constants of the model's law of the wall, what the kernels that need the law have as their scalars.
    consts: Vec<f64>,
    relax: Option<Op>,
    nu_ops: Vec<Op>,
    ddt: Option<Ddt>,
    plan_a: Plan,
    plan_b: Plan,
    wall_faces: Vec<usize>,
}

impl GpuSa {
    /// The model of `s` on the device: ν̃, ν_t, the wall distance and the wall state are those of the host's case, the
    /// equation uses the velocity components `u` and the face flux `flux` of the flow solver (buffers the plans are
    /// bound to). `Err` for what the device does not have ([`Turbulence::gpu_blockers`]).
    pub fn new(dev: &FvDevice, s: &Simple, u: &[GpuField; 3], flux: &GpuArray, visc: Option<&GpuViscosity>) -> Result<GpuSa, String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        if visc.is_some() {
            return Err("the GPU solver does not have: Spalart–Allmaras with a non-Newtonian fluid (the model takes the viscosity of every cell and wall face from the CPU's law; use k-ω SST or run the case on the CPU)".into());
        }
        Self::build(dev, t, s.settings.nu, s.transient.as_ref().map(|tr| (tr.dt, tr.scheme)), u, flux)
    }

    fn build(dev: &FvDevice, t: &Turbulence, nu: f64, time: Option<(f64, TimeScheme)>, u: &[GpuField; 3], flux: &GpuArray) -> Result<GpuSa, String> {
        let blockers = t.gpu_blockers();
        if !blockers.is_empty() {
            return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
        }
        let sa = t.sa().ok_or("the turbulence model is not Spalart–Allmaras")?;
        if sa.des.is_some() {
            return Err("the GPU solver does not have: detached-eddy simulation on Spalart–Allmaras".into());
        }
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let ctx = dev.ctx.clone();
        let prec = dev.prec;
        let ni = dev.n_internal();
        let nu_tilde = dev.field_from(&sa.nu_tilde)?;
        let nut = dev.cell_scalar("nut")?;
        let y = dev.cell_scalar("wall-distance")?;
        let w2 = dev.cell_scalar("vorticity-squared")?;
        let boundary = |label: &str| GpuArray::new(&ctx, prec, label, nb, 1);
        let wall_mask = boundary("wall-mask")?;
        let governs = boundary("wall-governs")?;
        let wall_u_tau = boundary("wall-u-tau")?;
        let wall_y_plus = boundary("wall-y-plus")?;
        let wall_nu = boundary("wall-nu")?;
        let wall_u_t = boundary("wall-u-t")?;
        let wall_faces: Vec<usize> = t.wall.faces.iter().map(|w| w.face - ni).collect();
        let grad_u = [dev.cell_vector("grad-ux")?, dev.cell_vector("grad-uy")?, dev.cell_vector("grad-uz")?];
        let grad_nt = dev.cell_vector("grad-nu-tilde")?;
        let matrix = dev.matrix()?;
        let plain = dev.cell_scalar("plain-source")?;
        // the coefficients of the equation being made without its sinks, and what its rows are scaled by (`tame_rows`)
        let own = dev.cell_scalar("own-coefficients")?;
        let share = dev.cell_scalar("row-shares")?;
        let gamma = dev.face_scalar("gamma-nu-tilde")?;
        let held = dev.cell_scalar("held-cells")?;
        let wdu = GpuArray::new(&ctx, prec, "wall-velocity-difference", nb, 3)?;

        let mut tb = GpuSa {
            nu_tilde,
            nut,
            y,
            w2,
            wall_u_tau,
            wall_y_plus,
            wall_nu,
            wall_u_t,
            wall_mask,
            governs,
            controls: crate::turbulence::TRANSPORT_CONTROLS,
            residual: 0.0,
            solve: None,
            grad_u,
            grad_nu_tilde: grad_nt,
            matrix,
            treatment: t.wall.treatment,
            alpha: sa.alpha,
            nu,
            consts: Vec::new(),
            relax: None,
            nu_ops: Vec::new(),
            ddt: None,
            plan_a: Plan::new(),
            plan_b: Plan::new(),
            wall_faces,
        };
        tb.upload_host_state(t, &sa.nut, ni)?;
        tb.y.upload(&t.y)?;

        let mut consts = vec![nu];
        consts.extend_from_slice(&sa.law.constants());
        tb.consts = consts.clone();
        let transient = time.is_some();
        let code = treatment_code(t.wall.treatment);
        let scheme: Convection = t.convection;
        // a wall law holds the cells next to walls at ν̃ = κ u_τ d
        let held_cells = t.wall.treatment != WallTreatment::LowYPlus && !t.wall.faces.is_empty();
        let mut nu_ops: Vec<Op> = Vec::new();
        let mut a = Plan::new();
        let mut b = Plan::new();
        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        {
            let plan = &mut a;
            // 1. the velocity gradients with the boundary values from them, and Ω²
            dev.look_beside_walls(plan, [&u[0], &u[1], &u[2]], 3, &tb.grad_u[0])?;
            for i in 0..3 {
                dev.grad_least_squares(plan, &u[i], &tb.grad_u[i])?;
                dev.take_walls_off(plan, i, &tb.grad_u[i])?;
                dev.update_boundary(plan, &u[i], Some(&tb.grad_u[i]))?;
                dev.grad_least_squares_again(plan, &u[i], &tb.grad_u[i])?;
            }
            step(plan, dev.op("k_t_vort", &[], &[(Ia, &tb.grad_u[0].buf), (Ib, &tb.grad_u[1].buf), (Ic, &tb.grad_u[2].buf), (Oa, &tb.w2.buf)], &[], &[], n))?;
            // 2. the wall state
            for i in 0..3 {
                step(
                    plan,
                    dev.op("k_t_wall_du", &[Own, Sf, Dlt], &[(Ia, &tb.wall_mask.buf), (Ib, &u[i].cells.buf), (Ic, &u[i].boundary.buf), (Ie, &tb.grad_u[i].buf), (Oa, &wdu.buf)], &[], &[i as u32], nb),
                )?;
            }
            let op = dev.op(
                "k_sa_wall_state",
                &[Sf, Dlt],
                &[(Ia, &tb.wall_mask.buf), (Ib, &wdu.buf), (Oa, &tb.wall_u_tau.buf), (Ob, &tb.wall_y_plus.buf), (Oc, &tb.wall_nu.buf), (Od, &tb.wall_u_t.buf)],
                &consts,
                &[code],
                nb,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            // 3. the cells next to walls held at the wall law's ν̃
            if held_cells {
                step(
                    plan,
                    dev.op("k_sa_nw_cell", &[Cst, Cfc, Sf, Dlt], &[(Ia, &tb.governs.buf), (Ib, &tb.wall_u_tau.buf), (Oa, &held.buf), (Ob, &tb.nu_tilde.cells.buf)], &[], &[], n),
                )?;
            }
            // 4. the gradient of ν̃ (boundary values from it), the face diffusivity
            dev.grad_least_squares(plan, &tb.nu_tilde, &tb.grad_nu_tilde)?;
            dev.update_boundary(plan, &tb.nu_tilde, Some(&tb.grad_nu_tilde))?;
            dev.carry_in(plan, &tb.nu_tilde, flux, &t.wall.patches)?;
            dev.grad_least_squares_again(plan, &tb.nu_tilde, &tb.grad_nu_tilde)?;
            let op = dev.op("k_sa_gam", &[Own, Nbr, Wt], &[(Ia, &tb.nu_tilde.cells.buf), (Ib, &tb.nu_tilde.boundary.buf), (Oa, &gamma.buf)], &[nu], &[], dev.n_faces())?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            // 5. the matrix: convection and diffusion, the plain upwind version for the linearisation, the time term, sources
            let spare = dev.spare_slopes()?;
            let along = dev.along_layers(plan, &tb.nu_tilde, &tb.grad_nu_tilde, &spare)?;
            dev.zero_matrix(plan, &tb.matrix);
            dev.convection(plan, &tb.matrix, flux, &tb.nu_tilde, scheme, Some(along))?;
            dev.laplacian(plan, &tb.matrix, &gamma, &tb.nu_tilde, Some(&tb.grad_nu_tilde))?;
            dev.plain_boundary_source(plan, &plain, flux, &gamma, &tb.nu_tilde)?;
            step(
                plan,
                dev.op("k_t_loss", &[], &[(Ia, &plain.buf), (Ib, &tb.nu_tilde.cells.buf), (Oa, &tb.matrix.source.buf), (Ob, &tb.matrix.diag.buf), (Oc, &own.buf)], &[], &[], n),
            )?;
            if transient {
                tb.ddt = Some(dev.ddt_own(plan, &tb.matrix, &tb.nu_tilde, &own)?);
            }
            let op = dev.op(
                "k_sa_src",
                &[Vol],
                &[(Ia, &tb.nu_tilde.cells.buf), (Ib, &tb.w2.buf), (Ic, &tb.y.buf), (Ie, &tb.grad_nu_tilde.buf), (Oa, &tb.matrix.diag.buf), (Ob, &tb.matrix.source.buf)],
                &[nu],
                &[],
                n,
            )?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
            tb.relax = Some(dev.relax(plan, &tb.matrix, &tb.nu_tilde.cells, tb.alpha)?);
            dev.tame_rows(plan, &tb.matrix, &own, &share, ROW_LIMIT)?;
            if held_cells {
                step(
                    plan,
                    dev.op(
                        "k_t_freeze_rows",
                        &[Own, Nbr, Cst, Cfc],
                        &[(Ia, &held.buf), (Ib, &tb.matrix.upper.buf), (Ic, &tb.matrix.lower.buf), (Id, &tb.nu_tilde.cells.buf), (Oa, &tb.matrix.diag.buf), (Ob, &tb.matrix.source.buf)],
                        &[],
                        &[],
                        n,
                    ),
                )?;
                step(plan, dev.op("k_t_freeze_faces", &[Own, Nbr], &[(Ia, &held.buf), (Oa, &tb.matrix.upper.buf), (Ob, &tb.matrix.lower.buf)], &[], &[], dev.n_internal()))?;
            }
        }
        {
            // 6. the floor and the eddy viscosity from the new ν̃
            let plan = &mut b;
            step(plan, dev.op("k_t_floor", &[], &[(Oa, &tb.nu_tilde.cells.buf)], &[0.0], &[], n))?;
            let op = dev.op("k_sa_nut", &[], &[(Ia, &tb.nu_tilde.cells.buf), (Oa, &tb.nut.buf)], &[nu], &[], n)?;
            nu_ops.push(op.clone());
            plan.push(Step::Dispatch(op));
        }
        // the face viscosity of the momentum equations is made on demand ([`GpuSa::viscosity_step`])
        tb.nu_ops = nu_ops;
        tb.plan_a = a;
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
            "k_sa_nu_eff",
            &[Own, Nbr],
            &[(Ia, &self.nu_tilde.cells.buf), (Ib, &self.wall_mask.buf), (Ic, &self.wall_nu.buf), (Id, &self.nut.buf), (Oa, &nu_face.buf)],
            &self.consts,
            &[],
            dev.n_faces(),
        )?;
        self.nu_ops.push(op.clone());
        Ok(Step::Dispatch(op))
    }

    /// The same update the CPU's does after the flow of an iteration: gradients, wall state, the matrix of ν̃, its solve,
    /// ν_t. Returns the initial residual of the solve (and a zero, the second residual the model has none of).
    pub fn step(&mut self, dev: &mut FvDevice) -> Result<[f64; 2], String> {
        let job = SolveJob { a: &self.matrix, x: &self.nu_tilde.cells, method: DeviceMethod::BiCgStab, c: self.controls };
        let around = SolveAround { before: Some(&self.plan_a), after: Some(&self.plan_b), read: &[] };
        let (mut infos, _) = dev.solve_with(&[job], &around)?;
        let info = infos.pop().ok_or("the solve of ν̃ returned nothing")?;
        self.residual = info.initial_residual;
        self.solve = Some(info);
        Ok([self.residual, 0.0])
    }

    /// The plans of one update, for timing kernel by kernel: the part before the solve (gradients, wall state, the matrix)
    /// and the part after it (floor, ν_t).
    pub fn plans(&self) -> [(&'static str, Plan); 2] {
        [("turbulence matrices", self.plan_a.clone()), ("turbulence eddy viscosity", self.plan_b.clone())]
    }

    /// Change the kinematic viscosity.
    pub fn set_viscosity(&mut self, nu: f64) {
        self.nu = nu;
        self.consts[0] = nu;
        for op in &self.nu_ops {
            op.set_scalars(&self.consts[..1]);
        }
    }

    /// Whether the equation has a time term ([`Simple::transient`] was set when the model was made).
    pub fn is_transient(&self) -> bool {
        self.ddt.is_some()
    }

    /// Set the time step and scheme of the time term, with the old levels the field has now (BDF2 needs the old-old level,
    /// else the term is Euler's, as on the host). A no-op for a model without a time term.
    pub fn set_time(&self, dt: f64, scheme: TimeScheme) {
        if let Some(d) = &self.ddt {
            d.set(dt, scheme, 1.0, self.nu_tilde.has_old_old);
        }
    }

    /// Start a time step: the levels of ν̃ shift (as [`Turbulence::store_old`]), as steps of `plan`.
    pub fn store_old(&mut self, dev: &FvDevice, plan: &mut Plan) -> Result<(), String> {
        dev.store_old_plan(plan, &mut self.nu_tilde)
    }

    /// Forget the old levels of ν̃ (the time step changed; [`Turbulence::drop_old`]).
    pub fn drop_old(&mut self) {
        self.nu_tilde.has_old = false;
        self.nu_tilde.has_old_old = false;
    }

    /// Change the under-relaxation of the ν̃ equation.
    pub fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
        if let Some(op) = &self.relax {
            op.set_scalars(&[alpha]);
        }
    }

    /// The under-relaxation of the ν̃ equation.
    pub fn relaxation(&self) -> f64 {
        self.alpha
    }

    /// Write the turbulence of the host's case to the device: ν̃, ν_t and the wall state.
    pub fn load(&mut self, dev: &FvDevice, s: &Simple) -> Result<(), String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        let sa: &SpalartAllmaras = t.sa().ok_or("the turbulence model is not Spalart–Allmaras")?;
        self.nu_tilde.load(&sa.nu_tilde)?;
        self.alpha = sa.alpha;
        self.upload_host_state(t, &sa.nut, dev.n_internal())?;
        if let Some(tr) = &s.transient {
            self.set_time(tr.dt, tr.scheme);
        }
        Ok(())
    }

    fn upload_host_state(&self, t: &Turbulence, nut: &[f64], ni: usize) -> Result<(), String> {
        self.nut.upload(nut)?;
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

    /// Copy ν̃, ν_t and the wall state of the device into the host's case.
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        let ni = s.m.n_internal();
        let t = s.turbulence.as_mut().ok_or("the case has no turbulence model")?;
        {
            let mut fields = t.model.fields_mut();
            self.nu_tilde.to_host(fields[0])?;
        }
        *t.model.nut_mut() = self.nut.download()?;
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
