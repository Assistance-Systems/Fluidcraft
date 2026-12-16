//! The SIMPLEC iteration on the device: [`GpuSimple`].
//!
//! The steady, incompressible flow solver of [`crate::simple::Simple`], laminar or with the k-ω SST
//! model, with its fields on the GPU. One [`GpuSimple::iterate`] is `Simple::iterate`, step for step, with the host seeing
//! nothing but the convergence scalars of the linear solvers and the residuals:
//!
//! 1. the momentum predictor: for each velocity component the boundary values and gradients, the
//!    convection (the scheme of the settings, with the cell-limited or Barth-Jespersen gradient),
//!    the diffusion with the non-orthogonal correction, implicit under-relaxation, the pressure
//!    gradient in the source, and the solve by BiCGStab (Jacobi-preconditioned, on the device);
//! 2. `HbyA` and the SIMPLEC coefficient `r_at = V / (a_P - Σ|a_nb|)` from the first component's
//!    matrix, the new velocity's boundary values, and the face flux of `HbyA` with the gradient
//!    corrected interpolation (Rhie-Chow style: the face flux does not interpolate the pressure
//!    gradient, so the pressure-velocity coupling has no checkerboard mode);
//! 3. the pressure equation `-∇·(r_at ∇p) = -∇·(HbyA flux)` assembled with the non-orthogonal
//!    correctors, solved by CG with the aggregation multigrid cycle on the device
//!    ([`DeviceMethod::PcgAmg`]: the structure from a host copy of the first matrix, the values
//!    made by kernels every solve), the level pinned in the first cell when no patch fixes it;
//! 4. the corrected face flux, the relaxed pressure, its gradient and boundary values, the new
//!    velocity `HbyA - r_at ∇p`, and the continuity residual (sums over the cells and faces made by
//!    a two-pass reduction on the device);
//! 5. with a turbulence model ([`GpuTurbulence`]): the velocity gradients, the wall state, the
//!    blending functions, the k and ω equations assembled with the device operators and solved by
//!    BiCGStab, and the eddy viscosity, with the new flux and velocity; the viscosity of the next
//!    iteration's momentum faces is `ν + ν_t` (the wall treatment's on the wall faces).
//!
//! The arithmetic is the CPU's, operation for operation (the operators are those of
//! [`FvDevice`]; the kernels of `simple.wgsl` are the loops of `Simple::iterate`): with 64-bit
//! numbers and linear solves taken to the same tolerance, iteration histories agree to about 1e-8
//! (the tests compare them), with 32-bit numbers to about 1e-3.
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
//! flow-split outlets, backflow prevention and target flows at outlets, transient runs, turbulence
//! other than k-ω SST (with the wall treatments [`WallTreatment`]: low-y+, all-y+ and wall functions; not its
//! transition variants, DES and SAS, the curvature correction, QCR and rough walls), scalars, buoyancy, momentum sources, overset constraints, non-Newtonian or temperature-dependent
//! viscosity, variable density, the mixture model, radiation, phase change, moving meshes, frozen
//! equations, boundary values that follow time, and meshes with coupled faces (periodic).
//!
//! # Vector fields
//!
//! The velocity is three [`GpuField`]s (one scalar field per component, each with its own
//! condition table, as the CPU's `[ScalarField; 3]`), not one array of component planes: a symmetry
//! patch's components have different conditions, and the kernels bind whole buffers. Vector
//! arrays that are not fields (gradients, face velocities) are in planes, as in the rest of this
//! module.

use super::context::GpuContext;
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{FvDevice, Op, Plan, SolveAround, SolveJob, Step};
use super::krylov::DeviceMethod;
use super::turb::GpuTurbulence;
use super::Precision;
use crate::amg::AmgSettings;
use crate::simple::{LinearControls, Residuals, Settings, Simple};
use crate::solve::SolveInfo;
#[allow(unused_imports)]
use crate::turbulence::WallTreatment;
use std::sync::Arc;
use std::time::Instant;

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
    /// The k-ω SST model, when the case has one ([`GpuTurbulence`]).
    pub turb: Option<GpuTurbulence>,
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
    // plans
    assemble: [Plan; 2],
    coefficients: Plan,
    pressure_matrix: Plan,
    pressure_flux: Plan,
    finish: Plan,
    res: GpuArray,
    // What the plans do in the submissions of the solves (see [`SolveAround`]): they run again after
    // every block of iterations, and the boundary values they read and write in place (the gradient of
    // a field is made with them, then they are updated with the gradient) are put back first.
    /// Copies of the velocity's and the pressure's boundary values that `after_momentum` and
    /// `after_pressure` start from, made by `save_u` and `save_p` after the matrices' assembly.
    save_u: Plan,
    save_p: Plan,
    after_momentum: Plan,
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
        bc_table: f.bc_table.clone(),
        old: f.old.clone(),
        old_old: f.old_old.clone(),
        has_old: false,
        has_old_old: false,
    }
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
        let nu = dev.face_scalar("nu")?;
        nu.upload(&vec![st.nu; nf])?;
        // the faces a symmetry plane closes, one per boundary face
        let closed = boundary_scalar("closed")?;
        closed.upload(&s.no_flux.iter().map(|&c| if c { 1.0 } else { 0.0 }).collect::<Vec<f64>>())?;

        let gp = dev.cell_vector("grad-p")?;
        let gpk = dev.cell_vector("grad-p-corrector")?;
        let gtmp = dev.cell_vector("gradient")?;
        let gl = dev.cell_vector("gradient-limited")?;
        let hbya: Vec<GpuArray> = (0..3).map(|i| dev.cell_scalar(&format!("hbya{i}"))).collect::<Result<_, _>>()?;
        let bnd: Vec<GpuArray> = (0..3).map(|i| boundary_scalar(&format!("hbya-boundary{i}"))).collect::<Result<_, _>>()?;
        let r_at = dev.cell_scalar("r_at")?;
        let rdiff = dev.cell_scalar("r_a-r_at")?;
        let r_at_f = dev.face_scalar("r_at-face")?;
        let fv = dev.face_vector("hbya-face")?;
        let flux_hbya = dev.face_scalar("flux-hbya")?;
        let div_hbya = dev.cell_scalar("div-hbya")?;
        let divc = dev.cell_scalar("div")?;
        let p_old = dev.cell_scalar("p-old")?;
        let corr = dev.face_scalar("flux-pressure")?;
        let groups = n.max(nf).div_ceil(256).max(1);
        let partial = GpuArray::new(&ctx, prec, "partial-sums", groups, 1)?;
        let res = GpuArray::new(&ctx, prec, "residual-sums", 2, 1)?;

        let a: Vec<DeviceMatrix> = (0..dims).map(|_| dev.matrix()).collect::<Result<_, _>>()?;
        let bs: Vec<GpuArray> = (0..dims).map(|i| dev.cell_scalar(&format!("rhs{i}"))).collect::<Result<_, _>>()?;
        let b: Vec<DeviceMatrix> = (0..dims).map(|i| DeviceMatrix { diag: a[i].diag.clone(), upper: a[i].upper.clone(), lower: a[i].lower.clone(), source: bs[i].clone() }).collect();
        let ap = dev.matrix()?;
        let mut turb = if s.turbulence.is_some() { Some(GpuTurbulence::new(&dev, s, &u, &flux)?) } else { None };

        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };

        // 1. the momentum matrices: [limit_convection] plans
        let mut relax_ops = Vec::new();
        let mut assemble = [Plan::new(), Plan::new()];
        for (lim, plan) in assemble.iter_mut().enumerate() {
            // with a turbulence model the viscosity of the faces is ν + ν_t of the latest update
            if let Some(t) = turb.as_mut() {
                plan.push(t.viscosity_step(&dev, &nu)?);
            }
            // the pressure gradient of the iteration (the CPU computes it before the loop)
            dev.grad_least_squares(plan, &p, &gp)?;
            for i in 0..3 {
                dev.grad_least_squares(plan, &u[i], &gtmp)?;
                dev.update_boundary(plan, &u[i], Some(&gtmp))?;
                if lim == 1 {
                    dev.barth_jespersen(plan, &u[i], &gtmp, &gl)?;
                } else {
                    dev.cell_limited(plan, &u[i], &gtmp, &gl)?;
                }
                if i >= dims {
                    continue;
                }
                dev.zero_matrix(plan, &a[i]);
                dev.convection(plan, &a[i], &flux, &u[i], st.convection, Some(&gl))?;
                dev.laplacian(plan, &a[i], &nu, &u[i], Some(&gtmp))?;
                relax_ops.push(dev.relax(plan, &a[i], &u[i].cells, st.alpha_u)?);
                step(plan, dev.op("k_bsrc", &[Vol], &[(Ia, &a[i].source.buf), (Ie, &gp.buf), (Oa, &bs[i].buf)], &[], &[i as u32], n))?;
            }
        }

        // 2. HbyA, the face flux of HbyA and its divergence
        let mut coefficients = Plan::new();
        {
            let plan = &mut coefficients;
            step(plan, dev.op("k_ratat", &[Own, Nbr, Cst, Cfc, Vol], &[(Ia, &a[0].upper.buf), (Ib, &a[0].lower.buf), (Ic, &a[0].diag.buf), (Oa, &r_at.buf), (Ob, &rdiff.buf)], &[], &[], n))?;
            for i in 0..dims {
                step(
                    plan,
                    dev.op(
                        "k_hbya",
                        &[Own, Nbr, Cst, Cfc],
                        &[(Ia, &a[i].source.buf), (Ib, &a[i].upper.buf), (Ic, &a[i].lower.buf), (Id, &a[i].diag.buf), (Ie, &u[i].cells.buf), (Ig, &rdiff.buf), (Ih, &gp.buf), (Oa, &hbya[i].buf)],
                        &[],
                        &[i as u32],
                        n,
                    ),
                )?;
            }
            // the boundary values of the new velocity, with its gradient
            for i in 0..dims {
                dev.grad_least_squares(plan, &u[i], &gtmp)?;
                dev.update_boundary(plan, &u[i], Some(&gtmp))?;
            }
            for i in 0..3 {
                step(plan, dev.op("k_shift_bnd", &[Own, Fpat], &[(Ia, &hbya[i].buf), (Ib, &u[i].cells.buf), (Ic, &u[i].bc_table), (Id, &u[i].boundary.buf), (Oa, &bnd[i].buf)], &[], &[], dev.n_boundary()))?;
            }
            for i in 0..3 {
                let hv = view(&u[i], &hbya[i], &bnd[i]);
                if i < dims {
                    dev.grad_least_squares(plan, &hv, &gtmp)?;
                }
                let internal_zero = (i >= dims) as u32;
                step(
                    plan,
                    dev.op(
                        "k_flux_vf",
                        &[Own, Nbr, Fpat, Wt, Cc, Fc],
                        &[(Ia, &hbya[i].buf), (Ib, &bnd[i].buf), (Ic, &u[i].bc_table), (Id, &closed.buf), (Ie, &gtmp.buf), (Oa, &fv.buf)],
                        &[],
                        &[i as u32, internal_zero],
                        nf,
                    ),
                )?;
            }
            dev.flux_of_faces(plan, &fv, &flux_hbya)?;
            dev.divergence(plan, &flux_hbya, &div_hbya)?;
            dev.interpolate(plan, &r_at, &r_at_f)?;
            dev.copy(plan, &p.cells, &p_old)?;
        }

        // 3. one corrector of the pressure equation, and the flux of the last
        let mut pressure_matrix = Plan::new();
        {
            let plan = &mut pressure_matrix;
            dev.grad_least_squares(plan, &p, &gpk)?;
            dev.zero_matrix(plan, &ap);
            dev.laplacian(plan, &ap, &r_at_f, &p, Some(&gpk))?;
            step(plan, dev.op("k_sub", &[], &[(Ia, &div_hbya.buf), (Oa, &ap.source.buf)], &[], &[], n))?;
            if !s.pressure_is_fixed() {
                step(plan, dev.op("k_pin", &[], &[(Ia, &p_old.buf), (Oa, &ap.source.buf), (Ob, &ap.diag.buf)], &[], &[], 1))?;
            }
        }
        let mut pressure_flux = Plan::new();
        dev.laplacian_flux(&mut pressure_flux, &corr, &r_at_f, &p, Some(&gpk))?;

        // 4. the corrected flux, the relaxed pressure, the velocity and the residuals
        let mut finish = Plan::new();
        let prelax;
        {
            let plan = &mut finish;
            step(plan, dev.op("k_flux_corr", &[], &[(Ia, &flux_hbya.buf), (Ib, &corr.buf), (Ic, &closed.buf), (Oa, &flux.buf)], &[], &[], nf))?;
            prelax = dev.op("k_prelax", &[], &[(Ia, &p_old.buf), (Oa, &p.cells.buf)], &[st.alpha_p], &[], n)?;
            plan.push(Step::Dispatch(prelax.clone()));
            dev.grad_least_squares(plan, &p, &gtmp)?;
            dev.update_boundary(plan, &p, Some(&gtmp))?;
            dev.grad_least_squares(plan, &p, &gp)?;
            for i in 0..dims {
                step(plan, dev.op("k_ucorr", &[], &[(Ia, &hbya[i].buf), (Ib, &r_at.buf), (Ie, &gp.buf), (Oa, &u[i].cells.buf)], &[], &[i as u32], n))?;
            }
            // the continuity residual: sum |div F| over the cells and sum |F| over the faces
            dev.divergence(plan, &flux, &divc)?;
            for (k, (src, count)) in [(&divc, n), (&flux, nf)].into_iter().enumerate() {
                step(plan, dev.op("k_red_abs", &[], &[(Ia, &src.buf), (Oa, &partial.buf)], &[], &[], count))?;
                step(plan, dev.op("k_red_fin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[k as u32, count.div_ceil(256) as u32], 256))?;
            }
        }
        // the plans of the submissions of the solves
        let ub: Vec<GpuArray> = (0..dims).map(|i| boundary_scalar(&format!("u{i}-boundary-save"))).collect::<Result<_, _>>()?;
        let pb = boundary_scalar("p-boundary-save")?;
        let (mut save_u, mut after_momentum, mut save_p, mut after_pressure) = (Plan::new(), Plan::new(), Plan::new(), Plan::new());
        for i in 0..dims {
            dev.copy(&mut save_u, &u[i].boundary, &ub[i])?;
            dev.copy(&mut after_momentum, &ub[i], &u[i].boundary)?;
        }
        after_momentum.extend(&coefficients);
        dev.copy(&mut save_p, &p.boundary, &pb)?;
        dev.copy(&mut after_pressure, &pb, &p.boundary)?;
        after_pressure.extend(&pressure_flux);
        after_pressure.extend(&finish);
        Ok(GpuSimple {
            dev,
            u,
            p,
            flux,
            settings: st,
            linear: s.linear,
            options: GpuSimpleOptions::default(),
            turb,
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
            assemble,
            coefficients,
            pressure_matrix,
            pressure_flux,
            finish,
            save_u,
            save_p,
            after_momentum,
            after_pressure,
            res_stage: res.staging(),
            res,
            info: IterationInfo::default(),
            times: PhaseTimes::default(),
            iterations: 0,
        })
    }

    /// Change the under-relaxation factors (momentum, pressure).
    pub fn set_relaxation(&mut self, alpha_u: f64, alpha_p: f64) {
        self.settings.alpha_u = alpha_u;
        self.settings.alpha_p = alpha_p;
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
        self.nu.upload(&vec![nu; self.dev.n_faces()])
    }

    /// Replace the device's fields by those of `s` (velocity, pressure, flux), for a run that goes
    /// on from the host's state. The case must be the one this solver was made from.
    pub fn load(&mut self, s: &Simple) -> Result<(), String> {
        for i in 0..3 {
            self.u[i].load(&s.u[i])?;
        }
        self.p.load(&s.p)?;
        self.flux.upload(&s.flux)?;
        if self.turb.is_some() {
            let dev = &self.dev;
            self.turb.as_mut().unwrap().load(dev, s)?;
        }
        Ok(())
    }

    /// Copy the device's velocity, pressure and fluxes into `s`.
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        for i in 0..3 {
            self.u[i].to_host(&mut s.u[i])?;
        }
        self.p.to_host(&mut s.p)?;
        s.flux = self.flux.download()?;
        if let Some(t) = &self.turb {
            t.to_host(s)?;
        }
        Ok(())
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

    /// The plans of an iteration in the order they run, for timing kernel by kernel
    /// ([`FvDevice::time_steps`]; the matrix terms add to what they find: timing is not a result).
    pub fn plans(&self) -> Vec<(&'static str, Plan)> {
        let mut v = vec![
            ("momentum matrices", self.assemble[self.limit_convection as usize].clone()),
            ("HbyA and flux", self.coefficients.clone()),
            ("pressure matrix", self.pressure_matrix.clone()),
            ("pressure flux", self.pressure_flux.clone()),
            ("correction and residuals", self.finish.clone()),
        ];
        if let Some(t) = &self.turb {
            v.extend(t.plans());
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

    /// The pressure solve of corrector `k`, with its matrix's assembly before it and, after the last
    /// one, the corrected flux, pressure and velocity and the residual sums after it, in the
    /// submissions of the solve (`merged`; the plans are idempotent: see [`SolveAround`]).
    /// `Some(sums)` when the correction has been made.
    fn solve_pressure(&mut self, last: bool, merged: bool) -> Result<(SolveInfo, Option<Vec<f64>>), String> {
        let c = self.linear.pressure;
        let method = if self.pressure_fallback.is_some() { DeviceMethod::Pcg } else { self.options.pressure };
        let mut before = self.pressure_matrix.clone();
        before.extend(&self.save_p);
        let around = SolveAround { before: merged.then_some(&before), after: (merged && last).then_some(&self.after_pressure), read: if merged && last { &[(&self.res, &self.res_stage)] } else { &[] } };
        let job = |m| SolveJob { a: &self.ap, x: &self.p.cells, method: m, c };
        let (mut infos, mut read) = match self.dev.solve_with(&[job(method)], &around) {
            Err(e) if matches!(method, DeviceMethod::PcgAmg(_)) => {
                self.pressure_fallback = Some(e);
                self.dev.solve_with(&[job(DeviceMethod::Pcg)], &around)?
            }
            r => r?,
        };
        Ok((infos.remove(0), if read.is_empty() { None } else { Some(read.remove(0)) }))
    }

    fn iterate_inner(&mut self) -> Result<Residuals, String> {
        let mut times = PhaseTimes::default();
        let mut t = Instant::now();
        let dims = self.dims;
        let mut info = IterationInfo::default();

        // The plans run in the submissions of the solves around them (the assembly of the matrices
        // before the momentum solves, the coefficients after them, ...), so an iteration is three
        // waits for the host when the solves' first blocks are enough; profiling runs them apart.
        let merged = !self.profile;

        // 1. momentum predictor
        let mut plan = self.assemble[(self.limit_convection) as usize].clone();
        plan.extend(&self.save_u);
        if !merged {
            self.dev.run(&plan);
            self.phase(&mut t, |x| &mut x.momentum_assembly, &mut times);
        }
        let mut res_u = [0.0; 3];
        let jobs: Vec<SolveJob> = (0..dims).map(|i| SolveJob { a: &self.b[i], x: &self.u[i].cells, method: self.options.momentum, c: self.linear.momentum }).collect();
        let around = SolveAround { before: merged.then_some(&plan), after: merged.then_some(&self.after_momentum), read: &[] };
        let rs = self.dev.solve_with(&jobs, &around)?.0;
        for (i, r) in rs.iter().enumerate() {
            res_u[i] = r.initial_residual;
            info.momentum_iterations[i] = r.iterations;
        }
        self.phase(&mut t, |x| &mut x.momentum_solve, &mut times);

        // 2. HbyA, r_at, the flux of HbyA
        if !merged {
            let plan = self.coefficients.clone();
            self.dev.run(&plan);
            self.phase(&mut t, |x| &mut x.coefficients, &mut times);
        }

        // 3. the pressure equation
        let mut res_p = 0.0;
        let last = self.non_orth_correctors.min(7);
        let mut sums = None;
        for k in 0..=last {
            if !merged {
                let plan = self.pressure_matrix.clone();
                self.dev.run(&plan);
                self.phase(&mut t, |x| &mut x.pressure_assembly, &mut times);
            }
            let (r, s) = self.solve_pressure(k == last, merged)?;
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
        let sums = match sums {
            Some(s) => s,
            None => {
                let plan = self.finish.clone();
                self.dev.run(&plan);
                self.res.download()?
            }
        };
        self.phase(&mut t, |x| &mut x.correction, &mut times);
        let total = sums[1] * 0.5 + 1e-300;

        // 5. turbulence, with the new fluxes and velocities
        let mut res_t = [0.0; 2];
        if let Some(tb) = self.turb.as_mut() {
            res_t = tb.step(&mut self.dev)?;
            self.phase(&mut t, |x| &mut x.turbulence, &mut times);
        }
        self.info = info;
        self.times = times;
        self.iterations += 1;
        Ok(Residuals { u: res_u, p: res_p, continuity: sums[0] / total, turbulence: res_t, scalars: 0.0 })
    }
}
