//! The k-ω SST turbulence model on the device: [`GpuTurbulence`].
//!
//! [`KOmegaSst::update`](crate::turbulence::sst::KOmegaSst) and the wall state it rests on
//! ([`WallState::update`](crate::turbulence::WallState::update)), step for step, on fields that stay on
//! the device. One [`GpuTurbulence::step`] is `Turbulence::update` of the CPU after a SIMPLEC
//! iteration's flux and velocity correction:
//!
//! 1. the velocity gradients (least squares, boundary values of the patches that are not fixed from
//!    them, the gradient again), the strain rate `S² = 2 S_ij S_ij`;
//! 2. the wall state of every wall face ([`WallTreatment`]): the speed along the wall at the first cell
//!    centre moved onto the wall normal, the friction velocity (the sublayer's `√(ν u_t/d)` with
//!    [`WallTreatment::LowYPlus`], Spalding's law solved by Newton's method otherwise), y⁺ and the
//!    viscosity of the momentum flux through the face ν_w;
//! 3. the near-wall values: ω held in the cells next to walls (Menter's `6ν/(β₁d²)`, blended with
//!    the log layer's `u_τ/(√β* κ d)` by the treatment), the faces' ω and k, the weight of the
//!    log-layer form of k's production;
//! 4. the gradients of k and ω, the blending function F1, the cross diffusion, the production
//!    (limited, `min(ν_t S², 10 β* k ω)`, blended with the log layer's in the wall cells);
//! 5. the equations of k and ω assembled with the device operators (limited-linear convection by the
//!    latest flux, diffusion with the non-orthogonal correction, the near-wall flux factor of ω's
//!    diffusivity, the explicit parts that take more out of a cell than they put in linearised in the
//!    cell value, the sources, implicit under-relaxation, the cells next to walls frozen at their ω) and
//!    solved by BiCGStab to a tenth of the initial residual (the CPU's controls, which can be changed);
//! 6. the floors of k and ω and the eddy viscosity `a₁ k / max(a₁ ω, F₂ S)`.
//!
//! The momentum equations take `ν + ν_t` on the faces (linear interpolation of the cells' values, the
//! owner's on boundary faces, ν_w on wall faces) from [`GpuTurbulence::viscosity_step`], the first step
//! of every iteration's momentum plan. The wall distance is the CPU's ([`crate::turbulence::wall_distance`],
//! computed once when the model is enabled on the host) uploaded with the case.
//!
//! # A viscosity that varies
//!
//! With a non-Newtonian fluid ([`GpuViscosity`]) the model takes the laminar viscosity of each cell and of each wall face where the
//! host's does ([`Turbulence::local_nu`](crate::turbulence::Turbulence)): the kernels with the suffix `_v` (the wall state, the near-wall
//! ω, F1 and the cross diffusion, the diffusivities, F2 and ν_t, the detached-eddy length scale and shielding) read the viscosity of
//! the cell, or of the boundary face, from the device's own copy of the fluid's viscosity of the latest iteration, instead of the
//! scalar `nu` of the other kernels, which stay as they were for a fluid with one viscosity. The momentum equations take the
//! turbulent face viscosity (the wall state's on wall faces) with the fluid's own laminar viscosity of the face in place of
//! the reference one (`k_t_nu_eff_v`), as the host's momentum equations do.
//!
//! # Arithmetic
//!
//! The arithmetic is the CPU's, operation for operation, except for the transcendental functions: a
//! 64-bit shader has none (Vulkan's `exp`, `log` and `tanh` are 32-bit), so [`prelude`] writes `exp` by range
//! reduction and a Taylor series, `log` by Halley's iteration from the 32-bit logarithm, and `tanh` from
//! `exp`, all accurate to a few units of the last place. The tests compare the iteration histories and the
//! fields with the CPU's to 1e-8 in 64-bit numbers (reached: 1e-10) when both solve their linear systems
//! to a tight tolerance; in 32-bit numbers U and p agree to 1e-3 and k, ω and ν_t to 3e-3 on a boundary
//! layer mesh (the matrices of ω hold 10² to 10⁶, which leaves 32-bit numbers three or four digits in the
//! cells next to the wall cells, and the first iteration's solve two).
//!
//! # Transient runs
//!
//! For a case with [`Simple::transient`] the k and ω equations have the time term of `solve_transport`
//! (`ddt_moving` without a moving mesh), a step ([`FvDevice::ddt`]) after the linearisation of the explicit parts
//! and before the sources and the relaxation; [`GpuTurbulence::store_old`], [`GpuTurbulence::drop_old`] and
//! [`GpuTurbulence::set_time`] are `Turbulence::store_old` and `drop_old` and the constants of the time
//! terms. The two equations are solved side by side in one submission ([`GpuTurbulence::step`]).
//!
//! # Detached-eddy simulation
//!
//! A model that is SST-DES, -DDES or -IDDES ([`Model::SstDes`](crate::turbulence::Model::SstDes)) has, in step 4 of
//! an update, [`Des::sst`](crate::turbulence::des::Des::sst) of the CPU as two kernels: the vorticity (`k_t_vort`,
//! next to the strain) and, after F1, `k_t_des`, which makes the factor l_RANS/l that multiplies the destruction
//! β* ω of k, the upwind weight σ of the hybrid convection of momentum, and the shielding and LES region of the
//! cells (the fields a scene shows). The k equation takes the factor in its sources (`k_t_srck_des`), and the
//! momentum equations take σ ([`GpuTurbulence::sigma`]) from the update before, as the CPU's do
//! ([`FvDevice::convection_hybrid`]). The cell sizes h_max are the CPU's, uploaded with the case.
//!
//! # Not on the device
//!
//! The other models (large-eddy simulation is [`GpuLes`](super::GpuLes), Spalart–Allmaras is [`GpuSa`](super::GpuSa), the realizable k-ε model is [`GpuKe`](super::GpuKe)),
//! SST's transition (γ, γ-Re_θ), SA-DES and SAS, the curvature correction, QCR and rough walls:
//! [`Turbulence::gpu_blockers`](crate::turbulence::Turbulence::gpu_blockers) names them and
//! [`GpuSimple::new`](super::GpuSimple::new) returns an error.

#![allow(clippy::needless_range_loop)]

use super::context::Precision;
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{Ddt, FvDevice, Op, Plan, SolveAround, SolveJob, Step};
use super::krylov::DeviceMethod;
use super::viscosity::GpuViscosity;
use crate::ops::{Convection, TimeScheme};
use crate::simple::Simple;
use crate::solve::{Controls, SolveInfo};
use crate::turbulence::wall::B;
use crate::turbulence::{Turbulence, WallTreatment, KAPPA, ROW_LIMIT};

/// The mathematical functions the kernels need, per precision: `rexp`, `rlog`, `rtanh` and the stopping
/// tolerance of the Newton iteration of the wall law, `SPALD_TOL`. 32-bit shaders use the builtins. A
/// 64-bit shader has no `exp`, `log` or `tanh` (the SPIR-V extended instructions are 32-bit only), so
/// they are made of the arithmetic it has: `exp` from `e^x = 2^k e^r`, `r` in ±ln 2 / 2 by a Taylor
/// series of 14 terms and `2^k` by repeated squaring; `log` by three Halley steps
/// `y ← y + 2 (x − e^y) / (x + e^y)` from the 32-bit logarithm; `tanh` as `1 − 2 / (e^{2x} + 1)`.
pub(crate) fn prelude(prec: Precision) -> String {
    match prec {
        Precision::F32 => "const SPALD_TOL: real = 5e-6;\n\
             fn rexp(x: real) -> real { return exp(clamp(x, real(-80), real(80))); }\n\
             fn rlog(x: real) -> real { return log(x); }\n\
             fn rtanh(x: real) -> real { return tanh(clamp(x, real(-20), real(20))); }\n\
             const SA_TOL: real = 5e-6;\n\
             fn rpow(x: real, e: real) -> real { return pow(x, e); }\n\
             fn ratan2(y: real, x: real) -> real { return atan2(y, x); }\n\
             fn racos(x: real) -> real { return acos(clamp(x, real(-1), real(1))); }\n\
             fn rcos(x: real) -> real { return cos(x); }\n"
            .to_string(),
        Precision::F64 => "const SPALD_TOL: real = 1e-12;
fn rexp(x0: real) -> real {
    let x = clamp(x0, real(-700), real(700));
    let kf = floor(x * real(1.4426950408889634) + real(0.5));
    let r = (x - kf * real(0.693147180369123816490)) - kf * real(1.90821492927058770002e-10);
    var term = real(1);
    var sum = real(1);
    for (var i = 1; i <= 14; i = i + 1) {
        term = term * r / real(i);
        sum = sum + term;
    }
    var k = i32(abs(kf));
    var b = real(2);
    if (kf < real(0)) { b = real(0.5); }
    var s = real(1);
    for (var j = 0; j < 11; j = j + 1) {
        if ((k & 1) != 0) { s = s * b; }
        k = k >> 1u;
        if (k == 0) { break; }
        b = b * b;
    }
    return sum * s;
}
fn rlog(x0: real) -> real {
    // an argument beyond the 32-bit range of the starting value is scaled into it by powers of 1e30
    var x = max(x0, real(1e-300));
    var shift = real(0);
    for (var i = 0; i < 11; i = i + 1) {
        if (x > real(1e30)) {
            x = x * real(1e-30);
            shift = shift + real(69.07755278982137);
        } else if (x < real(1e-30)) {
            x = x * real(1e30);
            shift = shift - real(69.07755278982137);
        }
    }
    var y = real(log(f32(x)));
    for (var i = 0; i < 3; i = i + 1) {
        let e = rexp(y);
        y = y + real(2) * (x - e) / (x + e);
    }
    return y + shift;
}
fn rtanh(x: real) -> real {
    let z = abs(x);
    var t = real(1);
    if (z < real(20)) {
        let e = rexp(real(2) * z);
        t = real(1) - real(2) / (e + real(1));
    }
    return select(t, -t, x < real(0));
}
const SA_TOL: real = 1e-13;
fn rpow(x: real, e: real) -> real { return rexp(e * rlog(x)); }
fn ratan(x: real) -> real {
    var z = abs(x);
    let inv = z > real(1);
    if (inv) { z = real(1) / z; }
    z = z / (real(1) + sqrt(real(1) + z * z));
    z = z / (real(1) + sqrt(real(1) + z * z));
    let z2 = z * z;
    var term = z;
    var sum = z;
    for (var i = 1; i <= 14; i = i + 1) {
        term = -term * z2;
        sum = sum + term / real(2 * i + 1);
    }
    var r = real(4) * sum;
    if (inv) { r = real(1.5707963267948966) - r; }
    return select(r, -r, x < real(0));
}
fn ratan2(y: real, x: real) -> real {
    if (x > real(0)) { return ratan(y / x); }
    if (x < real(0)) {
        let a = ratan(y / x);
        return select(a - real(3.141592653589793), a + real(3.141592653589793), y >= real(0));
    }
    return select(real(0), select(real(-1.5707963267948966), real(1.5707963267948966), y > real(0)), y != real(0));
}
fn racos(x0: real) -> real {
    // acos(x) = atan2(sqrt((1 - x)(1 + x)), x): 1 - x is exact near 1, so the digits near +-1 are the argument's own
    let x = clamp(x0, real(-1), real(1));
    return ratan2(sqrt((real(1) - x) * (real(1) + x)), x);
}
fn rcos(x: real) -> real {
    // the Taylor series, for the |x| <= 2 the realizable C_mu needs (an angle in [0, pi/3])
    let x2 = x * x;
    var term = real(1);
    var sum = real(1);
    for (var i = 1; i <= 16; i = i + 1) {
        term = -term * x2 / real((2 * i - 1) * (2 * i));
        sum = sum + term;
    }
    return sum;
}
"
        .to_string(),
    }
}

/// k-ω SST on the device: the fields, the wall state and the plans of one update.
pub struct GpuTurbulence {
    /// Turbulent kinetic energy and specific dissipation rate, with their boundary values and conditions.
    pub k: GpuField,
    pub omega: GpuField,
    /// Eddy viscosity (cells).
    pub nut: GpuArray,
    /// The blending function F1 of the last update (cells).
    pub f1: GpuArray,
    /// Wall distance of every cell.
    pub y: GpuArray,
    /// S² of the last update (cells).
    pub s2: GpuArray,
    /// The wall state of the last update, one number per boundary face (zero, or ν for `wall_nu`,
    /// on the faces that are not walls): friction velocity, y⁺, the viscosity of the momentum flux, the
    /// speed along the wall of the first cell.
    pub wall_u_tau: GpuArray,
    pub wall_y_plus: GpuArray,
    pub wall_nu: GpuArray,
    pub wall_u_t: GpuArray,
    /// 1 on the faces of wall patches, 0 on the others (one number per boundary face).
    pub wall_mask: GpuArray,
    /// 1 on the wall faces that say what the turbulence of their cell is ([`WallFace::governs`](crate::turbulence::WallFace::governs)), 0 on the others.
    governs: GpuArray,
    /// The controls of the linear solves of k and ω (the CPU's: a tenth of the initial residual, at most
    /// 200 iterations).
    pub controls: Controls,
    /// The initial residuals of the last k and ω solves.
    pub residuals: [f64; 2],
    /// What the last k and ω solves did (iterations, final residual).
    pub solves: [Option<SolveInfo>; 2],
    /// The velocity gradients, one cell vector per component (as of the last update), and the
    /// gradients of k and ω.
    pub grad_u: [GpuArray; 3],
    pub grad_k: GpuArray,
    pub grad_omega: GpuArray,
    pub k_matrix: DeviceMatrix,
    pub omega_matrix: DeviceMatrix,
    pub treatment: WallTreatment,
    /// The detached-eddy simulation's arrays, for SST-DES, -DDES and -IDDES.
    pub des: Option<GpuDes>,
    alpha: f64,
    nu: f64,
    /// With a non-Newtonian fluid: the laminar viscosity the model and the momentum viscosity are made from.
    variable: Option<VariableViscosity>,
    relax: Vec<Op>,
    nu_ops: Vec<Op>,
    /// The time terms of the k and ω equations (in that order) when the case is transient.
    ddts: Vec<Ddt>,
    plan_a: Plan,
    plan_b: Plan,
    wall_faces: Vec<usize>,
}

/// What a model on a non-Newtonian fluid needs besides the viscosity's own arrays ([`GpuViscosity`]): the molecular viscosity the
/// last wall state used on every boundary face (`WallState::nu_mol`; the momentum viscosity of the wall faces is moved by
/// it), and the laminar viscosity of every face the momentum viscosity replaces the reference by.
#[derive(Clone)]
pub(super) struct VariableViscosity {
    pub(super) nu_mol: GpuArray,
    pub(super) face: GpuArray,
}

/// What a detached-eddy simulation on SST keeps on the device (cells): the upwind weight σ of the hybrid convection, the
/// factor l_RANS/l of the destruction of k, the shielding function and the LES region of the last update, W² and the
/// longest edge h_max of every cell.
pub struct GpuDes {
    pub sigma: GpuArray,
    pub factor: GpuArray,
    pub shielding: GpuArray,
    pub les_region: GpuArray,
    pub w2: GpuArray,
    pub h_max: GpuArray,
    op: Option<Op>,
}

pub(super) fn treatment_code(t: WallTreatment) -> u32 {
    match t {
        WallTreatment::LowYPlus => 0,
        WallTreatment::AllYPlus => 1,
        WallTreatment::WallFunctions => 2,
    }
}

impl GpuTurbulence {
    /// The turbulence of `s` on the device: k, ω, ν_t, the wall distance and the wall state are those of
    /// the host's case, the equations use the velocity components `u` and the face flux `flux` of the
    /// flow solver (buffers the plans are bound to). `Err` for what the device does not have
    /// ([`Turbulence::gpu_blockers`]).
    pub fn new(dev: &FvDevice, s: &Simple, u: &[GpuField; 3], flux: &GpuArray, visc: Option<&GpuViscosity>) -> Result<GpuTurbulence, String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        Self::with_viscosity(dev, t, s.settings.nu, s.transient.as_ref().map(|tr| (tr.dt, tr.scheme)), u, flux, visc)
    }

    /// The model `t` on the device for a flow solver that is not a [`Simple`] ([`GpuTwoPhase`](super::GpuTwoPhase)
    /// runs it in the kinematic form with the water's viscosity `nu`): as [`GpuTurbulence::new`], with the time
    /// step and scheme of the time terms (`None`: steady) given directly.
    pub fn from_turbulence(dev: &FvDevice, t: &Turbulence, nu: f64, time: Option<(f64, TimeScheme)>, u: &[GpuField; 3], flux: &GpuArray) -> Result<GpuTurbulence, String> {
        Self::with_viscosity(dev, t, nu, time, u, flux, None)
    }

    /// [`GpuTurbulence::from_turbulence`] for a flow solver whose host update takes the boundary values of the velocity as they are
    /// ([`GpuTwoPhase`](super::GpuTwoPhase) and [`GpuTwoFluid`](super::GpuTwoFluid): both end a correction with the plain boundary values, the
    /// cell's on a boundary that holds no velocity, and the model's gradient uses them as they stand). The update then does not rebuild the
    /// boundary values of the velocity components from their gradient (the tangential correction of the faces that are not normal to the line
    /// from the cell, which the flow solver of the single phase does before the model runs), and leaves the velocity fields untouched.
    pub fn from_turbulence_as_given(dev: &FvDevice, t: &Turbulence, nu: f64, time: Option<(f64, TimeScheme)>, u: &[GpuField; 3], flux: &GpuArray) -> Result<GpuTurbulence, String> {
        Self::build(dev, t, nu, time, u, flux, None, false)
    }

    /// [`GpuTurbulence::from_turbulence`] for a fluid whose molecular viscosity varies from cell to cell and from wall face to
    /// face (`visc`: a non-Newtonian fluid, [`GpuViscosity`]): the model takes the viscosity of the cell in its blending and
    /// damping functions and diffusivities, the wall treatment that of each wall face, and the momentum viscosity replaces the
    /// reference value by the face's own, all as the host's do with [`Turbulence::local_nu`]. `nu` is the reference viscosity
    /// ([`Simple::settings`](crate::simple::Simple)), which the momentum viscosity is built from before the replacement.
    pub fn with_viscosity(
        dev: &FvDevice,
        t: &Turbulence,
        nu: f64,
        time: Option<(f64, TimeScheme)>,
        u: &[GpuField; 3],
        flux: &GpuArray,
        visc: Option<&GpuViscosity>,
    ) -> Result<GpuTurbulence, String> {
        Self::build(dev, t, nu, time, u, flux, visc, true)
    }

    /// The constructors' common part; `boundary_from_gradient` says whether the update rebuilds the velocity's boundary values from its gradient.
    #[allow(clippy::too_many_arguments)]
    fn build(
        dev: &FvDevice,
        t: &Turbulence,
        nu: f64,
        time: Option<(f64, TimeScheme)>,
        u: &[GpuField; 3],
        flux: &GpuArray,
        visc: Option<&GpuViscosity>,
        boundary_from_gradient: bool,
    ) -> Result<GpuTurbulence, String> {
        let blockers = t.gpu_blockers();
        if !blockers.is_empty() {
            return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
        }
        let sst = t.sst().ok_or("the turbulence model is not k-ω SST")?;
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let ctx = dev.ctx.clone();
        let prec = dev.prec;
        let ni = dev.n_internal();
        let des = match &sst.des {
            Some(d) => {
                let h_max = dev.cell_scalar("des-h-max")?;
                h_max.upload(&d.sizes.h_max)?;
                Some(GpuDes {
                    sigma: dev.cell_scalar("des-sigma")?,
                    factor: dev.cell_scalar("des-factor")?,
                    shielding: dev.cell_scalar("des-shielding")?,
                    les_region: dev.cell_scalar("des-les-region")?,
                    w2: dev.cell_scalar("vorticity-squared")?,
                    h_max,
                    op: None,
                })
            }
            None => None,
        };

        let k = dev.field_from(&sst.k)?;
        let omega = dev.field_from(&sst.omega)?;
        let nut = dev.cell_scalar("nut")?;
        let f1 = dev.cell_scalar("f1")?;
        let y = dev.cell_scalar("wall-distance")?;
        let s2 = dev.cell_scalar("strain-squared")?;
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
        let grad_omega = dev.cell_vector("grad-omega")?;
        let k_matrix = dev.matrix()?;
        let omega_matrix = dev.matrix()?;
        // the source of the plain (upwind, no non-orthogonal part) matrix the linearisation of the explicit parts compares with
        let plain = dev.cell_scalar("plain-source")?;
        // the coefficients of the equation being made without its sinks, and what its rows are scaled by (`tame_rows`)
        let own = dev.cell_scalar("own-coefficients")?;
        let share = dev.cell_scalar("row-shares")?;
        let gam_k = dev.cell_scalar("gamma-k")?;
        let gam_w = dev.cell_scalar("gamma-omega")?;
        let gam_kf = dev.face_scalar("gamma-k-face")?;
        let gam_wf = dev.face_scalar("gamma-omega-face")?;
        let cross = dev.cell_scalar("cross-diffusion")?;
        let prod = dev.cell_scalar("production")?;
        let held = dev.cell_scalar("held-cells")?;
        let nw_mean = dev.cell_scalar("near-wall-source-factor")?;
        let nw_weight = dev.cell_scalar("wall-weight")?;
        let nw_prod = dev.cell_scalar("wall-production")?;
        let nw_omega_face = boundary("near-wall-omega")?;
        let nw_weight_face = boundary("near-wall-weight")?;
        let nw_prod_face = boundary("near-wall-production")?;
        let wdu = GpuArray::new(&ctx, prec, "wall-velocity-difference", nb, 3)?;
        let variable = match visc {
            Some(v) => Some(VariableViscosity { nu_mol: boundary("wall-molecular-viscosity")?, face: v.face.clone() }),
            None => None,
        };

        let mut tb = GpuTurbulence {
            k,
            omega,
            nut,
            f1,
            y,
            s2,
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
            grad_omega,
            k_matrix,
            omega_matrix,
            treatment: t.wall.treatment,
            des,
            alpha: sst.alpha,
            nu,
            variable,
            relax: Vec::new(),
            nu_ops: Vec::new(),
            ddts: Vec::new(),
            plan_a: Plan::new(),
            plan_b: Plan::new(),
            wall_faces,
        };
        tb.upload_host_state(t, sst.nut.as_slice(), ni)?;
        tb.y.upload(&t.y)?;

        let ekb = (-KAPPA * B).exp();
        let transient = time.is_some();
        let mut ddts: Vec<Ddt> = Vec::new();
        let code = treatment_code(t.wall.treatment);
        let scheme: Convection = t.convection;
        let mut nu_ops: Vec<Op> = Vec::new();
        let mut a = Plan::new();
        let mut b = Plan::new();
        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        {
            let plan = &mut a;
            // 1. the velocity gradients with the boundary values from them, and S²
            if boundary_from_gradient {
                dev.look_beside_walls(plan, [&u[0], &u[1], &u[2]], 3, &tb.grad_u[0])?;
            }
            for i in 0..3 {
                dev.grad_least_squares(plan, &u[i], &tb.grad_u[i])?;
                if boundary_from_gradient {
                    dev.take_walls_off(plan, i, &tb.grad_u[i])?;
                    dev.update_boundary(plan, &u[i], Some(&tb.grad_u[i]))?;
                    dev.grad_least_squares_again(plan, &u[i], &tb.grad_u[i])?;
                }
            }
            step(plan, dev.op("k_t_strain", &[], &[(Ia, &tb.grad_u[0].buf), (Ib, &tb.grad_u[1].buf), (Ic, &tb.grad_u[2].buf), (Oa, &tb.s2.buf)], &[], &[], n))?;
            if let Some(d) = &tb.des {
                step(plan, dev.op("k_t_vort", &[], &[(Ia, &tb.grad_u[0].buf), (Ib, &tb.grad_u[1].buf), (Ic, &tb.grad_u[2].buf), (Oa, &d.w2.buf)], &[], &[], n))?;
            }
            // 2. the wall state
            for i in 0..3 {
                step(
                    plan,
                    dev.op("k_t_wall_du", &[Own, Sf, Dlt], &[(Ia, &tb.wall_mask.buf), (Ib, &u[i].cells.buf), (Ic, &u[i].boundary.buf), (Ie, &tb.grad_u[i].buf), (Oa, &wdu.buf)], &[], &[i as u32], nb),
                )?;
            }
            let op = match (visc, &tb.variable) {
                (Some(v), Some(var)) => dev.op(
                    "k_t_wall_state_v",
                    &[Sf, Dlt],
                    &[
                        (Ia, &tb.wall_mask.buf),
                        (Ib, &wdu.buf),
                        (Ic, &v.field.boundary.buf),
                        (Oa, &tb.wall_u_tau.buf),
                        (Ob, &tb.wall_y_plus.buf),
                        (Oc, &tb.wall_nu.buf),
                        (Od, &tb.wall_u_t.buf),
                        (Oe, &var.nu_mol.buf),
                    ],
                    &[ekb],
                    &[code],
                    nb,
                )?,
                _ => {
                    let op = dev.op(
                        "k_t_wall_state",
                        &[Sf, Dlt],
                        &[(Ia, &tb.wall_mask.buf), (Ib, &wdu.buf), (Oa, &tb.wall_u_tau.buf), (Ob, &tb.wall_y_plus.buf), (Oc, &tb.wall_nu.buf), (Od, &tb.wall_u_t.buf)],
                        &[nu, ekb],
                        &[code],
                        nb,
                    )?;
                    nu_ops.push(op.clone());
                    op
                }
            };
            plan.push(Step::Dispatch(op));
            // 3. the near-wall values: faces, then the cells that are held at them
            let nw_io = [
                (Ia, &tb.wall_mask.buf),
                (Ib, &tb.wall_u_tau.buf),
                (Ic, &tb.wall_y_plus.buf),
                (Id, &tb.k.cells.buf),
                (Oa, &tb.omega.boundary.buf),
                (Ob, &tb.k.boundary.buf),
                (Oc, &nw_omega_face.buf),
                (Od, &nw_weight_face.buf),
                (Oe, &nw_prod_face.buf),
            ];
            let op = match visc {
                Some(v) => {
                    let mut io = nw_io.to_vec();
                    io.push((Ie, &v.field.boundary.buf));
                    dev.op("k_t_nw_face_v", &[Own, Sf, Dlt], &io, &[], &[code], nb)?
                }
                None => {
                    let op = dev.op("k_t_nw_face", &[Own, Sf, Dlt], &nw_io, &[nu], &[code], nb)?;
                    nu_ops.push(op.clone());
                    op
                }
            };
            plan.push(Step::Dispatch(op));
            step(
                plan,
                dev.op(
                    "k_t_nw_cell",
                    &[Cst, Cfc],
                    &[(Ia, &tb.governs.buf), (Ib, &nw_omega_face.buf), (Ic, &nw_weight_face.buf), (Id, &nw_prod_face.buf), (Oa, &held.buf), (Ob, &tb.omega.cells.buf), (Oc, &nw_weight.buf), (Od, &nw_prod.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            // 4. the gradients of k and ω (boundary values from the first), F1, the production
            dev.grad_least_squares(plan, &tb.k, &tb.grad_k)?;
            dev.update_boundary(plan, &tb.k, Some(&tb.grad_k))?;
            dev.carry_in(plan, &tb.k, flux, &t.wall.patches)?;
            dev.grad_least_squares(plan, &tb.omega, &tb.grad_omega)?;
            dev.update_boundary(plan, &tb.omega, Some(&tb.grad_omega))?;
            dev.carry_in(plan, &tb.omega, flux, &t.wall.patches)?;
            dev.grad_least_squares_again(plan, &tb.k, &tb.grad_k)?;
            dev.grad_least_squares_again(plan, &tb.omega, &tb.grad_omega)?;
            let f1_io = [(Ia, &tb.k.cells.buf), (Ib, &tb.omega.cells.buf), (Ic, &tb.y.buf), (Ie, &tb.grad_k.buf), (Ig, &tb.grad_omega.buf), (Oa, &tb.f1.buf), (Ob, &cross.buf)];
            let op = match visc {
                Some(v) => {
                    let mut io = f1_io.to_vec();
                    io.push((Ih, &v.field.cells.buf));
                    dev.op("k_t_f1_v", &[], &io, &[], &[], n)?
                }
                None => {
                    let op = dev.op("k_t_f1", &[], &f1_io, &[nu], &[], n)?;
                    nu_ops.push(op.clone());
                    op
                }
            };
            plan.push(Step::Dispatch(op));
            // detached-eddy simulation: the factor on the destruction of k, σ, from k, ω, the last ν_t, F1, S² and W²
            if let Some(d) = tb.des.as_mut() {
                let variant = match sst.des.as_ref().map(|x| x.variant) {
                    Some(crate::turbulence::des::Variant::Des) => 0,
                    Some(crate::turbulence::des::Variant::Ddes) => 1,
                    _ => 2,
                };
                let tau = sst.des.as_ref().map_or(1.0, |x| x.time_scale);
                let cmu15 = crate::turbulence::C_MU.powf(1.5);
                let des_io =
                    [(Ia, &tb.k.cells.buf), (Ib, &tb.omega.cells.buf), (Ic, &tb.nut.buf), (Id, &tb.f1.buf), (Ie, &tb.s2.buf), (Ig, &d.w2.buf), (Ih, &tb.y.buf), (Ii, &d.h_max.buf)];
                let op = match visc {
                    Some(v) => {
                        // two kernels: the factor, the shielding and the LES region; the upwind weight
                        let mut io = des_io.to_vec();
                        io.extend([(Ij, &v.field.cells.buf), (Oa, &d.factor.buf), (Oc, &d.shielding.buf), (Od, &d.les_region.buf)]);
                        plan.push(Step::Dispatch(dev.op("k_t_des_v", &[], &io, &[], &[variant], n)?));
                        let sigma_io = [(Ic, &tb.nut.buf), (Id, &tb.f1.buf), (Ie, &tb.s2.buf), (Ig, &d.w2.buf), (Ii, &d.h_max.buf), (Ij, &v.field.cells.buf), (Oa, &d.sigma.buf)];
                        dev.op("k_t_des_sigma_v", &[], &sigma_io, &[tau, cmu15], &[], n)?
                    }
                    None => {
                        let mut io = des_io.to_vec();
                        io.extend([(Oa, &d.factor.buf), (Ob, &d.sigma.buf), (Oc, &d.shielding.buf), (Od, &d.les_region.buf)]);
                        let op = dev.op("k_t_des", &[], &io, &[nu, tau, cmu15], &[variant], n)?;
                        nu_ops.push(op.clone());
                        op
                    }
                };
                d.op = Some(op.clone());
                plan.push(Step::Dispatch(op));
            }
            step(
                plan,
                dev.op(
                    "k_t_prod",
                    &[],
                    &[(Ia, &tb.nut.buf), (Ib, &tb.s2.buf), (Ic, &tb.k.cells.buf), (Id, &tb.omega.cells.buf), (Ie, &nw_weight.buf), (Ig, &nw_prod.buf), (Oa, &prod.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            // 5. the diffusivities on the faces, and the two matrices
            let op = match visc {
                Some(v) => dev.op("k_t_gam_v", &[], &[(Ia, &tb.f1.buf), (Ib, &tb.nut.buf), (Ic, &v.field.cells.buf), (Oa, &gam_k.buf), (Ob, &gam_w.buf)], &[], &[], n)?,
                None => {
                    let op = dev.op("k_t_gam", &[], &[(Ia, &tb.f1.buf), (Ib, &tb.nut.buf), (Oa, &gam_k.buf), (Ob, &gam_w.buf)], &[nu], &[], n)?;
                    nu_ops.push(op.clone());
                    op
                }
            };
            plan.push(Step::Dispatch(op));
            dev.interpolate(plan, &gam_k, &gam_kf)?;
            dev.interpolate(plan, &gam_w, &gam_wf)?;
            step(plan, dev.op("k_t_nwflux", &[Own, Nbr, Wt], &[(Ia, &tb.y.buf), (Ib, &tb.omega.cells.buf), (Oa, &gam_wf.buf)], &[], &[], dev.n_internal()))?;
            // the production and destruction of ω as their mean over each cell for the profile of ω around it
            step(plan, dev.op("k_t_nwsrc", &[Own, Nbr, Wt, Cst, Cfc], &[(Ia, &tb.y.buf), (Ib, &tb.omega.cells.buf), (Ic, &held.buf), (Oa, &nw_mean.buf)], &[], &[], n))?;

            // k: convection and diffusion, the plain upwind version for the linearisation, sources
            let spare = dev.spare_slopes()?;
            let along = dev.along_layers(plan, &tb.k, &tb.grad_k, &spare)?;
            dev.zero_matrix(plan, &tb.k_matrix);
            dev.convection(plan, &tb.k_matrix, flux, &tb.k, scheme, Some(along))?;
            dev.laplacian(plan, &tb.k_matrix, &gam_kf, &tb.k, Some(&tb.grad_k))?;
            dev.plain_boundary_source(plan, &plain, flux, &gam_kf, &tb.k)?;
            step(
                plan,
                dev.op("k_t_loss", &[], &[(Ia, &plain.buf), (Ib, &tb.k.cells.buf), (Oa, &tb.k_matrix.source.buf), (Ob, &tb.k_matrix.diag.buf), (Oc, &own.buf)], &[], &[], n),
            )?;
            // the time term comes after the linearisation of the explicit parts (`solve_transport`)
            if transient {
                ddts.push(dev.ddt_own(plan, &tb.k_matrix, &tb.k, &own)?);
            }
            match &tb.des {
                Some(d) => step(
                    plan,
                    dev.op("k_t_srck_des", &[Vol], &[(Ia, &prod.buf), (Ib, &tb.omega.cells.buf), (Ic, &d.factor.buf), (Oa, &tb.k_matrix.diag.buf), (Ob, &tb.k_matrix.source.buf)], &[], &[], n),
                )?,
                None => step(plan, dev.op("k_t_srck", &[Vol], &[(Ia, &prod.buf), (Ib, &tb.omega.cells.buf), (Oa, &tb.k_matrix.diag.buf), (Ob, &tb.k_matrix.source.buf)], &[], &[], n))?,
            }
            let relax_k = dev.relax(plan, &tb.k_matrix, &tb.k.cells, tb.alpha)?;
            dev.tame_rows(plan, &tb.k_matrix, &own, &share, ROW_LIMIT)?;

            // ω: the same, with the held cells frozen
            let along = dev.along_layers(plan, &tb.omega, &tb.grad_omega, &spare)?;
            dev.zero_matrix(plan, &tb.omega_matrix);
            dev.convection(plan, &tb.omega_matrix, flux, &tb.omega, scheme, Some(along))?;
            dev.laplacian(plan, &tb.omega_matrix, &gam_wf, &tb.omega, Some(&tb.grad_omega))?;
            dev.plain_boundary_source(plan, &plain, flux, &gam_wf, &tb.omega)?;
            step(
                plan,
                dev.op(
                    "k_t_loss",
                    &[],
                    &[(Ia, &plain.buf), (Ib, &tb.omega.cells.buf), (Oa, &tb.omega_matrix.source.buf), (Ob, &tb.omega_matrix.diag.buf), (Oc, &own.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            if transient {
                ddts.push(dev.ddt_own(plan, &tb.omega_matrix, &tb.omega, &own)?);
            }
            step(
                plan,
                dev.op(
                    "k_t_srcw",
                    &[Vol],
                    &[(Ia, &tb.f1.buf), (Ib, &prod.buf), (Ic, &tb.nut.buf), (Id, &tb.s2.buf), (Ie, &cross.buf), (Ig, &tb.omega.cells.buf), (Ih, &nw_mean.buf), (Oa, &tb.omega_matrix.diag.buf), (Ob, &tb.omega_matrix.source.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            let relax_w = dev.relax(plan, &tb.omega_matrix, &tb.omega.cells, tb.alpha)?;
            dev.tame_rows(plan, &tb.omega_matrix, &own, &share, ROW_LIMIT)?;
            step(
                plan,
                dev.op(
                    "k_t_freeze_rows",
                    &[Own, Nbr, Cst, Cfc],
                    &[(Ia, &held.buf), (Ib, &tb.omega_matrix.upper.buf), (Ic, &tb.omega_matrix.lower.buf), (Id, &tb.omega.cells.buf), (Oa, &tb.omega_matrix.diag.buf), (Ob, &tb.omega_matrix.source.buf)],
                    &[],
                    &[],
                    n,
                ),
            )?;
            step(plan, dev.op("k_t_freeze_faces", &[Own, Nbr], &[(Ia, &held.buf), (Oa, &tb.omega_matrix.upper.buf), (Ob, &tb.omega_matrix.lower.buf)], &[], &[], dev.n_internal()))?;
            tb.relax = vec![relax_k, relax_w];
        }
        {
            // 6. the floors and the eddy viscosity from the new k and ω
            let plan = &mut b;
            step(plan, dev.op("k_t_floor", &[], &[(Oa, &tb.k.cells.buf)], &[1e-16], &[], n))?;
            step(plan, dev.op("k_t_floor", &[], &[(Oa, &tb.omega.cells.buf)], &[1e-10], &[], n))?;
            let nut_io = [(Ia, &tb.k.cells.buf), (Ib, &tb.omega.cells.buf), (Ic, &tb.y.buf), (Id, &tb.s2.buf), (Oa, &tb.nut.buf)];
            let op = match visc {
                Some(v) => {
                    let mut io = nut_io.to_vec();
                    io.push((Ie, &v.field.cells.buf));
                    dev.op("k_t_nut_v", &[], &io, &[], &[], n)?
                }
                None => {
                    let op = dev.op("k_t_nut", &[], &nut_io, &[nu], &[], n)?;
                    nu_ops.push(op.clone());
                    op
                }
            };
            plan.push(Step::Dispatch(op));
        }
        tb.nu_ops = nu_ops;
        tb.ddts = ddts;
        tb.plan_a = a;
        tb.plan_b = b;
        if let Some((dt, scheme)) = time {
            tb.set_time(dt, scheme);
        }
        Ok(tb)
    }

    /// The step that makes the viscosity of the momentum flux on every face, `ν + ν_t` (see the module
    /// head), into `nu_face`: put it first in the plan that assembles the momentum matrices.
    pub fn viscosity_step(&mut self, dev: &FvDevice, nu_face: &GpuArray) -> Result<Step, String> {
        let op = match &self.variable {
            // a non-Newtonian fluid: the face's own laminar viscosity replaces the reference one
            Some(var) => dev.op(
                "k_t_nu_eff_v",
                &[Own, Nbr, Wt],
                &[(Ia, &self.nut.buf), (Ib, &self.wall_mask.buf), (Ic, &self.wall_nu.buf), (Id, &var.nu_mol.buf), (Ie, &var.face.buf), (Oa, &nu_face.buf)],
                &[self.nu],
                &[],
                dev.n_faces(),
            )?,
            None => dev.op(
                "k_t_nu_eff",
                &[Own, Nbr, Wt],
                &[(Ia, &self.nut.buf), (Ib, &self.wall_mask.buf), (Ic, &self.wall_nu.buf), (Oa, &nu_face.buf)],
                &[self.nu],
                &[],
                dev.n_faces(),
            )?,
        };
        self.nu_ops.push(op.clone());
        Ok(Step::Dispatch(op))
    }

    /// The same update the CPU's does after the flow of an iteration: gradients, wall state, the
    /// matrices of k and ω, their solves, ν_t. Returns the initial residuals of the k and ω solves.
    pub fn step(&mut self, dev: &mut FvDevice) -> Result<[f64; 2], String> {
        self.step_around(dev, None, &[]).map(|(r, _)| r)
    }

    /// [`GpuTurbulence::step`] with work of the caller in its submissions: `after` runs after the update (with the
    /// wall state and ν_t of the new step in place; it is run again in every submission the solves take, so it must
    /// give the same result run again) and the arrays of `read` come back with the solves' last read-back (as
    /// [`SolveAround::read`]). Costs no submission and no wait of its own.
    pub fn step_around(&mut self, dev: &mut FvDevice, after: Option<&Plan>, read: &[(&GpuArray, &wgpu::Buffer)]) -> Result<([f64; 2], Vec<Vec<f64>>), String> {
        // The two equations do not depend on each other (ω's matrix is made from the old k, as on the host), so
        // their solves run side by side in one submission with the assembly of both matrices before them and the
        // floors and ν_t after them (both repeatable: see [`SolveAround`]): one submission and one wait
        // when the first block of iterations is enough.
        let job = |a, x| SolveJob { a, x, method: DeviceMethod::BiCgStab, c: self.controls };
        let jobs = [job(&self.k_matrix, &self.k.cells), job(&self.omega_matrix, &self.omega.cells)];
        let merged;
        let plan_after = match after {
            Some(extra) => {
                let mut p = self.plan_b.clone();
                p.extend(extra);
                merged = p;
                &merged
            }
            None => &self.plan_b,
        };
        let around = SolveAround { before: Some(&self.plan_a), after: Some(plan_after), read };
        let (mut infos, reads) = dev.solve_with(&jobs, &around)?;
        let (rw, rk) = (infos.pop().unwrap(), infos.pop().unwrap());
        self.residuals = [rk.initial_residual, rw.initial_residual];
        self.solves = [Some(rk), Some(rw)];
        Ok((self.residuals, reads))
    }

    /// The plans of one update, for timing kernel by kernel: the part before the solves (gradients, wall
    /// state, F1, the two matrices) and the part after them (floors, ν_t).
    pub fn plans(&self) -> [(&'static str, Plan); 2] {
        [("turbulence matrices", self.plan_a.clone()), ("turbulence eddy viscosity", self.plan_b.clone())]
    }

    /// Change the kinematic viscosity.
    pub fn set_viscosity(&mut self, nu: f64) {
        self.nu = nu;
        for op in &self.nu_ops {
            op.set_scalars(&[nu]);
        }
    }

    /// Whether the equations have a time term ([`Simple::transient`] was set when the model was made).
    pub fn is_transient(&self) -> bool {
        !self.ddts.is_empty()
    }

    /// Set the time step and scheme of the time terms of k and ω, with the old levels the fields have
    /// now (BDF2 needs the old-old level, else the term is Euler's, as on the host). A no-op for a
    /// model without time terms.
    pub fn set_time(&self, dt: f64, scheme: TimeScheme) {
        for (d, f) in self.ddts.iter().zip([&self.k, &self.omega]) {
            d.set(dt, scheme, 1.0, f.has_old_old);
        }
    }

    /// Start a time step: the levels of k and ω shift (as [`Turbulence::store_old`]), as steps of
    /// `plan`.
    pub fn store_old(&mut self, dev: &FvDevice, plan: &mut Plan) -> Result<(), String> {
        dev.store_old_plan(plan, &mut self.k)?;
        dev.store_old_plan(plan, &mut self.omega)
    }

    /// Forget the old levels of k and ω (the time step changed; [`Turbulence::drop_old`]).
    pub fn drop_old(&mut self) {
        for f in [&mut self.k, &mut self.omega] {
            f.has_old = false;
            f.has_old_old = false;
        }
    }

    /// Change the under-relaxation of the k and ω equations.
    pub fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
        for op in &self.relax {
            op.set_scalars(&[alpha]);
        }
    }

    /// The under-relaxation of the k and ω equations.
    pub fn relaxation(&self) -> f64 {
        self.alpha
    }

    /// Write the turbulence of the host's case to the device: k, ω, ν_t and the wall state.
    pub fn load(&mut self, dev: &FvDevice, s: &Simple) -> Result<(), String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        self.load_turbulence(dev, t)?;
        if let Some(tr) = &s.transient {
            self.set_time(tr.dt, tr.scheme);
        }
        Ok(())
    }

    /// [`GpuTurbulence::load`] from the model itself (not the time step: the caller sets it).
    pub fn load_turbulence(&mut self, dev: &FvDevice, t: &Turbulence) -> Result<(), String> {
        let sst = t.sst().ok_or("the turbulence model is not k-ω SST")?;
        self.k.load(&sst.k)?;
        self.omega.load(&sst.omega)?;
        self.alpha = sst.alpha;
        self.upload_host_state(t, &sst.nut, dev.n_internal())
    }

    fn upload_host_state(&self, t: &Turbulence, nut: &[f64], ni: usize) -> Result<(), String> {
        self.nut.upload(nut)?;
        if let (Some(d), Some(sst)) = (&self.des, t.sst()) {
            if let Some(h) = &sst.des {
                d.sigma.upload(&h.blend)?;
                d.shielding.upload(&h.shielding)?;
                d.les_region.upload(&h.les_region)?;
                if let Some(op) = &d.op {
                    let cmu15 = crate::turbulence::C_MU.powf(1.5);
                    if self.variable.is_some() {
                        op.set_scalars(&[h.time_scale, cmu15]);
                    } else {
                        op.set_scalars(&[self.nu, h.time_scale, cmu15]);
                    }
                }
            }
        }
        let nb = self.wall_mask.len;
        let mut mask = vec![0.0; nb];
        let mut governs = vec![0.0; nb];
        let mut u_tau = vec![0.0; nb];
        let mut y_plus = vec![0.0; nb];
        let mut nu_w = vec![self.nu; nb];
        let mut u_t = vec![0.0; nb];
        let mut nu_mol = vec![self.nu; nb];
        for (i, w) in t.wall.faces.iter().enumerate() {
            let b = w.face - ni;
            mask[b] = 1.0;
            governs[b] = if w.governs(&t.y) { 1.0 } else { 0.0 };
            u_tau[b] = t.wall.u_tau[i];
            y_plus[b] = t.wall.y_plus[i];
            nu_w[b] = t.wall.nu_w[i];
            u_t[b] = t.wall.u_t[i];
            nu_mol[b] = t.wall.nu_mol_at(i, self.nu);
        }
        if let Some(var) = &self.variable {
            var.nu_mol.upload(&nu_mol)?;
        }
        self.wall_mask.upload(&mask)?;
        self.governs.upload(&governs)?;
        self.wall_u_tau.upload(&u_tau)?;
        self.wall_y_plus.upload(&y_plus)?;
        self.wall_nu.upload(&nu_w)?;
        self.wall_u_t.upload(&u_t)
    }

    /// Copy k, ω, ν_t and the wall state of the device into the host's case (not F1: see
    /// [`GpuTurbulence::f1`]).
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        let ni = s.m.n_internal();
        let t = s.turbulence.as_mut().ok_or("the case has no turbulence model")?;
        self.to_host_turbulence(t, ni)
    }

    /// [`GpuTurbulence::to_host`] into the model itself; `ni` is the number of inner faces of the mesh.
    pub fn to_host_turbulence(&self, t: &mut Turbulence, ni: usize) -> Result<(), String> {
        {
            let mut fields = t.model.fields_mut();
            self.k.to_host(fields[0])?;
            self.omega.to_host(fields[1])?;
        }
        *t.model.nut_mut() = self.nut.download()?;
        if let Some(d) = &self.des {
            t.model.set_des_state(d.sigma.download()?, d.shielding.download()?, d.les_region.download()?);
        }
        let (u_tau, y_plus, nu_w, u_t) = (self.wall_u_tau.download()?, self.wall_y_plus.download()?, self.wall_nu.download()?, self.wall_u_t.download()?);
        let nu_mol = match &self.variable {
            Some(var) => Some(var.nu_mol.download()?),
            None => None,
        };
        for i in 0..t.wall.faces.len() {
            let b = t.wall.faces[i].face - ni;
            t.wall.u_tau[i] = u_tau[b];
            t.wall.y_plus[i] = y_plus[b];
            t.wall.nu_w[i] = nu_w[b];
            t.wall.u_t[i] = u_t[b];
            if let Some(m) = &nu_mol {
                t.wall.nu_mol[i] = m[b];
            }
        }
        Ok(())
    }

    /// The boundary faces (face index minus the number of inner faces) of the wall patches.
    pub fn wall_faces(&self) -> &[usize] {
        &self.wall_faces
    }

    /// The upwind weight σ of the hybrid convection of momentum, for a detached-eddy simulation (cells; the
    /// momentum equations of [`GpuSimple`](super::GpuSimple) and [`GpuTwoPhase`](super::GpuTwoPhase) read it).
    pub fn sigma(&self) -> Option<&GpuArray> {
        self.des.as_ref().map(|d| &d.sigma)
    }

    /// The eddy viscosity in the cells (read back).
    pub fn eddy_viscosity(&self) -> Result<Vec<f64>, String> {
        self.nut.download()
    }

    /// The blending function F1 of the last update (read back).
    pub fn f1(&self) -> Result<Vec<f64>, String> {
        self.f1.download()
    }
}
