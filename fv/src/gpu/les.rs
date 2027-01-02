//! Large-eddy simulation on the device: [`GpuLes`].
//!
//! The subgrid models WALE and Smagorinsky with van Driest's damping ([`Les`](crate::turbulence::les::Les)) have no
//! transported field: the eddy viscosity is a function of the resolved velocity gradient, made again after every
//! outer iteration. [`GpuLes::step`] is `Turbulence::update` of the CPU for them, on fields that stay on the device:
//!
//! 1. the velocity gradients (least squares, the boundary values of the patches that are not fixed from them, the
//!    gradient again), as the SST model's step 1 ([`GpuTurbulence`](super::GpuTurbulence));
//! 2. the wall state of every wall face ([`WallTreatment`](crate::turbulence::WallTreatment), the case's own: all-y+
//!    for the channel), as step 2 of the SST model: the friction velocity, y⁺ and the viscosity of the momentum flux
//!    through the face;
//! 3. `k_l_nut`: ν_t of every cell from its velocity gradient, the filter width Δ = V^{1/3} (the CPU's, uploaded
//!    once) and, for Smagorinsky, the friction velocity of the nearest wall face (found on the host once, as the CPU
//!    does at its first update) for the damping.
//!
//! The momentum equations take `ν + ν_t` on the faces from [`GpuLes::viscosity_step`], as for SST.
//! Nothing is solved, so a step is one submission without a wait: it runs ahead of the next iteration's work on the
//! queue. Arithmetic: the CPU's, operation for operation, except that a 64-bit shader has no `pow` (the powers of
//! WALE are made of square roots) and no `exp` (see [`prelude`](super::turb::prelude)); the tests compare the eddy
//! viscosity with the CPU's to 1e-12 (relative) in 64-bit numbers.
//!
//! With a non-Newtonian fluid ([`GpuViscosity`](super::GpuViscosity)) the wall state takes the viscosity of each wall face and the van Driest damping that
//! of the cell's nearest wall face, as the host's do with `Turbulence::local_nu` (`k_l_nut_v` and the `_v` kernels of the
//! SST model's wall state); a fluid with one viscosity runs the kernels it ran before.
//!
//! Not on the device: the dynamic Smagorinsky model, whose test filter averages every cell with its face neighbours
//! ([`Turbulence::gpu_blockers`](crate::turbulence::Turbulence::gpu_blockers) names it).

#![allow(clippy::needless_range_loop)]

use super::field::{GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{FvDevice, Op, Plan, Step};
use super::turb::{treatment_code, VariableViscosity};
use super::viscosity::GpuViscosity;
use crate::simple::Simple;
use crate::turbulence::les::{nearest_wall_faces, Subgrid};
use crate::turbulence::wall::B;
use crate::turbulence::{Turbulence, KAPPA};

/// The subgrid model of a large-eddy simulation on the device.
pub struct GpuLes {
    /// Eddy (subgrid) viscosity of the cells.
    pub nut: GpuArray,
    pub subgrid: Subgrid,
    /// The filter width of every cell (the cube root of its volume).
    pub delta: GpuArray,
    /// Wall distance of every cell.
    pub y: GpuArray,
    /// The wall face nearest to every cell as a boundary face number, -1 where there is none or the model does not
    /// use it (WALE).
    pub near: GpuArray,
    /// The wall state of the last step, one number per boundary face (as [`GpuTurbulence`](super::GpuTurbulence)).
    pub wall_u_tau: GpuArray,
    pub wall_y_plus: GpuArray,
    pub wall_nu: GpuArray,
    pub wall_u_t: GpuArray,
    pub wall_mask: GpuArray,
    /// The velocity gradients of the last step, one cell vector per component.
    pub grad_u: [GpuArray; 3],
    nu: f64,
    /// With a non-Newtonian fluid: the molecular viscosity the last wall state used on every boundary face and the laminar
    /// viscosity of every face ([`GpuTurbulence`](super::GpuTurbulence) has the same).
    variable: Option<VariableViscosity>,
    nu_ops: Vec<Op>,
    plan: Plan,
    wall_faces: Vec<usize>,
}

impl GpuLes {
    /// The subgrid model of the case `s` on the device, using the velocity components `u` of the flow solver.
    /// `Err` for what the device does not have ([`Turbulence::gpu_blockers`]).
    pub fn new(dev: &FvDevice, s: &Simple, u: &[GpuField; 3], visc: Option<&GpuViscosity>) -> Result<GpuLes, String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        let near = match t.les() {
            Some(l) if l.subgrid == Subgrid::Smagorinsky && !t.wall.faces.is_empty() => Some(nearest_wall_faces(&s.m, &t.wall)),
            _ => None,
        };
        Self::from_turbulence(dev, t, s.settings.nu, u, near, visc)
    }

    /// The model `t` on the device; `near` is [`nearest_wall_faces`] for Smagorinsky (the damping reads it). With `visc` (a
    /// non-Newtonian fluid, [`GpuViscosity`]) the damping takes the molecular viscosity of the cell's nearest wall face, the wall
    /// state that of each wall face, and the momentum viscosity replaces the reference value `nu` by the face's own, as the host
    /// does with [`Turbulence::local_nu`].
    pub fn from_turbulence(dev: &FvDevice, t: &Turbulence, nu: f64, u: &[GpuField; 3], near: Option<Vec<usize>>, visc: Option<&GpuViscosity>) -> Result<GpuLes, String> {
        let blockers = t.gpu_blockers();
        if !blockers.is_empty() {
            return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
        }
        let les = t.les().ok_or("the turbulence model is not a large-eddy simulation subgrid model")?;
        let (n, nb, ni) = (dev.n_cells(), dev.n_boundary(), dev.n_internal());
        let (ctx, prec) = (dev.ctx.clone(), dev.prec);
        let boundary = |label: &str| GpuArray::new(&ctx, prec, label, nb, 1);
        let nut = dev.cell_scalar("les-nut")?;
        let delta = dev.cell_scalar("les-filter-width")?;
        delta.upload(&les.sizes.cube_root)?;
        let y = dev.cell_scalar("wall-distance")?;
        y.upload(&t.y)?;
        let near_buf = dev.cell_scalar("nearest-wall-face")?;
        {
            let faces = &t.wall.faces;
            let v: Vec<f64> = match &near {
                Some(near) => near.iter().map(|&i| if i == usize::MAX { -1.0 } else { (faces[i].face - ni) as f64 }).collect(),
                None => vec![-1.0; n],
            };
            near_buf.upload(&v)?;
        }
        let wall_mask = boundary("wall-mask")?;
        let wall_u_tau = boundary("wall-u-tau")?;
        let wall_y_plus = boundary("wall-y-plus")?;
        let wall_nu = boundary("wall-nu")?;
        let wall_u_t = boundary("wall-u-t")?;
        let wall_faces: Vec<usize> = t.wall.faces.iter().map(|w| w.face - ni).collect();
        let grad_u = [dev.cell_vector("grad-ux")?, dev.cell_vector("grad-uy")?, dev.cell_vector("grad-uz")?];
        let wdu = GpuArray::new(&ctx, prec, "wall-velocity-difference", nb, 3)?;
        let variable = match visc {
            Some(v) => Some(VariableViscosity { nu_mol: boundary("wall-molecular-viscosity")?, face: v.face.clone() }),
            None => None,
        };
        let mut me = GpuLes {
            nut,
            subgrid: les.subgrid,
            delta,
            y,
            near: near_buf,
            wall_u_tau,
            wall_y_plus,
            wall_nu,
            wall_u_t,
            wall_mask,
            grad_u,
            nu,
            variable,
            nu_ops: Vec::new(),
            plan: Plan::new(),
            wall_faces,
        };
        me.upload_host_state(t, &les.nut, ni)?;

        let ekb = (-KAPPA * B).exp();
        let code = treatment_code(t.wall.treatment);
        let mut plan = Plan::new();
        let mut nu_ops: Vec<Op> = Vec::new();
        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        // 1. the velocity gradients with the boundary values from them
        dev.look_beside_walls(&mut plan, [&u[0], &u[1], &u[2]], 3, &me.grad_u[0])?;
        for i in 0..3 {
            dev.grad_least_squares(&mut plan, &u[i], &me.grad_u[i])?;
            dev.take_walls_off(&mut plan, i, &me.grad_u[i])?;
            dev.update_boundary(&mut plan, &u[i], Some(&me.grad_u[i]))?;
            dev.grad_least_squares_again(&mut plan, &u[i], &me.grad_u[i])?;
        }
        // 2. the wall state
        for i in 0..3 {
            step(
                &mut plan,
                dev.op(
                    "k_t_wall_du",
                    &[Own, Sf, Dlt],
                    &[(Ia, &me.wall_mask.buf), (Ib, &u[i].cells.buf), (Ic, &u[i].boundary.buf), (Ie, &me.grad_u[i].buf), (Oa, &wdu.buf)],
                    &[],
                    &[i as u32],
                    nb,
                ),
            )?;
        }
        let op = match (visc, &me.variable) {
            (Some(v), Some(var)) => dev.op(
                "k_t_wall_state_v",
                &[Sf, Dlt],
                &[
                    (Ia, &me.wall_mask.buf),
                    (Ib, &wdu.buf),
                    (Ic, &v.field.boundary.buf),
                    (Oa, &me.wall_u_tau.buf),
                    (Ob, &me.wall_y_plus.buf),
                    (Oc, &me.wall_nu.buf),
                    (Od, &me.wall_u_t.buf),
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
                    &[(Ia, &me.wall_mask.buf), (Ib, &wdu.buf), (Oa, &me.wall_u_tau.buf), (Ob, &me.wall_y_plus.buf), (Oc, &me.wall_nu.buf), (Od, &me.wall_u_t.buf)],
                    &[nu, ekb],
                    &[code],
                    nb,
                )?;
                nu_ops.push(op.clone());
                op
            }
        };
        plan.push(Step::Dispatch(op));
        // 3. the eddy viscosity
        let (kind, constant) = match les.subgrid {
            Subgrid::Wale => (0u32, les.constant),
            _ => (1u32, les.constant),
        };
        let nut_io = [
            (Ia, &me.grad_u[0].buf),
            (Ib, &me.grad_u[1].buf),
            (Ic, &me.grad_u[2].buf),
            (Id, &me.delta.buf),
            (Ie, &me.y.buf),
            (Ig, &me.near.buf),
            (Ih, &me.wall_u_tau.buf),
            (Oa, &me.nut.buf),
        ];
        let op = match visc {
            Some(v) => {
                let mut io = nut_io.to_vec();
                io.push((Ii, &v.field.boundary.buf));
                dev.op("k_l_nut_v", &[], &io, &[constant], &[kind], n)?
            }
            None => {
                let op = dev.op("k_l_nut", &[], &nut_io, &[constant, nu], &[kind], n)?;
                nu_ops.push(op.clone());
                op
            }
        };
        plan.push(Step::Dispatch(op));
        me.nu_ops = nu_ops;
        me.plan = plan;
        Ok(me)
    }

    /// The step that makes the viscosity of the momentum flux on every face, `ν + ν_t`, into `nu_face`: put it first
    /// in the plan that assembles the momentum matrices ([`GpuTurbulence::viscosity_step`](super::GpuTurbulence::viscosity_step)).
    pub fn viscosity_step(&mut self, dev: &FvDevice, nu_face: &GpuArray) -> Result<Step, String> {
        let op = match &self.variable {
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

    /// The same update the CPU's does after the flow of an iteration: gradients, wall state, ν_t. Submitted, not waited
    /// for.
    pub fn step(&mut self, dev: &mut FvDevice) -> Result<[f64; 2], String> {
        dev.run(&self.plan);
        Ok([0.0; 2])
    }

    /// The plan of one update, for timing kernel by kernel.
    pub fn plans(&self) -> [(&'static str, Plan); 1] {
        [("subgrid eddy viscosity", self.plan.clone())]
    }

    /// Change the kinematic viscosity.
    pub fn set_viscosity(&mut self, nu: f64) {
        self.nu = nu;
        for op in &self.nu_ops {
            op.set_scalars(&[nu]);
        }
    }

    /// Write the turbulence of the host's case to the device: ν_t and the wall state.
    pub fn load(&mut self, dev: &FvDevice, s: &Simple) -> Result<(), String> {
        let t = s.turbulence.as_ref().ok_or("the case has no turbulence model")?;
        let les = t.les().ok_or("the turbulence model is not a large-eddy simulation subgrid model")?;
        self.upload_host_state(t, &les.nut, dev.n_internal())
    }

    fn upload_host_state(&self, t: &Turbulence, nut: &[f64], ni: usize) -> Result<(), String> {
        self.nut.upload(nut)?;
        let nb = self.wall_mask.len;
        let mut mask = vec![0.0; nb];
        let mut u_tau = vec![0.0; nb];
        let mut y_plus = vec![0.0; nb];
        let mut nu_w = vec![self.nu; nb];
        let mut u_t = vec![0.0; nb];
        let mut nu_mol = vec![self.nu; nb];
        for (i, w) in t.wall.faces.iter().enumerate() {
            let b = w.face - ni;
            mask[b] = 1.0;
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
        self.wall_u_tau.upload(&u_tau)?;
        self.wall_y_plus.upload(&y_plus)?;
        self.wall_nu.upload(&nu_w)?;
        self.wall_u_t.upload(&u_t)
    }

    /// Copy ν_t and the wall state of the device into the host's case.
    pub fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        let ni = s.m.n_internal();
        let t = s.turbulence.as_mut().ok_or("the case has no turbulence model")?;
        *t.model.nut_mut() = self.nut.download()?;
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

    /// The eddy viscosity in the cells (read back).
    pub fn eddy_viscosity(&self) -> Result<Vec<f64>, String> {
        self.nut.download()
    }
}
