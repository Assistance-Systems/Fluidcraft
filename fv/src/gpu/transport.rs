//! Scalar transport on the device: convection, diffusion and the time term assembled and solved
//! without the field or the matrix leaving the GPU.
//!
//! [`Transport`] is the step of [`crate::scalar`]'s scalar solve for a fixed face flux and diffusivity
//! (the CPU's `solve_scalars`, without the physics around it), made of the operators of
//! [`FvDevice`]:
//!
//! 1. the boundary values of the patches that are not fixed from the cell values and their
//!    least-squares gradient, and the gradient again with them;
//! 2. the gradient limited by Barth-Jespersen on a poor mesh ([`FvDevice::cell_limited`]);
//! 3. the matrix: convection with the chosen scheme (limited linear by default) and that gradient, the
//!    Laplacian with the non-orthogonal correction from the unlimited gradient, the time term
//!    (Euler or BDF2) in a transient step or implicit under-relaxation in a steady one, and the
//!    volume source;
//! 4. the solve by BiCGStab (Jacobi-preconditioned) on the device;
//! 5. the boundary values again from the new cell values.
//!
//! Steps 1 to 3 are one submission; the host waits only for the solver's convergence scalars (the
//! blocks of iterations of [`Work::solve_device`](super::Work::solve_device)); step 5 is queued
//! behind them. The plans are made once, so a step costs a handful of constants written to the device.

use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvops::{Ddt, FvDevice, Op, Plan};
use super::krylov::DeviceMethod;
use crate::ops::{Convection, TimeScheme};
use crate::solve::{Controls, SolveInfo};

/// Options of [`Transport`].
#[derive(Clone, Copy, Debug)]
pub struct TransportOptions {
    /// How convected face values are formed (the CPU's scalar solve uses limited linear).
    pub scheme: Convection,
    /// Limit the gradient of the convection scheme by Barth-Jespersen where the mesh is poor (as
    /// [`grad::cell_limited`](crate::grad::cell_limited)).
    pub limit_gradient: bool,
    /// The explicit non-orthogonal correction of the Laplacian.
    pub non_orthogonal: bool,
    /// The time scheme of a transient step.
    pub time_scheme: TimeScheme,
    /// The coefficient of the time term (1, or the density).
    pub ddt_coef: f64,
    pub method: DeviceMethod,
    /// The solver's controls (the CPU's scalar solve: tolerance 1e-14, relative 0.05, 300 iterations).
    pub controls: Controls,
}

impl Default for TransportOptions {
    fn default() -> Self {
        TransportOptions {
            scheme: Convection::LimitedLinear,
            limit_gradient: true,
            non_orthogonal: true,
            time_scheme: TimeScheme::Euler,
            ddt_coef: 1.0,
            method: DeviceMethod::BiCgStab,
            controls: Controls { tolerance: 1e-14, rel_tol: 0.05, max_iter: 300 },
        }
    }
}

/// A scalar field and the equation that moves it, on the device.
pub struct Transport {
    /// The transported field (read it back with [`GpuField::to_host`]).
    pub phi: GpuField,
    pub matrix: DeviceMatrix,
    pub opts: TransportOptions,
    /// The cell gradient and its limited version.
    pub grad: GpuArray,
    pub grad_limited: GpuArray,
    old: Plan,
    prepare: Plan,
    assemble_transient: Plan,
    assemble_steady: Plan,
    finish: Plan,
    ddt: Ddt,
    relax: Op,
    steps: usize,
}

impl Transport {
    /// The transport of `phi` by the face fluxes `flux` (volume flux through each face, positive out
    /// of the owner) with the diffusivity `gamma` on each face, and the volume source density `source`
    /// (per unit volume) if any.
    pub fn new(dev: &FvDevice, phi: GpuField, flux: &GpuArray, gamma: &GpuArray, source: Option<&GpuArray>, opts: TransportOptions) -> Result<Transport, String> {
        let matrix = dev.matrix()?;
        let grad = dev.cell_vector("gradient")?;
        let grad_limited = dev.cell_vector("gradient-limited")?;
        let g_conv = if opts.limit_gradient { &grad_limited } else { &grad };

        // the old levels
        let mut old = Plan::new();
        dev.copy(&mut old, &phi.old, &phi.old_old)?;
        dev.copy(&mut old, &phi.cells, &phi.old)?;

        // the boundary values and the gradients
        let mut prepare = Plan::new();
        dev.grad_least_squares(&mut prepare, &phi, &grad)?;
        dev.update_boundary(&mut prepare, &phi, Some(&grad))?;
        dev.grad_least_squares(&mut prepare, &phi, &grad)?;
        if opts.limit_gradient {
            dev.cell_limited(&mut prepare, &phi, &grad, &grad_limited)?;
        }

        // the terms both kinds of step share
        let terms = |plan: &mut Plan| -> Result<(), String> {
            dev.zero_matrix(plan, &matrix);
            dev.convection(plan, &matrix, flux, &phi, opts.scheme, Some(g_conv))?;
            dev.laplacian(plan, &matrix, gamma, &phi, if opts.non_orthogonal { Some(&grad) } else { None })?;
            Ok(())
        };
        let mut assemble_transient = Plan::new();
        terms(&mut assemble_transient)?;
        let ddt = dev.ddt(&mut assemble_transient, &matrix, &phi)?;
        if let Some(s) = source {
            dev.add_source(&mut assemble_transient, &matrix, s)?;
        }
        let mut assemble_steady = Plan::new();
        terms(&mut assemble_steady)?;
        if let Some(s) = source {
            dev.add_source(&mut assemble_steady, &matrix, s)?;
        }
        let relax = dev.relax(&mut assemble_steady, &matrix, &phi.cells, 1.0)?;

        // the boundary values from the new cell values
        let mut finish = Plan::new();
        dev.grad_least_squares(&mut finish, &phi, &grad)?;
        dev.update_boundary(&mut finish, &phi, Some(&grad))?;

        Ok(Transport { phi, matrix, opts, grad, grad_limited, old, prepare, assemble_transient, assemble_steady, finish, ddt, relax, steps: 0 })
    }

    /// One transient step of length `dt`: the field moves to the next time level (the old levels are
    /// stored on the device), the equation is assembled and solved. Returns the solver's
    /// iterations and residuals.
    pub fn step(&mut self, dev: &mut FvDevice, dt: f64) -> Result<SolveInfo, String> {
        // as ScalarField::store_old
        self.phi.has_old_old = self.phi.has_old;
        self.phi.has_old = true;
        self.ddt.set(dt, self.opts.time_scheme, self.opts.ddt_coef, self.phi.has_old_old);
        let mut plan = Plan::new();
        plan.extend(&self.old);
        plan.extend(&self.prepare);
        plan.extend(&self.assemble_transient);
        dev.run(&plan);
        let info = dev.solve(&self.matrix, &self.phi.cells, self.opts.method, &self.opts.controls)?;
        dev.run(&self.finish);
        self.steps += 1;
        Ok(info)
    }

    /// One steady iteration with implicit under-relaxation `alpha` (0 < alpha <= 1).
    pub fn steady(&mut self, dev: &mut FvDevice, alpha: f64) -> Result<SolveInfo, String> {
        self.relax.set_scalars(&[alpha]);
        let mut plan = Plan::new();
        plan.extend(&self.prepare);
        plan.extend(&self.assemble_steady);
        dev.run(&plan);
        let info = dev.solve(&self.matrix, &self.phi.cells, self.opts.method, &self.opts.controls)?;
        dev.run(&self.finish);
        self.steps += 1;
        Ok(info)
    }

    /// Steps and iterations made so far.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// The plans of a transient step in the order they run, for timing: the old levels, the gradients
    /// and boundary values, the matrix, the boundary values after the solve.
    pub fn plans(&self) -> [(&'static str, &Plan); 4] {
        [("old levels", &self.old), ("gradients", &self.prepare), ("matrix", &self.assemble_transient), ("boundary", &self.finish)]
    }
}
