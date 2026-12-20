//! The shear-rate-dependent viscosity of a non-Newtonian fluid on the device: [`GpuViscosity`].
//!
//! [`LaminarViscosity::update`](crate::viscosity::LaminarViscosity::update) of the CPU, step for step, on fields that stay
//! on the device: every outer iteration, before the momentum equations are assembled, the device
//!
//! 1. makes the velocity gradients of the components (least squares, with the boundary values as the last iteration left
//!    them, as the host does) and the strain rate `S² = 2 S:S`;
//! 2. makes the viscosity of every cell: the shear rate `γ̇ = √S²`, the law at it (the seven laws of
//!    [`ViscosityLaw`](fluidcraft_case::rheology::ViscosityLaw), regularised after Papanastasiou where they have a yield
//!    stress, held between the bounds) and the old value moved towards it in the logarithm (the relaxation);
//! 3. makes the viscosity of the momentum flux through every inner face from the law at the face's own shear rate (the
//!    interpolated cell gradients with their component along the line between the centres from the compact difference),
//!    and through every boundary face: at a no-slip wall from the wall shear rate (the tangential velocity difference of
//!    the first cell over the wall distance, the same difference as the wall state of the turbulence models), at any other
//!    boundary the viscosity of the cell;
//! 4. makes the gradient of the viscosity (the cell values, the faces' on the boundary), from which each momentum
//!    equation takes the force `(∇u)ᵀ·∇ν` a varying viscosity adds ([`GpuViscosity::transpose_step`], a step of the momentum
//!    assembly after the diffusion).
//!
//! The momentum equations' diffusion takes the face viscosity ([`GpuViscosity::face`]); with a turbulence model the
//! laminar part of `ν + ν_t` is replaced by it, and the model's own arithmetic takes the viscosity of the cell or of the
//! wall face where the host's does (`GpuTurbulence` and `GpuLes`, with the viscosity given to their constructors), from
//! the state of this update, which is the host's `sync_turbulence_viscosity` one iteration late in the same way.
//!
//! # Arithmetic
//!
//! The arithmetic is the CPU's, operation for operation, except for the transcendental functions: a 64-bit shader has
//! no `pow`, `exp` or `log`, so the laws and the relaxation use the library of [`turb`](super::turb) (`rexp`, `rlog`,
//! accurate to a few units of the last place), and `1 − e^{−x}` of the yield-stress laws a Taylor series where `x` is small
//! (there is no `expm1`). The tests compare the viscosity of each law with the host's to 1e-12 (relative) in 64-bit
//! numbers, and the fields of a run, step by step, to near round-off.
//!
//! # Not on the device
//!
//! Laws that follow the temperature (they need the energy equation, which is not on the device) and the diagnostic
//! switch that holds the turbulence model at the reference viscosity (`Simple::turbulence_reference_viscosity`):
//! [`Simple::gpu_blockers`](crate::simple::Simple::gpu_blockers) names them. Walls that turn as a rigid body
//! (`Simple::wall_spin`) are refused as for any case.

use super::field::{GpuArray, GpuField};
use super::fvk::Role::*;
use super::fvops::{FvDevice, Op, Plan, Step};
use crate::field::Bc;
use crate::viscosity::LaminarViscosity;
use fluidcraft_case::rheology::{NonNewtonian, ViscosityLaw};

/// The law of a [`NonNewtonian`] as the kernels take it: its kind (`p.i0`) and the constants `sc`
/// `[m, lo, hi, rho, alpha, q0 .. q4]` (see the head of `viscosity.wgsl`).
fn law_constants(model: &NonNewtonian, m: f64, lo: f64, hi: f64, rho: f64, alpha: f64) -> (u32, Vec<f64>) {
    let (kind, q): (u32, [f64; 5]) = match model.law {
        ViscosityLaw::PowerLaw { consistency, index } => (0, [consistency, index, 0.0, 0.0, 0.0]),
        ViscosityLaw::Carreau { zero_shear, infinite_shear, time_constant, index } => (1, [zero_shear, infinite_shear, time_constant, index, 0.0]),
        ViscosityLaw::CarreauYasuda { zero_shear, infinite_shear, time_constant, index, a } => (2, [zero_shear, infinite_shear, time_constant, index, a]),
        ViscosityLaw::Cross { zero_shear, infinite_shear, time_constant, exponent } => (3, [zero_shear, infinite_shear, time_constant, exponent, 0.0]),
        ViscosityLaw::HerschelBulkley { yield_stress, consistency, index } => (4, [yield_stress, consistency, index, 0.0, 0.0]),
        ViscosityLaw::Bingham { yield_stress, plastic_viscosity } => (5, [yield_stress, plastic_viscosity, 0.0, 0.0, 0.0]),
        ViscosityLaw::Casson { yield_stress, plastic_viscosity } => (6, [yield_stress, plastic_viscosity, 0.0, 0.0, 0.0]),
    };
    let mut sc = vec![m, lo, hi, rho, alpha];
    sc.extend_from_slice(&q);
    (kind, sc)
}

/// The kinematic viscosity of the law `model` for a fluid of density `rho` at the shear rates `shear` (1/s), made by the
/// device kernel the solver uses (the regularised law within its bounds, no relaxation): the tests set it against the host's
/// [`NonNewtonian::viscosity`] / ρ. `relax` is the relaxation factor, and with `old` (one value per shear rate) the result is
/// instead `old` moved towards the law's value in the logarithm by it.
pub fn evaluate_law(dev: &FvDevice, model: &NonNewtonian, rho: f64, shear: &[f64], old: Option<&[f64]>) -> Result<Vec<f64>, String> {
    let (lo, hi) = model.bounds();
    let (kind, sc) = law_constants(model, model.regularisation(), lo, hi, rho, model.relaxation());
    let n = shear.len();
    let g = GpuArray::new(&dev.ctx, dev.prec, "law-shear-rate", n, 1)?;
    g.upload(shear)?;
    let out = GpuArray::new(&dev.ctx, dev.prec, "law-viscosity", n, 1)?;
    let mut plan = Plan::new();
    plan.push(Step::Dispatch(dev.op("k_nn_law", &[], &[(Ia, &g.buf), (Oa, &out.buf)], &sc, &[kind], n)?));
    if let Some(old) = old {
        let o = GpuArray::new(&dev.ctx, dev.prec, "law-old", n, 1)?;
        o.upload(old)?;
        let t = GpuArray::new(&dev.ctx, dev.prec, "law-target", n, 1)?;
        dev.copy(&mut plan, &out, &t)?;
        plan.push(Step::Dispatch(dev.op("k_nn_relax", &[], &[(Ia, &o.buf), (Ib, &t.buf), (Oa, &out.buf)], &sc, &[kind], n)?));
    }
    dev.run(&plan);
    out.download()
}

/// The viscosity of a non-Newtonian fluid on the device, with the plan that updates it every outer iteration.
pub struct GpuViscosity {
    /// The kinematic viscosity as a field: the value in every cell and on every boundary face (the faces' own value, see
    /// [`GpuViscosity::face`]), which the gradient of the viscosity is made of.
    pub field: GpuField,
    /// The viscosity of the momentum flux through every face: the law at the face's shear rate on inner faces and no-slip
    /// walls, the cell's value on the other boundary faces. A laminar flow's momentum equations take it as it is.
    pub face: GpuArray,
    /// The shear rate in every cell (as of the last update).
    pub shear: GpuArray,
    /// The velocity gradients of the last update, one cell vector per component, and the gradient of the viscosity.
    pub grad_u: [GpuArray; 3],
    pub grad_nu: GpuArray,
    /// The force `(∇u)ᵀ·∇ν` per unit mass of every momentum equation, as the last assembly made it.
    pub transpose: [GpuArray; 3],
    /// 1 on the no-slip wall faces, 0 on the other boundary faces.
    pub walls: GpuArray,
    n_internal: usize,
    update: Plan,
}

impl GpuViscosity {
    /// The viscosity of the host's case on the device, made from the velocity components `u` of the flow solver.
    pub fn new(dev: &FvDevice, v: &LaminarViscosity, u: &[GpuField; 3]) -> Result<GpuViscosity, String> {
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        if v.nu.len() != n || v.wall_faces().len() != nb {
            return Err(format!("the viscosity has {} cells and {} boundary faces, the device mesh {n} and {nb}", v.nu.len(), v.wall_faces().len()));
        }
        let field = dev.field_uniform("laminar-viscosity", 0.0, Bc::ZeroGradient)?;
        let face = dev.face_scalar("laminar-viscosity-face")?;
        let shear = dev.cell_scalar("shear-rate")?;
        let grad_u = [dev.cell_vector("viscosity-grad-ux")?, dev.cell_vector("viscosity-grad-uy")?, dev.cell_vector("viscosity-grad-uz")?];
        let grad_nu = dev.cell_vector("viscosity-gradient")?;
        let transpose = [dev.cell_scalar("transpose-x")?, dev.cell_scalar("transpose-y")?, dev.cell_scalar("transpose-z")?];
        let walls = GpuArray::new(&dev.ctx, dev.prec, "no-slip-wall-faces", nb, 1)?;
        walls.upload(&v.wall_faces().iter().map(|&w| if w { 1.0 } else { 0.0 }).collect::<Vec<f64>>())?;
        let s2 = dev.cell_scalar("viscosity-strain-squared")?;
        let wdu = GpuArray::new(&dev.ctx, dev.prec, "viscosity-wall-velocity-difference", nb, 3)?;

        let (m, lo, hi, rho, alpha) = v.law_constants();
        let (kind, sc) = law_constants(v.model(), m, lo, hi, rho, alpha);
        let mut plan = Plan::new();
        let step = |plan: &mut Plan, op: Result<Op, String>| -> Result<(), String> {
            plan.push(Step::Dispatch(op?));
            Ok(())
        };
        // 1. the gradients of the velocity components, with the boundary values as they stand, and S²
        for i in 0..3 {
            dev.grad_least_squares(&mut plan, &u[i], &grad_u[i])?;
        }
        step(&mut plan, dev.op("k_t_strain", &[], &[(Ia, &grad_u[0].buf), (Ib, &grad_u[1].buf), (Ic, &grad_u[2].buf), (Oa, &s2.buf)], &[], &[], n))?;
        // 2. the cells
        step(&mut plan, dev.op("k_nn_cell", &[], &[(Ia, &s2.buf), (Oa, &field.cells.buf), (Ob, &shear.buf)], &sc, &[kind], n))?;
        // 3. the inner faces, then the boundary faces (the walls from the velocity difference over the wall distance)
        step(
            &mut plan,
            dev.op(
                "k_nn_face",
                &[Own, Nbr, Wt, Dlt],
                &[(Ia, &grad_u[0].buf), (Ib, &grad_u[1].buf), (Ic, &grad_u[2].buf), (Id, &u[0].cells.buf), (Ie, &u[1].cells.buf), (Ig, &u[2].cells.buf), (Oa, &face.buf)],
                &sc,
                &[kind],
                dev.n_internal(),
            ),
        )?;
        for i in 0..3 {
            step(
                &mut plan,
                dev.op(
                    "k_t_wall_du",
                    &[Own, Sf, Dlt],
                    &[(Ia, &walls.buf), (Ib, &u[i].cells.buf), (Ic, &u[i].boundary.buf), (Ie, &grad_u[i].buf), (Oa, &wdu.buf)],
                    &[],
                    &[i as u32],
                    nb,
                ),
            )?;
        }
        step(
            &mut plan,
            dev.op("k_nn_wall", &[Own, Sf, Dlt], &[(Ia, &walls.buf), (Ib, &wdu.buf), (Ic, &field.cells.buf), (Oa, &face.buf), (Ob, &field.boundary.buf)], &sc, &[kind], nb),
        )?;
        // 4. the gradient of the viscosity
        dev.grad_least_squares(&mut plan, &field, &grad_nu)?;
        let me = GpuViscosity { field, face, shear, grad_u, grad_nu, transpose, walls, n_internal: dev.n_internal(), update: plan };
        me.load(v)?;
        Ok(me)
    }

    /// The molecular viscosity μ/ρ of a compressible gas as a turbulence model sees it (the host's `Simple::local_molecular_viscosity`):
    /// the arrays of a non-Newtonian fluid's viscosity without its law. The field holds the viscosity of every cell and boundary
    /// face (the gas writes it, `gaspb`, where the host calls `sync_turbulence_viscosity`), and the face array the reference
    /// viscosity `nu` on every face, which the momentum viscosity `ν + ν_t` of the model is made from
    /// ([`GpuTurbulence::viscosity_step`](super::turb::GpuTurbulence::viscosity_step) replaces the reference by it). The rest
    /// of the struct (shear rate, forces) is not used and is one number each.
    pub(super) fn for_gas(dev: &FvDevice, nu: f64) -> Result<GpuViscosity, String> {
        let field = dev.field_uniform("gas-molecular-viscosity", nu, Bc::ZeroGradient)?;
        let face = dev.face_scalar("gas-reference-viscosity-face")?;
        face.upload(&vec![nu; dev.n_faces()])?;
        let one = |label: &str| GpuArray::new(&dev.ctx, dev.prec, label, 1, 1);
        Ok(GpuViscosity {
            field,
            face,
            shear: one("gas-viscosity-unused-shear-rate")?,
            grad_u: [one("gas-viscosity-unused-gradient-0")?, one("gas-viscosity-unused-gradient-1")?, one("gas-viscosity-unused-gradient-2")?],
            grad_nu: one("gas-viscosity-unused-gradient")?,
            transpose: [one("gas-viscosity-unused-transpose-0")?, one("gas-viscosity-unused-transpose-1")?, one("gas-viscosity-unused-transpose-2")?],
            walls: one("gas-viscosity-unused-walls")?,
            n_internal: dev.n_internal(),
            update: Plan::new(),
        })
    }

    /// The steps of one update, to run at the start of every outer iteration, before anything reads the boundary values
    /// the momentum assembly changes: it is the host's `LaminarViscosity::update`, which `Simple::iterate` runs after
    /// the sources are prepared and before the momentum equations (see the head of this module).
    pub fn update_plan(&self) -> &Plan {
        &self.update
    }

    /// The step that adds the force `(∇u)ᵀ·∇ν` of velocity component `i` to the source `source` of its momentum matrix
    /// (`LaminarViscosity::add_transpose`): after the diffusion and the other sources, before the time term and the
    /// relaxation.
    pub fn transpose_step(&self, dev: &FvDevice, i: usize, source: &GpuArray) -> Result<Step, String> {
        let op = dev.op(
            "k_nn_transpose",
            &[Vol],
            &[(Ia, &self.grad_u[0].buf), (Ib, &self.grad_u[1].buf), (Ic, &self.grad_u[2].buf), (Id, &self.grad_nu.buf), (Oa, &source.buf), (Ob, &self.transpose[i].buf)],
            &[],
            &[i as u32],
            dev.n_cells(),
        )?;
        Ok(Step::Dispatch(op))
    }

    /// Write the viscosity of the host's case to the device: the cells, the faces, the shear rate and the forces.
    pub fn load(&self, v: &LaminarViscosity) -> Result<(), String> {
        let ni = self.n_internal;
        if v.nu_face.len() < ni || v.nu_face.len() - ni != self.field.boundary.len {
            return Err(format!("the viscosity has {} faces, the device mesh {}", v.nu_face.len(), ni + self.field.boundary.len));
        }
        self.field.cells.upload(&v.nu)?;
        self.field.boundary.upload(&v.nu_face[ni..])?;
        self.face.upload(&v.nu_face)?;
        self.shear.upload(&v.shear_rate)?;
        for i in 0..3 {
            self.transpose[i].upload(&v.transpose[i])?;
        }
        Ok(())
    }

    /// Copy the viscosity of the device into the host's [`LaminarViscosity`] (cells, faces, shear rate, forces).
    pub fn to_host(&self, v: &mut LaminarViscosity) -> Result<(), String> {
        v.nu = self.field.cells.download()?;
        v.nu_face = self.face.download()?;
        v.shear_rate = self.shear.download()?;
        for i in 0..3 {
            v.transpose[i] = self.transpose[i].download()?;
        }
        Ok(())
    }

    /// The kinematic viscosity in the cells (read back).
    pub fn cell_viscosity(&self) -> Result<Vec<f64>, String> {
        self.field.cells.download()
    }
}
