// SPDX-License-Identifier: AGPL-3.0-or-later
//! The compressible gas of the pressure-based solver on the device (model 2, step 1): [`GpuPbGas`].
//!
//! The case is the CPU's ([`crate::allmach`], [`crate::density`]): one ideal gas whose temperature is the transported scalar, its
//! density `r = ρ/ρ_ref = r0(T) (1 + ρ_ref p / P_ref)` following the temperature and the pressure, the viscosity of its law of the
//! temperature (constant, Sutherland's or a power law), the energy equation of the static temperature with the pressure work and
//! the viscous heating, and in a steady run the velocity's own step in pseudo-time for the density's response to the pressure. [`GpuSimple`] takes it
//! over when the case has it ([`Simple::gpu_blockers`] names what the device does not have: the gas laminar or with k-ω SST with any wall
//! treatment, with the temperature given by a value or a zero gradient on its patches).
//!
//! What it adds to the iteration of [`GpuSimple`], step for step as `Simple::iterate` and `Simple::transport` do them (the
//! kernels are those of `gaspb.wgsl`):
//!
//! 1. **momentum.** The matrices are assembled with the mass flux that convects (`r_f` times the volume flux of the pressure
//!    correction) and the face diffusivity `μ_f` over the reference density; the viscous force of the dilatation
//!    `∂_jμ ∂_i u_j + (μ/3) ∂_i θ − ⅔ θ ∂_iμ` (θ from the volume fluxes, the velocity gradients as they stand before the
//!    iteration's boundary update) is a source; the density joins the time term and the continuity error of the mass flux leaves
//!    the diagonal (`VariableDensity::add_terms`);
//! 2. **HbyA** with the transient Rhie-Chow terms of the density's old levels, and the pressure equation's source
//!    `∇·(r_f HbyA) + V ∂r/∂t`;
//! 3. **pressure.** The equation `∇·(r_f rAt_f ∇p) = …` gets the density's response to the pressure: the upwind convection matrix of
//!    `ψ_up F*_f` (with `F*` the volume flux the iterate leaves) added to the matrix and `C p*` to the source (`p*` the pressure the
//!    iteration began with), the time term `V ψ c0/Δt` (`V ψ/(r rAt)` in a steady run), and is not symmetric, so it is solved by BiCGStab (the incompressible solver's
//!    multigrid-preconditioned CG needs a symmetric matrix); the pressure is not pinned in a transient run (the mass is in its time
//!    term). The mass flux is `r_f flux_hbya − r_at∇p flux + ψ_up F*_f (p_up − p*_up)`, the volume flux its quotient by `r_f`;
//! 4. **energy and density** (after the correction): the density takes the new pressure, the temperature's source `(∂p/∂t +
//!    u·∇p + μ_eff (2 S:S − ⅔ θ²))/c_p` is made, the temperature equation is assembled (convection of the mass flux, conduction
//!    `μ_f/Pr`, the time term, the density's share and the continuity error) and solved by BiCGStab, and the density takes the new
//!    temperature (relaxed in a steady run); the continuity residual is of the mass flux with that density;
//! 5. **turbulence** (k-ω SST, any wall treatment). The model sees the gas as the CPU's does: k and ω kinematic with the volume flux, and the gas's
//!    molecular viscosity `μ/ρ` of every cell and wall face (made right after the first density update of the iteration, into the
//!    [`GpuViscosity`] of [`GpuViscosity::for_gas`], whose face array is the reference viscosity: the momentum's face viscosity
//!    `ν_ref + ν_t,f` then leaves `μ_f` to the gas's own share of the diffusivity). The model's step runs between the pressure correction
//!    and the temperature's equation; the temperature takes the eddy conduction `r_f ν_t,f/Pr_t` (on a wall, none where the sublayer is
//!    resolved, which conducts by the molecular law; with all y+ and wall functions Kader's law of the wall, `k_pg_turbg`, the CPU's
//!    `kader_t_plus`) and the heating with `μ + r ν_t`.
//!
//! The old levels of the density, the pressure and the temperature are device arrays next to the fields, shifted by
//! [`GpuSimple::begin_step`] as `Simple::begin_step` shifts the host's.

use super::*;
use crate::density::{Law, Temperature, ViscosityLaw, INFLOW_FOLLOWS};
use crate::field::Bc;
use crate::matrix::LduMatrix;
use crate::ops::{interpolate, Convection};
use crate::scalar::ScalarKind;
use crate::simple::BUOYANT_RELAX;
use crate::solve::Controls;
use crate::turbulence::TurbBc;
use fluidcraft_case::gas::Viscosity;
use fluidcraft_case::species::{ideal_gas_density, mixture_molar_mass};

/// Push `op` as a step of `plan` and return it (to keep its constants).
fn put(plan: &mut Plan, op: Result<Op, String>) -> Result<Op, String> {
    let op = op?;
    plan.push(Step::Dispatch(op.clone()));
    Ok(op)
}

fn flag(b: bool) -> f64 {
    if b {
        1.0
    } else {
        0.0
    }
}

/// The share of its solve that the temperature, the gas's only scalar, goes in a steady iteration: not all of it in a gas that is shut in between walls that
/// let no heat through (`simple::steady::hold_levels`).
fn relax_of_temperature(s: &Simple) -> f64 {
    let alone = s.closed_parts().is_some() && !s.scalars.iter().any(|t| t.field.bcs.contains(&Bc::Fixed));
    s.scalar_relax.min(if alone { BUOYANT_RELAX } else { 1.0 })
}

/// The kind and the constants of a viscosity law as `pg_mu` of the kernels has them (see `gaspb.wgsl`).
fn viscosity_kernel(v: ViscosityLaw) -> Result<(u32, [f64; 3]), String> {
    match v {
        ViscosityLaw::Constant(mu) => Ok((0, [mu, 1.0, 0.0])),
        ViscosityLaw::Gas(Viscosity::Constant { mu }) => Ok((0, [mu, 1.0, 0.0])),
        ViscosityLaw::Gas(Viscosity::Sutherland { mu_ref, t_ref, s }) => Ok((1, [mu_ref, t_ref, s])),
        ViscosityLaw::Gas(Viscosity::PowerLaw { mu_ref, t_ref, n }) => Ok((2, [mu_ref, t_ref, n])),
        ViscosityLaw::Gas(_) => Err("a gas viscosity other than constant, Sutherland's law and the power law".into()),
        _ => Err("a viscosity that is not the gas's own law of the temperature".into()),
    }
}

/// The compressible gas of a [`GpuSimple`]: the temperature, the density and its state, the plans that carry them.
pub(super) struct GpuPbGas {
    /// The index of the temperature among the host's scalars.
    pub(super) ti: usize,
    /// The temperature, with its conditions and old levels.
    pub(super) t: GpuField,
    /// The patches that hold the gas: nothing comes in through them.
    walls: Vec<usize>,
    cp: f64,
    prandtl: f64,
    turb_prandtl: f64,
    /// Kader's temperature law of the wall on the wall faces (the all-y+ and wall-function treatments; a resolved sublayer conducts by the molecular law).
    wall_law: bool,
    /// The law's β(Pr) of the gas's Prandtl number.
    law_beta: f64,
    rho_ref: f64,
    p_ref: f64,
    /// `P_ref M / R_u`: the density of the gas at one kelvin and the reference pressure.
    kq: f64,
    /// The reference viscosity of the case (what the momentum's diffusivity is made relative to).
    nu_ref: f64,
    kind: u32,
    visc: [f64; 3],
    /// The density's under-relaxation of a steady run.
    relax: f64,
    scalar_relax: f64,
    bounds: Option<(f64, f64)>,
    transient: bool,
    // the state of the gas
    pub(super) r: GpuArray,
    r_old: GpuArray,
    r_oo: GpuArray,
    pub(super) rb: GpuArray,
    pub(super) rf: GpuArray,
    mu: GpuArray,
    mub: GpuArray,
    muf: GpuArray,
    psi: GpuArray,
    /// 1 on the boundary faces whose density follows the pressure slowly: the inlets of a steady run ([`INFLOW_FOLLOWS`]).
    slow: GpuArray,
    /// The mass flux over ρ_ref through every face.
    pub(super) mass: GpuArray,
    work: GpuArray,
    tsrc: Option<GpuArray>,
    pub(super) has_r_old: bool,
    pub(super) has_r_oo: bool,
    // scratch
    /// The gradients of the velocity components before the iteration's boundary update.
    pub(super) gu: [GpuArray; 3],
    pub(super) theta: GpuArray,
    gth: GpuArray,
    gmu: GpuArray,
    tf: GpuArray,
    tmpf: GpuArray,
    divm: GpuArray,
    pub(super) gamma_mom: GpuArray,
    cont_m: GpuArray,
    cont_t: GpuArray,
    heat: GpuArray,
    rflux: GpuArray,
    corr0: GpuArray,
    fstar: GpuArray,
    gflux: GpuArray,
    extra: GpuArray,
    comp: DeviceMatrix,
    // the temperature's equation
    at: DeviceMatrix,
    gt: GpuArray,
    glt: GpuArray,
    /// What the cells take of what the temperature's transport adds to its implicit part (`FvDevice::transport_bounded`).
    shares: GpuArray,
    gamma_t: GpuArray,
    /// The eddy part of the temperature's face diffusivity (with a turbulence model).
    tg: GpuArray,
    /// With a turbulence model: the molecular viscosity μ/ρ it sees, in the cells and on the boundary faces, which the gas's own steps keep up to
    /// date (see [`GpuViscosity::for_gas`]).
    pub(super) local: Option<GpuViscosity>,
    // constants of ops that follow the time stepping
    cont_ops: Vec<Op>,
    /// The ops of `k_pg_terms`, with what each is for (0 .. 2 a velocity component, 3 the temperature).
    terms_ops: Vec<(usize, Op)>,
    ptime: Option<Op>,
    work_op: Option<Op>,
    t_ddt: Option<Ddt>,
    t_relax: Option<Op>,
    post_state: Option<Op>,
    /// What the temperature's solve of the last iteration reported (the first of the solves of the iteration).
    pub(super) last_solve: Option<SolveInfo>,
    /// The temperature the solve starts from (copied at the end of the energy plan), for the sweeps that take over where BiCGStab loses the thread
    /// ([`GpuPbGas::solve_temperature`]).
    t_start: GpuArray,
    /// The solves that go by sweeps straight away, and how many times BiCGStab has lost the thread.
    sweeps_left: u32,
    pub(super) sweep_falls: usize,
    /// The density's old levels in the transient Rhie-Chow term of the flux of HbyA: for each level the plan (coefficient,
    /// interpolation, addition), the op of its coefficient and the op that adds it.
    rc: Vec<(Plan, Op, Op)>,
    pub(super) rc_active: [bool; 2],
    pre: Plan,
    energy: Plan,
    post: Plan,
}

/// `A x = b` by BiCGStab, and where `controls` ask for the solution itself (a tolerance with no relative part) verified: the
/// recurrence of the method can claim convergence for a matrix that is nearly triangular (upwind convection of a flow with no
/// diffusion to speak of, a gas duct's temperature) while the true residual is a thousandth of the start's, so the solve is run
/// again until one that starts from the true residual finds nothing left to do. Over thin cells the true residual stays above a
/// tight tolerance in 32-bit numbers, and now and then a solve leaves tens of times more than it started from: the last one is
/// followed by a solve that asks for about the least there was. Returns the first solve's report (its initial residual is the
/// equation's residual of the outer iteration), as one that has not converged when a later one has not.
pub(super) fn solve_verified(dev: &mut FvDevice, a: &DeviceMatrix, x: &GpuArray, controls: &Controls) -> Result<SolveInfo, String> {
    let first = dev.solve(a, x, DeviceMethod::BiCgStab, controls)?;
    if controls.rel_tol != 0.0 || first.iterations == 0 {
        return Ok(first);
    }
    let mut least = f64::INFINITY;
    for _ in 0..4 {
        let again = dev.solve(a, x, DeviceMethod::BiCgStab, controls)?;
        if again.iterations == 0 {
            return Ok(first);
        }
        if !(again.converged && again.initial_residual.is_finite()) {
            return Ok(SolveInfo { converged: false, ..first });
        }
        least = least.min(again.initial_residual);
    }
    dev.solve(a, x, DeviceMethod::BiCgStab, &Controls { tolerance: 2.0 * least, ..*controls })?;
    Ok(first)
}

/// The temperature's equation is solved by Jacobi sweeps instead of BiCGStab for this many solves after BiCGStab has lost the thread on it.
const SWEEP_SOLVES: u32 = 25;

impl GpuPbGas {
    /// The gas of `s` on the device (the arrays and their state; the plans follow with the solver's own).
    pub(super) fn new(dev: &FvDevice, s: &Simple) -> Result<GpuPbGas, String> {
        let d = s.density.as_ref().ok_or("the case has no variable density")?;
        let c = d.compressible.ok_or("the density does not follow the pressure")?;
        let Law::IdealGas { pressure, temperature: Temperature::Scalar(ti), gases } = &d.law else {
            return Err("the device has the ideal gas of one species whose temperature is solved".into());
        };
        let ti = *ti;
        if gases.len() != 1 || gases[0].scalar.is_some() {
            return Err("the device has the gas of one species (a mixture is on the CPU)".into());
        }
        let (kind, visc) = viscosity_kernel(d.viscosity)?;
        let kq = ideal_gas_density(*pressure, mixture_molar_mass(&[1.0], &[gases[0].props.molar_mass]), 1.0);
        let sc = &s.scalars[ti];
        if sc.spec.kind != ScalarKind::Temperature {
            return Err("the scalar of the gas's temperature is not a temperature".into());
        }
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let local = if s.turbulence.is_some() { Some(GpuViscosity::for_gas(dev, s.settings.nu)?) } else { None };
        let cells = |l: &str| dev.cell_scalar(l);
        let faces = |l: &str| dev.face_scalar(l);
        let bnd = |l: &str| GpuArray::new(&dev.ctx, dev.prec, l, nb, 1);
        let t = dev.field_from(&sc.field)?;
        // the volume source of the temperature's spec (a function of position) as cell values
        let tsrc = match &sc.spec.source {
            Some(f) => {
                let a = cells("gas-temperature-source")?;
                let cc = s.m.mesh.cell_centres();
                a.upload(&(0..n).map(|k| f(cc[k])).collect::<Vec<f64>>())?;
                Some(a)
            }
            None => None,
        };
        let slow = bnd("gas-inlets-that-follow-slowly")?;
        slow.upload(&s.m.face_patch.iter().map(|&k| flag(s.transient.is_none() && matches!(s.kinds[k], TurbBc::Inlet(_)))).collect::<Vec<f64>>())?;
        let mut g = GpuPbGas {
            ti,
            t,
            walls: (0..s.kinds.len()).filter(|&k| s.kinds[k] == TurbBc::Wall).collect(),
            cp: c.cp,
            prandtl: c.prandtl,
            turb_prandtl: sc.spec.turbulent_number,
            wall_law: s.turbulence.as_ref().is_some_and(|t| t.wall.treatment != WallTreatment::LowYPlus),
            law_beta: (3.85 * c.prandtl.cbrt() - 1.3).powi(2) + 2.12 * c.prandtl.ln(),
            rho_ref: d.rho_ref,
            p_ref: *pressure,
            kq,
            nu_ref: s.settings.nu,
            kind,
            visc,
            relax: d.relax,
            scalar_relax: relax_of_temperature(s),
            bounds: sc.spec.bounds,
            transient: s.transient.is_some(),
            r: cells("gas-density")?,
            r_old: cells("gas-density-old")?,
            r_oo: cells("gas-density-old-old")?,
            rb: bnd("gas-density-boundary")?,
            rf: faces("gas-density-face")?,
            mu: cells("gas-viscosity")?,
            mub: bnd("gas-viscosity-boundary")?,
            muf: faces("gas-viscosity-face")?,
            psi: cells("gas-psi")?,
            slow,
            mass: faces("gas-mass-flux")?,
            work: cells("gas-temperature-work")?,
            tsrc,
            has_r_old: false,
            has_r_oo: false,
            gu: [dev.cell_vector("gas-gradient-u0")?, dev.cell_vector("gas-gradient-u1")?, dev.cell_vector("gas-gradient-u2")?],
            theta: cells("gas-dilatation")?,
            gth: dev.cell_vector("gas-gradient-dilatation")?,
            gmu: dev.cell_vector("gas-gradient-viscosity")?,
            tf: faces("gas-face-scratch")?,
            tmpf: faces("gas-face-scratch-2")?,
            divm: cells("gas-divergence")?,
            gamma_mom: faces("gas-momentum-diffusivity")?,
            cont_m: cells("gas-continuity-error")?,
            cont_t: cells("gas-continuity-error-temperature")?,
            heat: cells("gas-viscous-heating")?,
            rflux: faces("gas-mass-flux-of-hbya")?,
            corr0: faces("gas-pressure-flux-before")?,
            fstar: faces("gas-flux-star")?,
            gflux: faces("gas-compressibility-flux")?,
            extra: faces("gas-compressibility-correction")?,
            comp: dev.matrix()?,
            at: dev.matrix()?,
            gt: dev.cell_vector("gas-gradient-t")?,
            glt: dev.cell_vector("gas-gradient-t-limited")?,
            shares: GpuArray::new(&dev.ctx, dev.prec, "gas-shares-t", n, 4)?,
            gamma_t: faces("gas-temperature-diffusivity")?,
            tg: faces("gas-temperature-eddy-diffusivity")?,
            local,
            cont_ops: Vec::new(),
            terms_ops: Vec::new(),
            ptime: None,
            work_op: None,
            t_ddt: None,
            t_relax: None,
            post_state: None,
            last_solve: None,
            t_start: cells("gas-temperature-start")?,
            sweeps_left: 0,
            sweep_falls: 0,
            rc: Vec::new(),
            rc_active: [false; 2],
            pre: Plan::new(),
            energy: Plan::new(),
            post: Plan::new(),
        };
        g.load_state(dev, s)?;
        Ok(g)
    }

    /// Write the host's state of the gas to the device: the temperature, the density with its old levels and faces, the viscosity,
    /// the mass flux and the sources.
    pub(super) fn load_state(&mut self, dev: &FvDevice, s: &Simple) -> Result<(), String> {
        let d = s.density.as_ref().ok_or("the case has no variable density")?;
        let n = dev.n_cells();
        let ni = dev.n_internal();
        if d.psi.len() != n {
            return Err("the gas has no state yet (Simple::enable_compressible makes it)".into());
        }
        self.t.load(&s.scalars[self.ti].field)?;
        self.r.upload(&d.cells)?;
        self.rb.upload(&d.boundary)?;
        self.rf.upload(&d.faces)?;
        self.has_r_old = d.old.is_some();
        self.has_r_oo = d.old_old.is_some();
        if let Some(o) = &d.old {
            self.r_old.upload(o)?;
        }
        if let Some(o) = &d.old_old {
            self.r_oo.upload(o)?;
        }
        self.mu.upload(&d.mu)?;
        self.mub.upload(&d.mu_boundary)?;
        let mut muf = interpolate(&s.m, &d.mu);
        muf[ni..].copy_from_slice(&d.mu_boundary);
        self.muf.upload(&muf)?;
        self.psi.upload(&d.psi)?;
        self.mass.upload(&d.mass_flux)?;
        self.work.upload(&s.scalars[self.ti].work_source.clone().unwrap_or_else(|| vec![0.0; n]))?;
        // the viscosity a turbulence model sees (the device makes it again before the model's next update)
        if let Some(v) = &self.local {
            let l = s.local_molecular_viscosity().ok_or("the turbulence model of the gas is held at the reference viscosity (a diagnostic switch the device does not have)")?;
            v.field.cells.upload(&l.cells)?;
            v.field.boundary.upload(&l.boundary)?;
        }
        self.relax = d.relax;
        self.scalar_relax = relax_of_temperature(s);
        if let Some(op) = &self.post_state {
            op.set_scalars(&self.state_constants(if self.transient { 1.0 } else { self.relax }));
        }
        if let Some(op) = &self.t_relax {
            op.set_scalars(&[self.scalar_relax]);
        }
        Ok(())
    }

    /// Copy the device's state of the gas into `s` (its pressure `s.p` is already the device's).
    pub(super) fn to_host(&self, s: &mut Simple) -> Result<(), String> {
        self.t.to_host(&mut s.scalars[self.ti].field)?;
        s.scalars[self.ti].work_source = Some(self.work.download()?);
        let local = match &self.local {
            Some(v) => Some((v.field.cells.download()?, v.field.boundary.download()?)),
            None => None,
        };
        let d = s.density.as_mut().ok_or("the case has no variable density")?;
        d.cells = self.r.download()?;
        d.boundary = self.rb.download()?;
        d.faces = self.rf.download()?;
        d.old = if self.has_r_old { Some(self.r_old.download()?) } else { None };
        d.old_old = if self.has_r_oo { Some(self.r_oo.download()?) } else { None };
        d.mu = self.mu.download()?;
        d.mu_boundary = self.mub.download()?;
        d.psi = self.psi.download()?;
        d.mass_flux = self.mass.download()?;
        d.set_pressure(&s.p);
        // the turbulence model's viscosity is the one of its last update, which the device holds
        if let (Some((cells, boundary)), Some(t)) = (local, s.turbulence.as_mut()) {
            t.set_local_nu(Some(crate::turbulence::LocalNu { cells, boundary }));
        }
        Ok(())
    }

    fn state_constants(&self, alpha: f64) -> [f64; 7] {
        [self.kq, self.rho_ref, self.p_ref, alpha, self.visc[0], self.visc[1], self.visc[2]]
    }

    // ---- ops that carry the time stepping's constants ------------------------------------------------

    /// The continuity error of the mass flux whose divergence is `div`, `div + V ∂r/∂t`, into `out`.
    fn continuity(&mut self, dev: &FvDevice, plan: &mut Plan, div: &GpuArray, out: &GpuArray) -> Result<(), String> {
        let op = put(
            plan,
            dev.op(
                "k_pg_cont",
                &[Vol],
                &[(Ia, &div.buf), (Ib, &self.r.buf), (Ic, &self.r_old.buf), (Id, &self.r_oo.buf), (Oa, &out.buf)],
                &[1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
                &[],
                dev.n_cells(),
            ),
        )?;
        self.cont_ops.push(op);
        Ok(())
    }

    /// What the density adds to the matrix `a` of a field with the old levels `old` and `old_old` (`k`: 0 .. 2 a velocity component,
    /// 3 the temperature) whose time term the plan has just added: the density in the time term and the continuity error out of the
    /// diagonal.
    pub(super) fn density_terms(&mut self, dev: &FvDevice, plan: &mut Plan, k: usize, old: &GpuArray, old_old: &GpuArray, a: &DeviceMatrix) -> Result<(), String> {
        let cont = if k == 3 { self.cont_t.clone() } else { self.cont_m.clone() };
        let op = put(
            plan,
            dev.op(
                "k_pg_terms",
                &[Vol],
                &[(Ia, &old.buf), (Ib, &old_old.buf), (Ic, &self.r.buf), (Id, &self.r_old.buf), (Ie, &self.r_oo.buf), (Ig, &cont.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf)],
                &[1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                &[],
                dev.n_cells(),
            ),
        )?;
        self.terms_ops.push((k, op));
        Ok(())
    }

    /// Write the constants that follow the time step, the scheme and the old levels into the ops. `rc_base` says which
    /// of the transient Rhie-Chow levels of the solver have a flux and a coefficient now.
    pub(super) fn set_time(&mut self, dt: f64, scheme: TimeScheme, u: &[GpuField; 3], p: &GpuField, rc_base: [bool; 2]) {
        let (c0, c1, c2) = ddt_coefficients(scheme, self.has_r_oo);
        let cont = [dt, c0, c1, c2, flag(self.has_r_old), flag(self.has_r_oo)];
        for op in &self.cont_ops {
            op.set_scalars(&cont);
        }
        for (k, op) in &self.terms_ops {
            let f = if *k < 3 { &u[*k] } else { &self.t };
            let (c0, c1, c2) = ddt_coefficients(scheme, f.has_old_old);
            op.set_scalars(&[dt, c0, c1, c2, flag(f.has_old), flag(f.has_old_old), flag(self.has_r_old), flag(self.has_r_oo)]);
        }
        if let Some(op) = &self.ptime {
            // the density's response to the pressure in time: c0/dt of the density's levels, none without an old level
            op.set_scalars(&[if self.has_r_old { c0 / dt } else { 0.0 }]);
        }
        if let Some(op) = &self.work_op {
            let (c0, c1, c2) = ddt_coefficients(scheme, p.has_old_old);
            op.set_scalars(&[self.cp, dt, c0, c1, c2, flag(p.has_old), flag(p.has_old_old)]);
        }
        if let Some(d) = &self.t_ddt {
            d.set(dt, scheme, 1.0, self.t.has_old_old);
        }
        // the Rhie-Chow term of the density's levels: the coefficient of a level of the flux and of the density
        let (_, k1, k2) = ddt_coefficients(scheme, u[0].has_old_old);
        let has = [self.has_r_old, self.has_r_oo];
        for (l, (_, rdt, add)) in self.rc.iter().enumerate() {
            self.rc_active[l] = rc_base[l] && has[l];
            rdt.set_scalars(&[dt]);
            add.set_scalars(&[if l == 0 { k1 } else { -k2 }]);
        }
    }

    /// A new step: the density, the temperature and the pressure move one time level back (as `Simple::begin_step`).
    pub(super) fn begin_step(&mut self, dev: &FvDevice, plan: &mut Plan, p: &mut GpuField) -> Result<(), String> {
        if self.has_r_old {
            dev.copy(plan, &self.r_old, &self.r_oo)?;
        }
        self.has_r_oo = self.has_r_old;
        dev.copy(plan, &self.r, &self.r_old)?;
        self.has_r_old = true;
        dev.store_old_plan(plan, &mut self.t)?;
        dev.store_old_plan(plan, p)?;
        Ok(())
    }

    /// A new time step drops the first old level (`Simple::set_dt`).
    pub(super) fn drop_old(&mut self, p: &mut GpuField) {
        self.has_r_old = false;
        self.t.has_old = false;
        p.has_old = false;
    }

    // ---- the momentum equations --------------------------------------------------------------------

    /// The first steps of the momentum assembly: the face diffusivity, the continuity error of the mass flux, the velocity
    /// gradients (before the iteration's boundary update), the dilatation and the gradients of the dilatation and of the viscosity.
    pub(super) fn momentum_prepare(&mut self, dev: &FvDevice, plan: &mut Plan, u: &[GpuField; 3], flux: &GpuArray, nu: &GpuArray) -> Result<(), String> {
        let (n, nf) = (dev.n_cells(), dev.n_faces());
        put(plan, dev.op("k_pg_gamma", &[], &[(Ia, &self.rf.buf), (Ib, &nu.buf), (Ic, &self.muf.buf), (Oa, &self.gamma_mom.buf)], &[self.nu_ref], &[], nf))?;
        let (div, cont) = (self.divm.clone(), self.cont_m.clone());
        dev.divergence(plan, &self.mass, &div)?;
        self.continuity(dev, plan, &div, &cont)?;
        for i in 0..3 {
            dev.grad_least_squares(plan, &u[i], &self.gu[i])?;
        }
        // the dilatation from the volume fluxes, and its gradient and the viscosity's by Green-Gauss from linear face values
        dev.divergence(plan, flux, &div)?;
        put(plan, dev.op("k_pg_overvol", &[Vol], &[(Ia, &div.buf), (Oa, &self.theta.buf)], &[], &[], n))?;
        dev.interpolate(plan, &self.theta, &self.tf)?;
        put(plan, dev.op("k_pg_ggrad", &[Own, Cst, Cfc, Sf, Vol], &[(Ia, &self.tf.buf), (Oa, &self.gth.buf)], &[], &[], n))?;
        dev.interpolate(plan, &self.mu, &self.tf)?;
        put(plan, dev.op("k_pg_ggrad", &[Own, Cst, Cfc, Sf, Vol], &[(Ia, &self.tf.buf), (Oa, &self.gmu.buf)], &[], &[], n))?;
        Ok(())
    }

    /// The viscous force of the dilatation of velocity component `i`, times the volume, added to the matrix's source.
    pub(super) fn dilatation_source(&self, dev: &FvDevice, plan: &mut Plan, i: usize, a: &DeviceMatrix) -> Result<(), String> {
        put(
            plan,
            dev.op(
                "k_pg_dilsrc",
                &[Vol],
                &[
                    (Ia, &self.gmu.buf),
                    (Ib, &self.gu[0].buf),
                    (Ic, &self.gu[1].buf),
                    (Id, &self.gu[2].buf),
                    (Ie, &self.mu.buf),
                    (Ig, &self.gth.buf),
                    (Ih, &self.theta.buf),
                    (Ob, &a.source.buf),
                ],
                &[],
                &[i as u32],
                dev.n_cells(),
            ),
        )?;
        Ok(())
    }

    // ---- HbyA and the pressure equation ------------------------------------------------------------

    /// The transient Rhie-Chow terms of the density's old levels (`Simple::variable_density_face_terms`): after the incompressible
    /// terms of each level, `flux_hbya += c (V/diag · (r_level − 1)/dt)_f (F_old − F(u_old))`, with `fu` the flux of the old velocity that
    /// the level's own terms have made and `diag` the diagonal the old levels are carried with (`Simple::old_share`).
    pub(super) fn rc_levels(&mut self, dev: &FvDevice, diag: &GpuArray, fl: [&GpuArray; 2], fu: &GpuArray, flux_hbya: &GpuArray, dt: f64) -> Result<(), String> {
        let coef_c = dev.cell_scalar("gas-rhie-chow-coefficient")?;
        let coef_f = dev.face_scalar("gas-rhie-chow-coefficient-face")?;
        for l in 0..2 {
            let level = if l == 0 { self.r_old.clone() } else { self.r_oo.clone() };
            let mut plan = Plan::new();
            let rdt = put(&mut plan, dev.op("k_pg_rdt", &[Vol], &[(Ia, &diag.buf), (Ib, &level.buf), (Oa, &coef_c.buf)], &[dt], &[], dev.n_cells()))?;
            dev.mean_by_way(&mut plan, &coef_c, &coef_f)?;
            let add = put(&mut plan, dev.op("k_rc_add", &[], &[(Ia, &coef_f.buf), (Ib, &fl[l].buf), (Ic, &fu.buf), (Oa, &flux_hbya.buf)], &[0.0], &[], dev.n_internal()))?;
            self.rc.push((plan, rdt, add));
        }
        Ok(())
    }

    /// Append level `l`'s Rhie-Chow share of the density's old level to `plan`, if it has one now.
    pub(super) fn extend_level(&self, plan: &mut Plan, l: usize) {
        if self.rc_active[l] {
            plan.extend(&self.rc[l].0);
        }
    }

    /// Where the face coefficient of the volume flux goes, for [`GpuPbGas::tail`].
    pub(super) fn coefficient(&self) -> &GpuArray {
        &self.tmpf
    }

    /// The plan of the steps after the flux of HbyA and the face coefficient `rAt_f` of the volume flux ([`GpuPbGas::coefficient`]): the
    /// divergence of `r_f flux_hbya` plus the density's change in time (the pressure equation's source `div_hbya`), and `r_at_f = r_f rAt_f`.
    pub(super) fn tail(&mut self, dev: &FvDevice, plan: &mut Plan, flux_hbya: &GpuArray, r_at_f: &GpuArray, div_hbya: &GpuArray) -> Result<(), String> {
        let nf = dev.n_faces();
        put(plan, dev.op("k_pg_mul", &[], &[(Ia, &self.rf.buf), (Ib, &flux_hbya.buf), (Oa, &self.rflux.buf)], &[], &[], nf))?;
        let div = self.divm.clone();
        dev.divergence(plan, &self.rflux, &div)?;
        self.continuity(dev, plan, &div, div_hbya)?;
        put(plan, dev.op("k_pg_mul", &[], &[(Ia, &self.tmpf.buf), (Ib, &self.rf.buf), (Oa, &r_at_f.buf)], &[], &[], nf))?;
        Ok(())
    }

    /// The density's response to the pressure in the pressure matrix `ap` (`VariableDensity::add_compressibility`), after the
    /// Laplacian and the source of the continuity: the flux `ψ_up F*_f` of the iterate, its upwind convection matrix, `C p*` in the
    /// source (`p_old` is p*, the pressure the iteration began with), and the time term (`V ψ c0/Δt`, in a steady run `V ψ/(r rAt)`).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn pressure_terms(
        &mut self,
        dev: &FvDevice,
        plan: &mut Plan,
        ap: &DeviceMatrix,
        p: &GpuField,
        p_old: &GpuArray,
        gpk: &GpuArray,
        flux_hbya: &GpuArray,
        r_at: &GpuArray,
        r_at_f: &GpuArray,
        owners: &GpuArray,
    ) -> Result<(), String> {
        let (n, nf, ni) = (dev.n_cells(), dev.n_faces(), dev.n_internal());
        // F* = flux_hbya − corr/r_f with the pressure's own flux corr of the iterate
        dev.laplacian_flux_by(plan, &self.corr0, r_at_f, p, Some(gpk), &p.cells, Some(owners))?;
        put(plan, dev.op("k_pg_fstar", &[], &[(Ia, &flux_hbya.buf), (Ib, &self.corr0.buf), (Ic, &self.rf.buf), (Oa, &self.fstar.buf)], &[], &[], nf))?;
        put(plan, dev.op("k_pg_gflux", &[Own, Nbr], &[(Ia, &self.fstar.buf), (Ib, &self.psi.buf), (Oa, &self.gflux.buf)], &[], &[], nf))?;
        dev.zero_matrix(plan, &self.comp);
        dev.convection(plan, &self.comp, &self.gflux, p, Convection::Upwind, None)?;
        put(
            plan,
            dev.op(
                "k_pg_addc",
                &[Own, Nbr, Cst, Cfc],
                &[(Ia, &self.comp.diag.buf), (Ib, &self.comp.upper.buf), (Ic, &self.comp.lower.buf), (Id, &p_old.buf), (Oa, &ap.diag.buf), (Ob, &ap.source.buf)],
                &[],
                &[],
                n,
            ),
        )?;
        put(plan, dev.op("k_pg_addoff", &[], &[(Ia, &self.comp.upper.buf), (Ib, &self.comp.lower.buf), (Oa, &ap.upper.buf), (Ob, &ap.lower.buf)], &[], &[], ni))?;
        // the density in time: V ψ c0/Δt of a transient run, the velocity's own step in pseudo-time in a steady one
        let op = put(
            plan,
            dev.op(
                "k_pg_ptime",
                &[Vol],
                &[(Ia, &self.psi.buf), (Ib, &p_old.buf), (Ic, &r_at.buf), (Id, &self.r.buf), (Oa, &ap.diag.buf), (Ob, &ap.source.buf)],
                &[0.0],
                &[if self.transient { 1 } else { 2 }],
                n,
            ),
        )?;
        self.ptime = self.transient.then_some(op);
        Ok(())
    }

    /// The corrected fluxes of the pressure's last corrector (`VariableDensity::set_fluxes_with`): the density's correction
    /// `ψ_up F*_f (p_up − p*_up)`, the mass flux `r_f flux_hbya − corr + extra` (0 through the closed faces) and the volume flux.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish_flux(
        &self,
        dev: &FvDevice,
        plan: &mut Plan,
        p: &GpuField,
        p_old: &GpuArray,
        flux_hbya: &GpuArray,
        corr: &GpuArray,
        closed: &GpuArray,
        flux: &GpuArray,
    ) -> Result<(), String> {
        let nf = dev.n_faces();
        put(
            plan,
            dev.op(
                "k_pg_extra",
                &[Own, Nbr, Fpat],
                &[(Ia, &self.gflux.buf), (Ib, &self.fstar.buf), (Ic, &p.bc_table), (Id, &p.cells.buf), (Ie, &p_old.buf), (Oa, &self.extra.buf)],
                &[],
                &[],
                nf,
            ),
        )?;
        put(
            plan,
            dev.op(
                "k_pg_mass",
                &[],
                &[(Ia, &flux_hbya.buf), (Ib, &corr.buf), (Ic, &self.rf.buf), (Id, &closed.buf), (Ie, &self.extra.buf), (Oa, &self.mass.buf), (Ob, &flux.buf)],
                &[],
                &[],
                nf,
            ),
        )?;
        Ok(())
    }

    // ---- the density and the energy ---------------------------------------------------------------

    /// The density, its response to the pressure and the viscosity from the temperature and the pressure as they are, on the cells
    /// (relaxed by `alpha`) and the boundary faces, and the densities and viscosities of all faces (`Simple::take_density`: what
    /// comes in through the inlets of a steady run goes the share `follows` of the way).
    fn state_steps(&self, dev: &FvDevice, plan: &mut Plan, p: &GpuField, alpha: f64, follows: f64) -> Result<Op, String> {
        let (n, nb) = (dev.n_cells(), dev.n_boundary());
        let sc = self.state_constants(alpha);
        let op =
            put(plan, dev.op("k_pg_state", &[], &[(Ia, &self.t.cells.buf), (Ib, &p.cells.buf), (Oa, &self.r.buf), (Ob, &self.psi.buf), (Oc, &self.mu.buf)], &sc, &[self.kind], n))?;
        let on_boundary = [&sc[..], &[follows]].concat();
        put(
            plan,
            dev.op(
                "k_pg_stateb",
                &[],
                &[(Ia, &self.t.boundary.buf), (Ib, &p.boundary.buf), (Ic, &self.slow.buf), (Oa, &self.rb.buf), (Ob, &self.mub.buf)],
                &on_boundary,
                &[self.kind],
                nb,
            ),
        )?;
        dev.interpolate_field(plan, &view(&self.t, &self.r, &self.rb), &self.rf)?;
        dev.interpolate_field(plan, &view(&self.t, &self.mu, &self.mub), &self.muf)?;
        Ok(op)
    }

    /// The plans of the transport step after the pressure correction: the state of the gas and the temperature's source (`pre`),
    /// the temperature's matrix (`energy`), the temperature's boundary values, the new density and the continuity residual
    /// (`post`). `res` has the three residual sums of the solver.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn build_transport(
        &mut self,
        dev: &FvDevice,
        u: &[GpuField; 3],
        p: &GpuField,
        flux: &GpuArray,
        res: &GpuArray,
        turb: Option<&GpuTurbulence>,
    ) -> Result<(), String> {
        let (n, nf, nb) = (dev.n_cells(), dev.n_faces(), dev.n_boundary());
        // 1. the gas takes the new pressure (the temperature of the iteration's start), then the energy's source
        let mut pre = Plan::new();
        self.state_steps(dev, &mut pre, p, 1.0, 0.0)?;
        // the molecular viscosity the turbulence model sees follows the state (the host's `sync_turbulence_viscosity`, after the density's first update)
        if let Some(v) = &self.local {
            put(&mut pre, dev.op("k_pg_nu", &[], &[(Ia, &self.mu.buf), (Ib, &self.r.buf), (Oa, &v.field.cells.buf)], &[self.nu_ref], &[], n))?;
            put(&mut pre, dev.op("k_pg_nu", &[], &[(Ia, &self.mub.buf), (Ib, &self.rb.buf), (Oa, &v.field.boundary.buf)], &[self.nu_ref], &[], nb))?;
        }
        for i in 0..3 {
            dev.grad_least_squares(&mut pre, &u[i], &self.gu[i])?;
        }
        let div = self.divm.clone();
        dev.divergence(&mut pre, flux, &div)?;
        put(&mut pre, dev.op("k_pg_overvol", &[Vol], &[(Ia, &div.buf), (Oa, &self.theta.buf)], &[], &[], n))?;
        // the heating of the viscosity μ + r ν_t, with the eddy viscosity of the model's last update (the laminar gas binds the viscosity in its place, which the kernel leaves out)
        let nut = turb.map_or(&self.mu, |t| &t.nut);
        put(
            &mut pre,
            dev.op(
                "k_pg_heat",
                &[],
                &[
                    (Ia, &self.gu[0].buf),
                    (Ib, &self.gu[1].buf),
                    (Ic, &self.gu[2].buf),
                    (Id, &self.theta.buf),
                    (Ie, &self.mu.buf),
                    (Ig, &self.r.buf),
                    (Ih, &nut.buf),
                    (Oa, &self.heat.buf),
                ],
                &[],
                &[u32::from(turb.is_some())],
                n,
            ),
        )?;
        // (the pressure's own slope, where the force on the cells goes through their faces; the temperature's array is free until its equation)
        dev.grad_least_squares(&mut pre, p, &self.gt)?;
        let work = put(
            &mut pre,
            dev.op(
                "k_pg_work",
                &[],
                &[
                    (Ia, &self.heat.buf),
                    (Ib, &u[0].cells.buf),
                    (Ic, &u[1].cells.buf),
                    (Id, &u[2].cells.buf),
                    (Ie, &self.gt.buf),
                    (Ig, &p.cells.buf),
                    (Ih, &p.old.buf),
                    (Ii, &p.old_old.buf),
                    (Oa, &self.work.buf),
                ],
                &[self.cp, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
                &[],
                n,
            ),
        )?;
        self.work_op = Some(work);
        // 2. the temperature's equation
        let mut energy = Plan::new();
        {
            let plan = &mut energy;
            // the boundary values from the cell values (Simple::update_scalar_boundary), then the gradient with them
            dev.grad_least_squares(plan, &self.t, &self.gt)?;
            dev.update_boundary(plan, &self.t, Some(&self.gt))?;
            dev.carry_in(plan, &self.t, &self.mass, &self.walls)?;
            // the face diffusivity μ_f/Pr + r_f (g_f − D): g_f − D is the eddy part ν_t/Pr_t of the faces, on the wall faces none for a resolved sublayer and Kader's law otherwise
            match turb {
                Some(t) => {
                    dev.interpolate(plan, &t.nut, &self.tmpf)?;
                    put(
                        plan,
                        dev.op(
                            "k_pg_turbg",
                            &[Own],
                            &[
                                (Ia, &self.tmpf.buf),
                                (Ib, &t.wall_mask.buf),
                                (Ic, &self.muf.buf),
                                (Id, &t.wall_y_plus.buf),
                                (Ie, &self.rf.buf),
                                (Ig, &self.mu.buf),
                                (Oa, &self.tg.buf),
                            ],
                            &[self.turb_prandtl, self.prandtl, self.law_beta],
                            &[u32::from(self.wall_law)],
                            nf,
                        ),
                    )?;
                    put(plan, dev.op("k_pg_gammat", &[], &[(Ia, &self.muf.buf), (Ib, &self.rf.buf), (Ic, &self.tg.buf), (Oa, &self.gamma_t.buf)], &[self.prandtl], &[1], nf))?;
                }
                None => {
                    put(plan, dev.op("k_pg_gammat", &[], &[(Ia, &self.muf.buf), (Ib, &self.rf.buf), (Ic, &self.rf.buf), (Oa, &self.gamma_t.buf)], &[self.prandtl], &[0], nf))?;
                }
            }
            dev.grad_least_squares(plan, &self.t, &self.gt)?;
            dev.for_convection(plan, &self.t, &self.gt, Convection::LimitedLinear, &self.glt)?;
            dev.zero_matrix(plan, &self.at);
            dev.transport_bounded(plan, &self.at, &self.mass, &self.gamma_t, &self.t, &self.gt, &self.glt, &self.shares, !self.transient)?;
            if self.transient {
                self.t_ddt = Some(dev.ddt(plan, &self.at, &self.t)?);
            }
            dev.divergence(plan, &self.mass, &div)?;
            let cont = self.cont_t.clone();
            self.continuity(dev, plan, &div, &cont)?;
            let (old, old_old, at) = (self.t.old.clone(), self.t.old_old.clone(), self.at.clone());
            self.density_terms(dev, plan, 3, &old, &old_old, &at)?;
            if let Some(src) = &self.tsrc {
                dev.add_source(plan, &self.at, src)?;
            }
            dev.add_source(plan, &self.at, &self.work)?;
            if !self.transient {
                // (what it adds to the diagonal nobody asks for: it goes where the temperature is kept next)
                self.t_relax = Some(dev.relax_held(plan, 0, &self.at, &self.t.cells, self.scalar_relax, Some(&cont), &self.t_start)?);
            }
            dev.copy(plan, &self.t.cells, &self.t_start)?;
        }
        // 3. the temperature's boundary values, the density with the new temperature, the continuity residual of the mass flux
        let mut post = Plan::new();
        {
            let plan = &mut post;
            if let Some((lo, hi)) = self.bounds {
                put(plan, dev.op("k_pg_clamp", &[], &[(Oa, &self.t.cells.buf)], &[lo, hi], &[], n))?;
            }
            dev.grad_least_squares(plan, &self.t, &self.gt)?;
            dev.update_boundary(plan, &self.t, Some(&self.gt))?;
            dev.carry_in(plan, &self.t, &self.mass, &self.walls)?;
            self.post_state = Some(self.state_steps(dev, plan, p, if self.transient { 1.0 } else { self.relax }, INFLOW_FOLLOWS)?);
            dev.divergence(plan, &self.mass, &div)?;
            let cont = self.cont_t.clone();
            self.continuity(dev, plan, &div, &cont)?;
            let groups = n.max(nf).div_ceil(256).max(1);
            let partial = GpuArray::new(&dev.ctx, dev.prec, "gas-partial-sums", groups, 1)?;
            for (k, (src, count)) in [(&cont, n), (&self.mass, nf)].into_iter().enumerate() {
                put(plan, dev.op("k_red_abs", &[], &[(Ia, &src.buf), (Oa, &partial.buf)], &[], &[], count))?;
                put(plan, dev.op("k_red_fin", &[], &[(Ia, &partial.buf), (Oa, &res.buf)], &[], &[k as u32, count.div_ceil(256) as u32], 256))?;
            }
        }
        self.pre = pre;
        self.energy = energy;
        self.post = post;
        Ok(())
    }

    /// The plans of the transport step in the order they run, for timing.
    pub(super) fn plans(&self) -> Vec<(&'static str, Plan)> {
        vec![("gas state and energy source", self.pre.clone()), ("temperature matrix", self.energy.clone()), ("temperature boundary, density, residuals", self.post.clone())]
    }

    /// The first part of the transport step: the gas takes the corrected pressure and the temperature's source is made. With a
    /// turbulence model it runs apart, so that the model updates itself on the new state (and the eddy viscosity the temperature's
    /// equation takes is the new one, as on the host) before [`GpuPbGas::step_energy`]; without one the two run in one submission.
    pub(super) fn step_state(&mut self, dev: &mut FvDevice) {
        if self.local.is_some() {
            dev.run(&self.pre);
        }
    }

    /// The solve of the temperature's equation. The matrix of a gas duct's temperature is nearly triangular: the upwind convection carries the
    /// inlet's temperature on one cell per iteration of a method with the Jacobi preconditioner, so a duct 128 cells long takes a hundred
    /// iterations or more, and BiCGStab on it does not lower the residual steadily but climbs by orders of magnitude between its falls. It
    /// mostly finds its way back (the recurrence of 64-bit numbers is good for a growth of ten orders of magnitude), but not always: a solve of
    /// a duct 120 cells long stopped with a residual of 1e13, another ended after 300 iterations at 1e18, and in 32-bit numbers ducts of 31 x 31
    /// x 124 and 32 x 32 x 128 cells on an RTX 4070 Ti gave temperatures of plus and minus several thousand kelvin and then not a number.
    ///
    /// So BiCGStab goes first, as the CPU's solve does, and when it does not report convergence (the residual of the recurrence is what it
    /// is: that includes a residual that is not a number) the solve is made again **from the temperature it started from** by Jacobi sweeps
    /// ([`DeviceMethod::Jacobi`]), which lower the true residual at every sweep whatever the matrix's shape: slowly where information has to
    /// travel (a sweep per cell of the duct), steadily always. Where BiCGStab has lost the thread, the next [`SWEEP_SOLVES`] solves go by sweeps
    /// straight away (the nature of the equation does not change from one iteration to the next), then BiCGStab is tried again. Sweeps that stop
    /// at their limit leave the temperature a solve that is better than the one it had (as the CPU's solve does at its iteration limit); a
    /// residual that is not a number after sweeps ends the run on the device with that reason.
    pub(super) fn solve_temperature(&mut self, dev: &mut FvDevice, controls: &Controls) -> Result<SolveInfo, String> {
        let sweeps = Controls { max_iter: controls.max_iter.saturating_mul(2), ..*controls };
        let (a, x) = (&self.at, &self.t.cells);
        let info = if self.sweeps_left > 0 {
            self.sweeps_left -= 1;
            if self.sweeps_left == 0 {
                // the next solve is BiCGStab's again: no memory of the sweeps' count
                let info = dev.solve(a, x, DeviceMethod::Jacobi, &sweeps)?;
                dev.expect_iterations(x, 0);
                info
            } else {
                dev.solve(a, x, DeviceMethod::Jacobi, &sweeps)?
            }
        } else {
            let first = solve_verified(dev, a, x, controls)?;
            if first.converged && first.initial_residual.is_finite() && first.final_residual.is_finite() {
                first
            } else {
                // BiCGStab lost the thread: the temperature it leaves is not to be trusted, the sweeps begin again from the one it started from
                let mut plan = Plan::new();
                dev.copy(&mut plan, &self.t_start, x)?;
                dev.run(&plan);
                self.sweeps_left = SWEEP_SOLVES;
                self.sweep_falls += 1;
                dev.expect_iterations(x, 0);
                dev.solve(a, x, DeviceMethod::Jacobi, &sweeps)?
            }
        };
        if !(info.initial_residual.is_finite() && info.final_residual.is_finite()) {
            return Err(format!(
                "the temperature's equation has a residual that is not a number ({:?}): the gas has left the range of the arithmetic, so the run stops on the device",
                info
            ));
        }
        Ok(info)
    }

    /// The rest of the transport step: the temperature equation is solved, the density follows the new temperature. Returns the
    /// temperature's initial residual; the continuity residual sums are in the solver's `res`.
    pub(super) fn step_energy(&mut self, dev: &mut FvDevice, controls: &Controls) -> Result<f64, String> {
        let mut plan = if self.local.is_some() { Plan::new() } else { self.pre.clone() };
        plan.extend(&self.energy);
        dev.run(&plan);
        let info = self.solve_temperature(dev, controls)?;
        self.last_solve = Some(info);
        dev.run(&self.post);
        Ok(info.initial_residual)
    }
}

impl GpuSimple {
    /// The gas takes the corrected pressure ([`GpuPbGas::step_state`]).
    pub(super) fn gas_state(&mut self) -> Result<(), String> {
        let g = self.gas.as_mut().ok_or("the solver has no gas")?;
        g.step_state(&mut self.dev);
        Ok(())
    }

    /// The gas's energy and density ([`GpuPbGas::step_energy`]) and the sums it leaves in `res`: returns the temperature's residual.
    pub(super) fn gas_energy(&mut self) -> Result<f64, String> {
        let controls = self.linear.scalar;
        let g = self.gas.as_mut().ok_or("the solver has no gas")?;
        g.step_energy(&mut self.dev, &controls)
    }

    /// Whether the solver carries a compressible gas.
    pub fn has_gas(&self) -> bool {
        self.gas.is_some()
    }

    /// The temperature of a gas run (read back).
    pub fn temperature(&self) -> Result<Vec<f64>, String> {
        self.gas.as_ref().ok_or("the solver has no gas")?.t.cells.download()
    }

    /// The density of a gas run over the reference density (read back).
    pub fn density_ratio(&self) -> Result<Vec<f64>, String> {
        self.gas.as_ref().ok_or("the solver has no gas")?.r.download()
    }

    /// What the last iteration's solve of the temperature reported (iterations and the residuals the method itself claims), `None` before the
    /// first iteration or without a gas.
    pub fn temperature_solve(&self) -> Option<SolveInfo> {
        self.gas.as_ref()?.last_solve
    }

    /// How many times BiCGStab has lost the thread on the temperature's equation and Jacobi sweeps have taken over from the start of that solve
    /// (see `GpuPbGas::solve_temperature`); 0 without a gas.
    pub fn temperature_sweep_falls(&self) -> usize {
        self.gas.as_ref().map_or(0, |g| g.sweep_falls)
    }

    /// The matrix of the temperature's equation as the last iteration solved it (under-relaxed, with its source), read back: the residual of the
    /// temperature against it is the check of the solve that does not rest on the method's own recurrence.
    pub fn temperature_matrix(&self) -> Result<LduMatrix, String> {
        self.gas.as_ref().ok_or("the solver has no gas")?.at.download()
    }

    /// The mass flux over the reference density through every face of a gas run (read back).
    pub fn mass_flux(&self) -> Result<Vec<f64>, String> {
        self.gas.as_ref().ok_or("the solver has no gas")?.mass.download()
    }
}
