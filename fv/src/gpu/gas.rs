//! The density-based compressible solver on the device: [`GpuGas`].
//!
//! [`Euler`](crate::compressible::Euler) (the Euler and the laminar Navier-Stokes equations of an ideal gas, with the explicit
//! three-stage Runge-Kutta scheme of Shu and Osher, a Riemann solver on every face, least-squares gradients with the limiter of
//! Barth and Jespersen or of Venkatakrishnan) step for step on a state that stays on the device. The kernels are in `gas.wgsl`;
//! they do the CPU's arithmetic operation for operation, a cell gathering its faces in increasing face order, so the 64-bit
//! results agree with the CPU's to round-off.
//!
//! # What is on the device and what is not
//!
//! The conserved variables of the cells (and with the k-ω model ρk and ρω) live on the device, in two buffers that take turns
//! (the state the step starts from and the state it makes) and a third that holds the first stage's result between the stages.
//! A step is one submission of all its kernels; the host reads back only a few numbers: the density residual's sum (as a
//! partial sum per workgroup) and the largest cell whose density or pressure is not positive and finite, and in transient
//! runs the smallest stable time step. The state itself ([`GpuGas::download`]) comes back only when the host asks for it:
//! to write a restart file, to make the scenes' fields or when the run falls back to the CPU.
//!
//! The host's [`Euler`] keeps the settings (the numerical scheme, the gas, the viscosity, the boundary conditions), the time and the
//! step counts; the device takes them from it when its plans are made, and makes them again when a setting that the plans depend
//! on has changed.
//!
//! # What the device does not run
//!
//! A viscosity law other than a constant, Sutherland's or a power law ([`GpuGas::blockers`] names them).

#![allow(clippy::needless_range_loop)]

use super::context::{read_staging_many, Precision};
use super::field::GpuArray;
use super::fvk::Role::*;
use super::fvops::{FvDevice, Plan, Step};
use super::geom::unpack;
use crate::compressible::turbulence::PRANDTL_T;
use crate::compressible::{Euler, FluxScheme, GasBc, GasError, Limiter, WallHeat};
use fluidcraft_case::gas::Viscosity;
use std::collections::HashMap;

// the constants of the shader (`SC_*` of gas.wgsl)
const SC_A: usize = 20;
const N_CONSTANTS: usize = 24;

/// The coefficients `a` of the three Runge-Kutta stages (`next = a u0 + (1 - a) (cur + dt / V r)`).
const STAGES: [f64; 3] = [0.0, 0.75, 1.0 / 3.0];

/// Why a step on the device failed.
#[derive(Clone, Debug, PartialEq)]
pub enum GasFailure {
    /// The density or the pressure of a cell is not positive or not finite: what the CPU reports as well. The state of the
    /// device is the one the step started from.
    Diverged(GasError),
    /// The device failed (an error of the driver, no memory left).
    Device(String),
}

impl From<String> for GasFailure {
    fn from(s: String) -> GasFailure {
        GasFailure::Device(s)
    }
}

impl std::fmt::Display for GasFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GasFailure::Diverged(e) => write!(f, "{e}"),
            GasFailure::Device(s) => write!(f, "{s}"),
        }
    }
}

/// What the plans are made for: the buffers that take turns, the limiter (0 first order, 1 Barth-Jespersen, 2 Venkatakrishnan) and
/// whether the time step is one for all cells (a run in time) or the cell's own (towards a steady state).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Key {
    parity: usize,
    order: u32,
    transient: bool,
}

/// The settings that the plans and the constants are made from; the plans are made again when any of them changes.
#[derive(Clone, Debug, PartialEq)]
struct Config {
    consts: Vec<f64>,
    scheme: u32,
    shock: bool,
    viscous: bool,
    eddy: bool,
}

/// The kernels of one step. `first` is everything for a run towards a steady state (the time steps, the three stages, the
/// copies of the numbers to read) and for a run in time the time steps; `second` is the three stages of a run in time.
struct Plans {
    first: Plan,
    second: Plan,
}

/// The density-based solver on the device.
pub struct GpuGas {
    dev: FvDevice,
    nc: usize,
    nf: usize,
    ni: usize,
    nb: usize,
    /// The workgroups of the reductions (a partial result per workgroup).
    groups: usize,
    /// The planes of the conserved variables: 5, and 7 with the k-ω model.
    ns: usize,
    /// The two states that take turns, and the one between the first and the last stage.
    state: [GpuArray; 2],
    mid: GpuArray,
    /// The primitive variables of the cells (rho u v w p T, and the shock flag).
    w: GpuArray,
    flag: GpuArray,
    /// The ghost states and the viscous boundary values of the boundary faces.
    bg: GpuArray,
    /// The conditions of the boundary faces.
    bct: GpuArray,
    /// The limited gradients of rho u v w p and their limiters.
    g: GpuArray,
    /// The unlimited gradients of u v w T.
    gv: GpuArray,
    /// The vectors from the owner's and from the neighbour's centre to the face centre.
    fd: GpuArray,
    /// The inverse least-squares matrices and the sizes of the cells.
    ls: GpuArray,
    /// The face fluxes.
    fl: GpuArray,
    /// The time steps of the cells.
    dt: GpuArray,
    /// The eddy viscosity of the stage and the one that sizes the time step.
    mu_t: GpuArray,
    mu_s: GpuArray,
    /// The global time step (entry 0).
    ctl: GpuArray,
    /// The partial results: the smallest time step, the sum of the squared density rates and the largest bad cell, per workgroup.
    mins: GpuArray,
    res: GpuArray,
    bad: GpuArray,
    /// Where the numbers to read are copied to.
    stage_a: wgpu::Buffer,
    stage_b: wgpu::Buffer,
    /// Which of the two states is the current one.
    parity: usize,
    config: Config,
    plans: HashMap<Key, Plans>,
}

fn limiter_order(l: Limiter) -> u32 {
    match l {
        Limiter::FirstOrder => 0,
        Limiter::BarthJespersen => 1,
        Limiter::Venkatakrishnan => 2,
    }
}

fn scheme_code(s: FluxScheme) -> u32 {
    match s {
        FluxScheme::Hllc => 0,
        FluxScheme::Hlle => 1,
        FluxScheme::Rusanov => 2,
        FluxScheme::AusmPlusUp => 3,
    }
}

/// The constants of the kernels (`sc` of gas.wgsl).
fn constants(e: &Euler) -> Vec<f64> {
    let g = &e.gas;
    let mut s = vec![0.0; N_CONSTANTS];
    s[0] = g.gamma;
    s[1] = g.gas_constant;
    s[2] = g.cp();
    if let Some(v) = &e.viscous {
        s[3] = v.prandtl;
        match v.mu {
            Viscosity::Constant { mu } => s[5] = mu,
            Viscosity::Sutherland { mu_ref, t_ref, s: sutherland } => {
                s[4] = 1.0;
                s[5] = mu_ref;
                s[6] = t_ref;
                s[7] = sutherland;
            }
            Viscosity::PowerLaw { mu_ref, t_ref, n } => {
                s[4] = 2.0;
                s[5] = mu_ref;
                s[6] = t_ref;
                s[7] = n;
            }
            _ => {}
        }
    }
    s[8] = PRANDTL_T;
    s[9] = e.settings.cfl;
    s[10] = e.settings.venkat_k;
    s[11] = e.length;
    s[12] = e.scales[0];
    s[13] = e.scales[1];
    s[14] = e.scales[2];
    s[15] = e.settings.shock_switch.unwrap_or(0.0);
    s
}

/// The conditions of the boundary faces as planes: the kind, the heat of a wall, six values.
fn conditions(e: &Euler) -> Vec<f64> {
    let ni = e.mesh.n_internal();
    let nb = e.mesh.mesh.n_faces() - ni;
    let mut v = vec![0.0; 8 * nb];
    for i in 0..nb {
        let Some(bc) = e.bcs[e.mesh.face_patch[i]] else { continue };
        let (kind, heat, vals): (f64, f64, [f64; 6]) = match bc {
            GasBc::FreeStream(w) => (1.0, 0.0, [w.rho, w.u[0], w.u[1], w.u[2], w.p, 0.0]),
            GasBc::Outflow => (2.0, 0.0, [0.0; 6]),
            GasBc::PressureOutlet { p } => (3.0, 0.0, [p, 0.0, 0.0, 0.0, 0.0, 0.0]),
            GasBc::StagnationInlet { p0, t0 } => (4.0, 0.0, [p0, t0, 0.0, 0.0, 0.0, 0.0]),
            GasBc::SlipWall => (5.0, 0.0, [0.0; 6]),
            GasBc::Wall { velocity, heat } => match heat {
                WallHeat::Adiabatic => (6.0, 0.0, [velocity[0], velocity[1], velocity[2], 0.0, 0.0, 0.0]),
                WallHeat::Temperature(t) => (6.0, 1.0, [velocity[0], velocity[1], velocity[2], t, 0.0, 0.0]),
                WallHeat::HeatFlux(q) => (6.0, 2.0, [velocity[0], velocity[1], velocity[2], q, 0.0, 0.0]),
            },
        };
        v[i] = kind;
        v[nb + i] = heat;
        for k in 0..6 {
            v[(2 + k) * nb + i] = vals[k];
        }
    }
    v
}

impl Config {
    fn of(e: &Euler) -> Config {
        Config {
            consts: constants(e),
            scheme: scheme_code(e.settings.flux),
            shock: e.settings.shock_switch.is_some() && matches!(e.settings.flux, FluxScheme::Hllc | FluxScheme::AusmPlusUp),
            viscous: e.viscous.is_some(),
            eddy: e.turbulence.is_some(),
        }
    }
}

impl GpuGas {
    /// What keeps `e` off the device: empty when it can run there.
    pub fn blockers(e: &Euler) -> Vec<String> {
        let mut why = Vec::new();
        if let Some(v) = &e.viscous {
            if !matches!(v.mu, Viscosity::Constant { .. } | Viscosity::Sutherland { .. } | Viscosity::PowerLaw { .. }) {
                why.push("the viscosity law is not a constant, Sutherland's law or a power law (the device has no tables, polynomials or kinetic theory of gases)".to_string());
            }
        }
        if e.turbulence.is_some() {
            why.push("the k-omega model is not on the device yet".to_string());
        }
        why
    }

    /// The solver on a device of its own, with the state of `e` on it. `prec` is the precision of the numbers on the device.
    pub fn new(e: &Euler, prec: Precision) -> Result<GpuGas, String> {
        let why = GpuGas::blockers(e);
        if !why.is_empty() {
            return Err(why.join("; "));
        }
        let dev = super::owned_fv(&e.mesh, prec)?;
        let ctx = dev.ctx.clone();
        let (nc, nf, ni) = (dev.n_cells(), dev.n_faces(), dev.n_internal());
        let nb = nf - ni;
        let groups = nc.div_ceil(256).max(1);
        let ns = 5;
        let arr = |label: &str, len: usize, comps: usize| GpuArray::new(&ctx, prec, label, len, comps);
        let state = [arr("gas-state-a", nc, ns)?, arr("gas-state-b", nc, ns)?];
        let mid = arr("gas-state-mid", nc, ns)?;
        let bytes = (groups * prec.bytes()) as u64;
        let gas = GpuGas {
            nc,
            nf,
            ni,
            nb,
            groups,
            ns,
            state,
            mid,
            w: arr("gas-w", nc, 7)?,
            flag: arr("gas-shock-flag", nc, 1)?,
            bg: arr("gas-boundary-ghosts", nb, 10)?,
            bct: arr("gas-boundary-conditions", nb, 8)?,
            g: arr("gas-gradients", nc, 20)?,
            gv: arr("gas-viscous-gradients", nc, 12)?,
            fd: arr("gas-face-vectors", nf, 6)?,
            ls: arr("gas-least-squares", nc, 10)?,
            fl: arr("gas-face-fluxes", nf, 7)?,
            dt: arr("gas-time-steps", nc, 1)?,
            mu_t: arr("gas-eddy-viscosity", nc, 1)?,
            mu_s: arr("gas-eddy-viscosity-stored", nc, 1)?,
            ctl: arr("gas-control", 4, 1)?,
            mins: arr("gas-min-partials", groups, 1)?,
            res: arr("gas-residual-partials", groups, 1)?,
            bad: arr("gas-bad-partials", groups, 1)?,
            stage_a: ctx.staging("gas-stage-a", bytes),
            stage_b: ctx.staging("gas-stage-b", bytes),
            parity: 0,
            config: Config::of(e),
            plans: HashMap::new(),
            dev,
        };
        gas.upload_static(e)?;
        gas.upload(e)?;
        Ok(gas)
    }

    /// The numbers the device holds for the whole run: the conditions of the boundary faces, the least-squares matrices, the vectors
    /// from the cell centres to the face centres.
    fn upload_static(&self, e: &Euler) -> Result<(), String> {
        let m = &e.mesh.mesh;
        let (nc, nf, ni) = (self.nc, self.nf, self.ni);
        self.bct.upload(&conditions(e))?;
        let mut ls = vec![0.0; 10 * nc];
        for c in 0..nc {
            for r in 0..3 {
                for k in 0..3 {
                    ls[(3 * r + k) * nc + c] = e.ls[c][r][k];
                }
            }
            ls[9 * nc + c] = e.size[c];
        }
        self.ls.upload(&ls)?;
        let (own, nbr) = (m.owner(), m.neighbour());
        let (fc, cc) = (m.face_centres(), m.cell_centres());
        let mut fd = vec![0.0; 6 * nf];
        for f in 0..nf {
            for k in 0..3 {
                fd[k * nf + f] = fc[f][k] - cc[own[f]][k];
                if f < ni {
                    fd[(3 + k) * nf + f] = fc[f][k] - cc[nbr[f]][k];
                }
            }
        }
        self.fd.upload(&fd)?;
        Ok(())
    }

    /// Put the state of `e` on the device (as the current state).
    pub fn upload(&self, e: &Euler) -> Result<(), String> {
        let nc = self.nc;
        let mut data = vec![0.0; self.ns * nc];
        for c in 0..nc {
            for k in 0..5 {
                data[k * nc + c] = e.cons[c][k];
            }
        }
        self.state[self.parity].upload(&data)
    }

    /// Read the state of the device into `e` (the conserved variables, the host's copy of the numbers the stage works on).
    pub fn download(&self, e: &mut Euler) -> Result<(), String> {
        let nc = self.nc;
        let data = self.state[self.parity].download()?;
        for c in 0..nc {
            for k in 0..5 {
                e.cons[c][k] = data[k * nc + c];
            }
        }
        Ok(())
    }

    /// The precision of the numbers on the device.
    pub fn precision(&self) -> Precision {
        self.dev.prec
    }

    /// The name of the adapter the solver runs on.
    pub fn adapter(&self) -> String {
        self.dev.ctx.adapter_name.clone()
    }

    // ---- the plans ------------------------------------------------------------------------------------------------------------

    fn dispatch(&self, kernel: &'static str, geo: &[super::fvk::Role], io: &[(super::fvk::Role, &wgpu::Buffer)], scalars: &[f64], ints: &[u32], threads: usize) -> Result<Step, String> {
        Ok(Step::Dispatch(self.dev.op(kernel, geo, io, scalars, ints, threads)?))
    }

    /// The kernels of the primitive variables and of the time steps of the state `cur`.
    fn dt_steps(&self, cur: &GpuArray, config: &Config) -> Result<Vec<Step>, String> {
        let sc = &config.consts;
        Ok(vec![
            self.dispatch("k_gas_prim", &[], &[(Ie, &cur.buf), (Oa, &self.w.buf)], sc, &[], self.nc)?,
            self.dispatch(
                "k_gas_dt",
                &[Cst, Cfc, Sf, Vol],
                &[(Ia, &self.w.buf), (Ig, &self.bct.buf), (Ih, &self.mu_s.buf), (Oa, &self.dt.buf), (Ob, &self.mins.buf)],
                sc,
                &[0, 0, 0, config.viscous as u32, config.eddy as u32],
                self.nc,
            )?,
        ])
    }

    /// The kernels of one Runge-Kutta stage from the state `cur` (its primitive variables are in `w` when `have_prim`) to `out`.
    #[allow(clippy::too_many_arguments)]
    fn stage_steps(&self, config: &Config, key: Key, cur: &GpuArray, u0: &GpuArray, out: &GpuArray, a: f64, first_stage: bool, have_prim: bool) -> Result<Vec<Step>, String> {
        let sc = &config.consts;
        let mut steps = Vec::new();
        if !have_prim {
            steps.push(self.dispatch("k_gas_prim", &[], &[(Ie, &cur.buf), (Oa, &self.w.buf)], sc, &[], self.nc)?);
        }
        steps.push(self.dispatch("k_gas_bface", &[Own, Sf, Dlt], &[(Ia, &self.w.buf), (Ig, &self.bct.buf), (Oa, &self.bg.buf)], sc, &[], self.nb)?);
        if key.order > 0 {
            steps.push(self.dispatch(
                "k_gas_grad",
                &[Cst, Cfc, Own, Nbr, Dlt],
                &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Ii, &self.fd.buf), (Ij, &self.ls.buf), (Oa, &self.g.buf)],
                sc,
                &[key.order],
                self.nc,
            )?);
        }
        if config.shock {
            steps.push(self.dispatch("k_gas_shock_at", &[Cst, Cfc, Own, Nbr], &[(Ia, &self.w.buf), (Oa, &self.flag.buf)], sc, &[], self.nc)?);
            steps.push(self.dispatch("k_gas_shock", &[Cst, Cfc, Own, Nbr], &[(Ib, &self.flag.buf), (Oa, &self.w.buf)], sc, &[], self.nc)?);
        }
        if config.viscous {
            steps.push(self.dispatch(
                "k_gas_vgrad",
                &[Cst, Cfc, Own, Nbr, Dlt],
                &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Ij, &self.ls.buf), (Oa, &self.gv.buf)],
                sc,
                &[],
                self.nc,
            )?);
        }
        steps.push(self.dispatch(
            "k_gas_flux",
            &[Own, Nbr, Sf, Dlt],
            &[
                (Ia, &self.w.buf),
                (Ib, &self.bg.buf),
                (Ic, &self.g.buf),
                (Id, &self.gv.buf),
                (Ig, &self.bct.buf),
                (Ih, &self.mu_t.buf),
                (Ii, &self.fd.buf),
                (Oa, &self.fl.buf),
            ],
            sc,
            &[(key.order > 0) as u32, config.shock as u32, config.scheme, config.viscous as u32, config.eddy as u32],
            self.nf,
        )?);
        let mut sc_a = sc.clone();
        sc_a[SC_A] = a;
        steps.push(self.dispatch(
            "k_gas_update",
            &[Cst, Cfc, Own, Vol],
            &[
                (Ie, &cur.buf),
                (Ig, &u0.buf),
                (Ih, &self.dt.buf),
                (Ii, &self.ctl.buf),
                (Ik, &self.fl.buf),
                (Oa, &out.buf),
                (Ob, &self.res.buf),
                (Oc, &self.bad.buf),
            ],
            &sc_a,
            &[key.transient as u32, (first_stage && !key.transient) as u32],
            self.nc,
        )?);
        Ok(steps)
    }

    /// The plans of `key`.
    fn make_plans(&self, key: Key) -> Result<Plans, String> {
        let config = &self.config;
        let u0 = &self.state[key.parity];
        let next = &self.state[1 - key.parity];
        let mut stages = Plan::new();
        stages.push(Step::Clear(self.bad.buf.clone()));
        let routes: [(&GpuArray, &GpuArray); 3] = [(u0, next), (next, &self.mid), (&self.mid, next)];
        for (s, (cur, out)) in routes.into_iter().enumerate() {
            for st in self.stage_steps(config, key, cur, u0, out, STAGES[s], s == 0, s == 0)? {
                stages.push(st);
            }
        }
        let bytes = (self.groups * self.dev.prec.bytes()) as u64;
        let mut dt = Plan::new();
        for st in self.dt_steps(u0, config)? {
            dt.push(st);
        }
        if key.transient {
            dt.push(Step::Copy { src: self.mins.buf.clone(), dst: self.stage_a.clone(), bytes });
            stages.push(Step::Copy { src: self.bad.buf.clone(), dst: self.stage_b.clone(), bytes });
            Ok(Plans { first: dt, second: stages })
        } else {
            stages.push(Step::Copy { src: self.res.buf.clone(), dst: self.stage_a.clone(), bytes });
            stages.push(Step::Copy { src: self.bad.buf.clone(), dst: self.stage_b.clone(), bytes });
            dt.extend(&stages);
            Ok(Plans { first: dt, second: Plan::new() })
        }
    }

    /// Take the settings of `e` and make the plans again if one they depend on has changed; make the plans of `key`.
    fn prepare(&mut self, e: &Euler, transient: bool) -> Result<Key, String> {
        let config = Config::of(e);
        if config != self.config {
            self.config = config;
            self.plans.clear();
        }
        let key = Key { parity: self.parity, order: limiter_order(e.settings.limiter), transient };
        if !self.plans.contains_key(&key) {
            let plans = self.dev.ctx.guarded(|| self.make_plans(key))?;
            self.plans.insert(key, plans);
        }
        Ok(key)
    }

    /// The numbers the step's kernels left in the partial results: the sum of the squared density rates and the largest bad cell
    /// (0: none, else its number + 1).
    fn read_partials(&self, residual: bool) -> Result<(f64, usize), String> {
        let bytes = self.groups * self.dev.prec.bytes();
        let out = read_staging_many(&self.dev.ctx, &[(&self.stage_a, bytes), (&self.stage_b, bytes)])?;
        let sum = if residual { unpack(self.dev.prec, &out[0]).iter().sum() } else { 0.0 };
        let bad = unpack(self.dev.prec, &out[1]).iter().fold(0.0f64, |m, &x| m.max(x));
        Ok((sum, bad as usize))
    }

    fn bad_cell(e: &Euler, bad: usize) -> GasFailure {
        GasFailure::Diverged(GasError::Diverged { cell: bad - 1, time: e.time })
    }

    // ---- stepping -------------------------------------------------------------------------------------------------------------

    /// One iteration towards a steady state with a local time step per cell (`Euler::iterate`): returns the density residual.
    pub fn iterate(&mut self, e: &mut Euler) -> Result<f64, GasFailure> {
        let key = self.prepare(e, false)?;
        let nc = self.nc;
        let (sum, bad) = {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.first);
                self.read_partials(true)
            })?
        };
        if bad > 0 {
            return Err(GpuGas::bad_cell(e, bad));
        }
        self.parity = 1 - self.parity;
        e.steps += 1;
        Ok((sum / nc as f64).sqrt())
    }

    /// One step in time, not past `t_end` (`Euler::step`): the largest stable time step of all the cells, or the rest of the time.
    /// Returns the step taken.
    pub fn step(&mut self, e: &mut Euler, t_end: f64) -> Result<f64, GasFailure> {
        let key = self.prepare(e, true)?;
        let dt_min = {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.first);
                let bytes = self.groups * self.dev.prec.bytes();
                let out = read_staging_many(&self.dev.ctx, &[(&self.stage_a, bytes)])?;
                Ok(unpack(self.dev.prec, &out[0]).iter().fold(f64::INFINITY, |m, &x| m.min(x)))
            })?
        };
        let dt = dt_min.min(t_end - e.time);
        self.ctl.upload(&[dt, 0.0, 0.0, 0.0])?;
        let (_, bad) = {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.second);
                self.read_partials(false)
            })?
        };
        if bad > 0 {
            return Err(GpuGas::bad_cell(e, bad));
        }
        self.parity = 1 - self.parity;
        e.steps += 1;
        e.time += dt;
        Ok(dt)
    }

    /// The largest stable time step of each cell at the current state, s (`Euler::local_time_steps`).
    pub fn local_time_steps(&mut self, e: &Euler) -> Result<Vec<f64>, String> {
        let key = self.prepare(e, true)?;
        {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.first);
                self.dev.wait();
                Ok(())
            })?;
        }
        self.dt.download()
    }

    /// The primitive variables of the current state as planes of cells (rho, u, v, w, p, T, and the shock flag of the last stage): the
    /// device's own, for comparing with the host's.
    pub fn primitives(&self) -> Result<Vec<f64>, String> {
        self.w.download()
    }

    /// The face fluxes of the last stage as planes of faces (the five conserved ones, the viscous flux taken off).
    pub fn face_fluxes(&self) -> Result<Vec<f64>, String> {
        self.fl.download()
    }

    /// The limited gradients of rho, u, v, w, p (planes `3 k + i`) and the five limiters (planes 15 .. 19) of the last stage.
    pub fn gradients(&self) -> Result<Vec<f64>, String> {
        self.g.download()
    }
}
