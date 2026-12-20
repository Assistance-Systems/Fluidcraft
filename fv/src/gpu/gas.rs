//! The density-based compressible solver on the device: [`GpuGas`].
//!
//! [`Euler`](crate::compressible::Euler) (the Euler and the laminar Navier-Stokes equations of an ideal gas, with the explicit
//! three-stage Runge-Kutta scheme of Shu and Osher, a Riemann solver on every face, least-squares gradients with the limiter of
//! Barth and Jespersen or of Venkatakrishnan, and Menter's k-ω SST model of the turbulent flow) step for step on a state that stays on
//! the device. The kernels are in `gas.wgsl`; they do the CPU's arithmetic operation for operation, a cell gathering its faces in
//! increasing face order, so the 64-bit results agree with the CPU's to round-off.
//!
//! # What is on the device and what is not
//!
//! The conserved variables of the cells (and with the k-ω model ρk and ρω) live on the device, in two buffers that take turns
//! (the state the step starts from and the state it makes) and a third that holds the first stage's result between the stages.
//! A step is one submission of all its kernels; the host reads back only a few numbers: the density residual's sum (as a
//! partial sum per workgroup) and the largest cell whose density or pressure is not positive and finite, and in runs in time the
//! step taken (the smallest stable time step of the cells, found on the device). The state itself ([`GpuGas::download`]) comes back
//! only when the host asks for it: to write a restart file, to make the scenes' fields or when the run falls back to the CPU.
//!
//! What the run reads of the state every step (the forces) is the pressure of the cells by the boundary faces and what a wall does besides
//! pushing on its faces (shear, heat, temperature): the device makes them from the state ([`GpuGas::wall_data`], one number per boundary
//! face that carries flux: the front and back faces of a 2D mesh, which are most of its boundary faces, are left out) and the host reads
//! only those.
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
use super::fvk::Role;
use super::fvk::Role::*;
use super::fvops::{FvDevice, Op, Plan, Step};
use super::geom::unpack;
use crate::compressible::turbulence::PRANDTL_T;
use crate::compressible::{Cons, Euler, FluxScheme, GasBc, GasError, Limiter, WallHeat, WallLoad};
use fluidcraft_case::gas::Viscosity;
use std::collections::HashMap;
use std::sync::Arc;

// the constants of the shader (`SC_*` of gas.wgsl)
const SC_FLOOR_K: usize = 16;
const SC_FLOOR_W: usize = 17;
const SC_A: usize = 20;
const SC_TREM: usize = 21;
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

/// The kernels of a step. `run` is the whole step: for a run towards a steady state the time steps, the three stages and the
/// copies of the numbers to read; for a run in time also the global time step. `dt_only` is the primitive variables and the time
/// steps of the state alone. `trem` are the ops that take the time left of a step in time (their constants change from step to step).
struct Plans {
    run: Plan,
    dt_only: Plan,
    trem: Vec<Op>,
}

/// The arrays of the k-omega model.
struct SstArrays {
    /// k and omega of the cells.
    spec: GpuArray,
    /// What the boundary faces give k and omega.
    given: GpuArray,
    /// The diffusivities of the two equations in the cells.
    gm: GpuArray,
    /// The sources and sinks, the wall distance and the wall cells (see gas.wgsl).
    cl: GpuArray,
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
    /// The arrays of the k-ω model.
    sst: Option<SstArrays>,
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
    /// The unlimited gradients of u v w T (and of k and ω).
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
    /// The boundary faces the loads are made for (the ones that carry flux), by their numbers (the face less the internal faces), and the
    /// loads on them (see `k_gas_wall`): `nlist` of each.
    listed: GpuArray,
    wl: GpuArray,
    nlist: usize,
    /// The place of each boundary face in that list, `NOT_LISTED` where it is not in it.
    slot: Arc<Vec<u32>>,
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
    /// The kernels of the loads on the boundary faces, for each of the two states that take turns.
    loads: HashMap<usize, Plan>,
}

/// What the device holds, copied to the host: the conserved variables of the cells and, with the k-ω model, ρk and ρω and the eddy
/// viscosity that sizes the next time step.
#[derive(Clone, Debug, PartialEq)]
pub struct Snapshot {
    pub cons: Vec<Cons>,
    pub turbulence: Option<(Vec<[f64; 2]>, Vec<f64>)>,
}

/// A boundary face that is not in the list of the loads (a front or back face of a 2D mesh).
const NOT_LISTED: u32 = u32::MAX;

/// What the run reads of the state every step ([`GpuGas::wall_data`]): for each boundary face that carries flux the pressure of the cell
/// by it and, on a wall, what the gas does to it besides pushing on it. The front and back faces of a 2D mesh, which are most of its
/// boundary faces, carry no flux and are not in it.
#[derive(Clone, Debug, PartialEq)]
pub struct WallData {
    slot: Arc<Vec<u32>>,
    pressure: Vec<f64>,
    loads: Vec<Option<WallLoad>>,
}

impl WallData {
    /// Whether boundary face `b` (the face less the internal faces) is one the numbers are made for.
    pub fn has(&self, b: usize) -> bool {
        self.slot[b] != NOT_LISTED
    }

    /// The pressure of the cell by boundary face `b` (the face less the internal faces), Pa; NaN where the face carries no flux.
    pub fn pressure(&self, b: usize) -> f64 {
        match self.slot[b] {
            NOT_LISTED => f64::NAN,
            j => self.pressure[j as usize],
        }
    }

    /// [`Euler::boundary_loads`] of boundary face `b`: what the gas does to it besides pushing on it; None where the face is no wall.
    pub fn load(&self, b: usize) -> Option<WallLoad> {
        match self.slot[b] {
            NOT_LISTED => None,
            j => self.loads[j as usize],
        }
    }
}

/// The boundary faces that carry flux (not the front and back faces of a 2D mesh), by the number of the face less the internal faces.
fn listed_faces(e: &Euler) -> Vec<usize> {
    let nb = e.mesh.mesh.n_faces() - e.mesh.n_internal();
    (0..nb).filter(|&i| e.bcs[e.mesh.face_patch[i]].is_some()).collect()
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
    if let Some(t) = &e.turbulence {
        s[SC_FLOOR_K] = t.floor[0];
        s[SC_FLOOR_W] = t.floor[1];
    }
    s[SC_TREM] = 1e30;
    s
}

/// The conditions of the boundary faces as planes: the kind, the heat of a wall, six values, and where the k-ω model brings gas in
/// through the face its k and ω.
fn conditions(e: &Euler) -> Vec<f64> {
    let ni = e.mesh.n_internal();
    let nb = e.mesh.mesh.n_faces() - ni;
    let mut v = vec![0.0; 11 * nb];
    for i in 0..nb {
        let patch = e.mesh.face_patch[i];
        let Some(bc) = e.bcs[patch] else { continue };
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
        if let Some(inflow) = e.turbulence.as_ref().and_then(|t| t.inflow[patch]) {
            v[8 * nb + i] = 1.0;
            v[9 * nb + i] = inflow.k;
            v[10 * nb + i] = inflow.omega;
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
        let eddy = e.turbulence.is_some();
        let ns = if eddy { 7 } else { 5 };
        let arr = |label: &str, len: usize, comps: usize| GpuArray::new(&ctx, prec, label, len, comps);
        let state = [arr("gas-state-a", nc, ns)?, arr("gas-state-b", nc, ns)?];
        let mid = arr("gas-state-mid", nc, ns)?;
        let sst = if eddy {
            Some(SstArrays { spec: arr("gas-sst-spec", nc, 2)?, given: arr("gas-sst-given", nb, 3)?, gm: arr("gas-sst-diffusivity", nc, 2)?, cl: arr("gas-sst-closure", nc, 7)? })
        } else {
            None
        };
        let bytes = (groups * prec.bytes()) as u64;
        let listed = listed_faces(e);
        if prec == Precision::F32 && nb >= 1 << 24 {
            return Err("there are too many boundary faces to number them in 32-bit numbers".to_string());
        }
        let mut slot = vec![NOT_LISTED; nb];
        for (j, &i) in listed.iter().enumerate() {
            slot[i] = j as u32;
        }
        let nlist = listed.len();
        let gas = GpuGas {
            nc,
            nf,
            ni,
            nb,
            groups,
            ns,
            sst,
            state,
            mid,
            w: arr("gas-w", nc, 7)?,
            flag: arr("gas-shock-flag", nc, 1)?,
            bg: arr("gas-boundary-ghosts", nb, 10)?,
            bct: arr("gas-boundary-conditions", nb, 11)?,
            g: arr("gas-gradients", nc, 20)?,
            gv: arr("gas-viscous-gradients", nc, if eddy { 18 } else { 12 })?,
            fd: arr("gas-face-vectors", nf, 6)?,
            ls: arr("gas-least-squares", nc, 10)?,
            fl: arr("gas-face-fluxes", nf, 7)?,
            dt: arr("gas-time-steps", nc, 1)?,
            mu_t: arr("gas-eddy-viscosity", nc, 1)?,
            mu_s: arr("gas-eddy-viscosity-stored", nc, 1)?,
            listed: arr("gas-wall-faces", nlist.max(1), 1)?,
            wl: arr("gas-wall-loads", nlist.max(1), 7)?,
            nlist,
            slot: Arc::new(slot),
            ctl: arr("gas-control", 4, 1)?,
            mins: arr("gas-min-partials", groups, 1)?,
            res: arr("gas-residual-partials", groups, 1)?,
            bad: arr("gas-bad-partials", groups, 1)?,
            stage_a: ctx.staging("gas-stage-a", bytes.max(8)),
            stage_b: ctx.staging("gas-stage-b", bytes),
            parity: 0,
            config: Config::of(e),
            plans: HashMap::new(),
            loads: HashMap::new(),
            dev,
        };
        gas.upload_static(e)?;
        gas.upload(e)?;
        Ok(gas)
    }

    /// The numbers the device holds for the whole run: the conditions of the boundary faces, the least-squares matrices, the vectors
    /// from the cell centres to the face centres, the wall distance and the wall cells of the k-ω model.
    fn upload_static(&self, e: &Euler) -> Result<(), String> {
        let m = &e.mesh.mesh;
        let (nc, nf, ni) = (self.nc, self.nf, self.ni);
        self.bct.upload(&conditions(e))?;
        let mut list: Vec<f64> = listed_faces(e).iter().map(|&i| i as f64).collect();
        if list.is_empty() {
            list.push(0.0);
        }
        self.listed.upload(&list)?;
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
        if let (Some(sst), Some(t)) = (&self.sst, &e.turbulence) {
            let mut cl = vec![0.0; 7 * nc];
            for c in 0..nc {
                cl[4 * nc + c] = t.distance[c];
            }
            for w in &t.walls {
                cl[5 * nc + w.cell] = if w.wall_temperature.is_some() { 2.0 } else { 1.0 };
                cl[6 * nc + w.cell] = w.wall_temperature.unwrap_or(0.0);
            }
            sst.cl.upload(&cl)?;
        }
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
        if let Some(t) = &e.turbulence {
            for c in 0..nc {
                data[5 * nc + c] = t.q[c][0];
                data[6 * nc + c] = t.q[c][1];
            }
            self.mu_s.upload(&t.mu_t)?;
        }
        self.state[self.parity].upload(&data)
    }

    /// The state of the device, copied to the host.
    pub fn snapshot(&self) -> Result<Snapshot, String> {
        let nc = self.nc;
        let data = self.state[self.parity].download()?;
        let cons = (0..nc).map(|c| std::array::from_fn(|k| data[k * nc + c])).collect();
        let turbulence = match &self.sst {
            Some(_) => Some(((0..nc).map(|c| [data[5 * nc + c], data[6 * nc + c]]).collect(), self.mu_s.download()?)),
            None => None,
        };
        Ok(Snapshot { cons, turbulence })
    }

    /// Read the state of the device into `e` (the conserved variables, with the k-ω model ρk, ρω and the eddy viscosity that sizes the
    /// next time step): the host's copy of what the device holds.
    pub fn download(&self, e: &mut Euler) -> Result<(), String> {
        let snap = self.snapshot()?;
        e.cons = snap.cons;
        if let (Some(t), Some((q, mu_t))) = (e.turbulence.as_mut(), snap.turbulence) {
            t.q = q;
            t.mu_t = mu_t;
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

    fn dispatch(&self, kernel: &'static str, geo: &[Role], io: &[(Role, &wgpu::Buffer)], scalars: &[f64], ints: &[u32], threads: usize) -> Result<Step, String> {
        Ok(Step::Dispatch(self.dev.op(kernel, geo, io, scalars, ints, threads)?))
    }

    /// The kernels of the primitive variables and of the time steps of the state `cur`; for a run in time also the global time step
    /// (its op is returned: it takes the time left of the step).
    fn dt_steps(&self, cur: &GpuArray, config: &Config, global: bool) -> Result<(Vec<Step>, Option<Op>), String> {
        let sc = &config.consts;
        let mut steps = vec![
            self.dispatch("k_gas_prim", &[], &[(Ie, &cur.buf), (Oa, &self.w.buf)], sc, &[], self.nc)?,
            self.dispatch(
                "k_gas_dt",
                &[Cst, Cfc, Sf, Vol],
                &[(Ia, &self.w.buf), (Ig, &self.bct.buf), (Ih, &self.mu_s.buf), (Oa, &self.dt.buf), (Ob, &self.mins.buf)],
                sc,
                &[0, 0, 0, config.viscous as u32, config.eddy as u32],
                self.nc,
            )?,
        ];
        let mut trem = None;
        if global {
            let op = self.dev.op("k_gas_dt_global", &[], &[(Ia, &self.mins.buf), (Oa, &self.ctl.buf)], sc, &[self.groups as u32], 256)?;
            trem = Some(op.clone());
            steps.push(Step::Dispatch(op));
        }
        Ok((steps, trem))
    }

    /// The kernels of one Runge-Kutta stage from the state `cur` to `out` (the first stage's primitive variables are the time
    /// steps' already).
    #[allow(clippy::too_many_arguments)]
    fn stage_steps(&self, config: &Config, key: Key, cur: &GpuArray, u0: &GpuArray, out: &GpuArray, a: f64, first_stage: bool) -> Result<Vec<Step>, String> {
        let sc = &config.consts;
        let bytes = (self.nc * self.dev.prec.bytes()) as u64;
        let mut steps = Vec::new();
        if !first_stage {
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
        if let Some(t) = &self.sst {
            steps.push(self.dispatch("k_gas_sst_spec", &[], &[(Ie, &cur.buf), (Ia, &self.w.buf), (Il, &t.cl.buf), (Oa, &t.spec.buf)], sc, &[], self.nc)?);
            steps.push(self.dispatch(
                "k_gas_sst_given",
                &[Own, Sf],
                &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Ic, &t.spec.buf), (Ig, &self.bct.buf), (Oa, &t.given.buf)],
                sc,
                &[],
                self.nb,
            )?);
            steps.push(self.dispatch(
                "k_gas_sst_grad",
                &[Cst, Cfc, Own, Nbr, Dlt],
                &[(Ia, &t.spec.buf), (Ib, &t.given.buf), (Ij, &self.ls.buf), (Oa, &self.gv.buf)],
                sc,
                &[],
                self.nc,
            )?);
            steps.push(self.dispatch(
                "k_gas_sst_cell",
                &[Cst, Cfc, Own, Nbr, Wt],
                &[(Ia, &self.w.buf), (Ib, &t.spec.buf), (Id, &self.gv.buf), (Oa, &self.mu_t.buf), (Ob, &t.gm.buf), (Oc, &t.cl.buf)],
                sc,
                &[],
                self.nc,
            )?);
            if first_stage {
                // the eddy viscosity at the start of the step sizes the next time step
                steps.push(Step::Copy { src: self.mu_t.buf.clone(), dst: self.mu_s.buf.clone(), bytes });
            }
        }
        steps.push(self.dispatch(
            "k_gas_flux",
            &[Own, Nbr, Sf, Dlt],
            &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Ic, &self.g.buf), (Id, &self.gv.buf), (Ig, &self.bct.buf), (Ih, &self.mu_t.buf), (Ii, &self.fd.buf), (Oa, &self.fl.buf)],
            sc,
            &[(key.order > 0) as u32, config.shock as u32, config.scheme, config.viscous as u32, config.eddy as u32],
            self.nf,
        )?);
        if let Some(t) = &self.sst {
            steps.push(self.dispatch(
                "k_gas_sst_flux",
                &[Own, Nbr, Sf, Dlt, Wt],
                &[(Ib, &t.spec.buf), (Ic, &t.gm.buf), (Id, &self.gv.buf), (Ie, &t.given.buf), (Ig, &self.bg.buf), (Ih, &t.cl.buf), (Oa, &self.fl.buf)],
                sc,
                &[],
                self.nf,
            )?);
        }
        let mut sc_a = sc.clone();
        sc_a[SC_A] = a;
        steps.push(self.dispatch(
            "k_gas_update",
            &[Cst, Cfc, Own, Vol],
            &[(Ie, &cur.buf), (Ig, &u0.buf), (Ih, &self.dt.buf), (Ii, &self.ctl.buf), (Ik, &self.fl.buf), (Oa, &out.buf), (Ob, &self.res.buf), (Oc, &self.bad.buf)],
            &sc_a,
            &[key.transient as u32, (first_stage && !key.transient) as u32],
            self.nc,
        )?);
        if let Some(t) = &self.sst {
            steps.push(self.dispatch(
                "k_gas_sst_update",
                &[Cst, Cfc, Own, Vol],
                &[(Ie, &cur.buf), (Ig, &u0.buf), (Ih, &self.dt.buf), (Ii, &self.ctl.buf), (Ik, &self.fl.buf), (Il, &t.cl.buf), (Oa, &out.buf), (Oc, &self.bad.buf)],
                &sc_a,
                &[key.transient as u32],
                self.nc,
            )?);
        }
        Ok(steps)
    }

    /// The plans of `key`.
    fn make_plans(&self, key: Key) -> Result<Plans, String> {
        let config = &self.config;
        let u0 = &self.state[key.parity];
        let next = &self.state[1 - key.parity];
        let prec_bytes = self.dev.prec.bytes() as u64;
        let bytes = self.groups as u64 * prec_bytes;
        let (dt_steps, trem) = self.dt_steps(u0, config, key.transient)?;
        // the plan of the time steps alone has its own global-step op, with no end of the time
        let (only_steps, _) = self.dt_steps(u0, config, key.transient)?;
        let mut dt_only = Plan::new();
        for st in only_steps {
            dt_only.push(st);
        }
        let mut run = Plan::new();
        for st in dt_steps {
            run.push(st);
        }
        run.push(Step::Clear(self.bad.buf.clone()));
        let routes: [(&GpuArray, &GpuArray); 3] = [(u0, next), (next, &self.mid), (&self.mid, next)];
        for (s, (cur, out)) in routes.into_iter().enumerate() {
            for st in self.stage_steps(config, key, cur, u0, out, STAGES[s], s == 0)? {
                run.push(st);
            }
        }
        if key.transient {
            run.push(Step::Copy { src: self.ctl.buf.clone(), dst: self.stage_a.clone(), bytes: prec_bytes });
        } else {
            run.push(Step::Copy { src: self.res.buf.clone(), dst: self.stage_a.clone(), bytes });
        }
        run.push(Step::Copy { src: self.bad.buf.clone(), dst: self.stage_b.clone(), bytes });
        Ok(Plans { run, dt_only, trem: trem.into_iter().collect() })
    }

    /// Take the settings of `e`, and drop the plans if one they depend on has changed.
    fn refresh_config(&mut self, e: &Euler) {
        let config = Config::of(e);
        if config != self.config {
            self.config = config;
            self.plans.clear();
            self.loads.clear();
        }
    }

    /// Take the settings of `e` and make the plans again if one they depend on has changed; make the plans of `key`.
    fn prepare(&mut self, e: &Euler, transient: bool) -> Result<Key, String> {
        self.refresh_config(e);
        let key = Key { parity: self.parity, order: limiter_order(e.settings.limiter), transient };
        if !self.plans.contains_key(&key) {
            let plans = self.dev.ctx.guarded(|| self.make_plans(key))?;
            self.plans.insert(key, plans);
        }
        Ok(key)
    }

    /// The numbers the step's kernels left behind: the sum of the squared density rates (steady) or the time step taken (in time),
    /// and the largest bad cell (0: none, else its number + 1).
    fn read_partials(&self, transient: bool) -> Result<(f64, usize), String> {
        let prec = self.dev.prec;
        let bytes = self.groups * prec.bytes();
        let first = if transient { prec.bytes() } else { bytes };
        let out = read_staging_many(&self.dev.ctx, &[(&self.stage_a, first), (&self.stage_b, bytes)])?;
        let a = unpack(prec, &out[0]);
        let value = if transient { a[0] } else { a.iter().sum() };
        let bad = unpack(prec, &out[1]).iter().fold(0.0f64, |m, &x| m.max(x));
        Ok((value, bad as usize))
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
                self.dev.run(&plans.run);
                self.read_partials(false)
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
    /// Returns the step taken. The whole step, the choice of its length included, is one submission.
    pub fn step(&mut self, e: &mut Euler, t_end: f64) -> Result<f64, GasFailure> {
        let key = self.prepare(e, true)?;
        let mut consts = self.config.consts.clone();
        consts[SC_TREM] = t_end - e.time;
        let (dt, bad) = {
            let plans = &self.plans[&key];
            for op in &plans.trem {
                op.set_scalars(&consts);
            }
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.run);
                self.read_partials(true)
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
        let key = self.prepare(e, false)?;
        {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.dt_only);
                self.dev.wait();
                Ok(())
            })?;
        }
        self.dt.download()
    }

    /// The largest stable time step of all the cells at the current state, s: what a step in time takes.
    pub fn min_time_step(&mut self, e: &Euler) -> Result<f64, String> {
        let key = self.prepare(e, true)?;
        {
            let plans = &self.plans[&key];
            self.dev.ctx.guarded(|| {
                self.dev.run(&plans.dt_only);
                self.dev.wait();
                Ok(())
            })?;
        }
        Ok(self.ctl.download()?[0])
    }

    /// The kernels that make the loads on the boundary faces from the current state: its primitive variables, the boundary values, with
    /// viscous flow the gradients, and the loads themselves.
    fn make_loads_plan(&self) -> Result<Plan, String> {
        let config = &self.config;
        let sc = &config.consts;
        let cur = &self.state[self.parity];
        let mut plan = Plan::new();
        plan.push(self.dispatch("k_gas_prim", &[], &[(Ie, &cur.buf), (Oa, &self.w.buf)], sc, &[], self.nc)?);
        plan.push(self.dispatch("k_gas_bface", &[Own, Sf, Dlt], &[(Ia, &self.w.buf), (Ig, &self.bct.buf), (Oa, &self.bg.buf)], sc, &[], self.nb)?);
        if config.viscous {
            plan.push(self.dispatch(
                "k_gas_vgrad",
                &[Cst, Cfc, Own, Nbr, Dlt],
                &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Ij, &self.ls.buf), (Oa, &self.gv.buf)],
                sc,
                &[],
                self.nc,
            )?);
        }
        plan.push(self.dispatch(
            "k_gas_wall",
            &[Own, Sf, Dlt],
            &[(Ia, &self.w.buf), (Ib, &self.bg.buf), (Id, &self.gv.buf), (Ie, &self.listed.buf), (Ig, &self.bct.buf), (Ih, &self.mu_s.buf), (Oa, &self.wl.buf)],
            sc,
            &[0, 0, 0, config.viscous as u32, 0],
            self.nlist,
        )?);
        Ok(plan)
    }

    /// What the forces need of the current state: the pressure of the cell by each boundary face and what a wall face gets besides the
    /// pressure ([`Euler::boundary_loads`]). Only these numbers, one set per boundary face that carries flux, come back to the host.
    pub fn wall_data(&mut self, e: &Euler) -> Result<WallData, String> {
        self.refresh_config(e);
        if !self.loads.contains_key(&self.parity) {
            let plan = self.dev.ctx.guarded(|| self.make_loads_plan())?;
            self.loads.insert(self.parity, plan);
        }
        let plan = &self.loads[&self.parity];
        self.dev.ctx.guarded(|| {
            self.dev.run(plan);
            self.dev.wait();
            Ok(())
        })?;
        let m = self.nlist;
        let d = self.wl.download()?;
        let loads =
            (0..m).map(|j| (d[6 * m + j] > 0.5).then(|| WallLoad { shear: [d[m + j], d[2 * m + j], d[3 * m + j]], heat: d[4 * m + j], temperature: d[5 * m + j] })).collect();
        Ok(WallData { slot: self.slot.clone(), pressure: d[..m].to_vec(), loads })
    }

    /// The primitive variables of the current state as planes of cells (rho, u, v, w, p, T, and the shock flag of the last stage): the
    /// device's own, for comparing with the host's.
    pub fn primitives(&self) -> Result<Vec<f64>, String> {
        self.w.download()
    }

    /// The face fluxes of the last stage as planes of faces (the five conserved ones, the viscous flux taken off, with the k-ω model
    /// the fluxes of ρk and ρω).
    pub fn face_fluxes(&self) -> Result<Vec<f64>, String> {
        self.fl.download()
    }

    /// The limited gradients of rho, u, v, w, p (planes `3 k + i`) and the five limiters (planes 15 .. 19) of the last stage.
    pub fn gradients(&self) -> Result<Vec<f64>, String> {
        self.g.download()
    }

    /// The unlimited gradients of u, v, w, T (planes `3 k + i`) and with the k-ω model of k and ω (planes 12 .. 17) of the last stage.
    pub fn viscous_gradients(&self) -> Result<Vec<f64>, String> {
        self.gv.download()
    }

    /// k and ω of the cells of the last stage (2 planes), None without the k-ω model.
    pub fn k_and_omega(&self) -> Result<Option<Vec<f64>>, String> {
        self.sst.as_ref().map(|t| t.spec.download()).transpose()
    }

    /// The closure of the last stage: the sources and sinks of ρk and ρω, the wall distance and the wall cells (7 planes of cells).
    pub fn closure(&self) -> Result<Option<Vec<f64>>, String> {
        self.sst.as_ref().map(|t| t.cl.download()).transpose()
    }

    /// The eddy viscosity of the last stage.
    pub fn eddy_viscosity(&self) -> Result<Vec<f64>, String> {
        self.mu_t.download()
    }
}
