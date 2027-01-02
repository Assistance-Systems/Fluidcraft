// SPDX-License-Identifier: AGPL-3.0-or-later
//! Density-based compressible flow: the Euler equations of an ideal gas solved for mass,
//! momentum and total energy together ("Coupled flow" in STAR-CCM+, "density-based" in
//! Fluent). This is the solver for transonic and supersonic flow with shocks.
//!
//! * Cell-centred finite volumes on any polyhedral mesh, the same [`FvMesh`] the pressure-based
//!   solver uses.
//! * Face fluxes from an approximate Riemann solver ([`flux::FluxScheme`]: HLLC by default).
//! * Second order in space: primitive variables (ρ, u, p) reconstructed to the faces from
//!   least-squares gradients, limited near shocks ([`Limiter`]).
//! * Explicit three-stage strong-stability-preserving Runge–Kutta in time (Shu & Osher 1988),
//!   with one global time step for unsteady flow or a local time step per cell to march to a
//!   steady state.
//!
//! Boundaries are set per patch with [`GasBc`]. With [`Euler::viscous`] set the run adds
//! viscosity and heat conduction, so it solves the Navier–Stokes equations of laminar flow:
//! walls hold the gas (no slip), at a temperature, a heat flux or none (adiabatic). With
//! [`Euler::enable_sst`] it also carries Menter's k-ω SST model for the turbulent flow of a
//! compressible gas ([`turbulence`]): ρk and ρω are two more conserved variables, stepped by
//! the same Runge–Kutta scheme. Written from Toro (2009), Blazek (2015), Menter, Kuntz & Langtry
//! (2003) and the papers cited at each scheme, not from any CFD code.

pub mod flux;
pub mod solver;
pub mod turbulence;

use crate::{FvMesh, PatchKind, V3};
use fluidcraft_case::gas::{self, IdealGas};
use fluidcraft_mesh::geom::{add, dot, norm, scale, sub};
use rayon::prelude::*;

pub use flux::FluxScheme;

/// A gas state in primitive variables: density kg/m³, velocity m/s, pressure Pa.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Prim {
    pub rho: f64,
    pub u: V3,
    pub p: f64,
}

impl Prim {
    /// A free stream at Mach `mach` along `dir` (need not be a unit vector) with static
    /// pressure `p` Pa and static temperature `t` K.
    pub fn free_stream(gas: &IdealGas, mach: f64, dir: V3, p: f64, t: f64) -> Prim {
        let d = scale(dir, 1.0 / norm(dir));
        Prim {
            rho: gas.density(p, t),
            u: scale(d, mach * gas.sound_speed(t)),
            p,
        }
    }
    pub fn temperature(&self, gas: &IdealGas) -> f64 {
        gas.temperature(self.p, self.rho)
    }
    pub fn sound_speed(&self, gas: &IdealGas) -> f64 {
        (gas.gamma * self.p / self.rho).sqrt()
    }
    pub fn mach(&self, gas: &IdealGas) -> f64 {
        norm(self.u) / self.sound_speed(gas)
    }
}

/// Viscosity and heat conduction: with them a run solves the Navier–Stokes equations (laminar
/// flow) instead of Euler's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Viscous {
    /// Dynamic viscosity against temperature.
    pub mu: gas::Viscosity,
    /// Prandtl number c_p μ / k, which sets the heat conductivity k from μ.
    pub prandtl: f64,
}

impl Viscous {
    /// Air: Sutherland's law and a Prandtl number of 0.72.
    pub const AIR: Viscous = Viscous {
        mu: gas::Viscosity::AIR,
        prandtl: 0.72,
    };

    /// Heat conductivity at viscosity `mu` Pa s, W/(m K).
    pub fn conductivity(&self, gas: &IdealGas, mu: f64) -> f64 {
        mu * gas.cp() / self.prandtl
    }
}

/// The heat a wall lets through in viscous flow.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub enum WallHeat {
    /// No heat crosses it.
    #[default]
    Adiabatic,
    /// The wall is held at this temperature, K.
    Temperature(f64),
    /// This heat flux enters the gas, W/m² (negative: the wall takes heat out).
    HeatFlux(f64),
}

/// What a boundary patch does.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GasBc {
    /// A given outside state, with the Riemann solver deciding what enters and what leaves:
    /// a supersonic inlet, or a far-field boundary in subsonic flow.
    FreeStream(Prim),
    /// Everything taken from inside: a supersonic outlet.
    Outflow,
    /// Static pressure, Pa, at a subsonic outlet (taken from inside where the outflow is
    /// supersonic).
    PressureOutlet { p: f64 },
    /// Total pressure (Pa) and total temperature (K) at a subsonic inlet; the flow enters
    /// normal to the face.
    StagnationInlet { p0: f64, t0: f64 },
    /// Inviscid wall or symmetry plane: no flow through it, and in viscous flow no shear and
    /// no heat either.
    SlipWall,
    /// A solid wall. In viscous flow the gas sticks to it (no slip) and moves with it at
    /// `velocity`, m/s (zero for a wall at rest, along the wall for a sliding one), and `heat`
    /// says what heat crosses it. In inviscid flow it is a slip wall.
    Wall { velocity: V3, heat: WallHeat },
}

/// What viscous gas does at a wall face besides pushing on it.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WallLoad {
    /// The shear stress the gas drags the face with, Pa.
    pub shear: V3,
    /// The heat flux from the wall into the gas, W/m²: negative where the gas heats the wall,
    /// as on the nose of a body in supersonic flow held at a temperature below the gas's.
    pub heat: f64,
    /// The temperature of the wall, K: the one it is held at, or for an adiabatic wall or a
    /// given heat flux the temperature the gas gives it.
    pub temperature: f64,
}

impl GasBc {
    /// A wall at rest that lets no heat through: what a wall patch gets by default.
    pub const WALL: GasBc = GasBc::Wall {
        velocity: [0.0; 3],
        heat: WallHeat::Adiabatic,
    };
}

/// Slope limiter for the second-order reconstruction.
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub enum Limiter {
    /// First order: no reconstruction. Robust and very diffusive.
    FirstOrder,
    /// Barth & Jespersen (1989): never creates a new extremum; sharp shocks, but steady
    /// residuals stall at a few orders of magnitude.
    BarthJespersen,
    /// Venkatakrishnan (1995): smooth, so steady runs converge; `k` (default 5) sets how much
    /// small oscillation in smooth regions goes unlimited.
    #[default]
    Venkatakrishnan,
}

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub flux: FluxScheme,
    pub limiter: Limiter,
    /// Venkatakrishnan's constant K.
    pub venkat_k: f64,
    /// Courant number of the explicit time step (≤ 1; 0.8 is safe with the Runge–Kutta scheme).
    pub cfl: f64,
    /// With [`FluxScheme::Hllc`] or [`FluxScheme::AusmPlusUp`]: cells where the pressure across
    /// a face falls below this ratio (a strong shock), and their neighbours, use HLLE instead
    /// (Quirk 1994). The sharper scheme keeps its contacts and shear layers everywhere else,
    /// and the bow shock of a blunt body stays free of the carbuncle. None: never switch.
    pub shock_switch: Option<f64>,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            flux: FluxScheme::Hllc,
            limiter: Limiter::Venkatakrishnan,
            venkat_k: 5.0,
            cfl: 0.8,
            shock_switch: Some(0.7),
        }
    }
}

/// Conserved variables per cell: ρ, ρu, ρv, ρw, ρE.
pub type Cons = [f64; 5];

/// Error building a compressible run.
#[derive(Clone, Debug, PartialEq)]
pub enum GasError {
    /// A patch of kind `Patch` has no boundary condition.
    MissingBc(String),
    /// A boundary condition names a patch the mesh does not have.
    UnknownPatch(String),
    /// Density or pressure went negative or not finite in a cell.
    Diverged { cell: usize, time: f64 },
    /// The k-ω model needs viscosity: set [`Euler::viscous`] first.
    NotViscous,
}

impl std::fmt::Display for GasError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GasError::MissingBc(p) => write!(f, "boundary \"{p}\" has no condition"),
            GasError::UnknownPatch(p) => write!(f, "the mesh has no boundary named \"{p}\""),
            GasError::NotViscous => write!(f, "the turbulence model needs viscosity: the run is inviscid"),
            GasError::Diverged { cell, time } => {
                write!(f, "density or pressure went negative in cell {cell} at t = {time:.4e} s (the Rusanov flux, under Solver, is the most robust)")
            }
        }
    }
}

impl std::error::Error for GasError {}

/// The slopes of a cell's five values, and how much of each the limiter lets through.
type Slopes = (Vec<[V3; 5]>, Vec<[f64; 5]>);

/// What the convective fluxes are made of: the states of the cells, their limited slopes (none at first order), and the cells at
/// a strong shock.
struct Reconstruction<'a> {
    w: &'a [Prim],
    slopes: Option<Slopes>,
    shock: Vec<bool>,
}

impl Reconstruction<'_> {
    /// The state of cell `c` at `d` from its centre; the centre's own where the slopes would take the density or the pressure
    /// below zero.
    fn at(&self, c: usize, d: V3) -> Prim {
        let w = self.w[c];
        let Some((grad, phi)) = &self.slopes else { return w };
        let v = |k: usize, base: f64| base + phi[c][k] * dot(grad[c][k], d);
        let r = Prim { rho: v(0, w.rho), u: [v(1, w.u[0]), v(2, w.u[1]), v(3, w.u[2])], p: v(4, w.p) };
        if r.rho > 0.0 && r.p > 0.0 {
            r
        } else {
            w
        }
    }
}

/// The compressible Euler run.
pub struct Euler {
    pub mesh: FvMesh,
    pub gas: IdealGas,
    pub settings: Settings,
    /// Boundary condition of each patch (None for `Empty` patches).
    pub bcs: Vec<Option<GasBc>>,
    /// Conserved variables per cell.
    pub cons: Vec<Cons>,
    /// Viscosity and heat conduction; None for inviscid flow (the Euler equations).
    pub viscous: Option<Viscous>,
    /// The k-ω SST model of the turbulent flow, with [`Euler::viscous`] set; None for laminar
    /// and inviscid flow.
    pub turbulence: Option<turbulence::Sst>,
    /// Simulated time, s.
    pub time: f64,
    /// Steps taken.
    pub steps: usize,
    /// Inverse least-squares matrix of each cell.
    pub(crate) ls: Vec<[[f64; 3]; 3]>,
    /// Size of each cell (edge length of the equivalent square or cube), m.
    pub(crate) size: Vec<f64>,
    /// Reference scales of ρ, u and p for the limiter's smoothness threshold.
    pub(crate) scales: [f64; 3],
    /// Length scale of the domain, m.
    pub(crate) length: f64,
}

impl Euler {
    /// A run on `mesh` with every cell at `init`, inviscid until [`Euler::viscous`] is set.
    /// `bcs` maps patch names to conditions; walls default to [`GasBc::WALL`] (at rest,
    /// adiabatic, a slip wall while the flow is inviscid) and symmetry planes to
    /// [`GasBc::SlipWall`].
    pub fn new(mesh: FvMesh, gas: IdealGas, bcs: &[(&str, GasBc)], init: Prim) -> Result<Euler, GasError> {
        for (name, _) in bcs {
            if mesh.mesh.patch(name).is_none() {
                return Err(GasError::UnknownPatch(name.to_string()));
            }
        }
        let mut list = Vec::new();
        for p in mesh.mesh.patches() {
            let given = bcs.iter().find(|(n, _)| *n == p.name).map(|(_, b)| *b);
            list.push(match (p.kind, given) {
                (PatchKind::Empty, _) => None,
                (_, Some(b)) => Some(b),
                (PatchKind::Wall, None) => Some(GasBc::WALL),
                (PatchKind::Symmetry, None) => Some(GasBc::SlipWall),
                (PatchKind::Patch, None) => return Err(GasError::MissingBc(p.name.clone())),
            });
        }
        let ls = least_squares_inverse(&mesh);
        let two_d = mesh.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty);
        let size = cell_sizes(&mesh, two_d);
        let (lo, hi) = mesh.mesh.bounds();
        let length = norm(sub(hi, lo));
        let c = init.sound_speed(&gas);
        let scales = [init.rho, c, init.rho * c * c];
        let cons = vec![flux::conserved(&gas, &init); mesh.n_cells()];
        Ok(Euler {
            mesh,
            gas,
            settings: Settings::default(),
            bcs: list,
            cons,
            viscous: None,
            turbulence: None,
            time: 0.0,
            steps: 0,
            ls,
            size,
            scales,
            length,
        })
    }

    pub fn prim(&self, c: usize) -> Prim {
        to_prim(&self.gas, &self.cons[c])
    }

    /// Set the state of every cell from a function of the cell centre.
    pub fn set_state(&mut self, f: impl Fn(V3) -> Prim) {
        let cc = self.mesh.mesh.cell_centres();
        for (u, &x) in self.cons.iter_mut().zip(cc) {
            *u = flux::conserved(&self.gas, &f(x));
        }
    }

    /// The largest stable time step of each cell at the current state, s.
    pub fn local_time_steps(&self) -> Vec<f64> {
        local_dt(self, &self.cons)
    }

    /// Advance the unsteady flow by one global time step, not past `t_end`. Returns the step
    /// taken, s.
    pub fn step(&mut self, t_end: f64) -> Result<f64, GasError> {
        let dt = self
            .local_time_steps()
            .into_iter()
            .fold(f64::INFINITY, f64::min)
            .min(t_end - self.time);
        let dts = vec![dt; self.cons.len()];
        self.runge_kutta(&dts, None)?;
        self.time += dt;
        Ok(dt)
    }

    /// Run the unsteady flow to time `t_end`, s.
    pub fn run_to(&mut self, t_end: f64) -> Result<(), GasError> {
        while self.time < t_end * (1.0 - 1e-12) {
            self.step(t_end)?;
        }
        Ok(())
    }

    /// One pseudo-time iteration towards a steady state with a local time step per cell.
    /// Returns the density residual: the root-mean-square of ∂ρ/∂t over the cells, 1/s.
    pub fn iterate(&mut self) -> Result<f64, GasError> {
        let dts = self.local_time_steps();
        let first = self.residual(&self.cons, self.turbulence.as_ref().map(|s| &s.q[..]));
        let vol = self.mesh.mesh.cell_volumes();
        let n = first.r.len() as f64;
        let res = (first.r.iter().zip(vol).map(|(r, v)| (r[0] / v).powi(2)).sum::<f64>() / n).sqrt();
        self.runge_kutta(&dts, Some(first))?;
        Ok(res)
    }

    /// Iterate to a steady state until the density residual has fallen by `orders` orders of
    /// magnitude or `max_iter` iterations. Returns the residual history.
    pub fn converge(&mut self, orders: f64, max_iter: usize) -> Result<Vec<f64>, GasError> {
        let mut hist = Vec::new();
        for _ in 0..max_iter {
            let r = self.iterate()?;
            hist.push(r);
            let first = hist.iter().cloned().fold(0.0, f64::max);
            if r <= first * 10f64.powf(-orders) {
                break;
            }
        }
        Ok(hist)
    }

    /// One step of the three-stage strong-stability-preserving Runge–Kutta scheme of Shu &
    /// Osher (1988) with the time step `dt` of each cell. `first` is the residual of the state
    /// the step starts from, when the caller has it already. The k-ω model's two variables go
    /// through the same stages, their destruction taken implicitly in each of them.
    fn runge_kutta(&mut self, dt: &[f64], first: Option<Stage>) -> Result<(), GasError> {
        let vol = self.mesh.mesh.cell_volumes().to_vec();
        let u0 = self.cons.clone();
        let q0: Option<Vec<[f64; 2]>> = self.turbulence.as_ref().map(|s| s.q.clone());
        let mut first = first;
        let mut cur = u0.clone();
        let mut qcur = q0.clone();
        for a in [0.0, 0.75, 1.0 / 3.0] {
            let stage = first.take().unwrap_or_else(|| self.residual(&cur, qcur.as_deref()));
            if let (true, Some(t), Some(rates)) = (a == 0.0, self.turbulence.as_mut(), stage.turb.as_ref()) {
                // the eddy viscosity at the start of the step sizes the next time step
                t.mu_t.clone_from(&rates.mu_t);
            }
            let r = &stage.r;
            let next: Vec<Cons> = (0..cur.len())
                .into_par_iter()
                .map(|c| std::array::from_fn(|k| a * u0[c][k] + (1.0 - a) * (cur[c][k] + dt[c] / vol[c] * r[c][k])))
                .collect();
            let qnext = match (&stage.turb, &q0, &qcur) {
                (Some(rates), Some(base), Some(now)) => Some(self.turbulence_stage(&next, base, now, rates, dt, &vol, a)),
                _ => None,
            };
            self.check(&next, qnext.as_deref())?;
            cur = next;
            qcur = qnext;
        }
        self.cons = cur;
        if let (Some(t), Some(q)) = (self.turbulence.as_mut(), qcur) {
            t.q = q;
        }
        self.steps += 1;
        Ok(())
    }

    fn check(&self, u: &[Cons], q: Option<&[[f64; 2]]>) -> Result<(), GasError> {
        let bad = u.par_iter().position_any(|c| {
            let w = to_prim(&self.gas, c);
            !(w.rho > 0.0 && w.p > 0.0 && w.p.is_finite())
        });
        let bad = bad.or_else(|| q.and_then(|q| q.par_iter().position_any(|v| !(v[0].is_finite() && v[1].is_finite()))));
        match bad {
            Some(cell) => Err(GasError::Diverged { cell, time: self.time }),
            None => Ok(()),
        }
    }

    /// The state outside a boundary face, seen from the cell inside with state `w`.
    fn ghost(&self, f: usize, w: &Prim) -> Prim {
        let ni = self.mesh.n_internal();
        let bc = self.bcs[self.mesh.face_patch[f - ni]].expect("Empty faces carry no flux");
        let s = self.mesh.mesh.face_areas()[f];
        let n = scale(s, 1.0 / norm(s));
        let un = dot(w.u, n);
        match bc {
            GasBc::FreeStream(out) => out,
            GasBc::Outflow => *w,
            // the mirror image: no flow through the wall. A no-slip wall gets its grip from the
            // viscous flux; its mirror only stops the flow through it, so the Riemann solver
            // adds no shear of its own
            GasBc::SlipWall => Prim {
                rho: w.rho,
                u: sub(w.u, scale(n, 2.0 * un)),
                p: w.p,
            },
            GasBc::Wall { velocity, .. } => Prim {
                rho: w.rho,
                u: sub(w.u, scale(n, 2.0 * (un - dot(velocity, n)))),
                p: w.p,
            },
            GasBc::PressureOutlet { p } => {
                if un >= w.sound_speed(&self.gas) {
                    *w
                } else {
                    Prim { p, ..*w }
                }
            }
            GasBc::StagnationInlet { p0, t0 } => {
                let g = self.gas.gamma;
                let p = w.p.min(p0);
                let m = gas::mach_from_pressure_ratio(g, p / p0);
                let t = t0 / gas::total_temperature_ratio(g, m);
                Prim {
                    rho: self.gas.density(p, t),
                    u: scale(n, -m * self.gas.sound_speed(t)),
                    p,
                }
            }
        }
    }

    /// Whether face `f` lies on an empty patch (a 2D mesh's sides), through which nothing goes.
    fn is_empty_face(&self, f: usize) -> bool {
        let ni = self.mesh.n_internal();
        f >= ni && self.bcs[self.mesh.face_patch[f - ni]].is_none()
    }

    /// The states outside the boundary faces, seen from the cells inside with the states `w`; none on empty patches.
    fn ghosts(&self, w: &[Prim]) -> Vec<Option<Prim>> {
        let own = self.mesh.mesh.owner();
        (self.mesh.n_internal()..self.mesh.mesh.n_faces()).into_par_iter().map(|f| (!self.is_empty_face(f)).then(|| self.ghost(f, &w[own[f]]))).collect()
    }

    /// What the convective fluxes of the cells' states `w` are made with, `ghosts` the states outside the boundary faces.
    fn reconstruction<'a>(&self, w: &'a [Prim], ghosts: &[Option<Prim>]) -> Reconstruction<'a> {
        let slopes = (self.settings.limiter != Limiter::FirstOrder).then(|| self.gradients(w, ghosts));
        let shock = match (self.settings.flux, self.settings.shock_switch) {
            (FluxScheme::Hllc | FluxScheme::AusmPlusUp, Some(ratio)) => self.shock_cells(w, ratio),
            _ => Vec::new(),
        };
        Reconstruction { w, slopes, shock }
    }

    /// The convective flux through the whole of face `f` out of its owner (conserved units per second): none on empty patches.
    fn convective_flux(&self, s: &Reconstruction, f: usize) -> Cons {
        if self.is_empty_face(f) {
            return [0.0; 5];
        }
        let m = &self.mesh.mesh;
        let (ni, o, x) = (self.mesh.n_internal(), m.owner()[f], m.face_centres()[f]);
        let a = norm(m.face_areas()[f]);
        let n = scale(m.face_areas()[f], 1.0 / a);
        let l = s.at(o, sub(x, m.cell_centres()[o]));
        // (outside a boundary face: the ghost of the state reconstructed on it, which keeps walls exact)
        let other = (f < ni).then(|| m.neighbour()[f]);
        let r = other.map_or_else(|| self.ghost(f, &l), |q| s.at(q, sub(x, m.cell_centres()[q])));
        let near_shock = !s.shock.is_empty() && (s.shock[o] || other.is_some_and(|q| s.shock[q]));
        let scheme = if near_shock { FluxScheme::Hlle } else { self.settings.flux };
        flux::flux(scheme, &self.gas, &l, &r, n).map(|x| x * a)
    }

    /// The mass that leaves the gas through each boundary face in the state with the primitive variables `w`, kg/s: that of the
    /// scheme's own flux, which is what the steps balance.
    pub fn boundary_mass_flux_of(&self, w: &[Prim]) -> Vec<f64> {
        let states = self.reconstruction(w, &self.ghosts(w));
        (self.mesh.n_internal()..self.mesh.mesh.n_faces()).into_par_iter().map(|f| self.convective_flux(&states, f)[0]).collect()
    }

    /// Net flux into each cell, Σ −F·|S| (conserved units per second), at the stage values `u`
    /// and, with the k-ω model, the rates of ρk and ρω at `q` ([`turbulence::Rates`]).
    fn residual(&self, u: &[Cons], q: Option<&[[f64; 2]]>) -> Stage {
        let m = &self.mesh;
        let gas = &self.gas;
        let w: Vec<Prim> = u.par_iter().map(|c| to_prim(gas, c)).collect();
        let own = m.mesh.owner();
        let ghosts = self.ghosts(&w);
        let states = self.reconstruction(&w, &ghosts);
        let vg = self.viscous.map(|v| self.viscous_gradients(&v, &w, &ghosts));
        let sst = match (&self.turbulence, q, &vg) {
            (Some(s), Some(q), Some(vg)) => Some(s.closure(self, &w, vg, q, &ghosts)),
            _ => None,
        };
        let visc = match (self.viscous, &vg) {
            (Some(v), Some(vg)) => {
                let eddy = sst.as_ref().map(|c| Eddy { mu_t: &c.mu_t, prandtl_t: turbulence::PRANDTL_T });
                Some(self.viscous_flux_faces(&v, &w, vg, eddy))
            }
            _ => None,
        };
        let fluxes: Vec<Cons> = (0..m.mesh.n_faces())
            .into_par_iter()
            .map(|f| {
                let fl = self.convective_flux(&states, f);
                match &visc {
                    // the viscous flux leaves the cell against the convective one
                    Some(g) => std::array::from_fn(|k| fl[k] - g[f][k]),
                    None => fl,
                }
            })
            .collect();
        let r: Vec<Cons> = (0..m.n_cells())
            .into_par_iter()
            .map(|c| {
                let mut r = [0.0; 5];
                for &f in m.mesh.cell_faces(c) {
                    let s = if own[f] == c { -1.0 } else { 1.0 };
                    for k in 0..5 {
                        r[k] += s * fluxes[f][k];
                    }
                }
                r
            })
            .collect();
        // the mass flux through each face carries k and ω
        let turb = match (&self.turbulence, sst) {
            (Some(s), Some(closure)) => Some(s.transport(self, &fluxes, closure)),
            _ => None,
        };
        Stage { r, turb }
    }

    /// Cells at a strong shock: the pressure across one of their faces, or across a face of a
    /// neighbour, falls below `ratio` (smaller over larger).
    fn shock_cells(&self, w: &[Prim], ratio: f64) -> Vec<bool> {
        let m = &self.mesh;
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let jump = |f: usize| {
            let (a, b) = (w[own[f]].p, w[nb[f]].p);
            a.min(b) < ratio * a.max(b)
        };
        let at: Vec<bool> = (0..m.n_cells())
            .into_par_iter()
            .map(|c| m.mesh.cell_faces(c).iter().any(|&f| f < ni && jump(f)))
            .collect();
        // and one layer around them, so the whole smeared shock is covered
        (0..m.n_cells())
            .into_par_iter()
            .map(|c| {
                at[c]
                    || m.mesh
                        .cell_faces(c)
                        .iter()
                        .any(|&f| f < ni && at[if own[f] == c { nb[f] } else { own[f] }])
            })
            .collect()
    }

    /// The viscous flux out of each face's owner, Σ over the face (conserved units per
    /// second): [0, τ·S, u·τ·S + k ∇T·S], with τ = μ (∇u + ∇uᵀ) − ⅔ μ (∇·u) I (Stokes) and the
    /// face gradients from the cells' least-squares gradients, corrected along the line between
    /// the cell centres (Blazek 2015, ch. 5, viscous fluxes on unstructured meshes) so the two
    /// cells' difference enters directly.
    /// Zero on empty faces, slip walls and symmetry planes (no shear, no heat) and outflows.
    /// Also returns u, v, w and T on each boundary face (index face − internal faces), as its
    /// condition gives them.
    fn viscous_fluxes(&self, v: &Viscous, w: &[Prim], ghosts: &[Option<Prim>]) -> (Vec<Cons>, Vec<Option<[f64; 4]>>) {
        let vg = self.viscous_gradients(v, w, ghosts);
        let fluxes = self.viscous_flux_faces(v, w, &vg, None);
        (fluxes, vg.bvals)
    }

    /// The temperature of every cell, u, v, w and T on each boundary face as its condition gives
    /// them, and the unlimited least-squares gradients of u, v, w and T of every cell: what the
    /// viscous fluxes and the turbulence model are built from.
    fn viscous_gradients(&self, v: &Viscous, w: &[Prim], ghosts: &[Option<Prim>]) -> ViscGrad {
        let m = &self.mesh;
        let gas = &self.gas;
        let ni = m.n_internal();
        let nf = m.mesh.n_faces();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let t: Vec<f64> = w.par_iter().map(|p| p.temperature(gas)).collect();
        let vars = |c: usize| [w[c].u[0], w[c].u[1], w[c].u[2], t[c]];
        let bc = |f: usize| self.bcs[m.face_patch[f - ni]];
        // u, v, w and T on each boundary face, as the condition gives them
        let bvals: Vec<Option<[f64; 4]>> = (ni..nf)
            .into_par_iter()
            .map(|f| {
                let c = own[f];
                let n = scale(sf[f], 1.0 / norm(sf[f]));
                let b = bc(f)?;
                let wc = &w[c];
                Some(match b {
                    GasBc::Wall { velocity, heat } => {
                        let tw = match heat {
                            WallHeat::Temperature(tw) => tw,
                            WallHeat::Adiabatic => t[c],
                            // the temperature the flux needs across the half cell to the wall
                            WallHeat::HeatFlux(q) => {
                                let k = v.conductivity(gas, v.mu.at(t[c]));
                                t[c] + q * dot(sub(fc[f], cc[c]), n) / k
                            }
                        };
                        [velocity[0], velocity[1], velocity[2], tw]
                    }
                    GasBc::SlipWall => {
                        let u = sub(wc.u, scale(n, dot(wc.u, n)));
                        [u[0], u[1], u[2], t[c]]
                    }
                    GasBc::Outflow => vars(c),
                    _ => {
                        let g = ghosts[f - ni].expect("a ghost on every face with a condition");
                        let tg = g.temperature(gas);
                        std::array::from_fn(|k| if k < 3 { 0.5 * (wc.u[k] + g.u[k]) } else { 0.5 * (t[c] + tg) })
                    }
                })
            })
            .collect();
        // unlimited least-squares gradients of u, v, w and T
        let grad: Vec<[V3; 4]> = (0..m.n_cells())
            .into_par_iter()
            .map(|c| {
                let wc = vars(c);
                let mut b = [[0.0f64; 3]; 4];
                for &f in m.mesh.cell_faces(c) {
                    let (d, val) = if f < ni {
                        let o = if own[f] == c { nb[f] } else { own[f] };
                        (sub(cc[o], cc[c]), vars(o))
                    } else {
                        match bvals[f - ni] {
                            Some(val) => (sub(fc[f], cc[c]), val),
                            None => continue,
                        }
                    };
                    let wt = 1.0 / dot(d, d);
                    for k in 0..4 {
                        for i in 0..3 {
                            b[k][i] += wt * d[i] * (val[k] - wc[k]);
                        }
                    }
                }
                let a = &self.ls[c];
                std::array::from_fn(|k| std::array::from_fn(|i| dot(a[i], b[k])))
            })
            .collect();
        ViscGrad { t, bvals, grad }
    }

    /// The viscous flux of [`Euler::viscous_fluxes`] from the gradients of [`ViscGrad`]. With
    /// `eddy` (the viscosity of the turbulence model) the stress and the heat flux grow by the
    /// turbulent viscosity μ_t and conductivity c_p μ_t / Pr_t, the mean of the two cells on an
    /// internal face and the cell's own at a boundary that is no wall (at a wall μ_t is 0).
    fn viscous_flux_faces(&self, v: &Viscous, w: &[Prim], vg: &ViscGrad, eddy: Option<Eddy>) -> Vec<Cons> {
        let m = &self.mesh;
        let gas = &self.gas;
        let ni = m.n_internal();
        let nf = m.mesh.n_faces();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let (t, bvals, grad) = (&vg.t, &vg.bvals, &vg.grad);
        let vars = |c: usize| [w[c].u[0], w[c].u[1], w[c].u[2], t[c]];
        let bc = |f: usize| self.bcs[m.face_patch[f - ni]];
        (0..nf)
            .into_par_iter()
            .map(|f| {
                let (o, area) = (own[f], norm(sf[f]));
                let n = scale(sf[f], 1.0 / area);
                let (val, g, given_heat) = if f < ni {
                    let (a, b) = (vars(o), vars(nb[f]));
                    let d = sub(cc[nb[f]], cc[o]);
                    let g: [V3; 4] = std::array::from_fn(|k| {
                        let mean = scale(add(grad[o][k], grad[nb[f]][k]), 0.5);
                        correct_gradient(mean, b[k] - a[k], d)
                    });
                    (std::array::from_fn(|k| 0.5 * (a[k] + b[k])), g, None)
                } else {
                    let heat = match bc(f) {
                        None | Some(GasBc::SlipWall | GasBc::Outflow) => return [0.0; 5],
                        Some(GasBc::Wall { heat: WallHeat::Adiabatic, .. }) => Some(0.0),
                        Some(GasBc::Wall { heat: WallHeat::HeatFlux(q), .. }) => Some(q),
                        Some(_) => None,
                    };
                    let val = bvals[f - ni].expect("a value on every face with a condition");
                    let a = vars(o);
                    let d = sub(fc[f], cc[o]);
                    let g: [V3; 4] = std::array::from_fn(|k| correct_gradient(grad[o][k], val[k] - a[k], d));
                    (val, g, heat)
                };
                let mu = v.mu.at(val[3]);
                let (mu_eff, conductivity) = match &eddy {
                    None => (mu, v.conductivity(gas, mu)),
                    Some(e) => {
                        let mu_t = if f < ni {
                            0.5 * (e.mu_t[o] + e.mu_t[nb[f]])
                        } else if matches!(bc(f), Some(GasBc::Wall { .. })) {
                            0.0
                        } else {
                            e.mu_t[o]
                        };
                        (mu + mu_t, v.conductivity(gas, mu) + gas.cp() * mu_t / e.prandtl_t)
                    }
                };
                // τ·n, with g[i] = ∇u_i
                let div = g[0][0] + g[1][1] + g[2][2];
                let tau: V3 = std::array::from_fn(|i| {
                    mu_eff * ((0..3).map(|j| (g[i][j] + g[j][i]) * n[j]).sum::<f64>() - 2.0 / 3.0 * div * n[i])
                });
                let heat = given_heat.unwrap_or_else(|| conductivity * dot(g[3], n));
                let u = [val[0], val[1], val[2]];
                [0.0, tau[0] * area, tau[1] * area, tau[2] * area, (dot(u, tau) + heat) * area]
            })
            .collect()
    }

    /// Limited least-squares gradients of ρ, u, v, w, p and the limiter value of each.
    fn gradients(&self, w: &[Prim], ghosts: &[Option<Prim>]) -> (Vec<[V3; 5]>, Vec<[f64; 5]>) {
        let m = &self.mesh;
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
        let vars = |p: &Prim| [p.rho, p.u[0], p.u[1], p.u[2], p.p];
        let other = |c: usize, f: usize| -> Option<(V3, [f64; 5])> {
            if f < ni {
                let o = if own[f] == c { nb[f] } else { own[f] };
                Some((sub(cc[o], cc[c]), vars(&w[o])))
            } else {
                ghosts[f - ni].map(|g| {
                    // the boundary value is halfway to the ghost, at the face centre
                    let (a, b) = (vars(&w[c]), vars(&g));
                    (sub(fc[f], cc[c]), std::array::from_fn(|k| 0.5 * (a[k] + b[k])))
                })
            }
        };
        let limiter = self.settings.limiter;
        let kk = self.settings.venkat_k;
        let sc = [
            self.scales[0],
            self.scales[1],
            self.scales[1],
            self.scales[1],
            self.scales[2],
        ];
        (0..m.n_cells())
            .into_par_iter()
            .map(|c| {
                let wc = vars(&w[c]);
                let mut b = [[0.0f64; 3]; 5];
                let mut lo = wc;
                let mut hi = wc;
                for &f in m.mesh.cell_faces(c) {
                    if let Some((d, v)) = other(c, f) {
                        let wt = 1.0 / dot(d, d);
                        for k in 0..5 {
                            let dv = v[k] - wc[k];
                            for i in 0..3 {
                                b[k][i] += wt * d[i] * dv;
                            }
                            lo[k] = lo[k].min(v[k]);
                            hi[k] = hi[k].max(v[k]);
                        }
                    }
                }
                let a = &self.ls[c];
                let g: [V3; 5] = std::array::from_fn(|k| std::array::from_fn(|i| dot(a[i], b[k])));
                let mut phi = [1.0f64; 5];
                // Venkatakrishnan's ε² = (K h)³ with h measured against the domain length and the
                // variable against its free-stream scale, so the threshold has no units
                let h = self.size[c] / self.length;
                for k in 0..5 {
                    let eps2 = (kk * h).powi(3) * sc[k] * sc[k];
                    for &f in m.mesh.cell_faces(c) {
                        if f >= ni && ghosts[f - ni].is_none() {
                            continue;
                        }
                        let d2 = dot(g[k], sub(fc[f], cc[c]));
                        if d2.abs() < 1e-300 {
                            continue;
                        }
                        let dm = if d2 > 0.0 { hi[k] - wc[k] } else { lo[k] - wc[k] };
                        let p = match limiter {
                            Limiter::BarthJespersen => (dm / d2).min(1.0),
                            _ => {
                                let (dm2, d22) = (dm * dm, d2 * d2);
                                (dm2 + eps2 + 2.0 * d2 * dm) / (dm2 + 2.0 * d22 + d2 * dm + eps2)
                            }
                        };
                        phi[k] = phi[k].min(p.max(0.0));
                    }
                }
                (g, phi)
            })
            .unzip()
    }

    /// Primitive variables of every cell.
    pub fn prims(&self) -> Vec<Prim> {
        self.prims_of(&self.cons)
    }
    /// Primitive variables of the conserved variables `cons` of the cells: of another copy of the state (the device's).
    pub fn prims_of(&self, cons: &[Cons]) -> Vec<Prim> {
        cons.iter().map(|c| to_prim(&self.gas, c)).collect()
    }
    pub fn pressure(&self) -> Vec<f64> {
        self.prims().iter().map(|w| w.p).collect()
    }
    pub fn density(&self) -> Vec<f64> {
        self.cons.iter().map(|c| c[0]).collect()
    }
    pub fn mach(&self) -> Vec<f64> {
        self.prims().iter().map(|w| w.mach(&self.gas)).collect()
    }
    pub fn temperature(&self) -> Vec<f64> {
        self.prims().iter().map(|w| w.temperature(&self.gas)).collect()
    }
    /// Numerical schlieren: |∇ρ| per cell, kg/m⁴ (show it on a log or grey scale).
    pub fn density_gradient(&self) -> Vec<f64> {
        self.density_gradient_of(&self.prims())
    }
    /// [`Euler::density_gradient`] of the primitive variables `w` of the cells.
    pub fn density_gradient_of(&self, w: &[Prim]) -> Vec<f64> {
        let ni = self.mesh.n_internal();
        let own = self.mesh.mesh.owner();
        let ghosts: Vec<Option<Prim>> = (ni..self.mesh.mesh.n_faces())
            .map(|f| {
                if self.bcs[self.mesh.face_patch[f - ni]].is_none() {
                    None
                } else {
                    Some(self.ghost(f, &w[own[f]]))
                }
            })
            .collect();
        let (g, _) = self.gradients(w, &ghosts);
        g.iter().map(|g| norm(g[0])).collect()
    }

    /// Force of the gas on the faces of a patch, N: pressure, and in viscous flow friction too.
    pub fn patch_force(&self, patch: &str) -> Option<V3> {
        let p = self.mesh.mesh.patch(patch)?;
        let (sf, own) = (self.mesh.mesh.face_areas(), self.mesh.mesh.owner());
        let loads = self.wall_loads(patch)?;
        let mut f = [0.0; 3];
        for (face, load) in p.faces().zip(&loads) {
            let pr = self.prim(own[face]).p;
            let a = norm(sf[face]);
            for i in 0..3 {
                f[i] += pr * sf[face][i] + load.shear[i] * a;
            }
        }
        Some(f)
    }

    /// What the gas does to each face of a patch besides pushing on it ([`WallLoad`]). None
    /// for a patch the mesh does not have.
    pub fn wall_loads(&self, patch: &str) -> Option<Vec<WallLoad>> {
        let p = self.mesh.mesh.patch(patch)?;
        let ni = self.mesh.n_internal();
        let all = self.boundary_loads();
        Some(p.faces().map(|f| all[f - ni].unwrap_or_default()).collect())
    }

    /// [`WallLoad`] on every boundary face of a wall patch ([`GasBc::Wall`]), indexed by face
    /// less the internal faces; None on the other boundary faces. In inviscid flow a wall has
    /// no shear and no heat flux, and the temperature of the gas next to it.
    pub fn boundary_loads(&self) -> Vec<Option<WallLoad>> {
        self.boundary_loads_of(&self.prims())
    }
    /// [`Euler::boundary_loads`] of the primitive variables `w` of the cells.
    pub fn boundary_loads_of(&self, w: &[Prim]) -> Vec<Option<WallLoad>> {
        let m = &self.mesh;
        let ni = m.n_internal();
        let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
        let wall = |f: usize| match self.bcs[m.face_patch[f - ni]] {
            Some(GasBc::Wall { velocity, .. }) => Some(velocity),
            _ => None,
        };
        let Some(v) = self.viscous else {
            return (ni..m.mesh.n_faces())
                .map(|f| {
                    wall(f).map(|_| WallLoad {
                        temperature: w[own[f]].temperature(&self.gas),
                        ..WallLoad::default()
                    })
                })
                .collect();
        };
        let ghosts: Vec<Option<Prim>> = (ni..m.mesh.n_faces())
            .map(|f| self.bcs[m.face_patch[f - ni]].map(|_| self.ghost(f, &w[own[f]])))
            .collect();
        let (g, bvals) = self.viscous_fluxes(&v, w, &ghosts);
        (ni..m.mesh.n_faces())
            .map(|f| {
                let velocity = wall(f)?;
                let a = norm(sf[f]);
                // the gas's stress on the face is −τ·n (n out of the gas), and the heat that
                // enters the gas through it is the energy flux less the work of the stress
                let shear: V3 = std::array::from_fn(|i| -g[f][i + 1] / a);
                Some(WallLoad {
                    shear,
                    heat: g[f][4] / a + dot(velocity, shear),
                    temperature: bvals[f - ni].map_or(f64::NAN, |b| b[3]),
                })
            })
            .collect()
    }
}

/// What one evaluation of the right-hand side gives: the net flux into each cell (conserved
/// units per second) and, with the k-ω model, the rates of ρk and ρω.
pub(crate) struct Stage {
    pub r: Vec<Cons>,
    pub turb: Option<turbulence::Rates>,
}

/// What the viscous fluxes and the turbulence model take from the flow: the temperature of each
/// cell, u, v, w and T on each boundary face (index face − internal faces) as its condition
/// gives them, and the unlimited least-squares gradients of u, v, w and T of each cell.
pub(crate) struct ViscGrad {
    pub t: Vec<f64>,
    pub bvals: Vec<Option<[f64; 4]>>,
    pub grad: Vec<[V3; 4]>,
}

/// The eddy viscosity the viscous flux adds to the molecular one: μ_t of each cell, Pa s, and
/// the turbulent Prandtl number of the heat flux.
pub(crate) struct Eddy<'a> {
    pub mu_t: &'a [f64],
    pub prandtl_t: f64,
}

/// The gradient at a face: the cells' mean `g`, with its component along the line `d` between
/// the two points replaced by their difference `diff` (Blazek 2015, ch. 5).
pub(crate) fn correct_gradient(g: V3, diff: f64, d: V3) -> V3 {
    let l = norm(d);
    let e = scale(d, 1.0 / l);
    add(g, scale(e, diff / l - dot(g, e)))
}

pub fn to_prim(gas: &IdealGas, c: &Cons) -> Prim {
    let rho = c[0];
    let u = [c[1] / rho, c[2] / rho, c[3] / rho];
    let p = (gas.gamma - 1.0) * (c[4] - 0.5 * rho * dot(u, u));
    Prim { rho, u, p }
}

fn local_dt(e: &Euler, u: &[Cons]) -> Vec<f64> {
    let m = &e.mesh;
    let ni = m.n_internal();
    let sf = m.mesh.face_areas();
    let vol = m.mesh.cell_volumes();
    (0..m.n_cells())
        .into_par_iter()
        .map(|c| {
            let w = to_prim(&e.gas, &u[c]);
            let a = w.sound_speed(&e.gas);
            // the larger diffusivity of momentum (4/3 ν) and heat (γ ν / Pr); the turbulence
            // model adds its eddy viscosity to both (μ_t, and μ_t / Pr_t for the heat)
            let nu = e.viscous.map_or(0.0, |v| {
                let mu = v.mu.at(w.temperature(&e.gas));
                match &e.turbulence {
                    None => (4.0 / 3.0f64).max(e.gas.gamma / v.prandtl) * mu / w.rho,
                    Some(s) => {
                        let mu_t = s.mu_t[c];
                        (4.0 / 3.0f64 * (mu + mu_t)).max(e.gas.gamma * (mu / v.prandtl + mu_t / turbulence::PRANDTL_T)) / w.rho
                    }
                }
            });
            let (mut sum, mut diff) = (0.0, 0.0);
            for &f in m.mesh.cell_faces(c) {
                if f >= ni && e.bcs[m.face_patch[f - ni]].is_none() {
                    continue;
                }
                let s = norm(sf[f]);
                sum += dot(w.u, sf[f]).abs() + a * s;
                diff += nu * s * s;
            }
            // Σ over both sides of each direction counts every direction twice; the viscous
            // spectral radius counts twice more to stay inside the Runge–Kutta scheme's
            // stability region (Blazek 2015, ch. 6, the largest stable time step)
            e.settings.cfl * 2.0 * vol[c] / (sum + 2.0 * diff / vol[c])
        })
        .collect()
}

fn least_squares_inverse(m: &FvMesh) -> Vec<[[f64; 3]; 3]> {
    let ni = m.n_internal();
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
    (0..m.n_cells())
        .into_par_iter()
        .map(|c| {
            let mut a = [[0.0f64; 3]; 3];
            for &f in m.mesh.cell_faces(c) {
                let d = if f < ni {
                    let o = if own[f] == c { nb[f] } else { own[f] };
                    sub(cc[o], cc[c])
                } else if m.boundary_kind(f) == PatchKind::Empty {
                    // no variation across a 2D mesh: a unit constraint along the face normal
                    let n = scale(sf[f], 1.0 / norm(sf[f]));
                    for i in 0..3 {
                        for j in 0..3 {
                            a[i][j] += n[i] * n[j];
                        }
                    }
                    continue;
                } else {
                    sub(fc[f], cc[c])
                };
                let wt = 1.0 / dot(d, d);
                for i in 0..3 {
                    for j in 0..3 {
                        a[i][j] += wt * d[i] * d[j];
                    }
                }
            }
            invert3(a)
        })
        .collect()
}

fn invert3(a: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if det.abs() < 1e-300 {
        return [[0.0; 3]; 3];
    }
    let i = 1.0 / det;
    [
        [
            (a[1][1] * a[2][2] - a[1][2] * a[2][1]) * i,
            (a[0][2] * a[2][1] - a[0][1] * a[2][2]) * i,
            (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * i,
        ],
        [
            (a[1][2] * a[2][0] - a[1][0] * a[2][2]) * i,
            (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * i,
            (a[0][2] * a[1][0] - a[0][0] * a[1][2]) * i,
        ],
        [
            (a[1][0] * a[2][1] - a[1][1] * a[2][0]) * i,
            (a[0][1] * a[2][0] - a[0][0] * a[2][1]) * i,
            (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * i,
        ],
    ]
}

/// Edge length of the equivalent square (2D) or cube (3D) of each cell: d · V / (½ Σ|S|) over
/// the faces that carry flux, which is the edge for a square or a cube.
fn cell_sizes(m: &FvMesh, two_d: bool) -> Vec<f64> {
    let ni = m.n_internal();
    let (sf, vol) = (m.mesh.face_areas(), m.mesh.cell_volumes());
    let d = if two_d { 2.0 } else { 3.0 };
    (0..m.n_cells())
        .map(|c| {
            let s: f64 = m
                .mesh
                .cell_faces(c)
                .iter()
                .filter(|&&f| f < ni || m.boundary_kind(f) != PatchKind::Empty)
                .map(|&f| norm(sf[f]))
                .sum();
            2.0 * d * vol[c] / s
        })
        .collect()
}
