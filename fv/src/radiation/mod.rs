// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thermal radiation, coupled to the energy equation.
//!
//! The fluid is a gray medium (absorption coefficient κ, isotropic scattering coefficient σ_s,
//! refractive index n); walls are diffuse gray surfaces of emissivity ε; openings (inlets and
//! outlets) are black at a radiation temperature; symmetry planes mirror radiation. Three
//! models solve it ([`Model`]): P-1 ([`p1`]), discrete ordinates ([`dom`]) and
//! surface-to-surface through a transparent fluid ([`s2s`]). Each gives the incident radiation
//! G in the cells (not surface-to-surface) and, on every boundary face, the net radiative flux
//! q into the fluid.
//!
//! Coupling ([`Coupled`], held by [`Simple::radiation`]): the temperature equation is
//! kinematic (heat fluxes over ρ c_p), so the radiation enters it divided by ρ c_p as
//!
//! * the volumetric source −∇·q_r = κ (G − 4 n² σ T⁴) of an absorbing fluid, linearised in T
//!   around the current temperature (the emission implicit, Patankar 1980, *Numerical Heat
//!   Transfer and Fluid Flow*, §7.2): S = κ G + 12 κ n² σ T*⁴ − 16 κ n² σ T*³ T;
//! * at walls whose heat is given (a heat flux or adiabatic), the radiation the wall sends into
//!   the fluid: the given heat is what the wall puts into the fluid by conduction and radiation
//!   together, so the wall's temperature T_w solves q_given = k_w (T_w − T_P) + q_r(T_w), with
//!   k_w the wall's conductance (from the thermal wall law where it applies) and
//!   q_r = a σ T_w⁴ − b the radiation model's flux with the rest of the field held; the cell
//!   is then fed q_given − q_r by conduction (implicitly: q_r linearised in the cell's
//!   temperature). An adiabatic wall in a radiating enclosure warms or cools until its
//!   conduction balances its radiation (a re-radiating wall).
//!
//! Walls held at a temperature emit at it; their radiative flux is added to the conductive
//! one in the reported wall heat flux. The radiation is solved every few outer iterations
//! ([`Coupled::every`]), and at the start of every time step of a transient run.

pub mod case;
pub mod dom;
pub mod p1;
pub mod quadrature;
pub mod s2s;
#[cfg(test)]
mod tests;

use crate::field::Bc;
use crate::matrix::LduMatrix;
use crate::simple::Simple;
use crate::FvMesh;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_mesh::geom::{dot, norm};

/// Stefan–Boltzmann constant, W/(m²·K⁴).
pub const SIGMA: f64 = fluidcraft_case::radiation::STEFAN_BOLTZMANN;

/// A gray medium.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Medium {
    /// Absorption coefficient κ, 1/m.
    pub absorption: f64,
    /// Scattering coefficient σ_s (isotropic), 1/m.
    pub scattering: f64,
    /// Refractive index n.
    pub refractive_index: f64,
}

impl Medium {
    /// A transparent gas (κ = σ_s = 0, n = 1).
    pub const TRANSPARENT: Medium = Medium { absorption: 0.0, scattering: 0.0, refractive_index: 1.0 };

    /// An absorbing, non-scattering gas.
    pub fn absorbing(kappa: f64) -> Medium {
        Medium { absorption: kappa, ..Medium::TRANSPARENT }
    }

    /// Extinction coefficient β = κ + σ_s, 1/m.
    pub fn extinction(&self) -> f64 {
        self.absorption + self.scattering
    }

    /// Blackbody emissive power in the medium, n² σ T⁴, W/m².
    pub fn emissive_power(&self, t: f64) -> f64 {
        self.refractive_index.powi(2) * SIGMA * t.powi(4)
    }
}

/// What a boundary patch does with radiation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surface {
    /// A diffuse gray wall.
    Wall { emissivity: f64 },
    /// An opening onto black surroundings at this temperature, K.
    Open { temperature: f64 },
    /// A symmetry plane: mirrors radiation.
    Symmetry,
    /// The front and back of a 2D mesh.
    Empty,
}

/// How the radiation is solved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    P1,
    /// Discrete ordinates with the level-symmetric S_N set of this order (4, 6 or 8).
    DiscreteOrdinates {
        order: usize,
    },
    /// Surface-to-surface through a transparent fluid, with this many rays per face for the
    /// view factors.
    SurfaceToSurface {
        rays: usize,
    },
}

#[derive(Clone, Debug)]
enum Engine {
    P1(p1::P1),
    Dom(Box<dom::Dom>),
    S2s(Box<s2s::S2s>),
}

/// How the last radiation solve went.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SolveInfo {
    /// Linear-solver iterations (P-1) or source iterations (discrete ordinates, radiosity).
    pub iterations: usize,
    /// Relative change in the last iteration (0 for P-1, solved directly).
    pub change: f64,
}

/// Radiation on a mesh, with its latest solution.
#[derive(Clone, Debug)]
pub struct Radiation {
    pub model: Model,
    pub medium: Medium,
    /// What each patch does with radiation.
    pub surfaces: Vec<Surface>,
    engine: Engine,
    /// Incident radiation G in every cell, W/m² (zero for surface-to-surface).
    pub g: Vec<f64>,
    /// Net radiative flux from every boundary face into the fluid, W/m² (positive where the
    /// boundary heats the fluid; zero on symmetry planes and empty patches).
    pub q: Vec<f64>,
    /// For every boundary face, (a, b) with q = a σ T_w⁴ − b in the face's own temperature T_w,
    /// the rest of the field held.
    pub coeff: Vec<[f64; 2]>,
}

impl Radiation {
    /// Radiation of `model` in `medium` on `m`, with `surfaces` per patch, starting in
    /// equilibrium at temperature `t0` (K).
    pub fn new(m: &FvMesh, model: Model, medium: Medium, surfaces: Vec<Surface>, t0: f64) -> Result<Radiation, String> {
        if surfaces.len() != m.mesh.patches().len() {
            return Err(format!("radiation: {} surfaces for {} patches", surfaces.len(), m.mesh.patches().len()));
        }
        let ok = |x: f64| x.is_finite() && x >= 0.0;
        if !ok(medium.absorption) || !ok(medium.scattering) || !medium.refractive_index.is_finite() || medium.refractive_index < 1.0 {
            return Err("radiation: the absorption and scattering coefficients must be zero or more and the refractive index 1 or more".into());
        }
        for s in &surfaces {
            if let Surface::Wall { emissivity } = s {
                if !(0.0..=1.0).contains(emissivity) {
                    return Err(format!("radiation: emissivity {emissivity} is not between 0 and 1"));
                }
            }
        }
        let g0 = 4.0 * medium.emissive_power(t0);
        let engine = match model {
            Model::P1 => {
                if medium.extinction() <= 0.0 {
                    return Err("P-1 needs a fluid that absorbs or scatters: use discrete ordinates or surface-to-surface in a transparent gas".into());
                }
                Engine::P1(p1::P1::new(m, g0))
            }
            Model::DiscreteOrdinates { order } => Engine::Dom(Box::new(dom::Dom::new(m, order, &surfaces)?)),
            Model::SurfaceToSurface { rays } => Engine::S2s(Box::new(s2s::S2s::new(m, &surfaces, rays.max(16))?)),
        };
        let nb = m.mesh.n_faces() - m.n_internal();
        let g = if matches!(model, Model::SurfaceToSurface { .. }) { vec![0.0; m.n_cells()] } else { vec![g0; m.n_cells()] };
        Ok(Radiation { model, medium, surfaces, engine, g, q: vec![0.0; nb], coeff: vec![[0.0; 2]; nb] })
    }

    /// Solve with cell temperatures `t` and boundary face temperatures `tw` (K; read on walls).
    pub fn solve(&mut self, m: &FvMesh, t: &[f64], tw: &[f64]) -> SolveInfo {
        let (iterations, change) = match &mut self.engine {
            Engine::P1(p) => (p.solve(m, &self.medium, &self.surfaces, t, tw, &mut self.g, &mut self.q, &mut self.coeff), 0.0),
            Engine::Dom(d) => d.solve(m, &self.medium, &self.surfaces, t, tw, &mut self.g, &mut self.q, &mut self.coeff),
            Engine::S2s(s) => s.solve(m, &self.surfaces, tw, &mut self.q, &mut self.coeff),
        };
        SolveInfo { iterations, change }
    }

    /// Give the fluid sources of radiation on top of its own emission (a fire's radiative
    /// part), W/m³ per cell, or none. P-1 and discrete ordinates take them as an isotropic
    /// emission; surface-to-surface has no gas to give them to and returns false.
    pub fn set_emission(&mut self, e: Option<Vec<f64>>) -> bool {
        match &mut self.engine {
            Engine::P1(p) => p.emission = e,
            Engine::Dom(d) => d.emission = e,
            Engine::S2s(_) => return false,
        }
        true
    }

    /// Whether the fluid itself absorbs and emits (it does not with surface-to-surface).
    pub fn participating(&self) -> bool {
        !matches!(self.model, Model::SurfaceToSurface { .. }) && self.medium.absorption > 0.0
    }

    /// The radiative heat source −∇·q = κ (G − 4 n² σ T⁴) in every cell, W/m³.
    pub fn heat_source(&self, t: &[f64]) -> Vec<f64> {
        if !self.participating() {
            return vec![0.0; t.len()];
        }
        t.iter().zip(&self.g).map(|(t, g)| self.medium.absorption * (g - 4.0 * self.medium.emissive_power(*t))).collect()
    }

    /// Net radiation into the fluid through all boundary faces, W.
    pub fn boundary_power(&self, m: &FvMesh) -> f64 {
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        self.q.iter().enumerate().map(|(b, q)| q * norm(sf[b + ni])).sum()
    }

    /// The discrete ordinates, when that is the model.
    pub fn ordinates(&self) -> Option<&dom::Dom> {
        match &self.engine {
            Engine::Dom(d) => Some(d),
            _ => None,
        }
    }

    /// The surface-to-surface view factors and radiosities, when that is the model.
    pub fn surface_exchange(&self) -> Option<&s2s::S2s> {
        match &self.engine {
            Engine::S2s(s) => Some(s),
            _ => None,
        }
    }

    fn save(&self, w: &mut Writer) {
        w.f64s("radiation.G", &self.g);
        w.f64s("radiation.q", &self.q);
        w.f64s("radiation.coeff", &self.coeff.iter().flatten().copied().collect::<Vec<f64>>());
        match &self.engine {
            Engine::P1(p) => {
                w.f64s("radiation.p1", &p.field.cells);
                w.f64s("radiation.p1.boundary", &p.field.boundary);
            }
            Engine::Dom(d) => {
                w.f64s("radiation.I", &d.intensity.iter().flatten().copied().collect::<Vec<f64>>());
                w.f64s("radiation.H", &d.h);
            }
            Engine::S2s(s) => w.f64s("radiation.J", &s.j),
        }
    }

    fn load(&mut self, m: &FvMesh, r: &Reader) -> Result<(), CheckpointError> {
        if !r.has("radiation.G") {
            // a checkpoint from before radiation was on: start from equilibrium
            return Ok(());
        }
        r.f64s_into("radiation.G", &mut self.g)?;
        r.f64s_into("radiation.q", &mut self.q)?;
        let c = r.f64s("radiation.coeff")?;
        for (k, v) in self.coeff.iter_mut().enumerate() {
            *v = [c.get(2 * k).copied().unwrap_or(0.0), c.get(2 * k + 1).copied().unwrap_or(0.0)];
        }
        match &mut self.engine {
            Engine::P1(p) => {
                if r.has("radiation.p1") {
                    r.f64s_into("radiation.p1", &mut p.field.cells)?;
                    p.field.update_boundary(m, None);
                    if r.has("radiation.p1.boundary") {
                        r.f64s_into("radiation.p1.boundary", &mut p.field.boundary)?;
                    }
                }
            }
            Engine::Dom(d) => {
                if r.has("radiation.I") {
                    let all = r.f64s("radiation.I")?;
                    let n = m.n_cells();
                    if all.len() == n * d.intensity.len() {
                        for (k, i) in d.intensity.iter_mut().enumerate() {
                            i.copy_from_slice(&all[k * n..(k + 1) * n]);
                        }
                        r.f64s_into("radiation.H", &mut d.h)?;
                        d.resume();
                    }
                }
            }
            Engine::S2s(s) => {
                if r.has("radiation.J") {
                    r.f64s_into("radiation.J", &mut s.j)?;
                    s.resume();
                }
            }
        }
        Ok(())
    }
}

/// The temperature of a wall that balances its heat, and the radiation it sends into the
/// fluid: the root of k_w (T_w − T_P) + a σ T_w⁴ − b = q_given (Newton's method; the left side
/// grows with T_w and is convex, so the root is unique and Newton converges to it).
pub fn wall_balance(q_given: f64, k_w: f64, t_p: f64, a: f64, b: f64) -> (f64, f64) {
    let k_w = k_w.max(1e-12);
    let f = |t: f64| k_w * (t - t_p) + a * SIGMA * t.powi(4) - b - q_given;
    let mut t = (t_p + (q_given + b) / k_w).max(1.0);
    for _ in 0..100 {
        let d = f(t) / (k_w + 4.0 * a * SIGMA * t.powi(3));
        t = (t - d).max(1.0);
        if d.abs() <= 1e-12 * t {
            break;
        }
    }
    (t, a * SIGMA * t.powi(4) - b)
}

/// Radiation coupled to the temperature of a flow.
#[derive(Clone, Debug)]
pub struct Coupled {
    pub radiation: Radiation,
    /// Index of the temperature among the flow's scalars.
    pub scalar: usize,
    /// ρ c_p of the fluid, J/(m³·K).
    pub rho_cp: f64,
    /// Outer iterations per radiation solve.
    pub every: usize,
    /// Outer iterations so far.
    pub count: usize,
    /// Time of the last solve in a transient run (NaN: none yet).
    last_time: f64,
    /// The temperature of every wall face as the radiation sees it, K (NaN elsewhere).
    pub t_wall: Vec<f64>,
    /// Per boundary face, the heat given into the fluid (W/m²) where the wall balances its
    /// heat (a heat flux, or adiabatic); None elsewhere.
    given: Vec<Option<f64>>,
    /// The radiation those faces send into the fluid, W/m².
    q_wall: Vec<f64>,
    /// For those faces, how fast that radiation grows with the wall cell's temperature,
    /// W/(m²·K), and the cell temperature it was balanced at (for the implicit coupling).
    q_slope: Vec<[f64; 2]>,
    /// The last solve.
    pub last: SolveInfo,
}

impl Coupled {
    /// The radiation's fields for scenes, and its share in the wall heat flux and wall
    /// temperature already in `faces` (the fixed-temperature walls' radiative flux comes on top
    /// of the conducted one; the walls that balance their heat take their own temperature).
    pub fn report(&self, m: &FvMesh, t: &[f64], cells: &mut Vec<(FieldInfo, Vec<f64>)>, faces: &mut Vec<(FieldInfo, Vec<f64>)>) {
        let info = |name: &str, unit: &str| FieldInfo { name: name.into(), unit: unit.into(), components: 1 };
        let r = &self.radiation;
        if !matches!(r.model, Model::SurfaceToSurface { .. }) {
            cells.push((info("Incident radiation", "W/m²"), r.g.clone()));
            cells.push((info("Radiative heat source", "W/m³"), r.heat_source(t)));
        }
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let mut q = vec![f64::NAN; nb];
        for (b, qb) in q.iter_mut().enumerate() {
            match r.surfaces[m.face_patch[b]] {
                Surface::Wall { .. } => *qb = if self.given[b].is_some() { self.q_wall[b] } else { r.q[b] },
                Surface::Open { .. } => *qb = r.q[b],
                _ => {}
            }
        }
        if let Some((_, total)) = faces.iter_mut().find(|(i, _)| i.name == "Wall heat flux") {
            for (b, t) in total.iter_mut().enumerate().take(nb) {
                let held = self.given[b].is_none() && matches!(r.surfaces[m.face_patch[b]], Surface::Wall { .. });
                if held && t.is_finite() {
                    *t += r.q[b];
                }
            }
        }
        if let Some((_, tw)) = faces.iter_mut().find(|(i, _)| i.name == "Wall temperature") {
            for (b, t) in tw.iter_mut().enumerate().take(nb) {
                if self.given[b].is_some() && t.is_finite() {
                    *t = self.t_wall[b];
                }
            }
        }
        faces.push((info("Radiative heat flux", "W/m²"), q));
    }

    /// Write the radiation's state to a checkpoint.
    pub fn save(&self, w: &mut Writer) {
        w.u64("radiation.count", self.count as u64);
        w.f64("radiation.time", self.last_time);
        w.f64s("radiation.t_wall", &self.t_wall);
        w.f64s("radiation.q_wall", &self.q_wall);
        self.radiation.save(w);
    }

    /// Read the radiation's state from a checkpoint (one written without radiation leaves it
    /// at its start).
    pub fn load(&mut self, m: &FvMesh, r: &Reader) -> Result<(), CheckpointError> {
        if !r.has("radiation.count") {
            return Ok(());
        }
        self.count = r.u64("radiation.count")? as usize;
        self.last_time = r.f64("radiation.time")?;
        r.f64s_into("radiation.t_wall", &mut self.t_wall)?;
        r.f64s_into("radiation.q_wall", &mut self.q_wall)?;
        self.radiation.load(m, r)
    }
}

impl Simple {
    /// Couple radiation to the temperature, scalar `scalar` (added with
    /// [`Simple::add_scalar`]), of a fluid with ρ c_p `rho_cp` (J/(m³·K)), solving it every
    /// `every` outer iterations.
    pub fn set_radiation(&mut self, scalar: usize, radiation: Radiation, rho_cp: f64, every: usize) -> Result<(), String> {
        let s = self.scalars.get(scalar).ok_or_else(|| format!("radiation: no scalar {scalar}"))?;
        if !(rho_cp.is_finite() && rho_cp > 0.0) {
            return Err("radiation: ρ c_p must be above zero".into());
        }
        let m = &self.m;
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let mut given = vec![None; nb];
        let mut t_wall = vec![f64::NAN; nb];
        for b in 0..nb {
            let k = m.face_patch[b];
            if !matches!(radiation.surfaces[k], Surface::Wall { .. }) {
                continue;
            }
            t_wall[b] = s.field.boundary[b];
            given[b] = match s.field.bcs[k] {
                Bc::Fixed => None,
                Bc::Gradient(q) => Some(q * rho_cp),
                Bc::ZeroGradient => Some(0.0),
                Bc::Empty => None,
            };
        }
        self.radiation = Some(Box::new(Coupled {
            radiation,
            scalar,
            rho_cp,
            every: every.max(1),
            count: 0,
            last_time: f64::NAN,
            t_wall,
            given,
            q_wall: vec![0.0; nb],
            q_slope: vec![[0.0; 2]; nb],
            last: SolveInfo::default(),
        }));
        Ok(())
    }

    /// Bring the radiation up to date with the temperature: a radiation solve when one is due
    /// (every [`Coupled::every`] outer iterations, and at the first of each time step), then the
    /// temperatures of the walls that balance their heat. Called before the scalars are solved.
    pub(crate) fn update_radiation(&mut self) {
        let Some(mut rc) = self.radiation.take() else { return };
        let i = rc.scalar;
        let time = self.transient.as_ref().map(|t| t.time);
        let new_step = time.is_some_and(|t| t != rc.last_time);
        if rc.count % rc.every == 0 || new_step {
            let s = &self.scalars[i];
            for (b, tw) in rc.t_wall.iter_mut().enumerate() {
                if tw.is_finite() && rc.given[b].is_none() {
                    *tw = s.field.boundary[b];
                }
            }
            rc.last = rc.radiation.solve(&self.m, &s.field.cells, &rc.t_wall);
            rc.last_time = time.unwrap_or(f64::NAN);
        }
        self.balance_walls(&mut rc);
        rc.count += 1;
        self.radiation = Some(rc);
    }

    /// The temperature of every wall face that balances its heat, and the radiation it sends
    /// into the fluid ([`wall_balance`]).
    fn balance_walls(&self, rc: &mut Coupled) {
        let m = &self.m;
        let ni = m.n_internal();
        let own = m.mesh.owner();
        let sf = m.mesh.face_areas();
        let s = &self.scalars[rc.scalar];
        for b in 0..rc.given.len() {
            let Some(qg) = rc.given[b] else { continue };
            let f = b + ni;
            let a = norm(sf[f]);
            let dn = (dot(m.delta[f], sf[f]) / a).abs().max(1e-300);
            let kw = rc.rho_cp * self.wall_diffusivity(rc.scalar, b) / dn;
            let [ca, cb] = rc.radiation.coeff[b];
            let tp = s.field.cells[own[f]];
            let (tw, qr) = wall_balance(qg, kw, tp, ca, cb);
            rc.t_wall[b] = tw;
            rc.q_wall[b] = qr;
            // dq_r/dT_P: the wall's radiative conductance 4 a σ T_w³ in series with k_w
            let hr = 4.0 * ca * SIGMA * tw.powi(3);
            rc.q_slope[b] = [hr * kw / (hr + kw.max(1e-12)), tp];
        }
    }

    /// Add the radiation's share to the matrix of scalar `i` when it is the coupled
    /// temperature: the absorbed minus the emitted radiation in the cells (linearised), and the
    /// radiation that walls balancing their heat send into the fluid instead of conducting it,
    /// linearised in the wall cell's temperature too (q_r ≈ q_r* + G_s (T_P − T_P*), G_s the
    /// series conductance of the wall's radiation and conduction): held explicit, a wall whose
    /// radiation outweighs what the gas conducts away from it, sqrt(k ρ c_p · 16 κ σ T³) or so,
    /// would make the outer iterations swing.
    pub(crate) fn add_radiation_source(&self, i: usize, a: &mut LduMatrix) {
        let Some(rc) = &self.radiation else { return };
        if rc.scalar != i {
            return;
        }
        let m = &self.m;
        let vol = m.mesh.cell_volumes();
        let r = &rc.radiation;
        if r.participating() {
            let t = &self.scalars[i].field.cells;
            let e = 4.0 * r.medium.absorption * r.medium.refractive_index.powi(2) * SIGMA;
            for c in 0..m.n_cells() {
                let tc = t[c].max(1.0);
                a.diag[c] += 4.0 * e * tc.powi(3) * vol[c] / rc.rho_cp;
                a.source[c] += (r.medium.absorption * r.g[c] + 3.0 * e * tc.powi(4)) * vol[c] / rc.rho_cp;
            }
        }
        let ni = m.n_internal();
        let own = m.mesh.owner();
        let sf = m.mesh.face_areas();
        for (b, g) in rc.given.iter().enumerate() {
            if g.is_some() {
                let f = b + ni;
                let c = own[f];
                let area = norm(sf[f]) / rc.rho_cp;
                let [gs, tp] = rc.q_slope[b];
                a.diag[c] += gs * area;
                a.source[c] += (gs * tp - rc.q_wall[b]) * area;
            }
        }
    }
}
