// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thin liquid films on walls (STAR-CCM+: "Fluid Film"; Fluent: "Eulerian Wall Film"), solved
//! on their own surface mesh made of the walls' boundary faces ([`surface`]), fed at their edges
//! and by spray droplets, pushed by gravity and the gas's shear, held back by the wall.
//!
//! ## The equations
//!
//! The film is thin: its thickness h is much smaller than the length over which it changes, and
//! its Reynolds number is small enough for the lubrication approximation (Oron, Davis and
//! Bankoff 1997, "Long-scale evolution of thin liquid films", Rev. Mod. Phys. 69, 931–980,
//! Section II). Across the film the velocity u(y) then balances the wall's friction, the gas's
//! shear τ on the surface and the tangential driving force per volume G:
//!
//! ```text
//! μ ∂²u/∂y² = −G,   u(0) = 0 (no slip),   μ ∂u/∂y (h) = τ
//! u(y) = (τ/μ) y + (G/μ)(h y − y²/2)                       (semi-parabolic profile)
//! G = ρ g_t − ∇_s p,   p = p_gas − ρ (g·n) h               (hydrostatic film pressure)
//! ```
//!
//! with g_t the part of gravity along the wall, n the wall's normal into the gas and ∇_s the
//! gradient along the wall. The liquid per unit width and time is q = ∫u dy, and the droplets'
//! momentum S (force per area, spread over the film's depth like a body force) adds to it:
//!
//! ```text
//! q = (h³/3μ) G + (h²/2μ) τ + (h²/3μ) S                   (mean velocity Ū = q/h)
//! u_s = (h/μ) (τ + h G/2 + S/2)                            (surface velocity)
//! ∂(ρh)/∂t + ∇_s·(ρ q) = ṁ″                                (droplets, liquid fed in)
//! ```
//!
//! This is the depth-averaged momentum balance of the Eulerian wall film (ANSYS Fluent Theory
//! Guide, "Eulerian Wall Films": h G + 3/2 τ − 3 μ Ū/h + S = 0 for the semi-parabolic profile)
//! and of O'Rourke and Amsden's spray wall film (1996, "A particle numerical model for wall film
//! dynamics in port-injected engines", SAE 961961) with the film's inertia left out. Its exact
//! solutions: a film falling down a plane inclined at θ, fed with q per width (Nusselt 1916),
//! h = (3 μ q / (ρ g sin θ))^⅓ and u_s = ρ g sin θ h² / (2μ) = 3/2 Ū; a film driven by a constant
//! gas shear (Couette), h = (2 μ q / τ)^½, Ū = τ h / (2μ), u_s = τ h / μ.
//!
//! ## The discretisation
//!
//! Finite volumes on the surface mesh (the finite-area method; Tuković and Jasak 2012): each
//! cell keeps its liquid volume, which changes only by the volume flowing across its edges, so
//! the liquid is conserved to round-off. At an edge the forces are frozen (gravity along the
//! edge's normal, the pressure difference of the two cells over their distance, the mean of
//! their shear) and the flux per width is a cubic of h, q(h) = h² (a h + b). The flux across the
//! edge is Godunov's for that function between the two cells' thicknesses: the upwind cell's
//! film for a flow one way, the extreme of q between them where the flow turns. A dry cell then
//! loses nothing, and a film spreads into its dry neighbours at the front (an upwind mobility,
//! which keeps the film positive; Zhornitskaya and Bertozzi 2000, "Positivity-preserving
//! numerical schemes for lubrication-type equations", SIAM J. Numer. Anal. 37, 523–555).
//! Where the film's walls end (an open rim) it leaves with its own flux, outward only; liquid fed
//! in at a boundary comes in over the rims next to it.
//!
//! The film steps explicitly with its own time step: the Courant number (0.5) over the cell of
//! the fastest kinematic wave dq/dh and of the hydrostatic spreading (and of the liquid fed in,
//! which fills a cell by at most its own film per step), sub-cycled within each time step of the
//! flow. A cell's outflow over a step never exceeds what it holds (the outflows are
//! scaled down if it would), so h ≥ 0 always; a film that drains or is taken away dries to h = 0
//! exactly. A steady run settles the film by stepping it until its liquid no longer changes.

pub mod case;
pub mod heat;
#[cfg(test)]
mod heat_tests;
pub mod surface;
#[cfg(test)]
mod tests;

pub use surface::{Beyond, FilmMesh};

use crate::V3;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::film::{FilmResults, FilmWallResult, WET_THICKNESS};
use fluidcraft_mesh::geom::{add, dot, scale, sub};
use std::sync::{Arc, Mutex, MutexGuard};

/// The film's liquid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FilmLiquid {
    /// kg/m³
    pub density: f64,
    /// Pa s
    pub viscosity: f64,
    /// N/m
    pub surface_tension: f64,
    /// Temperature of the film at the start and of the liquid fed in, K.
    pub temperature: f64,
}

impl FilmLiquid {
    /// Water at 20 °C (as `fluidcraft_case::droplets::Liquid::water`, density 998.2 kg/m³).
    pub fn water() -> FilmLiquid {
        FilmLiquid { density: fluidcraft_case::film::WATER_DENSITY, viscosity: 1.0e-3, surface_tension: 0.0728, temperature: 293.15 }
    }
}

/// Most film steps within one time step of the flow; the rest of the step is then taken at
/// once, kept positive by the outflow limit (noted).
pub const MAX_SUBSTEPS: usize = 100_000;

/// A steady film has settled when its volume changes by less than this share of the liquid
/// flowing through it per unit time.
pub const SETTLE_TOLERANCE: f64 = 1e-6;

/// Steady runs: the step of a film whose liquid does not move while its heat settles, s.
pub const HEAT_SETTLE_STEP: f64 = 1.0;

/// Where the film's liquid came from and went since the start, kg.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Budget {
    /// In the film at the start.
    pub initial: f64,
    /// Brought by droplets.
    pub deposited: f64,
    /// Fed in at the edges.
    pub fed: f64,
    /// Left at the open rims, per side ([`FilmMesh::sides`]).
    pub left: Vec<f64>,
    /// Taken away (splashing droplets) and the rounding of emptied cells to zero.
    pub removed: f64,
}

impl Budget {
    /// What the film should hold now, kg.
    pub fn expected(&self) -> f64 {
        self.initial + self.deposited + self.fed - self.left.iter().sum::<f64>() - self.removed
    }
}

/// The settled state of a steady run: the rates through the film, kg/s.
#[derive(Clone, Debug, Default, PartialEq)]
struct Settled {
    settled: bool,
    steps: u64,
    deposited: f64,
    fed: f64,
    left: Vec<f64>,
}

/// The volume fluxes of one film step, m³/s: across each edge from P to N, and out of each rim.
struct Fluxes {
    edge: Vec<f64>,
    rim: Vec<f64>,
    /// The largest Σ (wave speed + spreading speed) L / A of the cells, 1/s.
    rate: f64,
}

/// A liquid film on the walls of one mesh.
#[derive(Clone, Debug)]
pub struct FilmRun {
    pub mesh: FilmMesh,
    pub liquid: FilmLiquid,
    /// m/s²
    pub gravity: V3,
    /// Courant number of the film's steps.
    pub courant: f64,
    /// Most film steps of a steady run's settling.
    pub settle_steps: u32,
    /// The film's temperature is shown (the physics has heat on).
    pub with_heat: bool,
    /// Liquid volume of each cell, m³.
    volume: Vec<f64>,
    /// Volume times temperature of each cell, m³ K.
    heat: Vec<f64>,
    /// The gas's shear on the film (Pa, along the wall) and its pressure (Pa) at each cell.
    shear: Vec<V3>,
    pressure: Vec<f64>,
    /// Steady sources of each cell: the droplets' mass (kg/s), that times their temperature
    /// (kg K/s), and their momentum along the wall (N).
    rate: Vec<f64>,
    rate_heat: Vec<f64>,
    force: Vec<V3>,
    /// Transient: the droplets' momentum along the wall (kg m/s) and mass (kg) since the last
    /// step.
    impulse: Vec<V3>,
    deposited_now: Vec<f64>,
    /// The droplets' mass per area and time over the last step, kg/(m² s) (a field).
    deposition: Vec<f64>,
    /// Liquid fed in over each rim, kg/s.
    feed: Vec<f64>,
    pub budget: Budget,
    /// Film time, s (transient runs).
    pub time: f64,
    steps: u64,
    settled: Option<Settled>,
    /// Plain notes for the run's output.
    pub notes: Vec<String>,
    /// The film's heat, evaporation and icing, when they are on ([`heat`]); None: its
    /// temperature is only carried with the liquid.
    pub thermal: Option<heat::Thermal>,
}

/// The flux per width q(h) = h² (a h + b) of the forces frozen at an edge, m²/s.
#[inline]
fn flux(h: f64, a: f64, b: f64) -> f64 {
    h * h * (a * h + b)
}

/// dq/dh of [`flux`]: the speed of the film's kinematic waves, m/s.
#[inline]
fn wave_speed(h: f64, a: f64, b: f64) -> f64 {
    h * (3.0 * a * h + 2.0 * b)
}

/// Godunov's flux of q(h) = h² (a h + b) between the thickness `hl` on the side the edge's
/// normal leaves and `hr` on the side it enters: the least q between them when hl ≤ hr, the
/// largest when hl > hr (the exact Riemann solution of a scalar conservation law).
fn godunov(hl: f64, hr: f64, a: f64, b: f64) -> f64 {
    let (lo, hi) = if hl <= hr { (hl, hr) } else { (hr, hl) };
    let (mut least, mut most) = {
        let (x, y) = (flux(lo, a, b), flux(hi, a, b));
        (x.min(y), x.max(y))
    };
    // q′ = h (3 a h + 2 b) vanishes inside at h = −2b/(3a)
    if a != 0.0 {
        let hs = -2.0 * b / (3.0 * a);
        if hs > lo && hs < hi {
            let q = flux(hs, a, b);
            least = least.min(q);
            most = most.max(q);
        }
    }
    if hl <= hr {
        least
    } else {
        most
    }
}

/// `v` without its part along the unit normal `n`.
#[inline]
fn along_wall(v: V3, n: V3) -> V3 {
    sub(v, scale(n, dot(v, n)))
}

impl FilmRun {
    /// A dry film of `liquid` on `mesh`, under `gravity`.
    pub fn new(mesh: FilmMesh, liquid: FilmLiquid, gravity: V3) -> FilmRun {
        let n = mesh.n_cells();
        let sides = mesh.sides.len();
        let rims = mesh.rims.len();
        FilmRun {
            mesh,
            liquid,
            gravity,
            courant: fluidcraft_case::film::LiquidFilm::COURANT,
            settle_steps: fluidcraft_case::film::LiquidFilm::SETTLE_STEPS,
            with_heat: false,
            volume: vec![0.0; n],
            heat: vec![0.0; n],
            shear: vec![[0.0; 3]; n],
            pressure: vec![0.0; n],
            rate: vec![0.0; n],
            rate_heat: vec![0.0; n],
            force: vec![[0.0; 3]; n],
            impulse: vec![[0.0; 3]; n],
            deposited_now: vec![0.0; n],
            deposition: vec![0.0; n],
            feed: vec![0.0; rims],
            budget: Budget { left: vec![0.0; sides], ..Default::default() },
            time: 0.0,
            steps: 0,
            settled: None,
            notes: vec![],
            thermal: None,
        }
    }

    pub fn n_cells(&self) -> usize {
        self.mesh.n_cells()
    }

    fn note(&mut self, s: String) {
        if !self.notes.contains(&s) {
            self.notes.push(s);
        }
    }

    /// Start every cell of wall `wall` (index into [`FilmMesh::walls`]) with thickness `h`, m.
    pub fn set_initial(&mut self, wall: usize, h: f64) {
        let t = self.liquid.temperature;
        for c in 0..self.n_cells() {
            if self.mesh.wall[c] as usize == wall {
                self.volume[c] = h.max(0.0) * self.mesh.area[c];
                self.heat[c] = self.volume[c] * t;
            }
        }
        self.budget.initial = self.mass();
        if self.thermal.is_some() {
            self.heat_restart();
        }
    }

    /// Set the thickness of every cell from `h(centre)`, m (tests and starting fields).
    pub fn set_thickness(&mut self, h: impl Fn(V3) -> f64) {
        let t = self.liquid.temperature;
        for c in 0..self.n_cells() {
            self.volume[c] = h(self.mesh.centre[c]).max(0.0) * self.mesh.area[c];
            self.heat[c] = self.volume[c] * t;
        }
        self.budget.initial = self.mass();
        if self.thermal.is_some() {
            self.heat_restart();
        }
    }

    /// Feed `mass_flow` kg/s in over the open rims next to side `side` (index into
    /// [`FilmMesh::sides`]), spread by length. False when no rim borders that side.
    pub fn add_feed(&mut self, side: usize, mass_flow: f64) -> bool {
        let rims: Vec<usize> = (0..self.mesh.rims.len()).filter(|&r| self.mesh.rims[r].beyond == Beyond::Open(side as u16)).collect();
        let total: f64 = rims.iter().map(|&r| self.mesh.rims[r].length).sum();
        if rims.is_empty() || total <= 0.0 {
            return false;
        }
        for r in rims {
            self.feed[r] += mass_flow * self.mesh.rims[r].length / total;
        }
        true
    }

    /// The gas's shear on the film (Pa; only its part along the wall acts) and pressure (Pa) at
    /// each cell.
    pub fn set_gas(&mut self, shear: &[V3], pressure: &[f64]) {
        for c in 0..self.n_cells() {
            if let Some(t) = shear.get(c) {
                self.shear[c] = along_wall(*t, self.mesh.normal[c]);
            }
            if let Some(p) = pressure.get(c) {
                self.pressure[c] = *p;
            }
        }
    }

    /// Droplets that joined the film in cell `c` now: `mass` kg with momentum `momentum`
    /// (kg m/s; its part along the wall pushes the film over the next step) at `temperature` K
    /// (0: the film's liquid temperature).
    pub fn deposit(&mut self, c: usize, mass: f64, momentum: V3, temperature: f64) {
        if c >= self.n_cells() || !(mass.is_finite() && mass > 0.0) {
            return;
        }
        let v = mass / self.liquid.density;
        let t = if temperature > 0.0 { temperature } else { self.liquid.temperature };
        self.volume[c] += v;
        self.heat[c] += v * t;
        self.impulse[c] = add(self.impulse[c], along_wall(momentum, self.mesh.normal[c]));
        self.deposited_now[c] += mass;
        self.budget.deposited += mass;
        // with the film's heat on: the droplets' kinetic energy turns into heat in it, and their
        // salt comes with them
        if let Some(th) = self.thermal.as_mut() {
            let cw = th.settings.liquid.specific_heat;
            let kinetic = dot(momentum, momentum) / (2.0 * mass);
            self.heat[c] += kinetic / (cw * self.liquid.density);
            th.budget.brought += mass * cw * t + kinetic;
            th.arrived_now[c] += mass;
            let s = th.salinity();
            if let Some(x) = th.salt.get_mut(c) {
                *x += mass * s / 1000.0;
            }
        }
    }

    /// Steady runs: the droplets that reach each cell per second, `(cell, kg/s, momentum flux N,
    /// temperature K)`, replacing the ones before.
    pub fn set_rates(&mut self, hits: &[(usize, f64, V3, f64)]) {
        self.rate.iter_mut().for_each(|r| *r = 0.0);
        self.rate_heat.iter_mut().for_each(|r| *r = 0.0);
        self.force.iter_mut().for_each(|f| *f = [0.0; 3]);
        for &(c, m, f, t) in hits {
            if c >= self.n_cells() || !(m.is_finite() && m >= 0.0) {
                continue;
            }
            let t = if t > 0.0 { t } else { self.liquid.temperature };
            self.rate[c] += m;
            self.rate_heat[c] += m * t;
            self.force[c] = add(self.force[c], along_wall(f, self.mesh.normal[c]));
            // with the film's heat on, the droplets' kinetic energy ½ ṁ v² = |f|²/(2ṁ) heats it
            if let (Some(th), true) = (self.thermal.as_ref(), m > 0.0) {
                self.rate_heat[c] += dot(f, f) / (2.0 * m) / th.settings.liquid.specific_heat;
            }
        }
    }

    /// Take up to `mass` kg of liquid out of cell `c` now (liquid that splashing droplets carry
    /// away); returns what was taken.
    pub fn take(&mut self, c: usize, mass: f64) -> f64 {
        if c >= self.n_cells() || mass.is_nan() || mass <= 0.0 {
            return 0.0;
        }
        let have = self.volume[c] * self.liquid.density;
        let taken = mass.min(have);
        if have > 0.0 {
            let keep = 1.0 - taken / have;
            if let Some(th) = self.thermal.as_mut() {
                th.budget.left += self.heat[c] * (1.0 - keep) * self.liquid.density * th.settings.liquid.specific_heat;
                if let Some(x) = th.salt.get_mut(c) {
                    *x *= keep;
                }
            }
            self.volume[c] *= keep;
            self.heat[c] *= keep;
        }
        self.budget.removed += taken;
        taken
    }

    /// Thickness of each cell, m.
    pub fn thickness(&self) -> Vec<f64> {
        self.volume.iter().zip(&self.mesh.area).map(|(v, a)| v / a).collect()
    }

    /// Liquid in the film, kg.
    pub fn mass(&self) -> f64 {
        self.volume.iter().sum::<f64>() * self.liquid.density
    }

    /// Film temperature of each cell, K (the liquid's where it is dry).
    pub fn temperature(&self) -> Vec<f64> {
        self.volume.iter().zip(&self.heat).map(|(v, e)| if *v > 0.0 { e / v } else { self.liquid.temperature }).collect()
    }

    /// The film's pressure in each cell, Pa: the gas's plus the film's own weight across it.
    fn film_pressure(&self, h: &[f64]) -> Vec<f64> {
        let rho = self.liquid.density;
        (0..self.n_cells()).map(|c| self.pressure[c] - rho * dot(self.gravity, self.mesh.normal[c]) * h[c]).collect()
    }

    /// The driving force per volume G = ρ g_t − ∇_s p in each cell, N/m³, with the pressure
    /// gradient of Gauss's theorem over the cell's edges.
    fn driving_force(&self, h: &[f64]) -> Vec<V3> {
        let p = self.film_pressure(h);
        let n = self.n_cells();
        let mut grad = vec![[0.0; 3]; n];
        for e in &self.mesh.edges {
            let (a, b) = (e.p as usize, e.n as usize);
            let w = e.weight();
            let pe = w * p[a] + (1.0 - w) * p[b];
            grad[a] = add(grad[a], scale(e.mp, pe * e.length));
            grad[b] = add(grad[b], scale(e.mn, pe * e.length));
        }
        for r in &self.mesh.rims {
            let c = r.cell as usize;
            grad[c] = add(grad[c], scale(r.normal, p[c] * r.length));
        }
        let rho = self.liquid.density;
        (0..n)
            .map(|c| {
                let g = scale(grad[c], 1.0 / self.mesh.area[c]);
                along_wall(sub(scale(self.gravity, rho), g), self.mesh.normal[c])
            })
            .collect()
    }

    /// The droplets' push per area along the wall in each cell over a step of `dt` seconds
    /// (0: the steady force only), Pa.
    fn push(&self, dt: f64) -> Vec<V3> {
        (0..self.n_cells())
            .map(|c| {
                let j = if dt > 0.0 { scale(self.impulse[c], 1.0 / dt) } else { [0.0; 3] };
                scale(add(self.force[c], j), 1.0 / self.mesh.area[c])
            })
            .collect()
    }

    /// Mean velocity of the film in each cell, m/s: Ū = (h/μ)(τ/2 + h G/3 + S/3).
    pub fn velocity(&self) -> Vec<V3> {
        self.velocities(false)
    }

    /// Velocity of the film's surface in each cell, m/s: u_s = (h/μ)(τ + h G/2 + S/2).
    pub fn surface_velocity(&self) -> Vec<V3> {
        self.velocities(true)
    }

    fn velocities(&self, surface: bool) -> Vec<V3> {
        let h = self.thickness();
        let g = self.driving_force(&h);
        let s = self.push(0.0);
        let mu = self.liquid.viscosity;
        let (kt, kg) = if surface { (1.0, 0.5) } else { (0.5, 1.0 / 3.0) };
        (0..self.n_cells())
            .map(|c| {
                let f = add(add(scale(self.shear[c], kt), scale(g[c], kg * h[c])), scale(s[c], kg));
                scale(along_wall(f, self.mesh.normal[c]), h[c] / mu)
            })
            .collect()
    }

    /// The volume fluxes for the thicknesses now, with the droplets' push `s` (Pa per cell).
    fn fluxes(&self, s: &[V3]) -> Fluxes {
        let n = self.n_cells();
        let h = self.thickness();
        let p = self.film_pressure(&h);
        let (rho, mu) = (self.liquid.density, self.liquid.viscosity);
        let g = self.gravity;
        let mut rate = vec![0.0; n];
        let mut edge = Vec::with_capacity(self.mesh.edges.len());
        for e in &self.mesh.edges {
            let (a, b) = (e.p as usize, e.n as usize);
            let d = e.dp + e.dn;
            let w = e.weight();
            let drive = rho * dot(g, e.normal) - (p[b] - p[a]) / d;
            let shear = dot(add(scale(self.shear[a], w), scale(self.shear[b], 1.0 - w)), e.normal);
            let push = dot(add(scale(s[a], w), scale(s[b], 1.0 - w)), e.normal);
            let (ca, cb) = (drive / (3.0 * mu), (shear + 2.0 / 3.0 * push) / (2.0 * mu));
            let q = godunov(h[a], h[b], ca, cb);
            edge.push(q * e.length);
            // the fastest kinematic wave and the hydrostatic spreading across the edge
            let wave = wave_speed(h[a], ca, cb).abs().max(wave_speed(h[b], ca, cb).abs());
            let hu = h[a].max(h[b]);
            let gn = 0.5 * (dot(g, self.mesh.normal[a]).abs() + dot(g, self.mesh.normal[b]).abs());
            let spread = hu * hu * hu / (3.0 * mu) * rho * gn / d;
            let k = (wave + spread) * e.length;
            rate[a] += k / self.mesh.area[a];
            rate[b] += k / self.mesh.area[b];
        }
        let mut rim = vec![0.0; self.mesh.rims.len()];
        // the liquid fed in and the droplets' steady rates fill a cell at most by its own film
        // (or a wet film's thickness) per step, which also starts a dry film
        let fill = |c: usize, mass_flow: f64| mass_flow / (rho * self.volume[c].max(self.mesh.area[c] * WET_THICKNESS));
        for (i, r) in self.mesh.rims.iter().enumerate() {
            let c = r.cell as usize;
            if self.feed[i] > 0.0 {
                rate[c] += fill(c, self.feed[i]);
            }
            if r.beyond == Beyond::Closed {
                continue;
            }
            // nothing comes back from beyond: the film's own flux, outward only
            let drive = rho * dot(g, r.normal);
            let tau = dot(self.shear[c], r.normal) + 2.0 / 3.0 * dot(s[c], r.normal);
            let (ca, cb) = (drive / (3.0 * mu), tau / (2.0 * mu));
            rim[i] = flux(h[c], ca, cb).max(0.0) * r.length;
            rate[c] += wave_speed(h[c], ca, cb).abs() * r.length / self.mesh.area[c];
        }
        for (c, &m) in self.rate.iter().enumerate() {
            if m > 0.0 {
                rate[c] += fill(c, m);
            }
        }
        Fluxes { edge, rim, rate: rate.iter().copied().fold(0.0, f64::max) }
    }

    /// Step the film by `dt` with the fluxes `fl` and the steady sources: no cell gives more than
    /// it holds. Returns Σ |change of volume| over the cells, m³.
    fn apply(&mut self, fl: &Fluxes, dt: f64) -> f64 {
        let n = self.n_cells();
        let rho = self.liquid.density;
        // what each cell would give over the step
        let mut out = vec![0.0; n];
        for (e, &f) in self.mesh.edges.iter().zip(&fl.edge) {
            if f > 0.0 {
                out[e.p as usize] += f;
            } else if f < 0.0 {
                out[e.n as usize] -= f;
            }
        }
        for (r, &f) in self.mesh.rims.iter().zip(&fl.rim) {
            out[r.cell as usize] += f;
        }
        let limit: Vec<f64> = (0..n).map(|c| if out[c] * dt > self.volume[c] { self.volume[c] / (out[c] * dt) } else { 1.0 }).collect();
        let temperature = self.temperature();
        let mut dv = vec![0.0; n];
        let mut de = vec![0.0; n];
        // with the film's heat on: the liquid each cell takes in (m³), the heat brought and lost
        // (m³ K), and the salt carried with the liquid (kg)
        let thermal = self.thermal.is_some();
        let (salinity, conc) = match self.thermal.as_ref().filter(|t| !t.salt.is_empty()) {
            Some(t) => (t.salinity(), (0..n).map(|c| if self.volume[c] > 0.0 { t.salt[c] / self.volume[c] } else { 0.0 }).collect()),
            None => (0.0, vec![]),
        };
        let salty = !conc.is_empty();
        let mut inflow = if thermal { vec![0.0; n] } else { vec![] };
        let mut ds = if salty { vec![0.0; n] } else { vec![] };
        let (mut brought, mut lost) = (0.0, 0.0);
        for (e, &f) in self.mesh.edges.iter().zip(&fl.edge) {
            let (a, b) = (e.p as usize, e.n as usize);
            let (v, t) = if f > 0.0 { (f * limit[a] * dt, temperature[a]) } else { (f * limit[b] * dt, temperature[b]) };
            dv[a] -= v;
            dv[b] += v;
            de[a] -= v * t;
            de[b] += v * t;
            if thermal {
                if v > 0.0 {
                    inflow[b] += v;
                } else {
                    inflow[a] -= v;
                }
                if salty {
                    let m = v * if f > 0.0 { conc[a] } else { conc[b] };
                    ds[a] -= m;
                    ds[b] += m;
                }
            }
        }
        let liquid_t = self.liquid.temperature;
        for (i, (r, &f)) in self.mesh.rims.iter().zip(&fl.rim).enumerate() {
            let c = r.cell as usize;
            if f > 0.0 {
                let v = f * limit[c] * dt;
                dv[c] -= v;
                de[c] -= v * temperature[c];
                if let Beyond::Open(k) = r.beyond {
                    self.budget.left[k as usize] += v * rho;
                }
                if thermal {
                    lost += v * temperature[c];
                    if salty {
                        ds[c] -= v * conc[c];
                    }
                }
            }
            let fed = self.feed[i];
            if fed > 0.0 {
                dv[c] += fed / rho * dt;
                de[c] += fed / rho * dt * liquid_t;
                self.budget.fed += fed * dt;
                if thermal {
                    brought += fed / rho * dt * liquid_t;
                    inflow[c] += fed / rho * dt;
                    if salty {
                        ds[c] += fed * dt * salinity / 1000.0;
                    }
                }
            }
        }
        let mut change = 0.0;
        for c in 0..n {
            if self.rate[c] > 0.0 {
                dv[c] += self.rate[c] / rho * dt;
                de[c] += self.rate_heat[c] / rho * dt;
                self.budget.deposited += self.rate[c] * dt;
                if thermal {
                    brought += self.rate_heat[c] / rho * dt;
                    inflow[c] += self.rate[c] / rho * dt;
                    if salty {
                        ds[c] += self.rate[c] * dt * salinity / 1000.0;
                    }
                }
            }
            self.volume[c] += dv[c];
            self.heat[c] += de[c];
            if self.volume[c] < 0.0 {
                // what rounding of an emptied cell leaves below zero
                self.budget.removed += self.volume[c] * rho;
                self.volume[c] = 0.0;
            }
            if self.volume[c] <= 0.0 {
                if thermal {
                    lost += self.heat[c];
                }
                self.heat[c] = 0.0;
            }
            change += dv[c].abs();
        }
        if let Some(th) = self.thermal.as_mut() {
            let k = rho * th.settings.liquid.specific_heat;
            th.budget.brought += brought * k;
            th.budget.left += lost * k;
            for (a, v) in th.arrived_now.iter_mut().zip(&inflow) {
                *a += v * rho;
            }
            for (c, d) in ds.iter().enumerate() {
                th.salt[c] = (th.salt[c] + d).max(0.0);
                if self.volume[c] <= 0.0 {
                    // the salt of a cell that ran dry stays on the wall
                    th.ice_salt[c] += th.salt[c];
                    th.salt[c] = 0.0;
                }
            }
        }
        change
    }

    /// Advance the film by `dt` seconds of the flow, in steps of its own; returns how many.
    pub fn advance(&mut self, dt: f64) -> usize {
        if !(dt.is_finite() && dt > 0.0) {
            return 0;
        }
        let s = self.push(dt);
        for c in 0..self.n_cells() {
            self.deposition[c] = (self.deposited_now[c] / dt + self.rate[c]) / self.mesh.area[c];
        }
        let mut left = dt;
        let mut steps = 0;
        while left > 0.0 {
            let fl = self.fluxes(&s);
            let mut h = if fl.rate > 0.0 { self.courant / fl.rate } else { left };
            if steps + 1 >= MAX_SUBSTEPS && h < left {
                h = left;
                self.note(format!("the liquid film needed more than {MAX_SUBSTEPS} steps of its own in one time step of the flow; the rest of the step was taken at once (a shorter time step keeps it accurate)"));
            }
            let h = h.min(left);
            self.apply(&fl, h);
            if self.thermal.is_some() {
                self.thermal_step(h, true);
            }
            left -= h;
            steps += 1;
        }
        self.impulse.iter_mut().for_each(|j| *j = [0.0; 3]);
        self.deposited_now.iter_mut().for_each(|m| *m = 0.0);
        if self.thermal.is_some() {
            self.thermal_end_step(dt);
        }
        self.time += dt;
        self.steps += steps as u64;
        steps
    }

    /// Steady runs: step the film with the steady sources until its liquid no longer changes
    /// (or [`FilmRun::settle_steps`] steps); returns whether it settled.
    pub fn settle(&mut self) -> bool {
        let s = self.push(0.0);
        for c in 0..self.n_cells() {
            self.deposition[c] = self.rate[c] / self.mesh.area[c];
        }
        let rho = self.liquid.density;
        let inflow = (self.rate.iter().sum::<f64>() + self.feed.iter().sum::<f64>()) / rho;
        let mut steps = 0u64;
        let mut settled = false;
        let mut last = vec![0.0; self.mesh.rims.len()];
        // with the film's heat on its heat settles too (a film whose liquid does not move, in
        // steps of its own: the heat's steps are implicit)
        let thermal = self.thermal.is_some();
        while steps < self.settle_steps as u64 {
            let fl = self.fluxes(&s);
            if fl.rate <= 0.0 && !thermal {
                // nothing moves the film: settled when nothing comes in either
                settled = inflow <= 0.0;
                break;
            }
            let dt = if fl.rate > 0.0 { self.courant / fl.rate } else { HEAT_SETTLE_STEP };
            let outflow: f64 = fl.rim.iter().sum();
            let before = self.heat_step_start().map(|b| (b, self.temperature(), self.volume.clone()));
            let change = self.apply(&fl, dt);
            last.clone_from(&fl.rim);
            steps += 1;
            let mut done = fl.rate <= 0.0 || change / dt <= SETTLE_TOLERANCE * (inflow + outflow).max(1e-300);
            if let Some((budget, t, volume)) = before {
                // the liquid it gains and loses over the whole step: moved, evaporated and frozen
                self.thermal_step(dt, false);
                let change: f64 = self.volume.iter().zip(&volume).map(|(a, b)| (a - b).abs()).sum();
                done = (fl.rate <= 0.0 || change / dt <= SETTLE_TOLERANCE * (inflow + outflow).max(1e-300)) && self.heat_settling(dt, &t, &budget);
                if done || steps == self.settle_steps as u64 {
                    self.heat_settled(dt, &budget);
                }
            }
            if done {
                settled = true;
                break;
            }
        }
        // the settled rates through the film, kg/s
        let mut left = vec![0.0; self.mesh.sides.len()];
        for (r, f) in self.mesh.rims.iter().zip(&last) {
            if let Beyond::Open(k) = r.beyond {
                left[k as usize] += f * rho;
            }
        }
        self.steps += steps;
        self.settled = Some(Settled { settled, steps, deposited: self.rate.iter().sum(), fed: self.feed.iter().sum(), left });
        if !settled {
            self.note(format!("the liquid film had not settled after {steps} steps of its own: run the case in time for a film that keeps changing"));
        }
        settled
    }

    /// What the film holds now and where its liquid came from and went.
    pub fn results(&self, time: f64) -> FilmResults {
        let h = self.thickness();
        let walls = self
            .mesh
            .walls
            .iter()
            .enumerate()
            .map(|(w, name)| {
                let cells: Vec<usize> = (0..self.n_cells()).filter(|&c| self.mesh.wall[c] as usize == w).collect();
                let area: f64 = cells.iter().map(|&c| self.mesh.area[c]).sum();
                let wet: Vec<usize> = cells.iter().copied().filter(|&c| h[c] >= WET_THICKNESS).collect();
                let wetted: f64 = wet.iter().map(|&c| self.mesh.area[c]).sum();
                let wet_volume: f64 = wet.iter().map(|&c| self.volume[c]).sum();
                FilmWallResult {
                    boundary: name.clone(),
                    area,
                    wetted,
                    mass: cells.iter().map(|&c| self.volume[c]).sum::<f64>() * self.liquid.density,
                    mean_thickness: if wetted > 0.0 { wet_volume / wetted } else { 0.0 },
                    max_thickness: cells.iter().map(|&c| h[c]).fold(0.0, f64::max),
                }
            })
            .collect();
        let sides = |v: &[f64]| self.mesh.sides.iter().cloned().zip(v.iter().copied()).collect::<Vec<_>>();
        match &self.settled {
            Some(s) => FilmResults {
                time,
                steady: true,
                walls,
                initial: self.budget.initial,
                deposited: s.deposited,
                fed: s.fed,
                left: sides(&s.left),
                settled: s.settled,
                steps: s.steps,
                heat: self.heat_results(),
            },
            None => FilmResults {
                time,
                steady: false,
                walls,
                initial: self.budget.initial,
                deposited: self.budget.deposited,
                fed: self.budget.fed,
                left: sides(&self.budget.left),
                settled: false,
                steps: self.steps,
                heat: self.heat_results(),
            },
        }
    }

    /// The film's fields on the boundary faces of a mesh with `n_boundary` of them (NaN where
    /// there is no film): name, unit, components, values.
    pub fn fields(&self, n_boundary: usize) -> Vec<(&'static str, &'static str, usize, Vec<f64>)> {
        let ni = self.mesh.n_internal;
        let h = self.thickness();
        let u = self.velocity();
        let mut th = vec![f64::NAN; n_boundary];
        let mut m = vec![f64::NAN; n_boundary];
        let mut dep = vec![f64::NAN; n_boundary];
        let mut vel = vec![f64::NAN; 3 * n_boundary];
        for (c, &f) in self.mesh.faces.iter().enumerate() {
            let b = f - ni;
            if b >= n_boundary {
                continue;
            }
            th[b] = h[c];
            m[b] = h[c] * self.liquid.density;
            dep[b] = self.deposition[c];
            vel[3 * b..3 * b + 3].copy_from_slice(&u[c]);
        }
        let mut v = vec![("Film thickness", "m", 1, th), ("Film velocity", "m/s", 3, vel), ("Film mass per area", "kg/m²", 1, m), ("Film deposition rate", "kg/(m²·s)", 1, dep)];
        if self.with_heat {
            let t = self.temperature();
            let mut tf = vec![f64::NAN; n_boundary];
            for (c, &f) in self.mesh.faces.iter().enumerate() {
                if let Some(x) = tf.get_mut(f - ni) {
                    *x = t[c];
                }
            }
            v.push(("Film temperature", "K", 1, tf));
        }
        for (name, unit, cells) in self.heat_fields() {
            let mut x = vec![f64::NAN; n_boundary];
            for (c, &f) in self.mesh.faces.iter().enumerate() {
                if let Some(y) = x.get_mut(f - ni) {
                    *y = cells[c];
                }
            }
            v.push((name, unit, 1, x));
        }
        v
    }

    /// Write the film's state into a checkpoint.
    pub fn save(&self, w: &mut Writer) {
        w.f64s("film.volume", &self.volume);
        w.f64s("film.heat", &self.heat);
        let b = &self.budget;
        w.f64s("film.budget", &[b.initial, b.deposited, b.fed, b.removed, self.time]);
        w.f64s("film.left", &b.left);
        // the droplets that have reached it since its last step, and those of a steady run
        w.f64s("film.landed", &self.deposited_now);
        w.f64s("film.impulse", self.impulse.as_flattened());
        w.f64s("film.deposition", &self.deposition);
        w.f64s("film.rate", &self.rate);
        w.f64s("film.rate_heat", &self.rate_heat);
        w.f64s("film.force", self.force.as_flattened());
        self.save_heat(w);
    }

    /// Read what [`FilmRun::save`] wrote (a checkpoint without a film starts it afresh).
    pub fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        if !r.has("film.volume") {
            return Ok(());
        }
        let v = r.f64s("film.volume")?;
        if v.len() != self.volume.len() {
            return Err(CheckpointError::Mismatch("the liquid film of the checkpoint has another number of wall faces".into()));
        }
        self.volume = v;
        r.f64s_into("film.heat", &mut self.heat)?;
        let b = r.f64s("film.budget")?;
        if let [initial, deposited, fed, removed, time] = b[..] {
            self.budget.initial = initial;
            self.budget.deposited = deposited;
            self.budget.fed = fed;
            self.budget.removed = removed;
            self.time = time;
        }
        let left = r.f64s("film.left")?;
        if left.len() == self.budget.left.len() {
            self.budget.left = left;
        }
        // (a file from before these were kept has none of them)
        if r.has("film.landed") {
            r.f64s_into("film.landed", &mut self.deposited_now)?;
            r.f64s_into("film.impulse", self.impulse.as_flattened_mut())?;
            r.f64s_into("film.deposition", &mut self.deposition)?;
            r.f64s_into("film.rate", &mut self.rate)?;
            r.f64s_into("film.rate_heat", &mut self.rate_heat)?;
            r.f64s_into("film.force", self.force.as_flattened_mut())?;
        }
        self.load_heat(r)
    }
}

/// A film shared between the flow solver, which steps it with the gas's shear, and the particle
/// tracking, which puts the droplets into it.
#[derive(Clone, Debug)]
pub struct FilmLink(Arc<Mutex<FilmRun>>);

impl FilmLink {
    pub fn new(run: FilmRun) -> FilmLink {
        FilmLink(Arc::new(Mutex::new(run)))
    }

    pub fn lock(&self) -> MutexGuard<'_, FilmRun> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }
}
