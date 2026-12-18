// SPDX-License-Identifier: AGPL-3.0-or-later
//! Population balance of the dispersed phase of the Eulerian model: bubble (or drop) size classes
//! that share the dispersed phase's velocity, with break-up and coalescence moving volume
//! between them (the discrete method; STAR-CCM+ "MUSIG"-type size groups, Fluent "Population
//! Balance, discrete").
//!
//! Class i has the bubble volume x_i (a geometric progression) and the volume fraction α_i of the
//! cell; the number density is N_i = α_i / x_i. Transport: each class's volume is carried by the
//! dispersed phase's volume flux of the face, in the share the donor cell has of it (so Σα_i =
//! α_d exactly where the flux is). Sources, in every cell once per time step:
//!
//! ```text
//! dN_i/dt = Σ_{j≤k} (1 − ½δ_jk) h_jk N_j N_k η_i(x_j + x_k)  −  N_i Σ_k h_ik N_k
//!         + Σ_k N_k ∫_0^{1/2} γ_k(f) [η_i(f x_k) + η_i((1 − f) x_k)] df  −  N_i Σ... (break-up loss)
//! ```
//!
//! with η_i(v) the fixed-pivot share of a bubble of volume v that falls between the pivots x_i and
//! x_{i+1}: the number goes to the two in the proportions that keep both the number and the volume
//! (Kumar & Ramkrishna 1996, *On the solution of population balance equations by discretization –
//! I. A fixed pivot technique*, Chem. Eng. Sci. 51(8), 1311–1332). Volume is conserved to
//! round-off; a bubble made smaller than the smallest class or larger than the largest is put in
//! that class with its volume (the number is not kept there).
//!
//! * Break-up (Luo & Svendsen 1996, *Theoretical model for drop and bubble breakup in turbulent
//!   dispersions*, AIChE J. 42(5), 1225–1233): a bubble of diameter d breaks into daughters of
//!   volume fractions f and 1 − f at the rate per bubble
//!   γ(f) = C (1 − α_d) (ε/d²)^{1/3} ∫_{ξ_min}^1 (1 + ξ)² ξ^{−11/3} exp(−12 c_f σ/(β ρ_c ε^{2/3}
//!   d^{5/3} ξ^{11/3})) dξ, with c_f = f^{2/3} + (1 − f)^{2/3} − 1, ξ = eddy size / d, ξ_min = 11.4 η/d
//!   (η the Kolmogorov length), C = 0.923, β = 2.
//! * Coalescence (Prince & Blanch 1990, *Bubble coalescence and break-up in air-sparged bubble
//!   columns*, AIChE J. 36(10), 1485–1499): h_jk = θ_jk λ_jk, the turbulent collision rate
//!   θ = (π/4)(d_j + d_k)² (u_j² + u_k²)^{1/2}, u = 1.4 ε^{1/3} d^{1/3}, times the efficiency
//!   λ = exp(−t_drain/τ_contact), t_drain = (r³ρ_c/(16σ))^{1/2} ln(h₀/h_f), τ = r^{2/3}/ε^{1/3},
//!   r = ½(1/r_j + 1/r_k)^{−1}.
//!
//! * Two constant kernels check the scheme against exact solutions and need no turbulence:
//!   coalescence at a constant rate β for every pair (Smoluchowski 1917: N = N₀/(1 + β N₀ t/2),
//!   the volume stays) and break-up at a constant frequency γ per bubble into two daughters whose
//!   volume fractions are uniformly distributed (Ziff & McGrady 1985; McCoy & Madras 2003: N =
//!   N₀ exp(γ t), the k-th moment of the volumes changes as exp(−γ t (k − 1)/(k + 1))).
//!
//! The Sauter mean diameter d₃₂ = Σα_i / Σ(α_i/d_i) of each cell is what the interphase forces use.
//!
//! Written from the papers cited, not from any CFD code.

#![allow(clippy::needless_range_loop)]

use super::{PatchBc, TwoFluid};
use crate::FvMesh;
use fluidcraft_case::eulerian_pop::{Breakup, Coalescence};
use rayon::prelude::*;
use std::f64::consts::PI;

/// Settings of the population balance as the solver takes them.
#[derive(Clone, Debug)]
pub struct PopSettings {
    /// Class diameters at the reference density, m.
    pub diameters: Vec<f64>,
    pub breakup: Breakup,
    pub coalescence: Coalescence,
    /// A dissipation rate that holds at least, m²/s³.
    pub eps_floor: f64,
    /// Diameter of the bubbles at the start and coming in without their own, m.
    pub diameter: f64,
}

impl PopSettings {
    /// Whether break-up or coalescence take their rate from the turbulent dissipation rate (the
    /// constant kernels do not).
    pub fn needs_dissipation(&self) -> bool {
        self.breakup.needs_dissipation() || self.coalescence.needs_dissipation()
    }
}

/// Gauss–Legendre nodes and weights on [-1, 1] (10 points).
const GL10: [(f64, f64); 5] = [
    (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

/// Nodes and weights of the 10-point rule on [a, b].
fn gauss(a: f64, b: f64) -> Vec<(f64, f64)> {
    let (h, m) = (0.5 * (b - a), 0.5 * (a + b));
    let mut v = vec![];
    for (x, w) in GL10 {
        v.push((m - h * x, h * w));
        v.push((m + h * x, h * w));
    }
    v
}

/// The state of the population balance.
pub struct PopBal {
    pub s: PopSettings,
    /// Class volumes at the reference density, m³.
    pub x: Vec<f64>,
    /// Volume fraction of each class in each cell, `frac[i][c]`.
    pub frac: Vec<Vec<f64>>,
    /// Sauter mean diameter of each cell at the reference density, m.
    pub d32_ref: Vec<f64>,
    /// The class shares (of volume) coming in through each patch (by patch index).
    pub inlet: Vec<Vec<f64>>,
    /// The start/backflow shares.
    pub default_share: Vec<f64>,
    /// Daughter quadrature on f in [0, ½].
    nodes: Vec<(f64, f64)>,
}

/// Where a bubble of volume `v` goes: (class, number weight) pairs that keep the volume.
fn distribute(x: &[f64], v: f64, out: &mut Vec<(usize, f64)>) {
    out.clear();
    let n = x.len();
    if v <= x[0] {
        out.push((0, v / x[0]));
    } else if v >= x[n - 1] {
        out.push((n - 1, v / x[n - 1]));
    } else {
        let i = x.partition_point(|&xi| xi <= v) - 1;
        let hi = (v - x[i]) / (x[i + 1] - x[i]);
        out.push((i, 1.0 - hi));
        out.push((i + 1, hi));
    }
}

impl PopBal {
    pub fn new(s: PopSettings, alpha: &[f64], n_patches: usize) -> PopBal {
        let x: Vec<f64> = s.diameters.iter().map(|d| PI / 6.0 * d.powi(3)).collect();
        let default_share = PopBal::share_of(&x, s.diameter);
        let frac: Vec<Vec<f64>> = (0..x.len()).map(|i| alpha.iter().map(|a| a * default_share[i]).collect()).collect();
        let mut p = PopBal { s, x, frac, d32_ref: vec![0.0; alpha.len()], inlet: vec![vec![]; n_patches], default_share, nodes: gauss(0.0, 0.5) };
        p.update_d32();
        p
    }

    /// The volume shares of the classes for bubbles of diameter `d` (split over the two pivots
    /// either side, keeping the number and the volume).
    pub fn share_of(x: &[f64], d: f64) -> Vec<f64> {
        let v = PI / 6.0 * d.powi(3);
        let mut w = vec![];
        distribute(x, v, &mut w);
        let mut s = vec![0.0; x.len()];
        for (i, n) in w {
            s[i] += n * x[i] / v;
        }
        let t: f64 = s.iter().sum();
        s.iter_mut().for_each(|a| *a /= t);
        s
    }

    pub fn n_classes(&self) -> usize {
        self.x.len()
    }

    /// d₃₂ of each cell at the reference density.
    pub fn update_d32(&mut self) {
        let d: Vec<f64> = self.s.diameters.clone();
        for c in 0..self.d32_ref.len() {
            let (mut v, mut a) = (0.0, 0.0);
            for i in 0..d.len() {
                v += self.frac[i][c];
                a += self.frac[i][c] / d[i];
            }
            self.d32_ref[c] = if a > 1e-300 { v / a } else { self.s.diameter };
        }
    }

    /// The shares of cell `c`'s volume in each class (the default where there is no dispersed volume).
    pub fn share_at(&self, c: usize, alpha: f64) -> Vec<f64> {
        if alpha > 1e-12 {
            (0..self.x.len()).map(|i| self.frac[i][c] / alpha).collect()
        } else {
            self.default_share.clone()
        }
    }

    /// Carry the classes with the dispersed volume flux `g` (m³/s per face, out of the owner when
    /// positive) over `h` s, with cell fractions `alpha` before the update. The classes sum to
    /// whatever the transport gives; [`PopBal::renormalise`] then matches them to the new α.
    pub fn advect(&mut self, m: &FvMesh, alpha: &[f64], bcs: &[PatchBc], g: &[f64], h: f64) {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let vol = m.mesh.cell_volumes();
        let nc = self.x.len();
        let mut change = vec![vec![0.0; m.n_cells()]; nc];
        for f in 0..m.mesh.n_faces() {
            if g[f] == 0.0 {
                continue;
            }
            let p = own[f];
            let share: Vec<f64> = if f < ni {
                let donor = if g[f] >= 0.0 { p } else { nb[f] };
                self.share_at(donor, alpha[donor])
            } else if g[f] >= 0.0 {
                self.share_at(p, alpha[p])
            } else {
                let patch = m.face_patch[f - ni];
                match &bcs[patch] {
                    PatchBc::Inlet { .. } if !self.inlet[patch].is_empty() => self.inlet[patch].clone(),
                    _ => self.default_share.clone(),
                }
            };
            for i in 0..nc {
                let q = g[f] * share[i];
                change[i][p] -= q;
                if f < ni {
                    change[i][nb[f]] += q;
                }
            }
        }
        for i in 0..nc {
            for c in 0..m.n_cells() {
                self.frac[i][c] = (self.frac[i][c] + h * change[i][c] / vol[c]).max(0.0);
            }
        }
    }

    /// Scale each cell's classes to sum to its dispersed fraction `alpha`.
    pub fn renormalise(&mut self, alpha: &[f64]) {
        for c in 0..alpha.len() {
            let t: f64 = (0..self.x.len()).map(|i| self.frac[i][c]).sum();
            if t > 1e-300 {
                let k = alpha[c] / t;
                for i in 0..self.x.len() {
                    self.frac[i][c] *= k;
                }
            } else if alpha[c] > 0.0 {
                for i in 0..self.x.len() {
                    self.frac[i][c] = alpha[c] * self.default_share[i];
                }
            }
        }
    }

    /// Break-up and coalescence over `dt` in every cell. `eps` the dissipation rate of each cell,
    /// `scale` the volume of a bubble against its reference volume (ρ_ref/ρ: 1 without
    /// expansion), `alpha` the cell's dispersed fraction (for the (1 − α) of Luo & Svendsen), and
    /// the liquid's density, viscosity and the surface tension.
    pub fn sources(&mut self, dt: f64, eps: &[f64], scale: &[f64], rho_c: f64, nu_c: f64, sigma: f64) {
        let nc = self.x.len();
        let this = &*self;
        let out: Vec<Option<Vec<f64>>> = (0..eps.len())
            .into_par_iter()
            .map(|c| {
                let total: f64 = (0..nc).map(|i| this.frac[i][c]).sum();
                let e = eps[c].max(this.s.eps_floor);
                if total < 1e-12 || (e <= 0.0 && this.s.needs_dissipation()) {
                    return None;
                }
                let a: Vec<f64> = (0..nc).map(|i| this.frac[i][c]).collect();
                Some(this.cell_sources(a, dt, e, scale[c], total, rho_c, nu_c, sigma))
            })
            .collect();
        for (c, o) in out.into_iter().enumerate() {
            if let Some(a) = o {
                for i in 0..nc {
                    self.frac[i][c] = a[i];
                }
            }
        }
        self.update_d32();
    }

    /// The sources of one cell over `dt` (what [`PopBal::sources`] does to each cell it does not skip): the classes `a` after break-up and
    /// coalescence, scaled to the cell's fraction `alpha`; `a` as it is when no kernel has a rate above zero. Public (and hidden) so that
    /// the tests of the device solver can compare its kernel with it cell by cell.
    #[doc(hidden)]
    #[allow(clippy::too_many_arguments)]
    pub fn cell_sources(&self, mut a: Vec<f64>, dt: f64, eps: f64, scale: f64, alpha: f64, rho_c: f64, nu_c: f64, sigma: f64) -> Vec<f64> {
        let nc = self.x.len();
        let xl: Vec<f64> = self.x.iter().map(|x| x * scale).collect();
        let d: Vec<f64> = self.s.diameters.iter().map(|d| d * scale.cbrt()).collect();
        let mut tmp = vec![];
        // coalescence rate coefficients h_jk, 1/(s·(1/m³))
        let mut hjk = vec![vec![0.0; nc]; nc];
        if let Coalescence::PrinceBlanch { initial_film, final_film, factor } = self.s.coalescence {
            let ln_film = (initial_film / final_film).ln();
            for j in 0..nc {
                for k in j..nc {
                    let (dj, dk) = (d[j], d[k]);
                    let u = |d: f64| 1.4 * eps.cbrt() * d.cbrt();
                    let theta = 0.25 * PI * (dj + dk).powi(2) * (u(dj).powi(2) + u(dk).powi(2)).sqrt();
                    let r = 0.5 / (1.0 / (0.5 * dj) + 1.0 / (0.5 * dk));
                    let t_drain = (r.powi(3) * rho_c / (16.0 * sigma.max(1e-12))).sqrt() * ln_film;
                    let tau = r.powf(2.0 / 3.0) / eps.cbrt();
                    // the efficiency of Prince & Blanch (1990): exp(-t_drain/tau), the plain ratio of the film's drainage time to the contact time
                    let lam = (-(t_drain / tau)).exp();
                    hjk[j][k] = factor * theta * lam;
                    hjk[k][j] = hjk[j][k];
                }
            }
        }
        if let Coalescence::Constant { rate } = self.s.coalescence {
            hjk.iter_mut().for_each(|r| r.iter_mut().for_each(|v| *v = rate));
        }
        // break-up: per parent class k, the daughters: rate per bubble at each node of f
        let mut brk: Vec<Vec<(f64, f64)>> = vec![vec![]; nc];
        if let Breakup::LuoSvendsen { coefficient, beta } = self.s.breakup {
            let eta = (nu_c.powi(3) / eps).powf(0.25);
            for k in 0..nc {
                let xi_min = 11.4 * eta / d[k];
                if xi_min >= 1.0 {
                    continue;
                }
                let pre = coefficient * (1.0 - alpha).max(0.0) * (eps / (d[k] * d[k])).cbrt();
                let chi = 12.0 * sigma / (beta * rho_c * eps.powf(2.0 / 3.0) * d[k].powf(5.0 / 3.0));
                let inner = gauss(xi_min.ln(), 0.0);
                for &(f, w) in &self.nodes {
                    let cf = f.powf(2.0 / 3.0) + (1.0 - f).powf(2.0 / 3.0) - 1.0;
                    let integral: f64 = inner
                        .iter()
                        .map(|&(t, wt)| {
                            let xi = t.exp();
                            wt * xi * (1.0 + xi).powi(2) * xi.powf(-11.0 / 3.0) * (-chi * cf * xi.powf(-11.0 / 3.0)).exp()
                        })
                        .sum();
                    brk[k].push((f, w * pre * integral));
                }
            }
        }
        if let Breakup::Constant { frequency } = self.s.breakup {
            // uniform daughters on (0, 1): the pair (f, 1 − f) with f up to ½ has twice the density
            for k in 0..nc {
                brk[k] = self.nodes.iter().map(|&(f, w)| (f, w * 2.0 * frequency)).collect();
            }
        }
        let any_brk = brk.iter().any(|b| !b.is_empty());
        let any_coal = hjk.iter().any(|r| r.iter().any(|&v| v > 0.0));
        if !any_brk && !any_coal {
            return a;
        }
        let mut t = 0.0;
        let mut guard = 0;
        let mut dn = vec![0.0; nc];
        while t < dt && guard < 400 {
            guard += 1;
            let n: Vec<f64> = (0..nc).map(|i| a[i] / xl[i]).collect();
            dn.iter_mut().for_each(|v| *v = 0.0);
            let mut loss = vec![0.0; nc];
            if any_coal {
                for j in 0..nc {
                    for k in j..nc {
                        let r = hjk[j][k] * n[j] * n[k] * if j == k { 0.5 } else { 1.0 };
                        if r <= 0.0 {
                            continue;
                        }
                        dn[j] -= r;
                        dn[k] -= r;
                        distribute(&xl, xl[j] + xl[k], &mut tmp);
                        for &(i, w) in &tmp {
                            dn[i] += r * w;
                        }
                    }
                    loss[j] += (0..nc).map(|k| hjk[j][k] * n[k]).sum::<f64>();
                }
            }
            if any_brk {
                for k in 0..nc {
                    for &(f, g) in &brk[k] {
                        let r = g * n[k];
                        if r <= 0.0 {
                            continue;
                        }
                        dn[k] -= r;
                        for v in [f * xl[k], (1.0 - f) * xl[k]] {
                            distribute(&xl, v, &mut tmp);
                            for &(i, w) in &tmp {
                                dn[i] += r * w;
                            }
                        }
                        loss[k] += g;
                    }
                }
            }
            let fastest = loss.iter().copied().fold(0.0, f64::max);
            let h = if fastest > 0.0 { (0.2 / fastest).min(dt - t) } else { dt - t };
            let h = if guard == 400 { dt - t } else { h };
            for i in 0..nc {
                a[i] = (a[i] + h * dn[i] * xl[i]).max(0.0);
            }
            t += h;
        }
        // volume is conserved by the scheme; remove the round-off
        let after: f64 = a.iter().sum();
        if after > 0.0 {
            let k = alpha / after;
            a.iter_mut().for_each(|v| *v *= k);
        }
        a
    }

    /// Number of bubbles per m³ of mixture in the cell (at the reference density scaled by `scale`).
    pub fn number_density(&self, c: usize, scale: f64) -> f64 {
        (0..self.x.len()).map(|i| self.frac[i][c] / (self.x[i] * scale)).sum()
    }
}

/// The dissipation rate of each cell from the turbulence model: ε = 0.09 k²/ν_t (the k-ε
/// relation, ε = β* k ω for k-ω), 0 without turbulence.
pub fn dissipation(s: &TwoFluid) -> Vec<f64> {
    let n = s.m.n_cells();
    match &s.turbulence {
        Some(t) => match t.k() {
            Some(k) => {
                let nut = t.nut();
                (0..n).map(|c| if nut[c] > 1e-300 { 0.09 * k[c] * k[c] / nut[c] } else { 0.0 }).collect()
            }
            None => vec![0.0; n],
        },
        None => vec![0.0; n],
    }
}

impl TwoFluid {
    /// Break-up and coalescence over one time step (after the transport of the classes). Public (and hidden) so that the tests of the device solver can run
    /// this stage alone from a state.
    #[doc(hidden)]
    pub fn population_step(&mut self, dt: f64) {
        let eps = dissipation(self);
        let scale = self.volume_scale();
        let pr = self.settings.pair;
        let nu = pr.mu_c / pr.rho_c;
        if let Some(mut pop) = self.pop.take() {
            pop.sources(dt, &eps, &scale, pr.rho_c, nu, pr.surface_tension);
            self.pop = Some(pop);
        }
    }

    /// Volume of a bubble against its reference volume, ρ_ref/ρ (1 where the gas keeps its density).
    pub(crate) fn volume_scale(&self) -> Vec<f64> {
        match &self.gas {
            Some(g) if g.started => g.rho.iter().map(|r| self.settings.pair.rho_d / r).collect(),
            _ => vec![1.0; self.m.n_cells()],
        }
    }
}
