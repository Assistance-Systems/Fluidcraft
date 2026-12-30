// SPDX-License-Identifier: AGPL-3.0-or-later
//! k-ω SST turbulence model (Menter, Kuntz & Langtry 2003, "SST-2003" in the NASA Turbulence
//! Modeling Resource).
//!
//! Next to walls ω is held in the wall cells, at a value set by the [`WallTreatment`]:
//! * low y+ (the mesh resolves the viscous sublayer, y+ ≲ 1): Menter's ω_vis = 6 ν / (β₁ d²),
//!   d the wall distance of the cell centre, and k = 0 on the wall;
//! * all y+ (default): ω = √(ω_vis² + ω_log²) with the log-layer value
//!   ω_log = u_τ / (√β* κ d), u_τ from Spalding's wall law (the "automatic near-wall
//!   treatment" of Menter, Kuntz & Langtry 2003 and ANSYS CFX). The wall-law weight
//!   g = 1 / (1 + (11/y+)⁴) moves the k equation from the sublayer form (k = 0 on the wall,
//!   the cell's own production) to the log-layer form (no k flux into the wall, production
//!   τ_w ∂U/∂y = u_τ³ / (κ d)) around y+ ≈ 11, where the buffer layer is. With y+ ≈ 1 this is
//!   the low-y+ treatment within a fraction of a percent; at y+ 30–300 it is a wall function;
//! * wall functions (high y+): the log-layer form where y+ ≥ 11.06 (u+ = y+ meets the log
//!   law there), the sublayer form below, as the standard wall functions of Launder & Spalding.
//!
//! The momentum equation gets the wall shear from the same wall law except at low y+
//! ([`super::WallState`]).
//!
//! With [`KOmegaSst::with_des`] the model is the RANS part of a detached-eddy simulation
//! ([`super::des`]): the destruction of k takes the hybrid length scale.
//!
//! With [`KOmegaSst::with_sas`] the model is SST-SAS ([`super::sas`]): the ω equation gets the
//! scale-adaptive source Q_SAS.
//!
//! With [`KOmegaSst::with_transition`] the model carries Menter's γ transition equation
//! ([`super::gamma`]): γ scales the production and destruction of k, the production takes the
//! Kato–Launder form ν_t S Ω, and F1 stays 1 in laminar boundary layers.
//!
//! With [`KOmegaSst::with_gamma_re_theta`] it carries the γ and R̃e_θt equations of Langtry &
//! Menter's (2009) transition model ([`super::gamma_re_theta`]): the effective intermittency
//! scales SST's own production and the destruction of k, and F1 stays 1 in laminar layers.
//!
//! Three details keep the near-wall solution accurate and robust:
//! * k and ω are convected with a TVD blend of upwind and linear interpolation
//!   ([`super::solve_transport`]). Unlimited linear upwind overshoots where ω changes by
//!   orders of magnitude between cells (the leading edge of a plate), drives k and ω to their
//!   floors and can keep a boundary layer laminar for good.
//! * The diffusion of ω between two cells uses the flux of the near-wall profile
//!   ω ∝ 1/y² (exact for ψ = ω^(-1/2) varying linearly), not of a straight line: a linear
//!   difference across the steep near-wall profile pushes too much ω out of the wall cells,
//!   makes ω too high in the buffer layer and the skin friction too low, the more so the
//!   thicker the first cell. The factor is bounded by that of the exact 1/y² profile at the
//!   cells' wall distances and by 1, so it never decouples cells.
//! * The production and the destruction of ω are taken as their mean over each cell for the
//!   profile of ω around it ([`near_wall_source_factor`]), not at the cell centre. The diffusion
//!   of the 1/y² profile above is then balanced by the destruction on any graded mesh, to
//!   rounding; with the centre value the second cell's destruction is 1.5 times too small on a
//!   mesh that grows by 12 % per cell, ω comes out 20 to 30 % too high in the buffer layer, and
//!   the skin friction 4 to 5 % too low at y+ 1 under the first cell (−0.4 % with the mean).

use super::des::{self, Des};
use super::gamma::{self, Intermittency};
use super::gamma_re_theta::GammaReTheta;
use super::sas::Sas;
use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc, WallTreatment, BETA_STAR, KAPPA};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, par, FvMesh};
use fluidcraft_mesh::geom::dot;
use std::borrow::Cow;
use std::sync::Arc;

const A1: f64 = 0.31;
// Inner (1, k-ω) and outer (2, k-ε) constants.
const SIGMA_K: [f64; 2] = [0.85, 1.0];
const SIGMA_W: [f64; 2] = [0.5, 0.856];
const BETA: [f64; 2] = [0.075, 0.0828];
const GAMMA: [f64; 2] = [5.0 / 9.0, 0.44];
/// y+ where the sublayer's u+ = y+ meets the log law (κ = 0.41, B = 5.2).
const Y_PLUS_LAM: f64 = 11.06;

/// What the wall treatment sets in the cells next to walls.
struct NearWall {
    /// Cells held at `omega`.
    fixed: Vec<bool>,
    omega: Vec<f64>,
    /// Weight of the log-layer form of the k equation (0 in the sublayer, 1 in the log layer).
    weight: Vec<f64>,
    /// Log-layer production u_τ³ / (κ d), m²/s³.
    production: Vec<f64>,
}

/// Weight of the wall law at `y_plus`: 0 in the viscous sublayer, 1 in the log layer, ½ at the
/// edge of the sublayer.
pub fn wall_law_weight(y_plus: f64) -> f64 {
    1.0 / (1.0 + (Y_PLUS_LAM / y_plus.max(1e-12)).powi(4))
}

pub struct KOmegaSst {
    pub k: ScalarField,
    pub omega: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// Blending function F1 (1 near walls, 0 in the free stream), for output.
    pub f1: Vec<f64>,
    pub alpha: f64,
    /// Residuals of the last k and ω solves.
    pub residuals: [f64; 2],
    /// Menter's γ transition equation, when the model predicts transition.
    pub transition: Option<Intermittency>,
    /// The γ-Re_θ transition model of Langtry & Menter (2009), when that predicts transition.
    pub re_theta: Option<GammaReTheta>,
    /// The detached-eddy simulation built on the model, if any.
    pub des: Option<Des>,
    /// The scale-adaptive simulation's source of the ω equation, if the model is SST-SAS.
    pub sas: Option<Sas>,
    /// An extra source in the ω equation (1/s²) per cell: the damping of turbulence at a
    /// free-surface interface ([`RansModel::set_interface_source`]).
    pub interface_source: Option<Vec<f64>>,
    /// The plants that make and break up turbulence ([`RansModel::set_canopies`]).
    pub canopies: Vec<Arc<crate::vegetation::Canopy>>,
}

impl KOmegaSst {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow) -> KOmegaSst {
        let mut k = ScalarField::uniform(m, "k", start.k, Bc::ZeroGradient);
        let mut omega = ScalarField::uniform(m, "omega", start.omega, Bc::ZeroGradient);
        let ni = m.n_internal();
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            match *bc {
                TurbBc::Wall => {
                    k.bcs[p] = Bc::Fixed;
                    omega.bcs[p] = Bc::Fixed;
                    for f in patch.faces() {
                        k.boundary[f - ni] = 0.0;
                    }
                }
                TurbBc::Inlet(t) => {
                    k.bcs[p] = Bc::Fixed;
                    omega.bcs[p] = Bc::Fixed;
                    for f in patch.faces() {
                        k.boundary[f - ni] = t.k;
                        omega.boundary[f - ni] = t.omega;
                    }
                }
                TurbBc::ZeroGradient | TurbBc::Empty => {}
            }
        }
        let n = m.n_cells();
        let nut = (0..n).map(|c| k.cells[c] / omega.cells[c]).collect();
        KOmegaSst {
            k,
            omega,
            nut,
            f1: vec![1.0; n],
            alpha: 0.7,
            residuals: [0.0; 2],
            transition: None,
            re_theta: None,
            des: None,
            sas: None,
            interface_source: None,
            canopies: vec![],
        }
    }

    /// The same model as SST-SAS: the scale-adaptive source Q_SAS in the ω equation
    /// (Menter & Egorov 2010).
    pub fn with_sas(mut self, m: &FvMesh) -> KOmegaSst {
        self.sas = Some(Sas::new(m));
        self
    }

    /// The same model as the RANS part of a detached-eddy simulation (SST-DES, -DDES or
    /// -IDDES).
    pub fn with_des(mut self, m: &FvMesh, variant: des::Variant) -> KOmegaSst {
        self.des = Some(Des::new(m, variant, des::Base::Sst));
        self
    }

    /// The same model with Menter's γ transition equation (γ = 1 at the start and on inlets).
    pub fn with_transition(mut self, m: &FvMesh, bcs: &[TurbBc]) -> KOmegaSst {
        self.transition = Some(Intermittency::new(m, bcs));
        self
    }

    /// The same model with the γ-Re_θ transition model of Langtry & Menter (2009): γ = 1 at
    /// the start and on inlets, R̃e_θt on inlets from their turbulence intensity.
    pub fn with_gamma_re_theta(mut self, m: &FvMesh, bcs: &[TurbBc]) -> KOmegaSst {
        self.re_theta = Some(GammaReTheta::new(m, bcs));
        self
    }

    /// ω, k and the production next to walls. The wall cells are held at their ω (as in
    /// OpenFOAM's omegaWallFunction); with a resolved sublayer the wall face gets 10 ω_vis
    /// (60 ν / (β₁ d²), Menter's value; imposing only that face value instead gives nearly the
    /// same skin friction on the flat plate, within 0.6 %). The k face value is g k_P: k = 0
    /// in the sublayer, no k flux into the wall in the log layer.
    fn near_wall(&mut self, flow: &FlowState) -> NearWall {
        let n = flow.m.n_cells();
        let ni = flow.m.n_internal();
        let mut nw = NearWall {
            fixed: vec![false; n],
            omega: vec![0.0; n],
            weight: vec![0.0; n],
            production: vec![0.0; n],
        };
        for (i, w) in flow.wall.faces.iter().enumerate() {
            let c = w.cell;
            // a rough face: the values of a smooth wall at the distance from the virtual origin,
            // d + y₀, which takes the wall law on any mesh ([`super::rough`])
            let (d, y_plus) = flow.wall.effective(i, flow.nu);
            let w_vis = 6.0 * flow.nu_wall(i) / (BETA[0] * d * d);
            let u_tau = flow.wall.u_tau[i];
            let w_log = u_tau / (BETA_STAR.sqrt() * KAPPA * d);
            let (w_cell, w_face, g) = match flow.wall.treatment_at(i) {
                WallTreatment::LowYPlus => (w_vis, 10.0 * w_vis, 0.0),
                WallTreatment::AllYPlus => (w_vis.hypot(w_log), (10.0 * w_vis).hypot(w_log), wall_law_weight(y_plus)),
                WallTreatment::WallFunctions if y_plus >= Y_PLUS_LAM => (w_log, w_log, 1.0),
                WallTreatment::WallFunctions => (w_vis, 10.0 * w_vis, 0.0),
            };
            // a cell on several wall faces (a corner) takes the largest values
            if w.governs(flow.y) {
                nw.omega[c] = nw.omega[c].max(w_cell);
                nw.fixed[c] = true;
                nw.weight[c] = nw.weight[c].max(g);
                nw.production[c] = nw.production[c].max(u_tau.powi(3) / (KAPPA * d));
            }
            self.omega.boundary[w.face - ni] = w_face;
            self.k.boundary[w.face - ni] = g * self.k.cells[c].max(0.0);
        }
        nw
    }
}

impl RansModel for KOmegaSst {
    fn model(&self) -> Model {
        if let Some(d) = &self.des {
            return Model::SstDes(d.variant);
        }
        if self.sas.is_some() {
            return Model::SstSas;
        }
        if self.transition.is_some() {
            Model::KOmegaSstGamma
        } else if self.re_theta.is_some() {
            Model::KOmegaSstGammaReTheta
        } else {
            Model::KOmegaSst
        }
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let nu = |c: usize| flow.nu_at(c);
        let n = m.n_cells();
        let s2 = flow.strain_rate_squared();
        // the transition model's production is ν_t S Ω (Kato–Launder)
        let w2 = self.transition.as_ref().map(|_| flow.vorticity_squared());
        let wall = self.near_wall(flow);
        for c in 0..n {
            if wall.fixed[c] {
                self.omega.cells[c] = wall.omega[c];
            }
        }
        let gk0 = grad::least_squares(m, &self.k);
        self.k.update_boundary(m, Some(&gk0));
        let gw0 = grad::least_squares(m, &self.omega);
        self.omega.update_boundary(m, Some(&gw0));
        let gk = grad::least_squares(m, &self.k);
        let gw = grad::least_squares(m, &self.omega);

        // Blending functions.
        let transition = self.transition.is_some() || self.re_theta.is_some();
        let (kc, wc) = (&self.k.cells, &self.omega.cells);
        let (f1, cross): (Vec<f64>, Vec<f64>) = crate::team::map(n, par::MIN_LEN, |c| {
            let (k, w, y) = (kc[c].max(0.0), wc[c], flow.y[c]);
            let kw = dot(gk[c], gw[c]);
            let cd = (2.0 * SIGMA_W[1] / w * kw).max(1e-10);
            let a = ((k.sqrt() / (BETA_STAR * w * y)).max(500.0 * nu(c) / (y * y * w)))
                .min(4.0 * SIGMA_W[1] * k / (cd * y * y));
            let mut f = a.powi(4).tanh();
            if transition {
                f = f.max(gamma::f3(y, k, nu(c)));
            }
            (f, 2.0 * (1.0 - f) * SIGMA_W[1] / w * kw)
        })
        .into_iter()
        .unzip();
        let blend = |f: f64, v: [f64; 2]| f * v[0] + (1.0 - f) * v[1];
        // Production, limited (SST-2003); in wall cells blended with the log layer's.
        // P / ν_t without the limit: S², or S Ω with the transition model.
        let shear: Vec<f64> = match &w2 {
            Some(w2) => (0..n).map(|c| (s2[c] * w2[c]).max(0.0).sqrt()).collect(),
            None => s2.clone(),
        };
        let mut prod: Vec<f64> = par::map(n, |c| {
            let p = (self.nut[c] * shear[c]).min(10.0 * BETA_STAR * self.k.cells[c].max(0.0) * self.omega.cells[c]);
            let g = wall.weight[c];
            (1.0 - g) * p + g * wall.production[c]
        });
        // curvature correction (Smirnov & Menter 2009): f_r1 on the production of k and ω
        if let Some(f) = flow.curvature {
            prod.iter_mut().zip(f).for_each(|(p, f)| *p *= f);
        }

        // Intermittency: from k, ω and ν_t as they stand, before k moves.
        let mut coupling = match (self.transition.as_mut(), &w2) {
            (Some(t), Some(w2)) => {
                Some(t.update(flow, &self.k.cells, &self.omega.cells, &self.nut, &s2, w2, self.alpha))
            }
            _ => None,
        };
        // the γ-Re_θ model: R̃e_θt and γ, and γ_eff on SST's own production (strain rate)
        if let Some(t) = self.re_theta.as_mut() {
            let w2 = flow.vorticity_squared();
            coupling = Some(t.update(flow, &self.k, &self.omega.cells, &self.nut, &s2, &w2, self.alpha));
        }

        // k equation.
        let gam_k: Vec<f64> = (0..n).map(|c| nu(c) + blend(f1[c], SIGMA_K) * self.nut[c]).collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        let mut prod_k = prod.clone();
        let mut sp_k: Vec<f64> = (0..n).map(|c| BETA_STAR * self.omega.cells[c]).collect();
        // detached-eddy simulation: the destruction k^{3/2}/l with the hybrid length
        if let Some(d) = self.des.as_mut() {
            let w2d = flow.vorticity_squared();
            let factor = d.sst(flow, &self.k.cells, &self.omega.cells, &self.nut, &f1, &s2, &w2d);
            for c in 0..n {
                sp_k[c] *= factor[c];
            }
        }
        if let Some(cp) = &coupling {
            for c in 0..n {
                prod_k[c] = cp.production[c] * prod[c] + cp.extra[c];
                sp_k[c] *= cp.destruction[c];
            }
        }
        for p in &self.canopies {
            p.add_k(flow.u, &mut prod_k, &mut sp_k);
        }
        let rk = solve_transport(flow, &mut self.k, &gk, &gam_kf, &prod_k, &sp_k, self.alpha, None, 1e-16);

        // ω equation.
        let gam_w: Vec<f64> = (0..n).map(|c| nu(c) + blend(f1[c], SIGMA_W) * self.nut[c]).collect();
        let mut gam_wf = ops::interpolate(m, &gam_w);
        near_wall_flux(m, flow.y, &self.omega.cells, &mut gam_wf);
        let mean = near_wall_source_factor(m, flow.y, &self.omega.cells, &wall.fixed);
        let (mut su, mut sp): (Vec<f64>, Vec<f64>) = crate::team::map(n, par::MIN_LEN, |c| {
            let w = self.omega.cells[c];
            // γ P / ν_t, with the same limiter as k (P / ν_t = S², or S Ω with the transition
            // model, below the limit).
            let pw = blend(f1[c], GAMMA) * mean[c]
                * if self.nut[c] > 0.0 {
                    prod[c] / self.nut[c]
                } else {
                    shear[c] * flow.curvature.map_or(1.0, |f| f[c])
                };
            (
                pw + cross[c].max(0.0),
                blend(f1[c], BETA) * w * mean[c] + (-cross[c]).max(0.0) / w,
            )
        })
        .into_iter()
        .unzip();
        // scale-adaptive simulation: the source Q_SAS of the ω equation
        if let Some(sas) = self.sas.as_mut() {
            let coefficients = |c: usize| (blend(f1[c], GAMMA), blend(f1[c], BETA));
            let q = sas.update(flow, &self.k.cells, &self.omega.cells, &s2, &gk, &gw, coefficients);
            for c in 0..n {
                su[c] += q[c];
            }
        }
        // damping of turbulence at a free-surface interface: an extra source in ω
        if let Some(q) = &self.interface_source {
            for c in 0..n {
                su[c] += q[c];
            }
        }
        // plants in the wind
        for p in &self.canopies {
            p.add_omega(flow.u, &self.k.cells, &self.omega.cells, &mut su, &mut sp);
        }
        let rw = solve_transport(
            flow,
            &mut self.omega,
            &gw,
            &gam_wf,
            &su,
            &sp,
            self.alpha,
            Some(&wall.fixed),
            1e-10,
        );

        // Eddy viscosity.
        let (kc, wc) = (&self.k.cells, &self.omega.cells);
        par::update(&mut self.nut, |c, _| {
            let (k, w, y) = (kc[c], wc[c], flow.y[c]);
            let arg2 = (2.0 * k.sqrt() / (BETA_STAR * w * y)).max(500.0 * nu(c) / (y * y * w));
            let f2 = (arg2 * arg2).tanh();
            A1 * k / (A1 * w).max(f2 * s2[c].sqrt())
        });
        self.f1 = f1;
        self.residuals = [rk, rw];
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn set_interface_source(&mut self, source: Option<Vec<f64>>) -> bool {
        self.interface_source = source;
        true
    }

    /// (a detached-eddy or scale-adaptive simulation makes the eddies behind the plants itself)
    fn set_canopies(&mut self, canopies: Vec<Arc<crate::vegetation::Canopy>>) -> bool {
        if self.des.is_some() || self.sas.is_some() {
            return false;
        }
        self.canopies = canopies;
        true
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn residuals(&self) -> [f64; 2] {
        self.residuals
    }

    fn equation_residuals(&self) -> Vec<(&str, f64)> {
        let mut v = vec![
            (self.k.name.as_str(), self.residuals[0]),
            (self.omega.name.as_str(), self.residuals[1]),
        ];
        if let Some(t) = &self.transition {
            v.push((t.gamma.name.as_str(), t.residual));
        }
        if let Some(t) = &self.re_theta {
            v.push((t.gamma.name.as_str(), t.residuals[0]));
            v.push((t.re_theta.name.as_str(), t.residuals[1]));
        }
        v
    }

    fn fields(&self) -> Vec<&ScalarField> {
        let mut v = vec![&self.k, &self.omega];
        if let Some(t) = &self.transition {
            v.push(&t.gamma);
        }
        if let Some(t) = &self.re_theta {
            v.push(&t.gamma);
            v.push(&t.re_theta);
        }
        v
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        let mut v = vec![&mut self.k, &mut self.omega];
        if let Some(t) = self.transition.as_mut() {
            v.push(&mut t.gamma);
        }
        if let Some(t) = self.re_theta.as_mut() {
            v.push(&mut t.gamma);
            v.push(&mut t.re_theta);
        }
        v
    }

    fn intermittency(&self) -> Option<&[f64]> {
        match (&self.transition, &self.re_theta) {
            (Some(t), _) => Some(t.gamma.cells.as_slice()),
            (None, Some(t)) => Some(t.gamma.cells.as_slice()),
            (None, None) => None,
        }
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k.cells)
    }

    fn omega(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.omega.cells))
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Owned(
            self.k
                .cells
                .iter()
                .zip(&self.omega.cells)
                .map(|(k, w)| BETA_STAR * k * w)
                .collect(),
        ))
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        let mut v = self.des.as_ref().map(|d| d.output_fields()).unwrap_or_default();
        v.extend(self.sas.as_ref().map(|s| s.output_fields()).unwrap_or_default());
        if let Some(t) = &self.re_theta {
            v.push(("Transition onset Reynolds number", "", Cow::Borrowed(&t.re_theta.cells[..])));
            v.push(("Effective intermittency", "", Cow::Borrowed(&t.gamma_eff[..])));
        }
        v
    }

    fn state(&self) -> Vec<(&'static str, &[f64])> {
        self.des.as_ref().map(|d| d.state()).unwrap_or_default()
    }

    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        self.des.as_mut().map(|d| d.state_mut()).unwrap_or_default()
    }

    fn convection_blend(&self) -> Option<&[f64]> {
        self.des.as_ref().map(|d| &d.blend[..])
    }

    fn set_des_state(&mut self, blend: Vec<f64>, shielding: Vec<f64>, les_region: Vec<f64>) -> bool {
        match self.des.as_mut() {
            Some(d) => {
                d.blend = blend;
                d.shielding = shielding;
                d.les_region = les_region;
                true
            }
            None => false,
        }
    }

    fn configure(&mut self, settings: &super::ScaleResolvingSettings) {
        if let (Some(d), Some(t)) = (self.des.as_mut(), settings.time_scale.filter(|t| t.is_finite() && *t > 0.0)) {
            d.time_scale = t;
        }
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
    }

    fn relaxation(&self) -> Option<f64> {
        Some(self.alpha)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Factor on the production and the destruction of ω of each cell, the mean of the sources over
/// the cell instead of their values at its centre, for the profile of ω around it. With ψ = ω^(-1/2)
/// from the cell values at the centre and interpolated to the lowest and the highest face of the
/// cell (in wall distance), ψ linear in y between them, the factor is the mean of ψ⁻⁴ over the
/// cell divided by its value at the centre. It is exact for the two profiles that rule next to a
/// wall: ω ∝ 1/y² in the viscous sublayer, where the destruction β ω² ∝ y⁻⁴ balances the
/// diffusion and the production is negligible, and ω ∝ 1/y in the log layer, where the
/// production γ S² and the destruction both go like y⁻². With the centre value the second cell
/// of a boundary layer mesh with y+ ≈ 1 under the first cell has a destruction 1.5 times too
/// small, and a solution that balances the diffusion against it ends up 20 to 30 % too high in ω in
/// the buffer layer, its eddy viscosity too low and its skin friction 4 to 5 % too low, the
/// more so the thicker the first cell; with the factor the viscous profile 6 ν / (β₁ y²) balances
/// to rounding on any graded mesh. The factor is at least 1 and at most that of the exact
/// profile at the cell's wall distances, so it only acts where ω really falls off like a power
/// of y from a wall; `held` marks the cells that are not solved.
// The guards `!(x > 0.0)` are meant as they stand: a NaN has to fail them (and give the factor 1), which `x <= 0.0` would not do.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn near_wall_source_factor(m: &FvMesh, y: &[f64], omega: &[f64], held: &[bool]) -> Vec<f64> {
    let n = m.n_cells();
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    let psi: Vec<f64> = omega.iter().map(|w| 1.0 / w.max(1e-300).sqrt()).collect();
    // wall distance and ψ at an internal face
    let face = |f: usize| {
        let (o, q, w) = (own[f], nb[f], m.weight[f]);
        (w * y[o] + (1.0 - w) * y[q], w * psi[o] + (1.0 - w) * psi[q])
    };
    // mean of ψ⁻⁴ over y in [ya, yb] with ψ linear from pa to pb, times (yb − ya)
    let integral = |ya: f64, yb: f64, pa: f64, pb: f64| {
        if (pb - pa).abs() < 1e-9 * pa.max(pb) {
            (yb - ya) / (pa * pa * pa * pa)
        } else {
            (yb - ya) * (1.0 / (pa * pa * pa) - 1.0 / (pb * pb * pb)) / (3.0 * (pb - pa))
        }
    };
    par::map(n, |c| {
        let (yc, pc) = (y[c], psi[c]);
        if held[c] || !(pc > 0.0) || !pc.is_finite() {
            return 1.0;
        }
        // the lowest and the highest face of the cell in wall distance
        let faces = || m.mesh.cell_faces(c).iter().copied().filter(|&f| f < ni);
        let (ly, hy) = faces().map(|f| face(f).0).fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
        // the centre has to lie inside that range, not at its end: where it does (the middle of a channel, the top row of a domain)
        // the wall distance has no direction across the cell, and whether a face lies a rounding error above or below the centre is
        // noise that must not decide anything (it differed between the CPU and a single-precision device)
        let tol = 1e-5 * yc;
        if !(ly < yc - tol && hy > yc + tol) {
            return 1.0;
        }
        // ψ at either end: the mean over the faces that lie there within the same tolerance. Two faces at the same distance on the
        // two sides of a corner cell are one end, not a pair to choose from by their last digit.
        let end = |at: &dyn Fn(f64) -> bool| {
            let (sum, count) = faces().map(face).filter(|&(v, _)| at(v)).fold((0.0, 0usize), |(s, k), (_, p)| (s + p, k + 1));
            sum / count as f64
        };
        let (lp, hp) = (end(&|v| v <= ly + tol), end(&|v| v >= hy - tol));
        if !(lp > 0.0) || !(hp > 0.0) {
            return 1.0;
        }
        // ψ in units of its value at the centre: the factor does not change when ψ is scaled
        let (pl, ph) = (lp / pc, hp / pc);
        let cells = (integral(ly, yc, pl, 1.0) + integral(yc, hy, 1.0, ph)) / (hy - ly);
        // the exact profile ψ ∝ y: the mean of y⁻⁴ over the same extent, times y_c⁴
        let exact = yc * ((yc / ly).powi(3) - (yc / hy).powi(3)) / (3.0 * (hy - ly));
        if cells.is_finite() && exact.is_finite() {
            cells.clamp(1.0, exact.max(1.0))
        } else {
            1.0
        }
    })
}

/// Scale the ω diffusivity of each internal face so the discrete flux is that of the
/// near-wall profile ω ∝ 1/y² instead of a straight line. With ψ = ω^(-1/2), which is linear
/// in y for that profile, the exact flux over the linear-difference flux is
/// 2 ψ_P² ψ_N² / (ψ_f³ (ψ_P + ψ_N)), ψ_f interpolated to the face. The factor from the cell
/// values is kept between 1 and the factor of the exact profile at the cells' wall distances
/// `y` (ψ ∝ y), so it only acts where ω really falls off like 1/y² from a wall and cannot
/// decouple two cells.
pub fn near_wall_flux(m: &FvMesh, y: &[f64], omega: &[f64], gamma: &mut [f64]) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let factor = |p: f64, q: f64, w: f64| {
        let f = w * p + (1.0 - w) * q;
        2.0 * p * p * q * q / (f * f * f * (p + q))
    };
    for f in 0..m.n_internal() {
        let (o, n, w) = (own[f], nb[f], m.weight[f]);
        let exact = factor(y[o], y[n], w);
        let cells = factor(1.0 / omega[o].max(1e-300).sqrt(), 1.0 / omega[n].max(1e-300).sqrt(), w);
        if exact.is_finite() && cells.is_finite() {
            gamma[f] *= cells.clamp(exact.min(1.0), exact.max(1.0));
        }
    }
}
