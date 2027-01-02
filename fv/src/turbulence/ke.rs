// SPDX-License-Identifier: AGPL-3.0-or-later
//! The standard k-ε model (Launder & Spalding 1974, with the constants of Launder & Sharma 1974)
//! and the RNG k-ε model (Yakhot, Orszag, Thangam, Gatski & Speziale 1992), with the same wall
//! treatments as the realizable model ([`super::rke`]): two layers near walls (all y+, low y+)
//! or standard wall functions; optionally with the production of Kato & Launder (1993).
//!
//! # The equations
//!
//! ```text
//! ∂k/∂t + ∇·(u k) = ∇·[(ν + ν_t/σ_k) ∇k] + P − ε
//! ∂ε/∂t + ∇·(u ε) = ∇·[(ν + ν_t/σ_ε) ∇ε] + C1 (ε/k) P − C2* ε²/k
//! ν_t = C_μ k²/ε,   P = ν_t S²,   S = √(2 S_ij S_ij)
//! ```
//!
//! * Standard (Launder & Sharma 1974): C_μ = 0.09, C1 = 1.44, C2* = C2 = 1.92, σ_k = 1.0,
//!   σ_ε = 1.3.
//! * RNG (Yakhot et al. 1992): C_μ = 0.0845, C1 = 1.42, C2 = 1.68, σ_k = σ_ε = 1/1.39 (the
//!   inverse Prandtl numbers α_k = α_ε = 1.39 of the theory at high Reynolds numbers), and the
//!   sink of ε grows with the strain parameter η = S k/ε through the R term:
//!
//!   ```text
//!   C2* = C2 + C_μ η³ (1 − η/η0) / (1 + β η³),   η0 = 4.38,   β = 0.012
//!   ```
//!
//!   In weak strain (η < η0) R raises the dissipation of ε, as the standard model's larger C2
//!   does; in rapid strain (η > η0) it turns into a source of ε, which takes k and ν_t down where
//!   the standard model overproduces them (stagnation points, separating and reattaching flow,
//!   strongly curved streamlines). The model runs in its high-Reynolds-number form (ν_t = C_μ
//!   k²/ε): the two-layer treatment takes the place of the theory's differential viscosity relation
//!   near walls, and the swirl modification of some codes is not included.
//!
//! Both satisfy the log law with κ² = σ_ε (C2* − C1) √C_μ: κ = 0.433 for the standard model,
//! 0.398 for RNG (C2* = 2.176 at the log layer's η = 1/√C_μ = 3.44). In decaying homogeneous
//! turbulence (no strain) k falls as t^(−n), n = 1/(C2 − 1): 1.09 standard, 1.47 RNG (grid
//! turbulence measures 1.1 to 1.4; Mohamed & LaRue 1990).
//!
//! # The bound on the eddy viscosity
//!
//! ```text
//! ν_t = C_μ k min(k/ε, 1/(√3 C_μ S))
//! ```
//!
//! With ν_t > k/(√3 S) the normal stress 2k/3 − 2 ν_t S_ij, the mean of a square, can come out below
//! zero (Schumann 1977). Durbin (1996) keeps the time scale of ν_t below that, as [`super::ebke`]
//! does. Turbulence that has settled to its shear is not touched: S k/ε is 3.3 in the log layer and
//! 4.8 in a homogeneous shear, and the bound begins at 6.4 (6.8 for RNG). It holds where a stream
//! runs into a body, and in single cells on a mesh round a real part: where ε falls by orders of
//! magnitude from one cell to the next, the convection can take more of it out of a cell than comes
//! in. k²/ε then made such a cell the source of a cloud of turbulence. Round a wing on its automated
//! mesh ν_t was 5·10⁷ ν at the nose, and the drag coefficient went between 0.29 and 1.14 for 400
//! iterations and never came to rest; with the bound it does, at 0.254, as with k-ω SST. Realizable
//! k-ε, k-ω and SST have limits of their own. The production of ε, C1 P/T with the time scale T that
//! ν_t has, is C1 C_μ k S² with and without the bound.
//!
//! # Kato–Launder production
//!
//! With `kato_launder` the production is P = ν_t S Ω (Ω = √(2 W_ij W_ij) the vorticity
//! magnitude) in both equations, as Kato & Launder (1993) proposed for flows around bluff
//! bodies: in simple shear S = Ω and nothing changes, at a stagnation point (irrotational
//! strain, Ω ≈ 0) the excessive production of k that the standard model shows there vanishes.
//! STAR-CCM+ and Fluent offer it for their k-ε models.
//!
//! # Walls
//!
//! As [`super::rke`] (see its documentation): the k equation everywhere, ∂k/∂n = 0 on walls;
//! with two layers (AllYPlus, LowYPlus) ε and ν_t near walls from Wolfstein's one-equation model,
//!
//! ```text
//! ε = k^(3/2) / l_ε,   l_ε = c_l y (1 − exp(−Re_y / A_ε))
//! ν_t = C_μ √k l_μ,    l_μ = c_l y (1 − exp(−Re_y / A_μ))
//! c_l = κ C_μ^(−3/4),  A_μ = 70,  A_ε = 2 c_l,  Re_y = √k y / ν
//! ```
//!
//! blended with Jongen's λ (Re_y* = 60, ΔRe_y = 10, STAR-CCM+'s values) into the transported ε
//! (in the matrix of the ε equation) and the model's ν_t; the wall cells held at the near-wall ε,
//! and the production there from the wall law through the whole wall layer (AllYPlus) or from
//! the log law (WallFunctions, ε = C_μ^(3/4) k^(3/2)/(κ y) held in the wall cells). The model's
//! own C_μ goes into c_l, the friction velocity u* = C_μ^(1/4) √k of the wall production and the
//! wall-function ε, so that the near-wall layer meets the log layer of the same model
//! (ε = u_τ³/(κ y), ν_t = κ u_τ y with k = u_τ²/√C_μ); for the standard model these are the
//! realizable model's formulas exactly.
//!
//! The constants of the near-wall layer are STAR-CCM+'s for its "Standard K-Epsilon Two-Layer"
//! model; Fluent's enhanced wall treatment blends at Re_y* = 200.
//!
//! # Numerics
//!
//! As the realizable model's: bounded convection, the dissipation in the k equation linearised
//! about the current k with dε/dk of the near-wall layer, λ under-relaxed between updates.
//!
//! The k equation is solved first, with the production of the last ν_t. Where a run starts, or a
//! stream meets a shear its turbulence is not used to, that production is far above ε, and k grows
//! many times over in one iteration. The ε equation then takes both its production, C1 C_μ k S², and
//! its sink, C2 ε²/k, at the k just solved. With the P that the k equation had, as until 2026-12-23,
//! ε stayed an iteration behind: ν_t = C_μ k²/ε grew with the square of k, k with ν_t, and round a
//! car ν_t reached 10⁹ ν and the air 1200 m/s.
//!
//! The new k alone sends ε too far the other way, since the sink is linear in the new ε. At a given
//! k the two balance at ε_e = k S √(C1 C_μ/C2), and the solve gave ε_e²/ε, as far above ε_e as the ε
//! before it was below: turbulence died out along a plate that RNG had turbulent. Their sum is
//! C2 (ε_e + ε)(ε_e − ε)/k; with the first bracket of the last iteration the solve goes to ε_e and
//! never past it. That is the plain sink and C2 ε_e/k = S √(C1 C2 C_μ) more on the diagonal, with the
//! same times the last ε on the other side. It holds ε back as a time step of 1/(S √(C1 C2 C_μ))
//! would (a time-dependent run needs only what its own step leaves of it), and nothing of it is left
//! once the run has converged. Of RNG's C2* the sink, C2 + C_μ η³/(1 + β η³), is implicit and the
//! source, η/η0 times the second part, explicit.
//!
//! # Literature
//!
//! * B. E. Launder & D. B. Spalding (1974), The numerical computation of turbulent flows,
//!   Comput. Methods Appl. Mech. Eng. 3, 269–289.
//! * B. E. Launder & B. I. Sharma (1974), Application of the energy-dissipation model of
//!   turbulence to the calculation of flow near a spinning disc, Lett. Heat Mass Transfer 1(2),
//!   131–137 (C1 = 1.44, C2 = 1.92, σ_ε = 1.3).
//! * V. Yakhot, S. A. Orszag, S. Thangam, T. B. Gatski & C. G. Speziale (1992), Development of
//!   turbulence models for shear flows by a double expansion technique, Phys. Fluids A 4(7),
//!   1510–1520.
//! * U. Schumann (1977), Realizability of Reynolds-stress turbulence models, Phys. Fluids 20(5),
//!   721–725; P. A. Durbin (1996), On the k-ε stagnation point anomaly, Int. J. Heat Fluid Flow
//!   17(1), 89–90.
//! * M. Kato & B. E. Launder (1993), The modelling of turbulent flow around stationary and
//!   vibrating square cylinders, Proc. 9th Symp. Turbulent Shear Flows, Kyoto, 10-4-1 to 10-4-6.
//! * D. C. Wilcox (2006), Turbulence Modeling for CFD, 3rd ed., DCW Industries, ch. 4 (the log
//!   law and the decay of homogeneous turbulence of two-equation models).
//! * M. S. Mohamed & J. C. LaRue (1990), The decay power law in grid-generated turbulence,
//!   J. Fluid Mech. 219, 195–214.
//! * W. Rodi (1991), Experience with two-layer models combining the k-ε model with a
//!   one-equation model near the wall, AIAA Paper 91-0216; M. Wolfstein (1969), Int. J. Heat
//!   Mass Transfer 12, 301–318; T. Jongen (1998), PhD thesis, EPF Lausanne.
//! * Simcenter STAR-CCM+ User Guide, theory: Standard K-Epsilon Two-Layer model; ANSYS Fluent
//!   Theory Guide, standard and RNG k-ε models, Kato–Launder production.

use super::rke::{blend, WallCells, DELTA_RE_Y};
use super::wall::WallTreatment;
use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc, C_MU, KAPPA};
use crate::field::{Bc, ScalarField};
use crate::ops::Convection;
use crate::solve::{self, Controls};
use crate::{grad, ops, FvMesh, V3};
use std::borrow::Cow;
use std::sync::Arc;

/// Damping constant of Wolfstein's eddy-viscosity length l_μ.
pub const A_MU: f64 = 70.0;
/// η0 of the RNG model's R term (Yakhot et al. 1992).
pub const RNG_ETA0: f64 = 4.38;
/// β of the RNG model's R term (Yakhot et al. 1992).
pub const RNG_BETA: f64 = 0.012;
const K_FLOOR: f64 = 1e-16;
const EPS_FLOOR: f64 = 1e-20;
/// Under-relaxation of the two-layer blend between updates (as the realizable model's).
const LAMBDA_RELAX: f64 = 0.5;

/// The k-ε models of this module.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Variant {
    /// Launder & Spalding (1974) with Launder & Sharma's (1974) constants.
    Standard,
    /// Yakhot et al. (1992), with the R term.
    Rng,
}

/// The constants of a k-ε model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constants {
    pub c_mu: f64,
    pub c1: f64,
    pub c2: f64,
    pub sigma_k: f64,
    pub sigma_eps: f64,
}

/// Launder & Sharma (1974).
pub const STANDARD: Constants = Constants {
    c_mu: 0.09,
    c1: 1.44,
    c2: 1.92,
    sigma_k: 1.0,
    sigma_eps: 1.3,
};

/// Yakhot et al. (1992): σ = 1/α with α_k = α_ε = 1.39.
pub const RNG: Constants = Constants {
    c_mu: 0.0845,
    c1: 1.42,
    c2: 1.68,
    sigma_k: 1.0 / 1.39,
    sigma_eps: 1.0 / 1.39,
};

impl Variant {
    pub fn constants(self) -> Constants {
        match self {
            Variant::Standard => STANDARD,
            Variant::Rng => RNG,
        }
    }

    /// C2* of the sink of ε at the strain parameter η = S k/ε: C2 for the standard model,
    /// C2 + C_μ η³ (1 − η/η0) / (1 + β η³) for RNG.
    pub fn c2_eff(self, eta: f64) -> f64 {
        self.constants().c2 + self.strain_term(eta) * (1.0 - eta / RNG_ETA0)
    }

    /// C_μ η³ / (1 + β η³) of RNG's C2*, 0 for the standard model.
    fn strain_term(self, eta: f64) -> f64 {
        let c_mu = self.constants().c_mu;
        match self {
            Variant::Standard => 0.0,
            // above η = 1 divided through by η³, so that no η overflows
            Variant::Rng if eta > 1.0 => c_mu / (eta.powi(-3) + RNG_BETA),
            Variant::Rng => {
                let e3 = eta * eta * eta;
                c_mu * e3 / (1.0 + RNG_BETA * e3)
            }
        }
    }

    /// κ of the log layer the model gives, κ² = σ_ε (C2* − C1) √C_μ with C2* at the log
    /// layer's strain parameter η = 1/√C_μ.
    pub fn log_law_kappa(self) -> f64 {
        let c = self.constants();
        let eta = 1.0 / c.c_mu.sqrt();
        (c.sigma_eps * (self.c2_eff(eta) - c.c1) * c.c_mu.sqrt()).sqrt()
    }

    /// The exponent n of the decay k ∝ t^(−n) of homogeneous turbulence without strain,
    /// 1/(C2 − 1).
    pub fn decay_exponent(self) -> f64 {
        1.0 / (self.c2_eff(0.0) - 1.0)
    }
}

pub struct KEpsilon {
    pub variant: Variant,
    /// Production ν_t S Ω (Kato & Launder 1993) instead of ν_t S².
    pub kato_launder: bool,
    pub k: ScalarField,
    pub epsilon: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// Two-layer blend λ: 0 near walls (ε and ν_t from k and the wall distance), 1 away from
    /// them; 1 everywhere with wall functions.
    pub lambda: Vec<f64>,
    pub alpha: f64,
    /// Residuals of the last k and ε solves.
    pub residuals: [f64; 2],
    /// The plants that make and break up turbulence ([`RansModel::set_canopies`]).
    pub canopies: Vec<Arc<crate::vegetation::Canopy>>,
}

impl KEpsilon {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field. The inflow's
    /// (k, ω) give ε = C_μ k ω, so that its eddy viscosity C_μ k²/ε is k/ω for either model.
    pub fn new(
        m: &FvMesh,
        bcs: &[TurbBc],
        start: Inflow,
        variant: Variant,
        kato_launder: bool,
    ) -> KEpsilon {
        let c_mu = variant.constants().c_mu;
        let eps_of = |t: Inflow| (c_mu * t.k * t.omega).max(EPS_FLOOR);
        let k0 = start.k.max(K_FLOOR);
        let e0 = eps_of(start);
        let mut k = ScalarField::carried(m, "k", k0, Bc::ZeroGradient);
        let mut epsilon = ScalarField::carried(m, "epsilon", e0, Bc::ZeroGradient);
        let ni = m.n_internal();
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            if let TurbBc::Inlet(t) = *bc {
                k.bcs[p] = Bc::Fixed;
                epsilon.bcs[p] = Bc::Fixed;
                for f in patch.faces() {
                    k.boundary[f - ni] = t.k.max(K_FLOOR);
                    epsilon.boundary[f - ni] = eps_of(t);
                }
            }
        }
        let n = m.n_cells();
        KEpsilon {
            variant,
            kato_launder,
            k,
            epsilon,
            nut: vec![c_mu * k0 * k0 / e0; n],
            lambda: vec![1.0; n],
            alpha: 0.7,
            residuals: [0.0; 2],
            canopies: vec![],
        }
    }
}

impl RansModel for KEpsilon {
    fn model(&self) -> Model {
        let kato_launder = self.kato_launder;
        match self.variant {
            Variant::Standard => Model::StandardKEpsilon { kato_launder },
            Variant::Rng => Model::RngKEpsilon { kato_launder },
        }
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let n = m.n_cells();
        let cst = self.variant.constants();
        let cmu = cst.c_mu;
        // rough walls take the wall law on any mesh, as in the realizable model
        let treatment = match flow.wall.treatment {
            WallTreatment::LowYPlus if flow.wall.has_roughness() => WallTreatment::AllYPlus,
            t => t,
        };
        let two_layer = treatment != WallTreatment::WallFunctions;
        let s2 = flow.strain_rate_squared();
        // P / ν_t: S², or S Ω with Kato–Launder's production
        let shear: Vec<f64> = if self.kato_launder {
            let w2 = flow.vorticity_squared();
            (0..n)
                .map(|c| production_per_nut(s2[c], w2[c], true))
                .collect()
        } else {
            s2.clone()
        };
        let wall = WallCells::new(flow);

        // k equation. Production ν_t S² (or ν_t S Ω); from the wall law in the cells next to
        // walls, per √k in `wall` with u* = C_μ^(1/4) √k of C_μ = 0.09, so scaled to the model's.
        let prod: Vec<f64> = (0..n).map(|c| self.nut[c] * shear[c]).collect();
        let mut su_k = prod.clone();
        let wall_production = match treatment {
            WallTreatment::LowYPlus => None,
            WallTreatment::AllYPlus => Some(&wall.p_all),
            WallTreatment::WallFunctions => Some(&wall.p_log),
        };
        let u_star = (cmu / C_MU).powf(0.25);
        if let Some(p) = wall_production {
            for &c in &wall.cells {
                su_k[c] = u_star * p[c] * self.k.cells[c].max(0.0).sqrt();
            }
        }
        let gk0 = grad::least_squares(m, &self.k);
        flow.carry(&mut self.k, &gk0);
        let gk = grad::least_squares(m, &self.k);
        let gam_k: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + self.nut[c] / cst.sigma_k).collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        // dissipation linearised about the current k (see the realizable model)
        let mut sp_k = vec![0.0; n];
        for c in 0..n {
            let (k, e) = (self.k.cells[c].max(K_FLOOR), self.epsilon.cells[c]);
            let y = flow.y[c] + flow.wall.cell_origin(c);
            let nu = flow.nu_at(c);
            let d = match (two_layer, wall.is_wall[c]) {
                (true, true) => two_layer_slope(k, e, y, nu, false, cmu).max(e / k),
                (true, false) => two_layer_slope(k, e, y, nu, true, cmu).max(e / k),
                (false, true) => 1.5 * e / k,
                (false, false) => e / k,
            };
            sp_k[c] = d;
            su_k[c] += d * k - e;
        }
        for p in &self.canopies {
            p.add_k(flow.u, &mut su_k, &mut sp_k);
        }
        let rk = solve_transport(
            flow,
            &mut self.k,
            &gk,
            &gam_kf,
            &su_k,
            &sp_k,
            self.alpha,
            None,
            K_FLOOR,
        );

        // Two layers, from the new k.
        let mut lambda = vec![1.0; n];
        let mut eps_2l = vec![0.0; n];
        let mut nut_2l = vec![0.0; n];
        if two_layer {
            for c in 0..n {
                let (k, y) = (self.k.cells[c], flow.y[c] + flow.wall.cell_origin(c));
                let nu = flow.nu_at(c);
                let re_y = k.sqrt() * y / nu;
                lambda[c] = self.lambda[c] + LAMBDA_RELAX * (blend(re_y) - self.lambda[c]);
                eps_2l[c] = two_layer_epsilon(k, y, nu, cmu);
                nut_2l[c] = two_layer_nut(k, y, nu, cmu);
            }
        }
        // The cells next to walls hold ε.
        let mut fixed = vec![false; n];
        for &c in &wall.cells {
            fixed[c] = true;
            let k = self.k.cells[c];
            self.epsilon.cells[c] = if two_layer {
                eps_2l[c]
            } else {
                (cmu.powf(0.75) * k * k.sqrt() * wall.inv_ky[c]).max(EPS_FLOOR)
            };
        }

        // ε equation: production C1 (ε/k) P and sink C2* ε²/k, with the k just solved in both, and ε
        // held back at the rate `d` (see the module doc).
        let ge0 = grad::least_squares(m, &self.epsilon);
        flow.carry(&mut self.epsilon, &ge0);
        let ge = grad::least_squares(m, &self.epsilon);
        let gam_e: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + self.nut[c] / cst.sigma_eps).collect();
        let gam_ef = ops::interpolate(m, &gam_e);
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        // what the time derivative of a time-dependent run holds back already
        let held = flow.time.map_or(0.0, |(dt, _)| 1.0 / dt);
        for c in 0..n {
            let (k, e) = (self.k.cells[c].max(K_FLOOR), self.epsilon.cells[c]);
            let nut = lambda[c] * cmu * k * k / e + (1.0 - lambda[c]) * nut_2l[c];
            let s = s2[c].sqrt();
            let r = self.variant.strain_term(s * k / e);
            let d = ((cst.c1 * cst.c2 * cmu * shear[c]).sqrt() - held).max(0.0);
            su[c] = cst.c1 * e / k * nut * shear[c] + r * s * e / RNG_ETA0 + d * e;
            sp[c] = (cst.c2 + r) * e / k + d;
        }
        for p in &self.canopies {
            p.add_epsilon(flow.u, &self.k.cells, &self.epsilon.cells, &mut su, &mut sp);
        }
        let blend_to = two_layer.then_some((lambda.as_slice(), eps_2l.as_slice()));
        let re = solve_epsilon(
            flow,
            &mut self.epsilon,
            &ge,
            &gam_ef,
            &su,
            &sp,
            self.alpha,
            blend_to,
            &fixed,
        );

        // Eddy viscosity, bounded where the strain is strong.
        for c in 0..n {
            let (k, e) = (self.k.cells[c], self.epsilon.cells[c]);
            let bound = lambda[c] * largest_nut(k, s2[c].sqrt());
            self.nut[c] = (lambda[c] * cmu * k * k / e).min(bound) + (1.0 - lambda[c]) * nut_2l[c];
        }
        self.lambda = lambda;
        self.residuals = [rk, re];
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn set_canopies(&mut self, canopies: Vec<Arc<crate::vegetation::Canopy>>) -> bool {
        self.canopies = canopies;
        true
    }

    fn residuals(&self) -> [f64; 2] {
        self.residuals
    }

    fn fields(&self) -> Vec<&ScalarField> {
        vec![&self.k, &self.epsilon]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![&mut self.k, &mut self.epsilon]
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k.cells)
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.epsilon.cells))
    }

    /// The two-layer blend λ is under-relaxed from one update to the next.
    fn state(&self) -> Vec<(&'static str, &[f64])> {
        vec![("two_layer_blend", &self.lambda)]
    }

    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        vec![("two_layer_blend", &mut self.lambda)]
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// Assemble and solve the ε equation as the realizable model does (bounded convection, the
/// two-layer blend in the matrix when `blend_to` = (λ, ε_2layer) is given, the cells in `fixed`
/// held), with the explicit parts of the convection and diffusion linearised in the cell value
/// where they are a net loss, as [`super::solve_transport`] does (Patankar's rule). Where a
/// boundary layer turns turbulent ε rises by orders of magnitude downstream, and the TVD face
/// value then takes more out of a cell than it holds: without the rule the RNG model's ε
/// reached its floor there, ν_t = C_μ k²/ε of the cell jumped by ten orders of magnitude and
/// the run diverged. Returns the initial residual.
#[allow(clippy::too_many_arguments)]
fn solve_epsilon(
    flow: &FlowState,
    phi: &mut ScalarField,
    grad: &[V3],
    gamma_f: &[f64],
    su: &[f64],
    sp: &[f64],
    alpha: f64,
    blend_to: Option<(&[f64], &[f64])>,
    fixed: &[bool],
) -> f64 {
    let m = flow.m;
    let vol = m.mesh.cell_volumes();
    // (the thin cells of a layer that bends have slopes of their own)
    let along = crate::grad::unlimited_for_convection(m, phi, grad);
    let mut a = ops::convection(m, flow.flux, phi, flow.convection, Some(along.as_deref().unwrap_or(grad)));
    a.add(&ops::laplacian(m, gamma_f, phi, Some(grad)));
    let mut plain = ops::convection(m, flow.flux, phi, Convection::Upwind, None);
    plain.add(&ops::laplacian(m, gamma_f, phi, None));
    let mut own_diag = a.diag.clone();
    super::implicit_losses(&mut a, &plain, &phi.cells);
    if let Some((dt, sch)) = flow.time {
        super::add_ddt(&mut a, &mut own_diag, &ops::ddt_moving(m, phi, dt, sch, 1.0, flow.old_volumes.0, flow.old_volumes.1));
    }
    for c in 0..m.n_cells() {
        a.source[c] += vol[c] * su[c];
        a.diag[c] += vol[c] * sp[c];
    }
    if let Some((lambda, target)) = blend_to {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        for f in 0..m.n_internal() {
            a.upper[f] *= lambda[own[f]];
            a.lower[f] *= lambda[nb[f]];
        }
        for c in 0..m.n_cells() {
            a.source[c] = lambda[c] * a.source[c] + (1.0 - lambda[c]) * a.diag[c] * target[c];
        }
    }
    a.relax(m, &phi.cells, alpha);
    a.tame_rows(m, &own_diag, super::ROW_LIMIT);
    a.freeze(m, fixed, &phi.cells);
    let ctl = Controls {
        tolerance: 1e-14,
        rel_tol: 0.1,
        max_iter: 200,
    };
    let r = solve::bicgstab(&a, m, &mut phi.cells, &ctl).initial_residual;
    for v in phi.cells.iter_mut() {
        *v = v.max(EPS_FLOOR);
    }
    r
}

/// P / ν_t from S² = 2 S_ij S_ij and Ω² = 2 W_ij W_ij: S², or S Ω with the production of
/// Kato & Launder (1993).
pub fn production_per_nut(s2: f64, w2: f64, kato_launder: bool) -> f64 {
    if kato_launder {
        (s2 * w2).max(0.0).sqrt()
    } else {
        s2
    }
}

/// k/(√3 S), m²/s, with the strain rate `s` = √(2 S_ij S_ij): the largest eddy viscosity with which no
/// normal stress 2k/3 − 2 ν_t S_ij of the model can be negative (see the module doc).
pub fn largest_nut(k: f64, s: f64) -> f64 {
    k / (3f64.sqrt() * s)
}

/// c_l = κ C_μ^(−3/4) of Wolfstein's lengths.
fn c_l(cmu: f64) -> f64 {
    KAPPA * cmu.powf(-0.75)
}

/// Wolfstein's length c_l y (1 − exp(−Re_y / a)).
fn length(y: f64, re_y: f64, a: f64, cmu: f64) -> f64 {
    c_l(cmu) * y * -(-re_y / a).exp_m1()
}

/// ε of the near-wall layer, k^(3/2) / l_ε (A_ε = 2 c_l); 2 ν k / y² in the sublayer.
pub fn two_layer_epsilon(k: f64, y: f64, nu: f64, cmu: f64) -> f64 {
    let k = k.max(K_FLOOR);
    (k * k.sqrt() / length(y, k.sqrt() * y / nu, 2.0 * c_l(cmu), cmu)).max(EPS_FLOOR)
}

/// Eddy viscosity of the near-wall layer, C_μ √k l_μ.
pub fn two_layer_nut(k: f64, y: f64, nu: f64, cmu: f64) -> f64 {
    let k = k.max(0.0);
    cmu * k.sqrt() * length(y, k.sqrt() * y / nu, A_MU, cmu)
}

/// dε/dk of the dissipation the k equation sees (the realizable model's, with the model's C_μ):
/// blended, (1 − λ)/k [Re_y/A (ε − ε_2layer) + (3/2 − g/2) ε_2layer]; held at ε_2layer(k),
/// (3/2 − g/2) ε/k; g = x/(eˣ − 1), x = Re_y/A_ε.
fn two_layer_slope(k: f64, eps: f64, y: f64, nu: f64, blended: bool, cmu: f64) -> f64 {
    let re_y = k.sqrt() * y / nu;
    let x = re_y / (2.0 * c_l(cmu));
    let g = if x > 1e-12 { x / x.exp_m1() } else { 1.0 };
    if !blended {
        return (1.5 - 0.5 * g) * eps / k;
    }
    let lambda = blend(re_y);
    let e2 = two_layer_epsilon(k, y, nu, cmu);
    let a = DELTA_RE_Y / 0.98f64.atanh();
    (1.0 - lambda) / k * (re_y / a * (eps - e2) + (1.5 - 0.5 * g) * e2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::turbulence::{WallState, BETA_STAR};
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// The sources of the ε equation balance its diffusion in the log layer only for the κ the
    /// constants give: with u = (u_τ/κ) ln y, k = u_τ²/√C_μ, ε = u_τ³/(κ y), ν_t = κ u_τ y,
    /// C1 (ε/k) P − C2* ε²/k + d/dy(ν_t/σ_ε dε/dy) = 0. 0.433 for the standard model, 0.398 for
    /// RNG, whose C2* follows the log layer's η = S k/ε = 1/√C_μ. The k equation balances
    /// there for any κ (P = ε, no diffusion of a uniform k).
    #[test]
    fn the_log_layer_balances_with_the_model_kappa() {
        for (v, kappa) in [(Variant::Standard, 0.4327), (Variant::Rng, 0.3976)] {
            let c = v.constants();
            assert!(
                (v.log_law_kappa() - kappa).abs() < 5e-4,
                "{v:?}: κ = {}",
                v.log_law_kappa()
            );
            let (u_tau, y) = (0.05, 0.01);
            let kap = v.log_law_kappa();
            let k = u_tau * u_tau / c.c_mu.sqrt();
            let eps = u_tau.powi(3) / (kap * y);
            let nut = c.c_mu * k * k / eps;
            assert!((nut / (kap * u_tau * y) - 1.0).abs() < 1e-12);
            let s = u_tau / (kap * y);
            let p = nut * s * s;
            assert!((p / eps - 1.0).abs() < 1e-12, "P = ε in the log layer");
            let eta = s * k / eps;
            assert!((eta * c.c_mu.sqrt() - 1.0).abs() < 1e-12);
            // d/dy (ν_t/σ_ε dε/dy) = u_τ⁴ / (σ_ε y²)
            let diffusion = u_tau.powi(4) / (c.sigma_eps * y * y);
            let balance = c.c1 * eps / k * p - v.c2_eff(eta) * eps * eps / k + diffusion;
            assert!(balance.abs() < 1e-9 * diffusion, "{v:?}: {balance:e}");
            // with κ = 0.41 the standard model's ε would not balance
            if v == Variant::Standard {
                let eps41 = u_tau.powi(3) / (0.41 * y);
                let p41 = c.c_mu * k * k / eps41 * (u_tau / (0.41 * y)).powi(2);
                let off = c.c1 * eps41 / k * p41 - c.c2 * eps41 * eps41 / k
                    + u_tau.powi(4) / (c.sigma_eps * y * y);
                assert!(off.abs() > 1e-2 * diffusion);
            }
        }
    }

    /// RNG's R term: none without strain, an extra sink below η0, nothing at η0, a source of ε
    /// far beyond.
    #[test]
    fn the_rng_term_follows_the_strain() {
        let v = Variant::Rng;
        assert_eq!(v.c2_eff(0.0), RNG.c2);
        assert!(v.c2_eff(3.0) > RNG.c2);
        assert!((v.c2_eff(RNG_ETA0) - RNG.c2).abs() < 1e-12);
        assert!(v.c2_eff(6.0) < RNG.c2);
        assert!(v.c2_eff(20.0) < 0.0, "{}", v.c2_eff(20.0));
        // the two forms meet at η = 1, and a huge η stays finite
        let e3 = 1.0f64;
        let below = RNG.c2 + RNG.c_mu * e3 * (1.0 - 1.0 / RNG_ETA0) / (1.0 + RNG_BETA * e3);
        assert!(
            (v.c2_eff(1.0) - below).abs() < 1e-15 && (v.c2_eff(1.0 + 1e-12) - below).abs() < 1e-9
        );
        assert!(v.c2_eff(1e200).is_finite() && v.c2_eff(1e200) < 0.0);
        for eta in [0.0, 1.0, 5.0, 50.0] {
            assert_eq!(Variant::Standard.c2_eff(eta), STANDARD.c2);
        }
        assert!((Variant::Standard.decay_exponent() - 1.0 / 0.92).abs() < 1e-12);
        assert!((Variant::Rng.decay_exponent() - 1.0 / 0.68).abs() < 1e-12);
    }

    /// The near-wall layer meets the model's own log layer: ε = u_τ³/(κ y) and ν_t = κ u_τ y for
    /// k = u_τ²/√C_μ, and matches the realizable model's formulas for C_μ = 0.09.
    #[test]
    fn two_layers_meet_the_log_layer() {
        let nu = 1e-6;
        for cmu in [STANDARD.c_mu, RNG.c_mu] {
            let (u_tau, y) = (0.05, 0.1);
            let k = u_tau * u_tau / cmu.sqrt();
            assert!(
                (two_layer_epsilon(k, y, nu, cmu) / (u_tau.powi(3) / (KAPPA * y)) - 1.0).abs()
                    < 1e-9
            );
            assert!((two_layer_nut(k, y, nu, cmu) / (KAPPA * u_tau * y) - 1.0).abs() < 1e-9);
        }
        for (k, y) in [(1e-6, 1e-6), (1e-3, 1e-3), (1e-2, 0.1)] {
            let a = two_layer_epsilon(k, y, nu, C_MU);
            let b = super::super::rke::two_layer_epsilon(k, y, nu);
            assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
            let a = two_layer_nut(k, y, nu, C_MU);
            let b = super::super::rke::two_layer_nut(k, y, nu);
            assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
        }
    }

    /// Homogeneous turbulence carried along a uniform stream decays as the model says: without
    /// strain dk/dt = −ε, dε/dt = −C2 ε²/k, so k = k₀ (1 + t/τ)^(−n), ε = ε₀ (1 + t/τ)^(−n−1)
    /// with n = 1/(C2 − 1), τ = n k₀/ε₀ and t = x/U. Diffusion is negligible for this ν_t.
    #[test]
    fn homogeneous_turbulence_decays_at_the_published_rate() {
        for v in [Variant::Standard, Variant::Rng] {
            let (len, u, nu) = (1.0, 1.0, 1e-6);
            let n_exp = v.decay_exponent();
            let k0 = 1e-4;
            // τ = 0.5 s: k falls by a factor 2^n to 3^n over the row
            let e0 = n_exp * k0 / 0.5;
            let c_mu = v.constants().c_mu;
            let inflow = Inflow {
                k: k0,
                omega: e0 / (c_mu * k0),
            };
            let mesh = BlockMesh::new_2d(50, 2, [0.0, 0.0], [len, 0.1], 0.1)
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "bottom", PatchKind::Symmetry)
                .side(3, "top", PatchKind::Symmetry)
                .build()
                .unwrap();
            let m = FvMesh::new(mesh);
            let bcs: Vec<TurbBc> = m
                .mesh
                .patches()
                .iter()
                .map(|p| match p.kind {
                    PatchKind::Empty => TurbBc::Empty,
                    _ if p.name == "inlet" => TurbBc::Inlet(inflow),
                    _ => TurbBc::ZeroGradient,
                })
                .collect();
            let mut model = KEpsilon::new(&m, &bcs, inflow, v, false);
            assert!((model.epsilon.cells[0] / e0 - 1.0).abs() < 1e-12);
            let sf = m.mesh.face_areas();
            let flux: Vec<f64> = (0..m.mesh.n_faces()).map(|f| u * sf[f][0]).collect();
            let vel = [u, 0.0, 0.0].map(|x| ScalarField::uniform(&m, "u", x, Bc::Fixed));
            let grad_u = vec![vec![[0.0; 3]; m.n_cells()]; 3];
            let y = vec![1.0; m.n_cells()];
            let wall = WallState::new(&m, vec![], WallTreatment::AllYPlus, nu);
            let flow = FlowState {
                m: &m,
                flux: &flux,
                u: &vel,
                grad_u: &grad_u,
                nu,
                nu_cells: None,
                time: None,
                old_volumes: (None, None),
                y: &y,
                wall: &wall,
                curvature: None,
                convection: crate::ops::Convection::LimitedLinear,
            };
            for _ in 0..300 {
                model.update(&flow);
            }
            assert!(
                model.residuals.iter().all(|r| *r < 1e-8),
                "{v:?}: {:?}",
                model.residuals
            );
            // far from walls (Re_y = √k y/ν ≈ 10⁴) the transported ε rules
            assert!(model.lambda.iter().all(|l| *l > 1.0 - 1e-9));
            let cc = m.mesh.cell_centres();
            let tau = n_exp * k0 / e0;
            let exact = |c: usize| {
                let s = 1.0 + cc[c][0] / u / tau;
                (k0 * s.powf(-n_exp), e0 * s.powf(-n_exp - 1.0))
            };
            // the mean of two neighbours cancels the odd-even mode of linear interpolation; the
            // last cells are left out (the outflow face takes the cell value)
            for c in (0..m.n_cells())
                .step_by(2)
                .filter(|&c| cc[c + 1][0] < 0.95 * len)
            {
                let (a, b) = (exact(c), exact(c + 1));
                let k_err = (model.k.cells[c] + model.k.cells[c + 1]) / (a.0 + b.0) - 1.0;
                let e_err =
                    (model.epsilon.cells[c] + model.epsilon.cells[c + 1]) / (a.1 + b.1) - 1.0;
                assert!(
                    k_err.abs() < 2e-3 && e_err.abs() < 2e-3,
                    "{v:?} x {}: k {k_err:+e}, ε {e_err:+e}",
                    cc[c][0]
                );
            }
            for c in 0..m.n_cells() {
                let (k, e) = (model.k.cells[c], model.epsilon.cells[c]);
                assert!((model.nut[c] - c_mu * k * k / e).abs() <= 1e-12 * c_mu * k * k / e);
            }
            assert_eq!(BETA_STAR, C_MU);
        }
    }

    /// A stream that meets a shear far stronger than its turbulence is used to, S k/ε = 100, as the
    /// cells round a body do when a run starts: 300 updates of the model, with `each` after every one.
    fn into_a_shear(v: Variant, shear: f64, mut each: impl FnMut(&KEpsilon)) {
        let (n, nu) = (50, 1e-6);
        let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.1], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let flux: Vec<f64> = m.mesh.face_areas().iter().map(|s| s[0]).collect();
        let vel = [1.0, 0.0, 0.0].map(|x| ScalarField::uniform(&m, "u", x, Bc::Fixed));
        let grad_u = vec![vec![[0.0, shear, 0.0]; n], vec![[0.0; 3]; n], vec![[0.0; 3]; n]];
        let y = vec![1.0; n];
        let wall = WallState::new(&m, vec![], WallTreatment::AllYPlus, nu);
        let flow = FlowState {
            m: &m,
            flux: &flux,
            u: &vel,
            grad_u: &grad_u,
            nu,
            nu_cells: None,
            time: None,
            old_volumes: (None, None),
            y: &y,
            wall: &wall,
            curvature: None,
            convection: crate::ops::Convection::Upwind,
        };
        let k = 1e-5;
        let inflow = Inflow { k, omega: shear * k / 100.0 / (v.constants().c_mu * k) };
        let bcs: Vec<TurbBc> = (m.mesh.patches().iter())
            .map(|p| match p.name.as_str() {
                "inlet" => TurbBc::Inlet(inflow),
                _ if p.kind == PatchKind::Empty => TurbBc::Empty,
                _ => TurbBc::ZeroGradient,
            })
            .collect();
        let mut model = KEpsilon::new(&m, &bcs, inflow, v, false);
        for _ in 0..300 {
            model.update(&flow);
            each(&model);
        }
        assert!(model.residuals.iter().all(|r| *r < 1e-9), "{v:?}: {:?}", model.residuals);
    }

    /// The eddy viscosity goes to where it settles, and is at no iteration far above it. At the outlet
    /// it comes to 1.9 times (RNG 2.5) that: the turbulence there grows in the shear until what comes
    /// from the inlet has reached it. The limit was 2 until ν_t had its bound, and most of it settled at
    /// the inlet, at 5 times as much as anywhere now; the outlet's 2.5 were there then too.
    #[test]
    fn a_sudden_shear_does_not_make_the_eddy_viscosity_run_away() {
        for v in [Variant::Standard, Variant::Rng] {
            let mut largest = vec![];
            into_a_shear(v, 5.0, |model| largest.push(model.nut.iter().fold(0.0, |a: f64, b| a.max(*b))));
            let (at, most) = largest.iter().enumerate().fold((0, 0.0), |a, (i, x)| if *x > a.1 { (i, *x) } else { a });
            println!("{v:?}: at most {most:.3e} m²/s after {} updates, {:.3e} settled", at + 1, largest[299]);
            assert!(most < 3.0 * largest[299], "{v:?}: {most} m²/s after {} updates, {} settled", at + 1, largest[299]);
        }
    }

    /// No cell of it has at any iteration more than the largest eddy viscosity that leaves the normal
    /// stresses above zero, though C_μ k²/ε asks for up to 10 times as much. Downstream the turbulence
    /// settles to the shear, at the S k/ε of a homogeneous one, and there ν_t is C_μ k²/ε.
    #[test]
    fn the_eddy_viscosity_stays_below_its_bound() {
        for v in [Variant::Standard, Variant::Rng] {
            let (shear, c) = (5.0, v.constants());
            // P/ε = (C2* − 1)/(C1 − 1) with P/ε = C_μ (S k/ε)²; RNG's η0 is that fixed point
            let homogeneous = if v == Variant::Rng { RNG_ETA0 } else { ((c.c2 - 1.0) / (c.c1 - 1.0) / c.c_mu).sqrt() };
            let (mut over, mut outlet) = (0.0f64, [0.0; 2]);
            into_a_shear(v, shear, |model| {
                for (i, nut) in model.nut.iter().enumerate() {
                    let (k, e) = (model.k.cells[i], model.epsilon.cells[i]);
                    let (plain, bound) = (c.c_mu * k * k / e, largest_nut(k, shear));
                    assert!((nut / plain.min(bound) - 1.0).abs() < 1e-9, "{v:?}, cell {i}: {nut} m²/s, C_μ k²/ε {plain}, bound {bound}");
                    over = over.max(plain / bound);
                    outlet = [shear * k / e, plain / bound];
                }
            });
            println!(
                "{v:?}: C_μ k²/ε up to {over:.1} times the bound, {:.2} times at the outlet, S k/ε {:.2} there, {homogeneous:.2} in a homogeneous shear",
                outlet[1], outlet[0]
            );
            assert!(over > 5.0 && outlet[1] < 1.0, "{v:?}: {over}, {outlet:?}");
            assert!((outlet[0] / homogeneous - 1.0).abs() < 0.2, "{v:?}: S k/ε {} at the outlet, {homogeneous} in a homogeneous shear", outlet[0]);
        }
    }

    /// The bound itself: in the strain that is hardest on it, a stretching along one axis with the
    /// same squeeze across, the stress along that axis comes out as zero; in others all stay above.
    #[test]
    fn the_largest_eddy_viscosity_leaves_no_normal_stress_below_zero() {
        for (strain, zero) in [([2.0, -1.0, -1.0], true), ([1.0, -1.0, 0.0], false), ([1.0, 1.0, -2.0], false), ([3.0, -1.0, -2.0], false)] {
            let (k, rate) = (0.7, 40.0);
            let s = (2.0 * strain.iter().map(|x| (rate * x) * (rate * x)).sum::<f64>()).sqrt();
            let nut = largest_nut(k, s);
            let least = strain.iter().map(|x| 2.0 / 3.0 * k - 2.0 * nut * rate * x).fold(f64::INFINITY, f64::min);
            assert!(least > -1e-12 && (least < 1e-12) == zero, "{strain:?}: {least}");
        }
    }

    /// Kato–Launder's production is the usual one in simple shear and vanishes in pure strain
    /// (the stagnation point), where S² would overproduce k; in solid-body rotation neither
    /// produces anything.
    #[test]
    fn kato_launder_production_vanishes_in_pure_strain() {
        let invariants = |g: [[f64; 3]; 3]| {
            let (mut s2, mut w2) = (0.0, 0.0);
            for i in 0..3 {
                for j in 0..3 {
                    let (s, w) = (0.5 * (g[i][j] + g[j][i]), 0.5 * (g[i][j] - g[j][i]));
                    s2 += 2.0 * s * s;
                    w2 += 2.0 * w * w;
                }
            }
            (s2, w2)
        };
        // simple shear dU/dy = 3
        let (s2, w2) = invariants([[0.0, 3.0, 0.0], [0.0; 3], [0.0; 3]]);
        assert!((production_per_nut(s2, w2, true) - 9.0).abs() < 1e-12);
        assert!((production_per_nut(s2, w2, false) - 9.0).abs() < 1e-12);
        // plane stagnation flow u = a x, v = −a y
        let (s2, w2) = invariants([[2.0, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0; 3]]);
        assert_eq!(production_per_nut(s2, w2, true), 0.0);
        assert!((production_per_nut(s2, w2, false) - 16.0).abs() < 1e-12);
        // solid-body rotation
        let (s2, w2) = invariants([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0; 3]]);
        assert_eq!(production_per_nut(s2, w2, true), 0.0);
        assert_eq!(production_per_nut(s2, w2, false), 0.0);
    }
}
