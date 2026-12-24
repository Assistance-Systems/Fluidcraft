// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wilcox's 2006 k-ω model ("Wilcox2006" in the NASA Turbulence Modeling Resource, TMR), in the
//! incompressible form TMR calls "Wilcox2006-m": the production is P = ν_t S².
//!
//! # Equations
//!
//! ```text
//! ∂k/∂t + ∇·(u k) = P − β* k ω + ∇·[(ν + σ* k/ω) ∇k]
//! ∂ω/∂t + ∇·(u ω) = γ (ω/k) P − β ω² + ∇·[(ν + σ k/ω) ∇ω] + (σ_d/ω) ∇k·∇ω
//! ν_t = k / ω̂,   ω̂ = max(ω, C_lim √(2 S̄_ij S̄_ij / β*)),   P = ν_t S²,   S² = 2 S_ij S_ij
//! ```
//!
//! with S̄_ij = S_ij − ⅓ (∇·u) δ_ij. Three things set the 2006 model apart from Wilcox's 1988
//! one:
//! * the **stress limiter** ω̂: the eddy viscosity cannot exceed what C_lim allows where the
//!   production outgrows the dissipation (P/ε above 1/C_lim² ≈ 1.3); in an equilibrium
//!   boundary layer it is inactive. The diffusion terms keep the unlimited k/ω;
//! * the **cross diffusion** (σ_d/ω) ∇k·∇ω, switched on only where ∇k·∇ω > 0, as at the edge of
//!   a boundary layer: it removes most of the 1988 model's dependence on the free-stream ω;
//! * **Pope's correction** β = β₀ f_β, f_β = (1 + 85 χ_ω)/(1 + 100 χ_ω), χ_ω =
//!   |Ω_ij Ω_jk Ŝ_ki / (β* ω)³| with Ŝ_ki = S_ki − ½ (∇·u) δ_ki, for round jets. χ_ω vanishes
//!   in two-dimensional flow.
//!
//! Constants: σ* = 3/5, σ = 1/2, σ_d = 1/8 (0 where ∇k·∇ω ≤ 0), β* = 9/100, β₀ = 0.0708,
//! γ = 13/25 (Wilcox's α), C_lim = 7/8. γ = β₀/β* − σ κ²/√β* sets the model's own von Kármán
//! constant, κ = 0.40.
//!
//! [`KOmega2006::production_limit`] limits the production in the k equation to 20 β* k ω, as
//! in TMR's "Wilcox2006-klim" (the ω equation keeps the full P). The published model has no
//! such limit, so it is off by default; TMR ran its flat-plate reference with it and finds it
//! makes very little difference.
//!
//! # Wall treatments
//!
//! k is zero on a wall and ω grows like 6 ν/(β₀ y²) towards it (y the wall distance). The cells
//! next to a wall are held at an ω set by the [`WallTreatment`]:
//! * **low y+** (the mesh resolves the viscous sublayer, y+ ≲ 1): ω_vis = 6 ν/(β₀ d²) in the
//!   wall cell (d its wall distance), 10 ω_vis on the wall face (Menter's wall value,
//!   60 ν/(β₀ d²)), k = 0 on the wall, the cell's own production;
//! * **wall functions** (first cell centre in the log layer): the wall cell is put in local
//!   equilibrium with Spalding's law, the law the momentum wall flux already follows
//!   ([`super::wall`]). With dU/dy from that law at the cell's u+ = u_t/u_τ and the turbulent
//!   shear stress τ_t = u_τ² − ν dU/dy, P = ε and τ_t = √β* k give
//!   ω_log = (1/√β*) dU/dy, production τ_t dU/dy and, with no k flux into the wall,
//!   k = τ_t/√β* and ν_t = τ_t/(dU/dy), the wall law's own eddy viscosity. In the log layer
//!   this is the classic ω = u_τ/(√β* κ d) and production u_τ³/(κ d) of Launder & Spalding;
//!   nearer the wall it follows the resolved model better: TMR's resolved Wilcox2006 velocity
//!   profile keeps within 1 % of Spalding's law up to y+ ≈ 60 and its slope within 6 % of the
//!   law's up to y+ 50, while the log law's slope is 21–28 % below the profile's at y+ 30–50.
//!   The cell takes ω = max(ω_vis, ω_log), so it returns to the sublayer value where the cell
//!   centre lies below y+ ≈ 5;
//! * **all y+** (default, any first-cell height): ω = √(ω_vis² + ω_log²) (Menter & Esch 2001)
//!   in the wall cell, and the k equation moves from the sublayer form (k = 0 on the wall, the
//!   cell's own production and strain) to the wall-law form (no k flux into the wall, the wall
//!   law's production and strain) with the weight g = 1/(1 + (11.06/y+)⁴) of
//!   [`super::sst::wall_law_weight`]: at y+ ≈ 1 it is the low-y+ treatment, at y+ 30–300 the
//!   wall functions.
//!
//! Where the wall law applies, its strain dU/dy also replaces the cell's in the stress limiter:
//! the least-squares gradient of a wall cell averages the steep slope u_P/d between the wall
//! and the cell centre into its strain, several times the wall law's dU/dy at y+ 30–100, which
//! would switch the limiter on and cut ν_t in the cell.
//!
//! # Numerics
//!
//! As for SST ([`super::sst`]): k and ω are convected with limitedLinear
//! ([`super::solve_transport`]), and the ω diffusion between two cells uses the flux of the
//! near-wall profile ω ∝ 1/y² ([`super::sst::near_wall_flux`]).
//!
//! # Literature
//!
//! * D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
//! * D. C. Wilcox, "Formulation of the k-ω Turbulence Model Revisited", AIAA J. 46(11), 2008,
//!   2823–2838.
//! * NASA TMR, "The Wilcox k-omega Turbulence Model" (turbmodels.larc.nasa.gov/wilcox.html):
//!   equations, constants, wall conditions of Wilcox2006 and Wilcox2006-klim.
//! * F. R. Menter, "Two-Equation Eddy-Viscosity Turbulence Models for Engineering
//!   Applications", AIAA J. 32(8), 1994, 1598–1605 (the ω wall value).
//! * F. R. Menter, T. Esch, "Elements of Industrial Heat Transfer Predictions", 16th Brazilian
//!   Congress of Mechanical Engineering (COBEM), 2001 (ω = √(ω_vis² + ω_log²)).
//! * B. E. Launder, D. B. Spalding, "The Numerical Computation of Turbulent Flows", Comput.
//!   Methods Appl. Mech. Eng. 3, 1974, 269–289 (wall functions: no k flux into the wall,
//!   production from the wall shear).
//! * D. B. Spalding, "A Single Formula for the Law of the Wall", J. Appl. Mech. 28, 1961,
//!   455–458.
//! * ANSYS Fluent 6.3 Theory Guide, §4.5.3, k-ω wall boundary conditions: ω+ = 6/(β y+²) in the
//!   sublayer, ω+ = (1/√β*) du+/dy+ in the log layer, blended in between.

use super::sst::{near_wall_flux, wall_law_weight};
use super::wall::B;
use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc, WallTreatment, BETA_STAR, KAPPA};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;
use std::borrow::Cow;
use std::sync::Arc;

/// σ*, k diffusion.
const SIGMA_K: f64 = 0.6;
/// σ, ω diffusion.
const SIGMA_W: f64 = 0.5;
/// σ_d where ∇k·∇ω > 0.
const SIGMA_D: f64 = 0.125;
/// β₀ of the ω destruction.
const BETA_0: f64 = 0.0708;
/// γ (Wilcox's α) of the ω production.
const GAMMA: f64 = 13.0 / 25.0;
/// Stress limiter.
const C_LIM: f64 = 7.0 / 8.0;
/// k production limit of Wilcox2006-klim, in units of β* k ω.
const PRODUCTION_LIMIT: f64 = 20.0;
const K_FLOOR: f64 = 1e-16;
const OMEGA_FLOOR: f64 = 1e-10;

/// What the wall treatment sets in the cells next to walls.
struct NearWall {
    /// Cells held at `omega`.
    fixed: Vec<bool>,
    omega: Vec<f64>,
    /// Weight of the wall-law form of the k equation (0 in the sublayer, 1 in the log layer).
    weight: Vec<f64>,
    /// The wall law's production τ_t dU/dy, m²/s³.
    production: Vec<f64>,
    /// The wall law's (dU/dy)², 1/s².
    strain2: Vec<f64>,
}

pub struct KOmega2006 {
    pub k: ScalarField,
    pub omega: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// Limit the production in the k equation to 20 β* k ω (TMR's "Wilcox2006-klim"); off by
    /// default, as in the published model.
    pub production_limit: bool,
    pub alpha: f64,
    /// Residuals of the last k and ω solves.
    pub residuals: [f64; 2],
    /// The plants that make and break up turbulence ([`RansModel::set_canopies`]).
    pub canopies: Vec<Arc<crate::vegetation::Canopy>>,
}

impl KOmega2006 {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow) -> KOmega2006 {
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
        let nut = k.cells.iter().zip(&omega.cells).map(|(k, w)| k / w).collect();
        KOmega2006 {
            k,
            omega,
            nut,
            production_limit: false,
            alpha: 0.7,
            residuals: [0.0; 2],
            canopies: vec![],
        }
    }

    /// ω, the wall-law production and strain, and the k wall values next to walls.
    fn near_wall(&mut self, flow: &FlowState) -> NearWall {
        let n = flow.m.n_cells();
        let ni = flow.m.n_internal();
        let mut nw = NearWall {
            fixed: vec![false; n],
            omega: vec![0.0; n],
            weight: vec![0.0; n],
            production: vec![0.0; n],
            strain2: vec![0.0; n],
        };
        for (i, w) in flow.wall.faces.iter().enumerate() {
            let c = w.cell;
            // a rough face: the values of a smooth wall at the distance from the virtual origin,
            // d + y₀, and Spalding's law at the speed measured from there ([`super::rough`])
            let nu = flow.nu_wall(i);
            let (d, y_plus) = flow.wall.effective(i, nu);
            let w_vis = 6.0 * nu / (BETA_0 * d * d);
            let (dudy, tau_t) = spalding_equilibrium(flow.wall.shifted_speed(i), flow.wall.u_tau[i], nu);
            let w_log = dudy / BETA_STAR.sqrt();
            let (w_cell, w_face, g) = match flow.wall.treatment_at(i) {
                WallTreatment::LowYPlus => (w_vis, 10.0 * w_vis, 0.0),
                WallTreatment::AllYPlus => (
                    w_vis.hypot(w_log),
                    (10.0 * w_vis).hypot(w_log),
                    wall_law_weight(y_plus),
                ),
                WallTreatment::WallFunctions => (w_vis.max(w_log), (10.0 * w_vis).max(w_log), 1.0),
            };
            // a cell on several wall faces (a corner) takes the largest values
            if w.governs(flow.y) {
                nw.fixed[c] = true;
                nw.omega[c] = nw.omega[c].max(w_cell);
                nw.weight[c] = nw.weight[c].max(g);
                nw.production[c] = nw.production[c].max(tau_t * dudy);
                nw.strain2[c] = nw.strain2[c].max(dudy * dudy);
            }
            self.omega.boundary[w.face - ni] = w_face;
            // k = 0 on the wall in the sublayer, no k flux into the wall in the log layer
            self.k.boundary[w.face - ni] = g * self.k.cells[c].max(0.0);
        }
        nw
    }
}

/// du+/dy+ of Spalding's law at `u_plus`.
fn spalding_slope(u_plus: f64) -> f64 {
    let ku = KAPPA * u_plus;
    1.0 / (1.0 + (-KAPPA * B).exp() * KAPPA * (ku.exp() - 1.0 - ku - ku * ku / 2.0))
}

/// Velocity gradient dU/dy (1/s) and turbulent shear stress τ_t = u_τ² − ν dU/dy (m²/s²) that
/// Spalding's law gives at a cell with speed `u_t` along the wall and friction velocity `u_tau`
/// (from the same law).
fn spalding_equilibrium(u_t: f64, u_tau: f64, nu: f64) -> (f64, f64) {
    if u_tau <= 0.0 || !u_tau.is_finite() {
        return (0.0, 0.0);
    }
    let dudy = u_tau * u_tau / nu * spalding_slope(u_t / u_tau);
    (dudy, (u_tau * u_tau - nu * dudy).max(0.0))
}

/// Pope's vortex-stretching parameter χ_ω = |Ω_ij Ω_jk Ŝ_ki| / (β* ω)³ from the velocity
/// gradient `g[i][j]` = ∂u_i/∂x_j, with Ŝ_ki = S_ki − ½ (∇·u) δ_ki. Zero in two dimensions.
pub fn vortex_stretching(g: [V3; 3], omega: f64) -> f64 {
    let div = g[0][0] + g[1][1] + g[2][2];
    let rot = |i: usize, j: usize| 0.5 * (g[i][j] - g[j][i]);
    let strain = |i: usize, j: usize| 0.5 * (g[i][j] + g[j][i]) - if i == j { 0.5 * div } else { 0.0 };
    let mut x = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                x += rot(i, j) * rot(j, k) * strain(k, i);
            }
        }
    }
    (x / (BETA_STAR * omega).powi(3)).abs()
}

/// β = β₀ f_β of the ω destruction, f_β = (1 + 85 χ_ω)/(1 + 100 χ_ω).
pub fn beta(chi_omega: f64) -> f64 {
    BETA_0 * (1.0 + 85.0 * chi_omega) / (1.0 + 100.0 * chi_omega)
}

impl RansModel for KOmega2006 {
    fn model(&self) -> Model {
        Model::KOmega
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let nu = |c: usize| flow.nu_at(c);
        let n = m.n_cells();
        let g_u = flow.grad_u;
        let s2 = flow.strain_rate_squared();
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

        // Strain of the stress limiter, 2 S̄_ij S̄_ij = S² − ⅔ (∇·u)², with the wall law's
        // where it applies; ω̂ = max(ω, C_lim √(2 S̄_ij S̄_ij / β*)).
        let limiter: Vec<f64> = (0..n)
            .map(|c| {
                let div = g_u[0][c][0] + g_u[1][c][1] + g_u[2][c][2];
                let s2_bar = (s2[c] - 2.0 / 3.0 * div * div).max(0.0);
                let g = wall.weight[c];
                C_LIM * (((1.0 - g) * s2_bar + g * wall.strain2[c]) / BETA_STAR).sqrt()
            })
            .collect();

        // Production, in wall cells blended with the wall law's.
        let mut prod_k = vec![0.0; n];
        let mut prod_w = vec![0.0; n];
        for c in 0..n {
            let (k, w) = (self.k.cells[c].max(0.0), self.omega.cells[c]);
            let w_hat = w.max(limiter[c]);
            let g = wall.weight[c];
            let p = (1.0 - g) * k / w_hat * s2[c] + g * wall.production[c];
            prod_k[c] = if self.production_limit {
                p.min(PRODUCTION_LIMIT * BETA_STAR * k * w)
            } else {
                p
            };
            // γ (ω/k) P with P = (k/ω̂) S²
            prod_w[c] = GAMMA * w / w_hat * s2[c];
        }
        let k_over_w: Vec<f64> = (0..n).map(|c| self.k.cells[c].max(0.0) / self.omega.cells[c]).collect();

        // k equation.
        let gam_k: Vec<f64> = (0..n).map(|c| nu(c) + SIGMA_K * k_over_w[c]).collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        let mut sp_k: Vec<f64> = (0..n).map(|c| BETA_STAR * self.omega.cells[c]).collect();
        for p in &self.canopies {
            p.add_k(flow.u, &mut prod_k, &mut sp_k);
        }
        let rk = solve_transport(
            flow,
            &mut self.k,
            &gk,
            &gam_kf,
            &prod_k,
            &sp_k,
            self.alpha,
            None,
            K_FLOOR,
        );

        // ω equation.
        let gam_w: Vec<f64> = (0..n).map(|c| nu(c) + SIGMA_W * k_over_w[c]).collect();
        let mut gam_wf = ops::interpolate(m, &gam_w);
        near_wall_flux(m, flow.y, &self.omega.cells, &mut gam_wf);
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let w = self.omega.cells[c];
            let cross = dot(gk[c], gw[c]);
            su[c] = prod_w[c] + if cross > 0.0 { SIGMA_D * cross / w } else { 0.0 };
            let chi = vortex_stretching([g_u[0][c], g_u[1][c], g_u[2][c]], w);
            sp[c] = beta(chi) * w;
        }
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
            OMEGA_FLOOR,
        );

        // Eddy viscosity.
        for c in 0..n {
            self.nut[c] = self.k.cells[c] / self.omega.cells[c].max(limiter[c]);
        }
        self.residuals = [rk, rw];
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
        vec![&self.k, &self.omega]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![&mut self.k, &mut self.omega]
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::turbulence::wall::{spalding_y_plus, WallState};
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    #[test]
    fn constants_give_the_von_karman_constant_0_40() {
        // γ = β₀/β* − σ κ²/√β*: the model's own log layer has κ = 0.40
        let kappa: f64 = 0.40;
        assert!((BETA_0 / BETA_STAR - SIGMA_W * kappa * kappa / BETA_STAR.sqrt() - GAMMA).abs() < 1e-12);
    }

    #[test]
    fn pope_correction_vanishes_in_2d() {
        // any velocity gradient in the x-y plane, with or without divergence
        for g in [
            [[0.3, 2.0, 0.0], [-0.7, 0.1, 0.0], [0.0; 3]],
            [[1.0, -3.0, 0.0], [5.0, 2.0, 0.0], [0.0; 3]],
        ] {
            assert!(vortex_stretching(g, 1.0 / BETA_STAR) < 1e-15, "{g:?}");
        }
        assert_eq!(beta(0.0), BETA_0);
        // a swirl stretched along its axis: χ_ω = Ω² a / (β* ω)³, and β falls towards 0.85 β₀
        let (a, w) = (1.0, 1.0);
        let g = [[a, 0.0, 0.0], [0.0, -a / 2.0, -w], [0.0, w, -a / 2.0]];
        let chi = vortex_stretching(g, 1.0 / BETA_STAR);
        assert!((chi - w * w * a).abs() < 1e-12, "χ_ω {chi}");
        assert!((beta(chi) / BETA_0 - 86.0 / 101.0).abs() < 1e-12);
        assert!((beta(1e12) / BETA_0 - 0.85).abs() < 1e-9);
    }

    #[test]
    fn spalding_slope_is_the_slope_of_the_law() {
        for up in [0.5, 3.0, 8.0, 12.0, 16.0, 22.0] {
            let h = 1e-5;
            let fd = 2.0 * h / (spalding_y_plus(up + h) - spalding_y_plus(up - h));
            assert!((spalding_slope(up) / fd - 1.0).abs() < 1e-6, "u+ {up}");
        }
    }

    #[test]
    fn wall_law_equilibrium_spans_sublayer_and_log_layer() {
        let (nu, u_tau) = (1e-6, 0.05);
        // sublayer (y+ ≈ 0.5): no turbulent stress, dU/dy = u_τ²/ν
        let (dudy, tau_t) = spalding_equilibrium(0.5 * u_tau, u_tau, nu);
        assert!(tau_t / (u_tau * u_tau) < 1e-4, "τ_t {tau_t}");
        assert!((dudy * nu / (u_tau * u_tau) - 1.0).abs() < 1e-4);
        // log layer (u+ = 25, y+ ≈ 3400): τ_t = u_τ², ω_log = u_τ/(√β* κ y), ν_t = κ u_τ y
        let y_plus = spalding_y_plus(25.0);
        let y = y_plus * nu / u_tau;
        let (dudy, tau_t) = spalding_equilibrium(25.0 * u_tau, u_tau, nu);
        assert!((tau_t / (u_tau * u_tau) - 1.0).abs() < 1e-3, "τ_t {tau_t}");
        let w_log = dudy / BETA_STAR.sqrt();
        assert!((w_log * BETA_STAR.sqrt() * KAPPA * y / u_tau - 1.0).abs() < 1e-3);
        assert!((tau_t / dudy / (KAPPA * u_tau * y) - 1.0).abs() < 2e-3);
        // no flow, no wall law
        assert_eq!(spalding_equilibrium(0.0, 0.0, nu), (0.0, 0.0));
    }

    #[test]
    fn free_stream_decays_as_the_model_says() {
        // Uniform flow U along x, no shear: dω/dx = −β₀ ω²/U and dk/dx = −β* k ω/U, so
        // ω = ω₀/s and k = k₀ s^(−β*/β₀) with s = 1 + β₀ ω₀ x/U. Diffusion and cross diffusion
        // are negligible for this k.
        let (len, u, w0, k0, nu) = (1.0, 1.0, 10.0, 1e-6, 1e-6);
        let mesh = BlockMesh::new_2d(50, 2, [0.0, 0.0], [len, 0.1], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Symmetry)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let inflow = Inflow { k: k0, omega: w0 };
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
        let mut model = KOmega2006::new(&m, &bcs, inflow);
        let sf = m.mesh.face_areas();
        let flux: Vec<f64> = (0..m.mesh.n_faces()).map(|f| u * sf[f][0]).collect();
        let vel = [u, 0.0, 0.0].map(|v| ScalarField::uniform(&m, "u", v, Bc::Fixed));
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
            convection: crate::ops::Convection::LimitedLinear,
            curvature: None,
        };
        for _ in 0..300 {
            model.update(&flow);
        }
        assert!(model.residuals.iter().all(|r| *r < 1e-8), "{:?}", model.residuals);
        // Without diffusion, limitedLinear is linear interpolation on this smooth profile, which
        // leaves an odd-even mode of up to 0.5 %; the mean of two neighbouring cells cancels it.
        // The last two cells are left out: the outflow face takes the cell value (first order).
        let cc = m.mesh.cell_centres();
        let exact = |c: usize| {
            let s = 1.0 + BETA_0 * w0 * cc[c][0] / u;
            (w0 / s, k0 * s.powf(-BETA_STAR / BETA_0))
        };
        for c in (0..m.n_cells()).step_by(2).filter(|&c| cc[c + 1][0] < 0.95 * len) {
            let (a, b) = (exact(c), exact(c + 1));
            let w_err = (model.omega.cells[c] + model.omega.cells[c + 1]) / (a.0 + b.0) - 1.0;
            let k_err = (model.k.cells[c] + model.k.cells[c + 1]) / (a.1 + b.1) - 1.0;
            assert!(
                w_err.abs() < 1e-4 && k_err.abs() < 1e-4,
                "x {}: ω {w_err:+e}, k {k_err:+e}",
                cc[c][0]
            );
        }
        for c in 0..m.n_cells() {
            let (k, w) = (model.k.cells[c], model.omega.cells[c]);
            assert!((model.nut[c] - k / w).abs() <= 1e-12 * k / w);
        }
    }
}
