// SPDX-License-Identifier: AGPL-3.0-or-later
//! The SSG/LRR-ω Reynolds stress model (Eisfeld, Rumsey & Togiti 2016; Cécora, Radespiel,
//! Eisfeld & Probst 2015), "SSG/LRR-RSM-w2012" in the NASA Turbulence Modeling Resource, with
//! its simple-diffusion variant ("-SD"). It transports the six Reynolds stresses
//! R_ij = ⟨u_i' u_j'⟩ and ω: no eddy-viscosity assumption at all, so the stresses follow
//! streamline curvature, rotation and the anisotropy that drives secondary flows, and relax
//! towards their local equilibrium through their own history. **Experimental**: see the end of
//! these notes for what is missing.
//!
//! # Equations
//!
//! ```text
//! ∂R_ij/∂t + ∇·(u R_ij) = P_ij + Π_ij − ε_ij + ∇·[(ν + (D_SD/C_μ) k/ω) ∇R_ij]
//! ∂ω/∂t + ∇·(u ω) = α_ω (ω/k) P_kk/2 − β_ω ω² + ∇·[(ν + σ_ω k/ω) ∇ω] + (σ_d/ω) max(∇k·∇ω, 0)
//! P_ij = −R_ik ∂u_j/∂x_k − R_jk ∂u_i/∂x_k,   ε_ij = ⅔ ε δ_ij,   ε = C_μ k ω,   k = ½ R_kk
//! Π_ij = −(C1 ε + ½ C1* P_kk) a_ij + C2 ε (a_ik a_kj − ⅓ a_kl a_kl δ_ij)
//!        + (C3 − C3* √(a_kl a_kl)) k S*_ij + C4 k (a_ik S_jk + a_jk S_ik − ⅔ a_kl S_kl δ_ij)
//!        + C5 k (a_ik W_jk + a_jk W_ik)
//! a_ij = R_ij/k − ⅔ δ_ij,  S*_ij the trace-free strain rate,  W_ij = ½ (∂u_i/∂x_j − ∂u_j/∂x_i)
//! ```
//!
//! Every coefficient φ is blended, φ = F1 φ^(ω) + (1 − F1) φ^(ε), with Menter's
//! F1 = tanh(ζ⁴), ζ = min[max(√k/(C_μ ω d), 500 ν/(ω d²)), 4 σ_ω^(ε) k/(CD d²)],
//! CD = σ_d^(ε)/ω max(∇k·∇ω, 0) (d the wall distance), between the LRR model of Wilcox's ω
//! near walls and the SSG model with Menter's ε in the outer flow:
//!
//! | | α_ω | β_ω | σ_ω | σ_d | C1 | C1* | C2 | C3 | C3* | C4 | C5 | D |
//! |---|---|---|---|---|---|---|---|---|---|---|---|---|
//! | ω (LRR) | 0.5556 | 0.075 | 0.5 | 0 | 1.8 | 0 | 0 | 0.8 | 0 | (18 C2ᴸᴿᴿ + 12)/22 | (20 − 14 C2ᴸᴿᴿ)/22 | 0.75 C_μ |
//! | ε (SSG) | 0.44 | 0.0828 | 0.856 | 1.712 | 1.7 | 0.9 | 1.05 | 0.8 | 0.65 | 0.625 | 0.2 | 0.22 |
//!
//! with C2ᴸᴿᴿ = 0.52 (the value Eisfeld et al. recommend) and C_μ = 0.09. The diffusion is the
//! simple-diffusion form of the TMR page, D_SD = ⅔ D (the generalised gradient diffusion
//! D R_kl/(C_μ ω) ∂R_ij/∂x_l with R_kl replaced by its isotropic part ⅔ k δ_kl). Two exact
//! checks of the pressure–strain model: in isotropic turbulence its rapid part is C3 k S*_ij =
//! (4/5) k S_ij, Crow's (1968) exact result for rapid distortion; without mean strain the LRR
//! set returns the anisotropy to isotropy at the rate (C1 − 1) ε/k, Rotta's model.
//!
//! # Boundaries
//!
//! * No-slip walls (the model is made for a resolved sublayer, y+ ≈ 1, low y+): R_ij = 0 on the
//!   wall; ω held at 6 ν/(β_ω^(ω) d²) in the wall cells and 60 ν/(β_ω^(ω) d²) on the wall face
//!   (Menter 1994). With all y+ and wall functions on coarser meshes the wall cell blends ω
//!   with the log-layer value u_τ/(√C_μ κ d) as k-ω SST does, the stresses have no flux into the
//!   wall in the log layer, and the wall cell's velocity gradient takes the wall law's shear
//!   ([`super::stress::wall_gradients`]): an approximation, not a calibrated wall function.
//! * Inflow: R_ij = ⅔ k δ_ij and ω of the inflow turbulence.
//! * Symmetry planes: the shear stresses across the plane are zero, the others have zero
//!   gradient ([`super::stress::symmetry_axes`]).
//! * Realizability: R_ii ≥ 0 and |R_ij| ≤ √(R_ii R_jj) after every solve.
//!
//! # Momentum
//!
//! The stresses enter the momentum equation through an apparent viscosity ν_t = k/ω, implicit
//! like an eddy viscosity (the value the TMR page gives for the heat flux, and the one that
//! carries the log layer's shear stress), and the rest of the stress, −(R_ij − ⅔ k δ_ij) −
//! ν_t ∂u_i/∂x_j, explicit as a force: converged, the momentum equation holds the transported
//! stresses exactly (⅔ k goes into the pressure). This is the usual practice of collocated
//! finite-volume solvers for second-moment closures (Obi, Perić & Scheuerer 1991; Lien &
//! Leschziner 1994): the implicit part damps the decoupling of stress and velocity that a
//! purely explicit stress allows.
//!
//! # Missing (the model is experimental)
//!
//! * The generalised gradient diffusion of the stresses (only the simple diffusion is in).
//! * The length-scale correction of SSG/LRR-RSM-w2019 (Eisfeld & Rumsey 2020).
//! * Calibrated wall functions for coarse wall cells; rotational periodic boundaries (the
//!   stress components are transported as scalars and not turned across a period); the
//!   free-surface solver.
//! * Frozen-rotor zones: carried by the flux relative to the turning frame, the components of
//!   the stress tensor also turn with the frame, a source −(Ω̂ R − R Ω̂) (Ω̂ v = Ω × v) as the
//!   momentum equation's −Ω × u ([`crate::mrf`]); it is not in yet, and the case check warns.
//! * Validation: the flat plate and the square duct are set up as cases (fv-flat-plate-rsm,
//!   fv-rsm-square-duct), not yet compared.
//!
//! # Literature
//!
//! * B. Eisfeld, C. Rumsey, V. Togiti (2016), "Verification and validation of a second-moment
//!   closure model", AIAA J. 54(5), 1524–1541.
//! * T. Cécora, R. Radespiel, B. Eisfeld, A. Probst (2015), "Differential Reynolds-stress
//!   modeling for aeronautics", AIAA J. 53(3), 739–755.
//! * NASA Turbulence Modeling Resource, "SSG/LRR-RSM-w2012" (equations, constants, boundary
//!   conditions; the model page only).
//! * C. G. Speziale, S. Sarkar, T. B. Gatski (1991), "Modelling the pressure–strain
//!   correlation of turbulence: an invariant dynamical systems approach", J. Fluid Mech. 227,
//!   245–272 (SSG).
//! * B. E. Launder, G. J. Reece, W. Rodi (1975), "Progress in the development of a
//!   Reynolds-stress turbulence closure", J. Fluid Mech. 68(3), 537–566 (LRR).
//! * S. C. Crow (1968), "Viscoelastic properties of fine-grained incompressible turbulence",
//!   J. Fluid Mech. 33(1), 1–20 (rapid pressure–strain of isotropic turbulence).
//! * S. Obi, M. Perić, G. Scheuerer (1991), "Second-moment calculation procedure for turbulent
//!   flows with collocated variable arrangement", AIAA J. 29(4), 585–590; F. S. Lien, M. A.
//!   Leschziner (1994), "A general non-orthogonal collocated finite volume algorithm for
//!   turbulent flow at all speeds incorporating second-moment turbulence-transport closure",
//!   Comput. Methods Appl. Mech. Eng. 114, 123–148 (the implicit and explicit parts of the
//!   stress in the momentum equation).
//! * F. R. Menter (1994), "Two-equation eddy-viscosity turbulence models for engineering
//!   applications", AIAA J. 32(8), 1598–1605 (F1 and the wall value of ω).

use super::qcr::M3;
use super::stress::{self, combine, ddot, mul, trace, COMPONENTS, I3};
use super::{
    solve_transport, FlowState, Inflow, Model, RansModel, StressFlow, TurbBc, WallTreatment, C_MU,
    KAPPA,
};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;
use std::borrow::Cow;

/// The names of the six stress fields, in [`COMPONENTS`] order.
pub const NAMES: [&str; 6] = ["Rxx", "Ryy", "Rzz", "Rxy", "Rxz", "Ryz"];
/// C2 of the LRR model under the ω set (Eisfeld et al. 2016 recommend 0.52 over LRR's 0.4).
pub const C2_LRR: f64 = 0.52;
/// y+ where the sublayer's u+ = y+ meets the log law.
const Y_PLUS_LAM: f64 = 11.06;
/// Floor of the normal stresses, m²/s².
const FLOOR: f64 = 1e-16;

/// The coefficients of the model at one blending.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Coefficients {
    pub alpha_w: f64,
    pub beta_w: f64,
    pub sigma_w: f64,
    pub sigma_d: f64,
    pub c1: f64,
    pub c1s: f64,
    pub c2: f64,
    pub c3: f64,
    pub c3s: f64,
    pub c4: f64,
    pub c5: f64,
    /// D of the generalised gradient diffusion.
    pub d: f64,
}

impl Coefficients {
    /// The ω set: LRR with Wilcox's ω equation, near walls.
    pub const OMEGA: Coefficients = Coefficients {
        alpha_w: 0.5556,
        beta_w: 0.075,
        sigma_w: 0.5,
        sigma_d: 0.0,
        c1: 1.8,
        c1s: 0.0,
        c2: 0.0,
        c3: 0.8,
        c3s: 0.0,
        c4: (18.0 * C2_LRR + 12.0) / 22.0,
        c5: (20.0 - 14.0 * C2_LRR) / 22.0,
        d: 0.75 * C_MU,
    };
    /// The ε set: SSG with Menter's ε written for ω, in the outer flow.
    pub const EPSILON: Coefficients = Coefficients {
        alpha_w: 0.44,
        beta_w: 0.0828,
        sigma_w: 0.856,
        sigma_d: 1.712,
        c1: 1.7,
        c1s: 0.9,
        c2: 1.05,
        c3: 0.8,
        c3s: 0.65,
        c4: 0.625,
        c5: 0.2,
        d: 0.22,
    };

    /// F1 φ^(ω) + (1 − F1) φ^(ε) of every coefficient.
    pub fn blend(f1: f64) -> Coefficients {
        let (a, b) = (Coefficients::OMEGA, Coefficients::EPSILON);
        let m = |x: f64, y: f64| f1 * x + (1.0 - f1) * y;
        Coefficients {
            alpha_w: m(a.alpha_w, b.alpha_w),
            beta_w: m(a.beta_w, b.beta_w),
            sigma_w: m(a.sigma_w, b.sigma_w),
            sigma_d: m(a.sigma_d, b.sigma_d),
            c1: m(a.c1, b.c1),
            c1s: m(a.c1s, b.c1s),
            c2: m(a.c2, b.c2),
            c3: m(a.c3, b.c3),
            c3s: m(a.c3s, b.c3s),
            c4: m(a.c4, b.c4),
            c5: m(a.c5, b.c5),
            d: m(a.d, b.d),
        }
    }

    /// The stresses' diffusivity per k/ω in the simple-diffusion form, ⅔ D/C_μ: ½ with the ω
    /// set, 1.63 with the ε set.
    pub fn stress_diffusivity(&self) -> f64 {
        2.0 / 3.0 * self.d / C_MU
    }
}

/// The source terms of the stress equations at one point, m²/s³.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sources {
    /// P_ij.
    pub production: M3,
    /// Π_ij.
    pub pressure_strain: M3,
    /// ε_ij = ⅔ ε δ_ij.
    pub dissipation: M3,
}

impl Sources {
    /// P_ij + Π_ij − ε_ij.
    pub fn total(&self) -> M3 {
        combine(&[
            (1.0, &self.production),
            (1.0, &self.pressure_strain),
            (-1.0, &self.dissipation),
        ])
    }
}

fn transpose(g: &M3) -> M3 {
    [0, 1, 2].map(|i| [0, 1, 2].map(|j| g[j][i]))
}

/// The anisotropy a_ij = R_ij/k − ⅔ δ_ij (zero without turbulence).
pub fn anisotropy(r: &M3) -> M3 {
    let k = 0.5 * trace(r);
    if k > 1e-300 {
        combine(&[(1.0 / k, r), (-2.0 / 3.0, &I3)])
    } else {
        [[0.0; 3]; 3]
    }
}

/// Production, pressure–strain and dissipation of the stresses `r` (m²/s²) for the velocity
/// gradient `g` (g_ij = ∂u_i/∂x_j, 1/s), ω (1/s) and the coefficients `co`.
pub fn sources(r: &M3, g: &M3, omega: f64, co: &Coefficients) -> Sources {
    let k = 0.5 * trace(r);
    let eps = C_MU * k * omega;
    let a = anisotropy(r);
    let (s0, w) = stress::strain_rotation(g);
    let s = stress::deviator(&s0);
    let p = combine(&[(-1.0, &mul(r, &transpose(g))), (-1.0, &mul(g, r))]);
    let pkk = trace(&p);
    let aa = ddot(&a, &a);
    let quad = combine(&[(1.0, &mul(&a, &a)), (-aa / 3.0, &I3)]);
    let strain = combine(&[
        (1.0, &mul(&a, &s)),
        (1.0, &mul(&s, &a)),
        (-2.0 / 3.0 * ddot(&a, &s), &I3),
    ]);
    // a_ik W_jk + a_jk W_ik = (W a − a W)_ij
    let rotation = combine(&[(1.0, &mul(&w, &a)), (-1.0, &mul(&a, &w))]);
    let pi = combine(&[
        (-(co.c1 * eps + 0.5 * co.c1s * pkk), &a),
        (co.c2 * eps, &quad),
        ((co.c3 - co.c3s * aa.sqrt()) * k, &s),
        (co.c4 * k, &strain),
        (co.c5 * k, &rotation),
    ]);
    Sources {
        production: p,
        pressure_strain: pi,
        dissipation: I3.map(|row| row.map(|v| 2.0 / 3.0 * eps * v)),
    }
}

/// dR_ij/dt and dω/dt of homogeneous turbulence (no transport): the model's source terms
/// alone.
pub fn homogeneous_rates(r: &M3, omega: f64, g: &M3, co: &Coefficients) -> (M3, f64) {
    let s = sources(r, g, omega, co);
    let k = 0.5 * trace(r);
    let p = 0.5 * trace(&s.production);
    let dw = if k > 1e-300 {
        co.alpha_w * omega / k * p
    } else {
        0.0
    } - co.beta_w * omega * omega;
    (s.total(), dw)
}

/// Make the stresses of one point realizable: normal stresses at least [`FLOOR`], each shear
/// stress at most √(R_ii R_jj) in size. Returns whether anything changed.
pub fn realizable(r: &mut M3) -> bool {
    let mut changed = false;
    for i in 0..3 {
        // (NaN too)
        if r[i][i].is_nan() || r[i][i] < FLOOR {
            r[i][i] = FLOOR;
            changed = true;
        }
    }
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let lim = (r[i][i] * r[j][j]).sqrt();
        if r[i][j].abs() > lim {
            r[i][j] = r[i][j].clamp(-lim, lim);
            r[j][i] = r[i][j];
            changed = true;
        }
    }
    changed
}

/// What the wall treatment sets in the cells next to walls.
struct NearWall {
    fixed: Vec<bool>,
    omega: Vec<f64>,
}

/// The SSG/LRR-ω Reynolds stress model.
pub struct Rsm {
    /// The six stresses R_ij = ⟨u_i' u_j'⟩ (m²/s²), in [`COMPONENTS`] order.
    pub r: Vec<ScalarField>,
    pub omega: ScalarField,
    /// k = ½ R_kk in the cells, m²/s².
    pub k: Vec<f64>,
    /// The apparent viscosity k/ω of the momentum and heat equations, m²/s.
    pub nut: Vec<f64>,
    /// Blending function F1 (1 near walls, 0 in the free stream).
    pub f1: Vec<f64>,
    pub alpha: f64,
    /// Residuals of the last solves, in field order (six stresses, ω).
    pub residuals: [f64; 7],
    /// Cells where the realizability limits acted at the last update.
    pub clipped: usize,
    /// The turbulence kind of every patch.
    kinds: Vec<TurbBc>,
    /// The symmetry planes, found at the first update.
    sym: Option<Vec<Option<usize>>>,
}

impl Rsm {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field (isotropic
    /// stresses ⅔ k δ_ij).
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow) -> Rsm {
        let ni = m.n_internal();
        let r: Vec<ScalarField> = COMPONENTS
            .iter()
            .zip(NAMES)
            .map(|(&(i, j), name)| {
                let iso = |k: f64| if i == j { 2.0 / 3.0 * k } else { 0.0 };
                let mut f = ScalarField::carried(m, name, iso(start.k), Bc::ZeroGradient);
                for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
                    match *bc {
                        TurbBc::Wall => {
                            f.bcs[p] = Bc::Fixed;
                            for face in patch.faces() {
                                f.boundary[face - ni] = 0.0;
                            }
                        }
                        TurbBc::Inlet(t) => {
                            f.bcs[p] = Bc::Fixed;
                            for face in patch.faces() {
                                f.boundary[face - ni] = iso(t.k);
                            }
                        }
                        TurbBc::ZeroGradient | TurbBc::Empty => {}
                    }
                }
                f
            })
            .collect();
        let mut omega = ScalarField::carried(m, "omega", start.omega, Bc::ZeroGradient);
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            match *bc {
                TurbBc::Wall => omega.bcs[p] = Bc::Fixed,
                TurbBc::Inlet(t) => {
                    omega.bcs[p] = Bc::Fixed;
                    for face in patch.faces() {
                        omega.boundary[face - ni] = t.omega;
                    }
                }
                TurbBc::ZeroGradient | TurbBc::Empty => {}
            }
        }
        let n = m.n_cells();
        let mut s = Rsm {
            r,
            omega,
            k: vec![start.k; n],
            nut: vec![0.0; n],
            f1: vec![1.0; n],
            alpha: 0.7,
            residuals: [0.0; 7],
            clipped: 0,
            kinds: bcs.to_vec(),
            sym: None,
        };
        s.refresh();
        s
    }

    /// The stress tensor of cell `c`.
    pub fn tensor(&self, c: usize) -> M3 {
        let mut t = [[0.0; 3]; 3];
        for (f, &(i, j)) in self.r.iter().zip(&COMPONENTS) {
            t[i][j] = f.cells[c];
            t[j][i] = f.cells[c];
        }
        t
    }

    /// k and the apparent viscosity from the stresses and ω as they stand.
    fn refresh(&mut self) {
        for c in 0..self.k.len() {
            let k = 0.5 * (self.r[0].cells[c] + self.r[1].cells[c] + self.r[2].cells[c]);
            self.k[c] = k.max(0.0);
            self.nut[c] = self.k[c] / self.omega.cells[c].max(1e-300);
        }
    }

    /// ω and the stresses' wall values next to walls: as k-ω SST ([`super::sst`]) with β_ω of
    /// the ω set; the stresses' wall values are g R_ij of the cell (zero in the sublayer, no
    /// flux into the wall in the log layer).
    fn near_wall(&mut self, flow: &FlowState) -> NearWall {
        let n = flow.m.n_cells();
        let ni = flow.m.n_internal();
        let mut nw = NearWall {
            fixed: vec![false; n],
            omega: vec![0.0; n],
        };
        let beta = Coefficients::OMEGA.beta_w;
        for (i, w) in flow.wall.faces.iter().enumerate() {
            let c = w.cell;
            let (d, y_plus) = flow.wall.effective(i, flow.nu);
            let w_vis = 6.0 * flow.nu_wall(i) / (beta * d * d);
            let w_log = flow.wall.u_tau[i] / (C_MU.sqrt() * KAPPA * d);
            let (w_cell, w_face, g) = match flow.wall.treatment_at(i) {
                WallTreatment::LowYPlus => (w_vis, 10.0 * w_vis, 0.0),
                WallTreatment::AllYPlus => (
                    w_vis.hypot(w_log),
                    (10.0 * w_vis).hypot(w_log),
                    super::sst::wall_law_weight(y_plus),
                ),
                WallTreatment::WallFunctions if y_plus >= Y_PLUS_LAM => (w_log, w_log, 1.0),
                WallTreatment::WallFunctions => (w_vis, 10.0 * w_vis, 0.0),
            };
            if w.governs(flow.y) {
                nw.omega[c] = nw.omega[c].max(w_cell);
                nw.fixed[c] = true;
            }
            self.omega.boundary[w.face - ni] = w_face;
            for f in self.r.iter_mut() {
                f.boundary[w.face - ni] = g * f.cells[c];
            }
        }
        nw
    }
}

impl RansModel for Rsm {
    fn model(&self) -> Model {
        Model::SsgLrrRsm
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let nu = |c: usize| flow.nu_at(c);
        let n = m.n_cells();
        if self.sym.is_none() {
            let sym = stress::symmetry_axes(m, flow.u, &self.kinds);
            let mut fields: Vec<&mut ScalarField> = self.r.iter_mut().collect();
            stress::set_symmetry_conditions(m, &mut fields, &sym);
            self.sym = Some(sym);
        }
        self.refresh();
        let wall = self.near_wall(flow);
        for c in 0..n {
            if wall.fixed[c] {
                self.omega.cells[c] = wall.omega[c];
            }
        }
        let mut gr: Vec<Vec<V3>> = Vec::with_capacity(6);
        for f in self.r.iter_mut() {
            let g0 = grad::least_squares(m, f);
            flow.carry(f, &g0);
            gr.push(grad::least_squares(m, f));
        }
        let gw0 = grad::least_squares(m, &self.omega);
        flow.carry(&mut self.omega, &gw0);
        let gw = grad::least_squares(m, &self.omega);
        let gk: Vec<V3> = (0..n)
            .map(|c| [0, 1, 2].map(|x| 0.5 * (gr[0][c][x] + gr[1][c][x] + gr[2][c][x])))
            .collect();
        let mut g = stress::cell_gradients(flow.grad_u, n);
        stress::wall_gradients(m, flow.u, flow.wall, flow.y, flow.nu, &mut g);

        // Blending, and the sources from the stresses as they stand.
        let eps_set = Coefficients::EPSILON;
        let mut f1 = vec![0.0; n];
        let mut su: Vec<Vec<f64>> = vec![vec![0.0; n]; 6];
        let mut sp: Vec<Vec<f64>> = vec![vec![0.0; n]; 6];
        let mut p_k = vec![0.0; n];
        for c in 0..n {
            let (k, w, y) = (self.k[c], self.omega.cells[c], flow.y[c]);
            let kw = dot(gk[c], gw[c]);
            let cd = (eps_set.sigma_d / w * kw).max(1e-20);
            let zeta = (k.sqrt() / (C_MU * w * y))
                .max(500.0 * nu(c) / (w * y * y))
                .min(4.0 * eps_set.sigma_w * k / (cd * y * y));
            f1[c] = zeta.powi(4).tanh();
            let co = Coefficients::blend(f1[c]);
            let r = self.tensor(c);
            let s = sources(&r, &g[c], w, &co);
            let total = s.total();
            // the return term −(C1 ε + ½ C1* P_kk) a_ij holds −λ R_ij: implicit
            let pkk = trace(&s.production);
            let lambda = if k > 1e-300 {
                (co.c1 * C_MU * k * w + 0.5 * co.c1s * pkk).max(0.0) / k
            } else {
                0.0
            };
            for (q, &(i, j)) in COMPONENTS.iter().enumerate() {
                let explicit = total[i][j] + lambda * r[i][j];
                sp[q][c] = lambda;
                if i == j && explicit < 0.0 {
                    // a net loss of a normal stress is implicit too (Patankar), so it stays
                    // positive
                    sp[q][c] += -explicit / r[i][i].max(FLOOR);
                } else {
                    su[q][c] = explicit;
                }
            }
            p_k[c] = if k > 1e-300 { 0.5 * pkk / k } else { 0.0 };
        }

        // The six stress equations, with the simple-diffusion diffusivity.
        let gam: Vec<f64> = (0..n)
            .map(|c| {
                nu(c) + Coefficients::blend(f1[c]).stress_diffusivity() * self.k[c]
                    / self.omega.cells[c]
            })
            .collect();
        let gam_f = ops::interpolate(m, &gam);
        for (q, &(i, j)) in COMPONENTS.iter().enumerate() {
            let floor = if i == j { FLOOR } else { f64::NEG_INFINITY };
            self.residuals[q] = solve_transport(
                flow,
                &mut self.r[q],
                &gr[q],
                &gam_f,
                &su[q],
                &sp[q],
                self.alpha,
                None,
                floor,
            );
        }
        let mut clipped = 0;
        for c in 0..n {
            let mut r = self.tensor(c);
            if realizable(&mut r) {
                clipped += 1;
                for (f, &(i, j)) in self.r.iter_mut().zip(&COMPONENTS) {
                    f.cells[c] = r[i][j];
                }
            }
        }
        self.clipped = clipped;

        // ω equation.
        let gam_w: Vec<f64> = (0..n)
            .map(|c| nu(c) + Coefficients::blend(f1[c]).sigma_w * self.k[c] / self.omega.cells[c])
            .collect();
        let mut gam_wf = ops::interpolate(m, &gam_w);
        super::sst::near_wall_flux(m, flow.y, &self.omega.cells, &mut gam_wf);
        let mut su_w = vec![0.0; n];
        let mut sp_w = vec![0.0; n];
        for c in 0..n {
            let co = Coefficients::blend(f1[c]);
            let w = self.omega.cells[c];
            let pw = co.alpha_w * p_k[c];
            su_w[c] = w * pw.max(0.0) + co.sigma_d / w * dot(gk[c], gw[c]).max(0.0);
            sp_w[c] = co.beta_w * w + (-pw).max(0.0);
        }
        self.residuals[6] = solve_transport(
            flow,
            &mut self.omega,
            &gw,
            &gam_wf,
            &su_w,
            &sp_w,
            self.alpha,
            Some(&wall.fixed),
            1e-10,
        );
        self.f1 = f1;
        self.refresh();
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn residuals(&self) -> [f64; 2] {
        let r = self.residuals[..6].iter().fold(0.0f64, |a, b| a.max(*b));
        [r, self.residuals[6]]
    }

    fn equation_residuals(&self) -> Vec<(&str, f64)> {
        self.fields()
            .into_iter()
            .zip(self.residuals)
            .map(|(f, r)| (f.name.as_str(), r))
            .collect()
    }

    fn fields(&self) -> Vec<&ScalarField> {
        self.r.iter().chain(std::iter::once(&self.omega)).collect()
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        self.r
            .iter_mut()
            .chain(std::iter::once(&mut self.omega))
            .collect()
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k)
    }

    fn omega(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.omega.cells))
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Owned(
            self.k
                .iter()
                .zip(&self.omega.cells)
                .map(|(k, w)| C_MU * k * w)
                .collect(),
        ))
    }

    fn state(&self) -> Vec<(&'static str, &[f64])> {
        vec![("k", &self.k)]
    }

    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        vec![("k", &mut self.k)]
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        stress::STRESS_NAMES
            .iter()
            .zip(&self.r)
            .map(|(name, f)| (*name, "m²/s²", Cow::Borrowed(&f.cells[..])))
            .collect()
    }

    fn stress_force(&self, s: &StressFlow) -> Option<Vec<V3>> {
        let m = s.m;
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::periodic::velocity_gradient(m, s.u, i))
            .collect();
        let sym = stress::symmetry_axes(m, s.u, s.kinds);
        let mut t: Vec<M3> = (0..m.n_cells())
            .map(|c| {
                let r = self.tensor(c);
                let k = 0.5 * trace(&r);
                let rho = s.density.map_or(1.0, |d| d[c]);
                // −(R_ij − ⅔ k δ_ij) less the apparent viscosity's implicit ν_t ∂u_i/∂x_j
                [0, 1, 2].map(|i| {
                    [0, 1, 2].map(|j| {
                        let iso = if i == j { 2.0 / 3.0 * k } else { 0.0 };
                        rho * (-(r[i][j] - iso) - self.nut[c] * grad_u[i][c][j])
                    })
                })
            })
            .collect();
        // the wall-normal normal stress goes into the pressure
        stress::without_wall_normal_stress(&mut t, &stress::wall_normals(m, s.y, s.kinds));
        Some(stress::divergence(m, &t, s.kinds, &sym))
    }

    fn gives_the_whole_stress(&self) -> bool {
        true
    }

    fn summary(&self) -> Option<String> {
        let n = self.k.len();
        let normal = (0..n).fold(0.0f64, |s, c| {
            let a = anisotropy(&self.tensor(c));
            s.max(a[0][0].abs()).max(a[1][1].abs()).max(a[2][2].abs())
        });
        Some(format!(
            "SSG/LRR-ω Reynolds stress model (experimental): normal-stress anisotropy up to {normal:.2}; the realizability limits acted in {} of {n} cells at the last iteration",
            self.clipped
        ))
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rk4(mut r: M3, mut w: f64, g: &M3, co: &Coefficients, dt: f64, steps: usize) -> (M3, f64) {
        let add = |a: &M3, b: &M3, h: f64| combine(&[(1.0, a), (h, b)]);
        for _ in 0..steps {
            let (k1, l1) = homogeneous_rates(&r, w, g, co);
            let (k2, l2) = homogeneous_rates(&add(&r, &k1, 0.5 * dt), w + 0.5 * dt * l1, g, co);
            let (k3, l3) = homogeneous_rates(&add(&r, &k2, 0.5 * dt), w + 0.5 * dt * l2, g, co);
            let (k4, l4) = homogeneous_rates(&add(&r, &k3, dt), w + dt * l3, g, co);
            r = combine(&[
                (1.0, &r),
                (dt / 6.0, &k1),
                (dt / 3.0, &k2),
                (dt / 3.0, &k3),
                (dt / 6.0, &k4),
            ]);
            w += dt / 6.0 * (l1 + 2.0 * l2 + 2.0 * l3 + l4);
        }
        (r, w)
    }

    /// The constants of the TMR page: C4 and C5 of the ω set from C2ᴸᴿᴿ = 0.52, and the
    /// stresses' diffusivity of the simple-diffusion form (½ and 1.63 times k/ω).
    #[test]
    fn coefficients_of_the_two_sets() {
        let w = Coefficients::OMEGA;
        assert!(
            (w.c4 - 0.970909).abs() < 1e-6 && (w.c5 - 0.578182).abs() < 1e-6,
            "{w:?}"
        );
        assert!((w.stress_diffusivity() - 0.5).abs() < 1e-12);
        assert!((Coefficients::EPSILON.stress_diffusivity() - 1.629630).abs() < 1e-6);
        assert_eq!(Coefficients::blend(1.0), Coefficients::OMEGA);
        assert_eq!(Coefficients::blend(0.0), Coefficients::EPSILON);
    }

    /// Isotropic turbulence suddenly strained: the rapid pressure–strain is (4/5) k S_ij
    /// (Crow 1968), in both sets; the production −(4/3) k S_ij; the slow part and the
    /// nonlinear terms vanish with the anisotropy.
    #[test]
    fn rapid_pressure_strain_of_isotropic_turbulence_is_crows() {
        let k = 0.7;
        let r = I3.map(|row| row.map(|v| 2.0 / 3.0 * k * v));
        let g = [[0.4, 1.3, -0.2], [0.3, -0.1, 0.8], [-0.6, 0.5, -0.3]];
        let (s0, _) = stress::strain_rotation(&g);
        let s = stress::deviator(&s0);
        for co in [Coefficients::OMEGA, Coefficients::EPSILON] {
            let src = sources(&r, &g, 3.0, &co);
            for i in 0..3 {
                for j in 0..3 {
                    assert!(
                        (src.pressure_strain[i][j] - 0.8 * k * s[i][j]).abs() < 1e-12,
                        "{co:?}"
                    );
                    assert!((src.production[i][j] + 4.0 / 3.0 * k * s0[i][j]).abs() < 1e-12);
                }
            }
        }
    }

    /// Homogeneous shear dU/dy = S from isotropy: at the start dR_12/dt = −⅔ k S + ⅖ k S
    /// (production and rapid pressure–strain), the normal stresses get only the dissipation;
    /// later the equations settle where P/ε = β_ω/(α_ω C_μ) (k and ε grow at the same rate),
    /// 1.5 with the ω set and 2.09 with the ε set, at an anisotropy with u'² > w'² > v'² and
    /// a12 ≈ −0.31 (ω set) and −0.33 (ε set).
    #[test]
    fn homogeneous_shear() {
        let (k, w, shear) = (1.0, 1.0, 1.0);
        let g = [[0.0, shear, 0.0], [0.0; 3], [0.0; 3]];
        let r0 = I3.map(|row| row.map(|v| 2.0 / 3.0 * k * v));
        for co in [Coefficients::OMEGA, Coefficients::EPSILON] {
            let (dr, _) = homogeneous_rates(&r0, w, &g, &co);
            assert!(
                (dr[0][1] - (-2.0 / 3.0 + 0.4) * k * shear).abs() < 1e-12,
                "{dr:?}"
            );
            for i in 0..3 {
                assert!((dr[i][i] + 2.0 / 3.0 * C_MU * k * w).abs() < 1e-12);
            }
        }
        for (co, pe, a12) in [
            (Coefficients::OMEGA, 1.4999, -0.3136),
            (Coefficients::EPSILON, 2.0909, -0.3280),
        ] {
            let (r, w) = rk4(r0, w, &g, &co, 0.01, 10_000);
            let k = 0.5 * trace(&r);
            let a = anisotropy(&r);
            let p = -r[0][1] * shear;
            assert!(
                (p / (C_MU * k * w) - co.beta_w / (co.alpha_w * C_MU)).abs() < 2e-3,
                "P/ε {}",
                p / (C_MU * k * w)
            );
            assert!((p / (C_MU * k * w) - pe).abs() < 2e-3);
            assert!((a[0][1] - a12).abs() < 2e-3, "{a:?}");
            assert!(
                a[0][0] > a[2][2] && a[2][2] > a[1][1] && a[2][2] < 0.0,
                "{a:?}"
            );
            let mut rr = r;
            assert!(!realizable(&mut rr));
        }
    }

    /// Decaying anisotropic turbulence without mean strain: with the LRR (ω) set the
    /// anisotropy returns to isotropy at Rotta's rate (C1 − 1) ε/k, while k and ω decay as
    /// the ω equation says: ω = ω0/(1 + β ω0 t), k = k0 (1 + β ω0 t)^(−C_μ/β),
    /// a = a0 (1 + β ω0 t)^(−(C1 − 1) C_μ/β). The SSG (ε) set, with its nonlinear slow term,
    /// returns too and stays trace-free.
    #[test]
    fn return_to_isotropy() {
        let r0 = [[1.2, 0.1, 0.0], [0.1, 0.5, 0.0], [0.0, 0.0, 0.3]];
        let (w0, t) = (2.0, 3.0);
        let co = Coefficients::OMEGA;
        let (r, w) = rk4(r0, w0, &[[0.0; 3]; 3], &co, 1e-3, 3000);
        let f = 1.0 + co.beta_w * w0 * t;
        let (k0, k) = (0.5 * trace(&r0), 0.5 * trace(&r));
        assert!((w - w0 / f).abs() < 1e-9 * w0);
        assert!((k - k0 * f.powf(-C_MU / co.beta_w)).abs() < 1e-9 * k0);
        let (a0, a) = (anisotropy(&r0), anisotropy(&r));
        let decay = f.powf(-(co.c1 - 1.0) * C_MU / co.beta_w);
        for i in 0..3 {
            for j in 0..3 {
                assert!((a[i][j] - a0[i][j] * decay).abs() < 1e-9, "{i}{j}");
            }
        }
        let (r_ssg, _) = rk4(r0, w0, &[[0.0; 3]; 3], &Coefficients::EPSILON, 1e-3, 3000);
        let a_ssg = anisotropy(&r_ssg);
        assert!(ddot(&a_ssg, &a_ssg) < 0.7 * ddot(&a0, &a0) && trace(&a_ssg).abs() < 1e-12);
    }

    /// The limits keep the stresses realizable and leave realizable ones alone.
    #[test]
    fn realizability_limits() {
        let mut r = [[1.0, 2.0, 0.1], [2.0, 0.5, -3.0], [0.1, -3.0, -0.2]];
        assert!(realizable(&mut r));
        assert_eq!(r[2][2], FLOOR);
        assert!((r[0][1] - (0.5f64).sqrt()).abs() < 1e-15 && r[1][0] == r[0][1]);
        assert!(r[1][2].abs() <= (0.5 * FLOOR).sqrt() * (1.0 + 1e-12));
        let mut ok = [[1.0, 0.3, 0.1], [0.3, 0.5, -0.2], [0.1, -0.2, 0.4]];
        let before = ok;
        assert!(!realizable(&mut ok));
        assert_eq!(ok, before);
    }
}
