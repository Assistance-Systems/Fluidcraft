// SPDX-License-Identifier: AGPL-3.0-or-later
//! Detached-eddy simulation (DES): hybrid RANS-LES on the k-ω SST and Spalart–Allmaras models.
//! The RANS model runs where the mesh is too coarse to resolve the turbulence (attached
//! boundary layers); where the mesh resolves eddies (separated regions, wakes) the model's
//! length scale is cut to the cell size and it acts as a subgrid model. A transient run
//! resolves the eddies in those regions.
//!
//! The hybrid length scale, by [`Variant`]:
//!
//! * DES (Spalart, Jou, Strelets & Allmaras 1997; for SST Strelets 2001): l = min(l_RANS, l_LES),
//!   l_LES = C_DES Δ, Δ = h_max (the longest cell edge). The switch depends on the mesh only, so
//!   a mesh refined inside an attached boundary layer (spacing below the layer's thickness) can
//!   switch part of it to LES without resolved eddies to carry the stress ("modelled-stress
//!   depletion", which can cause grid-induced separation; Spalart 2009).
//! * DDES (Spalart, Deck, Shur, Squires, Strelets & Travin 2006; for SST Gritskevich, Garbaruk,
//!   Schütze & Menter 2012): l = l_RANS − f_d max(0, l_RANS − l_LES), with the shielding function
//!   f_d = 1 − tanh((C_d1 r_d)^C_d2), r_d = (ν_t + ν)/(κ² d² √(U_ij U_ij)). In an attached
//!   boundary layer r_d ≈ 1 near the wall, so f_d ≈ 0 and the layer stays RANS whatever the mesh;
//!   outside it r_d → 0, f_d → 1 and the model is DES.
//! * IDDES (Shur, Spalart, Strelets & Travin 2008; for SST Gritskevich et al. 2012): DDES plus a
//!   wall-modelled LES branch where the inflow carries resolved turbulence into a boundary layer
//!   on a fine mesh: l = f̃_d (1 + f_e) l_RANS + (1 − f̃_d) l_LES with
//!   Δ = min(C_w max(d, h_max), h_max) (Gritskevich et al.'s form, without the wall-normal step
//!   of Shur et al.), f̃_d = max(1 − f_dt, f_B), f_dt = 1 − tanh((C_dt1 r_dt)^C_dt2),
//!   f_B = min(2 exp(−9 α²), 1), α = 0.25 − d/h_max, f_e = max(f_e1 − 1, 0) Ψ f_e2,
//!   f_e1 = 2 exp(−11.09 α²) (α ≥ 0) or 2 exp(−9 α²) (α < 0), f_e2 = 1 − max(f_t, f_l),
//!   f_t = tanh((C_t² r_dt)³), f_l = tanh((C_l² r_dl)^10), r_dt = ν_t/(κ² d² √(U_ij U_ij)),
//!   r_dl = ν/(κ² d² √(U_ij U_ij)).
//!
//! Where the length enters:
//! * SST: the destruction of k, β* k ω = k^{3/2}/l_RANS with l_RANS = √k/(β* ω), becomes
//!   k^{3/2}/l ([`Des::sst`] gives the factor l_RANS/l); C_DES = 0.78 F1 + 0.61 (1 − F1)
//!   (Strelets 2001). The ω equation and ν_t are those of SST.
//! * SA: the wall distance d of the destruction and of S̃ becomes d̃ = l ([`Des::sa`]), with
//!   l_RANS = d, C_DES = 0.65 and the low-Reynolds-number correction Ψ of Spalart et al. (2006),
//!   Ψ² = min(100, (1 − c_b1 f_v2/(c_w1 κ² f_w*))/f_v1), f_w* = 0.424 (no f_t2 term, as the SA
//!   model here has none).
//!
//! Constants: SA (Spalart et al. 2006; Shur et al. 2008): C_d1 = 8, C_d2 = 3, C_dt1 = 8,
//! C_dt2 = 3, C_l = 3.55, C_t = 1.63. SST (Gritskevich et al. 2012): C_d1 = 20, C_d2 = 3,
//! C_dt1 = 20, C_dt2 = 3, C_l = 5, C_t = 1.87. C_w = 0.15 for both.
//!
//! Each update also gives the blending factor σ of the hybrid convection scheme of Travin,
//! Shur, Strelets & Spalart (2000), as Strelets (2001) wrote it: σ = σ_max tanh(A^{C_H1}),
//! A = C_H2 max(C_DES Δ_max/(l_turb g) − 0.5, 0), l_turb = √((ν + ν_t)/(C_μ^{3/2} K)),
//! K = max(√((S² + Ω²)/2), 0.1/τ), g = tanh(B⁴), B = C_H3 Ω max(Ω, S)/max((S² + Ω²)/2, 10⁻²⁰),
//! C_H1 = 3, C_H2 = 1, C_H3 = 2, σ_max = 1, τ a convective time of the flow (body length over
//! free-stream speed). σ → 1 (upwind-biased) in RANS regions and in irrotational flow, σ → 0
//! (central) in the resolved eddies; the momentum equation blends its face values with it
//! ([`crate::ops::convection_hybrid`]).
//!
//! References: P. R. Spalart, W.-H. Jou, M. Strelets & S. R. Allmaras, "Comments on the
//! feasibility of LES for wings, and on a hybrid RANS/LES approach", 1st AFOSR Int. Conf. on
//! DNS/LES, Ruston (1997); M. Shur, P. R. Spalart, M. Strelets & A. Travin, "Detached-eddy
//! simulation of an airfoil at high angle of attack", Engineering Turbulence Modelling and
//! Experiments 4 (1999) 669–678 (C_DES = 0.65); M. Strelets, "Detached eddy simulation of
//! massively separated flows", AIAA 2001-0879 (2001); A. Travin, M. Shur, M. Strelets &
//! P. R. Spalart, "Physical and numerical upgrades in the detached-eddy simulation of complex
//! turbulent flows", in Advances in LES of Complex Flows (Euromech Colloquium 412, 2000),
//! Kluwer (2002) 239–254; P. R. Spalart, S. Deck, M. L. Shur, K. D. Squires, M. Kh. Strelets &
//! A. Travin, "A new version of detached-eddy simulation, resistant to ambiguous grid
//! densities", Theor. Comput. Fluid Dyn. 20 (2006) 181–195; M. L. Shur, P. R. Spalart,
//! M. Kh. Strelets & A. K. Travin, "A hybrid RANS-LES approach with delayed-DES and wall-modelled
//! LES capabilities", Int. J. Heat Fluid Flow 29 (2008) 1638–1649; P. R. Spalart, "Detached-eddy
//! simulation", Annu. Rev. Fluid Mech. 41 (2009) 181–202; M. S. Gritskevich, A. V. Garbaruk,
//! J. Schütze & F. R. Menter, "Development of DDES and IDDES formulations for the k-ω shear
//! stress transport model", Flow Turbul. Combust. 88 (2012) 431–449.

use super::les::{cell_sizes, CellSizes};
use super::{sa, FlowState, BETA_STAR, C_MU, KAPPA};
use crate::FvMesh;

/// The hybrid formulations.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Variant {
    /// The original DES (Spalart et al. 1997; Strelets 2001).
    Des,
    /// Delayed DES (Spalart et al. 2006): attached boundary layers stay RANS.
    #[default]
    Ddes,
    /// Improved delayed DES (Shur et al. 2008): DDES with wall-modelled LES.
    Iddes,
}

impl Variant {
    pub fn label(self) -> &'static str {
        match self {
            Variant::Des => "DES",
            Variant::Ddes => "DDES",
            Variant::Iddes => "IDDES",
        }
    }
}

/// The RANS model under the DES.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Base {
    Sst,
    SpalartAllmaras,
}

/// Constants of the shielding and IDDES functions of one base model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constants {
    pub c_d1: f64,
    pub c_d2: f64,
    pub c_dt1: f64,
    pub c_dt2: f64,
    pub c_l: f64,
    pub c_t: f64,
}

/// Spalart et al. (2006) and Shur et al. (2008).
pub const SA_CONSTANTS: Constants = Constants {
    c_d1: 8.0,
    c_d2: 3.0,
    c_dt1: 8.0,
    c_dt2: 3.0,
    c_l: 3.55,
    c_t: 1.63,
};
/// Gritskevich et al. (2012).
pub const SST_CONSTANTS: Constants = Constants {
    c_d1: 20.0,
    c_d2: 3.0,
    c_dt1: 20.0,
    c_dt2: 3.0,
    c_l: 5.0,
    c_t: 1.87,
};
/// C_w of the IDDES filter width.
pub const C_W: f64 = 0.15;
/// C_DES of Spalart–Allmaras (Shur et al. 1999).
pub const C_DES_SA: f64 = 0.65;
/// C_DES of SST in the k-ω (F1 = 1) and k-ε (F1 = 0) branches (Strelets 2001).
pub const C_DES_SST: [f64; 2] = [0.78, 0.61];
/// f_w at the equilibrium of the SA-DES subgrid model, for Ψ (Spalart et al. 2006).
pub const FW_STAR: f64 = 0.424;

impl Base {
    pub fn constants(self) -> Constants {
        match self {
            Base::Sst => SST_CONSTANTS,
            Base::SpalartAllmaras => SA_CONSTANTS,
        }
    }
}

/// √(U_ij U_ij) = √((S² + Ω²)/2) from S² = 2 S_ij S_ij and Ω² = 2 W_ij W_ij.
pub fn velocity_gradient_norm(s2: f64, w2: f64) -> f64 {
    (0.5 * (s2.max(0.0) + w2.max(0.0))).sqrt()
}

/// r_d of DDES (or r_dt, r_dl with ν_t or ν alone as `viscosity`): viscosity/(κ² d² √(U_ij U_ij)).
pub fn r_of(viscosity: f64, uij: f64, d: f64) -> f64 {
    viscosity / (KAPPA * KAPPA * d * d * uij.max(1e-10))
}

/// The DDES shielding function f_d = 1 − tanh((C_d1 r_d)^C_d2): 0 in attached boundary layers
/// (RANS kept), 1 away from walls (DES).
pub fn f_d(r_d: f64, c: &Constants) -> f64 {
    1.0 - (c.c_d1 * r_d).powf(c.c_d2).tanh()
}

/// The IDDES blending f̃_d and elevating function f_e (before Ψ) of a cell at wall distance
/// `d` with longest edge `h_max`.
pub fn iddes_functions(
    nu_t: f64,
    nu: f64,
    uij: f64,
    d: f64,
    h_max: f64,
    c: &Constants,
) -> (f64, f64) {
    let r_dt = r_of(nu_t, uij, d);
    let r_dl = r_of(nu, uij, d);
    let alpha = 0.25 - d / h_max;
    let f_b = (2.0 * (-9.0 * alpha * alpha).exp()).min(1.0);
    let f_dt = 1.0 - (c.c_dt1 * r_dt).powf(c.c_dt2).tanh();
    let f_tilde = (1.0 - f_dt).max(f_b);
    let f_e1 = if alpha >= 0.0 {
        2.0 * (-11.09 * alpha * alpha).exp()
    } else {
        2.0 * (-9.0 * alpha * alpha).exp()
    };
    let f_t = (c.c_t * c.c_t * r_dt).powi(3).tanh();
    let f_l = (c.c_l * c.c_l * r_dl).powi(10).tanh();
    let f_e2 = 1.0 - f_t.max(f_l);
    (f_tilde, (f_e1 - 1.0).max(0.0) * f_e2)
}

/// The IDDES subgrid length Δ = min(C_w max(d, h_max), h_max).
pub fn iddes_delta(d: f64, h_max: f64) -> f64 {
    (C_W * d.max(h_max)).min(h_max)
}

/// The low-Reynolds-number correction Ψ of SA-DES (Spalart et al. 2006) at χ = ν̃/ν.
pub fn sa_psi(chi: f64) -> f64 {
    let fv1 = sa::fv1(chi);
    if fv1 <= 1e-10 {
        return 10.0;
    }
    let p2 = (1.0 - sa::CB1 * sa::fv2(chi) / (sa::CW1 * KAPPA * KAPPA * FW_STAR)) / fv1;
    p2.clamp(0.0, 100.0).sqrt()
}

/// The upwind weight σ of the hybrid convection scheme (Travin et al. 2000; Strelets 2001) in a
/// cell with eddy viscosity `nu_t`, strain and vorticity magnitudes `s` and `w`, the LES length
/// `c_des_delta` = C_DES Δ_max and the convective time `tau`.
pub fn hybrid_blend(nu: f64, nu_t: f64, s: f64, w: f64, c_des_delta: f64, tau: f64) -> f64 {
    const CH1: f64 = 3.0;
    const CH2: f64 = 1.0;
    const CH3: f64 = 2.0;
    const SIGMA_MAX: f64 = 1.0;
    let sw = 0.5 * (s * s + w * w);
    let k = sw.sqrt().max(0.1 / tau.max(1e-300));
    let l_turb = ((nu + nu_t.max(0.0)) / (C_MU.powf(1.5) * k)).sqrt();
    let b = CH3 * w * w.max(s) / sw.max(1e-20);
    let g = b.powi(4).tanh();
    let lg = l_turb * g;
    if lg <= 1e-300 {
        return SIGMA_MAX;
    }
    let a = CH2 * (c_des_delta / lg - 0.5).max(0.0);
    SIGMA_MAX * a.powf(CH1).tanh()
}

/// The DES state of a base model: the cell sizes and what the last update found.
#[derive(Clone, Debug)]
pub struct Des {
    pub variant: Variant,
    pub base: Base,
    pub sizes: CellSizes,
    /// The DDES shielding f_d, or IDDES' f̃_d turned round (1 − f̃_d), in every cell: 0 where the
    /// RANS model is kept (attached boundary layers), 1 where the LES branch may act. 1 for DES.
    pub shielding: Vec<f64>,
    /// 1 in cells where the LES length scale is in force (l < l_RANS), else 0.
    pub les_region: Vec<f64>,
    /// Upwind weight σ of the hybrid convection of momentum in every cell.
    pub blend: Vec<f64>,
    /// Convective time scale τ of the flow for the blending function, s.
    pub time_scale: f64,
}

impl Des {
    pub fn new(m: &FvMesh, variant: Variant, base: Base) -> Des {
        let n = m.n_cells();
        Des {
            variant,
            base,
            sizes: cell_sizes(m),
            shielding: vec![1.0; n],
            les_region: vec![0.0; n],
            blend: vec![1.0; n],
            time_scale: 1.0,
        }
    }

    /// The hybrid length in a cell: `l_rans`, the LES length `c_des` × the variant's Δ (`psi`
    /// multiplies it, SA's Ψ, 1 for SST). Also records the shielding and the LES region.
    #[allow(clippy::too_many_arguments)]
    fn length(
        &mut self,
        c: usize,
        l_rans: f64,
        c_des: f64,
        psi: f64,
        nu_t: f64,
        nu: f64,
        uij: f64,
        d: f64,
    ) -> f64 {
        let k = self.base.constants();
        let h = self.sizes.h_max[c];
        let (l, shield) = match self.variant {
            Variant::Des => (l_rans.min(psi * c_des * h), 1.0),
            Variant::Ddes => {
                let fd = f_d(r_of(nu_t + nu, uij, d), &k);
                (l_rans - fd * (l_rans - psi * c_des * h).max(0.0), fd)
            }
            Variant::Iddes => {
                let (ft, fe) = iddes_functions(nu_t, nu, uij, d, h, &k);
                let l_les = psi * c_des * iddes_delta(d, h);
                (
                    ft * (1.0 + psi * fe) * l_rans + (1.0 - ft) * l_les,
                    1.0 - ft,
                )
            }
        };
        self.shielding[c] = shield;
        self.les_region[c] = if l < 0.999 * l_rans { 1.0 } else { 0.0 };
        l.max(1e-300)
    }

    /// SST-DES: the factor l_RANS/l on the destruction β* k ω of the k equation in every cell
    /// (1 where the model stays RANS). `f1` is SST's blending function, `s2` and `w2` the
    /// squared strain and vorticity magnitudes, `nut` the eddy viscosity of the last update.
    #[allow(clippy::too_many_arguments)]
    pub fn sst(
        &mut self,
        flow: &FlowState,
        k: &[f64],
        omega: &[f64],
        nut: &[f64],
        f1: &[f64],
        s2: &[f64],
        w2: &[f64],
    ) -> Vec<f64> {
        let n = flow.m.n_cells();
        let mut factor = vec![1.0; n];
        for c in 0..n {
            let l_rans = k[c].max(0.0).sqrt() / (BETA_STAR * omega[c].max(1e-300));
            let c_des = f1[c] * C_DES_SST[0] + (1.0 - f1[c]) * C_DES_SST[1];
            let uij = velocity_gradient_norm(s2[c], w2[c]);
            let l = self.length(c, l_rans, c_des, 1.0, nut[c], flow.nu_at(c), uij, flow.y[c]);
            factor[c] = if l_rans > 0.0 { l_rans / l } else { 1.0 };
            self.blend[c] = hybrid_blend(
                flow.nu_at(c),
                nut[c],
                s2[c].max(0.0).sqrt(),
                w2[c].max(0.0).sqrt(),
                c_des * self.sizes.h_max[c],
                self.time_scale,
            );
        }
        factor
    }

    /// SA-DES: the distance d̃ that replaces the wall distance in the ν̃ equation, in every cell.
    pub fn sa(
        &mut self,
        flow: &FlowState,
        nu_tilde: &[f64],
        nut: &[f64],
        s2: &[f64],
        w2: &[f64],
    ) -> Vec<f64> {
        let n = flow.m.n_cells();
        let mut d = vec![0.0; n];
        for c in 0..n {
            let psi = sa_psi(nu_tilde[c].max(0.0) / flow.nu_at(c));
            let uij = velocity_gradient_norm(s2[c], w2[c]);
            d[c] = self.length(c, flow.y[c], C_DES_SA, psi, nut[c], flow.nu_at(c), uij, flow.y[c]);
            self.blend[c] = hybrid_blend(
                flow.nu_at(c),
                nut[c],
                s2[c].max(0.0).sqrt(),
                w2[c].max(0.0).sqrt(),
                C_DES_SA * self.sizes.h_max[c],
                self.time_scale,
            );
        }
        d
    }

    /// What the next iteration goes on from, for [`super::RansModel::state`]: the momentum's convection takes the blend
    /// of the last update.
    pub fn state(&self) -> Vec<(&'static str, &[f64])> {
        vec![("des_blend", &self.blend), ("des_shielding", &self.shielding), ("des_les_region", &self.les_region)]
    }

    /// The values of [`Des::state`], for a restart to restore.
    pub fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        vec![("des_blend", &mut self.blend), ("des_shielding", &mut self.shielding), ("des_les_region", &mut self.les_region)]
    }

    /// Fields for scenes: the shielding (not for plain DES), the LES region and the blending.
    pub fn output_fields(&self) -> Vec<(&'static str, &'static str, std::borrow::Cow<'_, [f64]>)> {
        use std::borrow::Cow::Borrowed;
        let mut v = vec![];
        if self.variant != Variant::Des {
            v.push(("DES shielding function", "", Borrowed(&self.shielding[..])));
        }
        v.push(("DES LES region", "", Borrowed(&self.les_region[..])));
        v.push(("Hybrid convection blending", "", Borrowed(&self.blend[..])));
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The log layer of an attached boundary layer: ν_t = κ u_τ y and dU/dy = u_τ/(κ y), so
    /// r_d = (ν_t + ν)/(κ² y² dU/dy) = 1 + ν/(κ u_τ y) ≥ 1: DDES keeps it RANS (f_d ≈ 0). Above
    /// the layer, where ν_t and the gradient fall away, r_d → 0 and f_d → 1.
    #[test]
    fn ddes_shields_an_attached_boundary_layer() {
        let (nu, u_tau) = (1.5e-5, 0.5);
        for base in [Base::Sst, Base::SpalartAllmaras] {
            let k = base.constants();
            for y_plus in [5.0, 30.0, 100.0, 1000.0] {
                let y = y_plus * nu / u_tau;
                let nu_t = KAPPA * u_tau * y;
                let dudy = u_tau / (KAPPA * y);
                // pure shear: S = Ω = dU/dy, √(U_ij U_ij) = dU/dy
                let uij = velocity_gradient_norm(dudy * dudy, dudy * dudy);
                assert!((uij - dudy).abs() < 1e-12 * dudy);
                let fd = f_d(r_of(nu_t + nu, uij, y), &k);
                assert!(fd < 1e-6, "{base:?} y+ {y_plus}: f_d = {fd}");
            }
            // the outer flow: little eddy viscosity and gradient far from the wall
            let fd = f_d(r_of(1e-5 + 1.5e-5, 2.0, 0.5), &k);
            assert!(fd > 0.999, "{base:?}: f_d = {fd}");
        }
    }

    #[test]
    fn iddes_is_rans_in_an_attached_layer_and_les_away_from_walls() {
        let k = SST_CONSTANTS;
        let (nu, u_tau) = (1.5e-5, 0.5);
        // log layer at y+ = 100 on a cell much longer than the distance to the wall
        let y = 100.0 * nu / u_tau;
        let dudy = u_tau / (KAPPA * y);
        let (ft, _) = iddes_functions(KAPPA * u_tau * y, nu, dudy, y, 50.0 * y, &k);
        assert!(ft > 0.999, "f̃_d {ft}");
        // a wake far from walls on a fine mesh: LES
        let (ft, fe) = iddes_functions(1e-5, nu, 50.0, 1.0, 0.01, &k);
        assert!(ft < 1e-3, "f̃_d {ft}");
        assert!(fe.abs() < 1e-9, "f_e {fe}");
        assert!((iddes_delta(1.0, 0.01) - 0.01).abs() < 1e-15);
        assert!((iddes_delta(1e-3, 0.1) - 0.015).abs() < 1e-15);
    }

    #[test]
    fn sa_psi_is_one_in_fully_turbulent_flow() {
        assert!((sa_psi(1e6) - 1.0).abs() < 1e-3, "{}", sa_psi(1e6));
        assert!(sa_psi(1.0) > 1.0 && sa_psi(1.0) <= 10.0);
        assert_eq!(sa_psi(0.0), 10.0);
    }

    #[test]
    fn hybrid_blend_is_upwind_in_irrotational_flow_and_central_in_resolved_eddies() {
        let nu = 1e-5;
        // irrotational strain: Ω = 0, g = 0
        assert!((hybrid_blend(nu, 0.0, 10.0, 0.0, 0.01, 1.0) - 1.0).abs() < 1e-12);
        // a resolved eddy: a subgrid viscosity of (0.1 Δ)² Ω, vorticity-dominated
        let (delta, w) = (0.01, 100.0);
        let nu_t = (0.1 * delta) * (0.1 * delta) * w;
        let s = hybrid_blend(nu, nu_t, 0.5 * w, w, 0.65 * delta, 1.0);
        assert!(s < 0.2, "σ {s}");
        // a RANS boundary layer on a long cell: ν_t = κ u_τ y, shear dU/dy = u_τ/(κ y), Δ = 100 y
        let (u_tau, y) = (0.5, 1e-3);
        let dudy = u_tau / (KAPPA * y);
        let s = hybrid_blend(nu, KAPPA * u_tau * y, dudy, dudy, 0.65 * 100.0 * y, 1.0);
        assert!(s > 0.99, "σ {s}");
    }
}
