// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rough walls for the RANS models: the law of the wall of a rough surface and what the models
//! hold next to it.
//!
//! # The law
//!
//! Roughness takes the roughness function ΔB(k_s⁺) off the logarithmic layer
//! (u⁺ = ln(y⁺)/κ + B − ΔB; [`fluidcraft_case::roughness`] has the functions). FluidCraft writes
//! that as the smooth law U of the model ([`super::WallLaw`]: Spalding's, or the model's own) of
//! a wall moved down by a virtual origin y₀:
//!
//! ```text
//! u⁺ = U(y⁺ + y₀⁺) − U(y₀⁺),   U(y₀⁺) = ΔB(k_s⁺)
//! ```
//!
//! * In the log layer (y⁺ ≫ y₀⁺) this is exactly ln(y⁺)/κ + B − ΔB.
//! * ΔB = 0 gives y₀ = 0: the smooth law, bit for bit.
//! * Fully rough, y₀ → k_s e^{−8.5κ} ≈ 0.031 k_s, the virtual wall distance of the rough-wall
//!   extensions of Spalart–Allmaras (Aupoix & Spalart 2003, d + 0.03 k_s) and of k-ω models
//!   (Knopp, Eisfeld & Calvo 2009, d₀ = 0.03 k_s).
//! * A roughness length z₀ (the ground under a wind) is fully rough, ΔB = B + ln(z₀⁺)/κ: the log
//!   layer is Richards & Hoxey's (1993) ln(y/z₀)/κ, and where z₀⁺ is large (above about 100:
//!   wind over land) y₀ = z₀, so the velocity (u_τ/κ) ln((y + z₀)/z₀), and with it k and ω or
//!   ε, are those of their profile at every height and the first cell may lie below the
//!   roughness elements (Blocken, Stathopoulos & Carmeliet 2007 ask y_P > k_s of sand-grain
//!   wall functions).
//! * ΔB is that of the smooth law's own log-layer intercept ([`WallLaw::intercept`]), so the
//!   fully rough layer is ln(y/k_s)/κ + 8.5 with Spalding's law and Spalart–Allmaras' alike.
//! * The law has no slip and a finite eddy viscosity at the wall, ν_t⁺ = 1/U′(y₀⁺) − 1, as the
//!   Boeing extension of Spalart–Allmaras and Knopp's k-ω condition give a rough wall.
//!
//! u_τ comes from u_P/u_τ = U(d u_τ/ν + y₀⁺) − U(y₀⁺), with y₀⁺ itself a function of u_τ
//! through k_s⁺ (Illinois' regula falsi on ln u_τ, bracketed from below by the smooth u_τ: the
//! smooth laws are concave, so a rough wall never has less friction).
//!
//! # What the models hold
//!
//! A rough face always takes its rough law, whatever the wall treatment: the wall shear
//! through ν_w = u_τ² d/u_P ([`super::WallState`]), and in the wall cell the values of a smooth
//! wall at the distance d + y₀:
//!
//! * k-ω SST and Wilcox's k-ω: ω and the log-layer production at d + y₀, the wall-law weight at
//!   (d + y₀) u_τ/ν; a low-y+ mesh takes the all-y+ form on rough faces. This is the
//!   virtual-origin idea of Knopp et al. (2009), with d₀ = y₀ from the roughness function
//!   instead of their fit; Wilcox's (2006) surface condition ω_w = u_τ² S_R/ν needs y+ < 1 at
//!   the wall and a mesh that resolves the layer below k_s, which wall functions do not have.
//! * Spalart–Allmaras: the wall cell holds ν̃ = κ u_τ (d + y₀), the wall face ν̃ = κ u_τ y₀ (the
//!   Robin condition of the Boeing extension), and the wall distance of the source terms
//!   becomes d + y₀ of the nearest wall (Aupoix & Spalart's d_new), so the log layer balances
//!   above the wall cell. The extension's χ shift is not needed: y₀ already carries ΔB.
//! * Realizable k-ε (two-layer and wall functions): the wall-law production and ε at d + y₀,
//!   and the two-layer length scales and Re_y with the wall distance d + y₀ of the nearest wall.
//!
//! Heat follows through u_τ: Kader's thermal law at the rough wall's y⁺, with the larger u_τ
//! of the rough wall; its thermal sublayer stays that of a smooth wall (no roughness Stanton
//! number correlation; rough walls raise heat transfer less than friction, Dipprey & Sabersky
//! 1963).
//!
//! # Literature
//!
//! * B. Aupoix & P. R. Spalart, "Extensions of the Spalart–Allmaras turbulence model to account
//!   for wall roughness", Int. J. Heat Fluid Flow 24 (2003) 454–462.
//! * T. Knopp, B. Eisfeld & J. B. Calvo, "A new extension for k-ω turbulence models to account
//!   for wall roughness", Int. J. Heat Fluid Flow 30 (2009) 54–65.
//! * D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries (2006), §4.7.
//! * T. Cebeci & P. Bradshaw, *Momentum Transfer in Boundary Layers*, Hemisphere (1977).
//! * P. J. Richards & R. P. Hoxey, J. Wind Eng. Ind. Aerodyn. 46–47 (1993) 145–153.
//! * B. Blocken, T. Stathopoulos & J. Carmeliet, "CFD simulation of the atmospheric boundary
//!   layer: wall function problems", Atmos. Environ. 41 (2007) 238–252.
//! * D. F. Dipprey & R. H. Sabersky, "Heat and momentum transfer in smooth and rough tubes at
//!   various Prandtl numbers", Int. J. Heat Mass Transfer 6 (1963) 329–353.

use super::wall::{WallFace, WallState};
use super::{Model, WallLaw, WallTreatment};
use crate::FvMesh;
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{Boundary, BoundaryKind};

/// What the rough law gives on one wall face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RoughFace {
    /// Friction velocity, m/s.
    pub u_tau: f64,
    /// Virtual origin y₀, m.
    pub y0: f64,
    /// U(y₀⁺), the velocity the roughness takes off the log layer in wall units (ΔB).
    pub du0: f64,
}

/// The virtual origin y₀⁺ = U⁻¹(ΔB) of roughness `r` at friction velocity `u_tau`, and ΔB =
/// U(y₀⁺), with the roughness function for the intercept of `law`'s log layer.
pub fn origin_plus(law: &dyn WallLaw, r: &WallRoughness, u_tau: f64, nu: f64) -> (f64, f64) {
    let db = r.delta_b_for(r.sand_grain_height() * u_tau / nu, law.intercept());
    (law.y_plus(db), db)
}

/// u⁺ at `y_plus` of the rough law of `r` at friction velocity `u_tau`.
pub fn u_plus(law: &dyn WallLaw, r: &WallRoughness, y_plus: f64, u_tau: f64, nu: f64) -> f64 {
    let (y0, du0) = origin_plus(law, r, u_tau, nu);
    law.u_plus(y_plus + y0) - du0
}

/// The rough law on a face whose cell centre, at distance `d` (m) from the wall, moves at `u`
/// (m/s) along it: the u_τ with u/u_τ = U(d u_τ/ν + y₀⁺) − U(y₀⁺), and y₀ and U(y₀⁺) there.
pub fn friction_velocity(
    law: &dyn WallLaw,
    r: &WallRoughness,
    u: f64,
    d: f64,
    nu: f64,
) -> RoughFace {
    let at = |u_tau: f64| {
        let (y0p, du0) = origin_plus(law, r, u_tau, nu);
        let y0 = match *r {
            _ if u_tau > 0.0 => y0p * nu / u_tau,
            WallRoughness::RoughnessLength { length } => length,
            _ => 0.0,
        };
        RoughFace { u_tau, y0, du0 }
    };
    if !(u > 0.0 && u.is_finite() && d > 0.0) {
        return at(0.0);
    }
    // the residual u_τ u⁺ − u, as a function of ln u_τ
    let g = |s: f64| {
        let ut = s.exp();
        ut * u_plus(law, r, d * ut / nu, ut, nu) - u
    };
    // The smooth u_τ is a lower bound: the smooth laws are concave with U(0) = 0, so
    // U(y⁺ + y₀⁺) − U(y₀⁺) ≤ U(y⁺) and a rough wall has at least the smooth friction.
    let smooth = law.friction_velocity(u, d, nu);
    if !(smooth > 0.0 && smooth.is_finite()) {
        return at(smooth.max(0.0));
    }
    // hydraulically smooth at the smooth u_τ (ΔB = 0 there): that u_τ is the root, and the
    // face is the smooth wall's, bit for bit
    if origin_plus(law, r, smooth, nu).1 <= 0.0 {
        return RoughFace {
            u_tau: smooth,
            y0: 0.0,
            du0: 0.0,
        };
    }
    let (mut a, mut b) = (smooth.ln(), smooth.ln() + std::f64::consts::LN_2);
    let (mut fa, mut fb) = (g(a), g(b));
    if fa >= 0.0 {
        return at(smooth);
    }
    let mut grow = 0;
    while fb < 0.0 && grow < 200 {
        a = b;
        fa = fb;
        b += std::f64::consts::LN_2;
        fb = g(b);
        grow += 1;
    }
    if fb < 0.0 {
        return at(b.exp());
    }
    // Illinois' regula falsi between a (below the root) and b (above it)
    for _ in 0..100 {
        let c = b - fb * (b - a) / (fb - fa);
        let fc = g(c);
        if (fc > 0.0) != (fb > 0.0) {
            a = b;
            fa = fb;
        } else {
            fa *= 0.5;
        }
        b = c;
        fb = fc;
        if fc == 0.0 || (b - a).abs() <= 1e-14 * b.abs().max(1.0) || fc.abs() <= 1e-15 * u {
            break;
        }
    }
    at(b.exp())
}

/// For each cell its nearest wall face (an index into `faces`; u32::MAX where no wall is
/// reached): the wall cells take their own face (the closest of those that govern the cell,
/// [`WallFace::governs`]), and every other cell, in order of its wall distance `y`, the nearest
/// face of its neighbour that lies closest to a wall. This follows the wall distance down to the
/// wall; on a rough wall it gives each cell the virtual origin of the wall it belongs to.
pub fn nearest_wall_faces(m: &FvMesh, y: &[f64], faces: &[WallFace]) -> Vec<u32> {
    let n = m.n_cells();
    let mut near = vec![u32::MAX; n];
    let mut best = vec![f64::INFINITY; n];
    for (i, w) in faces.iter().enumerate() {
        if w.governs(y) && w.d < best[w.cell] {
            best[w.cell] = w.d;
            near[w.cell] = i as u32;
        }
    }
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let mut start = vec![0usize; n + 1];
    for f in 0..ni {
        start[own[f] + 1] += 1;
        start[nb[f] + 1] += 1;
    }
    for c in 0..n {
        start[c + 1] += start[c];
    }
    let mut fill = start.clone();
    let mut adj = vec![0usize; start[n]];
    for f in 0..ni {
        let (a, b) = (own[f], nb[f]);
        adj[fill[a]] = b;
        fill[a] += 1;
        adj[fill[b]] = a;
        fill[b] += 1;
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| y[*a].total_cmp(&y[*b]));
    loop {
        let (mut missing, mut progress) = (false, false);
        for &c in &order {
            if near[c] != u32::MAX {
                continue;
            }
            let pick = adj[start[c]..start[c + 1]]
                .iter()
                .copied()
                .filter(|&o| near[o] != u32::MAX)
                .min_by(|a, b| y[*a].total_cmp(&y[*b]));
            match pick {
                Some(o) => {
                    near[c] = near[o];
                    progress = true;
                }
                None => missing = true,
            }
        }
        if !missing || !progress {
            break;
        }
    }
    near
}

impl WallState {
    /// Make the faces of the wall patches in `rough` (patch index, roughness) rough; the other
    /// wall faces stay smooth. `y` is the cells' wall distance, which gives each cell its
    /// nearest wall. A new call replaces the roughness; an empty list makes every wall smooth.
    pub fn set_roughness(&mut self, m: &FvMesh, y: &[f64], rough: &[(usize, WallRoughness)]) {
        let ni = m.n_internal();
        let nf = self.faces.len();
        let mut per_face: Vec<Option<WallRoughness>> = vec![None; nf];
        for &(p, r) in rough {
            if let Some(patch) = m.mesh.patches().get(p) {
                for f in patch.faces() {
                    if let Some(i) = self.position(f - ni) {
                        per_face[i] = Some(r);
                    }
                }
            }
        }
        self.rough_patches = rough.to_vec();
        if per_face.iter().all(Option::is_none) {
            self.rough_patches.clear();
            self.roughness.clear();
            self.y0.clear();
            self.du0.clear();
            self.nearest.clear();
            self.cell_y0.clear();
            return;
        }
        // until the first update: the fully rough origin, z₀ itself for a roughness length
        self.y0 = per_face
            .iter()
            .map(|r| r.map_or(0.0, |r| r.length()))
            .collect();
        self.du0 = vec![0.0; nf];
        self.roughness = per_face;
        self.nearest = nearest_wall_faces(m, y, &self.faces);
        self.cell_y0 = self
            .nearest
            .iter()
            .map(|&f| self.y0.get(f as usize).copied().unwrap_or(0.0))
            .collect();
    }

    /// The roughness of the wall patches, by patch index (to build the state again on a new
    /// mesh).
    pub fn roughness_by_patch(&self) -> Vec<(usize, WallRoughness)> {
        self.rough_patches.clone()
    }

    /// Whether any wall face is rough.
    pub fn has_roughness(&self) -> bool {
        !self.roughness.is_empty()
    }

    /// Whether wall face `i` is rough.
    pub fn is_rough(&self, i: usize) -> bool {
        matches!(self.roughness.get(i), Some(Some(_)))
    }

    /// The virtual origin y₀ of wall face `i`, m (0 on a smooth face).
    pub fn origin(&self, i: usize) -> f64 {
        self.y0.get(i).copied().unwrap_or(0.0)
    }

    /// The virtual origin of the nearest wall of cell `c`, m (0 near smooth walls): the models
    /// add it to the wall distance.
    pub fn cell_origin(&self, c: usize) -> f64 {
        self.cell_y0.get(c).copied().unwrap_or(0.0)
    }

    /// The treatment wall face `i` takes: a rough face takes the wall law even on a low-y+
    /// mesh, as the all-y+ treatment.
    pub fn treatment_at(&self, i: usize) -> WallTreatment {
        if self.treatment == WallTreatment::LowYPlus && self.is_rough(i) {
            WallTreatment::AllYPlus
        } else {
            self.treatment
        }
    }

    /// The wall distance of face `i`'s cell centre measured from the virtual origin, d + y₀
    /// (m), and its y⁺: the smooth law's arguments there. d and the stored y⁺ on smooth faces.
    pub fn effective(&self, i: usize, nu: f64) -> (f64, f64) {
        let d = self.faces[i].d;
        // the wall face's own molecular viscosity where it varies, else the reference
        let nu = self.nu_mol_at(i, nu);
        if self.is_rough(i) {
            let de = d + self.origin(i);
            (de, de * self.u_tau[i] / nu)
        } else {
            (d, self.y_plus[i])
        }
    }

    /// The cell's speed along the wall in the smooth law measured from the virtual origin,
    /// u_P + u_τ U(y₀⁺) (m/s): u_P on smooth faces.
    pub fn shifted_speed(&self, i: usize) -> f64 {
        if self.is_rough(i) {
            self.u_t[i] + self.u_tau[i] * self.du0.get(i).copied().unwrap_or(0.0)
        } else {
            self.u_t[i]
        }
    }

    /// The roughness Reynolds number k_s⁺ = k_s u_τ/ν of wall face `i` (None on a smooth face).
    pub fn roughness_reynolds(&self, i: usize, nu: f64) -> Option<f64> {
        let r = self.roughness.get(i).copied().flatten()?;
        let nu = self.nu_mol_at(i, nu);
        Some(r.sand_grain_height() * self.u_tau[i] / nu)
    }

    /// k_s⁺ on every boundary face (indexed by face minus the internal faces): the value on
    /// rough faces, 0 on smooth walls, NaN elsewhere. None while every wall is smooth.
    pub fn roughness_reynolds_faces(&self, m: &FvMesh, nu: f64) -> Option<Vec<f64>> {
        if !self.has_roughness() {
            return None;
        }
        let ni = m.n_internal();
        let mut v = vec![f64::NAN; m.mesh.n_faces() - ni];
        for (i, w) in self.faces.iter().enumerate() {
            v[w.face - ni] = self.roughness_reynolds(i, nu).unwrap_or(0.0);
        }
        Some(v)
    }

    /// The smallest and largest k_s⁺ over the rough faces.
    pub fn roughness_reynolds_range(&self, nu: f64) -> Option<(f64, f64)> {
        let mut r: Option<(f64, f64)> = None;
        for i in 0..self.faces.len() {
            if let Some(k) = self.roughness_reynolds(i, nu) {
                r = Some(r.map_or((k, k), |(lo, hi)| (lo.min(k), hi.max(k))));
            }
        }
        r
    }
}

/// Give the walls of `flow` the roughness of their case boundaries: `patches` pairs each mesh
/// patch name with its boundary. Smooth walls keep the smooth law; LES has no rough wall model
/// (the case check says so) and keeps it too.
pub fn attach(flow: &mut crate::simple::Simple, patches: &[(String, Boundary)]) {
    let Some(t) = flow.turbulence.as_mut() else {
        return;
    };
    if matches!(t.model.model(), Model::Les(_)) {
        return;
    }
    let rough: Vec<(usize, WallRoughness)> = flow
        .m
        .mesh
        .patches()
        .iter()
        .enumerate()
        .filter_map(|(k, p)| {
            let (_, b) = patches.iter().find(|(n, _)| *n == p.name)?;
            let r = b.roughness?;
            let wall =
                matches!(b.kind, BoundaryKind::Wall { slip: false }) && t.wall.patches.contains(&k);
            (wall && r.problem().is_none()).then_some((k, r))
        })
        .collect();
    if !rough.is_empty() {
        t.wall.set_roughness(&flow.m, &t.y, &rough);
    }
}

#[cfg(test)]
mod tests {
    use super::super::sa::SaWallLaw;
    use super::super::wall::B;
    use super::super::{Spalding, KAPPA};
    use super::*;

    #[test]
    fn the_inverse_laws() {
        for up in [0.01, 1.0, 5.0, 11.0, 15.0, 25.0, 40.0] {
            let yp = Spalding.y_plus(up);
            assert!(
                (Spalding.u_plus(yp) / up - 1.0).abs() < 1e-10,
                "Spalding u+ {up}"
            );
            let sa = SaWallLaw::new();
            let yp = sa.y_plus(up);
            assert!(
                (sa.u_plus(yp) / up - 1.0).abs() < 1e-10,
                "SA u+ {up}: y+ {yp}"
            );
        }
        assert_eq!(Spalding.y_plus(0.0), 0.0);
    }

    #[test]
    fn the_rough_law_is_the_shifted_log_law() {
        let nu = 1e-6;
        let law = Spalding;
        // fully rough sand: u+ = ln(y/k_s)/κ + 8.5 in the log layer, whatever u_τ
        let r = WallRoughness::sand_grain(1e-3);
        for u_tau in [0.1, 0.5, 2.0] {
            let ks_plus = 1e-3 * u_tau / nu;
            assert!(ks_plus > 90.0);
            for y in [0.05, 0.2] {
                let up = u_plus(&law, &r, y * u_tau / nu, u_tau, nu);
                let fully = (y / 1e-3f64).ln() / KAPPA + 8.5;
                assert!(
                    (up - fully).abs() < 0.02,
                    "u_τ {u_tau}, y {y}: {up} vs {fully}"
                );
            }
            // the virtual origin tends to e^{−8.5κ} k_s
            let (y0p, _) = origin_plus(&law, &r, u_tau, nu);
            let y0 = y0p * nu / u_tau;
            assert!(y0 > 0.0307e-3 && y0 < 0.1e-3, "{y0}");
        }
        // a roughness length gives Richards & Hoxey's profile ln((y + z₀)/z₀)/κ at every height
        let z0 = 0.03;
        let g = WallRoughness::roughness_length(z0);
        for law in [&Spalding as &dyn WallLaw, &SaWallLaw::new()] {
            for y in [0.001, 0.03, 1.0, 50.0] {
                let u_tau = 0.4;
                let up = u_plus(law, &g, y * u_tau / 1.5e-5, u_tau, 1.5e-5);
                let rh = ((y + z0) / z0).ln() / KAPPA;
                assert!((up - rh).abs() < 0.01, "y {y}: {up} vs {rh}");
            }
        }
        // and its log layer for a nearly smooth sea, z₀⁺ = 4
        let sea = WallRoughness::roughness_length(2e-4);
        let (u_tau, nu, y) = (0.3, 1.5e-5, 10.0);
        let up = u_plus(&law, &sea, y * u_tau / nu, u_tau, nu);
        assert!((up - (y / 2e-4f64).ln() / KAPPA).abs() < 0.01, "{up}");
        // hydraulically smooth sand: the smooth law exactly
        let tiny = WallRoughness::sand_grain(1e-7);
        let up = u_plus(&law, &tiny, 300.0, 0.02, nu);
        assert_eq!(up, law.u_plus(300.0));
    }

    #[test]
    fn friction_velocity_solves_the_rough_law() {
        let nu = 1.5e-5;
        for law in [&Spalding as &dyn WallLaw, &SaWallLaw::new()] {
            for r in [
                WallRoughness::sand_grain(1e-4),
                WallRoughness::sand_grain(5e-3),
                WallRoughness::Colebrook {
                    height: 1e-3,
                    constant: None,
                },
                WallRoughness::roughness_length(0.1),
            ] {
                for (u, d) in [(1.0, 1e-3), (10.0, 0.01), (30.0, 1.0), (0.01, 1e-4)] {
                    let s = friction_velocity(law, &r, u, d, nu);
                    let up = u_plus(law, &r, d * s.u_tau / nu, s.u_tau, nu);
                    assert!(
                        (s.u_tau * up / u - 1.0).abs() < 1e-9,
                        "{r:?} u {u} d {d}: {s:?}"
                    );
                    // never less friction than the smooth wall
                    assert!(s.u_tau >= law.friction_velocity(u, d, nu) * (1.0 - 1e-12));
                    // U(y₀⁺) is the shift of the log layer
                    let y0p = s.y0 * s.u_tau / nu;
                    assert!(
                        (law.u_plus(y0p) - s.du0).abs() < 1e-8 * (1.0 + s.du0),
                        "{r:?}: {s:?}"
                    );
                }
            }
        }
        // no flow: no friction, the origin of the roughness length
        let s = friction_velocity(
            &Spalding,
            &WallRoughness::roughness_length(0.1),
            0.0,
            1.0,
            nu,
        );
        assert_eq!((s.u_tau, s.y0), (0.0, 0.1));
        // the fully rough wall: u_τ = κ u / ln((d + z₀)/z₀), y₀ = z₀
        let s = friction_velocity(
            &Spalding,
            &WallRoughness::roughness_length(0.1),
            10.0,
            5.0,
            nu,
        );
        let exact = KAPPA * 10.0 / (5.1f64 / 0.1).ln();
        assert!(
            (s.u_tau / exact - 1.0).abs() < 1e-3,
            "{} vs {exact}",
            s.u_tau
        );
        assert!((s.y0 / 0.1 - 1.0).abs() < 1e-2, "{}", s.y0);
        // the laws' intercepts: Spalding's B, and Spalart–Allmaras' 5.03
        assert_eq!(Spalding.intercept(), B);
        assert!(
            (SaWallLaw::new().intercept() - 5.03).abs() < 0.01,
            "{}",
            SaWallLaw::new().intercept()
        );
    }
}
