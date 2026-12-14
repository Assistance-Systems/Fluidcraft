// SPDX-License-Identifier: AGPL-3.0-or-later
//! The parts of the frozen rotor ([`crate::vof::rotation`]) that need the free-surface solver's
//! own discretisation: the centrifugal force as a face flux balanced like gravity, and the loads
//! on the rotors' walls in each fluid.

use super::{height_axis, TwoPhase};
use crate::field::Bc;
use crate::grad;
use crate::vof::rotation::VofRotorLoad;
use crate::{par, V3};
use fluidcraft_mesh::geom::{cross, dot, norm};

impl TwoPhase {
    /// The centrifugal force ρ ∇φ of the frozen-rotor frames, φ = ½ Ω² r⊥², as face fluxes added
    /// to the gravity flux `phig` (coefficient `r_auf`), with the pressure's own face difference:
    ///
    /// * on faces inside a frame, away from the free surface (and everywhere in the mixture form
    ///   of gravity), each side's density over its half of the face difference,
    ///   ρ_P (φ_f − φ_P) + ρ_N (φ_N − φ_f), as the mixture form takes gravity;
    /// * on faces inside a frame next to the free surface, with the level-surface form of gravity
    ///   ([`super::Settings::level_gravity`]), the difference of the cells' hydrostatic potentials
    ///   for a surface on which g·x + φ is constant (a paraboloid about a vertical axis): the
    ///   level form with the effective height η = h − φ/g in place of the height h, the local
    ///   level of a cut cell taken where its plane level lies on the cell's vertical
    ///   ([`TwoPhase::cut_level`]). Such a face's whole flux (gravity and centrifugal force) is
    ///   replaced by it. On a surface at rest in the frame every face uses the same level, so the
    ///   face terms are differences of one cell potential and the pressure holds them exactly;
    /// * on the faces of a frame's surface, only the frame's half; on open boundaries (fixed
    ///   pressure) of its cells, the half from the cell centre to the face.
    pub(super) fn add_frame_gravity(&self, r_auf: &[f64], phig: &mut [f64]) {
        let Some(rot) = self.rotation.as_ref().filter(|r| r.has_frames()) else { return };
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, cc, fc) = (m.mesh.face_areas(), m.mesh.cell_centres(), m.mesh.face_centres());
        let (n, ni) = (m.n_cells(), m.n_internal());
        let ph = self.settings.phases;
        let gm = norm(self.settings.gravity);
        let up = height_axis(self.settings.gravity);
        let level_form = self.level_gravity();
        let a = &self.alpha.cells;
        let cut = |c: usize| a[c] > 1e-10 && a[c] < 1.0 - 1e-10;
        let phi: Vec<f64> = par::map(n, |c| rot.frame_of(c).map_or(0.0, |k| rot.potential(k, cc[c])));
        // the effective level η of the surface through each cut cell of a frame (each cell on its
        // own, all in parallel)
        let level: Vec<f64> = par::map(n, |c| match rot.frame_of(c) {
            Some(k) if level_form && cut(c) => {
                let lh = self.cut_level(c);
                let hc = dot(cc[c], up);
                let at = [0, 1, 2].map(|i| cc[c][i] + (lh - hc) * up[i]);
                lh - rot.potential(k, at) / gm
            }
            _ => f64::NAN,
        });
        // every face sets only its own flux, so the faces go in parallel
        par::update(phig, |f, x| {
            if f >= ni {
                // open boundaries (fixed pressure) of a frame's cells: the half from the cell
                // centre to the face
                let c = own[f];
                let Some(k) = rot.frame_of(c) else { return x };
                if *self.p_rgh.bc_of(m, f) != Bc::Fixed {
                    return x;
                }
                let s = sf[f];
                let coef = dot(s, s) / dot(m.delta[f], s) * r_auf[f];
                return x + self.rho[c] * (rot.potential(k, fc[f]) - phi[c]) * coef;
            }
            let (o, nn) = (own[f], nb[f]);
            let (zo, zn) = (rot.frame_of(o), rot.frame_of(nn));
            if zo.is_none() && zn.is_none() {
                return x;
            }
            let s = sf[f];
            let coef = dot(s, s) / dot(m.delta[f], s) * r_auf[f];
            if zo != zn {
                // the frame's surface: each cell's half in its own frame (none outside)
                let mut force = 0.0;
                if let Some(k) = zo {
                    force += self.rho[o] * (rot.potential(k, fc[f]) - phi[o]);
                }
                if let Some(k) = zn {
                    force += self.rho[nn] * (phi[nn] - rot.potential(k, fc[f]));
                }
                return x + force * coef;
            }
            let k = zo.expect("both cells are in the same frame");
            if level_form && (self.rho[o] != self.rho[nn] || cut(o) || cut(nn)) {
                let (ho, hn) = (dot(cc[o], up), dot(cc[nn], up));
                let (eo, en) = (ho - phi[o] / gm, hn - phi[nn] / gm);
                let (mut sum, mut count) = (0.0, 0.0);
                for c in [o, nn] {
                    if cut(c) {
                        sum += level[c];
                        count += 1.0;
                    }
                }
                let l = if count > 0.0 {
                    Some(sum / count)
                } else if (a[o] - 0.5) * (a[nn] - 0.5) < 0.0 {
                    let t = (0.5 - a[o]) / (a[nn] - a[o]);
                    Some(eo + t * (en - eo))
                } else {
                    None
                };
                if let Some(l) = l {
                    // p_rgh of cell c at rest under a surface at effective level l, above the gas
                    // value there: the pressure on the cell's side, p_l + ρ_side g (l − η_c), plus
                    // ρ_c g h_c
                    let potential = |c: usize, h: f64, e: f64| {
                        let side = if e < l { ph.rho_water } else { ph.rho_air };
                        (side - ph.rho_air) * gm * l + (self.rho[c] - side) * gm * h + side * phi[c]
                    };
                    return (potential(nn, hn, en) - potential(o, ho, eo)) * coef;
                }
            }
            let phif = rot.potential(k, fc[f]);
            x + (self.rho[o] * (phif - phi[o]) + self.rho[nn] * (phi[nn] - phif)) * coef
        });
    }

    /// The Coriolis force −ρ Ω × w of the frozen-rotor frames as face fluxes (coefficient
    /// `r_auf`, as the gravity flux), from the velocities as they stand; None without a frame
    /// that turns. On each half of a face's path, from a cell's centre to the face's centre, the
    /// force at the half's middle times the half: the cell's mixture density, and its velocity
    /// carried to the middle by its gradient, relative to the frame there (the midpoint rule).
    /// Both halves inside a frame, only the frame's half on the faces of its surface and the half
    /// from the cell to the face on its open boundaries (fixed pressure), as the centrifugal
    /// force of [`TwoPhase::add_frame_gravity`]. The two add up to −ρ Ω × u integrated along the
    /// path, exactly for a velocity that varies linearly: still water stays still in a frame
    /// without blades, and water turning with the frame feels no Coriolis force (see
    /// [`crate::vof::rotation`]).
    pub fn frame_coriolis_flux(&self, r_auf: &[f64]) -> Option<Vec<f64>> {
        let rot = self.rotation.as_ref().filter(|r| r.has_frames())?;
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, cc, fc) = (m.mesh.face_areas(), m.mesh.cell_centres(), m.mesh.face_centres());
        let (ni, nf) = (m.n_internal(), m.mesh.n_faces());
        let gu: Vec<Vec<V3>> = (0..3).map(|i| grad::least_squares(m, &self.u[i])).collect();
        // the force on the half from `from` to `to` of the path of cell c, in frame k
        let half = |c: usize, k: usize, from: V3, to: V3| -> f64 {
            let spin = &rot.zones[k].spin;
            let mid = [0, 1, 2].map(|i| 0.5 * (from[i] + to[i]));
            let at = [0, 1, 2].map(|i| mid[i] - cc[c][i]);
            let frame = spin.velocity(mid);
            let w: V3 = [0, 1, 2].map(|i| self.u[i].cells[c] + dot(gu[i][c], at) - frame[i]);
            let f = cross(spin.vector(), w);
            -self.rho[c] * (f[0] * (to[0] - from[0]) + f[1] * (to[1] - from[1]) + f[2] * (to[2] - from[2]))
        };
        // every face on its own, all in parallel
        Some(par::map(nf, |f| {
            let o = own[f];
            let s = sf[f];
            let force = if f < ni {
                let n = nb[f];
                let mut force = 0.0;
                if let Some(k) = rot.frame_of(o) {
                    force += half(o, k, cc[o], fc[f]);
                }
                if let Some(k) = rot.frame_of(n) {
                    force += half(n, k, fc[f], cc[n]);
                }
                force
            } else {
                match rot.frame_of(o) {
                    Some(k) if *self.p_rgh.bc_of(m, f) == Bc::Fixed => half(o, k, cc[o], fc[f]),
                    _ => return 0.0,
                }
            };
            force * dot(s, s) / dot(m.delta[f], s) * r_auf[f]
        }))
    }

    /// The part ∇·(μ (∇u)ᵀ) of the viscous stress that the momentum equation's ∇·(μ ∇u) leaves
    /// out, per cell (N, one vector per velocity component), when something turns in the run
    /// ([`crate::vof::rotation::VofRotation::turns`]); None otherwise, and the step is as
    /// without rotating zones.
    ///
    /// For a velocity without divergence it is (∇u)ᵀ·∇μ (Ferziger, Perić and Street 2020,
    /// ch. 8: the viscous terms beyond the Laplacian, explicit), here with the cells' velocity
    /// gradients and the Gauss gradient of the momentum equation's own face viscosities `mu_f`,
    /// V ∇μ = Σ_f μ_f S_f, so that it is zero where μ is uniform. A rigid rotation has no strain
    /// and so no stress: its velocity gradient G is antisymmetric, and the Laplacian's
    /// Σ_f μ_f G S_f is cancelled exactly by Gᵀ Σ_f μ_f S_f. Without it a liquid turning as a
    /// solid body under a surface that is not level (the paraboloid of a turning tank, the
    /// vortex of a stirred one) feels a shear μΩ on its surface, where μ drops to the gas's,
    /// that drives it round faster than its container.
    pub fn transpose_stress(&self, mu_f: &[f64]) -> Option<[Vec<f64>; 3]> {
        if !self.rotation.as_ref().is_some_and(|r| r.turns()) {
            return None;
        }
        let m = &self.m;
        let (own, sf) = (m.mesh.owner(), m.mesh.face_areas());
        let (n, ni) = (m.n_cells(), m.n_internal());
        // V ∇μ: each cell gathers its faces in face order (the order of a serial face loop, so
        // the sums do not depend on the number of threads; see `crate::par`)
        let gm: Vec<V3> = par::map(n, |c| {
            let mut g = [0.0; 3];
            for &f in m.mesh.cell_faces(c) {
                let s = sf[f];
                for j in 0..3 {
                    if own[f] == c {
                        g[j] += mu_f[f] * s[j];
                    } else if f < ni {
                        g[j] -= mu_f[f] * s[j];
                    }
                }
            }
            g
        });
        let gu: Vec<Vec<V3>> = (0..3).map(|j| grad::least_squares(m, &self.u[j])).collect();
        Some([0, 1, 2].map(|i| par::map(n, |c| (0..3).map(|j| gu[j][c][i] * gm[c][j]).sum())))
    }

    /// The torque and power of every rotor of [`TwoPhase::rotation`] (empty without one), each
    /// face's load given to the fluids by the fractions of the cell beside it. The shear stress
    /// on a wall that turns is taken relative to the wall's rigid rotation: μ ∂(u − Ω × r)/∂n,
    /// which adds μ (Ω × n) to the traction of [`TwoPhase::wall_tractions`] (a rigid rotation
    /// has no strain; see [`crate::mrf`]).
    pub fn rotor_loads(&self) -> Vec<VofRotorLoad> {
        let Some(rot) = &self.rotation else { return vec![] };
        let m = &self.m;
        let (sf, own) = (m.mesh.face_areas(), m.mesh.owner());
        let ni = m.n_internal();
        let gu: Option<Vec<Vec<V3>>> = (!rot.rotors.is_empty()).then(|| (0..3).map(|i| grad::least_squares(m, &self.u[i])).collect());
        let Some(gu) = gu else { return vec![] };
        rot.rotors
            .iter()
            .map(|r| {
                let s = &r.spin;
                let w = s.vector();
                let (mut tl, mut tg, mut wet, mut area) = (0.0, 0.0, 0.0, 0.0);
                for p in m.mesh.patches().iter().filter(|p| r.patches.contains(&p.name)) {
                    for f in p.faces() {
                        let sv = sf[f];
                        let af = norm(sv);
                        if af == 0.0 {
                            continue;
                        }
                        let nrm = [sv[0] / af, sv[1] / af, sv[2] / af];
                        let c = own[f];
                        let d = m.delta[f];
                        let dn = dot(d, nrm);
                        let dtan = [d[0] - dn * nrm[0], d[1] - dn * nrm[1], d[2] - dn * nrm[2]];
                        let du: V3 = [0, 1, 2].map(|i| self.u[i].cells[c] + dot(gu[i][c], dtan) - self.u[i].boundary[f - ni]);
                        let mu = self.wall_mu(f);
                        let spin_n = cross(w, nrm);
                        let shear: V3 = [0, 1, 2].map(|i| mu * (du[i] / dn + spin_n[i]) * af);
                        let pf = self.p_rgh.boundary[f - ni] + self.rho[c] * self.ghf[f];
                        let force: V3 = [0, 1, 2].map(|i| pf * sv[i] + shear[i]);
                        let x = m.mesh.face_centres()[f];
                        let arm = [x[0] - s.origin[0], x[1] - s.origin[1], x[2] - s.origin[2]];
                        let t = dot(cross(arm, force), s.axis);
                        let liquid = self.alpha.cells[c].clamp(0.0, 1.0);
                        tl += liquid * t;
                        tg += (1.0 - liquid) * t;
                        wet += liquid * af;
                        area += af;
                    }
                }
                let torque = tl + tg;
                VofRotorLoad {
                    name: r.name.clone(),
                    zone: r.zone,
                    rpm: s.rpm(),
                    torque_liquid: tl,
                    torque_gas: tg,
                    torque,
                    power_liquid: -tl * s.omega,
                    power_gas: -tg * s.omega,
                    power: -torque * s.omega,
                    wetted: if area > 0.0 { wet / area } else { 0.0 },
                }
            })
            .collect()
    }
}
