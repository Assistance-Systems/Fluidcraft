// SPDX-License-Identifier: AGPL-3.0-or-later
//! The parts of the frozen rotor ([`crate::vof::rotation`]) that need the free-surface solver's
//! own discretisation: the centrifugal force as a face flux balanced like gravity, and the loads
//! on the rotors' walls in each fluid.

use super::TwoPhase;
use crate::field::Bc;
use crate::grad;
use crate::ops::diffusion_ds;
use crate::vof::rotation::VofRotorLoad;
use crate::{par, V3};
use fluidcraft_mesh::geom::{cross, dot, norm};

impl TwoPhase {
    /// The centrifugal force ρ ∇φ of the frozen-rotor frames, φ = ½ Ω² r⊥², as face fluxes added
    /// to the gravity flux `phig` (coefficient `r_auf`), with the pressure's own face difference: each half of the way from
    /// centre to centre, through the middle of the face, with the mixture density of the cell that it lies in,
    /// ρ_P (φ_f − φ_P) + ρ_N (φ_N − φ_f). How the water lies in a cell that holds both fluids is in the gravity flux already
    /// ([`TwoPhase::level_gravity_flux`]): level is what is level in the frame, a paraboloid about a vertical axis, so a surface at rest there
    /// has the same level in every cell, and the pressure holds it.
    ///
    /// On the faces of a frame's surface only the frame's half counts, and on open boundaries (fixed pressure) of its cells the half from
    /// the cell centre to the face.
    pub(super) fn add_frame_gravity(&self, r_auf: &[f64], phig: &mut [f64]) {
        let Some(rot) = self.rotation.as_ref().filter(|r| r.has_frames()) else { return };
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, cc, fc) = (m.mesh.face_areas(), m.mesh.cell_centres(), m.mesh.face_centres());
        let ni = m.n_internal();
        // the force on the half from the centre of cell c to the middle of face f; none outside the frames
        let half = |c: usize, f: usize| rot.frame_of(c).map_or(0.0, |k| self.rho[c] * (rot.potential(k, fc[f]) - rot.potential(k, cc[c])));
        // every face sets only its own flux, so the faces go in parallel
        par::update(phig, |f, x| {
            if f >= ni && *self.p_rgh.bc_of(m, f) != Bc::Fixed {
                return x;
            }
            let force = half(own[f], f) - if f < ni { half(nb[f], f) } else { 0.0 };
            if force == 0.0 {
                return x;
            }
            let s = sf[f];
            x + force * (dot(s, s) / diffusion_ds(m.delta[f], s)) * r_auf[f]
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
            let w: V3 = [0, 1, 2].map(|i| rot.rates[c] * (self.u[i].cells[c] + dot(gu[i][c], at)) - frame[i]);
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
            force * dot(s, s) / diffusion_ds(m.delta[f], s) * r_auf[f]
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
