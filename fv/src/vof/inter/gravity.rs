// SPDX-License-Identifier: AGPL-3.0-or-later
//! The weight of the fluids, as fluxes through the faces.
//!
//! The solver's pressure is p_rgh = p + ρ g h with the mixture density ρ of the cell, so what weighs between the centres of two cells
//! is a force on their common face. The way from centre to centre goes through the middle of the face, and each half of it
//! lies in a cell of its own. Where a cell holds both fluids it matters how the water lies in it:
//!
//! * **level** ([`super::Settings::level_gravity`], the standard for two fluids): it lies still, at the bottom of the cell. Under a
//!   level surface all the cells that the surface cuts then have the same level, a face towards a full cell lies below it and one towards an
//!   empty cell above it. So the forces are the steps of one hydrostatic pressure from cell to cell and add up to nothing round any
//!   loop of faces: still water stays still, on cells that lean or are cut out of shape too.
//! * **mixed**: it is spread evenly over the cell. A level surface through leaning cells is then in balance with no pressure at
//!   all, and still water drives currents of air of a metre a second.
//!
//! Either way a column of cells has all of its weight, however little water there is in each: spray and thin films fall. (The level of
//! a cell must be its own. Taken from the cells above and below too, for a surface smeared over several cells, it lies
//! below the centre of every cell of a mist, and with a tenth of water in them the cells weighed nothing.)

use super::{height_axis, TwoPhase};
use crate::{ops, par, V3};
use fluidcraft_mesh::geom::{dot, norm};
use rayon::prelude::*;

/// Whether a cell holds both fluids.
pub(super) fn cut(a: f64) -> bool {
    a > 1e-10 && a < 1.0 - 1e-10
}

impl TwoPhase {
    /// Whether the water of a cell that holds both fluids lies still at its bottom ([`super::Settings::level_gravity`], with gravity on).
    /// The hand-over between overset meshes then goes by a level surface too: receptors take α below the plane that holds their donors'
    /// water and p_rgh − Φ(l) from them (with the water spread over the cell, columns of cells).
    pub fn level_gravity(&self) -> bool {
        self.settings.level_gravity && norm(self.settings.gravity) > 0.0
    }

    /// The weight between the cells as a flux through every face, with the pressure's own difference across it: the force between the two
    /// centres, |S|²/(d·S) and `r_auf`. Nothing on the boundary (ρ does not change towards it, and at the atmosphere p_rgh holds the
    /// hydrostatic part).
    pub(super) fn gravity_flux(&self, r_auf: &[f64]) -> Vec<f64> {
        if self.level_gravity() {
            return self.level_gravity_flux(r_auf);
        }
        self.weight_on_the_faces(r_auf, |_, _, _| 0.0)
    }

    /// [`Self::gravity_flux`] with the water lying still at the bottom of its cell.
    ///
    /// In a frame that turns the water lies as it would at rest in the frame: level is where g·x + φ is the same, φ the potential of the
    /// centrifugal force, and heights are h − φ/g.
    pub fn level_gravity_flux(&self, r_auf: &[f64]) -> Vec<f64> {
        let m = &self.m;
        let cc = m.mesh.cell_centres();
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let up = height_axis(self.settings.gravity);
        let a = &self.alpha.cells;
        let frames = self.rotation.as_ref().filter(|r| r.has_frames());
        let height = |c: usize, x: V3| dot(x, up) - frames.and_then(|r| r.frame_of(c).map(|k| r.potential(k, x) / g)).unwrap_or(0.0);
        // How high the water stands in each cell that holds both. They cluster along the surface, so equal slices of
        // all the cells would leave some threads with all the work: list them and share those out.
        let cells: Vec<usize> = (0..m.n_cells()).into_par_iter().with_min_len(par::MIN_LEN).filter(|&c| cut(a[c])).collect();
        let found: Vec<f64> = cells
            .par_iter()
            .with_min_len(8)
            .map(|&c| {
                let lean = frames.and_then(|r| r.frame_of(c).map(|k| r.outwards(k, cc[c]))).unwrap_or([0.0; 3]);
                let axis: V3 = [0, 1, 2].map(|i| up[i] - lean[i] / g);
                let steep = norm(axis);
                let axis = axis.map(|x| x / steep);
                height(c, cc[c]) + steep * (crate::vof::init::group_level(m, &[c], axis, a) - dot(cc[c], axis))
            })
            .collect();
        let mut level = vec![0.0; m.n_cells()];
        for (&c, &l) in cells.iter().zip(&found) {
            level[c] = l;
        }
        // what stands between two places in a cell weighs less than the mixture does by
        self.weight_on_the_faces(r_auf, |c, from, to| {
            if !cut(a[c]) {
                return 0.0;
            }
            let (from, to) = (height(c, from), height(c, to));
            (ph.rho_water - ph.rho_air) * g * (a[c] * (to - from) - (to.min(level[c]) - from.min(level[c])))
        })
    }

    /// The weight between the cells: that of their mixtures, less what `less`(cell, from, to) says of each half of the way.
    fn weight_on_the_faces(&self, r_auf: &[f64], less: impl Fn(usize, V3, V3) -> f64 + Sync) -> Vec<f64> {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, cc, fc) = (m.mesh.face_areas(), m.mesh.cell_centres(), m.mesh.face_centres());
        let ni = m.n_internal();
        par::map(m.mesh.n_faces(), |f| {
            if f >= ni {
                return 0.0;
            }
            let (o, n) = (own[f], nb[f]);
            let force = -self.ghf[f] * (self.rho[n] - self.rho[o]) + less(o, cc[o], fc[f]) + less(n, fc[f], cc[n]);
            if force == 0.0 {
                return 0.0;
            }
            let s = sf[f];
            force * (dot(s, s) / ops::diffusion_ds(m.delta[f], s)) * r_auf[f]
        })
    }

    /// The level of the plane that holds the water of an overset stencil, `cells` its donors
    /// with the receptor last, if one of them is clearly cut or they hold both phases (a surface
    /// on a face); `None` when they are all (nearly) one phase, where plain interpolation is
    /// exact and a plane fitted to a trace of water would be wrong. The plane holds the donors'
    /// water when they show the surface themselves: the receptor's own α is the old value (or
    /// what the α step carried into it), and counting it would hold the receptor's plane back
    /// by its own error. Only a surface the donors do not show (one on the face between them
    /// and the receptor) is placed with the receptor's water.
    pub(super) fn stencil_level(&self, cells: &[usize]) -> Option<f64> {
        const CUT: f64 = 1e-3;
        let a = &self.alpha.cells;
        let surface = |cs: &[usize]| cs.iter().any(|&c| a[c] > CUT && a[c] < 1.0 - CUT) || (cs.iter().any(|&c| a[c] >= 0.5) && cs.iter().any(|&c| a[c] < 0.5));
        let donors = &cells[..cells.len().saturating_sub(1)];
        let fit = if surface(donors) {
            donors
        } else if surface(cells) {
            cells
        } else {
            return None;
        };
        Some(crate::vof::init::group_level(&self.m, fit, height_axis(self.settings.gravity), a))
    }

    /// Hydrostatic p_rgh of cell `c` (above the air value p_l + ρ_a g l) for a level surface at
    /// height `l`: the true pressure at the centre height h plus ρ_c g h, with the cell's own
    /// mixture density ρ_c. Water cells below the surface give Δρ g l, air cells above it 0.
    pub(super) fn level_potential(&self, c: usize, h: f64, l: f64) -> f64 {
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let rho_c = self.rho[c];
        let side = if h < l { ph.rho_water } else { ph.rho_air };
        (rho_c - side) * g * h + (side - ph.rho_air) * g * l
    }
}
