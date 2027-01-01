// SPDX-License-Identifier: AGPL-3.0-or-later
//! Bodies that stand in the fluids and hold them back: filters, nets, plants ([`crate::sources::MomentumSource::resists`]).
//!
//! In such a body the pressure falls by the resistance R u along the way, and at its edge that ends at once. On a face there all of the
//! fall is on the body's side. A resistance that stands in the equations of the cells instead slows the last cell of the body, and the flux
//! through the face beside it gets the mean of that cell and a free one: half of the resistance that its pressure has to stand against.
//! In a filter of twenty cells, each of which takes a hundred times ρu² of the pressure, the pressure drop was 3 to 5 % too small up to
//! 0.14.0, and the cells at its ends were 1.3 to 2.7 m/s off in a stream of 1 m/s.
//!
//! So the body acts on the faces, as the pressure does, and by the flow through them, which is the one that the pressure makes continuous.
//!
//! * A face stands on the way between two centres, a part of it in each cell, and there every cell's body takes R u of the pressure, u the
//!   velocity that the fluxes make in the cell. What the flux through the face has over u meets the body along the way too. All of it
//!   together takes from the flow what the body does in the cell, u·R·u V, and something for every flux that goes its own way; it never
//!   gives anything back, however much more the body holds back one way than another ([`Filters::rises`]).
//! * The new flux meets as much of it at once as the correctors need to settle ([`on_the_way`]), so that no time step is too long for a
//!   tight body.
//! * The cells gain what their faces gain, with the body's part in it, and nothing else would tell them of the body. So the velocity of a
//!   cell is held to the one that the fluxes make in it, as strongly as the body holds the fluid ([`Filters::hold`]): in a tight body it is
//!   that one, and in a loose one it stays its own.
//!
//! The solver for one fluid has the same rule in another form, as it settles in iterations and not in time.

use super::TwoPhase;
use crate::field::Bc;
use crate::grad::solve3;
use crate::vof::zones::{times, HeldBack};
use crate::{ops, par, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, sub};

/// The bodies that hold the fluids back in a time step.
pub(super) struct Filters {
    /// What they do in the cells with the velocities that the fluxes made there when the step began.
    cells: HeldBack,
    /// How much of the pressure the body takes along the way from the centre of a face's owner and of its neighbour to the face, from a flux
    /// that is over what the velocity in the cell gives, per flux (Pa·s/m³).
    against: Vec<[f64; 2]>,
    /// As much of that, from both cells, as a new flux meets at once.
    at_once: Vec<f64>,
}

/// What the bodies do to the fluxes of one corrector.
pub(super) struct Through {
    /// How much of a push gets through to the flux: 1 without a body.
    pub yields: Vec<f64>,
    /// The flux that the body makes, but for what the new flux meets at once.
    pub asks: Vec<f64>,
}

/// The velocity that the fluxes `flux` through the faces of the cell `c` make in it: the one with Σ F_f (x_f − x_c) = Σ (u·S_f) (x_f − x_c).
/// Where all faces are plane the right side is V u. On warped ones it is off by a few hundredths of that.
fn velocity_in(m: &FvMesh, flux: &[f64], c: usize) -> V3 {
    let (own, vol) = (m.mesh.owner(), m.mesh.cell_volumes());
    let (mut a, mut b) = ([[0.0; 3]; 3], [0.0; 3]);
    for &f in m.mesh.cell_faces(c) {
        let out = if own[f] == c { 1.0 / vol[c] } else { -1.0 / vol[c] };
        let (x, s) = (way_to(m, f, c), m.area_seen_by(f, c));
        for k in 0..3 {
            b[k] += out * flux[f] * x[k];
            (0..3).for_each(|j| a[k][j] += out * s[j] * x[k]);
        }
    }
    solve3(a, b)
}

/// [`velocity_in`] every cell.
pub(crate) fn velocities(m: &FvMesh, flux: &[f64]) -> Vec<V3> {
    par::map(m.n_cells(), |c| velocity_in(m, flux, c))
}

/// The way from the centre of the cell `c` to its face `f`.
fn way_to(m: &FvMesh, f: usize, c: usize) -> V3 {
    sub(m.mesh.face_centre_seen_by(f, c), m.mesh.cell_centres()[c])
}

/// How much of the pressure a body with the resistance `matrix` takes along the way from the centres of the two cells beside every face that
/// is `open` to the face, per flux through that face beyond what the velocities of the cells give, and how much of it, from both cells
/// together, a new flux has to meet at once.
///
/// With d the way from the centre of a cell to a face the first is ρ = d·R·d/(d·S). All of what the body in a cell takes is then the matrix
/// M = X R Xᵀ/V + (I − S Xᵀ/V)ᵀ ρ (I − S Xᵀ/V) of the fluxes through its faces, X their ways and S their areas (an inner product of the
/// mimetic methods: Brezzi, Lipnikov and Simoncini 2005, Math. Models Methods Appl. Sci. 15, 1533–1551). Correctors that take M with the
/// latest fluxes and a diagonal D with the new ones settle where M < 2 D. On boxes along the body's own directions M is ρ. On prisms and
/// tetrahedra it is up to four times as much. The row sums of M say how much is enough; two thirds of them leave the fastest noise half of
/// what it was, with the other sign.
fn on_the_way(m: &FvMesh, matrix: &[[f64; 6]], open: impl Fn(usize) -> bool + Sync) -> (Vec<[f64; 2]>, Vec<f64>) {
    const ENOUGH: f64 = 1.5;
    let (own, nb, ni, vol) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.mesh.cell_volumes());
    let way = |f: usize, c: usize| {
        let (d, s) = (way_to(m, f, c), m.area_seen_by(f, c));
        (d, if own[f] == c { s } else { s.map(|s| -s) })
    };
    let sides = |f: usize| [Some(own[f]), (f < ni).then(|| nb[f])].map(|c| c.filter(|c| matrix[*c] != [0.0; 6]));
    let against: Vec<[f64; 2]> = par::map(m.mesh.n_faces(), |f| {
        sides(f).map(|c| {
            c.map_or(0.0, |c| {
                let (d, s) = way(f, c);
                dot(times(&matrix[c], d), d) / ops::diffusion_ds(d, s)
            })
        })
    });
    let rho = |f: usize, c: usize| against[f][usize::from(own[f] != c)];
    // R/V + Σ ρ S⊗S/V²
    let middle: Vec<[f64; 6]> = par::map(m.n_cells(), |c| {
        let mut t = matrix[c].map(|r| r / vol[c]);
        if matrix[c] != [0.0; 6] {
            for &f in m.mesh.cell_faces(c) {
                let (r, s) = (rho(f, c) / (vol[c] * vol[c]), m.area_seen_by(f, c));
                for (t, (i, j)) in t.iter_mut().zip([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]) {
                    *t += r * s[i] * s[j];
                }
            }
        }
        t
    });
    let at_once = par::map(m.mesh.n_faces(), |f| {
        if !open(f) {
            return 0.0;
        }
        let of = |c: usize| {
            let part = |f: usize, g: usize| {
                let ((df, sf), (dg, sg)) = (way(f, c), way(g, c));
                let own = if f == g { rho(f, c) } else { 0.0 };
                own - (rho(f, c) * dot(sf, dg) + rho(g, c) * dot(sg, df)) / vol[c] + dot(times(&middle[c], df), dg)
            };
            let most = part(f, f);
            let row: f64 = m.mesh.cell_faces(c).iter().map(|&g| part(f, g).abs() * (most / part(g, g).max(f64::MIN_POSITIVE)).max(0.0).sqrt()).sum();
            rho(f, c).max(row / ENOUGH)
        };
        sides(f).into_iter().flatten().map(of).sum()
    });
    (against, at_once)
}

impl Filters {
    /// The velocity that the fluxes `flux` make in every cell with a body.
    pub fn velocities(&self, m: &FvMesh, flux: &[f64]) -> Vec<V3> {
        par::map(m.n_cells(), |c| if self.cells.matrix[c] == [0.0; 6] { [0.0; 3] } else { velocity_in(m, flux, c) })
    }

    /// How strongly the velocity of the cell `c` is held to the one that the fluxes make in it, kg/(m³·s).
    pub fn hold(&self, c: usize) -> f64 {
        self.cells.hold[c]
    }

    /// How much the bodies make the pressure rise by along the way over every face, from its owner's centre through the face's to the other
    /// side, with the fluxes `flux`.
    fn rises(&self, m: &FvMesh, flux: &[f64]) -> Vec<f64> {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let vol = m.mesh.cell_volumes();
        // the velocities and the forces in the cells
        let cells: Vec<(V3, V3)> = par::map(m.n_cells(), |c| {
            if self.cells.matrix[c] == [0.0; 6] {
                return ([0.0; 3], [0.0; 3]);
            }
            let u = velocity_in(m, flux, c);
            let less = times(&self.cells.matrix[c], sub(u, self.cells.velocity[c]));
            let mut force = sub(self.cells.force[c], less);
            for &f in m.mesh.cell_faces(c) {
                let s = m.area_seen_by(f, c);
                let over = self.against[f][usize::from(own[f] != c)] * (flux[f] - dot(u, s)) / vol[c];
                (0..3).for_each(|k| force[k] += over * s[k]);
            }
            (u, force)
        });
        par::map(m.mesh.n_faces(), |f| {
            // what the cell's part of the way adds, from the owner to the neighbour in both
            let part = |c: usize, side: usize| {
                if self.cells.matrix[c] == [0.0; 6] {
                    return 0.0;
                }
                let (d, (u, force)) = (way_to(m, f, c), cells[c]);
                [1.0, -1.0][side] * dot(force, d) - self.against[f][side] * (flux[f] - dot(u, m.area_seen_by(f, c)))
            };
            part(own[f], 0) + if f < ni { part(nb[f], 1) } else { 0.0 }
        })
    }

    /// The fluxes that the bodies make with the fluxes `flux`, where `r` is what a push makes of a flux over every face.
    pub fn flux(&self, m: &FvMesh, flux: &[f64], r: &[f64], open: impl Fn(usize) -> bool + Sync) -> Vec<f64> {
        let (geo, rises) = (m.diffusion(), self.rises(m, flux));
        par::map(m.mesh.n_faces(), |f| if open(f) { r[f] * geo[f][0] / geo[f][1] * rises[f] } else { 0.0 })
    }

    /// What the bodies do to the fluxes that come after `flux`, where `r` is what a push makes of a flux over every face.
    pub fn through(&self, m: &FvMesh, flux: &[f64], r: &[f64], open: impl Fn(usize) -> bool + Sync) -> Through {
        let geo = m.diffusion();
        let meets = par::map(m.mesh.n_faces(), |f| r[f] * geo[f][0] / geo[f][1] * self.at_once[f]);
        let mut asks = self.flux(m, flux, r, open);
        par::update(&mut asks, |f, x| x + meets[f] * flux[f]);
        Through { yields: par::map(meets.len(), |f| 1.0 / (1.0 + meets[f])), asks }
    }
}

impl TwoPhase {
    /// Whether the pressure drives the flow through the face `f`, so that a body can hold it back there.
    pub(super) fn open(&self, f: usize) -> bool {
        f < self.m.n_internal() || matches!(*self.p_rgh.bc_of(&self.m, f), Bc::Fixed)
    }

    /// The bodies that hold the fluids back in a step of `dt` from the current state; `None` without any.
    pub(super) fn filters(&self, dt: f64) -> Option<Filters> {
        let zones = self.zones.as_ref()?;
        let m = &self.m;
        let time = Some((dt, self.time + dt));
        let cells = zones.held_back(m, &self.u, &self.flux, &crate::vof::zones::fractions(self), time)?;
        let (against, at_once) = on_the_way(m, &cells.matrix, |f| self.open(f));
        Some(Filters { cells, against, at_once })
    }
}
