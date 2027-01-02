// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces that the pressure can hold up: the weight of warm and of cold air, of a heavy gas, of the grains in a bed.
//!
//! In a fluid at rest the pressure alone stands against them, and where there is a flow it is driven by the little that
//! the two leave of each other. The solver feels the pressure in two ways, as its gradient in the cells
//! ([`grad::through_faces`]) and as its flux through the faces ([`ops::laplacian_flux`]). Both are made of the same
//! numbers, one for each face: how much the pressure rises along the way from the owner's centre to the other side. A
//! force that reaches the cells or the faces in any other manner leaves something behind wherever the cells are slanted
//! or uneven, and what is left drives a flow of its own: up to 0.14.0 the air of a closed room on tetrahedra never came to
//! rest.
//!
//! So a force is given here as what it asks of the pressure, the rise along the way over every face, and goes through the
//! same two operators as the pressure. A pressure with these rises balances it to round-off on any mesh (the balanced
//! force of Francois et al. 2006, J. Comput. Phys. 213, 141–173, for cells of any shape).

use super::Simple;
use crate::field::{Bc, ScalarField};
use crate::grad::jumps::{slopes_of_pressure, Jumps};
use crate::sources::Balanced;
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;

/// The most times the pressure of a fluid at rest is solved for its start.
const MOST_PASSES: usize = 60;

/// What the forces ask of the pressure, and what they are to the solver, all per unit volume over the reference density.
pub(crate) struct Ways {
    /// The rise of the pressure along the way over every face, from the owner's centre to the other side, m²/s².
    rise: Vec<f64>,
    /// The slopes in the cells of a pressure with these rises, m/s².
    slope: Vec<V3>,
}

impl Ways {
    /// The forces that ask for the rises `rise` of the pressure `p` (which says which faces are empty).
    pub fn new(m: &FvMesh, p: &ScalarField, rise: Vec<f64>) -> Ways {
        let slope = grad::least_squares_of_rises(m, p, &rise);
        Ways { rise, slope }
    }

    /// The forces through the faces, m³/s²: the flux of the gradient of a pressure with these rises. `owners` is the part that the owner's slope has
    /// in what goes through the inner faces, which must be that of the pressure's own flux ([`ops::laplacian_by`]).
    pub fn flux(&self, m: &FvMesh, owners: Option<&[f64]>) -> Vec<f64> {
        ops::flux_of_rises(m, &self.rise, &self.slope, owners)
    }

    /// Take what the forces ask for off the rises of the pressure.
    pub fn take_off_rises(&self, rise: &mut [f64]) {
        rise.iter_mut().zip(&self.rise).for_each(|(p, f)| *p -= f);
    }

    /// Put the slopes of a pressure with these rises on those of the rest of it, `slope`.
    pub fn put_on_slopes(&self, slope: &mut [V3]) {
        slope.iter_mut().zip(&self.slope).for_each(|(p, f)| (0..3).for_each(|i| p[i] += f[i]));
    }

    /// The same for the rises and the slopes of the pressure.
    pub fn take_off(&self, rise: &mut [f64], slope: &mut [V3]) {
        self.take_off_rises(rise);
        slope.iter_mut().zip(&self.slope).for_each(|(p, f)| (0..3).for_each(|i| p[i] -= f[i]));
    }

    /// Give the pressure `p` its values on the faces that let nothing through: what it is in the cell behind, what the forces make
    /// it rise by from there to the face, and what the slope of all else adds along the face. What the pressure has on these faces of its
    /// own, `walls` ([`super::walls`]), is in that slope, but not in the values.
    ///
    /// Else nothing of that slope goes through the face, and the cells beside say the rest. The slope of [`grad::least_squares`] would ask
    /// the values on these very faces, which are those of the pass before. Where a force is many times what the flow makes of
    /// the pressure, as in a tight filter, what that leaves is a wind of its own at the filter's edge.
    pub fn on_walls(&self, m: &FvMesh, p: &mut ScalarField, walls: &[f64], jumps: Option<Jumps>) {
        let (ni, own, sf) = (m.n_internal(), m.mesh.owner(), m.mesh.face_areas());
        let mut rise = grad::rises(m, p);
        self.take_off_rises(&mut rise);
        let slope = slopes_of_pressure(m, super::walls::not_given(p), &rise, walls, jumps);
        for f in ni..m.mesh.n_faces() {
            if !matches!(p.bc_of(m, f), Bc::ZeroGradient) {
                continue;
            }
            let (d, s) = (m.delta[f], sf[f]);
            let out = dot(d, s) / dot(s, s).max(f64::MIN_POSITIVE);
            let along: V3 = std::array::from_fn(|i| d[i] - out * s[i]);
            p.boundary[f - ni] = p.cells[own[f]] + self.rise[f] + dot(slope[own[f]], along);
        }
    }
}

impl Simple {
    /// Start the pressure with what holds up the weight of the fluid at rest, the solution of the pressure equation of a fluid
    /// that does not move. A layered start (a bed of sediment, a suspension under clear water) then begins in balance;
    /// otherwise it sloshes until the pressure has found it, and smears the layers it moves.
    pub(crate) fn start_from_rest(&mut self) {
        let Some(ways) = self.ways() else { return };
        let m = &self.m;
        let (ni, nf) = (m.n_internal(), m.mesh.n_faces());
        let ones = vec![1.0; nf];
        let given = |p: &ScalarField, f: usize| f < ni || matches!(p.bc_of(m, f), Bc::Fixed);
        let push = ways.flux(m, None);
        let through: Vec<f64> = (0..nf).map(|f| if given(&self.p, f) { push[f] } else { 0.0 }).collect();
        let div = ops::divergence(m, &through);
        let ctl = crate::solve::Controls { tolerance: 1e-15, rel_tol: 0.0, max_iter: 20 * m.n_cells().max(50) };
        // the slanted part of the flux goes by the slopes of the pass before
        for _ in 0..MOST_PASSES {
            let g = grad::least_squares(m, &self.p);
            super::pressure_on_boundary(m, &mut self.p, &g, Some(&ways), &[], None);
            let g = grad::least_squares(m, &self.p);
            let mut a = ops::laplacian(m, &ones, &self.p, Some(&g));
            a.source.iter_mut().zip(&div).for_each(|(s, d)| *s -= d);
            if !self.p.bcs.contains(&Bc::Fixed) {
                // pin the level in the first cell, as the solver does
                a.source[0] += a.diag[0] * self.p.cells[0];
                a.diag[0] *= 2.0;
            }
            let mut p = self.p.cells.clone();
            crate::solve::pcg(&a, m, &mut p, &ctl);
            let (lo, hi) = p.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(*p), hi.max(*p)));
            let moved = p.iter().zip(&self.p.cells).fold(0.0f64, |a, (p, old)| a.max((p - old).abs()));
            self.p.cells = p;
            if moved <= 1e-12 * (hi - lo) {
                break;
            }
        }
        let g = grad::least_squares(m, &self.p);
        super::pressure_on_boundary(m, &mut self.p, &g, Some(&ways), &[], None);
    }
}

/// The rises that a force asks for. `cells` has it in the cells and `boundary` on the boundary's faces. Over an inner face each
/// of the two cells has a share of the way, `share(f)` the owner. To the boundary the way is half the cell's and half the face's;
/// without `boundary` it is all the cell's.
pub(crate) fn rises(m: &FvMesh, cells: &[V3], boundary: Option<&[V3]>, share: impl Fn(usize) -> f64 + Sync) -> Vec<f64> {
    let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
    crate::team::map(m.mesh.n_faces(), crate::par::MIN_LEN, |f| {
        let d = m.delta[f];
        let (part, beyond) = match boundary {
            _ if f < ni => (share(f), m.from_neighbour(f, cells[nb[f]])),
            Some(b) => (0.5, b[f - ni]),
            None => (1.0, [0.0; 3]),
        };
        part * dot(cells[own[f]], d) + (1.0 - part) * dot(beyond, d)
    })
}

/// The rises that a force asks for which changes evenly in the cells that it covers and ends at their edge. Between two of them the way is half the
/// one's and half the other's, however far apart they are: so the pressure of a fluid that turns as one body rises, ½Ω²r², over any way. At the edge it ends
/// on the face, [`own_share`].
pub(crate) fn rises_inside(m: &FvMesh, force: &Balanced) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let share = |f: usize| if force.covers[own[f]] == force.covers[nb[f]] { 0.5 } else { own_share(m.weight[f]) };
    rises(m, &force.cells, Some(&force.boundary), share)
}

/// The slopes in the cells of a pressure that rises by `rise` over every face, as the momentum equation has them. `p` says which faces are empty.
pub(crate) fn in_cells(m: &FvMesh, p: &ScalarField, rise: &[f64]) -> Vec<V3> {
    let slope = grad::slopes_of_rises(m, super::walls::not_given(p), rise, &[]);
    grad::through_faces(m, p, rise, &slope)
}

/// The owner's share of the way for a force that changes smoothly, with the temperature or the composition, where `w` is the weight of the owner's
/// value at the face: half, which is
/// the mean of a straight line between the two centres wherever the face lies between them. A cell that is far thinner than its
/// neighbour says nothing about the way through that one, so there each has the part up to the face, [`own_share`].
pub(crate) fn even_share(w: f64) -> f64 {
    let even = ((w.min(1.0 - w) - 0.05) / 0.15).clamp(0.0, 1.0);
    0.5 * even + own_share(w) * (1.0 - even)
}

/// The owner's share of the way for a force that jumps from cell to cell, as at the edge of a bed of grains: the part up to
/// the face, so that the pressure changes by what the two cells hold.
pub(crate) fn own_share(w: f64) -> f64 {
    1.0 - w
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    /// Air of a closed box whose weight grows with the height, on cells of every shape, stretched and slanted: the pressure
    /// that holds it up leaves nothing in the cells and nothing through the faces.
    #[test]
    fn a_pressure_with_the_rises_of_a_force_leaves_nothing() {
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            let mesh = BlockMesh::new([5, 4, 6], [0.0; 3], [1.0, 0.7, 1.3]).grading([3.0, 1.0, 5.0]).shape(shape).build().unwrap();
            let m = FvMesh::new(mesh);
            let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
            // the pressure of a weight that is z in the cells and on the faces
            let weight = |x: &V3| [0.0, 0.0, x[2]];
            let cells: Vec<V3> = m.mesh.cell_centres().iter().map(weight).collect();
            let faces: Vec<V3> = m.mesh.face_centres()[m.n_internal()..].iter().map(weight).collect();
            let ways = Ways::new(&m, &p, rises(&m, &cells, Some(&faces), |_| 0.5));
            for (p, x) in p.cells.iter_mut().zip(m.mesh.cell_centres()) {
                *p = 0.5 * x[2] * x[2];
            }
            // the values on the walls and the slope in the cells hang on each other
            for _ in 0..60 {
                let g = grad::least_squares(&m, &p);
                p.update_boundary(&m, Some(&g));
                ways.on_walls(&m, &mut p, &[], None);
            }
            let g = grad::least_squares(&m, &p);
            let (mut rise, mut slope) = (grad::rises(&m, &p), g.clone());
            ways.take_off(&mut rise, &mut slope);
            let left = grad::through_faces(&m, &p, &rise, &slope).iter().flatten().fold(0.0f64, |a, g| a.max(g.abs()));
            assert!(left < 1e-9, "{shape:?}: {left:e} m/s² left in a cell");
            let flux = ops::laplacian_flux(&m, &vec![1.0; m.mesh.n_faces()], &p, Some(&g));
            let push = ways.flux(&m, None);
            for f in 0..m.n_internal() {
                let area = fluidcraft_mesh::geom::norm(m.mesh.face_areas()[f]);
                assert!((flux[f] - push[f]).abs() < 1e-9 * area, "{shape:?}: {:e} m/s² left on face {f}", (flux[f] - push[f]) / area);
            }
        }
    }

    #[test]
    fn the_shares_of_the_way_are_even_unless_a_cell_is_far_thinner() {
        assert_eq!((even_share(0.5), even_share(0.25), even_share(0.75)), (0.5, 0.5, 0.5));
        assert_eq!((even_share(0.01), even_share(0.99)), (0.99, 1.0 - 0.99));
        // from the one to the other without a jump
        let steps: Vec<f64> = (0..=1000).map(|i| even_share(i as f64 / 1000.0)).collect();
        assert!(steps.windows(2).all(|s| (s[1] - s[0]).abs() < 0.005));
    }
}
