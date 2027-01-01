// SPDX-License-Identifier: AGPL-3.0-or-later
//! How far an iteration of a steady run goes where a force pushes the fluid.
//!
//! A steady run takes no time steps, but its relaxation is one in disguise: with the factor α a velocity goes as far in one
//! iteration as in the time Δt = α/(1 − α) · V/a, where `a` is what flows and diffuses through the cell (Van Doormaal and
//! Raithby 1984, Numer. Heat Transfer 7, 147–163). In a stream that is about the time through the cell. In still air next to
//! nothing goes through it: a cell of 0.2 m takes a step of 670 s, and a force of 0.1 m/s² that the pressure does not hold up
//! yet makes 67 m/s of it. Up to 0.14.0 the air of a room with a heater of 600 W went at 292 m/s in the second iteration and mixed
//! the whole room, where warm air gathers under the ceiling.
//!
//! So an iteration holds the fluid back ([`Simple::hold`]) in two ways:
//!
//! * It goes no further than across its cell. From rest a force F takes the time √(2h/F) for that. The pressure's own push counts too:
//!   the still air beside a jet that blows into a room took steps of minutes as well, and on cells that grow fast from one to the next what the
//!   pressure lacked to be even there sent it off at thousands of m/s.
//! * Where warm fluid lies over cold, or cold over warm, it goes no further than the temperature can follow. A velocity along
//!   the slope of the temperature changes the weight that drives it, and the two are solved one after the other. Such a pair
//!   swings with N² = g β dT/dz (Turner 1973, *Buoyancy Effects in Fluids*), and solved in turn, in steps Δt_u and Δt_T, it grows
//!   once N² Δt_u Δt_T is above 4. An inertia of [`LAYERING`] · N² Δt_T keeps it at half of that.
//!
//! Both go into the relaxation, so what a run ends at does not hang on them. The temperature has to be relaxed too for Δt_T to
//! be a number: a run with buoyancy takes [`BUOYANT_RELAX`].
//!
//! That has a price in a closed room. Its walls have to carry off what heats it, so its mean temperature moves with every
//! iteration by what the relaxation lets through, and took hundreds of iterations to find its place. The mean is one number,
//! though, and the balance of the heat gives it at once: after each solve all cells of a closed part move by the same
//! ([`Simple::level_closed_parts`]; the additive correction of Settari and Aziz 1973, SIAM J. Numer. Anal. 10, 506–521, and
//! Hutchinson and Raithby 1986, Numer. Heat Transfer 9, 511–537).

use super::Simple;
use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use crate::scalar;
use crate::turbulence::TurbBc;
use crate::{grad, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};

/// The relaxation of the scalars in a steady run whose fluid is moved by its weight.
pub(crate) const BUOYANT_RELAX: f64 = 0.9;

/// The inertia that holds layered fluid back, over N² Δt_T. The velocity and the temperature chase each other below 0.25.
const LAYERING: f64 = 0.5;

/// The explicit and implicit parts of the momentum sources for each velocity component.
type Terms = [(Vec<f64>, Vec<f64>); 3];

impl Simple {
    /// What holds the fluid of every cell back in this iteration, for the diagonal of its momentum equation. `gp` is the
    /// gradient of the pressure without what holds up the forces of [`super::ways`], `src` the momentum sources. A force that is the same
    /// everywhere, which drives a periodic channel, holds nothing back: only friction ever stands up to it. In a run in time, whose steps do the
    /// same, only what a source asks for ([`crate::sources::MomentumSource::inertia`]) holds, and None without any.
    pub(super) fn hold(&self, gp: &[V3], src: Option<&Terms>) -> Option<Vec<f64>> {
        let m = &self.m;
        let vol = m.mesh.cell_volumes();
        let density = |c: usize| self.density.as_ref().map_or(1.0, |d| d.cells[c]);
        let mut asked: Option<Vec<f64>> = None;
        for (cells, inertia) in self.sources.iter().filter_map(|s| s.inertia()) {
            let asked = asked.get_or_insert_with(|| vec![0.0; m.n_cells()]);
            cells.iter().for_each(|&c| asked[c] = f64::max(asked[c], inertia * density(c)));
        }
        if self.transient.is_some() {
            return asked.map(|a| a.iter().zip(vol).map(|(a, v)| a * v).collect());
        }
        let (size, layers) = (m.cell_sizes(), self.layering());
        let drive = self.sources.iter().filter_map(|s| s.uniform_force()).fold([0.0; 3], |a, f| [0, 1, 2].map(|i| a[i] + f[i]));
        Some(crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| {
            let r = density(c);
            let mut force = 0.0;
            for i in 0..self.dims {
                let given = src.map_or(0.0, |s| r * (s[i].0[c] - s[i].1[c] * self.u[i].cells[c] - drive[i]));
                force += (given - gp[c][i]).powi(2);
            }
            let across = (r * force.sqrt() / (2.0 * size[c])).sqrt();
            vol[c] * across.max(layers.as_ref().map_or(0.0, |l| LAYERING * l[c])).max(asked.as_ref().map_or(0.0, |a| a[c]))
        }))
    }

    /// N² times the step that the temperature takes, 1/s, in every cell: how fast a velocity there changes the weight that
    /// drives it. None where the weight follows nothing.
    fn layering(&self) -> Option<Vec<f64>> {
        let m = &self.m;
        let (weight, gravity, followed) = match (&self.buoyancy, &self.density) {
            (Some(b), _) => (b.force(&self.scalars, m.n_cells()), b.gravity, b.terms.iter().map(|t| t.scalar).collect()),
            (None, Some(d)) => (d.body_force()?.0, d.gravity?, d.law.scalars()),
            (None, None) => return None,
        };
        let g = norm(gravity);
        if g <= 0.0 || followed.is_empty() {
            return None;
        }
        let up = gravity.map(|x| -x / g);
        let (own, nb, ni, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.mesh.face_areas());
        // N² from cell to cell, the largest over the faces of each
        let mut n2 = vec![0.0f64; m.n_cells()];
        for f in 0..ni {
            let d = m.delta[f];
            let s = ((dot(m.from_neighbour(f, weight[nb[f]]), up) - dot(weight[own[f]], up)) * dot(d, up) / dot(d, d)).abs();
            n2[own[f]] = n2[own[f]].max(s);
            n2[nb[f]] = n2[nb[f]].max(s);
        }
        // what flows and conducts out of a cell to the others, the least of the scalars'
        let flux = self.carrying_flux();
        let mut least = vec![f64::INFINITY; m.n_cells()];
        for i in followed {
            let gamma = self.scalar_face_diffusivity(i);
            let mut out = vec![0.0f64; m.n_cells()];
            for f in 0..m.mesh.n_faces() {
                out[own[f]] += flux[f].max(0.0);
                if f < ni {
                    let conducts = gamma[f] * dot(sf[f], sf[f]) / dot(sf[f], m.delta[f]).abs().max(f64::MIN_POSITIVE);
                    out[own[f]] += conducts;
                    out[nb[f]] += (-flux[f]).max(0.0) + conducts;
                }
            }
            least.iter_mut().zip(&out).for_each(|(l, o)| *l = l.min(*o));
        }
        let alpha = self.scalar_relax.min(0.99);
        let vol = m.mesh.cell_volumes();
        Some((0..m.n_cells()).map(|c| n2[c] * alpha / (1.0 - alpha) * self.density.as_ref().map_or(1.0, |d| d.cells[c]) * vol[c] / least[c].max(f64::MIN_POSITIVE)).collect())
    }

    /// The connected parts of the mesh that nothing flows into or out of, by the number of the part ([`FvMesh::parts`]).
    /// None when all are open.
    pub(crate) fn closed_parts(&self) -> Option<Vec<bool>> {
        let (m, own) = (&self.m, self.m.mesh.owner());
        let parts = m.parts();
        let mut closed = vec![true; parts.iter().max().map_or(0, |p| p + 1)];
        for f in m.n_internal()..m.mesh.n_faces() {
            let wall = self.kinds[m.face_patch[f - m.n_internal()]] == TurbBc::Wall;
            if !wall && (self.flux[f] != 0.0 || *self.p.bc_of(m, f) == Bc::Fixed) {
                closed[parts[own[f]]] = false;
            }
        }
        closed.contains(&true).then_some(closed)
    }

    /// Move all cells of each part in `closed` by the same, to where the walls carry off what is brought into the part. `x` are the
    /// new cell values of scalar `i`, which the relaxation has kept back. Its equation brings `given` into every cell and takes `takes`
    /// times the value there, besides what goes from cell to cell and through the walls. The boundary's values follow.
    pub(crate) fn level_closed_parts(&mut self, i: usize, closed: &[bool], x: &mut Vec<f64>, given: &[f64], takes: &[f64]) {
        let ni = self.m.n_internal();
        let dw = self.wall_diffusivities(i, |_| true);
        let (m, kinds, flux) = (&self.m, &self.kinds, &self.flux);
        let s = &mut self.scalars[i];
        std::mem::swap(&mut s.field.cells, x);
        scalar::set_boundary(m, kinds, s, flux, &dw);
        // what one unit more in every cell changes; the values on the walls and the slopes in the cells beside them hang on
        // each other
        let mut one = s.of_one();
        for _ in 0..4 {
            scalar::set_boundary(m, kinds, &mut one, flux, &dw);
        }
        let (parts, own, sf) = (m.parts(), m.mesh.owner(), m.mesh.face_areas());
        let (mut gain, mut loss, mut size) = (vec![0.0f64; closed.len()], vec![0.0f64; closed.len()], vec![0.0f64; closed.len()]);
        for (c, &p) in parts.iter().enumerate() {
            gain[p] += given[c] - takes[c] * s.field.cells[c];
            loss[p] += takes[c];
        }
        let (g, g1) = (grad::least_squares(m, &s.field), grad::least_squares(m, &one.field));
        for f in ni..m.mesh.n_faces() {
            let (p, area, d) = (parts[own[f]], norm(sf[f]), dw[f - ni]);
            gain[p] += area * scalar::boundary_flux(m, s, &g, f, d);
            loss[p] -= area * scalar::boundary_flux(m, &one, &g1, f, d);
            size[p] += area * d / norm(m.delta[f]);
        }
        // (a part that nothing takes from has no level: it gets warmer for as long as it is heated)
        let by: Vec<f64> = (0..closed.len()).map(|p| if closed[p] && loss[p] > 1e-9 * size[p] { gain[p] / loss[p] } else { 0.0 }).collect();
        s.field.cells.iter_mut().zip(parts).for_each(|(v, &p)| *v += by[p]);
        for (b, one) in one.field.boundary.iter().enumerate() {
            s.field.boundary[b] += by[parts[own[ni + b]]] * one;
        }
        std::mem::swap(&mut s.field.cells, x);
    }
}

/// Hold the scalar `s` with the equation `a` back in the parts of the mesh `closed` ([`Simple::closed_parts`]) that nothing takes it from, in `hold`, which has
/// what does so already ([`LduMatrix::relax_held`]). `takes` is what each cell takes of its value besides what it exchanges.
///
/// Walls that let no heat through, and nothing that flows in or out: every temperature that is the same everywhere solves the equation there, and what a solve
/// without relaxation ends at hangs on its rounding. The water of a box with a lid that moves went from 300 K to −58 million in a hundred iterations, and
/// air, whose density goes by its temperature, was lost. Such a part keeps the level that it started from, and gets warmer
/// for as long as something heats it.
pub(crate) fn hold_levels(m: &FvMesh, a: &LduMatrix, s: &ScalarField, closed: &[bool], takes: &[f64], hold: &mut [f64]) {
    let (own, parts) = (m.mesh.owner(), m.parts());
    let mut alone = closed.to_vec();
    for f in (m.n_internal()..m.mesh.n_faces()).filter(|f| *s.bc_of(m, *f) == Bc::Fixed) {
        alone[parts[own[f]]] = false;
    }
    for (c, _) in takes.iter().enumerate().filter(|(c, t)| **t > 1e-9 * a.diag[*c]) {
        alone[parts[c]] = false;
    }
    for (c, h) in hold.iter_mut().enumerate().filter(|(c, _)| alone[parts[*c]]) {
        *h = h.max((1.0 / BUOYANT_RELAX - 1.0) * a.diag[c].abs());
    }
}

impl FvMesh {
    /// The size of every cell, ∛V (√(V/thickness) on a 2D mesh), m.
    pub(crate) fn cell_sizes(&self) -> &[f64] {
        self.sizes.get_or_init(|| crate::turbulence::les::cell_sizes_of(&self.mesh).cube_root)
    }

    /// The connected part of the mesh that every cell is in, numbered from 0: cells joined through inner faces, periodic pairs and
    /// interfaces included.
    pub(crate) fn parts(&self) -> &[usize] {
        self.parts.get_or_init(|| crate::mixing::case::connected_parts(&self.mesh))
    }
}

#[cfg(test)]
mod tests {
    use crate::simple::{FlowBc, Settings, Simple};
    use crate::sources::{MomentumSource, SourceContext};
    use crate::{FvMesh, V3};
    use fluidcraft_mesh::block::{BlockMesh, CellShape, SIDE_NAMES};

    /// A force that is the same everywhere, as the one that drives a periodic channel.
    struct Everywhere(V3);

    impl MomentumSource for Everywhere {
        fn name(&self) -> &str {
            "force"
        }
        fn add(&self, _: &SourceContext, i: usize, su: &mut [f64], _: &mut [f64]) {
            su.iter_mut().for_each(|s| *s += self.0[i]);
        }
        fn uniform_force(&self) -> Option<V3> {
            Some(self.0)
        }
    }

    #[test]
    fn an_iteration_takes_the_fluid_no_further_than_across_its_cell() {
        for shape in [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly] {
            let mesh = BlockMesh::new([4, 4, 3], [0.0; 3], [1.0, 0.7, 0.9]).grading([5.0, 1.0, 0.3]).shape(shape).build().unwrap();
            let mut s = Simple::new(FvMesh::new(mesh), &SIDE_NAMES.map(|side| (side, FlowBc::Symmetry)), Settings::default()).unwrap();
            // the pressure falls by 3 m/s² along x, and 4 upwards
            let gp = vec![[-3.0, 0.0, -4.0]; s.m.n_cells()];
            let hold = s.hold(&gp, None).unwrap();
            for (c, hold) in hold.iter().enumerate() {
                let step = s.m.mesh.cell_volumes()[c] / hold;
                let (gone, size) = (0.5 * 5.0 * step * step, s.m.cell_sizes()[c]);
                assert!((gone - size).abs() < 1e-9 * size, "{shape:?}: {gone} m in an iteration, across a cell of {size} m");
            }
            // what pushes everything alike is held up by friction alone and may take as long as that takes
            s.add_momentum_source(Box::new(Everywhere([3.0, 0.0, 4.0])));
            let n = s.m.n_cells();
            let given = [3.0, 0.0, 4.0].map(|f| (vec![f; n], vec![0.0; n]));
            assert!(s.hold(&vec![[0.0; 3]; n], Some(&given)).unwrap().iter().all(|h| *h == 0.0), "{shape:?}");
        }
    }
}
