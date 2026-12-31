// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells beside walls, planes of symmetry and inlets: how fast they go across such a face.
//!
//! The correctors of [`TwoPhase::step`] rebuild the velocity of a cell from the forces on its faces, by a least-squares fit. On a
//! face whose flux is given there is none to be had: no pressure is solved for beyond it, and the fit counted it as a face
//! without a force. That is right where a jet meets a wall head on, and wrong wherever the wall turns the flow: in a vortex
//! round a shaft, in a bend or round a hull the wall presses as hard as the water beside it needs to go round. The cell got
//! about half of the force across the wall, drifted off it from step to step, and took the slower or faster fluid of its
//! neighbours for its own. In a vortex that should stand still the ring of cells at the shaft lost 30 % of its speed in a twentieth of a
//! second, on finer cells too.
//!
//! The fluxes know better. The one through the wall is given, those through the other faces have the whole
//! force in them, and together they leave no choice for how fast the cell goes across the wall. So the part of the velocity
//! across such faces is taken from the fit of the fluxes, and the rest, along the wall, from the forces as before. In still water
//! both are nothing. In front of a jet both are the mean of what comes down and of what the wall lets through.
//!
//! In a cell that leans the missing push bends the rest of the fit too. What the faces do not see is a velocity along the cell's
//! sides, not one straight off the wall, so that is the way in which the velocity is put right: v = T⁻¹ n for a wall with the normal
//! n and the cell's sums T = Σ S Sᵀ/|S| over its faces. (Straight off the wall, a vortex round a shaft whose cells lean by 30° lost
//! 9 % of its speed in the innermost ring in a twentieth of a second, or gained 6 % where they lean the other way.)
//!
//! In a cell with several such faces the parts across all of them are taken: all three in a corner. Two faces of a wall that bends
//! by a few degrees inside one cell do not make a corner; how much of what is common to them counts falls smoothly with the angle
//! ([`ONE_WALL`]).
//!
//! The push of the wall is a force, and the faces beside the cell that lean feel it too ([`TwoPhase::with_the_walls_push`]). But what
//! keeps the cell from the speed of the fluxes is not always the want of that push. In a long thin cell that ends on a wall, friction
//! gives the fluid the speed of what is beside it on the first bit of the way from the wall, and the cell goes with that. The push that
//! would make up for it is far larger than the one that is there, and the leaning faces answered it: beside a jet of oil cells 14 µm
//! thin were thrown about. So of the push they get no more than what the fluxes say about the cell ([`TwoPhase::say_of_the_fluxes`]).
//!
//! Behind a sharp edge there is no such push: the fluid leaves the wall there (`super::edges`).

use super::halves::Halves;
use super::{face_sums, TwoPhase, LEAN_ON_FIT};
use crate::field::Bc;
use crate::grad::{self, solve3};
use crate::{ops, V3};
use fluidcraft_mesh::geom::{dot, norm};
use rayon::prelude::*;

/// Two faces of a wall at the angle δ to each other share the direction halfway between them (weight 1 + cos δ), and have the one square to
/// that, along the wall, with the weight 1 − cos δ. At this weight (8°) half of the velocity in that direction comes from the fluxes.
pub(crate) const ONE_WALL: f64 = 0.01;

/// How many times friction along the normal of a wall counts against that across it ([`TwoPhase::say_of_the_fluxes`]).
pub(crate) const LENGTHWISE: f64 = 4.0;

/// Where the faces of a cell close a direction by less than this share of what they close in all, the cell is too thin to say how fast it
/// goes there: in 64-bit numbers, and in a graphics card's 32-bit ones.
pub(crate) const TOO_THIN: [f64; 2] = [1e-12, 1e-6];

/// A cell's sums over its faces as a product, T = L Lᵀ, taken apart from the largest pivot on. (In a thin cell that leans the
/// inverse by cofactors, [`solve3`], loses twice as many digits, and 32-bit numbers have none left then.)
pub(super) struct Sides {
    /// Which direction each step took.
    order: [usize; 3],
    /// The columns of L.
    l: [V3; 3],
}

impl Sides {
    /// `None` in a cell that is `too_thin`.
    pub(super) fn new(mut t: [[f64; 3]; 3], too_thin: f64) -> Option<Self> {
        let least = too_thin * (t[0][0] + t[1][1] + t[2][2]);
        let (mut order, mut l) = ([0, 1, 2], [[0.0; 3]; 3]);
        for k in 0..3 {
            for i in k + 1..3 {
                if t[order[i]][order[i]] > t[order[k]][order[k]] {
                    order.swap(i, k);
                }
            }
            let p = order[k];
            if t[p][p] <= least {
                return None;
            }
            let root = t[p][p].sqrt();
            for &r in &order[k..] {
                l[k][r] = t[r][p] / root;
            }
            for &r in &order[k + 1..] {
                for &q in &order[k + 1..] {
                    t[r][q] -= l[k][r] * l[k][q];
                }
            }
        }
        Some(Self { order, l })
    }

    /// L⁻¹ b.
    pub(super) fn down(&self, mut b: V3) -> V3 {
        let mut x = [0.0; 3];
        for k in 0..3 {
            let p = self.order[k];
            x[k] = b[p] / self.l[k][p];
            for &r in &self.order[k + 1..] {
                b[r] -= self.l[k][r] * x[k];
            }
        }
        x
    }

    /// L⁻ᵀ x.
    pub(super) fn up(&self, x: V3) -> V3 {
        let mut v = [0.0; 3];
        for k in (0..3).rev() {
            let p = self.order[k];
            v[p] = self.order[k + 1..].iter().fold(x[k], |left, &q| left - self.l[k][q] * v[q]) / self.l[k][p];
        }
        v
    }

    /// Lᵀ v.
    fn onto(&self, v: V3) -> V3 {
        [0, 1, 2].map(|k| self.order[k..].iter().map(|&r| self.l[k][r] * v[r]).sum())
    }
}

impl TwoPhase {
    /// The cells beside faces whose flux is given (all but those that give the pressure, or are the front and back of a flat mesh),
    /// each once and in order.
    pub(super) fn beside_given_fluxes(&self) -> Vec<usize> {
        let m = &self.m;
        let own = m.mesh.owner();
        let mut cells: Vec<usize> = (m.n_internal()..m.mesh.n_faces()).filter(|&f| self.flux_is_given(f)).map(|f| own[f]).collect();
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    /// Whether the flux through the boundary face `f` is given, and not found with the pressure.
    fn flux_is_given(&self, f: usize) -> bool {
        !matches!(*self.p_rgh.bc_of(&self.m, f), Bc::Fixed | Bc::Empty)
    }

    /// The velocities of the cells `beside` walls, planes of symmetry and inlets with the part across those faces from the
    /// fluxes (see [`self`]), but for the cells that are `held`.
    pub(super) fn led_by_the_fluxes(&self, beside: &[usize], over: &[f64], halves: &Halves, held: Option<&[bool]>) -> Vec<(usize, V3)> {
        let m = &self.m;
        let sf = m.mesh.face_areas();
        beside
            .par_iter()
            .filter(|&&c| held.is_none_or(|h| !h[c]))
            .map(|&c| {
                let (mut t, b) = face_sums(m, sf, &self.flux, c, halves.of_fluxes(m, c));
                let u = [0, 1, 2].map(|i| self.u[i].cells[c]);
                // (a cell too thin for the fit goes as the forces have it)
                let Some(mut sides) = Sides::new(t, TOO_THIN[0]) else { return (c, u) };
                let through = sides.up(sides.down(b));
                if m.rough[c] {
                    // its velocity leans on another fit, and so does what it lacks
                    let lean = LEAN_ON_FIT * (t[0][0] + t[1][1] + t[2][2]);
                    (0..3).for_each(|i| t[i][i] += lean);
                    let Some(leaning) = Sides::new(t, TOO_THIN[0]) else { return (c, u) };
                    sides = leaning;
                }
                let more = self.held_at_walls(&sides, [0, 1, 2].map(|i| through[i] - u[i]), c, |b, off| off + over.get(b).unwrap_or(&0.0));
                (c, [0, 1, 2].map(|i| u[i] + more[i]))
            })
            .collect()
    }

    /// What the vector of cell `c`, a fit with the matrix that `sides` is made of and with nothing across the faces whose flux is
    /// given, lacks where it should be `off` more: `across` says how much of that each of these faces gets, from its number on the
    /// boundary and what goes through it with `off`.
    fn held_at_walls(&self, sides: &Sides, off: V3, c: usize, across_it: impl Fn(usize, f64) -> f64) -> V3 {
        let m = &self.m;
        let (sf, ni) = (m.mesh.face_areas(), m.n_internal());
        let off = sides.onto(off);
        let (mut across, mut seen) = ([[0.0; 3]; 3], [0.0; 3]);
        for &f in m.mesh.cell_faces(c) {
            if f >= ni && self.flux_is_given(f) {
                let n = sides.down(sf[f]);
                let (long, way) = (dot(n, n), across_it(f - ni, dot(n, off)));
                for i in 0..3 {
                    for j in 0..3 {
                        across[i][j] += n[i] * n[j] / long;
                    }
                    seen[i] += n[i] * way / long;
                }
            }
        }
        for (i, row) in across.iter_mut().enumerate() {
            row[i] += ONE_WALL;
        }
        // one wall, or walls square to each other, count in full
        sides.up(solve3(across, seen)).map(|x| (1.0 + ONE_WALL) * x)
    }

    /// Whether nothing goes through the face `f` of the boundary: a wall, also one that moves, or a plane of symmetry.
    pub(super) fn is_closed(&self, f: usize) -> bool {
        let k = self.m.face_patch[f - self.m.n_internal()];
        self.walls.contains(&k) || self.slips.iter().any(|(s, _)| *s == k)
    }

    /// What friction does to the velocity of the cell beside the face `f` of the boundary along the normal of that face, with the viscosity
    /// `mu` on the faces: through the faces that lie along the normal, and through those across it (kg/s).
    pub(super) fn friction_beside(&self, f: usize, mu: &[f64]) -> [f64; 2] {
        let m = &self.m;
        let (sf, ni) = (m.mesh.face_areas(), m.n_internal());
        let way = |f: usize| [0, 1, 2].map(|i| sf[f][i] / norm(sf[f]));
        let n = way(f);
        // (a slip wall holds what goes across it only)
        let main = (0..3).max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap_or(0);
        let holds = |g: usize| g < ni || *self.u[main].bc_of(m, g) == Bc::Fixed;
        let (mut along, mut sides) = (0.0, 0.0);
        for &g in m.mesh.cell_faces(m.mesh.owner()[f]).iter().filter(|g| holds(**g)) {
            let friction = mu[g] * dot(sf[g], sf[g]) / ops::diffusion_ds(m.delta[g], sf[g]);
            let straight = dot(n, way(g)).powi(2);
            along += straight * friction;
            sides += (1.0 - straight) * friction;
        }
        [along, sides]
    }

    /// How much the fluxes say about how fast the cells `beside` go across each face of the boundary whose flux is given, 0 to 1, with
    /// the viscosity `mu` on the faces and `rest`, all but the friction in the diagonals of the momentum equations.
    ///
    /// Between a wall and the face on the other side of the cell, the length H away, the fluid goes over from the speed of the one to
    /// that of the other: evenly, if nothing else acts on it, and then the fluxes say it all. With friction alone, that through the
    /// sides of the cell against that along H, they say tanh(λ/2)/(λ/2) of it, where λ² = kH²/ν and k is what the sides do per
    /// time. That is about 12/(12 + λ²), or 4 L/(4 L + A), where L is what friction does in the cell along the normal and A across it. What
    /// makes the fluid go faster, or turns it, counts with L. In water it is next to one but in the thinnest cells.
    pub(super) fn say_of_the_fluxes(&self, beside: &[usize], mu: &[f64], rest: &(dyn Fn(usize) -> f64 + Sync)) -> Vec<f64> {
        let m = &self.m;
        let ni = m.n_internal();
        let said: Vec<Vec<(usize, f64)>> = beside
            .par_iter()
            .map(|&c| {
                let across = |f: usize| {
                    let [along, sides] = self.friction_beside(f, mu);
                    let along = along + rest(c);
                    (f - ni, LENGTHWISE * along / (LENGTHWISE * along + sides))
                };
                m.mesh.cell_faces(c).iter().filter(|f| **f >= ni && self.flux_is_given(**f)).map(|f| across(*f)).collect()
            })
            .collect();
        let mut say = vec![1.0; m.mesh.n_faces() - ni];
        said.into_iter().flatten().for_each(|(b, x)| say[b] = x);
        say
    }

    /// What the cells gain by the forces along the lines between the centres (`lines`, of [`TwoPhase::gain`]) with the push of the walls
    /// on the cells `beside` them: as much as takes a cell across the wall as fast as the fluxes `flux` say, from what the step
    /// has made of the velocities without the forces on the faces, `hbya`, and of that as much as the fluxes have to `say`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn with_the_walls_push(
        &self,
        lines: &[V3],
        flux: &[f64],
        hbya: &[Vec<f64>; 3],
        beside: &[usize],
        say: &[f64],
        over: &[f64],
        halves: &Halves,
        held: Option<&[bool]>,
    ) -> Vec<V3> {
        let m = &self.m;
        let sf = m.mesh.face_areas();
        let closed: Vec<bool> = self.p_rgh.bcs.iter().map(|b| *b != Bc::Fixed).collect();
        let more: Vec<V3> = beside
            .par_iter()
            .map(|&c| {
                if held.is_some_and(|h| h[c]) {
                    return [0.0; 3];
                }
                let (t, b) = face_sums(m, sf, flux, c, halves.of_fluxes(m, c));
                let (Some(sides), Some(fluxes)) = (Sides::new(grad::line_sums(m, &closed, c, |f| halves.half(m, c, f)), TOO_THIN[0]), Sides::new(t, TOO_THIN[0])) else {
                    return [0.0; 3];
                };
                let through = fluxes.up(fluxes.down(b));
                self.held_at_walls(&sides, [0, 1, 2].map(|i| through[i] - hbya[i][c] - lines[c][i]), c, |b, off| say[b] * (off + over.get(b).unwrap_or(&0.0)))
            })
            .collect();
        let mut cells = lines.to_vec();
        for (&c, more) in beside.iter().zip(more) {
            (0..3).for_each(|i| cells[c][i] += more[i]);
        }
        cells
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::geom::{cross, norm};

    /// A slab a hundred thousand times as wide as it is thick, that lies askew and whose sides lean: the speed across it comes out
    /// to the last digits, and the speed along it to those that so thin sides can tell.
    #[test]
    fn a_thin_cell_that_leans_knows_its_speed_across_the_wall() {
        let unit = |v: V3| v.map(|x| x / norm(v));
        let n = unit([0.3, 0.5, 0.81]);
        let along = unit(cross(n, [0.0, 0.0, 1.0]));
        let (a, b) = (along, cross(n, along));
        let thin = 1e-5;
        // the edge that goes through the slab leans by 45 degrees
        let through = [0, 1, 2].map(|i| thin * (n[i] + a[i]));
        let (mut t, mut r) = ([[0.0; 3]; 3], [0.0; 3]);
        let u = [0.7, -0.2, 0.4];
        for (x, y) in [(a, b), (b, through), (through, a)] {
            let s = cross(x, y);
            // (the opposite face adds as much again)
            for i in 0..3 {
                for j in 0..3 {
                    t[i][j] += 2.0 * s[i] * s[j] / norm(s);
                }
                r[i] += 2.0 * s[i] * dot(s, u) / norm(s);
            }
        }
        let sides = Sides::new(t, TOO_THIN[0]).unwrap();
        let v = sides.up(sides.down(r));
        let off = [0, 1, 2].map(|i| v[i] - u[i]);
        assert!(dot(off, n).abs() < 1e-14, "{:e} across the slab", dot(off, n));
        assert!(norm(off) < 1e-9, "{:e} in all", norm(off));
        assert!(Sides::new(t, 1e-4).is_none());
    }
}
