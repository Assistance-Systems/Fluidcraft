// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells behind the sharp edges of walls: what comes over an edge, and the thin cells that fan out round it.
//!
//! The fluid that comes up the front of a plate goes on as it came, and leaves the wall at the edge ([`LEAVES`]). The fluxes of the first
//! cell behind the edge cannot tell: nothing goes through its wall, and all that comes in goes out on the other side, so what they say is the
//! mean, half as fast. Held to that (`super::walls`), the cell drew the stream round the edge, and a plate across a stream had 4 % too little
//! drag with four cells in its height and 2 % with eight. So what comes over an edge brings its velocity along, and the cell goes away from the
//! wall faster than its fluxes say, by as much as that counts against friction and all else that comes into it ([`TwoPhase::over_the_edges`]).
//!
//! Layers of thin cells end at an edge on a face that leans halfway round it, in every cell from the wall outwards. The stream that shoots past the
//! edge comes in through that face, crosses the end of the cell and leaves through its side, while the rest of the long cell stands still. Where it
//! shoots into the air there is water at the end of that side and air along the rest of it. The one velocity that the cell has is that of the
//! water, and with it the side let ten times as much air through as water. The air had to come down the thin layer from above, at 27 m/s behind a
//! stream of 4 m/s, and the pressure that drew it there was a tenth to a quarter of ½ρU² below that of the air. So the two fluids stand side by side
//! on such a side of a cell, and each goes as the pressure makes it: the least pressure holds the air back, and the water goes on
//! ([`TwoPhase::beyond_edges`], [`super::halves::Halves::moved`]). In front of the edge the stream runs along the cells and crosses none of them.
//! There the fluids lie one behind the other, and are left so.

use super::halves::Halves;
use super::walls::{Sides, LENGTHWISE, TOO_THIN};
use super::{face_sums, TwoPhase};
use fluidcraft_mesh::geom::{dot, norm, sub};

/// A wall that turns away from the fluid by more than this (the cosine of 45°) has a sharp edge there, and the fluid leaves it.
const LEAVES: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// A face leans on a wall whose part across the wall is more than the first of these shares of its area, and not nearly all of it.
const LEANS: [f64; 2] = [0.1, 0.999];

/// A side of a cell lies along a wall that has at least this share of its area across the wall (25°).
const LIES_ALONG: f64 = 0.9;

/// The faces of walls behind sharp edges, by their numbers on the boundary and in order, each with the inner faces of the cell beside it
/// that the edge belongs to.
pub(crate) type SharpEdges = Vec<(usize, Vec<usize>)>;

/// A face of a wall behind a sharp edge.
pub(super) struct BehindAnEdge {
    /// The face, counted from the first on the boundary, and the cell beside it.
    face: usize,
    cell: usize,
    /// The cells that fluid comes from over the edge, each with how much (kg/s, [`LENGTHWISE`] times).
    from: Vec<(usize, f64)>,
    /// What there is in all to make the cell go like what comes into it and what is beside it (kg/s, counted as in [`TwoPhase::say_of_the_fluxes`]).
    all: f64,
    /// What it takes to change the cell's velocity in one step (kg/s, [`LENGTHWISE`] times).
    keeps: f64,
}

/// The sides of cells that a stream over a sharp edge crosses at one end, each for both of the cells that it lies between.
#[derive(Default)]
pub(super) struct Crossed {
    /// Where a cell stands in `cells`, counted from 1; 0 where it does not. Empty where no cell does.
    place: Vec<u32>,
    /// The cells with such sides, each with them.
    pub cells: Vec<(usize, Vec<usize>)>,
}

impl Crossed {
    /// These `sides` in a mesh with so many `cells`, each as a cell and its face.
    pub(super) fn new(cells: usize, sides: impl IntoIterator<Item = [usize; 2]>) -> Self {
        let mut all = Self::default();
        for [c, f] in sides {
            all.place.resize(cells, 0);
            if all.place[c] == 0 {
                all.cells.push((c, vec![]));
                all.place[c] = all.cells.len() as u32;
            }
            all.cells[all.place[c] as usize - 1].1.push(f);
        }
        all
    }

    /// Where cell `c` stands in `cells`, if its face `f` is such a side.
    #[inline(always)]
    pub(super) fn place(&self, c: usize, f: usize) -> Option<usize> {
        let k = self.place.get(c).filter(|k| **k > 0).map(|k| *k as usize - 1)?;
        self.cells[k].1.contains(&f).then_some(k)
    }
}

/// What of the fluxes `carried` comes into cell `c` through its face `f`, with the owners `own` of the faces.
fn into(own: &[usize], c: usize, f: usize, carried: &[f64]) -> f64 {
    if own[f] == c {
        -carried[f]
    } else {
        carried[f]
    }
}

impl TwoPhase {
    /// The faces of walls that lie behind a sharp edge: through the inner faces beside them comes what comes over it.
    pub(crate) fn behind_sharp_edges(&self) -> SharpEdges {
        let m = &self.m;
        let (own, sf, fc, ni) = (m.mesh.owner(), m.mesh.face_areas(), m.mesh.face_centres(), m.n_internal());
        let mut sharp: std::collections::BTreeMap<usize, Vec<[usize; 2]>> = Default::default();
        for &(f, g, ends) in m.edges_on_the_boundary() {
            let turns = dot(sf[f], sf[g]) < LEAVES * norm(sf[f]) * norm(sf[g]);
            // (into a corner it turns towards the fluid)
            if turns && dot(sub(fc[g], fc[f]), sf[f]) > 0.0 && self.is_closed(f) && self.is_closed(g) {
                for face in [f, g] {
                    sharp.entry(face).or_default().push(ends);
                }
            }
        }
        let has = |g: usize, ends: &[usize; 2]| ends.iter().all(|p| m.mesh.face(g).contains(p));
        let with = |(f, edges): (usize, Vec<[usize; 2]>)| (f - ni, m.mesh.cell_faces(own[f]).iter().copied().filter(|&g| g < ni && edges.iter().any(|e| has(g, e))).collect());
        sharp.into_iter().map(with).collect()
    }

    /// The cells of the layers along the walls beside the `sharp` edges that end there on a face that leans, from the wall outwards: each as the
    /// cell, that face, and its side away from the wall.
    pub(crate) fn ends_at_edges(&self, sharp: &SharpEdges) -> Vec<[usize; 3]> {
        let m = &self.m;
        let (own, nb, ni, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal(), m.mesh.face_areas());
        let mut found = vec![];
        for (wall, over) in sharp {
            let n = [0, 1, 2].map(|i| sf[ni + wall][i] / norm(sf[ni + wall]));
            for &first in over {
                let (mut c, mut f) = (own[ni + wall], first);
                // (no way goes on for longer than there are cells)
                for _ in 0..m.n_cells() {
                    let share = dot(sf[f], n).abs() / norm(sf[f]);
                    if !(LEANS[0]..LEANS[1]).contains(&share) {
                        break;
                    }
                    // (a wall's area points out of the fluid)
                    let away = |g: usize| if own[g] == c { -dot(sf[g], n) } else { dot(sf[g], n) };
                    let Some(&side) = m.mesh.cell_faces(c).iter().filter(|g| **g != f).max_by(|g, h| away(**g).total_cmp(&away(**h))) else { break };
                    if side >= ni || away(side) < LIES_ALONG * norm(sf[side]) {
                        break;
                    }
                    found.push([c, f, side]);
                    // the cell beyond it, and the face there that goes on from this one
                    let next = if own[side] == c { nb[side] } else { own[side] };
                    let goes_on = |g: usize| m.mesh.face(g).iter().filter(|p| m.mesh.face(f).contains(p)).count() >= 2;
                    let Some(&g) = m.mesh.cell_faces(next).iter().find(|g| **g < ni && **g != side && **g != f && goes_on(**g)) else { break };
                    (c, f) = (next, g);
                }
            }
        }
        found
    }

    /// The sides that the stream over the `sharp` edges crosses, with the fluxes `carried` through the faces: those of the cells behind an edge, into
    /// which it comes through the face that leans.
    pub(super) fn beyond_edges(&self, sharp: &SharpEdges, carried: &[f64]) -> Crossed {
        let mesh = &self.m.mesh;
        let (own, nb, ends) = (mesh.owner(), mesh.neighbour(), self.ends_at_edges(sharp));
        let behind: std::collections::HashSet<usize> = ends.iter().filter(|[c, f, _]| into(own, *c, *f, carried) > 0.0).map(|[c, ..]| *c).collect();
        let sides: std::collections::BTreeSet<usize> = ends.iter().filter(|[c, ..]| behind.contains(c)).map(|[_, _, side]| *side).collect();
        Crossed::new(self.m.n_cells(), sides.into_iter().flat_map(|f| [[own[f], f], [nb[f], f]]))
    }

    /// The faces of walls that fluid comes to over one of the `sharp` edges in a step of `dt`, with the mass flux `carried` through the faces
    /// and the viscosity `mu` on them.
    pub(super) fn behind_edges(&self, sharp: SharpEdges, carried: &[f64], mu: &[f64], dt: f64) -> Vec<BehindAnEdge> {
        let m = &self.m;
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let mut behind = vec![];
        for (b, over) in sharp {
            let c = own[ni + b];
            let into = |g: usize| into(own, c, g, carried).max(0.0);
            let from: Vec<_> = over.iter().filter(|g| into(**g) > 0.0).map(|&g| (if own[g] == c { nb[g] } else { own[g] }, LENGTHWISE * into(g))).collect();
            if from.is_empty() {
                continue;
            }
            let [along, sides] = self.friction_beside(ni + b, mu);
            let brought: f64 = m.mesh.cell_faces(c).iter().map(|&g| into(g)).sum();
            behind.push(BehindAnEdge { face: b, cell: c, from, all: LENGTHWISE * (along + brought) + sides, keeps: LENGTHWISE * self.rho[c] * m.mesh.cell_volumes()[c] / dt });
        }
        behind
    }

    /// How much more goes through each face of the boundary with the velocity that the cell beside it has from what comes over an edge than with that of the
    /// fluxes `flux` (m³/s): nothing or less, for a wall holds what comes at it, and does not draw what leaves it. `before` are the fluxes of the last
    /// step: fluid that goes faster and faster everywhere has not come over the edge yet, and the pressure turns it round. Empty where there is no edge.
    pub(super) fn over_the_edges(&self, behind: &[BehindAnEdge], flux: &[f64], before: &[f64], halves: &Halves) -> Vec<f64> {
        if behind.is_empty() {
            return vec![];
        }
        let m = &self.m;
        let (ni, sf) = (m.n_internal(), m.mesh.face_areas());
        let mut over = vec![0.0; m.mesh.n_faces() - ni];
        for face in behind {
            let s = sf[ni + face.face];
            let (t, b) = face_sums(m, sf, flux, face.cell, halves.of_fluxes(m, face.cell));
            let Some(sides) = Sides::new(t, TOO_THIN[0]) else { continue };
            let there = dot(sides.up(sides.down(b)), s);
            let (_, b) = face_sums(m, sf, before, face.cell, halves.of_fluxes(m, face.cell));
            let was = dot(sides.up(sides.down(b)), s);
            let brings: f64 = face.from.iter().map(|&(c, comes)| comes * (dot([0, 1, 2].map(|i| self.u[i].cells[c]), s) - there).min(0.0)).sum();
            let comes: f64 = face.from.iter().map(|(_, comes)| comes).sum();
            let far = -brings / comes;
            if far > 0.0 {
                over[face.face] = -comes * far * far / (face.all * far + face.keeps * (there - was).abs());
            }
        }
        over
    }
}

#[cfg(test)]
mod tests {
    use super::super::{FreeSurfaceBc, Settings};
    use super::*;
    use crate::{FvMesh, PatchKind, V3};
    use fluidcraft_mesh::block::hex_faces;
    use fluidcraft_mesh::build::{build, PatchSpec};
    use fluidcraft_mesh::layers::{add_layers, LayerSpec};

    /// Fluid round the edge of a step, in cells of 1 m: 4 by 4 without the 2 by 2 in the corner, with so many `layers` on the step.
    fn step(layers: usize) -> TwoPhase {
        let at = |i: usize, j: usize, k: usize| i + 5 * (j + 5 * k);
        let cells: Vec<_> = (0..16)
            .map(|c| (c % 4, c / 4))
            .filter(|&(i, j)| i > 1 || j > 1)
            .map(|(i, j)| {
                let square = |k: usize| [at(i, j, k), at(i + 1, j, k), at(i + 1, j + 1, k), at(i, j + 1, k)];
                let ([a, b, c, d], [e, f, g, h]) = (square(0), square(1));
                hex_faces(&[a, b, c, d, e, f, g, h])
            })
            .collect();
        // (the four points inside the step belong to no cell)
        let mut used: Vec<usize> = cells.iter().flatten().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        let points = used.iter().map(|p| [(p % 5) as f64, (p / 5 % 5) as f64, (p / 25) as f64]).collect();
        let cells: Vec<Vec<Vec<usize>>> = cells.iter().map(|c| c.iter().map(|f| f.iter().map(|p| used.binary_search(p).unwrap()).collect()).collect()).collect();
        let patches = [PatchSpec::new("step", PatchKind::Wall), PatchSpec::new("far", PatchKind::Wall), PatchSpec::new("flat", PatchKind::Empty)];
        let mesh = build(points, &cells, &patches, |_, p| {
            let all = |on: &dyn Fn(&V3) -> bool| p.iter().all(on);
            if all(&|x| x[2] == 0.0) || all(&|x| x[2] == 1.0) {
                2
            } else {
                usize::from(!all(&|x| x[0] == 2.0 && x[1] <= 2.0) && !all(&|x| x[1] == 2.0 && x[0] <= 2.0))
            }
        })
        .unwrap();
        let mesh = if layers == 0 { mesh } else { add_layers(&mesh, &LayerSpec::new(vec!["step".into()], layers, 0.05, 1.4)).unwrap().0 };
        let still = FreeSurfaceBc::Wall([0.0; 3]);
        let sides = [("step", still.clone()), ("far", still), ("flat", FreeSurfaceBc::Empty)];
        TwoPhase::new(FvMesh::new(mesh), &sides, Settings::default()).unwrap()
    }

    /// The layers on the two sides of the edge meet in faces that lean by 45° on their sides. Where the cells round the edge are squares nothing leans.
    #[test]
    fn layers_meet_at_an_edge_in_faces_that_lean() {
        let none = step(0);
        let sharp = none.behind_sharp_edges();
        assert_eq!(sharp.len(), 2, "{sharp:?}");
        assert!(none.ends_at_edges(&sharp).is_empty());

        let s = step(3);
        let found = s.ends_at_edges(&s.behind_sharp_edges());
        let sf = s.m.mesh.face_areas();
        assert_eq!(found.len(), 6);
        for &[c, f, side] in &found {
            let leans = dot(sf[f], sf[side]).abs() / norm(sf[f]) / norm(sf[side]);
            assert!((leans - std::f64::consts::FRAC_1_SQRT_2).abs() < 0.01, "face {f} leans by {leans}");
            // the cell on its other side lies along the other wall
            assert!(found.iter().any(|&[d, g, other]| g == f && d != c && dot(sf[side], sf[other]).abs() < 0.01 * norm(sf[side]) * norm(sf[other])));
        }
    }

    /// The stream over an edge crosses the ends of the cells behind it. On the sides that it leaves them through the two fluids stand side by
    /// side: air may go through while the water stays, whatever the one density of the cell is. In front of the edge and everywhere else
    /// it is not so.
    #[test]
    fn behind_an_edge_the_fluids_stand_side_by_side() {
        let mut s = step(3);
        s.alpha.cells.fill(0.25);
        s.alpha.update_boundary(&s.m, None);
        s.update_properties();
        let sharp = s.behind_sharp_edges();
        assert!(s.beyond_edges(&sharp, &vec![0.0; s.m.mesh.n_faces()]).cells.is_empty());
        for way in [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]] {
            let carried: Vec<f64> = s.m.mesh.face_areas().iter().map(|area| dot(*area, way)).collect();
            s.crossed = s.beyond_edges(&sharp, &carried);
            let (m, ph, sf) = (&s.m, s.settings.phases, s.m.mesh.face_areas());
            // three cells behind the edge, each with a side to the next one outwards, the last with one to the cell beyond the layers
            let sides: Vec<[usize; 2]> = s.crossed.cells.iter().flat_map(|(c, sides)| sides.iter().map(|f| [*c, *f])).collect();
            assert_eq!(sides.len(), 6, "{sides:?}");
            assert!(sides.iter().all(|&[_, f]| dot(sf[f], way).abs() > 0.99 * norm(sf[f])), "{sides:?} for a stream along {way:?}");
            let halves = s.halves(|_| 1.0);
            let light = 1.0 / (0.25 / ph.rho_water + 0.75 / ph.rho_air);
            for c in 0..m.n_cells() {
                for &f in m.mesh.cell_faces(c) {
                    let (is, side) = (s.rho[c] * halves.moved(m, &s.crossed, c, f), sides.contains(&[c, f]));
                    let right = if side { light } else { s.rho[c] };
                    assert!((is / right - 1.0).abs() < 1e-9, "cell {c}, face {f}: {is} for {right} kg/m³");
                    assert!((halves.half(m, c, f) - 1.0).abs() < 1e-12);
                }
            }
            // what friction alone holds is one body
            let held = s.halves(|_| 0.0);
            assert!(sides.iter().all(|&[c, f]| held.moved(m, &s.crossed, c, f) == 1.0));
        }
    }
}
