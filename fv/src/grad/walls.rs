// SPDX-License-Identifier: AGPL-3.0-or-later
//! The slopes of the velocity beside no-slip walls, for taking it from the centres of the cells to their faces.
//!
//! The slope in a cell on a wall is made with the speed of the wall as well as with those of the cells around. A wall layer much
//! thinner than the cell says nothing about the cell: the velocity falls to that of the wall within a hair of it, and a
//! slope that counts the fall takes the velocity far past what there is anywhere near. A tetrahedron or a triangle on a wall has no
//! top. All of its sides start at the wall and lean over it; their centres are further out than that of the cell, a third or half as
//! far again, and the fluid went through them by as much too fast, into the next cells, whose speed grew: air at 4 m/s in a duct of
//! tetrahedra with walls came to 84 m/s and more. In a cell of a layer that lies along the wall little comes of it as long as the flow
//! goes along the wall too: its sides have their centres as far from the wall as its own, and next to nothing goes through its top. But
//! where the flow meets the wall or leaves it, a scheme that takes the velocity to the top with the slope of the cell ([`super::extrapolates`])
//! sends on one and a half times the speed that the cell has: water going round at up to 1 m/s in a square box 1 m wide was off by
//! 0.2 m/s in the cells along the walls after half a second.
//!
//! In such cells ([`LeaningCells`]) what the cells around foretell for the wall is held against the wall's own speed, along the
//! wall. Where they say the same, the layer is resolved and the slope stays as it is: a linear velocity is exact, and one that
//! bends is taken to the faces to the same order. Where the change on the way to the wall is more than they foretell, which is r < 1 times as much,
//! it counts for less.
//!
//! * In a cell without a top it counts with r². (The mean of van Leer's limiter, 2r/(1 + r), and r itself let through enough for
//!   the tetrahedra of a duct to run away; r² and r⁴ hold, and give the same flow.)
//! * In a cell with one it counts in full down to r = 1/3, and with 3r below. The slope is then at most twice that to the cell above, and among
//!   even cells takes the velocity no further on the way to the top than what that cell has. A friction layer that is one cell thick has an r of
//!   0.2 to 0.4, and needs about that slope. The force on the floor of a channel with a bump, 9 cells high and with a Reynolds number of 100, is
//!   0.7 % off with this and was 6 % off with r². The drag of a ridge in a turbulent wind is 4 % off on 24 × 9 cells, and 13 % without a rule.
//! * Where the velocity is at its largest in the cell itself, as in a jet along the wall, the cells around foretell a change the other way, r < 0. There
//!   it counts with −2r. Among even cells the velocity on the top is then that of the cell, until the cell above goes the other way.
//!   The age of the air in a room with a jet along its ceiling, on 12 × 10 cells, is 0.11 of the time that the air stays off with this,
//!   0.15 where such a wall does not count, and 0.30 without a rule. The box of water keeps to 0.003 m/s.
//!
//! What goes through the wall, nothing, always counts: it is as true at the sides of the cell as on the wall.
//!
//! In one flow coarse cells were nearer without the rule: a box whose lid drags its water round, with a Reynolds number of 1000. The water that comes back
//! over the floor has 0.70, 0.92 and 0.98 of its right speed on 16, 32 and 64 cells each way, and had 0.81, 0.97 and 0.99 up to 0.14.0. Where it leaves
//! the lid, at the corner, the slope that counts the lid in full took its speed far past zero. That gave the flow what it loses on coarse cells
//! elsewhere. Beside a solution on 256 × 256 cells, what goes through the tops of the cells on the walls is off by 0.04 of the
//! lid's speed with the rule and by 0.13 without.
//!
//! A scheme that weighs the slope of the cell against its neighbour's ([`crate::ops::Convection::LimitedLinear`]) does not go past either, and
//! takes the mean of the two where the slope is steep. There the rule holds in the cells without a top alone: a smaller slope in the others would
//! turn the mean into the value upstream.

use super::{factors_of, share_of};
use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use std::sync::Arc;

/// A cell has a top over a wall face when those of its faces that do not touch that face cover this share of it. They cover
/// nothing of it on tetrahedra, on triangles, and on the wedges that a layer ends with, and from a third to all of it on every other
/// cell of the meshes that FluidCraft makes, layers round a curved part included.
const TOP: f64 = 0.25;

/// What a patch is to the fluid beside it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Side {
    /// The fluid goes through it.
    Open,
    /// Nothing goes through it, and it holds nothing back: a mirror, a wall without friction.
    Closed,
    /// A wall that the fluid sticks to.
    Wall,
    /// The front or back of a 2D mesh.
    Empty,
}

/// The leaning cells of `m`, whose patches are `sides`, and with `tops` all others on walls too. They are kept with the mesh until its
/// points move.
pub(crate) fn leaning_cells(m: &FvMesh, sides: &[Side], tops: bool) -> Arc<LeaningCells> {
    if let Some((_, _, found)) = m.lsq.lock().unwrap_or_else(|e| e.into_inner()).leaning.iter().find(|(of, with, _)| of == sides && *with == tops) {
        return found.clone();
    }
    // (`find` makes slopes, which take the lock themselves)
    let found = Arc::new(LeaningCells::find(m, sides, tops));
    let mut cache = m.lsq.lock().unwrap_or_else(|e| e.into_inner());
    if cache.leaning.len() >= 4 {
        cache.leaning.remove(0);
    }
    cache.leaning.push((sides.to_vec(), tops, found.clone()));
    found
}

/// The change of the velocity on the way to the wall counts in full in a cell with a top as long as it is no more than this many times what the
/// cells around foretell.
pub(crate) const STEEP: f64 = 3.0;

/// The same where the cells around foretell a change the other way.
pub(crate) const TURNS: f64 = 2.0;

/// The cells on no-slip walls without a top ([`TOP`]), whose sides lean over the wall, or all cells on such walls, and what is needed of
/// their walls. It goes by the mesh alone.
#[derive(Clone, Debug, Default)]
pub(crate) struct LeaningCells {
    cells: Vec<usize>,
    /// Where the walls of each cell begin in `walls`, and at the end how many there are.
    first: Vec<usize>,
    walls: Vec<Wall>,
}

/// A wall face of a leaning cell.
#[derive(Clone, Copy, Debug)]
struct Wall {
    /// Its number among the boundary faces.
    b: usize,
    /// What a unit of change from the cell to the wall adds to the slope in the cell.
    share: V3,
    /// The way from the centre of the cell to the wall.
    way: V3,
    /// The unit normal of the wall.
    normal: V3,
    /// How much of a unit of change on the wall its own slope takes to it: `share · way`, with the shares of the cell's other faces
    /// on the same plane.
    own: f64,
    /// Whether the cell leans over a wall of its.
    leans: bool,
}

impl Wall {
    /// How much of the change on the way to the wall counts, where the cells around foretell `r` times as much.
    fn counts(&self, r: f64) -> f64 {
        if self.leans {
            r.max(0.0).powi(2)
        } else if r < 0.0 {
            (-TURNS * r).min(1.0)
        } else {
            (STEEP * r).min(1.0)
        }
    }
}

/// Two wall faces of a cell are on one plane, and change the velocity alike, when the cosine between their normals is above this.
const ONE_PLANE: f64 = 0.9;

impl LeaningCells {
    fn find(m: &FvMesh, sides: &[Side], tops: bool) -> LeaningCells {
        let (own, ni, sf) = (m.mesh.owner(), m.n_internal(), m.mesh.face_areas());
        let on_walls = m.mesh.patches().iter().zip(sides).filter(|(_, s)| **s == Side::Wall).flat_map(|(p, _)| p.faces());
        let mut faces: Vec<(usize, usize)> = on_walls.map(|f| (own[f], f)).collect();
        faces.sort_unstable();
        let mut found = LeaningCells { first: vec![0], ..Default::default() };
        let mut fac = None;
        for walls in faces.chunk_by(|a, b| a.0 == b.0) {
            let c = walls[0].0;
            let leans = !walls.iter().all(|&(_, w)| has_a_top(m, c, w));
            if !tops && !leans {
                continue;
            }
            let fac = fac.get_or_insert_with(|| factors_of(m, sides.iter().map(|s| *s == Side::Empty).collect()));
            let begin = found.walls.len();
            for &(_, w) in walls {
                let a = norm(sf[w]);
                found.walls.push(Wall { b: w - ni, share: share_of(m, fac, w), way: m.delta[w], normal: sf[w].map(|x| x / a), own: 0.0, leans });
            }
            let of_cell = &mut found.walls[begin..];
            for k in 0..of_cell.len() {
                let (way, normal) = (of_cell[k].way, of_cell[k].normal);
                of_cell[k].own = of_cell.iter().filter(|w| dot(w.normal, normal) > ONE_PLANE).map(|w| dot(w.share, way)).sum();
            }
            found.cells.push(c);
            found.first.push(found.walls.len());
        }
        found
    }

    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// How many cells lean.
    #[cfg(feature = "gpu")]
    pub fn len(&self) -> usize {
        self.cells.len()
    }

    /// For the graphics card: the cells, where the walls of each begin (one more) and the walls' boundary faces in one list, and eleven
    /// planes of the walls: the share, the way, the normal, `own`, and 1 where the cell leans.
    #[cfg(feature = "gpu")]
    pub fn tables(&self) -> (Vec<u32>, Vec<f64>) {
        let index = self.cells.iter().chain(&self.first).copied().chain(self.walls.iter().map(|w| w.b)).map(|i| i as u32).collect();
        let vectors = [|w: &Wall| w.share, |w: &Wall| w.way, |w: &Wall| w.normal];
        let mut planes: Vec<f64> = vectors.iter().flat_map(|of| (0..3).flat_map(move |i| self.walls.iter().map(move |w| of(w)[i]))).collect();
        planes.extend(self.walls.iter().map(|w| w.own).chain(self.walls.iter().map(|w| f64::from(u8::from(w.leans)))));
        (index, planes)
    }

    /// Correct the slopes `g` of the velocity `u` in the leaning cells, `g[i]` those of its component `i`.
    pub fn correct(&self, u: &[ScalarField], g: &mut [Vec<V3>]) {
        let slopes: Vec<[V3; 3]> = crate::team::map(self.cells.len(), crate::par::MIN_LEN, |k| {
            let (c, walls) = (self.cells[k], &self.walls[self.first[k]..self.first[k + 1]]);
            // how much the velocity along the wall changes on the way to it
            let change = |w: &Wall| {
                let mut d = [0.0; 3];
                d.iter_mut().zip(u).for_each(|(d, u)| *d = u.boundary[w.b] - u.cells[c]);
                let through = dot(d, w.normal);
                [0, 1, 2].map(|i| d[i] - through * w.normal[i])
            };
            // the slope that the cells around give without the walls
            let mut bare = [[0.0; 3]; 3];
            bare.iter_mut().zip(g.iter()).for_each(|(s, g)| *s = g[c]);
            let add = |slope: &mut [V3; 3], w: &Wall, d: V3, by: f64| (0..3).for_each(|i| (0..3).for_each(|j| slope[i][j] += w.share[j] * d[i] * by));
            walls.iter().for_each(|w| add(&mut bare, w, change(w), -1.0));
            let mut slope = bare;
            for w in walls {
                let d = change(w);
                let size = dot(d, d);
                // (nothing to say, or no other cell that could say it)
                if size == 0.0 || 1.0 - w.own < 1e-9 {
                    continue;
                }
                // The fit without the wall. Its matrix still has the wall in it, which makes what it says at the wall too small
                // by the wall's own part of it (Sherman and Morrison 1950, Ann. Math. Stat. 21, 124–127).
                let foretold = (0..3).map(|i| dot(bare[i], w.way) * d[i]).sum::<f64>() / (1.0 - w.own);
                let r = (foretold / size).min(1.0);
                add(&mut slope, w, d, w.counts(r));
            }
            slope
        });
        for (&c, s) in self.cells.iter().zip(&slopes) {
            g.iter_mut().zip(s).for_each(|(g, s)| g[c] = *s);
        }
    }
}

/// Whether cell `c` has a top over its face `w` ([`TOP`]).
pub(super) fn has_a_top(m: &FvMesh, c: usize, w: usize) -> bool {
    let (sf, on_wall) = (m.mesh.face_areas(), m.mesh.face(w));
    let area = dot(sf[w], sf[w]);
    let out = |f: usize| if m.mesh.owner()[f] == c { 1.0 } else { -1.0 };
    let covered: f64 = m
        .mesh
        .cell_faces(c)
        .iter()
        // (a face of a periodic pair has the points of its other side: it is one of the cell's sides)
        .filter(|&&f| m.mesh.coupled_face(f).is_none() && !m.mesh.face(f).iter().any(|p| on_wall.contains(p)))
        .map(|&f| (-out(f) * out(w) * dot(sf[f], sf[w])).max(0.0))
        .sum();
    covered > TOP * area
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use crate::grad::least_squares;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::PatchKind;

    /// A box of cells of `shape` over a floor that the fluid sticks to, open on its other sides.
    fn over_a_floor(shape: CellShape) -> (FvMesh, Vec<Side>) {
        let m = FvMesh::new(BlockMesh::new([6, 5, 4], [0.0; 3], [1.2, 1.0, 0.8]).shape(shape).distort(0.1).side(4, "floor", PatchKind::Wall).build().unwrap());
        let sides = m.mesh.patches().iter().map(|p| if p.name == "floor" { Side::Wall } else { Side::Open }).collect();
        (m, sides)
    }

    /// The velocity `at` in the cells and on the faces of the open sides, `floor` on the floor, and its least-squares slopes.
    fn flow(m: &FvMesh, sides: &[Side], at: impl Fn(V3) -> V3, floor: V3) -> (Vec<ScalarField>, Vec<Vec<V3>>) {
        let ni = m.n_internal();
        let u: Vec<ScalarField> = (0..3)
            .map(|i| {
                let mut s = ScalarField::uniform(m, "u", 0.0, Bc::Fixed);
                s.cells = m.mesh.cell_centres().iter().map(|x| at(*x)[i]).collect();
                s.boundary = (ni..m.mesh.n_faces()).map(|f| if sides[m.face_patch[f - ni]] == Side::Wall { floor[i] } else { at(m.mesh.face_centres()[f])[i] }).collect();
                s
            })
            .collect();
        let g = u.iter().map(|u| least_squares(m, u)).collect();
        (u, g)
    }

    fn furthest(a: &[Vec<V3>], b: &[Vec<V3>]) -> f64 {
        a.iter().flatten().zip(b.iter().flatten()).flat_map(|(a, b)| (0..3).map(|i| (a[i] - b[i]).abs())).fold(0.0, f64::max)
    }

    /// The cells on the floor that do not have a top, and with `tops` all of them.
    #[test]
    fn only_the_cells_without_a_top_lean() {
        for (shape, some) in [(CellShape::Hex, false), (CellShape::Prism, false), (CellShape::Poly, false), (CellShape::Tet, true)] {
            let (m, sides) = over_a_floor(shape);
            let found = leaning_cells(&m, &sides, false);
            let on_floor = m.mesh.patches().iter().find(|p| p.name == "floor").unwrap().faces().len();
            assert_eq!(found.cells.len(), if some { on_floor } else { 0 }, "{shape:?}: {} cells", m.n_cells());
            assert_eq!(leaning_cells(&m, &sides, true).walls.len(), on_floor);
            // without a wall that holds the fluid back there is nothing to look at
            let free: Vec<Side> = sides.iter().map(|s| if *s == Side::Wall { Side::Closed } else { *s }).collect();
            assert!(leaning_cells(&m, &free, true).is_empty());
            // and what was found is kept, for each set of sides
            assert!(Arc::ptr_eq(&found, &leaning_cells(&m, &sides, false)));
        }
        // however flat the cells are: prisms on their rectangular sides
        for depth in [1.0, 0.1, 0.01] {
            let flat = BlockMesh::new([6, 4, 4], [0.0; 3], [1.2, 0.8 * depth, 0.8]).shape(CellShape::Prism);
            let m = FvMesh::new(flat.side(2, "wall", PatchKind::Wall).build().unwrap());
            let sides: Vec<Side> = m.mesh.patches().iter().map(|p| if p.name == "wall" { Side::Wall } else { Side::Open }).collect();
            let on_wall = m.mesh.patches().iter().find(|p| p.name == "wall").unwrap().faces().len();
            assert_eq!(leaning_cells(&m, &sides, false).cells.len(), on_wall);
        }
    }

    /// Cells without a top over the floor, and cells with one.
    const EITHER: [CellShape; 3] = [CellShape::Tet, CellShape::Hex, CellShape::Poly];

    /// A layer that the cells resolve keeps its slopes: a velocity that rises evenly from the floor, along it and across.
    #[test]
    fn a_velocity_that_rises_evenly_from_the_wall_keeps_its_slopes() {
        for shape in EITHER {
            let (m, sides) = over_a_floor(shape);
            let (u, full) = flow(&m, &sides, |x| [3.0 * x[2], -2.0 * x[2], 0.7 * x[2]], [0.0; 3]);
            let mut g = full.clone();
            leaning_cells(&m, &sides, true).correct(&u, &mut g);
            assert!(furthest(&g, &full) < 1e-12, "{shape:?}: {:e}", furthest(&g, &full));
        }
    }

    /// A stream that slips over the floor on a layer too thin to see has no slope, and the floor's speed gives it none. What the
    /// stream has of speed into the floor is stopped by it, seen or not.
    #[test]
    fn a_layer_too_thin_to_see_gives_the_stream_above_it_no_slope() {
        for shape in EITHER {
            let (m, sides) = over_a_floor(shape);
            let found = leaning_cells(&m, &sides, true);
            let (u, mut g) = flow(&m, &sides, |_| [4.0, 1.0, 0.0], [0.0; 3]);
            let steep = |g: &[Vec<V3>], c: usize| g.iter().flat_map(|g| g[c]).fold(0.0f64, |a, x| a.max(x.abs()));
            assert!(found.cells.iter().all(|&c| steep(&g, c) > 5.0), "{shape:?}: the slopes that count the floor in full are not steep");
            found.correct(&u, &mut g);
            let left = found.cells.iter().map(|&c| steep(&g, c)).fold(0.0, f64::max);
            assert!(left < 1e-12, "{shape:?}: {left:e}");
            // a floor that goes along with the stream changes nothing
            let (u, full) = flow(&m, &sides, |_| [4.0, 1.0, 0.0], [4.0, 1.0, 0.0]);
            let mut g = full.clone();
            found.correct(&u, &mut g);
            assert_eq!(furthest(&g, &full), 0.0);
            // straight at the floor
            let (u, full) = flow(&m, &sides, |_| [0.0, 0.0, -2.0], [0.0; 3]);
            let mut g = full.clone();
            found.correct(&u, &mut g);
            assert!(furthest(&g, &full) < 1e-12);
        }
    }

    /// Between the two the floor's change of the velocity counts by how much of it the cells above foretell, r: with r² without a
    /// top, and with one in full down to a third. Under a stream that rises evenly from `slip` at the floor they foretell h where the change is
    /// h + slip. Under one that falls from it they foretell the opposite, r < 0: that counts with −2r where the cell has a top.
    #[test]
    fn the_floor_counts_by_how_well_the_cells_above_foretell_it() {
        let streams = [(1.0, 0.0), (1.0, 0.05), (1.0, 0.15), (1.0, 0.5), (1.0, 8.0), (-1.0, 0.2), (-1.0, 0.4), (-1.0, 8.0)];
        for (shape, (rise, slip)) in EITHER.iter().flat_map(|s| streams.map(|stream| (*s, stream))) {
            let (m, sides) = over_a_floor(shape);
            let found = leaning_cells(&m, &sides, true);
            let (u, full) = flow(&m, &sides, |x| [rise * x[2] + slip, 0.0, 0.0], [0.0; 3]);
            let mut g = full.clone();
            found.correct(&u, &mut g);
            // without a change on the way to the floor
            let mut still = u.clone();
            (m.n_internal()..m.mesh.n_faces())
                .filter(|f| sides[m.face_patch[f - m.n_internal()]] == Side::Wall)
                .for_each(|f| still[0].boundary[f - m.n_internal()] = u[0].cells[m.mesh.owner()[f]]);
            let without = least_squares(&m, &still[0]);
            for &c in &found.cells {
                let h = m.mesh.cell_centres()[c][2];
                let share = (g[0][c][2] - without[c][2]) / (full[0][c][2] - without[c][2]);
                let r = rise * h / (rise * h + slip);
                let counts = if shape == CellShape::Tet { r.max(0.0).powi(2) } else { (3.0 * r).max(-2.0 * r).min(1.0) };
                assert!((share - counts).abs() < 1e-9, "{shape:?}: rise {rise}, slip {slip}, cell {c} at {h}: {share}, not {counts}");
            }
        }
    }
}
