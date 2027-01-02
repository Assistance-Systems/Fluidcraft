// SPDX-License-Identifier: AGPL-3.0-or-later
//! The slopes in the thin cells of a layer that bends or has leaning sides, for taking a value from the centres of the cells to their
//! faces.
//!
//! Round a curved wall the cells of a layer are many times as wide as they are thick, and each lies askew to the next. The
//! centre of the cell beside is off the cell's own plane by ten or twenty of its thicknesses. The slope of [`least_squares`] is made
//! with straight lines from centre to centre, so for it the cell beside lies far out from the wall, where the fluid is many
//! times as fast. What changes across the layers it takes for a change along them, and the value goes to the sides of
//! the cell up to thousands of times too far ([`FvMesh::overreaching`]). Where the layers lie flat but the sides of their cells lean, or
//! the cells are uneven, the face beside is off the plane instead, and it goes the same way.
//!
//! Until 2026-12-26 such a slope was held back by the values round the cell (Barth and Jespersen). That keeps the value within
//! bounds, but the limiter takes hold in one iteration and lets go in the next: the thinnest cells round a wing and a
//! ball swung by 2 to 3 m/s from one iteration to the next in a wind of 30 m/s, for as long as the run went on.
//!
//! The cells of a layer belong together along it, however it bends, as those of a flat and even one do. So in the thin cells of such a
//! layer ([`BentLayers`])
//!
//! * the slope along the layer is made of the values on the sides of the cell, Σ φ_f S_f / V. A side counts for as much as it is wide, no matter
//!   how far off the plane the cell behind it lies, and none can count more than half. In a layer of boxes that lies flat it
//!   is the least-squares slope;
//! * the wall and the lid say nothing in it. In coarse cells on something round they lean on each other by a degree or two, and the velocity is nothing on the wall:
//!   where a cell is thirty times as wide as it is thick, a wall that leans by one degree took a quarter of its speed from one side and gave it to the other;
//! * but where they lean the sides alone do not close round the cell. What is missing gets the mean of the values on the sides, and not the cell's own. In flat cells that
//!   are crooked much of what comes along the layer comes through a lid, or through a side that lies so flat that it passes for one. With its own value there such a cell
//!   went by those it sends to alone, and noise in an even stream grew on 23 of 96 such meshes;
//! * the slope across the layer, along the normal of the widest face, stays that of the least squares, which there is as good as in a
//!   flat layer: it is made by the cells over and under;
//! * through a side of the cell the way to the face, or to the next centre, goes along the layer only
//!   ([`BentLayers::way`]): the next cell is as far from the wall. Through the top and the bottom it goes all the way.
//!
//! Such a slope needs no limiter. A slope along the layer by least squares to the cells beside, with the ways between the centres along the
//! layer only, is exact on layers of prisms too, but the shares of the cells in it have no such bounds: with it the flow
//! round the ball and the wing ran away.
//!
//! Where the wall turns sharply away from the fluid the layers on the two sides are not one, and have rules of their own ([`super::edges`]).
//!
//! [`least_squares`]: super::least_squares

use super::edges::Edges;
use super::walls::has_a_top;
use crate::field::{Bc, ScalarField};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm, sub};
use fluidcraft_mesh::PatchKind;

/// A cell is thin when it is less than this many times as thick as it is wide.
const THIN: f64 = 0.25;
/// A layer bends at a cell when the centre of a cell beside it lies off its plane by more than this many of its thicknesses. (On the ball
/// 0.1 and 0.5 give the same flow, and with 1 its cells swung again, by 0.1 m/s.)
const BENT: f64 = 0.25;
/// A face is a side of a layer when the cosine between its normal and that of the widest face is at most this: 45 degrees. At a sharp edge a
/// side leans more, but then it covers less of the layer than a lid does ([`LID`]).
pub(crate) const SIDE: f64 = std::f64::consts::FRAC_1_SQRT_2;
/// A face covers at least this share of the widest one, seen along the normal of that, or it is a side of the layer however far it leans. (A lid
/// that is divided in four between the cells over it has a quarter in each part, and a side of a thin cell a hundredth or so.)
///
/// Until 2026-12-31 the angle alone said so. Where a wall face lies folded over a sharp edge the sides of the thin cell on it have their centres off
/// its plane by hundreds of its thicknesses, and one that leaned by 47° got a velocity that rose across the layer for all that way: a car
/// with five layers of 0.2 mm in all under cells of 53 mm was lost in 31 iterations. No lid lies further off the plane than the cell is thick.
const LID: f64 = 0.2;
/// A side of a thin prism leans when it stands by more than 30 degrees off upright on the triangle that the prism lies on: the sine of that angle. (With 64 degrees noise still
/// grew by 15 % in an iteration in a pile whose points were moved at random. In the smooth layers on a curved wall the sides lean by a few degrees.)
const SIDE_LEANS: f64 = 0.5;
/// Two sides of a cell make it a thin wedge where the cosine of the angle between them is at least this: 37 degrees, so ten and more round an axis.
const SHARP: f64 = 0.8;
/// So many wedges beside each other that meet in one edge go round an axis. (Two do at the end of a row of flat triangles whose corners do not lie straight.)
const ROUND: usize = 4;

/// The thin cells of layers that bend, or whose sides lean so far that they overreach ([`FvMesh::overreaching`]).
#[derive(Clone, Debug)]
pub(crate) struct BentLayers {
    /// Per cell the unit normal of its widest face, which the layer lies across; zero in the cells that are in no such layer.
    across: Vec<V3>,
    /// Per cell the least area that a lid of it has, seen along that normal ([`LID`]); zero in the cells that are in no such layer.
    lids: Vec<f64>,
    /// The sharp edges of the walls under them, if there are any.
    edges: Option<Edges>,
}

impl BentLayers {
    /// Those of `m`, `None` where there are none. They go by the mesh alone.
    pub(crate) fn find(m: &FvMesh) -> Option<BentLayers> {
        let of = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| normal_of(m, c).unwrap_or(([0.0; 3], 0.0)));
        let (across, lids): (Vec<V3>, Vec<f64>) = of.into_iter().unzip();
        let mut layers = across.iter().any(|n| *n != [0.0; 3]).then_some(BentLayers { across, lids, edges: None })?;
        layers.edges = Edges::find(m, &layers);
        Some(layers)
    }

    /// Per cell the unit normal that the layer lies across and the least area of a lid, seen along it; zero in the cells that are in no such layer.
    #[cfg(feature = "gpu")]
    pub(crate) fn across(&self) -> (&[V3], &[f64]) {
        (&self.across, &self.lids)
    }

    /// Whether the cell `c` lies in one of them.
    pub(crate) fn holds(&self, c: usize) -> bool {
        self.across[c] != [0.0; 3]
    }

    /// The unit normal that the layer lies across in the cell `c`, zero where that lies in no such layer.
    pub(super) fn normal(&self, c: usize) -> V3 {
        self.across[c]
    }

    /// The sharp edges of the walls under these layers, if there are any.
    pub(crate) fn edges(&self) -> Option<&Edges> {
        self.edges.as_ref()
    }

    /// Whether the cell `c` lies in one of them and the face `f` is a side of it, where its layer goes on.
    pub(crate) fn has_side(&self, m: &FvMesh, f: usize, c: usize) -> bool {
        self.holds(c) && is_side(m.area_seen_by(f, c), self.across[c], self.lids[c])
    }

    /// The way `v` from the centre of the cell `c` to its inner face `f`, or to the centre behind it, as the slopes of these layers go it:
    /// along the layer only through the sides of its cells.
    pub(crate) fn way(&self, m: &FvMesh, f: usize, c: usize, v: V3) -> V3 {
        if !self.has_side(m, f, c) {
            return v;
        }
        let n = self.across[c];
        let off = dot(v, n);
        [0, 1, 2].map(|k| v[k] - off * n[k])
    }

    /// The slope of `phi` in the cell `c`, which lies in one of them, where `g` is that of the least squares: along the layer what its sides say against their mean. `beyond(f, o)`
    /// is the value in the cell `o` behind the inner face `f`, as `c` sees it. Over a sharp edge the cell sees nothing but its own.
    pub(crate) fn slope(&self, m: &FvMesh, phi: &ScalarField, g: V3, c: usize, beyond: impl Fn(usize, usize) -> f64) -> V3 {
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let (n, vol) = (self.across[c], m.mesh.cell_volumes()[c]);
        // what the sides say of how much more there is than in the cell, and how far they are from closing round it
        let (mut says, mut open, mut mean, mut all) = ([0.0; 3], [0.0; 3], 0.0, 0.0);
        for &f in m.mesh.cell_faces(c).iter().filter(|f| self.has_side(m, **f, c)) {
            let mine = own[f] == c;
            let more = match mine {
                _ if f >= ni && *phi.bc_of(m, f) == Bc::Empty => continue,
                _ if f >= ni => phi.boundary[f - ni] - phi.cells[c],
                _ if self.edges.as_ref().is_some_and(|e| e.goes_over(f)) => 0.0,
                true => (1.0 - m.weight[f]) * (beyond(f, nb[f]) - phi.cells[c]),
                false => m.weight[f] * (beyond(f, own[f]) - phi.cells[c]),
            };
            let (a, out) = (m.area_seen_by(f, c), if mine { 1.0 } else { -1.0 });
            let off = dot(a, n);
            let a = [0, 1, 2].map(|k| out * (a[k] - off * n[k]));
            let wide = norm(a);
            (0..3).for_each(|k| (says[k], open[k]) = (says[k] + more * a[k], open[k] + a[k]));
            (mean, all) = (mean + wide * more, all + wide);
        }
        let (mean, off) = (if all > 0.0 { mean / all } else { 0.0 }, dot(g, n));
        [0, 1, 2].map(|k| (says[k] - mean * open[k]) / vol + off * n[k])
    }

    /// How thick the cell `c`, which lies in one of them, is over its length along the layer: twice the way from its centre to its side `f`, straight to that.
    pub(super) fn thickness_over_length(&self, m: &FvMesh, f: usize, c: usize) -> f64 {
        let n = self.across[c];
        let along = |v: V3| [0, 1, 2].map(|k| v[k] - dot(v, n) * n[k]);
        let (way, out) = (along(sub(m.mesh.face_centres()[f], m.mesh.cell_centres()[c])), along(m.area_seen_by(f, c)));
        let length = 2.0 * dot(way, out).abs() / norm(out).max(f64::MIN_POSITIVE);
        thin(m, c).map_or(f64::INFINITY, |(_, thick)| thick / length)
    }

    /// The slope in the cell `c`, which lies in one of them, of a field that has `over(f)` more on its face `f` than in the cell, along the normal that the face has: what
    /// these say along the layer, and across it what `g` says.
    pub(super) fn by_faces(&self, m: &FvMesh, g: V3, c: usize, over: impl Fn(usize) -> f64) -> V3 {
        let (n, vol) = (self.across[c], m.mesh.cell_volumes()[c]);
        let mut s = [0.0; 3];
        for &f in m.mesh.cell_faces(c) {
            let (over, a) = (over(f), m.area_seen_by(f, c));
            (0..3).for_each(|k| s[k] += over * a[k] / vol);
        }
        let off = dot(g, n) - dot(s, n);
        [0, 1, 2].map(|k| s[k] + off * n[k])
    }
}

/// The widest face of the cell `c`, and how thick the cell is behind it, if it is thin ([`THIN`]).
pub(super) fn thin(m: &FvMesh, c: usize) -> Option<(usize, f64)> {
    let (faces, sf, ni) = (m.mesh.cell_faces(c), m.mesh.face_areas(), m.n_internal());
    let empty = |f: usize| f >= ni && m.boundary_kind(f) == PatchKind::Empty;
    let wide = faces.iter().copied().filter(|&f| !empty(f)).max_by(|a, b| dot(sf[*a], sf[*a]).total_cmp(&dot(sf[*b], sf[*b])))?;
    let (area, volume) = (norm(sf[wide]), m.mesh.cell_volumes()[c]);
    // in a 2D mesh a cell is as wide as that face is long, however deep the mesh is
    let width = faces.iter().find(|&&f| empty(f)).map_or(area.sqrt(), |&f| area * norm(sf[f]) / volume);
    let thick = volume / area;
    (thick < THIN * width).then_some((wide, thick))
}

/// The thin cells with six faces or more, as boxes have (in a 2D mesh the empty sides are two of them), whether their layer bends or
/// not, the thin prisms on triangles whose sides lean ([`leans_on_a_triangle`]), and the thin wedges [`round_an_axis`]. `None` where there are none. See
/// [`FvMesh::thin_boxes`].
pub(crate) fn thin_boxes(m: &FvMesh) -> Option<Vec<bool>> {
    let marks = crate::team::map(m.n_cells(), crate::par::MIN_LEN, |c| match m.mesh.cell_faces(c).len() {
        0..=4 => false,
        5 => leans_on_a_triangle(m, c) || round_an_axis(m, c),
        _ => thin(m, c).is_some(),
    });
    marks.contains(&true).then_some(marks)
}

/// Whether the cell `c` is a thin prism that lies on one of its two triangles, as those in the layers on a wall of triangles do, and has a side that leans
/// ([`SIDE_LEANS`]). (The flat triangles of a 2D mesh lie on one of their other sides.)
///
/// Where the wall folds the sides of such a prism lean by many times its thickness, as those of a box do there. On the side of a car that folded by 24 degrees, under
/// layers of 0.1 mm on triangles of 10 and 20 mm, noise in air at rest grew by 23 to 31 % in every iteration with the force through the faces, in each of 60 pieces
/// cut out of the mesh there, and a run on 668 000 cells was lost in 20 iterations. By the slope the noise dies out.
///
/// Where its sides stand upright a prism is better off with the force through its faces. A triangle has no face opposite another, so what the flow carries through the
/// three sides comes out a little wrong one way, and in the next triangle the other way. What the pressure does on the same sides is off by as much and the two cancel. With the
/// slopes in all thin prisms water round a cylinder was off by 0.014 of 1 m/s, and is by 0.005 so (`tests/flows_with_an_answer.rs`).
fn leans_on_a_triangle(m: &FvMesh, c: usize) -> bool {
    let (faces, sf) = (m.mesh.cell_faces(c), m.mesh.face_areas());
    let triangle = |f: usize| m.mesh.face(f).len() == 3;
    let Some((lid, _)) = thin(m, c).filter(|(wide, _)| triangle(*wide)) else { return false };
    let leans = |f: usize| dot(sf[f], sf[lid]).abs() > SIDE_LEANS * norm(sf[f]) * norm(sf[lid]);
    faces.iter().filter(|f| triangle(**f)).count() == 2 && faces.iter().any(|&f| !triangle(f) && leans(f))
}

/// Whether the cell `c` is a thin wedge among others that all meet in one edge, as the innermost cells round an axis do: boxes like those outside them, whose
/// inner side has shrunk to nothing. Flat triangles are wedges too, but the next one has its edge at the other end.
///
/// The middles of the two sides of a wedge lie nearer to the axis than its own centre. What the pressure does on them pushes the fluid in the wedge harder than it
/// pushes the fluid through them, by a third and more. Pushed that way, still water in a round tank with 288 cells round the axis got a thousand times as much
/// noise in 60 iterations, and with 96 none. The fan FAN-01 was lost on 355 000 cells, and ran on 120 000. Pushed by the slope the noise dies out with any number.
/// Shorter steps of the pressure, a smaller coefficient in its equation, cure still water as well, but not a fluid that goes round the axis in large steps: there what
/// goes through the sides is made of the push itself, and the noise grows however short the pressure's steps are.
fn round_an_axis(m: &FvMesh, c: usize) -> bool {
    let Some((edge, sides)) = wedge(m, c) else { return false };
    // how many cells behind a side meet in the edge too, one after the other, up to [`ROUND`]; `None` where the first does not
    let behind = |side: usize| {
        let (mut cell, mut side) = (c, side);
        for n in 0..ROUND {
            if side >= m.n_internal() {
                return Some(n);
            }
            if m.mesh.coupled_face(side).is_some() {
                return Some(ROUND);
            }
            cell = if m.mesh.owner()[side] == cell { m.mesh.neighbour()[side] } else { m.mesh.owner()[side] };
            match wedge(m, cell) {
                Some((e, [a, b])) if e == edge => side = if a == side { b } else { a },
                _ => return (n > 0).then_some(n),
            }
        }
        Some(ROUND)
    };
    matches!(sides.map(behind), [Some(a), Some(b)] if 1 + a + b >= ROUND)
}

/// The edge in which two sides of the cell `c` meet at a sharp angle ([`SHARP`]), by its points, and the two sides. `None` where it is no wedge: one has five faces, its
/// two sides are about as long as each other, and the edge goes straight through it from lid to lid, the two faces with three corners. (A flat triangle that leans has
/// a second sharp corner, between its longest side and its shortest. A thin prism on a wall whose sides lean has sharp corners all round.)
fn wedge(m: &FvMesh, c: usize) -> Option<([usize; 2], [usize; 2])> {
    let faces = m.mesh.cell_faces(c);
    if faces.len() != 5 {
        return None;
    }
    let out = |f: usize| m.area_seen_by(f, c).map(|x| if m.mesh.owner()[f] == c { x } else { -x });
    let straight = |p: usize, q: usize| {
        let (a, b) = (m.mesh.points()[p], m.mesh.points()[q]);
        let edge = [0, 1, 2].map(|k| b[k] - a[k]);
        faces.iter().filter(|&&f| m.mesh.face(f).len() == 3).all(|&f| dot(edge, out(f)).abs() > 0.5 * norm(edge) * norm(out(f)))
    };
    let pairs = faces.iter().enumerate().flat_map(|(i, &a)| faces[i + 1..].iter().map(move |&b| (a, b)));
    pairs.into_iter().find_map(|(a, b)| {
        let (s, t) = (out(a), out(b));
        let (l, k) = (norm(s), norm(t));
        if dot(s, t) > -SHARP * l * k || l.min(k) < 0.5 * l.max(k) {
            return None;
        }
        let mut shared = m.mesh.face(a).iter().copied().filter(|p| m.mesh.face(b).contains(p));
        let (Some(p), Some(q), None) = (shared.next(), shared.next(), shared.next()) else { return None };
        straight(p, q).then_some(([p.min(q), p.max(q)], [a, b]))
    })
}

/// The unit normal of the widest face of the cell `c`, if it is a thin cell of a layer and the layer bends there or the cell overreaches, and
/// the least area of its lids ([`BentLayers::lids`]).
fn normal_of(m: &FvMesh, c: usize) -> Option<(V3, f64)> {
    let (wide, thick) = thin(m, c)?;
    let (faces, ni) = (m.mesh.cell_faces(c), m.n_internal());
    let s = m.area_seen_by(wide, c);
    let area = norm(s);
    let n = s.map(|x| x / area);
    let lid = LID * area;
    let bends = |f: usize| f < ni && is_side(m.area_seen_by(f, c), n, lid) && dot(m.delta_from(f, c), n).abs() > BENT * thick;
    let leans = m.overreaching().is_some_and(|o| o[c]);
    ((leans || faces.iter().any(|&f| bends(f))) && has_a_top(m, c, wide)).then_some((n, lid))
}

/// Whether a face with the area vector `s` is a side of the layer with the unit normal `n` and not one of its lids, which cover at least `lid` of it.
fn is_side(s: V3, n: V3, lid: f64) -> bool {
    let over = dot(s, n).abs();
    over < lid || over <= SIDE * norm(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grad::least_squares;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};
    use fluidcraft_mesh::build::{build, PatchSpec};
    use fluidcraft_mesh::PolyMesh;

    /// The angles round 90 degrees of a wall between which its `n` faces lie, each a little narrower than the one before.
    fn corner(i: f64, n: usize) -> f64 {
        std::f64::consts::FRAC_PI_2 * (1.0 - i / n as f64).powf(1.5)
    }

    /// Layers of cells of `shape` over 90 degrees of a round wall with the radius 1 and `n` faces round it ([`corner`]), the first layer
    /// `first` thick and each 1.2 times as thick as the one under it: in 2D, or half as long as the radius with the faces of prisms on
    /// the wall. They lie round the wall, or `inside` it.
    fn round_a_wall(shape: CellShape, n: usize, first: f64, two: bool, inside: bool) -> FvMesh {
        let rows = 8;
        let up = |j: f64| first * (1.2f64.powf(j) - 1.0) / 0.2;
        let block = if two { BlockMesh::new_2d(n, rows, [0.0; 2], [1.0; 2], 0.1) } else { BlockMesh::new([n, 4, rows], [0.0; 3], [1.0, 0.5, 1.0]) };
        let mut mesh = block.shape(shape).build().unwrap();
        let points = mesh.points().iter().map(|p| {
            let (i, height) = ((n as f64 * p[0]).round(), up(rows as f64 * if two { p[1] } else { p[2] }));
            let (turn, out) = if inside { (corner(n as f64 - i, n), 1.0 - height) } else { (corner(i, n), 1.0 + height) };
            if two {
                [out * turn.cos(), out * turn.sin(), p[2]]
            } else {
                [out * turn.cos(), p[1], out * turn.sin()]
            }
        });
        let points = points.collect();
        mesh.set_points(points);
        FvMesh::new(mesh)
    }

    /// The field `at` in the cells and on the boundary's faces.
    fn field(m: &FvMesh, at: impl Fn(V3) -> f64) -> ScalarField {
        let ni = m.n_internal();
        let mut s = ScalarField::uniform(m, "s", 0.0, Bc::Fixed);
        s.bcs = m.mesh.patches().iter().map(|p| if p.kind == PatchKind::Empty { Bc::Empty } else { Bc::Fixed }).collect();
        s.cells = m.mesh.cell_centres().iter().map(|x| at(*x)).collect();
        s.boundary = (ni..m.mesh.n_faces()).map(|f| at(m.mesh.face_centres()[f])).collect();
        s
    }

    #[test]
    fn only_thin_cells_of_a_layer_that_bends_are_in_one() {
        for (two, inside) in [(false, false), (false, true), (true, false), (true, true)] {
            // (the widest face of a cell is the one furthest out, with a higher number round the wall and a lower one inside it)
            let m = round_a_wall(CellShape::Hex, 16, 5e-4, two, inside);
            let layers = BentLayers::find(&m).unwrap();
            assert!((0..m.n_cells()).all(|c| layers.holds(c)), "every cell is thin and bent, in 2D {two}, inside {inside}");
            // cells about as thick as they are wide
            assert!(inside || BentLayers::find(&round_a_wall(CellShape::Hex, 16, 0.05, two, false)).is_none(), "in 2D {two}");
        }
        // thin cells that lie flat, one upon the other: only those that overreach. Of these, the polyhedra do, which lie like bricks in a wall:
        // half of a side is behind each of two cells. The tetrahedra overreach too, but have no top.
        for (shape, some) in [(CellShape::Hex, false), (CellShape::Prism, false), (CellShape::Poly, true), (CellShape::Tet, false)] {
            let m = FvMesh::new(BlockMesh::new([6, 5, 8], [0.0; 3], [1.0, 1.0, 0.01]).shape(shape).build().unwrap());
            let layers = BentLayers::find(&m);
            assert_eq!(layers.is_some(), some, "{shape:?}");
            assert!(layers.is_none_or(|l| (0..m.n_cells()).all(|c| !l.holds(c) || m.overreaching().is_some_and(|o| o[c]))), "{shape:?}");
        }
        // a tetrahedron has no top
        assert!(BentLayers::find(&round_a_wall(CellShape::Tet, 16, 5e-4, false, false)).is_none());
    }

    /// Two rings of `around` cells round an axis, 1 m wide and `deep` m along it. The innermost cells are wedges that meet in the axis.
    fn rings(around: usize, deep: f64) -> FvMesh {
        let corner = |i: usize, j: usize| if i == 0 { 0 } else { 1 + (i - 1) * around + j % around };
        let at = |k: usize| ((1 + k / around) as f64 / 2.0, (k % around) as f64 * std::f64::consts::TAU / around as f64);
        let (up, mut points) = (1 + 2 * around, vec![]);
        for z in [0.0, deep] {
            points.push([0.0, 0.0, z]);
            points.extend((0..2 * around).map(at).map(|(r, a)| [r * a.cos(), r * a.sin(), z]));
        }
        let cell = |(i, j)| {
            let mut round = vec![corner(i, j), corner(i + 1, j), corner(i + 1, j + 1), corner(i, j + 1)];
            round.truncate(3 + i);
            let mut faces: Vec<Vec<usize>> = (0..round.len()).map(|k| (round[k], round[(k + 1) % round.len()])).map(|(a, b)| vec![a, b, b + up, a + up]).collect();
            faces.push(round.iter().map(|a| a + up).collect());
            faces.push(round);
            faces
        };
        let cells: Vec<_> = (0..2).flat_map(|i| (0..around).map(move |j| (i, j))).map(cell).collect();
        FvMesh::new(build(points, &cells, &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap())
    }

    #[test]
    fn thin_wedges_count_as_thin_boxes_where_they_meet_in_an_axis() {
        // (in the shallow tank the widest side of a wedge is its floor, not one of the two that meet in the axis)
        for (around, deep, thin) in [(8, 0.5, false), (96, 0.5, true), (96, 0.002, true)] {
            let m = rings(around, deep);
            assert!((0..around).all(|c| m.mesh.cell_faces(c).len() == 5));
            let marked = m.thin_boxes().map_or(0, |t| t[..around].iter().filter(|t| **t).count());
            assert_eq!(marked, if thin { around } else { 0 }, "{around} round the axis, {deep} m deep");
        }
        // flat triangles in a row, each with its edge at the other end, and prisms under each other, whose lids do not meet
        for size in [[1.0, 0.04, 1.0], [0.04, 1.0, 1.0], [1.0, 1.0, 0.04]] {
            let m = FvMesh::new(BlockMesh::new([4; 3], [0.0; 3], size).shape(CellShape::Prism).build().unwrap());
            assert!((0..m.n_cells()).all(|c| m.mesh.cell_faces(c).len() == 5 && thin(&m, c).is_some()), "{size:?}");
            assert!(m.thin_boxes().is_none(), "{size:?}");
        }
    }

    #[test]
    fn thin_prisms_on_triangles_count_as_thin_boxes_where_their_sides_lean() {
        // a pile whose layers each lie further along x than the one under them: by nothing, by a fourth of their thickness, and by all of it
        for (lean, thin) in [(0.0, false), (0.25, false), (1.0, true)] {
            let mut mesh = BlockMesh::new([4; 3], [0.0; 3], [1.0, 1.0, 0.04]).shape(CellShape::Prism).build().unwrap();
            mesh.set_points(mesh.points().iter().map(|x| [x[0] + lean * x[2], x[1], x[2]]).collect());
            let m = FvMesh::new(mesh);
            assert_eq!(m.thin_boxes().map_or(0, |t| t.iter().filter(|t| **t).count()), if thin { m.n_cells() } else { 0 }, "{lean}");
        }
    }

    #[test]
    fn what_changes_across_a_bent_layer_does_not_change_along_it() {
        let n = 16;
        for (shape, two) in [(CellShape::Hex, true), (CellShape::Hex, false), (CellShape::Prism, false)] {
            let m = round_a_wall(shape, n, 5e-4, two, false);
            let layers = BentLayers::find(&m).unwrap();
            // the way straight out from the face of the wall that `x` is over, and how high over it that is
            let over = |x: V3| {
                let (east, north) = (x[0], if two { x[1] } else { x[2] });
                let i = (0..n - 1).find(|i| north.atan2(east) > corner(*i as f64 + 1.0, n)).unwrap_or(n - 1) as f64;
                let (middle, half) = (0.5 * (corner(i, n) + corner(i + 1.0, n)), 0.5 * (corner(i, n) - corner(i + 1.0, n)));
                let out = if two { [middle.cos(), middle.sin(), 0.0] } else { [middle.cos(), 0.0, middle.sin()] };
                (out, dot(x, out) - half.cos())
            };
            // the speed near a wall: 30 m/s in a hundredth of the radius, and the same all along the wall
            let rise = 3000.0;
            let s = field(&m, |x| rise * over(x).1);
            let plain = least_squares(&m, &s);
            // the most that a side of a cell gets over what the cell has, as a share of that
            let (mut most, mut before, mut off) = (0.0f64, 0.0f64, 0.0f64);
            for (c, plain) in plain.iter().enumerate() {
                let (x, here) = (m.mesh.cell_centres()[c], s.cells[c]);
                let (out, _) = over(x);
                let g = layers.slope(&m, &s, *plain, c, |_, o| s.cells[o]);
                assert!((dot(g, out) / rise - 1.0).abs() < 0.02, "{shape:?}: across {} of the rise", dot(g, out) / rise);
                for &f in m.mesh.cell_faces(c).iter().filter(|f| **f < m.n_internal()) {
                    let (to, beyond) = ([0, 1, 2].map(|k| m.mesh.face_centres()[f][k] - x[k]), m.delta_from(f, c));
                    let (way, on) = (layers.way(&m, f, c, to), layers.way(&m, f, c, beyond));
                    if layers.has_side(&m, f, c) {
                        assert!([way, on].iter().all(|v| dot(*v, out).abs() < 1e-3 * norm(*v)), "{shape:?}: {way:?} and {on:?} from {x:?}");
                        off = off.max((dot(beyond, out) / over(x).1).abs());
                        (most, before) = (most.max((dot(g, way) / here).abs()), before.max((dot(*plain, to) / here).abs()));
                    } else {
                        assert!(way == to && on == beyond);
                    }
                }
            }
            println!("{shape:?}, in 2D {two}: a side gets at most {most:.2e} of a cell's value too much, by least squares {before:.2e}; the next cell is up to {off:.1} times as far off the plane as the wall");
            assert!(most < 0.02 && before > 0.5 && off > 10.0, "{shape:?}: {most}, {before}, {off}");
        }
    }

    #[test]
    fn a_lid_that_leans_on_the_wall_does_not_change_the_speed_along_the_layer() {
        let n = 16;
        for (shape, two) in [(CellShape::Hex, true), (CellShape::Hex, false), (CellShape::Prism, false)] {
            // every other line of points that goes out from the wall is 40 % longer, so the lids lean now the one way and now the other
            let mut m = round_a_wall(shape, n, 5e-4, two, false);
            let points = m.mesh.points().iter().map(|p| {
                let (east, north) = (p[0], if two { p[1] } else { p[2] });
                let (out, turn) = (east.hypot(north), north.atan2(east));
                let line = (0..=n).find(|i| (turn - corner(*i as f64, n)).abs() < 1e-6).unwrap();
                let more = if line % 2 == 0 { (1.0 + 1.4 * (out - 1.0)) / out } else { 1.0 };
                if two {
                    [more * p[0], more * p[1], p[2]]
                } else {
                    [more * p[0], p[1], more * p[2]]
                }
            });
            let points = points.collect();
            m.set_points(points);
            // a stream that is as fast in every cell, and stands still on the wall
            let mut s = field(&m, |_| 30.0);
            let wall = m.mesh.patches().iter().position(|p| p.name == if two { "ymin" } else { "zmin" }).unwrap();
            let ni = m.n_internal();
            m.mesh.patches()[wall].faces().for_each(|f| s.boundary[f - ni] = 0.0);
            let layers = BentLayers::find(&m).unwrap();
            for (c, plain) in least_squares(&m, &s).into_iter().enumerate() {
                let g = layers.slope(&m, &s, plain, c, |_, o| s.cells[o]);
                for &f in m.mesh.cell_faces(c).iter().filter(|f| **f < ni && layers.has_side(&m, **f, c)) {
                    let to = [0, 1, 2].map(|k| m.mesh.face_centres()[f][k] - m.mesh.cell_centres()[c][k]);
                    let gets = dot(g, layers.way(&m, f, c, to));
                    assert!(gets.abs() < 1e-9, "{shape:?}, in 2D {two}: a side of cell {c} gets {gets:.3} m/s more than the cell has");
                }
            }
        }
    }

    #[test]
    fn a_cell_that_differs_from_the_others_has_no_slope_of_its_own() {
        // boxes 33 times as long as high, in layers that are now a third thicker and now a third thinner. With its own value where the sides leave it open a cell sent on up
        // to 14 % more or less than it has
        let (n, rows, long) = (12, 4, 33.0);
        let mut mesh = BlockMesh::new_2d(n, rows, [0.0; 2], [long * n as f64, rows as f64], 1.0).build().unwrap();
        let points = mesh.points().iter().map(|p| [p[0], p[1] * [1.0, 1.3, 0.7][(p[0] / long).round() as usize % 3], p[2]]);
        let points = points.collect();
        mesh.set_points(points);
        let m = FvMesh::new(mesh);
        let layers = BentLayers::find(&m).unwrap();
        for c in (0..m.n_cells()).filter(|c| (1..n - 1).contains(&(c % n))) {
            assert!(layers.holds(c), "cell {c}");
            let s = field(&m, |x| if x == m.mesh.cell_centres()[c] { 1.0 } else { 0.0 });
            let g = layers.slope(&m, &s, [0.0; 3], c, |_, o| s.cells[o]);
            assert!(0.5 * norm(g) * long < 0.02, "cell {c} sends on {:.3} more or less than it has", 0.5 * norm(g) * long);
        }
    }

    #[test]
    fn a_side_is_one_however_far_it_leans() {
        // as at a sharp edge, where the layers' cells lean by half its angle: at 90 degrees the sides lie at 45, on either side of it by rounding
        for lean in [0.0f64, 45.0, 60.0] {
            let n = 16;
            let mut mesh = PolyMesh::clone(&round_a_wall(CellShape::Hex, n, 5e-4, true, false).mesh);
            let points = mesh.points().iter().map(|p| {
                let r = p[0].hypot(p[1]);
                let turn = p[1].atan2(p[0]) + lean.to_radians().tan() * (r - 1.0);
                [r * turn.cos(), r * turn.sin(), p[2]]
            });
            let points = points.collect();
            mesh.set_points(points);
            let m = FvMesh::new(mesh);
            let layers = BentLayers::find(&m).unwrap();
            let mut most = 0.0f64;
            for f in 0..m.n_internal() {
                let (a, b) = (m.mesh.owner()[f], m.mesh.neighbour()[f]);
                assert!([1, n].contains(&(b - a)), "the cells lie one after the other round the wall, row by row");
                for c in [a, b] {
                    assert!(layers.holds(c), "cell {c} at {lean} degrees");
                    assert_eq!(layers.has_side(&m, f, c), b - a == 1, "face {f} of cell {c} at {lean} degrees");
                }
                if b - a == 1 {
                    most = most.max(dot(layers.across[a], m.mesh.face_areas()[f]).abs() / norm(m.mesh.face_areas()[f]));
                }
            }
            assert!(most > lean.to_radians().sin() - 0.02, "{most} at {lean} degrees");
        }
    }

    #[test]
    fn a_flat_layer_of_boxes_has_the_same_slopes_either_way() {
        // the same formulas in a layer that lies flat, where the rule does not ask for them
        let m = FvMesh::new(BlockMesh::new([7, 5, 8], [0.0; 3], [1.0, 1.0, 0.01]).grading([1.3, 0.8, 1.2]).build().unwrap());
        let layers = BentLayers { across: vec![[0.0, 0.0, 1.0]; m.n_cells()], lids: vec![1e-3; m.n_cells()], edges: None };
        let s = field(&m, |x| (3.0 * x[0]).sin() * (1.0 + x[1]) + 200.0 * x[2] * x[2]);
        let g = least_squares(&m, &s);
        for (c, &g) in g.iter().enumerate() {
            let new = layers.slope(&m, &s, g, c, |_, o| s.cells[o]);
            assert!((0..3).all(|k| (new[k] - g[k]).abs() < 1e-10 * norm(g)), "cell {c}: {new:?}, {g:?}");
        }
    }
}
