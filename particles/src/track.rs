// SPDX-License-Identifier: AGPL-3.0-or-later
//! Following a particle through a polyhedral mesh, face to face.
//!
//! A particle moves along the straight path from where it is to where its step takes it. It is
//! followed from face to face through the cells it crosses, never searched for (Macpherson,
//! Nordin and Weller 2009, "Particle tracking in unstructured, arbitrary polyhedral meshes for
//! use in CFD and molecular dynamics", Commun. Numer. Methods Eng. 25, 263–273): the first face
//! the path meets says whether the particle stays in its cell, passes into the neighbour, or
//! reaches the boundary, where the wall decides what happens next.
//!
//! Faces of real meshes are not flat, so the planes of a cell's faces do not quite bound it, and
//! a particle near a warped face can be inside one cell by one face's plane and outside it by
//! another's. To keep the walk exact, every cell is cut into tetrahedra: one per edge of each
//! face, made of the cell centre, the face centre and the edge's two points. The two cells on a
//! face cut it the same way, so the tetrahedra tile the mesh without gaps or overlaps, and the
//! walk goes from tetrahedron to tetrahedron through their flat faces. In each tetrahedron the
//! particle's barycentric coordinates change linearly along the path; the first one to reach
//! zero names the face it leaves through, which is
//!
//! * part of a cell face: into the neighbouring cell's tetrahedron on the same face triangle,
//!   or onto the boundary;
//! * the triangle of the cell centre and a face edge: into the tetrahedron of the cell's other
//!   face on that edge;
//! * the triangle of the cell and face centres and a face point: into the next tetrahedron of
//!   the same face.
//!
//! A path through an edge or a corner crosses the tetrahedra there with zero length; that is
//! harmless. Should the walk stall (a degenerate tetrahedron of a badly shaped cell, round-off
//! pushing a path along a face back and forth), the particle is placed at its end point by a
//! search through a bounding-volume hierarchy of the cells instead (the fallback point
//! location), and the tracker counts it.

use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};
use fluidcraft_mesh::search::{Aabb, Bvh};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

/// Most tetrahedra one path may cross before the walk gives up and searches.
const MAX_CROSSINGS: usize = 200_000;
/// Crossings in a row without progress before the walk gives up and searches.
const MAX_STALL: usize = 64;
/// A point counts as inside a tetrahedron down to this barycentric coordinate.
pub const INSIDE_TOL: f64 = 1e-9;

/// Where a particle is: a cell and the tetrahedron of it (the face and the edge of the face)
/// that holds the particle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Place {
    pub cell: u32,
    /// The face of the tetrahedron (global face index).
    pub face: u32,
    /// The edge of that face: from point `edge` to point `edge + 1` of the face.
    pub edge: u32,
}

crate::restart::stored!(Place { cell, face, edge });

/// How a move along a path ended.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Move {
    /// The particle reached the end of the path.
    Arrived,
    /// It stopped on boundary face `face` after `fraction` of the path.
    Boundary { face: usize, fraction: f64 },
    /// The walk could not follow the path; the particle was put at its end by a search.
    Relocated,
    /// The walk could not follow the path and its end lies outside the mesh.
    Lost,
}

/// Follows particles through one mesh.
#[derive(Debug)]
pub struct Tracker {
    mesh: Arc<PolyMesh>,
    bvh: Bvh,
    /// Patch of each boundary face (index = face − internal faces).
    patch: Vec<u32>,
    /// Cube root of each cell's volume, m.
    size: Vec<f64>,
    /// Normal of a 2D mesh's plane (one with an `Empty` patch).
    pub plane_normal: Option<V3>,
    /// Walks that ended in a search, and searches that found nothing.
    relocated: AtomicU64,
    lost: AtomicU64,
}

impl Tracker {
    pub fn new(mesh: Arc<PolyMesh>) -> Tracker {
        let pts = mesh.points();
        let boxes: Vec<Aabb> = (0..mesh.n_cells())
            .map(|c| {
                let b = Aabb::of_points(mesh.cell_points(c).iter().map(|&p| &pts[p]));
                b.inflate(1e-9 * b.diagonal())
            })
            .collect();
        let ni = mesh.n_internal_faces();
        let mut patch = vec![u32::MAX; mesh.n_faces() - ni];
        for (k, p) in mesh.patches().iter().enumerate() {
            for f in p.faces() {
                patch[f - ni] = k as u32;
            }
        }
        let size = mesh.cell_volumes().iter().map(|v| v.abs().cbrt()).collect();
        let plane_normal = mesh.patches().iter().find(|p| p.kind == PatchKind::Empty && p.len > 0).map(|p| {
            let s = mesh.face_areas()[p.start];
            scale(s, 1.0 / norm(s))
        });
        Tracker { bvh: Bvh::new(boxes), mesh, patch, size, plane_normal, relocated: AtomicU64::new(0), lost: AtomicU64::new(0) }
    }

    pub fn mesh(&self) -> &PolyMesh {
        &self.mesh
    }

    pub fn mesh_arc(&self) -> &Arc<PolyMesh> {
        &self.mesh
    }

    /// The patch of boundary face `f`.
    pub fn patch_of(&self, f: usize) -> Option<usize> {
        let ni = self.mesh.n_internal_faces();
        (f >= ni).then(|| self.patch[f - ni]).filter(|p| *p != u32::MAX).map(|p| p as usize)
    }

    /// Cube root of the volume of cell `c`, m.
    pub fn cell_size(&self, c: usize) -> f64 {
        self.size[c]
    }

    /// Unit normal of face `f`, out of its owner (out of the domain on a boundary face).
    pub fn face_normal(&self, f: usize) -> V3 {
        let s = self.mesh.face_areas()[f];
        scale(s, 1.0 / norm(s).max(1e-300))
    }

    /// Walks that needed a search, and searches that found nothing, since the tracker was made.
    pub fn counts(&self) -> (u64, u64) {
        (self.relocated.load(Ordering::Relaxed), self.lost.load(Ordering::Relaxed))
    }

    /// The corners of the tetrahedron at `p`: cell centre, face centre, the edge's two points.
    fn corners(&self, p: Place) -> [V3; 4] {
        let m = &*self.mesh;
        let face = m.face(p.face as usize);
        let n = face.len();
        let i = p.edge as usize;
        [m.cell_centres()[p.cell as usize], m.face_centres()[p.face as usize], m.points()[face[i]], m.points()[face[(i + 1) % n]]]
    }

    /// Barycentric coordinates of `x` in the tetrahedron at `p`, and their change along `d`
    /// (which sums to zero); None for a degenerate tetrahedron.
    fn barycentric(&self, p: Place, x: V3, d: V3) -> Option<([f64; 4], [f64; 4])> {
        let [a, b, c, e] = self.corners(p);
        let (e1, e2, e3) = (sub(b, a), sub(c, a), sub(e, a));
        let (n1, n2, n3) = (cross(e2, e3), cross(e3, e1), cross(e1, e2));
        let det = dot(e1, n1);
        if det.abs().partial_cmp(&(1e-14 * norm(e1) * norm(e2) * norm(e3))) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        let r = sub(x, a);
        let l = [dot(r, n1) / det, dot(r, n2) / det, dot(r, n3) / det];
        let dl = [dot(d, n1) / det, dot(d, n2) / det, dot(d, n3) / det];
        Some(([1.0 - l[0] - l[1] - l[2], l[0], l[1], l[2]], [-(dl[0] + dl[1] + dl[2]), dl[0], dl[1], dl[2]]))
    }

    /// The tetrahedron of cell `c` that holds `x` best, and how far inside it is (its smallest
    /// barycentric coordinate: ≥ 0 inside).
    pub fn locate_in_cell(&self, c: usize, x: V3) -> Option<(Place, f64)> {
        let m = &*self.mesh;
        let mut best: Option<(Place, f64)> = None;
        for &f in m.cell_faces(c) {
            for i in 0..m.face(f).len() {
                let p = Place { cell: c as u32, face: f as u32, edge: i as u32 };
                if let Some((b, _)) = self.barycentric(p, x, [0.0; 3]) {
                    let lo = b.iter().copied().fold(f64::INFINITY, f64::min);
                    if best.is_none_or(|(_, q)| lo > q) {
                        best = Some((p, lo));
                    }
                }
            }
        }
        best
    }

    /// The tetrahedron that holds `x`, searched over the whole mesh (None: outside it).
    pub fn locate(&self, x: V3) -> Option<Place> {
        let mut best: Option<(Place, f64)> = None;
        self.bvh.query_point(x, |c| {
            if let Some((p, lo)) = self.locate_in_cell(c, x) {
                if best.is_none_or(|(_, q)| lo > q) {
                    best = Some((p, lo));
                }
            }
            best.is_some_and(|(_, q)| q >= 0.0)
        });
        best.filter(|(_, q)| *q >= -INSIDE_TOL).map(|(p, _)| p)
    }

    /// A place at the centre of cell `c` (the centre is a corner of every tetrahedron of the
    /// cell, so any of them holds it).
    pub fn at_centre(&self, c: usize) -> (Place, V3) {
        let f = self.mesh.cell_faces(c)[0];
        (Place { cell: c as u32, face: f as u32, edge: 0 }, self.mesh.cell_centres()[c])
    }

    /// The tetrahedron across the edge of `p`'s face, in the same cell: of the cell's other face
    /// with that edge.
    fn across_edge(&self, p: Place) -> Option<Place> {
        let m = &*self.mesh;
        let face = m.face(p.face as usize);
        let n = face.len();
        let (a, b) = (face[p.edge as usize], face[(p.edge as usize + 1) % n]);
        for &g in m.cell_faces(p.cell as usize) {
            if g == p.face as usize {
                continue;
            }
            let other = m.face(g);
            let k = other.len();
            for j in 0..k {
                let (c, d) = (other[j], other[(j + 1) % k]);
                if (c == a && d == b) || (c == b && d == a) {
                    return Some(Place { cell: p.cell, face: g as u32, edge: j as u32 });
                }
            }
        }
        None
    }

    /// Move a particle at `x` in `place` along the straight path to `to`, face to face. On return
    /// `x` and `place` are where it stopped.
    pub fn track(&self, place: &mut Place, x: &mut V3, to: V3) -> Move {
        let start = *x;
        let total = sub(to, start);
        let len2 = dot(total, total);
        if len2 == 0.0 {
            return Move::Arrived;
        }
        let ni = self.mesh.n_internal_faces();
        let mut stall = 0;
        for _ in 0..MAX_CROSSINGS {
            let rest = sub(to, *x);
            let Some((b, db)) = self.barycentric(*place, *x, rest) else {
                return self.relocate(place, x, to);
            };
            // the first face of the tetrahedron the path reaches: b_k + t db_k = 0. A path that
            // runs along a face (db_k at round-off level) does not cross it; of faces reached at
            // the same point (an edge or a corner), the one the path leaves most steeply wins,
            // which keeps the walk from circling round the edge
            let flat = 1e-13 * db.iter().map(|v| v.abs()).sum::<f64>();
            let (mut t_min, mut k_min, mut steep) = (1.0, None, 0.0);
            for k in 0..4 {
                if db[k] < -flat {
                    let t = (-b[k] / db[k]).max(0.0);
                    let tie = (t - t_min).abs() <= 1e-14;
                    if (t < t_min && !tie) || (tie && k_min.is_some() && db[k] < steep) || (t < t_min && k_min.is_none()) {
                        t_min = t;
                        k_min = Some(k);
                        steep = db[k];
                    }
                }
            }
            let Some(k) = k_min else {
                *x = to;
                return Move::Arrived;
            };
            *x = add(*x, scale(rest, t_min));
            stall = if t_min * norm(rest) <= 1e-12 * len2.sqrt() { stall + 1 } else { 0 };
            if stall > MAX_STALL {
                return self.relocate(place, x, to);
            }
            match k {
                0 => {
                    let f = place.face as usize;
                    if f < ni {
                        let (o, n) = (self.mesh.owner()[f], self.mesh.neighbour()[f]);
                        place.cell = if place.cell as usize == o { n as u32 } else { o as u32 };
                    } else {
                        let fraction = (dot(sub(*x, start), total) / len2).clamp(0.0, 1.0);
                        return Move::Boundary { face: f, fraction };
                    }
                }
                1 => match self.across_edge(*place) {
                    Some(p) => *place = p,
                    None => return self.relocate(place, x, to),
                },
                2 => {
                    let n = self.mesh.face(place.face as usize).len() as u32;
                    place.edge = (place.edge + 1) % n;
                }
                _ => {
                    let n = self.mesh.face(place.face as usize).len() as u32;
                    place.edge = (place.edge + n - 1) % n;
                }
            }
        }
        self.relocate(place, x, to)
    }

    /// The fallback: place the particle at `to` by a search.
    fn relocate(&self, place: &mut Place, x: &mut V3, to: V3) -> Move {
        match self.locate(to) {
            Some(p) => {
                self.relocated.fetch_add(1, Ordering::Relaxed);
                *place = p;
                *x = to;
                Move::Relocated
            }
            None => {
                self.lost.fetch_add(1, Ordering::Relaxed);
                Move::Lost
            }
        }
    }

    /// Is `p` a tetrahedron of this mesh?
    pub(crate) fn has(&self, p: Place) -> bool {
        let (c, f) = (p.cell as usize, p.face as usize);
        c < self.mesh.n_cells() && self.mesh.cell_faces(c).contains(&f) && (p.edge as usize) < self.mesh.face(f).len()
    }

    /// Does the tetrahedron at `p` hold `x` (within [`INSIDE_TOL`])?
    pub fn holds(&self, p: Place, x: V3) -> bool {
        self.barycentric(p, x, [0.0; 3]).is_some_and(|(b, _)| b.iter().all(|v| *v >= -1e-7))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::Rng;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    fn meshes() -> Vec<(&'static str, Arc<PolyMesh>)> {
        let b = || BlockMesh::new([5, 4, 3], [0.0; 3], [1.0, 0.8, 0.6]);
        vec![
            ("hex", Arc::new(b().build().unwrap())),
            ("distorted hex", Arc::new(b().distort(0.3).build().unwrap())),
            ("tet", Arc::new(b().shape(CellShape::Tet).distort(0.2).build().unwrap())),
            ("poly", Arc::new(b().shape(CellShape::Poly).distort(0.2).build().unwrap())),
        ]
    }

    fn inside(x: V3) -> bool {
        x[0] > 0.0 && x[0] < 1.0 && x[1] > 0.0 && x[1] < 0.8 && x[2] > 0.0 && x[2] < 0.6
    }

    #[test]
    fn locate_finds_the_cell() {
        for (name, m) in meshes() {
            let t = Tracker::new(m.clone());
            let mut r = Rng::new(1, 0);
            for _ in 0..200 {
                let x = [r.uniform(), 0.8 * r.uniform(), 0.6 * r.uniform()];
                let p = t.locate(x).unwrap_or_else(|| panic!("{name}: {x:?} not found"));
                assert!(t.holds(p, x), "{name}");
            }
            assert!(t.locate([1.5, 0.4, 0.3]).is_none());
        }
    }

    /// Random walks of many short and long segments through the inside of the box: every one
    /// arrives, the place found by walking holds the point, and nothing is lost or searched for.
    #[test]
    fn walks_never_lose_a_particle() {
        for (name, m) in meshes() {
            let t = Tracker::new(m.clone());
            let mut r = Rng::new(2, 0);
            let (mut place, mut x) = t.at_centre(0);
            let mut cells_visited = std::collections::HashSet::new();
            for step in 0..3000 {
                let len = if step % 7 == 0 { 0.5 } else { 0.05 };
                let to = loop {
                    let d = [r.normal(), r.normal(), r.normal()];
                    let to = add(x, scale(d, len / norm(d)));
                    if inside(to) {
                        break to;
                    }
                };
                let mv = t.track(&mut place, &mut x, to);
                assert_eq!(mv, Move::Arrived, "{name}: step {step}");
                assert_eq!(x, to);
                assert!(t.holds(place, x), "{name}: step {step}: the walk's tetrahedron does not hold the particle");
                cells_visited.insert(place.cell);
            }
            assert_eq!(t.counts(), (0, 0), "{name}");
            assert!(cells_visited.len() > m.n_cells() / 2, "{name}: {} of {} cells", cells_visited.len(), m.n_cells());
        }
    }

    /// Paths through corners and along faces of a regular hex mesh (the hard cases of face
    /// crossing): they arrive, and the end cell holds the end point.
    #[test]
    fn paths_through_edges_and_corners() {
        let m = Arc::new(BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).build().unwrap());
        let t = Tracker::new(m);
        // from cell centre to cell centre through a shared corner (0.5, 0.5, 0.5)
        let (mut p, mut x) = (t.locate([0.375; 3]).unwrap(), [0.375; 3]);
        assert_eq!(t.track(&mut p, &mut x, [0.625; 3]), Move::Arrived);
        assert!(t.holds(p, [0.625; 3]));
        // along a face plane x = 0.25
        let (mut p, mut x) = (t.locate([0.25, 0.1, 0.1]).unwrap(), [0.25, 0.1, 0.1]);
        assert_eq!(t.track(&mut p, &mut x, [0.25, 0.9, 0.9]), Move::Arrived);
        assert!(t.holds(p, [0.25, 0.9, 0.9]));
        // along an edge line (x, y) = (0.5, 0.5)
        let (mut p, mut x) = (t.locate([0.5, 0.5, 0.05]).unwrap(), [0.5, 0.5, 0.05]);
        assert_eq!(t.track(&mut p, &mut x, [0.5, 0.5, 0.95]), Move::Arrived);
        assert_eq!(t.counts(), (0, 0));
    }

    #[test]
    fn paths_stop_at_the_boundary() {
        for (name, m) in meshes() {
            let t = Tracker::new(m.clone());
            let (mut p, mut x) = (t.locate([0.5, 0.4, 0.3]).unwrap(), [0.5, 0.4, 0.3]);
            match t.track(&mut p, &mut x, [1.5, 0.4, 0.3]) {
                Move::Boundary { face, fraction } => {
                    assert!((fraction - 0.5).abs() < 1e-9, "{name}: {fraction}");
                    assert!((x[0] - 1.0).abs() < 1e-9, "{name}: {x:?}");
                    assert_eq!(m.patches()[t.patch_of(face).unwrap()].name, "xmax");
                    assert!(t.face_normal(face)[0] > 0.9);
                    // and back into the domain from there
                    assert_eq!(t.track(&mut p, &mut x, [0.7, 0.3, 0.2]), Move::Arrived, "{name}");
                    assert!(t.holds(p, [0.7, 0.3, 0.2]));
                }
                other => panic!("{name}: {other:?}"),
            }
        }
    }
}
