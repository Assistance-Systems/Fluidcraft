//! Snapping: move the stepped (castellated) wall of an octree mesh onto the true surface.
//!
//! 1. Every point of a snapped wall patch moves to the nearest point of its surface that faces the
//!    way the wall does there, and no two of them to the same point.
//! 2. The move is spread into the fluid over a few point layers (a Laplace smoothing of the
//!    displacement with zero at the outer layer), so the first cells are not squashed.
//! 3. Where a part stands on the ground or against a symmetry plane, the foot of its wall and the
//!    ground's own points round it slide along that plane, onto the line where the surface meets it.
//! 4. Cells that the move spoils (a tetrahedron of the cell's face-centre decomposition turns
//!    inside out, or a face goes above 70° non-orthogonality) get their points' moves halved,
//!    until every cell is valid. Points that cannot move without spoiling a cell keep their step
//!    and are counted, so the caller can say where the surface is still stepped.

use crate::features::{closest_on_segment, FeatureLines};
use crate::geom::{add, cell_geometry_at, cross, dot, norm, polygon, scale, sub};
use crate::merge::{tail_edges, TAIL_FOLD_DEG};
use crate::progress::{Progress, Stage};
use crate::search::{Aabb, Bvh};
use crate::{MeshError, PolyMesh, V3};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};

/// What snapping did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SnapReport {
    /// Wall points moved onto the surface (fully).
    pub snapped: usize,
    /// Wall points moved only part of the way (or not at all) to keep the cells valid.
    pub held_back: usize,
    /// Largest remaining distance from a wall point to its surface, m.
    pub max_gap: f64,
    /// The same relative to the wall cell size there.
    pub max_gap_ratio: f64,
}

/// Closest point to `p` on triangle `t` (Ericson, Real-Time Collision Detection 5.1.5).
pub fn closest_on_triangle(p: V3, t: &[V3; 3]) -> V3 {
    let (a, b, c) = (t[0], t[1], t[2]);
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return add(a, scale(ab, d1 / (d1 - d3)));
    }
    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return add(a, scale(ac, d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        return add(b, scale(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    }
    let denom = 1.0 / (va + vb + vc);
    add(a, add(scale(ab, vb * denom), scale(ac, vc * denom)))
}

struct Nearest {
    tris: Vec<[V3; 3]>,
    bvh: Bvh,
    /// The sharp edges of the surface, which wall points are put on.
    features: FeatureLines,
}

/// Edges where the surface turns by more than this, degrees, are sharp and wall points go onto
/// them: [`snap_relaxed`] uses 40 unless FC_FEATURE_ANGLE says otherwise (0 turns it off).
/// Measured with the automated mesher's steps: a coarse wing has half as many wall faces left
/// without prism layers (130 of 1038, then 68: its sharp trailing edge is a line of wall points
/// and not a chamfer), a fine one the same number, the Rudolph and sleigh case a few more
/// (2213 of 29035 faces without layers, then 2296: a dirty surface with many small sharp
/// edges), and a box gets its edges and corners exactly.
fn feature_angle() -> f64 {
    std::env::var("FC_FEATURE_ANGLE").ok().and_then(|v| v.parse().ok()).unwrap_or(40.0)
}

/// A wall point whose snapped position is within this share of its wall faces' size from a sharp
/// edge is put on the edge. Less than half, so that two rows of points never both go onto it.
const LOCK_DISTANCE: f64 = 0.4;

/// The same for a point where the stepped wall itself turns a corner: the edge of a box lies up to
/// half a cell from the edge of its steps. With [`LOCK_DISTANCE`] for these as well, one edge in five
/// was cut off: a building half a cell off the lines of the mesh lost that much of its corner.
const CORNER_LOCK_DISTANCE: f64 = 0.6;

/// The same for a point between the faces of two surfaces with names of their own that meet at a sharp edge, such as
/// the side of a pipe and its end: there the two sets of faces meet as well, so the point belongs on the edge.
const BETWEEN_LOCK_DISTANCE: f64 = 1.0;

/// Only edges that belong to a chain of sharp edges at least this many wall faces long are
/// followed: the small sharp edges of a detailed surface (the bumps of a model) are not worth
/// a wall point each, and chasing them spoils the cells around.
const MIN_CHAIN: f64 = 6.0;

/// The wall point nearest to a corner of the sharp edges goes onto the corner when it is within
/// this share of its wall faces' size from it.
const CORNER_DISTANCE: f64 = 0.6;

/// Two sharp edges that run side by side nearer to each other than this share of the distance between the wall points that
/// belong there are the rim of a sheet: no point of it stays off its edge for being near to one across the rim.
const RIM: f64 = 0.5;

/// The same up to this share for a wall face that lies between the two, on a sheet or a bar one cell wide in the mesh (which can
/// have up to twice that): with its points on both of them it has none that runs across it.
const BAR: f64 = 2.0;

impl Nearest {
    fn new(tris: &[[V3; 3]], features: FeatureLines) -> Nearest {
        let boxes = tris.iter().map(|t| Aabb::of_points(t.iter())).collect();
        Nearest { tris: tris.to_vec(), bvh: Bvh::new(boxes), features }
    }

    /// Is there a sharp edge or corner of the surface within `r` of `p`: two triangles there
    /// whose normals differ by more than `max_angle` degrees, or an edge to another surface?
    ///
    /// Beside the edge where a thin part runs out, its other side is within `r` as well. That makes no edge of a point
    /// of this side (`wall` and `way` as in [`Nearest::find_near`]): only one on the edge itself has to stay.
    fn is_feature(&self, p: V3, r: f64, max_angle: f64, wall: V3, way: f64) -> bool {
        let q = Aabb {
            lo: [p[0] - r, p[1] - r, p[2] - r],
            hi: [p[0] + r, p[1] + r, p[2] + r],
        };
        let mut normals: Vec<V3> = Vec::new();
        let mut thin = false;
        self.bvh.query_box(&q, |i| {
            let t = &self.tris[i];
            if norm(sub(closest_on_triangle(p, t), p)) <= r {
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let l = norm(n);
                if way * dot(n, wall) < -0.5 * l * norm(wall) {
                    thin = true;
                } else if l > 0.0 {
                    normals.push(scale(n, 1.0 / l));
                }
            }
        });
        let cos = max_angle.to_radians().cos();
        let near = if thin { 0.01 * r } else { r };
        self.features.nearest(p, near, 0.0).is_some() || normals.iter().any(|a| normals.iter().any(|b| dot(*a, *b) < cos))
    }

    /// Does the part run out sharp by `p`: do its two sides meet in an edge within `r` of it?
    fn ends_sharp(&self, p: V3, r: f64) -> bool {
        let (tol, cos) = (1e-6 * r, TAIL_FOLD_DEG.to_radians().cos());
        let folds_back = |c: V3| {
            let mut normals: Vec<V3> = Vec::new();
            self.bvh.query_box(&Aabb { lo: c.map(|v| v - tol), hi: c.map(|v| v + tol) }, |i| {
                let t = &self.tris[i];
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                if norm(n) > 0.0 && norm(sub(closest_on_triangle(c, t), c)) <= tol {
                    normals.push(scale(n, 1.0 / norm(n)));
                }
            });
            normals.iter().any(|a| normals.iter().any(|b| dot(*a, *b) < cos))
        };
        self.features.nearest_where(p, r, 0.0, folds_back).is_some()
    }

    /// The nearest surface point within `r` of `p`.
    fn find(&self, p: V3, r: f64) -> Option<V3> {
        self.find_where(p, r, |_| true)
    }

    /// The nearest surface point within `r` of `p` on a triangle that lies within 60° of the wall
    /// there, whose faces round `p` add up to the area `wall`.
    fn find_facing(&self, p: V3, r: f64, wall: V3) -> Option<V3> {
        self.find_where(p, r, |t| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            dot(n, wall).abs() > 0.5 * norm(n) * norm(wall)
        })
    }

    /// The nearest surface point within `r` of `p` that is not on the other side of a thin part: not on a triangle that
    /// faces away from the wall, whose area there is `wall`. `way`: see [`own_side`].
    fn find_near(&self, p: V3, r: f64, wall: V3, way: f64) -> Option<V3> {
        if way == 0.0 {
            return self.find(p, r);
        }
        self.find_where(p, r, |t| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            way * dot(n, wall) > -0.5 * norm(n) * norm(wall)
        })
    }

    fn find_where(&self, p: V3, r: f64, wanted: impl Fn(&[V3; 3]) -> bool) -> Option<V3> {
        self.nearest_of(p, r, |t| wanted(t).then(|| closest_on_triangle(p, t)))
    }

    /// The nearest point within `r` of `p` where the surface meets the plane through `p` with the unit
    /// normal `n`: the foot of a wall on the ground. Only of triangles that rise from the plane at 45° or
    /// more, since under a belly or beside a wheel's contact with the road the foot would run far in under
    /// the part, and that lie within 60° of the wall there (`wall` as in [`Nearest::find_facing`], zero for
    /// any), on its own side of a thin part (`way`, as in [`Nearest::find_near`]). Within `tol` of the plane is on it.
    fn find_foot(&self, p: V3, r: f64, n: V3, wall: V3, way: f64, tol: f64) -> Option<V3> {
        let along = |v: V3| sub(v, scale(n, dot(v, n)));
        let wall = along(wall);
        self.nearest_of(p, r, |t| {
            let a = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let side = along(a);
            let facing = if way == 0.0 { dot(side, wall).abs() } else { way * dot(side, wall) };
            if norm(side) < std::f64::consts::FRAC_1_SQRT_2 * norm(a) || facing < 0.5 * norm(side) * norm(wall) {
                return None;
            }
            cut(t, p, n, tol).map(|[a, b]| closest_on_segment(p, a, b))
        })
    }

    /// The nearest to `p`, within `r` of it, of the points `place` gives for the triangles near it.
    fn nearest_of(&self, p: V3, r: f64, place: impl Fn(&[V3; 3]) -> Option<V3>) -> Option<V3> {
        let q = Aabb {
            lo: [p[0] - r, p[1] - r, p[2] - r],
            hi: [p[0] + r, p[1] + r, p[2] + r],
        };
        let mut best: Option<(f64, V3)> = None;
        self.bvh.query_box(&q, |i| {
            let Some(c) = place(&self.tris[i]) else { return };
            let d = norm(sub(c, p));
            if d <= r && best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, c));
            }
        });
        best.map(|(_, c)| c)
    }
}

/// Does the triangle that one first meets on the way `d` from `from` face that way (1) or against it (-1)? 0 when there
/// is none, or when it is met on an edge between two that differ.
fn first_met(nears: &[Nearest], from: V3, d: V3) -> f64 {
    let mut first = (f64::INFINITY, 0.0);
    for near in nears {
        near.bvh.query_ray(from, d, 1.0, |i| {
            let t = &near.tris[i];
            if let Some(at) = crate::octree::segment_triangle(from, d, t).filter(|at| *at < first.0 + 1e-9) {
                let way = dot(cross(sub(t[1], t[0]), sub(t[2], t[0])), d).signum();
                first = if at < first.0 - 1e-9 || way == first.1 { (at, way) } else { (at.min(first.0), 0.0) };
            }
        });
    }
    first.1
}

/// Put the points of a wall that would go to the other side of a thin part onto their own side of it.
///
/// Where a part is thinner than the cells, the steps along one of its sides can lie nearer to the other side. A point
/// that went there took its wall faces with it: the two sides of the mesh fell on one another, nothing was left of the
/// part between them, and the flow passed through.
///
/// The two sides can be surfaces with names of their own. A point at the rim is then on the steps of both, and belongs
/// to the one that is its own side.
///
/// Returns for each point of the wall which way the triangles of its own side face: the way the wall's area does (1),
/// against it (-1), or not known (0). They are the ones met first on the way from the cells at the wall into the part.
/// Where those ways lead past the edge at which the part runs out, some to one side of it and some to the other, it is
/// what the points beside it have. The later searches for a place on the surface keep to that side.
#[allow(clippy::too_many_arguments)]
fn own_side(mesh: &PolyMesh, names: &[&str], wall: &Wall, held: &Held, nears: &[Nearest], patch_of: &mut [usize], reach: &[f64], target: &mut [Option<V3>]) -> Vec<f64> {
    let x = mesh.points();
    let mut cells: Vec<Vec<usize>> = vec![Vec::new(); x.len()];
    for &f in &wall.faces {
        for &p in mesh.face(f) {
            if !cells[p].contains(&mesh.owner()[f]) {
                cells[p].push(mesh.owner()[f]);
            }
        }
    }
    // the surfaces that the faces round each point are on
    let mut on: Vec<Vec<usize>> = vec![Vec::new(); x.len()];
    for (k, patch) in names.iter().enumerate().filter_map(|(k, name)| Some((k, mesh.patch(name)?))) {
        for &p in patch.faces().flat_map(|f| mesh.face(f)) {
            if !on[p].contains(&k) {
                on[p].push(k);
            }
        }
    }
    let most = |sum: f64| if sum == 0.0 { 0.0 } else { sum.signum() };
    let met: Vec<f64> = (0..x.len())
        .into_par_iter()
        .with_min_len(1024)
        .map(|p| {
            // into the part, along the ground for the foot of a wall
            let into = held.along(p, wall.area[p]);
            let into = scale(into, reach[p] / norm(into).max(1e-300));
            most(cells[p].iter().map(|&c| first_met(nears, mesh.cell_centres()[c], into)).sum())
        })
        .collect();
    let of = |p: usize| -> (f64, Option<V3>, usize) {
        let way = if met[p] == 0.0 { most(wall.nbrs[p].iter().map(|&q| met[q]).sum()) } else { met[p] };
        let k = patch_of[p];
        let (Some(near), area) = (nears.get(k), wall.area[p]) else { return (0.0, target[p], k) };
        let Some(t) = target[p] else { return (way, None, k) };
        // the nearest place of this side, where the point's is on the other one
        let off = |q: V3| norm(sub(q, x[p]));
        let next = near.find_near(x[p], reach[p], area, way);
        if let Some(q) = next.filter(|&q| off(q) <= off(t) + 1e-9 * reach[p]) {
            // (midway between the two sides that can be as near)
            let here = near.find_near(t, 1e-9 * reach[p], area, way).is_some();
            return (way, Some(if here { t } else { q }), k);
        }
        let own = |t: &[V3; 3]| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            way * dot(n, area) > 0.5 * norm(n) * norm(area)
        };
        let places = on[p].iter().filter_map(|&k| Some((nears[k].find_where(x[p], 0.75 * reach[p], own)?, k)));
        let (t, k) = places.min_by(|a, b| off(a.0).total_cmp(&off(b.0))).unwrap_or((next.unwrap_or(t), k));
        (way, Some(t), k)
    };
    let found: Vec<(f64, Option<V3>, usize)> =
        (0..x.len()).into_par_iter().with_min_len(1024).map(|p| if cells[p].is_empty() { (0.0, target[p], patch_of[p]) } else { of(p) }).collect();
    let mut turned = 0;
    for (p, &(_, t, k)) in found.iter().enumerate() {
        turned += usize::from(target[p] != t);
        (target[p], patch_of[p]) = (t, k);
    }
    if std::env::var("FC_DBG_SNAP").is_ok() {
        eprintln!("snap: {turned} points put back onto their own side of a thin part");
    }
    found.into_iter().map(|(way, ..)| way).collect()
}

/// The line in which triangle `t` meets the plane through `at` with the unit normal `n`; none when it
/// misses it or lies in it. Corners within `tol` of the plane are on it.
fn cut(t: &[V3; 3], at: V3, n: V3, tol: f64) -> Option<[V3; 2]> {
    let height = t.map(|v| dot(sub(v, at), n));
    let side = height.map(|h| if h.abs() <= tol { 0.0 } else { h });
    let mut ends = Vec::with_capacity(3);
    for i in 0..3 {
        let j = (i + 1) % 3;
        if side[i] == 0.0 {
            ends.push(sub(t[i], scale(n, height[i])));
        } else if side[i] * side[j] < 0.0 {
            ends.push(add(t[i], scale(sub(t[j], t[i]), side[i] / (side[i] - side[j]))));
        }
    }
    match ends[..] {
        [a] => Some([a, a]),
        [a, b] => Some([a, b]),
        _ => None,
    }
}

/// What the boundaries that are not snapped leave of the freedom of the points on them.
struct Held {
    /// The planes of these boundaries, by unit normal and distance from the origin.
    planes: Vec<(V3, f64)>,
    /// For each point 0 where none of them holds it, 1 where it stays as it is (two planes meet there),
    /// and k + 2 where it may slide along plane k: the ground a part stands on.
    by: Vec<u8>,
}

impl Held {
    fn new(mesh: &PolyMesh, patches: &[(String, std::ops::Range<usize>)], snapped: &[&str]) -> Held {
        let mut held = Held { planes: Vec::new(), by: vec![0; mesh.n_points()] };
        for f in patches.iter().filter(|(name, _)| !snapped.contains(&name.as_str())).flat_map(|(_, faces)| faces.clone()) {
            let (a, c) = (mesh.face_areas()[f], mesh.face_centres()[f]);
            let area = norm(a);
            let flat = area > 0.0;
            let n = if flat { scale(a, 1.0 / area) } else { a };
            let same = |&(m, d): &(V3, f64)| dot(m, n) > 1.0 - 1e-12 && (dot(m, c) - d).abs() < 1e-6 * area.sqrt();
            let k = match held.planes.iter().position(same) {
                Some(k) => k as u8 + 2,
                // the sides of a domain are few; a curved boundary has many, and holds its points
                None if flat && held.planes.len() < 64 => {
                    held.planes.push((n, dot(n, c)));
                    held.planes.len() as u8 + 1
                }
                None => 1,
            };
            for &p in mesh.face(f) {
                held.by[p] = if held.by[p] == 0 || held.by[p] == k { k } else { 1 };
            }
        }
        held
    }

    /// Is the place `x` on one of the planes, within `tol`? An edge the surface has there, such as the lower
    /// edge of a box that stands on the ground, is for the feet of its walls ([`put_feet`]). Half way up a
    /// coarse cell a wall point is within reach of it too, and would flatten the cell under it.
    fn has(&self, x: V3, tol: f64) -> bool {
        self.planes.iter().any(|&(n, d)| (dot(n, x) - d).abs() <= tol)
    }

    fn free(&self, p: usize) -> bool {
        self.by[p] == 0
    }

    /// The unit normal of the one plane point `p` may slide along.
    fn plane(&self, p: usize) -> Option<V3> {
        (self.by[p] as usize).checked_sub(2).map(|k| self.planes[k].0)
    }

    /// The part of the move `d` of point `p` that keeps it on its plane.
    fn along(&self, p: usize, d: V3) -> V3 {
        self.plane(p).map_or(d, |n| sub(d, scale(n, dot(n, d))))
    }
}

/// Within this share of a wall cell from the ground a corner of the surface is on it: parts are put
/// on the ground to the last digit of their file, not of the computer.
const ON_PLANE: f64 = 1e-3;

/// Smallest distance of a cell centre from the plane of one of its boundary faces, relative to
/// the square root of the face's area.
pub const MIN_WALL_DISTANCE: f64 = 0.06;

/// Is cell `c` valid: every tetrahedron (face centre, edge, cell centre) of its faces positive,
/// and no internal face of it above `max_non_ortho` degrees?
pub(crate) fn cell_fault(m: &PolyMesh, c: usize, cos_max: f64) -> Option<&'static str> {
    trial_fault(m, c, cos_max, Check::Full)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Check {
    Full,
    Skip,
    Guarded,
    Geometry,
}

fn trial_fault(m: &PolyMesh, c: usize, cos_max: f64, check: Check) -> Option<&'static str> {
    if check == Check::Skip {
        return None;
    }
    let guarded = matches!(check, Check::Guarded | Check::Geometry);
    let (fc, fa, cc, vol) = (m.face_centres(), m.face_areas(), m.cell_centres(), m.cell_volumes());
    let (own, nb) = (m.owner(), m.neighbour());
    let v = vol[c];
    if v.is_nan() || v <= 0.0 || (guarded && !v.is_finite()) {
        return Some("volume");
    }
    let n_faces = m.cell_faces(c).len() as f64;
    for &f in m.cell_faces(c) {
        let out = if own[f] == c { 1.0 } else { -1.0 };
        let pts = m.face(f);
        let x = sub(cc[c], fc[f]);
        for k in 0..pts.len() {
            let a = sub(m.points()[pts[k]], fc[f]);
            let b = sub(m.points()[pts[(k + 1) % pts.len()]], fc[f]);
            // an outward face triangle and the cell centre behind it make a positive volume
            let t = -out * dot(cross(a, b), x) / 6.0;
            let minimum = if check == Check::Geometry { 0.0 } else { 1e-3 * v / (n_faces * pts.len() as f64) };
            if t <= minimum || (guarded && !t.is_finite()) {
                return Some("inverted");
            }
        }
        if guarded {
            // Even a cell already outside numerical limits must stay on its
            // side of every face. Test individual faces, including boundaries.
            let direction = out * dot(sub(fc[f], cc[c]), fa[f]);
            if !direction.is_finite() || direction <= 0.0 {
                return Some("folded");
            }
            if f < m.n_internal_faces() {
                let crossing = dot(sub(m.neighbour_centre(f), cc[own[f]]), fa[f]);
                if !crossing.is_finite() || crossing <= 0.0 {
                    return Some("folded");
                }
            }
            if check == Check::Geometry {
                continue;
            }
        }
        if f < m.n_internal_faces() {
            let d = sub(cc[nb[f]], cc[own[f]]);
            if dot(d, fa[f]) < cos_max * norm(d) * norm(fa[f]) {
                return Some("non-orthogonal");
            }
        } else {
            // not flattened onto a boundary face: the centre stays at least MIN_WALL_DISTANCE
            // of the face's size off its plane (a sliver at a hull's bow sat 0.64 mm off a
            // 15 mm face and drove a VOF run unstable)
            let a = norm(fa[f]);
            if dot(sub(fc[f], cc[c]), fa[f]) / a.max(1e-300) < MIN_WALL_DISTANCE * a.sqrt() {
                return Some("wall distance");
            }
        }
    }
    None
}

pub(crate) fn cell_ok(m: &PolyMesh, c: usize, cos_max: f64) -> bool {
    cell_fault(m, c, cos_max).is_none()
}

/// Sharp edges and corners of the surface (triangles within a tenth of a wall cell whose normals
/// differ by more than this, degrees) keep their wall points where snapping put them.
const FEATURE_ANGLE: f64 = 25.0;

/// A wall and its smoothing band have fixed topology throughout the line search.
/// A changed vertex affects only the faces using it and the cells on either side.
/// Keep indices in mesh order. Each parallel job runs the same geometric formula
/// in the same vertex or face order as PolyMesh::update_geometry.
struct Motion {
    points: Vec<usize>,
    faces: Vec<usize>,
    cells: Vec<usize>,
    face_buffer: Vec<(V3, V3)>,
    cell_buffer: Vec<(V3, f64)>,
}

impl Motion {
    fn new(mesh: &PolyMesh, points: Vec<usize>) -> Self {
        let mut active = vec![false; mesh.n_points()];
        for &p in &points {
            active[p] = true;
        }
        let mut touched = vec![false; mesh.n_cells()];
        let mut faces = Vec::new();
        for (f, pts) in mesh.faces().enumerate() {
            if pts.iter().any(|&p| active[p]) {
                faces.push(f);
                touched[mesh.owner()[f]] = true;
                if f < mesh.n_internal_faces() {
                    touched[mesh.neighbour()[f]] = true;
                }
            }
        }
        let cells = (0..mesh.n_cells()).filter(|&c| touched[c]).collect();
        Self { points, faces, cells, face_buffer: Vec::new(), cell_buffer: Vec::new() }
    }

    fn apply(&mut self, mesh: &mut PolyMesh, start: &[V3], delta: &[V3], share: &[f64]) {
        for &p in &self.points {
            mesh.points[p] = add(start[p], scale(delta[p], share[p]));
        }
        if mesh.coupled().is_some() {
            // A periodic transform or an interface may also need refreshing.
            mesh.update_geometry();
            return;
        }
        self.faces.par_iter().with_min_len(256).map_init(Vec::new, |buf, &f| {
            buf.clear();
            buf.extend(mesh.face(f).iter().map(|&p| mesh.points()[p]));
            polygon(buf)
        }).collect_into_vec(&mut self.face_buffer);
        for (&f, &(centre, area)) in self.faces.iter().zip(&self.face_buffer) {
            mesh.face_centre[f] = centre;
            mesh.face_area[f] = area;
        }
        self.cells.par_iter().with_min_len(256)
            .map(|&c| cell_geometry_at(mesh, c))
            .collect_into_vec(&mut self.cell_buffer);
        for (&c, &(centre, volume)) in self.cells.iter().zip(&self.cell_buffer) {
            mesh.cell_centre[c] = centre;
            mesh.cell_volume[c] = volume;
        }
    }

    /// For a partial move only failures incident on active points limit the step.
    /// Visit the points only on a failure, instead of sorting the point-to-cell
    /// lists of the entire smoothing band on every attempt.
    fn failures(&self, mesh: &PolyMesh, checks: &[Check], cos_max: f64,
                active: impl Fn(usize) -> bool + Sync) -> Vec<usize> {
        self.cells.par_iter().with_min_len(256).copied().filter(|&c| {
            trial_fault(mesh, c, cos_max, checks[c]).is_some()
                && mesh.cell_face_points(c).any(&active)
        }).collect()
    }
}

/// Jacobi sweeps: all reads use the previous sweep. The sum for each point
/// follows its original edge order, independent of the Rayon worker count.
/// Points on the ground stay on it.
fn diffuse(free: &[usize], nbrs: &[Vec<usize>], held: &Held, layers: usize, delta: &mut [V3], scratch: &mut Vec<V3>) {
    for _ in 0..4 * layers.max(1) {
        free.par_iter()
            .with_min_len(2048)
            .map(|&p| {
                let mut sum = [0.0; 3];
                for &q in &nbrs[p] {
                    sum = add(sum, delta[q]);
                }
                held.along(p, scale(sum, 1.0 / nbrs[p].len() as f64))
            })
            .collect_into_vec(scratch);
        for (&p, &d) in free.iter().zip(scratch.iter()) {
            delta[p] = d;
        }
    }
}

/// The snapped wall of a mesh, point by point.
struct Wall {
    /// Its faces.
    faces: Vec<usize>,
    /// The points each one is joined to by an edge of a wall face.
    nbrs: Vec<Vec<usize>>,
    /// The areas of the wall faces round it, added up.
    area: Vec<V3>,
    /// The same without their directions: larger where the wall turns there.
    size: Vec<f64>,
}

impl Wall {
    fn new(mesh: &PolyMesh, patches: &[(String, std::ops::Range<usize>)], snapped: &[&str]) -> Wall {
        let np = mesh.n_points();
        let faces = patches.iter().filter(|(name, _)| snapped.contains(&name.as_str())).flat_map(|(_, faces)| faces.clone()).collect();
        let mut w = Wall { faces, nbrs: vec![Vec::new(); np], area: vec![[0.0; 3]; np], size: vec![0.0; np] };
        for &f in &w.faces {
            let pts = mesh.face(f);
            let a = mesh.face_areas()[f];
            for i in 0..pts.len() {
                let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                if !w.nbrs[p].contains(&q) {
                    w.nbrs[p].push(q);
                }
                if !w.nbrs[q].contains(&p) {
                    w.nbrs[q].push(p);
                }
                w.area[p] = add(w.area[p], a);
                w.size[p] += norm(a);
            }
        }
        w
    }

    /// Does the wall turn a corner at `p`: do its faces there look different ways?
    fn turns(&self, p: usize) -> bool {
        norm(self.area[p]) < 0.9 * self.size[p]
    }
}

struct Relax<'a> {
    nears: &'a [Nearest],
    patch_of: &'a [usize],
    target: &'a [Option<V3>],
    reach: &'a [f64],
    /// Which way the triangles of each point's own side face (see [`own_side`]).
    way: &'a [f64],
    s: &'a [f64],
    layer: &'a [usize],
    nbrs: &'a [Vec<usize>],
    held: &'a Held,
    checks: &'a [Check],
    layers: usize,
    cos_max: f64,
    patches: &'a [(String, std::ops::Range<usize>)],
    snapped: Vec<&'a str>,
    seams: &'a BTreeMap<(usize, usize), FeatureLines>,
    on_seams: &'a BTreeMap<usize, SeamPoint>,
    /// The points the snap held back go on towards their surface while the wall is made even
    /// (see [`snap_inside`]); otherwise they stay where the snap left them.
    retry: bool,
}

/// Slide the snapped wall points along the surface towards the average of their wall
/// neighbours, so the wall faces become even.
///
/// Snapping a stepped wall onto a shallow surface squeezes the risers of the steps into slivers
/// (a face a sixth as wide as it is long) beside treads that stretch over the surface; a prism
/// stack grown on a sliver leans against its neighbours at 70 to 85°. Every move is projected
/// back onto the surface, points at sharp edges stay, the fluid points near the wall follow with
/// a smoothed share of the move, and a move that spoils a cell is halved, or dropped.
///
/// Round a thin part the wall folds back on itself at a rim, and the average of all its neighbours would draw a point
/// of the rim in: a plate of 3 mm in cells of 60 lost 3 % of its area. So a point there that is not on a sharp edge
/// goes by the two beside it on the rim, along it or outwards. Not at a sharp tail, whose few points off the edge go with
/// the others: lined up with those on it, they gave strips of faces again where a wing stands askew in the mesh, and a
/// whole row at its tail went without wall layers.
///
/// With [`Relax::retry`] the points the snap held back move too, and as a move ends on the
/// surface, they reach it as soon as the even wall around them leaves them the room.
fn relax_wall(mesh: &mut PolyMesh, r: &Relax, motion: &mut Motion, rounds: usize, progress: &Progress) -> Result<(), MeshError> {
    let np = mesh.n_points();
    let Wall { faces, nbrs: wall_nbrs, area: mut normal, .. } = Wall::new(mesh, r.patches, &r.snapped);
    let mut movable: Vec<usize> = Vec::new();
    // for each point of a rim those beside it there, and the ones that go by them with their other neighbours
    let mut rim: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for ([a, b], _) in tail_edges(mesh, faces.into_iter()) {
        rim.entry(a).or_default().push(b);
        rim.entry(b).or_default().push(a);
    }
    let mut on_rim: Vec<(usize, Vec<usize>, Vec<usize>)> = Vec::new();
    let ready = |p: usize| r.retry || r.s[p] >= 0.999;
    for p in 0..np {
        // (the foot on the ground stays on the line where the surface meets it)
        if r.target[p].is_none() || !ready(p) || wall_nbrs[p].len() < 3 || !r.held.free(p) {
            continue;
        }
        let l = norm(normal[p]);
        if l <= 0.0 {
            continue;
        }
        normal[p] = scale(normal[p], 1.0 / l);
        if r.on_seams.contains_key(&p) {
            continue;
        }
        let (h, near, at) = (0.5 * r.reach[p], &r.nears[r.patch_of[p]], mesh.points()[p]);
        if near.is_feature(at, 0.1 * h, FEATURE_ANGLE, normal[p], r.way[p]) {
            continue;
        }
        match rim.get(&p).filter(|_| !near.ends_sharp(at, r.reach[p])) {
            None => movable.push(p),
            Some(beside) if beside.len() == 2 => on_rim.push((p, beside.clone(), wall_nbrs[p].iter().copied().filter(|q| !beside.contains(q)).collect())),
            // where the rim ends or parts
            Some(_) => {}
        }
    }
    // the points on the lines between surfaces slide along the lines
    let sliding: Vec<(usize, &FeatureLines, [usize; 2])> = r.on_seams.iter().filter(|(p, _)| ready(**p)).filter_map(|(&p, at)| Some((p, &r.seams[&at.line], at.along?))).collect();
    // ... and those held back from their place on a corner of a line go on towards it
    let to_corner: Vec<(usize, V3)> = r.on_seams.iter().filter(|(p, at)| r.retry && at.along.is_none() && r.s[**p] < 0.999).filter_map(|(&p, _)| Some((p, r.target[p]?))).collect();
    let free: Vec<usize> = (0..np).filter(|&p| r.layer[p] != usize::MAX && r.layer[p] > 0).collect();
    let mut done = 0;
    let mut cur = mesh.points().to_vec();
    let mut delta = vec![[0.0; 3]; np];
    let mut share = vec![1.0f64; np];
    let mut scratch = Vec::with_capacity(free.len().max(movable.len()));
    for round in 0..rounds {
        progress.check()?;
        for &p in &motion.points {
            cur[p] = mesh.points()[p];
            delta[p] = [0.0; 3];
            share[p] = 1.0;
        }
        movable.par_iter().with_min_len(64).map(|&p| {
            let mut avg = [0.0; 3];
            for &q in &wall_nbrs[p] {
                avg = add(avg, cur[q]);
            }
            let avg = scale(avg, 1.0 / wall_nbrs[p].len() as f64);
            let mv = sub(avg, cur[p]);
            let tangent = sub(mv, scale(normal[p], dot(normal[p], mv)));
            let trial = add(cur[p], scale(tangent, 0.5));
            r.nears[r.patch_of[p]].find_near(trial, r.reach[p], normal[p], r.way[p])
                .map_or([0.0; 3], |q| sub(q, cur[p]))
        }).collect_into_vec(&mut scratch);
        for (&p, &d) in movable.iter().zip(&scratch) {
            delta[p] = d;
        }
        for (p, beside, others) in &on_rim {
            let p = *p;
            let to_middle = |of: &[usize]| scale(of.iter().fold([0.0; 3], |sum, &q| add(sum, sub(cur[q], cur[p]))), 1.0 / of.len() as f64);
            let (along, inwards) = (scale(to_middle(beside), 0.5), to_middle(others));
            let along = sub(along, scale(inwards, (dot(along, inwards) / dot(inwards, inwards)).max(0.0)));
            delta[p] = r.nears[r.patch_of[p]].find(add(cur[p], along), r.reach[p]).map_or([0.0; 3], |q| sub(q, cur[p]));
        }
        for &(p, line, [a, b]) in &sliding {
            let trial = add(scale(cur[p], 0.5), scale(add(cur[a], cur[b]), 0.25));
            delta[p] = line.nearest(trial, r.reach[p], 0.0).map_or([0.0; 3], |q| sub(q, cur[p]));
        }
        for &(p, corner) in &to_corner {
            delta[p] = sub(corner, cur[p]);
        }
        diffuse(&free, r.nbrs, r.held, r.layers, &mut delta, &mut scratch);
        let mut ok = false;
        // a move that spoils a cell is shrunk on the points of that cell, to nothing after four
        // tries, so the round always ends with a valid mesh and only the stuck points stay put
        for attempt in 0..40 {
            progress.check()?;
            motion.apply(mesh, &cur, &delta, &share);
            let bad = motion.failures(mesh, r.checks, r.cos_max, |p| delta[p] != [0.0; 3]);
            if bad.is_empty() {
                ok = true;
                break;
            }
            let f = if attempt < 4 { 0.25 } else { 0.0 };
            for c in bad {
                for p in mesh.cell_points(c) {
                    share[p] *= f;
                }
            }
        }
        if !ok {
            mesh.set_points(cur);
            break;
        }
        done = round + 1;
        // settled: the biggest move this round is a thousandth of a wall cell
        let biggest = movable.iter().map(|&p| norm(delta[p]) * share[p] / (0.5 * r.reach[p]).max(1e-300)).fold(0.0f64, f64::max);
        if std::env::var("FC_DBG_SNAP").is_ok() {
            let frozen = movable.iter().filter(|&&p| share[p] < 1.0).count();
            eprintln!("relax round {round}: biggest move {biggest:.4} of a wall cell, {frozen} of {} points held back this round", movable.len());
        }
        if biggest < 1e-3 {
            break;
        }
    }
    if std::env::var("FC_DBG_SNAP").is_ok() {
        eprintln!("relaxed {done} of {rounds} rounds, {} of the wall points free to move", movable.len());
    }
    Ok(())
}

/// Put the wall points nearest to the sharp edges of the surfaces onto them, so that an edge
/// is a line of wall points (a ridge of the wall) and not a chamfer cut across it by faces whose
/// points snapped to either side. `target` holds where each point snaps to on the surface; the
/// points put on an edge get their new target there, and `locked` marks them.
///
/// A point goes onto an edge when its snapped position is within [`LOCK_DISTANCE`] of its wall
/// faces' size from it ([`CORNER_LOCK_DISTANCE`] where the wall turns a corner, and those points go
/// first), unless a neighbour of it is on the same place already, or by itself less than half as far
/// from it: under the ridge of a roof in line with the mesh the top step is two cells wide, and its
/// corners on either side went onto the ridge along with its middle, a row of faces a thousandth of
/// a cell wide. The point nearest to each corner goes onto the corner. A wall face is never left with
/// three points on one line, or two diagonal ones (the line would run across the face): the farthest
/// of its points then stay off the edge. One that lies between two edges keeps them all.
/// An edge or a corner in the plane of another boundary, where a box stands on the ground, gets none
/// of them: it is for the feet of the walls ([`put_feet`]).
///
/// The points between two named surfaces go before all others ([`BETWEEN_LOCK_DISTANCE`]), and all
/// of them go: neighbours on the same place are moved apart after this ([`part_places`]), and a face
/// at a corner of the steps may have three of its points on the edge, as faces have on a stepped
/// wall anywhere. The points round the rim of a sheet thinner than its cells go with them ([`RIM`]).
///
/// Returns the points on an edge, whether each is at a corner, and those between two surfaces or on a rim.
#[allow(clippy::too_many_arguments)]
fn lock_features(
    mesh: &PolyMesh,
    patches: &[(String, std::ops::Range<usize>)],
    snapped: &[&str],
    nears: &[Nearest],
    patch_of: &[usize],
    reach: &[f64],
    wall: &Wall,
    held: &Held,
    target: &mut [Option<V3>],
) -> (HashMap<usize, bool>, HashSet<usize>) {
    let np = target.len();
    // the surfaces of the points that more than one has
    let mut on: HashMap<usize, Vec<usize>> = HashMap::new();
    for (idx, name) in snapped.iter().enumerate() {
        for f in patches.iter().filter(|(n, _)| n == name).flat_map(|(_, faces)| faces.clone()) {
            for p in mesh.face(f) {
                let on = on.entry(*p).or_default();
                if !on.contains(&idx) {
                    on.push(idx);
                }
            }
        }
    }
    on.retain(|_, on| on.len() > 1);
    // the nearest place to `t` of an edge that two of the surfaces of the point `p` share
    let between = |p: usize, t: V3, h: f64| -> Option<V3> {
        let on = on.get(&p)?;
        let shared = |c: &V3| on.iter().filter(|&&i| nears[i].features.nearest(*c, 1e-6 * h, 0.0).is_some()).count() > 1;
        let edges = on.iter().filter_map(|&i| nears[i].features.nearest(t, BETWEEN_LOCK_DISTANCE * h, MIN_CHAIN * h)).filter(shared);
        edges.min_by(|a, b| norm(sub(*a, t)).total_cmp(&norm(sub(*b, t))))
    };
    let x = mesh.points();
    // Do the edges that `p` and its neighbour `q` go onto, at `a` and `b`, run side by side, nearer to each other than this share
    // of the distance between the two?
    let beside = |(p, a): (usize, V3), (q, b): (usize, V3), share: f64| nears[patch_of[p]].features.beside(a, &nears[patch_of[q]].features, b, share * norm(sub(x[p], x[q])));
    // the place on an edge nearest to that of each point where the wall turns a corner, unless it is between two surfaces
    let mut turning: HashMap<usize, V3> = HashMap::new();
    let mut near_edge: Vec<(u8, f64, usize, V3)> = Vec::new();
    for p in 0..np {
        let (Some(t), idx) = (target[p], patch_of[p]) else { continue };
        if idx == usize::MAX || nears[idx].features.is_empty() {
            continue;
        }
        let h = 0.5 * reach[p];
        let turns = wall.turns(p);
        let near = |within: f64| nears[idx].features.nearest_where(t, within * h, MIN_CHAIN * h, |c| !held.has(c, ON_PLANE * h));
        let two = between(p, t, h);
        if turns && two.is_none() {
            turning.extend(near(BETWEEN_LOCK_DISTANCE).map(|c| (p, c)));
        }
        let within = if turns { CORNER_LOCK_DISTANCE } else { LOCK_DISTANCE };
        if let Some((first, c)) = two.map(|c| (0, c)).or_else(|| near(within).map(|c| (if turns { 1 } else { 2 }, c))) {
            near_edge.push((first, norm(sub(c, t)), p, c));
        }
    }
    // The rim of a sheet that is thinner than its cells has an edge on either side, much nearer to each other than the points
    // that belong there. The points of the faces between them go onto them, each to the one of its own side, like the points
    // between two surfaces: one that stayed off since that across the rim was there already left a bite in the rim.
    // (Not the far ones: at a step of the wall such a face has points a cell further in too.)
    let across = |p: usize, q: usize| turning.get(&p).zip(turning.get(&q)).is_some_and(|(a, b)| beside((p, *a), (q, *b), RIM));
    let of_a_rim = |pts: &&[usize]| (0..pts.len()).any(|i| across(pts[i], pts[(i + 1) % pts.len()]));
    let by_the_rim = |p: &usize| turning.get(p).zip(target[*p]).is_some_and(|(c, t)| norm(sub(*c, t)) <= CORNER_LOCK_DISTANCE * 0.5 * reach[*p]);
    let of_rims: HashSet<usize> = wall.faces.iter().map(|&f| mesh.face(f)).filter(of_a_rim).flatten().copied().filter(by_the_rim).collect();
    if !of_rims.is_empty() {
        near_edge.retain(|(_, _, p, _)| !of_rims.contains(p));
        near_edge.extend(of_rims.iter().map(|&p| (0, norm(sub(turning[&p], target[p].unwrap())), p, turning[&p])));
    }
    // point → (the point of the edge it goes onto, its distance from it)
    let mut cand: HashMap<usize, (V3, f64)> = HashMap::new();
    near_edge.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)));
    let mut rim: HashSet<usize> = HashSet::new();
    for (first, d, p, c) in near_edge {
        let taken = |q: &usize| cand.get(q).is_some_and(|(there, _)| norm(sub(*there, c)) < 0.5 * norm(sub(x[p], x[*q])));
        let nearer = |q: &usize| target[*q].is_some_and(|t| norm(sub(t, c)) < 0.5 * d);
        if first == 0 {
            rim.insert(p);
        } else if wall.nbrs[p].iter().any(|q| taken(q) || nearer(q)) {
            continue;
        }
        cand.insert(p, (c, d));
    }
    // the wall point nearest to each corner, also of those on the surfaces that share it
    let mut nearest: Vec<(f64, usize, V3)> = Vec::new();
    let mut listed: HashMap<[u64; 3], usize> = HashMap::new();
    for (idx, near) in nears.iter().enumerate() {
        if near.features.corners.is_empty() {
            continue;
        }
        let pts: Vec<usize> = (0..np).filter(|&p| patch_of[p] == idx && target[p].is_some()).collect();
        let widest = pts.iter().map(|&p| 0.5 * reach[p]).fold(0.0f64, f64::max);
        let bvh = Bvh::new(pts.iter().map(|&p| Aabb::of_points([target[p].unwrap()].iter())).collect());
        for &(c, chain) in near.features.corners.iter().filter(|(c, _)| !held.has(*c, ON_PLANE * widest)) {
            let r = CORNER_DISTANCE * widest;
            let q = Aabb { lo: [c[0] - r, c[1] - r, c[2] - r], hi: [c[0] + r, c[1] + r, c[2] + r] };
            let mut best: Option<(f64, usize)> = None;
            bvh.query_box(&q, |i| {
                let p = pts[i];
                let d = norm(sub(target[p].unwrap(), c));
                if d <= CORNER_DISTANCE * 0.5 * reach[p] && chain >= MIN_CHAIN * 0.5 * reach[p] && best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, p));
                }
            });
            if let Some((d, p)) = best {
                let i = *listed.entry(c.map(f64::to_bits)).or_insert(nearest.len());
                if i == nearest.len() {
                    nearest.push((d, p, c));
                } else if d < nearest[i].0 {
                    nearest[i] = (d, p, c);
                }
            }
        }
    }
    let mut corners: HashSet<usize> = HashSet::new();
    for (_, p, c) in nearest {
        cand.insert(p, (c, 0.0));
        corners.insert(p);
        // (the corner of a sheet goes with the edges of its rim)
        if wall.nbrs[p].iter().any(|q| of_rims.contains(q)) {
            rim.insert(p);
        }
    }
    // no wall face with three points on an edge, or two across its diagonal, unless it lies between two edges, as those of a
    // sheet's rim and of a slender bar do
    for (name, faces) in patches {
        if !snapped.contains(&name.as_str()) {
            continue;
        }
        for f in faces.clone() {
            let pts = mesh.face(f);
            let on_two = |cand: &HashMap<usize, (V3, f64)>| {
                let place = |i: usize| cand.get(&pts[i % pts.len()]).map(|(c, _)| (pts[i % pts.len()], *c));
                (0..pts.len()).any(|i| place(i).zip(place(i + 1)).is_some_and(|(a, b)| beside(a, b, BAR)))
            };
            loop {
                let on: Vec<usize> = (0..pts.len()).filter(|&i| cand.contains_key(&pts[i])).collect();
                let across = on.len() == 2 && (on[1] - on[0]) % pts.len() != 1 && (on[0] + pts.len() - on[1]) % pts.len() != 1;
                let corner = on.len() == 3 && pts.len() > 3 && on.iter().all(|&i| rim.contains(&pts[i]));
                if corner || on.len() < 3 && !across || on_two(&cand) {
                    break;
                }
                // (the points between two surfaces last)
                let worst = on.iter().map(|&i| pts[i]).max_by(|a, b| rim.contains(b).cmp(&rim.contains(a)).then(cand[a].1.total_cmp(&cand[b].1))).unwrap();
                cand.remove(&worst);
            }
        }
    }
    rim.retain(|p| cand.contains_key(p));
    let put = |(p, (c, _)): (usize, (V3, f64))| {
        target[p] = Some(c);
        (p, corners.contains(&p))
    };
    (cand.into_iter().map(put).collect(), rim)
}

/// Put the feet of the walls, the points they share with the ground a part stands on or with a symmetry
/// plane, where the surface meets that plane, and the one nearest to each sharp corner of that line onto
/// the corner, marked in `locked`. Returns how many got a place.
///
/// They used to stay on the steps of the mesh, up to half a cell off the surface: the outline of a building
/// on the ground, and the whole profile of half a car or wing against a symmetry plane.
#[allow(clippy::too_many_arguments)]
fn put_feet(
    mesh: &PolyMesh,
    wall: &Wall,
    held: &Held,
    nears: &[Nearest],
    patch_of: &[usize],
    reach: &[f64],
    way: &[f64],
    locked: &mut HashMap<usize, bool>,
    target: &mut [Option<V3>],
) -> usize {
    let x = mesh.points();
    // by the surface and the plane they belong to
    let mut feet: HashMap<(usize, u8), Vec<usize>> = HashMap::new();
    for p in 0..x.len() {
        let (Some(n), Some(near)) = (held.plane(p), nears.get(patch_of[p])) else { continue };
        let tol = ON_PLANE * 0.5 * reach[p];
        target[p] = near.find_foot(x[p], 0.375 * reach[p], n, wall.area[p], way[p], tol).or_else(|| near.find_foot(x[p], 0.5 * reach[p], n, [0.0; 3], 0.0, tol));
        if target[p].is_some() {
            feet.entry((patch_of[p], held.by[p])).or_default().push(p);
        }
    }
    for (&(idx, by), feet) in &feet {
        let (n, d) = held.planes[by as usize - 2];
        let finest = feet.iter().map(|&p| 0.5 * reach[p]).fold(f64::INFINITY, f64::min);
        for (c, chain) in nears[idx].features.across(scale(n, d), n, ON_PLANE * finest) {
            let off = |p: usize| norm(sub(target[p].unwrap_or(x[p]), c));
            let fits = |p: usize| off(p) <= CORNER_DISTANCE * 0.5 * reach[p] && chain >= MIN_CHAIN * 0.5 * reach[p];
            if let Some(p) = feet.iter().copied().filter(|&p| fits(p)).min_by(|&a, &b| off(a).total_cmp(&off(b))) {
                target[p] = Some(add(x[p], held.along(p, sub(c, x[p]))));
                locked.insert(p, true);
            }
        }
    }
    feet.values().map(Vec::len).sum()
}

/// Two ends of a wall edge whose places on the surface are nearer to each other than this share of
/// the edge's length have fallen on one another.
const PINCHED: f64 = 0.02;

/// The same for two that are on the edge between two named surfaces: nothing moves them later on,
/// while points inside a surface are evened out ([`relax_wall`]).
const PINCHED_ON_EDGE: f64 = 0.5;

/// A wall face that its places on the surface leave less than this share of its width has fallen on a
/// line.
const FLATTENED: f64 = 0.25;

/// How wide the polygon `pts` is across its longest extent, on average.
fn width(pts: &[V3]) -> f64 {
    let longest = pts.iter().flat_map(|a| pts.iter().map(move |b| norm(sub(*a, *b)))).fold(0.0, f64::max);
    norm(polygon(pts).1) / longest.max(1e-300)
}

/// Move the places apart of wall points that snapping would put on one another; returns how many
/// points got a new place.
///
/// Where the cells change size along a flat wall, the wall of the coarse cells and that of the fine
/// ones can lie half a cell apart. The step between them stands straight out from the surface, and
/// both its ends have the same nearest point on it. A face of no size makes a cell of no volume, so
/// one of them was held back by a hair, a thousandth of a cell, every prism layer on the step got a
/// cell a millionth the size of its neighbours, and a plain building diverged on them. The ends now
/// share the space up to the points on either side of them: each goes to the middle of the places
/// round it, on the surface, or on the sharp edge it was put on. `rim`: the points between two
/// named surfaces, and those round the rim of a thin sheet.
///
/// So do all the points of a step that falls on a line ([`FLATTENED`]), as one does where the surface
/// slopes along the step and hardly across it: its long sides meet, while the ends of its short ones lie
/// well apart along them. The cells it would have flattened held its points back, a hair's width from
/// one another, and [`relax_wall`] leaves such points where they are. The prism layers on that needle
/// leaned over and were crushed between the ones beside them: a mirror housing, smooth all over, had 24
/// of them, and the air went by them at 500 m/s in a wind of 30. (The faces at a sharp edge are left as
/// they are: the points on the edge see to them.)
#[allow(clippy::too_many_arguments)]
fn part_places(
    mesh: &PolyMesh,
    wall: &Wall,
    held: &Held,
    nears: &[Nearest],
    patch_of: &[usize],
    reach: &[f64],
    way: &[f64],
    locked: &HashMap<usize, bool>,
    rim: &HashSet<usize>,
    target: &mut [Option<V3>],
) -> usize {
    let x = mesh.points();
    let near = |p: usize, q: usize| if rim.contains(&p) && rim.contains(&q) { PINCHED_ON_EDGE } else { PINCHED };
    // (not the two on either edge of a sheet's rim, which are that near)
    let across = |p: usize, q: usize| match (target[p], target[q]) {
        (Some(a), Some(b)) if rim.contains(&p) && rim.contains(&q) => nears[patch_of[p]].features.beside(a, &nears[patch_of[q]].features, b, RIM * norm(sub(x[p], x[q]))),
        _ => false,
    };
    let meets = |p: usize, q: usize| {
        let (Some(a), Some(b)) = (target[p], target[q]) else { return false };
        let apart = norm(sub(x[p], x[q]));
        norm(sub(a, b)) < near(p, q) * apart && !across(p, q)
    };
    let mut flattened: HashSet<usize> = HashSet::new();
    for face in wall.faces.iter().map(|&f| mesh.face(f)).filter(|face| !face.iter().any(|p| locked.contains_key(p))) {
        let (steps, places): (Vec<V3>, Vec<V3>) = face.iter().map(|&p| (x[p], target[p].unwrap_or(x[p]))).unzip();
        if width(&places) < FLATTENED * width(&steps) {
            flattened.extend(face.iter().filter(|p| target[**p].is_some()));
        }
    }
    // the point at a corner stays there
    let moves = |p: usize| flattened.contains(&p) || wall.nbrs[p].iter().any(|&q| meets(p, q));
    let moving: Vec<usize> = (0..x.len()).filter(|&p| locked.get(&p) != Some(&true) && moves(p)).collect();
    // the points of a 2D mesh stay in the plane of its front or its back
    let across = mesh.patches().iter().find(|p| p.kind == crate::PatchKind::Empty && p.len > 0).map(|p| mesh.face_areas()[p.start]);
    // ten rounds or so take them there
    for _ in 0..40 {
        let places: Vec<V3> = moving
            .iter()
            .map(|&p| {
                let (near, here) = (&nears[patch_of[p]], target[p].unwrap());
                let on_edge = locked.contains_key(&p);
                // along a sharp edge only the points on it count
                let round: Vec<V3> = wall.nbrs[p].iter().filter(|q| !on_edge || locked.contains_key(q)).map(|&q| target[q].unwrap_or(x[q])).collect();
                if round.len() < 2 {
                    return here;
                }
                let middle = scale(round.iter().fold([0.0; 3], |s, &q| add(s, q)), 1.0 / round.len() as f64);
                let step = scale(sub(middle, here), 0.7);
                let to = add(here, across.map_or(step, |a| sub(step, scale(a, dot(a, step) / dot(a, a)))));
                match held.plane(p) {
                    Some(n) => near.find_foot(add(here, held.along(p, sub(to, here))), reach[p], n, [0.0; 3], 0.0, ON_PLANE * 0.5 * reach[p]),
                    None if on_edge => near.features.nearest(to, reach[p], MIN_CHAIN * 0.5 * reach[p]),
                    None => near.find_near(to, reach[p], wall.area[p], way[p]),
                }
                .unwrap_or(here)
            })
            .collect();
        let furthest = moving.iter().zip(&places).map(|(&p, &to)| norm(sub(to, target[p].unwrap())) / reach[p]).fold(0.0, f64::max);
        for (&p, to) in moving.iter().zip(places) {
            target[p] = Some(to);
        }
        if furthest < 1e-3 {
            break;
        }
    }
    moving.len()
}

/// A wall point that two or more surfaces share, on the line where they meet.
struct SeamPoint {
    /// The two surfaces of the line.
    line: (usize, usize),
    /// Its neighbours along the line; none for a point that stays where it is, on a corner.
    along: Option<[usize; 2]>,
}

/// Put the points that two of the surfaces share onto the line where these surfaces meet: the
/// rim of an inlet, the edge between two named walls. `target` gets their place on the line. A
/// point three surfaces share goes onto the corner where the lines between them meet, and the
/// point nearest to a corner of a line (a rectangular duct's inlet has four) onto the corner.
/// Surfaces with no edge in common (parts that overlap) have no line, and their points stay on
/// the first of the surfaces.
fn lock_seams(mesh: &PolyMesh, names: &[&str], seams: &BTreeMap<(usize, usize), FeatureLines>, x0: &[V3], reach: &[f64], target: &mut [Option<V3>]) -> BTreeMap<usize, SeamPoint> {
    let mut out: BTreeMap<usize, SeamPoint> = BTreeMap::new();
    if seams.is_empty() {
        return out;
    }
    // the surfaces each point is on, and the mesh edges with a face of two surfaces
    let mut on: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (idx, name) in names.iter().enumerate() {
        for f in mesh.patch(name).map(|p| p.faces()).into_iter().flatten() {
            let pts = mesh.face(f);
            for (k, &p) in pts.iter().enumerate() {
                let q = pts[(k + 1) % pts.len()];
                for list in [on.entry(p).or_default(), edges.entry((p.min(q), p.max(q))).or_default()] {
                    if !list.contains(&idx) {
                        list.push(idx);
                    }
                }
            }
        }
    }
    let mut pinned: Vec<V3> = Vec::new();
    let mut place = |p: usize, at: V3, line: (usize, usize)| {
        target[p] = Some(at);
        out.insert(p, SeamPoint { line, along: None });
    };
    let mut free: BTreeMap<(usize, usize), Vec<(usize, V3)>> = BTreeMap::new();
    for (&p, idx) in on.iter().filter(|(_, idx)| idx.len() > 1) {
        let lines: Vec<((usize, usize), &FeatureLines)> = seams.iter().filter(|(pair, _)| idx.contains(&pair.0) && idx.contains(&pair.1)).map(|(pair, line)| (*pair, line)).collect();
        let nearest = |from: V3| {
            lines.iter().filter_map(|(pair, line)| line.nearest(from, reach[p], 0.0).map(|q| (norm(sub(q, from)), q, *pair))).min_by(|a, b| a.0.total_cmp(&b.0))
        };
        let Some((_, at, line)) = nearest(x0[p]) else { continue };
        let tiny = 1e-6 * reach[p];
        let meeting = lines.iter().flat_map(|(_, l)| l.corners.iter().map(|(c, _)| *c)).filter(|c| lines.iter().filter(|(_, l)| l.nearest(*c, tiny, 0.0).is_some()).count() > 1);
        let corner = meeting.map(|c| (norm(sub(c, x0[p])), c)).filter(|(d, _)| *d <= reach[p]).min_by(|a, b| a.0.total_cmp(&b.0));
        match corner {
            Some((_, c)) => {
                pinned.push(c);
                place(p, c, line);
            }
            None => {
                place(p, at, line);
                free.entry(line).or_default().push((p, at));
            }
        }
    }
    // the point of a line nearest to each corner of it
    let mut held: Vec<usize> = Vec::new();
    for (line, pts) in &free {
        for &(c, _) in &seams[line].corners {
            let near = pts.iter().filter(|(p, _)| !held.contains(p)).map(|&(p, at)| (norm(sub(at, c)), p)).filter(|(d, p)| *d <= CORNER_DISTANCE * 0.5 * reach[*p]);
            let Some((_, p)) = near.min_by(|a, b| a.0.total_cmp(&b.0)) else { continue };
            if pinned.iter().any(|q| norm(sub(*q, c)) <= 1e-6 * reach[p]) {
                continue;
            }
            place(p, c, *line);
            held.push(p);
        }
    }
    // the neighbours along the line: the ends of the mesh edges between the two patches
    let mut along: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for ((a, b), idx) in &edges {
        if idx.len() > 1 {
            along.entry(*a).or_default().push(*b);
            along.entry(*b).or_default().push(*a);
        }
    }
    for &(p, _) in free.values().flatten() {
        if held.contains(&p) {
            continue;
        }
        if let (Some(at), Some([a, b])) = (out.get_mut(&p), along.get(&p).map(|n| n.as_slice())) {
            at.along = Some([*a.min(b), *a.max(b)]);
        }
    }
    out
}

/// Snap the wall patches named in `surfaces` onto their triangles, spreading the move over
/// `layers` point layers into the fluid. Other boundary points stay where they are.
pub fn snap(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize) -> SnapReport {
    // never cancelled
    snap_with(mesh, surfaces, layers, &Progress::NONE).unwrap_or_default()
}

/// [`snap`], reporting the snap stage to `progress` and stopping when it is cancelled (the mesh
/// is then put back as it was).
pub fn snap_with(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, progress: &Progress) -> Result<SnapReport, MeshError> {
    snap_relaxed(mesh, surfaces, layers, 0, progress)
}

/// [`snap_with`], then `relax` rounds of sliding the wall points along the surface so the wall
/// faces become even ([`relax_wall`]). The automated mesher relaxes; 0 leaves the snap as it is.
pub fn snap_relaxed(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, relax: usize, progress: &Progress) -> Result<SnapReport, MeshError> {
    snap_features(mesh, surfaces, layers, relax, feature_angle(), progress)
}

/// [`snap_relaxed`] with per-cell geometry checks also on cells that missed
/// the numerical thresholds before snapping. A poor initial wall distance or
/// angle is tolerated there, but an inverted face triangle or cell is not.
pub fn snap_guarded(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, relax: usize, progress: &Progress) -> Result<SnapReport, MeshError> {
    snap_impl(mesh, surfaces, layers, relax, feature_angle(), Mode::Guarded, progress)
}

/// [`snap_relaxed`] for a mesh that fills closed volumes ([`crate::octree::OctreeSpec::volumes`]).
/// The points two of the surfaces share go onto the line where the surfaces meet and slide along
/// it: an inlet ends exactly at its rim, so it stays flat and has the area of the opening, and
/// the edge between two named walls is a line of wall points.
///
/// `solids` has the solids that stand in the fluid, each by the numbers of its surfaces. Their edges are those of a
/// part in a stream: the steps of the two sides of a plate meet at its rim, where the surfaces do not.
pub fn snap_inside(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], solids: &[Vec<usize>], layers: usize, relax: usize, progress: &Progress) -> Result<SnapReport, MeshError> {
    snap_impl(mesh, surfaces, layers, relax, feature_angle(), Mode::Inside(solids), progress)
}

/// How [`snap_impl`] goes about it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode<'a> {
    Plain,
    /// See [`snap_guarded`].
    Guarded,
    /// See [`snap_inside`]: the solids in the fluid.
    Inside(&'a [Vec<usize>]),
}

/// [`snap_relaxed`], and the wall points nearest to the surfaces' sharp edges (where the surface
/// turns by more than `feature_angle` degrees; 0 for none) go onto them, and the points nearest
/// to their corners onto the corners: an edge becomes a line of wall points, a ridge of the wall,
/// instead of a chamfer cut across it by faces whose points snapped to either side.
pub fn snap_features(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, relax: usize, feature_angle: f64, progress: &Progress) -> Result<SnapReport, MeshError> {
    snap_impl(mesh, surfaces, layers, relax, feature_angle, Mode::Plain, progress)
}

fn snap_impl(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, relax: usize, feature_angle: f64, mode: Mode, progress: &Progress) -> Result<SnapReport, MeshError> {
    progress.at(Stage::Snap, 0.0);
    let guarded = mode == Mode::Guarded;
    let inside = matches!(mode, Mode::Inside(_));
    let solids = if let Mode::Inside(solids) = mode { solids } else { &[] };
    // is a surface one of those round a volume, not a side of a solid that stands in it?
    let bounds = |i: usize| inside && !solids.iter().any(|solid| solid.contains(&i));
    let np = mesh.n_points();
    let x0 = mesh.points().to_vec();
    // which points sit on which snapped patch, and which are held by other boundaries
    let mut target: Vec<Option<V3>> = vec![None; np];
    let mut wall = vec![false; np];
    let mut reach = vec![0.0f64; np];
    // the front and back of a 2D mesh do not hold points: the move stays in their plane
    let patches: Vec<(String, std::ops::Range<usize>)> = mesh
        .patches()
        .iter()
        .filter(|p| p.kind != crate::PatchKind::Empty)
        .map(|p| (p.name.clone(), p.faces()))
        .collect();
    let fa = mesh.face_areas();
    let names: Vec<&str> = surfaces.iter().map(|(n, _)| *n).collect();
    for f in patches.iter().filter(|(name, _)| names.contains(&name.as_str())).flat_map(|(_, faces)| faces.clone()) {
        let h = norm(fa[f]).sqrt();
        for &p in mesh.face(f) {
            wall[p] = true;
            reach[p] = reach[p].max(2.0 * h);
        }
    }
    let held = Held::new(mesh, &patches, &names);
    let the_wall = Wall::new(mesh, &patches, &names);
    // the sharp edges of each surface; round a part those between two named surfaces are among them, and the lines
    // between the surfaces of a volume are its seams, sharp or not
    let all: Vec<&[[V3; 3]]> = surfaces.iter().map(|(_, t)| *t).collect();
    let edges = if inside {
        let mut edges: Vec<FeatureLines> = all.iter().map(|t| FeatureLines::new(t, feature_angle)).collect();
        for solid in solids {
            let sides: Vec<&[[V3; 3]]> = solid.iter().map(|&i| all[i]).collect();
            for (&i, lines) in solid.iter().zip(FeatureLines::of_surfaces(&sides, feature_angle)) {
                edges[i] = lines;
            }
        }
        edges
    } else {
        FeatureLines::of_surfaces(&all, feature_angle)
    };
    let mut nears: Vec<Nearest> = Vec::new();
    let mut patch_of = vec![usize::MAX; np];
    // how each target was found: on a triangle that faces another way than the wall does (1), and how far off
    let mut how = vec![(2, 0.0); np];
    let mut seen = vec![usize::MAX; np];
    for ((name, tris), edges) in surfaces.iter().zip(edges) {
        let near = Nearest::new(tris, edges);
        let idx = nears.len();
        if let Some(patch) = mesh.patch(name) {
            for f in patch.faces() {
                for &p in mesh.face(f) {
                    // the first of the surfaces round a volume that has the point keeps it: a seam sees to the others
                    if seen[p] == idx || target[p].is_some() && (bounds(idx) || bounds(patch_of[p])) {
                        continue;
                    }
                    seen[p] = idx;
                    if !held.free(p) {
                        // (the foot of a wall: `put_feet` sees to it)
                        if patch_of[p] == usize::MAX {
                            patch_of[p] = idx;
                        }
                        continue;
                    }
                    // beside the edge of a box the last point of one side can lie nearer to the other
                    // side; its own is half a cell away at most
                    let faces = near.find_facing(x0[p], 0.375 * reach[p], the_wall.area[p]).map(|t| (0, t));
                    let Some((turned, t)) = faces.or_else(|| near.find(x0[p], reach[p]).map(|t| (1, t))) else { continue };
                    // a point that two surfaces share belongs to the one it would find if they were one
                    let new = (turned, norm(sub(t, x0[p])));
                    if new < how[p] {
                        (how[p], target[p], patch_of[p]) = (new, Some(t), idx);
                    }
                }
            }
        }
        nears.push(near);
    }
    let way = own_side(mesh, &names, &the_wall, &held, &nears, &mut patch_of, &reach, &mut target);
    // sharp edges of the surfaces: the wall points nearest to them go onto them
    let (mut on_edges, rim) = lock_features(mesh, &patches, &names, &nears, &patch_of, &reach, &the_wall, &held, &mut target);
    let feet = put_feet(mesh, &the_wall, &held, &nears, &patch_of, &reach, &way, &mut on_edges, &mut target);
    // the lines where the surfaces of a volume meet: the points both have go onto them
    let mut seams = if inside { FeatureLines::seams(&all) } else { BTreeMap::new() };
    seams.retain(|&(i, j), _| !solids.iter().any(|solid| solid.contains(&i) && solid.contains(&j)));
    let on_seams = lock_seams(mesh, &names, &seams, &x0, &reach, &mut target);
    // the points on those lines stay there, as the ones at a corner do: the others make room
    let mut stay = on_edges.clone();
    stay.extend(on_seams.keys().map(|&p| (p, true)));
    let parted = part_places(mesh, &the_wall, &held, &nears, &patch_of, &reach, &way, &stay, &rim, &mut target);
    if std::env::var("FC_DBG_SNAP").is_ok() {
        let lines: usize = nears.iter().map(|n| n.features.len()).sum();
        eprintln!("snap: {lines} sharp edges, {} wall points put on them, {feet} points of the walls' feet put on the surface, {parted} points moved apart", on_edges.len());
    }
    progress.check()?;
    progress.at(Stage::Snap, 0.2);
    // point neighbours along face edges
    let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); np];
    for f in 0..mesh.n_faces() {
        let pts = mesh.face(f);
        for k in 0..pts.len() {
            let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
            if !nbrs[a].contains(&b) {
                nbrs[a].push(b);
                nbrs[b].push(a);
            }
        }
    }
    let mut d: Vec<V3> = (0..np).map(|p| target[p].map_or([0.0; 3], |t| sub(t, x0[p]))).collect();
    // the fluid points within `layers` edges of the wall carry a smoothed share of the move
    let mut layer = vec![usize::MAX; np];
    let mut front: Vec<usize> = (0..np).filter(|&p| target[p].is_some()).collect();
    for &p in &front {
        layer[p] = 0;
    }
    for l in 1..=layers {
        let mut next = Vec::new();
        for &p in &front {
            for &q in &nbrs[p] {
                if layer[q] == usize::MAX && (held.free(q) || held.plane(q).is_some()) && !wall[q] {
                    layer[q] = l;
                    next.push(q);
                }
            }
        }
        front = next;
    }
    let free: Vec<usize> = (0..np).filter(|&p| layer[p] != usize::MAX && layer[p] > 0).collect();
    diffuse(&free, &nbrs, &held, layers, &mut d, &mut Vec::new());
    progress.check()?;
    progress.at(Stage::Snap, 0.3);
    let moved = (0..np).filter(|&p| layer[p] != usize::MAX).collect();
    let mut motion = Motion::new(mesh, moved);
    let mut s = vec![1.0f64; np];
    let cos_max = 70f64.to_radians().cos();
    // Some flat cells around a size change already exceed 70 degrees.
    // Preserve the legacy exemption unless the caller requests geometry guards.
    let mut checks = vec![if guarded { Check::Guarded } else { Check::Full }; mesh.n_cells()];
    for &c in &motion.cells {
        if !cell_ok(mesh, c, cos_max) {
            checks[c] = if guarded { Check::Geometry } else { Check::Skip };
        }
    }
    let mut clean = false;
    // the mesh as it was, when meshing is cancelled half-way
    let stop = |mesh: &mut PolyMesh| -> Result<SnapReport, MeshError> {
        mesh.set_points(x0.clone());
        Err(MeshError::Cancelled)
    };
    for iter in 0..64 {
        if progress.cancelled() {
            return stop(mesh);
        }
        // most meshes are clean after a few rounds
        progress.at(Stage::Snap, 0.35 + 0.4 * (1.0 - 0.8f64.powi(iter)));
        motion.apply(mesh, &x0, &d, &s);
        let bad = motion.failures(mesh, &checks, cos_max, |_| true);
        if bad.is_empty() {
            clean = true;
            break;
        }
        let factor = if iter >= 20 { 0.0 } else { 0.5 };
        for c in bad {
            for p in mesh.cell_points(c) {
                if s[p] < 0.01 {
                    s[p] = 0.0;
                } else {
                    s[p] *= factor;
                }
            }
        }
    }
    // win back what the halving gave away: each held-back point bisects between its last good
    // share and the share that failed, keeping every cell valid after each round
    if clean {
        let mut ceiling = vec![1.5f64; np];
        // The set of held points can only shrink during bisection.
        let mut recovery = None;
        for round in 0..8 {
            if progress.cancelled() {
                return stop(mesh);
            }
            progress.at(Stage::Snap, 0.75 + 0.03 * round as f64);
            let held: Vec<usize> = motion.points.iter().copied().filter(|&p| s[p] < 1.0).collect();
            if held.is_empty() {
                break;
            }
            let mut trial = s.clone();
            for &p in &held {
                trial[p] = ((s[p] + ceiling[p]) / 2.0).min(1.0);
            }
            let recovery = recovery.get_or_insert_with(|| Motion::new(mesh, held));
            loop {
                if progress.cancelled() {
                    return stop(mesh);
                }
                recovery.apply(mesh, &x0, &d, &trial);
                let bad = recovery.failures(mesh, &checks, cos_max, |p| layer[p] != usize::MAX && s[p] < 1.0);
                if bad.is_empty() {
                    break;
                }
                let mut reverted = false;
                for c in bad {
                    for p in mesh.cell_points(c) {
                        if trial[p] != s[p] {
                            reverted = true;
                            ceiling[p] = trial[p];
                            trial[p] = s[p];
                        }
                    }
                }
                if !reverted {
                    // A neighbouring centre changed across a face. Restore the
                    // accepted trial if none of this cell's points was raised.
                    trial.copy_from_slice(&s);
                    recovery.apply(mesh, &x0, &d, &trial);
                    break;
                }
            }
            s = trial;
        }
    }
    if clean && relax > 0 {
        let settings = Relax {
            nears: &nears, patch_of: &patch_of, target: &target, reach: &reach, way: &way, s: &s,
            layer: &layer, nbrs: &nbrs, held: &held, checks: &checks, layers, cos_max, patches: &patches,
            snapped: names, seams: &seams, on_seams: &on_seams, retry: inside,
        };
        if let Err(error) = relax_wall(mesh, &settings, &mut motion, relax, progress) {
            mesh.set_points(x0);
            return Err(error);
        }
        if inside {
            // where the points held back got to: on the surface, or as near as the cells let them
            let held: Vec<usize> = (0..np).filter(|&p| s[p] < 0.999 && target[p].is_some()).collect();
            for p in held {
                let x = mesh.points()[p];
                let place = match on_seams.get(&p) {
                    Some(at) if at.along.is_some() => seams[&at.line].nearest(x, reach[p], 0.0),
                    Some(_) => target[p],
                    None => nears[patch_of[p]].find_near(x, reach[p], the_wall.area[p], way[p]),
                };
                if let Some(q) = place {
                    target[p] = Some(q);
                    if norm(sub(q, x)) <= 1e-6 * reach[p] {
                        s[p] = 1.0;
                    }
                }
            }
        }
    }
    if !clean {
        // never hand back a spoiled mesh
        mesh.set_points(x0);
        s.iter_mut().for_each(|v| *v = 0.0);
    }
    if let Ok(path) = std::env::var("FC_DBG_SNAP") {
        // why each held-back point is held: move it alone all the way and see what breaks
        let mut point_cells = vec![Vec::new(); np];
        for &c in &motion.cells {
            for p in mesh.cell_points(c) {
                point_cells[p].push(c);
            }
        }
        let cur = mesh.points().to_vec();
        let mut csv = String::from("x,y,z,gap,fault,h\n");
        let mut count: HashMap<&str, usize> = HashMap::new();
        for p in 0..np {
            let Some(t) = target[p] else { continue };
            if s[p] >= 0.999 {
                continue;
            }
            let mut pts = cur.clone();
            pts[p] = t;
            mesh.set_points(pts);
            let mut why = "fine alone";
            for &c in &point_cells[p] {
                if let Some(w) = trial_fault(mesh, c, cos_max, checks[c]) {
                    why = w;
                    break;
                }
            }
            *count.entry(why).or_default() += 1;
            csv += &format!("{},{},{},{},{},{}\n", cur[p][0], cur[p][1], cur[p][2], norm(sub(t, cur[p])), why, reach[p] / 2.0);
        }
        mesh.set_points(cur);
        eprintln!("snap debug: held points by what breaks when moved alone: {count:?}");
        let _ = std::fs::write(path, csv);
    }
    let mut r = SnapReport::default();
    for p in (0..np).filter(|&p| held.free(p)) {
        if let Some(t) = target[p] {
            if s[p] >= 0.999 {
                r.snapped += 1;
            } else {
                r.held_back += 1;
                let gap = norm(sub(t, mesh.points()[p]));
                r.max_gap = r.max_gap.max(gap);
                r.max_gap_ratio = r.max_gap_ratio.max(gap / (0.5 * reach[p]));
            }
        }
    }
    progress.at(Stage::Snap, 1.0);
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::{BlockMesh, CellShape};
    use std::sync::atomic::{AtomicBool, Ordering};

    fn same_mesh(a: &PolyMesh, b: &PolyMesh) {
        for (x, y) in [
            (a.points(), b.points()),
            (a.face_centres(), b.face_centres()),
            (a.face_areas(), b.face_areas()),
            (a.cell_centres(), b.cell_centres()),
        ] {
            assert_eq!(x.len(), y.len());
            for (p, q) in x.iter().zip(y) {
                assert_eq!(p.map(f64::to_bits), q.map(f64::to_bits));
            }
        }
        assert_eq!(a.n_cells(), b.n_cells());
        for (x, y) in a.cell_volumes().iter().zip(b.cell_volumes()) {
            assert_eq!(x.to_bits(), y.to_bits());
        }
    }

    #[test]
    fn partial_trials_match_full_geometry_even_after_backtracking() {
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            let mut mesh = BlockMesh::new([6, 4, 2], [0.0; 3], [6.0, 4.0, 0.03])
                .shape(shape).distort(0.08).build().unwrap();
            let start = mesh.points().to_vec();
            let mut delta = vec![[0.0; 3]; start.len()];
            let points: Vec<_> = (0..start.len()).filter(|&p| start[p][0] < 1.5).collect();
            for &p in &points {
                delta[p] = [0.01, -0.02, 0.001 * start[p][1]];
            }
            let mut motion = Motion::new(&mesh, points);
            assert!(motion.cells.len() < mesh.n_cells());
            for share in [1.0, 0.25, 0.0] {
                motion.apply(&mut mesh, &start, &delta, &vec![share; start.len()]);
                let mut full = mesh.clone();
                full.set_points(start.iter().zip(&delta).map(|(&x, &d)| add(x, scale(d, share))).collect());
                same_mesh(&mesh, &full);
            }
        }
    }

    #[test]
    fn guarded_snap_does_not_exempt_thin_cells_from_inversion_checks() {
        let mut mesh = BlockMesh::new([2, 2, 1], [0.0; 3], [2.0, 2.0, 0.02]).build().unwrap();
        let cos_max = 70f64.to_radians().cos();
        for c in 0..mesh.n_cells() {
            assert_eq!(cell_fault(&mesh, c, cos_max), Some("wall distance"));
            assert_eq!(trial_fault(&mesh, c, cos_max, Check::Geometry), None);
        }
        // Only the middle point is free. The requested surface lies below the floor.
        let floor = [[[-2.0, -2.0, -0.1], [6.0, -2.0, -0.1], [-2.0, 6.0, -0.1]]];
        let surfaces = [("zmax", floor.as_slice())];
        let mut legacy = mesh.clone();
        let report = snap_relaxed(&mut legacy, &surfaces, 0, 0, &Progress::NONE).unwrap();
        assert_eq!(report.snapped, 1);
        assert!((0..legacy.n_cells()).any(|c| trial_fault(&legacy, c, cos_max, Check::Geometry).is_some()));
        let report = snap_guarded(&mut mesh, &surfaces, 0, 2, &Progress::NONE).unwrap();
        assert_eq!(report.held_back, 1);
        for c in 0..mesh.n_cells() {
            assert_eq!(trial_fault(&mesh, c, cos_max, Check::Geometry), None);
        }
    }

    #[test]
    fn relaxation_is_bitwise_repeatable_across_worker_counts() {
        let block = BlockMesh::new([16, 16, 4], [0.0; 3], [16.0, 16.0, 4.0]).build().unwrap();
        let wall = [[[-1.0, -1.0, 3.8], [36.0, -1.0, 4.2], [-1.0, 36.0, 4.1]]];
        let run = |count| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(count).build().unwrap();
            let mut mesh = block.clone();
            let report = pool.install(|| {
                snap_features(&mut mesh, &[("zmax", &wall)], 2, 4, 0.0, &Progress::NONE).unwrap()
            });
            assert!(report.snapped > 128);
            (mesh, report)
        };
        let (a, ra) = run(1);
        let (b, rb) = run(4);
        assert_eq!(ra, rb);
        same_mesh(&a, &b);
        let mut full = a.clone();
        full.update_geometry();
        same_mesh(&a, &full);
    }

    #[test]
    fn cancelling_at_relaxation_restores_the_unsnapped_mesh() {
        let mut mesh = BlockMesh::new([3, 3, 2], [0.0; 3], [3.0, 3.0, 2.0]).build().unwrap();
        let initial = mesh.clone();
        let wall = [[[-1.0, -1.0, 1.9], [8.0, -1.0, 1.9], [-1.0, 8.0, 1.9]]];
        let cancel = AtomicBool::new(false);
        let report = |_: Stage, fraction: f64| {
            if fraction >= 0.75 {
                cancel.store(true, Ordering::Relaxed);
            }
        };
        let progress = Progress::new(&report, &cancel);
        let result = snap_guarded(&mut mesh, &[("zmax", &wall)], 1, 2, &progress);
        assert_eq!(result, Err(MeshError::Cancelled));
        same_mesh(&mesh, &initial);
    }
}
