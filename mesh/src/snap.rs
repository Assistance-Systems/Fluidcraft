//! Snapping: move the stepped (castellated) wall of an octree mesh onto the true surface.
//!
//! 1. Every point of a snapped wall patch moves to the nearest point of its surface.
//! 2. The move is spread into the fluid over a few point layers (a Laplace smoothing of the
//!    displacement with zero at the outer layer), so the first cells are not squashed.
//! 3. Cells that the move spoils (a tetrahedron of the cell's face-centre decomposition turns
//!    inside out, or a face goes above 70° non-orthogonality) get their points' moves halved,
//!    until every cell is valid. Points that cannot move without spoiling a cell keep their step
//!    and are counted, so the caller can say where the surface is still stepped.

use crate::features::FeatureLines;
use crate::geom::{add, cross, dot, norm, scale, sub};
use std::collections::HashMap;
use crate::progress::{Progress, Stage};
use crate::search::{Aabb, Bvh};
use crate::{MeshError, PolyMesh, V3};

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

/// Only edges that belong to a chain of sharp edges at least this many wall faces long are
/// followed: the small sharp edges of a detailed surface (the bumps of a model) are not worth
/// a wall point each, and chasing them spoils the cells around.
const MIN_CHAIN: f64 = 6.0;

/// The wall point nearest to a corner of the sharp edges goes onto the corner when it is within
/// this share of its wall faces' size from it.
const CORNER_DISTANCE: f64 = 0.6;

impl Nearest {
    fn new(tris: &[[V3; 3]], feature_angle: f64) -> Nearest {
        let boxes = tris.iter().map(|t| Aabb::of_points(t.iter())).collect();
        Nearest {
            tris: tris.to_vec(),
            bvh: Bvh::new(boxes),
            features: FeatureLines::new(tris, feature_angle),
        }
    }

    /// Is there a sharp edge or corner of the surface within `r` of `p`: two triangles there
    /// whose normals differ by more than `max_angle` degrees?
    fn is_feature(&self, p: V3, r: f64, max_angle: f64) -> bool {
        let q = Aabb {
            lo: [p[0] - r, p[1] - r, p[2] - r],
            hi: [p[0] + r, p[1] + r, p[2] + r],
        };
        let mut normals: Vec<V3> = Vec::new();
        self.bvh.query_box(&q, |i| {
            let t = &self.tris[i];
            if norm(sub(closest_on_triangle(p, t), p)) <= r {
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let l = norm(n);
                if l > 0.0 {
                    normals.push(scale(n, 1.0 / l));
                }
            }
        });
        let cos = max_angle.to_radians().cos();
        normals.iter().any(|a| normals.iter().any(|b| dot(*a, *b) < cos))
    }

    /// The nearest surface point within `r` of `p`.
    fn find(&self, p: V3, r: f64) -> Option<V3> {
        let q = Aabb {
            lo: [p[0] - r, p[1] - r, p[2] - r],
            hi: [p[0] + r, p[1] + r, p[2] + r],
        };
        let mut best: Option<(f64, V3)> = None;
        self.bvh.query_box(&q, |i| {
            let c = closest_on_triangle(p, &self.tris[i]);
            let d = norm(sub(c, p));
            if d <= r && best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, c));
            }
        });
        best.map(|(_, c)| c)
    }
}

/// Smallest distance of a cell centre from the plane of one of its boundary faces, relative to
/// the square root of the face's area.
pub const MIN_WALL_DISTANCE: f64 = 0.06;

/// Is cell `c` valid: every tetrahedron (face centre, edge, cell centre) of its faces positive,
/// and no internal face of it above `max_non_ortho` degrees?
pub(crate) fn cell_fault(m: &PolyMesh, c: usize, cos_max: f64) -> Option<&'static str> {
    let (fc, fa, cc, vol) = (m.face_centres(), m.face_areas(), m.cell_centres(), m.cell_volumes());
    let (own, nb) = (m.owner(), m.neighbour());
    let v = vol[c];
    if v.is_nan() || v <= 0.0 {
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
            if t <= 1e-3 * v / (n_faces * pts.len() as f64) {
                return Some("inverted");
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

struct Relax<'a> {
    nears: &'a [Nearest],
    patch_of: &'a [usize],
    target: &'a [Option<V3>],
    reach: &'a [f64],
    s: &'a [f64],
    layer: &'a [usize],
    nbrs: &'a [Vec<usize>],
    point_cells: &'a [Vec<usize>],
    already_bad: &'a std::collections::HashSet<usize>,
    layers: usize,
    cos_max: f64,
    patches: &'a [(String, std::ops::Range<usize>)],
    snapped: Vec<&'a str>,
}

/// Slide the snapped wall points along the surface towards the average of their wall
/// neighbours, so the wall faces become even.
///
/// Snapping a stepped wall onto a shallow surface squeezes the risers of the steps into slivers
/// (a face a sixth as wide as it is long) beside treads that stretch over the surface; a prism
/// stack grown on a sliver leans against its neighbours at 70 to 85°. Every move is projected
/// back onto the surface, points at sharp edges stay, the fluid points near the wall follow with
/// a smoothed share of the move, and a move that spoils a cell is halved, or dropped.
fn relax_wall(mesh: &mut PolyMesh, r: &Relax, rounds: usize, progress: &Progress) -> Result<(), MeshError> {
    let np = mesh.n_points();
    let mut wall_nbrs: Vec<Vec<usize>> = vec![Vec::new(); np];
    let mut normal = vec![[0.0; 3]; np];
    for (name, faces) in r.patches {
        if !r.snapped.contains(&name.as_str()) {
            continue;
        }
        for f in faces.clone() {
            let pts = mesh.face(f).to_vec();
            let a = mesh.face_areas()[f];
            for i in 0..pts.len() {
                let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
                if !wall_nbrs[p].contains(&q) {
                    wall_nbrs[p].push(q);
                }
                if !wall_nbrs[q].contains(&p) {
                    wall_nbrs[q].push(p);
                }
                normal[p] = add(normal[p], a);
            }
        }
    }
    let mut movable: Vec<usize> = Vec::new();
    for p in 0..np {
        if r.target[p].is_none() || r.s[p] < 0.999 || wall_nbrs[p].len() < 3 {
            continue;
        }
        let l = norm(normal[p]);
        if l <= 0.0 {
            continue;
        }
        normal[p] = scale(normal[p], 1.0 / l);
        let h = 0.5 * r.reach[p];
        if !r.nears[r.patch_of[p]].is_feature(mesh.points()[p], 0.1 * h, FEATURE_ANGLE) {
            movable.push(p);
        }
    }
    let free: Vec<usize> = (0..np).filter(|&p| r.layer[p] != usize::MAX && r.layer[p] > 0).collect();
    let mut done = 0;
    for round in 0..rounds {
        progress.check()?;
        let cur = mesh.points().to_vec();
        let mut delta = vec![[0.0; 3]; np];
        for &p in &movable {
            let mut avg = [0.0; 3];
            for &q in &wall_nbrs[p] {
                avg = add(avg, cur[q]);
            }
            let avg = scale(avg, 1.0 / wall_nbrs[p].len() as f64);
            let mv = sub(avg, cur[p]);
            let tangent = sub(mv, scale(normal[p], dot(normal[p], mv)));
            let trial = add(cur[p], scale(tangent, 0.5));
            if let Some(q) = r.nears[r.patch_of[p]].find(trial, r.reach[p]) {
                delta[p] = sub(q, cur[p]);
            }
        }
        for _ in 0..4 * r.layers.max(1) {
            let new: Vec<V3> = free
                .iter()
                .map(|&p| {
                    let mut sum = [0.0; 3];
                    for &q in &r.nbrs[p] {
                        sum = add(sum, delta[q]);
                    }
                    scale(sum, 1.0 / r.nbrs[p].len() as f64)
                })
                .collect();
            for (i, &p) in free.iter().enumerate() {
                delta[p] = new[i];
            }
        }
        let moved: Vec<usize> = (0..np).filter(|&p| delta[p] != [0.0; 3]).collect();
        let mut cells: Vec<usize> = moved.iter().flat_map(|&p| r.point_cells[p].iter().copied()).collect();
        cells.sort_unstable();
        cells.dedup();
        let mut share = vec![1.0f64; np];
        let mut ok = false;
        // a move that spoils a cell is shrunk on the points of that cell, to nothing after four
        // tries, so the round always ends with a valid mesh and only the stuck points stay put
        for attempt in 0..40 {
            let pts: Vec<V3> = (0..np).map(|p| add(cur[p], scale(delta[p], share[p]))).collect();
            mesh.set_points(pts);
            let bad: Vec<usize> = cells.iter().copied().filter(|c| !r.already_bad.contains(c)).filter(|&c| !cell_ok(mesh, c, r.cos_max)).collect();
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
/// faces' size from it; the point nearest to each corner goes onto the corner. A wall face is
/// never left with three points on one line, or two diagonal ones (the line would run across the
/// face): the farthest of its points then stay off the edge.
fn lock_features(mesh: &PolyMesh, patches: &[(String, std::ops::Range<usize>)], snapped: &[&str], nears: &[Nearest], patch_of: &[usize], reach: &[f64], target: &mut [Option<V3>]) -> Vec<usize> {
    let np = target.len();
    // point → (the point of the edge it goes onto, its distance from it)
    let mut cand: HashMap<usize, (V3, f64)> = HashMap::new();
    for p in 0..np {
        let (Some(t), idx) = (target[p], patch_of[p]) else { continue };
        if idx == usize::MAX || nears[idx].features.is_empty() {
            continue;
        }
        let h = 0.5 * reach[p];
        if let Some(c) = nears[idx].features.nearest(t, LOCK_DISTANCE * h, MIN_CHAIN * h) {
            cand.insert(p, (c, norm(sub(c, t))));
        }
    }
    // the wall point nearest to each corner
    for (idx, near) in nears.iter().enumerate() {
        if near.features.corners.is_empty() {
            continue;
        }
        let pts: Vec<usize> = (0..np).filter(|&p| patch_of[p] == idx && target[p].is_some()).collect();
        let widest = pts.iter().map(|&p| 0.5 * reach[p]).fold(0.0f64, f64::max);
        let bvh = Bvh::new(pts.iter().map(|&p| Aabb::of_points([target[p].unwrap()].iter())).collect());
        for &(c, chain) in &near.features.corners {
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
            if let Some((_, p)) = best {
                cand.insert(p, (c, 0.0));
            }
        }
    }
    // no wall face with three points on an edge, or two across its diagonal
    for (name, faces) in patches {
        if !snapped.contains(&name.as_str()) {
            continue;
        }
        for f in faces.clone() {
            let pts = mesh.face(f);
            loop {
                let on: Vec<usize> = (0..pts.len()).filter(|&i| cand.contains_key(&pts[i])).collect();
                let across = on.len() == 2 && (on[1] - on[0]) % pts.len() != 1 && (on[0] + pts.len() - on[1]) % pts.len() != 1;
                if on.len() < 3 && !across {
                    break;
                }
                let worst = on.iter().map(|&i| pts[i]).max_by(|a, b| cand[a].1.total_cmp(&cand[b].1)).unwrap();
                cand.remove(&worst);
            }
        }
    }
    let mut locked: Vec<usize> = cand.keys().copied().collect();
    locked.sort_unstable();
    for (p, (c, _)) in cand {
        target[p] = Some(c);
    }
    locked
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

/// [`snap_relaxed`], and the wall points nearest to the surfaces' sharp edges (where the surface
/// turns by more than `feature_angle` degrees; 0 for none) go onto them, and the points nearest
/// to their corners onto the corners: an edge becomes a line of wall points, a ridge of the wall,
/// instead of a chamfer cut across it by faces whose points snapped to either side.
pub fn snap_features(mesh: &mut PolyMesh, surfaces: &[(&str, &[[V3; 3]])], layers: usize, relax: usize, feature_angle: f64, progress: &Progress) -> Result<SnapReport, MeshError> {
    progress.at(Stage::Snap, 0.0);
    let np = mesh.n_points();
    let x0 = mesh.points().to_vec();
    // which points sit on which snapped patch, and which are held by other boundaries
    let mut target: Vec<Option<V3>> = vec![None; np];
    let mut fixed = vec![false; np];
    let mut wall = vec![false; np];
    let mut reach = vec![0.0f64; np];
    // the front and back of a 2D mesh do not hold points: the move stays in their plane
    let patches: Vec<(String, std::ops::Range<usize>)> = mesh
        .patches()
        .iter()
        .filter(|p| p.kind != crate::PatchKind::Empty)
        .map(|p| (p.name.clone(), p.faces()))
        .collect();
    let fa = mesh.face_areas().to_vec();
    for (name, faces) in &patches {
        let snapped = surfaces.iter().any(|(s, _)| s == name);
        for f in faces.clone() {
            let h = norm(fa[f]).sqrt();
            for &p in mesh.face(f) {
                if snapped {
                    wall[p] = true;
                    reach[p] = reach[p].max(2.0 * h);
                } else {
                    fixed[p] = true;
                }
            }
        }
    }
    let mut nears: Vec<Nearest> = Vec::new();
    let mut patch_of = vec![usize::MAX; np];
    for (name, tris) in surfaces {
        let near = Nearest::new(tris, feature_angle);
        let idx = nears.len();
        if let Some(patch) = mesh.patch(name) {
            for f in patch.faces() {
                for &p in mesh.face(f) {
                    if target[p].is_none() && !fixed[p] {
                        target[p] = near.find(x0[p], reach[p]);
                        patch_of[p] = idx;
                    }
                }
            }
        }
        nears.push(near);
    }
    // sharp edges of the surfaces: the wall points nearest to them go onto them
    let names: Vec<&str> = surfaces.iter().map(|(n, _)| *n).collect();
    let on_edges = lock_features(mesh, &patches, &names, &nears, &patch_of, &reach, &mut target);
    if std::env::var("FC_DBG_SNAP").is_ok() {
        let lines: usize = nears.iter().map(|n| n.features.len()).sum();
        eprintln!("snap: {lines} sharp edges, {} wall points put on them", on_edges.len());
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
                if layer[q] == usize::MAX && !fixed[q] && !wall[q] {
                    layer[q] = l;
                    next.push(q);
                }
            }
        }
        front = next;
    }
    let free: Vec<usize> = (0..np).filter(|&p| layer[p] != usize::MAX && layer[p] > 0).collect();
    for _ in 0..4 * layers.max(1) {
        let new: Vec<V3> = free
            .iter()
            .map(|&p| {
                let mut s = [0.0; 3];
                for &q in &nbrs[p] {
                    s = add(s, d[q]);
                }
                scale(s, 1.0 / nbrs[p].len() as f64)
            })
            .collect();
        for (i, &p) in free.iter().enumerate() {
            d[p] = new[i];
        }
    }
    progress.check()?;
    progress.at(Stage::Snap, 0.3);
    // point → cells, to find the cells a move touches
    let mut point_cells: Vec<Vec<usize>> = vec![Vec::new(); np];
    for c in 0..mesh.n_cells() {
        for p in mesh.cell_points(c) {
            point_cells[p].push(c);
        }
    }
    let moved: Vec<usize> = (0..np).filter(|&p| layer[p] != usize::MAX).collect();
    let mut s = vec![1.0f64; np];
    let cos_max = 70f64.to_radians().cos();
    // cells that fail the checks before any move (very flat cells next to a size change in a
    // free-surface band can pass 70°) are not the snap's doing: leave them out of the checks,
    // or a single one would hold the whole wall back
    let already_bad: std::collections::HashSet<usize> = {
        let mut cells: Vec<usize> = moved.iter().flat_map(|&p| point_cells[p].iter().copied()).collect();
        cells.sort_unstable();
        cells.dedup();
        cells.into_iter().filter(|&c| !cell_ok(mesh, c, cos_max)).collect()
    };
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
        let pts: Vec<V3> = (0..np)
            .map(|p| {
                if layer[p] == usize::MAX {
                    x0[p]
                } else {
                    add(x0[p], scale(d[p], s[p]))
                }
            })
            .collect();
        mesh.set_points(pts);
        let mut cells: Vec<usize> = moved.iter().flat_map(|&p| point_cells[p].iter().copied()).collect();
        cells.sort_unstable();
        cells.dedup();
        let bad: Vec<usize> = cells
            .into_iter()
            .filter(|c| !already_bad.contains(c))
            .filter(|&c| !cell_ok(mesh, c, cos_max))
            .collect();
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
        let pos = |s: &[f64]| -> Vec<V3> {
            (0..np)
                .map(|p| {
                    if layer[p] == usize::MAX {
                        x0[p]
                    } else {
                        add(x0[p], scale(d[p], s[p]))
                    }
                })
                .collect()
        };
        for round in 0..8 {
            if progress.cancelled() {
                return stop(mesh);
            }
            progress.at(Stage::Snap, 0.75 + 0.03 * round as f64);
            let held: Vec<usize> = moved.iter().copied().filter(|&p| s[p] < 1.0).collect();
            if held.is_empty() {
                break;
            }
            let mut trial = s.clone();
            for &p in &held {
                trial[p] = ((s[p] + ceiling[p]) / 2.0).min(1.0);
            }
            let mut raised: Vec<bool> = (0..np).map(|p| trial[p] != s[p]).collect();
            loop {
                mesh.set_points(pos(&trial));
                let mut cells: Vec<usize> = held.iter().flat_map(|&p| point_cells[p].iter().copied()).collect();
                cells.sort_unstable();
                cells.dedup();
                let bad: Vec<usize> = cells
                    .into_iter()
                    .filter(|c| !already_bad.contains(c))
                    .filter(|&c| !cell_ok(mesh, c, cos_max))
                    .collect();
                if bad.is_empty() {
                    break;
                }
                for c in bad {
                    for p in mesh.cell_points(c) {
                        if raised[p] {
                            ceiling[p] = trial[p];
                            trial[p] = s[p];
                            raised[p] = false;
                        }
                    }
                }
            }
            s = trial;
        }
    }
    if clean && relax > 0 {
        relax_wall(
            mesh,
            &Relax { nears: &nears, patch_of: &patch_of, target: &target, reach: &reach, s: &s, layer: &layer, nbrs: &nbrs, point_cells: &point_cells, already_bad: &already_bad, layers, cos_max, patches: &patches, snapped: surfaces.iter().map(|(n, _)| *n).collect() },
            relax,
            progress,
        )?;
    }
    if !clean {
        // never hand back a spoiled mesh
        mesh.set_points(x0);
        s.iter_mut().for_each(|v| *v = 0.0);
    }
    if let Ok(path) = std::env::var("FC_DBG_SNAP") {
        // why each held-back point is held: move it alone all the way and see what breaks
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
                if already_bad.contains(&c) {
                    continue;
                }
                if let Some(w) = cell_fault(mesh, c, cos_max) {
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
    for p in 0..np {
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
