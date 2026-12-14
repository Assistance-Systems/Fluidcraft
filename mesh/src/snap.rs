//! Snapping: move the stepped (castellated) wall of an octree mesh onto the true surface.
//!
//! 1. Every point of a snapped wall patch moves to the nearest point of its surface.
//! 2. The move is spread into the fluid over a few point layers (a Laplace smoothing of the
//!    displacement with zero at the outer layer), so the first cells are not squashed.
//! 3. Cells that the move spoils (a tetrahedron of the cell's face-centre decomposition turns
//!    inside out, or a face goes above 70° non-orthogonality) get their points' moves halved,
//!    until every cell is valid. Points that cannot move without spoiling a cell keep their step
//!    and are counted, so the caller can say where the surface is still stepped.

use crate::geom::{add, cross, dot, norm, scale, sub};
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
}

impl Nearest {
    fn new(tris: &[[V3; 3]]) -> Nearest {
        let boxes = tris.iter().map(|t| Aabb::of_points(t.iter())).collect();
        Nearest {
            tris: tris.to_vec(),
            bvh: Bvh::new(boxes),
        }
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
pub(crate) fn cell_ok(m: &PolyMesh, c: usize, cos_max: f64) -> bool {
    let (fc, fa, cc, vol) = (m.face_centres(), m.face_areas(), m.cell_centres(), m.cell_volumes());
    let (own, nb) = (m.owner(), m.neighbour());
    let v = vol[c];
    if v.is_nan() || v <= 0.0 {
        return false;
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
                return false;
            }
        }
        if f < m.n_internal_faces() {
            let d = sub(cc[nb[f]], cc[own[f]]);
            if dot(d, fa[f]) < cos_max * norm(d) * norm(fa[f]) {
                return false;
            }
        } else {
            // not flattened onto a boundary face: the centre stays at least MIN_WALL_DISTANCE
            // of the face's size off its plane (a sliver at a hull's bow sat 0.64 mm off a
            // 15 mm face and drove a VOF run unstable)
            let a = norm(fa[f]);
            if dot(sub(fc[f], cc[c]), fa[f]) / a.max(1e-300) < MIN_WALL_DISTANCE * a.sqrt() {
                return false;
            }
        }
    }
    true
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
    for (name, tris) in surfaces {
        let Some(patch) = mesh.patch(name) else { continue };
        let near = Nearest::new(tris);
        for f in patch.faces() {
            for &p in mesh.face(f) {
                if target[p].is_none() && !fixed[p] {
                    target[p] = near.find(x0[p], reach[p]);
                }
            }
        }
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
    if !clean {
        // never hand back a spoiled mesh
        mesh.set_points(x0);
        s.iter_mut().for_each(|v| *v = 0.0);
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
