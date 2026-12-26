//! Merging the wall faces of a snapped cell into one.
//!
//! A castellated mesh around a curved body has staircase cells that touch the body on two or
//! three sides (the outer edges and corners of the steps). Snapped onto the surface, the small
//! side faces of such a cell lie almost in the plane of its main wall face, so the line from
//! the cell centre to their centres runs along them (80°+ off their normals). Prism layers grown
//! from them inherit that tilt. [`merge_wall_faces`] replaces such a cell's wall faces by the one
//! polygon they cover together, so each cell has one wall face whose centre lies in front of
//! the cell centre.

use crate::build::{build, PatchSpec};
use crate::geom::{dot, norm, polygon, sub};
use crate::{MeshError, PolyMesh, V3};
use std::collections::{HashMap, HashSet};

/// Largest angle (degrees) between a merged face's normal and the normal of any face it
/// replaces.
pub const MAX_FOLD_DEG: f64 = 45.0;
/// Where a wall turns by more than this, degrees, from one face to the next, the part between them runs out thin.
pub(crate) const TAIL_FOLD_DEG: f64 = 120.0;
/// For [`merge_faces`]: however the faces are turned.
pub const ANY_FOLD: f64 = 180.0;

/// What merging did.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MergeReport {
    /// Cells whose wall faces were merged.
    pub cells: usize,
    /// Wall faces replaced (summed over those cells).
    pub faces: usize,
}

/// Angle (degrees) between a face's area vector and the line from cell centre `c` to its centre.
fn tilt(c: V3, centre: V3, area: V3) -> f64 {
    let d = sub(centre, c);
    (dot(d, area) / (norm(d) * norm(area)).max(1e-300))
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees()
}

/// The single boundary loop of a set of faces (all oriented the same way), or `None` when
/// their union is not one simple polygon.
pub(crate) fn outline(faces: &[&[usize]]) -> Option<Vec<usize>> {
    let mut edges: HashMap<(usize, usize), usize> = HashMap::new();
    for f in faces {
        for k in 0..f.len() {
            *edges.entry((f[k], f[(k + 1) % f.len()])).or_default() += 1;
        }
    }
    // an edge shared by two of the faces appears once each way and drops out
    let rim: Vec<(usize, usize)> = edges
        .keys()
        .copied()
        .filter(|&(a, b)| !edges.contains_key(&(b, a)))
        .collect();
    let mut next: HashMap<usize, usize> = HashMap::new();
    for &(a, b) in &rim {
        if next.insert(a, b).is_some() {
            return None;
        }
    }
    let start = *rim.iter().map(|(a, _)| a).min()?;
    let mut loop_ = vec![start];
    let mut p = next[&start];
    while p != start {
        if loop_.len() > rim.len() {
            return None;
        }
        loop_.push(p);
        p = *next.get(&p)?;
    }
    (loop_.len() == rim.len() && loop_.len() >= 3).then_some(loop_)
}

/// Merge, in every cell with two or more faces on one of the `patches`, those faces into one
/// polygon, where they cover a simple polygon together, the points inside it belong to no other
/// face, and the merged face is less tilted than the worst of them. Returns the new mesh (the
/// same mesh when nothing merges; points left inside merged faces stay, unused).
///
/// The faces at the edge where a part runs out thin, such as the tail of a wing, stay as they are. The layers of its two
/// sides meet there, and a face twice as long as the one it meets has its layers lean over that one's by 80°.
pub fn merge_wall_faces(mesh: &PolyMesh, patches: &[&str]) -> Result<(PolyMesh, MergeReport), MeshError> {
    let at_tail = tail_faces(mesh, patches);
    merge_faces(mesh, patches, MAX_FOLD_DEG, |_, faces, _| !faces.iter().any(|f| at_tail.contains(f)))
}

/// The faces of the `patches` at an edge where the part runs out thin.
fn tail_faces(mesh: &PolyMesh, patches: &[&str]) -> HashSet<usize> {
    let wall = mesh.patches().iter().filter(|p| patches.contains(&p.name.as_str())).flat_map(|p| p.faces());
    tail_edges(mesh, wall).into_iter().flat_map(|(_, faces)| faces).collect()
}

/// The edges over which the wall made of these faces folds back on itself by more than [`TAIL_FOLD_DEG`]: the two points of
/// each, and the two faces that meet there.
pub(crate) fn tail_edges(mesh: &PolyMesh, wall: impl Iterator<Item = usize>) -> Vec<([usize; 2], [usize; 2])> {
    let mut on_edge: HashMap<[usize; 2], Vec<usize>> = HashMap::new();
    for f in wall {
        let pts = mesh.face(f);
        for (i, &a) in pts.iter().enumerate() {
            let b = pts[(i + 1) % pts.len()];
            on_edge.entry([a.min(b), a.max(b)]).or_default().push(f);
        }
    }
    let (fa, cos) = (mesh.face_areas(), TAIL_FOLD_DEG.to_radians().cos());
    let folds = |f: usize, g: usize| dot(fa[f], fa[g]) < cos * norm(fa[f]) * norm(fa[g]);
    on_edge.into_iter().filter_map(|(edge, fs)| if let [f, g] = fs[..] { folds(f, g).then_some((edge, [f, g])) } else { None }).collect()
}

/// [`merge_wall_faces`] with the largest fold (degrees; [`ANY_FOLD`] on a flat patch, where a face
/// turned over the others by snapping goes with the merging), where `may(cell, faces, centre)`
/// agrees that the `faces` of `cell` become one with its centre there.
#[allow(clippy::needless_range_loop)]
pub fn merge_faces(mesh: &PolyMesh, patches: &[&str], max_fold: f64, mut may: impl FnMut(usize, &[usize], V3) -> bool) -> Result<(PolyMesh, MergeReport), MeshError> {
    let ni = mesh.n_internal_faces();
    let own = mesh.owner();
    let (fc, fa, cc) = (mesh.face_centres(), mesh.face_areas(), mesh.cell_centres());
    let walls: Vec<usize> = mesh
        .patches()
        .iter()
        .enumerate()
        .filter(|(_, p)| patches.contains(&p.name.as_str()))
        .map(|(i, _)| i)
        .collect();
    let mut patch_of = vec![usize::MAX; mesh.n_faces() - ni];
    for (i, p) in mesh.patches().iter().enumerate() {
        for f in p.faces() {
            patch_of[f - ni] = i;
        }
    }
    let mut uses = vec![0u32; mesh.n_points()];
    for f in 0..mesh.n_faces() {
        for &p in mesh.face(f) {
            uses[p] += 1;
        }
    }
    let mut report = MergeReport::default();
    // per cell: the wall faces it drops and the polygon (with its patch) that replaces them
    let mut merged: HashMap<usize, (Vec<usize>, Vec<usize>, usize)> = HashMap::new();
    for c in 0..mesh.n_cells() {
        for &w in &walls {
            let group: Vec<usize> = mesh
                .cell_faces(c)
                .iter()
                .copied()
                .filter(|&f| f >= ni && patch_of[f - ni] == w)
                .collect();
            if group.len() < 2 {
                continue;
            }
            debug_assert!(group.iter().all(|&f| own[f] == c));
            let pts: Vec<&[usize]> = group.iter().map(|&f| mesh.face(f)).collect();
            let Some(rim) = outline(&pts) else { continue };
            // the points that disappear must be used by these faces only
            let mut count: HashMap<usize, u32> = HashMap::new();
            for f in &pts {
                for &p in *f {
                    *count.entry(p).or_default() += 1;
                }
            }
            if count.iter().any(|(p, n)| !rim.contains(p) && uses[*p] != *n) {
                continue;
            }
            let worst = group.iter().map(|&f| tilt(cc[c], fc[f], fa[f])).fold(0.0, f64::max);
            let xs: Vec<V3> = rim.iter().map(|&p| mesh.points()[p]).collect();
            let (centre, area) = polygon(&xs);
            if tilt(cc[c], centre, area) >= worst {
                continue;
            }
            // only faces that lie in one smooth stretch of the wall: across a sharp edge (a
            // transom, a keel) the outline folds over the edge and leaves a degenerate cell
            let cos_max = max_fold.to_radians().cos();
            if max_fold < ANY_FOLD
                && group
                .iter()
                .any(|&f| dot(fa[f], area) < cos_max * norm(fa[f]) * norm(area))
            {
                continue;
            }
            if !may(c, &group, centre) {
                continue;
            }
            report.cells += 1;
            report.faces += group.len();
            merged.insert(c, (group, rim, w));
            break;
        }
    }
    if merged.is_empty() {
        return Ok((mesh.clone(), report));
    }
    let mut new_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    let cells: Vec<Vec<Vec<usize>>> = (0..mesh.n_cells())
        .map(|c| match merged.get(&c) {
            None => mesh.cell_faces(c).iter().map(|&f| mesh.face(f).to_vec()).collect(),
            Some((group, rim, w)) => {
                let mut key = rim.clone();
                key.sort_unstable();
                new_patch.insert(key, *w);
                mesh.cell_faces(c)
                    .iter()
                    .filter(|f| !group.contains(f))
                    .map(|&f| mesh.face(f).to_vec())
                    .chain(std::iter::once(rim.clone()))
                    .collect()
            }
        })
        .collect();
    let mut old_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    for f in ni..mesh.n_faces() {
        let mut key = mesh.face(f).to_vec();
        key.sort_unstable();
        old_patch.insert(key, patch_of[f - ni]);
    }
    let specs: Vec<PatchSpec> = mesh
        .patches()
        .iter()
        .map(|p| PatchSpec::new(p.name.clone(), p.kind))
        .collect();
    let m = build(mesh.points().to_vec(), &cells, &specs, |f, _| {
        let mut key = f.to_vec();
        key.sort_unstable();
        new_patch
            .get(&key)
            .or_else(|| old_patch.get(&key))
            .copied()
            .unwrap_or(0)
    })?;
    Ok((m, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PatchKind;

    #[test]
    fn faces_become_one_where_they_may() {
        // a box whose top is two faces side by side
        let points: Vec<V3> = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]].iter().flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]]).chain([[1.0, 0.0, 1.0], [1.0, 1.0, 1.0]]).collect();
        let cell = vec![vec![0, 2, 4, 6], vec![0, 2, 3, 8, 1], vec![2, 4, 5, 3], vec![4, 6, 7, 9, 5], vec![6, 0, 1, 7], vec![1, 8, 9, 7], vec![8, 3, 5, 9]];
        let specs = [PatchSpec::new("sides", PatchKind::Wall), PatchSpec::new("top", PatchKind::Patch)];
        let box_ = build(points, &[cell], &specs, |_, x| usize::from(x.iter().all(|p| p[2] == 1.0))).unwrap();
        assert_eq!(box_.patch("top").unwrap().len, 2);
        let mut asked = vec![];
        let (same, report) = merge_faces(&box_, &["top"], ANY_FOLD, |c, faces, _| {
            asked.push((c, faces.len()));
            false
        })
        .unwrap();
        assert_eq!((same.n_faces(), report.cells, asked), (7, 0, vec![(0, 2)]));
        let (one, report) = merge_faces(&box_, &["top"], MAX_FOLD_DEG, |_, _, centre| centre == [1.0, 0.5, 1.0]).unwrap();
        assert_eq!((one.patch("top").unwrap().len, one.face(one.n_faces() - 1).len(), report), (1, 6, MergeReport { cells: 1, faces: 2 }));
        assert!((one.cell_volumes()[0] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn a_face_turned_over_the_others_goes_on_a_flat_patch() {
        // the corner of a cube cut off to a plane: three faces around point 6, which snapping has
        // moved past the edge between 4 and 5, so that the face of those two is turned over
        let points: Vec<V3> = vec![[0.0, 0.0, 1.0], [2.0, 0.0, 0.0], [3.0, 1.5, 0.0], [2.0, 3.0, 0.0], [0.0, 3.0, 0.0], [-1.0, 1.5, 0.0], [-1.5, 2.8, 0.0], [0.0, 0.0, 0.0]];
        let top = [vec![7, 1, 2, 6], vec![2, 3, 4, 6], vec![4, 5, 7, 6]];
        let rim = [7, 1, 2, 3, 4, 5];
        let sides = (0..6).map(|k| vec![rim[k], rim[(k + 1) % 6], 0]);
        let cells = [top.iter().cloned().chain(sides).collect::<Vec<_>>()];
        let specs = [PatchSpec::new("sides", PatchKind::Wall), PatchSpec::new("flat", PatchKind::Patch)];
        let m = build(points, &cells, &specs, |_, x| usize::from(x.iter().all(|p| p[2] == 0.0))).unwrap();
        let down = |m: &PolyMesh| m.patch("flat").unwrap().faces().filter(|&f| m.face_areas()[f][2] < 0.0).count();
        assert_eq!((m.patch("flat").unwrap().len, down(&m)), (3, 2), "one of the three is turned over");
        assert_eq!(merge_wall_faces(&m, &["flat"]).unwrap().1.cells, 0);
        let (one, report) = merge_faces(&m, &["flat"], ANY_FOLD, |_, _, _| true).unwrap();
        assert_eq!((report.cells, one.patch("flat").unwrap().len, down(&one)), (1, 1, 1));
        assert!((one.cell_volumes()[0] - m.cell_volumes()[0]).abs() < 1e-12);
    }

    #[test]
    fn the_outline_of_three_quads_round_a_corner() {
        // three quads of a cube corner sharing point 0, all seen from outside
        let a = [0, 1, 2, 3];
        let b = [0, 3, 4, 5];
        let c = [0, 5, 6, 1];
        let rim = outline(&[&a, &b, &c]).unwrap();
        assert_eq!(rim.len(), 6);
        assert!(!rim.contains(&0));
        // two quads sharing an edge keep its end points
        let rim = outline(&[&a, &b]).unwrap();
        assert_eq!(rim.len(), 6);
        // two quads that only touch at a point are not one polygon
        assert!(outline(&[&[0, 1, 2, 3][..], &[0, 4, 5, 6][..]]).is_none());
    }
}
