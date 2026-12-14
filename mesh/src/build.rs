//! Build a face-based mesh from cells given as lists of faces.
//!
//! Every generator and reader goes through here: it lists each cell's faces by their point
//! indices (in any rotation and either direction), and [`build`] matches shared faces between
//! cells, orients every face so its normal points out of its owner, orders the faces the way
//! [`PolyMesh`] expects and sorts the boundary faces into patches.

use crate::geom::{self, dot, sub, V3};
use crate::{MeshError, Patch, PatchKind, PolyMesh};
use std::collections::HashMap;

/// The patches a mesh will have, and how to sort boundary faces into them.
pub struct PatchSpec {
    pub name: String,
    pub kind: PatchKind,
}

impl PatchSpec {
    pub fn new(name: impl Into<String>, kind: PatchKind) -> PatchSpec {
        PatchSpec {
            name: name.into(),
            kind,
        }
    }
}

/// Build a mesh.
///
/// * `points` – the mesh points.
/// * `cells` – for every cell, its faces as point lists. A face shared by two cells must use the
///   same points in both (in any order); a face that appears once is a boundary face.
/// * `patches` – the boundary patches, in the order they will be stored.
/// * `classify` – called for every boundary face with its points; returns the index into
///   `patches`. Patches that end up with no faces are kept (OpenFOAM does the same).
pub fn build(
    points: Vec<V3>,
    cells: &[Vec<Vec<usize>>],
    patches: &[PatchSpec],
    mut classify: impl FnMut(&[usize], &[V3]) -> usize,
) -> Result<PolyMesh, MeshError> {
    // Rough cell centres, used only to orient faces.
    let centres: Vec<V3> = cells
        .iter()
        .map(|faces| {
            let mut pts: Vec<usize> = faces.iter().flatten().copied().collect();
            pts.sort_unstable();
            pts.dedup();
            let mut c = [0.0; 3];
            for &p in &pts {
                c = geom::add(c, points[p]);
            }
            geom::scale(c, 1.0 / pts.len().max(1) as f64)
        })
        .collect();

    // Match faces by their sorted point lists.
    let mut seen: HashMap<Vec<usize>, (usize, usize)> = HashMap::new();
    let mut internal: Vec<((usize, usize), (usize, usize))> = Vec::new();
    for (c, faces) in cells.iter().enumerate() {
        for (i, f) in faces.iter().enumerate() {
            let mut key = f.clone();
            key.sort_unstable();
            if key.windows(2).any(|w| w[0] == w[1]) {
                return Err(MeshError::Topology(format!("cell {c} has a face that repeats a point")));
            }
            match seen.remove(&key) {
                Some((c0, i0)) => {
                    if c0 == c {
                        return Err(MeshError::Topology(format!("cell {c} has the same face twice")));
                    }
                    internal.push(((c0, i0), (c, i)));
                }
                None => {
                    seen.insert(key, (c, i));
                }
            }
        }
    }
    // A face seen three times would have been inserted again after its pair was removed; catch it.
    let mut boundary: Vec<(usize, usize)> = seen.into_values().collect();
    boundary.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| cells[a.0][a.1].cmp(&cells[b.0][b.1])));
    {
        let mut inner_keys: HashMap<Vec<usize>, ()> = HashMap::with_capacity(internal.len());
        for &((c, i), _) in &internal {
            let mut k = cells[c][i].clone();
            k.sort_unstable();
            if inner_keys.insert(k, ()).is_some() {
                return Err(MeshError::Topology("a face is shared by more than two cells".into()));
            }
        }
        for &(c, i) in &boundary {
            let mut k = cells[c][i].clone();
            k.sort_unstable();
            if inner_keys.contains_key(&k) {
                return Err(MeshError::Topology("a face is shared by more than two cells".into()));
            }
        }
    }

    // which faces of each cell to reverse so they point out of it
    let flips: Vec<Vec<bool>> = cells
        .iter()
        .enumerate()
        .map(|(c, faces)| outward(&points, faces, centres[c]))
        .collect();
    let orient = |c: usize, i: usize| -> Vec<usize> {
        let mut f = cells[c][i].clone();
        if flips[c][i] {
            f.reverse();
        }
        f
    };

    let mut internal: Vec<(usize, usize, Vec<usize>)> = internal
        .into_iter()
        .map(|(a, b)| {
            let ((o, i), n) = if a.0 < b.0 { (a, b.0) } else { (b, a.0) };
            (o, n, orient(o, i))
        })
        .collect();
    internal.sort_by_key(|(o, n, _)| (*o, *n));

    let mut by_patch: Vec<Vec<(usize, Vec<usize>)>> = vec![Vec::new(); patches.len()];
    for (c, i) in boundary {
        let f = cells[c][i].clone();
        let fp: Vec<V3> = f.iter().map(|&p| points[p]).collect();
        let k = classify(&f, &fp);
        if k >= patches.len() {
            return Err(MeshError::Topology(format!(
                "boundary face sorted into patch {k}, but there are {}",
                patches.len()
            )));
        }
        by_patch[k].push((c, orient(c, i)));
    }

    let mut faces = Vec::new();
    let mut owner = Vec::new();
    let mut neighbour = Vec::new();
    for (o, n, f) in internal {
        faces.push(f);
        owner.push(o);
        neighbour.push(n);
    }
    let mut out_patches = Vec::new();
    for (spec, list) in patches.iter().zip(by_patch) {
        out_patches.push(Patch {
            name: spec.name.clone(),
            kind: spec.kind,
            start: faces.len(),
            len: list.len(),
        });
        for (c, f) in list {
            faces.push(f);
            owner.push(c);
        }
    }
    PolyMesh::new(points, faces, owner, neighbour, out_patches)
}

/// For each face of a cell, whether to reverse it so it points out of the cell. The faces are
/// first made consistent with each other (every edge run once each way), and the whole cell
/// then turned outwards by the sign of its volume; that holds for thin cells over a bent face,
/// where the side of a face its centre lies on says little. A cell whose faces do not close
/// up falls back to that side test against the rough centre `c`.
fn outward(points: &[V3], faces: &[Vec<usize>], c: V3) -> Vec<bool> {
    let by_side = || {
        faces
            .iter()
            .map(|f| {
                let fp: Vec<V3> = f.iter().map(|&p| points[p]).collect();
                let (fc, fa) = geom::polygon(&fp);
                dot(fa, sub(fc, c)) < 0.0
            })
            .collect()
    };
    // undirected edge -> (face, runs from the smaller point to the larger)
    let mut edges: HashMap<(usize, usize), Vec<(usize, bool)>> = HashMap::new();
    for (i, f) in faces.iter().enumerate() {
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            edges.entry((a.min(b), a.max(b))).or_default().push((i, a < b));
        }
    }
    if edges.values().any(|v| v.len() != 2) {
        return by_side();
    }
    let mut flip: Vec<Option<bool>> = vec![None; faces.len()];
    flip[0] = Some(false);
    let mut todo = vec![0];
    while let Some(i) = todo.pop() {
        let fi = flip[i].unwrap();
        let f = &faces[i];
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            let e = &edges[&(a.min(b), a.max(b))];
            let (j, up) = if e[0].0 == i { e[1] } else { e[0] };
            // the two faces must run the edge in opposite directions: face j, as stored, runs
            // it upwards when `up`, so it is reversed exactly when face i (as used) does too
            let want = up == ((a < b) != fi);
            match flip[j] {
                None => {
                    flip[j] = Some(want);
                    todo.push(j);
                }
                Some(fj) if fj != want => return by_side(),
                Some(_) => {}
            }
        }
    }
    let Some(flip) = flip.into_iter().collect::<Option<Vec<bool>>>() else {
        return by_side();
    };
    // three times the volume enclosed, by the divergence theorem
    let mut vol = 0.0;
    for (f, &r) in faces.iter().zip(&flip) {
        let fp: Vec<V3> = f.iter().map(|&p| points[p]).collect();
        let (fc, fa) = geom::polygon(&fp);
        let s = dot(sub(fc, c), fa);
        vol += if r { -s } else { s };
    }
    if vol == 0.0 {
        return by_side();
    }
    flip.into_iter().map(|r| r != (vol < 0.0)).collect()
}
