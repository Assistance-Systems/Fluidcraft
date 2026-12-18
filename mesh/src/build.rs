//! Build a face-based mesh from cells given as lists of faces.
//!
//! Every generator and reader goes through here: it lists each cell's faces by their point
//! indices (in any rotation and either direction), and [`build`] matches shared faces between
//! cells, orients every face so its normal points out of its owner, orders the faces the way
//! [`PolyMesh`] expects and sorts the boundary faces into patches.

use crate::geom::{self, dot, sub, V3};
use crate::{MeshError, Patch, PatchKind, PolyMesh};
use rayon::prelude::*;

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
    classify: impl FnMut(&[usize], &[V3]) -> usize,
) -> Result<PolyMesh, MeshError> {
    build_hashed(points, cells, patches, classify, key_hash)
}

/// [`build`] with the hash that sorts the faces into runs of equal ones given, so that a test can
/// make hashes collide.
fn build_hashed(
    points: Vec<V3>,
    cells: &[Vec<Vec<usize>>],
    patches: &[PatchSpec],
    mut classify: impl FnMut(&[usize], &[V3]) -> usize,
    hash: impl Fn(&[usize]) -> u64 + Sync,
) -> Result<PolyMesh, MeshError> {
    // Rough cell centres, used only to orient faces.
    let centres: Vec<V3> = cells
        .par_iter()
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

    // Match faces by their sorted point lists: hash every face, sort the hashes, and compare the
    // faces of each run of equal hashes (a map of point lists spends its time on cache misses).
    // An entry is (hash, cell, face of the cell), the top bit of the last marking a face that
    // repeats a point.
    const REPEATS: u32 = 1 << 31;
    let mut entries: Vec<(u64, u32, u32)> = cells
        .par_iter()
        .enumerate()
        .flat_map_iter(|(c, faces)| {
            let mut key: Vec<usize> = Vec::new();
            faces
                .iter()
                .enumerate()
                .map(|(i, f)| {
                    key.clear();
                    key.extend_from_slice(f);
                    key.sort_unstable();
                    let repeats = key.windows(2).any(|w| w[0] == w[1]);
                    (hash(&key), c as u32, i as u32 | if repeats { REPEATS } else { 0 })
                })
                .collect::<Vec<_>>()
        })
        .collect();
    if let Some(e) = entries.iter().find(|e| e.2 & REPEATS != 0) {
        return Err(MeshError::Topology(format!("cell {} has a face that repeats a point", e.1)));
    }
    entries.par_sort_unstable();
    // the runs of equal hashes
    let mut starts: Vec<usize> = (0..entries.len()).filter(|&k| k == 0 || entries[k].0 != entries[k - 1].0).collect();
    starts.push(entries.len());
    // whether the two faces of a run of two have the same points (they do, but for a hash that
    // collided by chance)
    let same: Vec<bool> = (0..starts.len() - 1)
        .into_par_iter()
        .map(|r| {
            let (k, e) = (starts[r], starts[r + 1]);
            e - k == 2 && same_points(&cells[entries[k].1 as usize][entries[k].2 as usize], &cells[entries[k + 1].1 as usize][entries[k + 1].2 as usize])
        })
        .collect();
    let sorted_key = |c: u32, i: u32| -> Vec<usize> {
        let mut k = cells[c as usize][i as usize].clone();
        k.sort_unstable();
        k
    };
    // the faces seen twice (first and second sighting, in the order of the cells) and the faces
    // seen once; a face seen more often is a mistake
    let mut pairs: Vec<((u32, u32), (u32, u32))> = Vec::with_capacity(entries.len() / 2);
    let mut once: Vec<(usize, usize)> = Vec::new();
    let mut shared = false;
    for r in 0..starts.len() - 1 {
        let (k, e) = (starts[r], starts[r + 1]);
        match e - k {
            1 => once.push((entries[k].1 as usize, entries[k].2 as usize)),
            2 => {
                let (a, b) = (entries[k], entries[k + 1]);
                if same[r] {
                    pairs.push(((a.1, a.2), (b.1, b.2)));
                } else {
                    // two faces with the same hash by chance
                    once.push((a.1 as usize, a.2 as usize));
                    once.push((b.1 as usize, b.2 as usize));
                }
            }
            _ => {
                // several faces with the same hash: group them by their point lists
                let mut members: Vec<(Vec<usize>, u32, u32)> = entries[k..e].iter().map(|&(_, c, i)| (sorted_key(c, i), c, i)).collect();
                members.sort();
                let mut g = 0;
                while g < members.len() {
                    let mut h = g + 1;
                    while h < members.len() && members[h].0 == members[g].0 {
                        h += 1;
                    }
                    match h - g {
                        1 => once.push((members[g].1 as usize, members[g].2 as usize)),
                        2 => pairs.push(((members[g].1, members[g].2), (members[g + 1].1, members[g + 1].2))),
                        _ => shared = true,
                    }
                    g = h;
                }
            }
        }
    }
    drop(entries);
    pairs.par_sort_unstable_by_key(|p| p.1);
    if let Some(p) = pairs.iter().find(|p| (p.0).0 == (p.1).0) {
        return Err(MeshError::Topology(format!("cell {} has the same face twice", (p.1).0)));
    }
    if shared {
        return Err(MeshError::Topology("a face is shared by more than two cells".into()));
    }
    let internal: Vec<((usize, usize), (usize, usize))> = pairs.into_iter().map(|(a, b)| ((a.0 as usize, a.1 as usize), (b.0 as usize, b.1 as usize))).collect();
    let mut boundary = once;
    boundary.par_sort_by(|a, b| a.0.cmp(&b.0).then_with(|| cells[a.0][a.1].cmp(&cells[b.0][b.1])));

    // which faces of each cell to reverse so they point out of it
    let flips: Vec<Vec<bool>> = cells
        .par_iter()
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
        .into_par_iter()
        .map(|(a, b)| {
            let ((o, i), n) = if a.0 < b.0 { (a, b.0) } else { (b, a.0) };
            (o, n, orient(o, i))
        })
        .collect();
    internal.par_sort_by_key(|(o, n, _)| (*o, *n));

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

/// Whether two faces have the same points, in any order.
fn same_points(a: &[usize], b: &[usize]) -> bool {
    const N: usize = 16;
    if a.len() != b.len() {
        return false;
    }
    let n = a.len();
    if n <= N {
        let (mut x, mut y) = ([0usize; N], [0usize; N]);
        x[..n].copy_from_slice(a);
        y[..n].copy_from_slice(b);
        x[..n].sort_unstable();
        y[..n].sort_unstable();
        x[..n] == y[..n]
    } else {
        let (mut x, mut y) = (a.to_vec(), b.to_vec());
        x.sort_unstable();
        y.sort_unstable();
        x == y
    }
}

/// A hash of a sorted point list (the key two cells' sightings of a face share), for sorting the
/// faces of a mesh into runs of equal ones.
fn key_hash(key: &[usize]) -> u64 {
    let mut h = key.len() as u64;
    for &p in key {
        h = (h.rotate_left(5) ^ p as u64).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    (h ^ (h >> 32)).wrapping_mul(0x9e37_79b9_7f4a_7c15)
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
    // every edge run of every face, in the order of the faces: (smaller point, larger point,
    // position in that order); sorted, the two runs of an edge are next to each other
    let total: usize = faces.iter().map(|f| f.len()).sum();
    let mut start = Vec::with_capacity(faces.len() + 1);
    let mut face_of = Vec::with_capacity(total);
    let mut keyed: Vec<(usize, usize, usize)> = Vec::with_capacity(total);
    for (i, f) in faces.iter().enumerate() {
        start.push(face_of.len());
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            keyed.push((a.min(b), a.max(b), face_of.len()));
            face_of.push(i);
        }
    }
    start.push(face_of.len());
    keyed.sort_unstable();
    // an edge of a closed cell is run by two faces, no more and no fewer
    let pairs = keyed.chunks_exact(2);
    if keyed.len() & 1 != 0 || pairs.clone().any(|e| (e[0].0, e[0].1) != (e[1].0, e[1].1)) || pairs.clone().skip(1).zip(pairs).any(|(n, p)| (n[0].0, n[0].1) == (p[0].0, p[0].1)) {
        return by_side();
    }
    // the edge run (position) -> the pair of runs it is in
    let mut pair = vec![0usize; total];
    for (g, e) in keyed.chunks_exact(2).enumerate() {
        pair[e[0].2] = g;
        pair[e[1].2] = g;
    }
    // whether the run at a position goes from the smaller point to the larger
    let up = |p: usize| -> bool {
        let j = face_of[p];
        let f = &faces[j];
        let k = p - start[j];
        f[k] < f[(k + 1) % f.len()]
    };
    let mut flip: Vec<Option<bool>> = vec![None; faces.len()];
    flip[0] = Some(false);
    let mut todo = vec![0];
    while let Some(i) = todo.pop() {
        let fi = flip[i].unwrap();
        let f = &faces[i];
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            let g = pair[start[i] + k];
            // the two runs of the edge, the one listed first and the one listed second
            let (p0, p1) = (keyed[2 * g].2, keyed[2 * g + 1].2);
            let other = if face_of[p0] == i { p1 } else { p0 };
            let (j, up) = (face_of[other], up(other));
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// What `build` was before faces were matched by sorting hashes: a map of sorted point lists
    /// for the faces and a map of edges for the cells. `build` has to give the same mesh as it
    /// for every input, and the same error where there is one mistake in the input.
    fn reference_build(
        points: Vec<V3>,
        cells: &[Vec<Vec<usize>>],
        patches: &[PatchSpec],
        mut classify: impl FnMut(&[usize], &[V3]) -> usize,
    ) -> Result<PolyMesh, MeshError> {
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
        let flips: Vec<Vec<bool>> = cells.iter().enumerate().map(|(c, faces)| reference_outward(&points, faces, centres[c])).collect();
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
                return Err(MeshError::Topology(format!("boundary face sorted into patch {k}, but there are {}", patches.len())));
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
            out_patches.push(Patch { name: spec.name.clone(), kind: spec.kind, start: faces.len(), len: list.len() });
            for (c, f) in list {
                faces.push(f);
                owner.push(c);
            }
        }
        PolyMesh::new(points, faces, owner, neighbour, out_patches)
    }

    fn reference_outward(points: &[V3], faces: &[Vec<usize>], c: V3) -> Vec<bool> {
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

    /// A small deterministic random source.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn unit(&mut self) -> f64 {
            (self.next() % 10_000) as f64 / 10_000.0
        }
        fn shuffle<T>(&mut self, v: &mut [T]) {
            for i in (1..v.len()).rev() {
                let j = self.below(i + 1);
                v.swap(i, j);
            }
        }
    }

    type Cells = Vec<Vec<Vec<usize>>>;

    /// `nx * ny * nz` hexahedra on a grid with moved points.
    fn hex_block(rng: &mut Rng, n: [usize; 3]) -> (Vec<V3>, Cells) {
        let p = |i: usize, j: usize, k: usize| (k * (n[1] + 1) + j) * (n[0] + 1) + i;
        let mut points = Vec::new();
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    points.push([i as f64 + 0.2 * rng.unit(), j as f64 + 0.2 * rng.unit(), k as f64 + 0.2 * rng.unit()]);
                }
            }
        }
        let mut cells = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    let (a, b, c, d) = (p(i, j, k), p(i + 1, j, k), p(i + 1, j + 1, k), p(i, j + 1, k));
                    let (e, f, g, h) = (p(i, j, k + 1), p(i + 1, j, k + 1), p(i + 1, j + 1, k + 1), p(i, j + 1, k + 1));
                    cells.push(vec![vec![a, d, c, b], vec![e, f, g, h], vec![a, b, f, e], vec![d, h, g, c], vec![a, e, h, d], vec![b, c, g, f]]);
                }
            }
        }
        (points, cells)
    }

    /// Triangular prisms: every square of an `nx * ny` grid split in two, `nz` layers high.
    fn prism_block(rng: &mut Rng, n: [usize; 3]) -> (Vec<V3>, Cells) {
        let p = |i: usize, j: usize, k: usize| (k * (n[1] + 1) + j) * (n[0] + 1) + i;
        let mut points = Vec::new();
        for k in 0..=n[2] {
            for j in 0..=n[1] {
                for i in 0..=n[0] {
                    points.push([i as f64 + 0.2 * rng.unit(), j as f64 + 0.2 * rng.unit(), k as f64 + 0.2 * rng.unit()]);
                }
            }
        }
        let mut cells = Vec::new();
        for k in 0..n[2] {
            for j in 0..n[1] {
                for i in 0..n[0] {
                    for tri in [[(i, j), (i + 1, j), (i + 1, j + 1)], [(i, j), (i + 1, j + 1), (i, j + 1)]] {
                        let lo: Vec<usize> = tri.iter().map(|&(x, y)| p(x, y, k)).collect();
                        let hi: Vec<usize> = tri.iter().map(|&(x, y)| p(x, y, k + 1)).collect();
                        let mut faces = vec![lo.clone(), hi.clone()];
                        for s in 0..3 {
                            faces.push(vec![lo[s], lo[(s + 1) % 3], hi[(s + 1) % 3], hi[s]]);
                        }
                        cells.push(faces);
                    }
                }
            }
        }
        (points, cells)
    }

    /// A stack of `count` prisms over the polygon `ring` (in the xy plane).
    fn prisms(rng: &mut Rng, ring: &[[f64; 2]], count: usize) -> (Vec<V3>, Cells) {
        let sides = ring.len();
        let mut points = Vec::new();
        for k in 0..=count {
            for r in ring {
                points.push([r[0] + 0.05 * rng.unit(), r[1] + 0.05 * rng.unit(), k as f64 + 0.1 * rng.unit()]);
            }
        }
        let ring = |k: usize| -> Vec<usize> { (0..sides).map(|s| k * sides + s).collect() };
        let mut cells = Vec::new();
        for k in 0..count {
            let mut faces = vec![ring(k), ring(k + 1)];
            for s in 0..sides {
                let t = (s + 1) % sides;
                faces.push(vec![k * sides + s, k * sides + t, (k + 1) * sides + t, (k + 1) * sides + s]);
            }
            cells.push(faces);
        }
        (points, cells)
    }

    /// Regular polygons with `sides` corners, for more than sixteen of them.
    fn cylinders(rng: &mut Rng, sides: usize, count: usize) -> (Vec<V3>, Cells) {
        let ring: Vec<[f64; 2]> = (0..sides)
            .map(|s| {
                let a = 2.0 * std::f64::consts::PI * s as f64 / sides as f64;
                [a.cos(), a.sin()]
            })
            .collect();
        prisms(rng, &ring, count)
    }

    /// L-shaped prisms: the mean of their points lies outside them, in the notch.
    fn l_prisms(rng: &mut Rng, count: usize) -> (Vec<V3>, Cells) {
        prisms(rng, &[[0.0, 0.0], [3.0, 0.0], [3.0, 1.0], [1.0, 1.0], [1.0, 3.0], [0.0, 3.0]], count)
    }

    /// Hexagonal prisms on a honeycomb, `nx * ny` of them; points shared between neighbours.
    fn honeycomb(rng: &mut Rng, n: [usize; 2]) -> (Vec<V3>, Cells) {
        let mut index: HashMap<(i64, i64, usize), usize> = HashMap::new();
        let mut points: Vec<V3> = Vec::new();
        let mut at = |x: f64, y: f64, level: usize, rng: &mut Rng| -> usize {
            let key = ((x * 1000.0).round() as i64, (y * 1000.0).round() as i64, level);
            *index.entry(key).or_insert_with(|| {
                points.push([x + 0.02 * rng.unit(), y + 0.02 * rng.unit(), level as f64 + 0.02 * rng.unit()]);
                points.len() - 1
            })
        };
        let mut cells = Vec::new();
        for j in 0..n[1] {
            for i in 0..n[0] {
                let (cx, cy) = (1.5 * i as f64, 3f64.sqrt() * (j as f64 + 0.5 * (i % 2) as f64));
                let ring = |level: usize, at: &mut dyn FnMut(f64, f64, usize, &mut Rng) -> usize, rng: &mut Rng| -> Vec<usize> {
                    (0..6)
                        .map(|s| {
                            let a = std::f64::consts::PI / 3.0 * s as f64;
                            at(cx + a.cos(), cy + a.sin(), level, rng)
                        })
                        .collect()
                };
                let lo = ring(0, &mut at, rng);
                let hi = ring(1, &mut at, rng);
                let mut faces = vec![lo.clone(), hi.clone()];
                for s in 0..6 {
                    faces.push(vec![lo[s], lo[(s + 1) % 6], hi[(s + 1) % 6], hi[s]]);
                }
                cells.push(faces);
            }
        }
        (points, cells)
    }

    /// Number the points and the cells differently, list the faces of every cell in another
    /// order, and write every face from another point and in either direction.
    fn scramble(rng: &mut Rng, points: &mut Vec<V3>, cells: &mut Cells, mirror: bool) {
        let mut perm: Vec<usize> = (0..points.len()).collect();
        rng.shuffle(&mut perm);
        let mut moved = vec![[0.0; 3]; points.len()];
        for (old, &new) in perm.iter().enumerate() {
            moved[new] = points[old];
            if mirror {
                moved[new][0] = -moved[new][0];
            }
        }
        *points = moved;
        for faces in cells.iter_mut() {
            for f in faces.iter_mut() {
                for p in f.iter_mut() {
                    *p = perm[*p];
                }
                let r = rng.below(f.len());
                f.rotate_left(r);
                if rng.below(2) == 0 {
                    f.reverse();
                }
            }
            rng.shuffle(faces);
        }
        rng.shuffle(cells);
    }

    fn same_mesh(a: &PolyMesh, b: &PolyMesh) -> bool {
        a.n_cells() == b.n_cells()
            && a.n_faces() == b.n_faces()
            && a.owner() == b.owner()
            && a.neighbour() == b.neighbour()
            && a.patches() == b.patches()
            && a.points() == b.points()
            && (0..a.n_faces()).all(|f| a.face(f) == b.face(f))
    }

    fn specs() -> Vec<PatchSpec> {
        vec![PatchSpec::new("a", PatchKind::Wall), PatchSpec::new("b", PatchKind::Patch), PatchSpec::new("c", PatchKind::Symmetry)]
    }

    /// Give the mesh to `build` (with the given hash) and to the reference and compare.
    fn agree(points: &[V3], cells: &Cells, hash: impl Fn(&[usize]) -> u64 + Sync) -> Result<(), String> {
        let classify = |f: &[usize], _: &[V3]| f.iter().sum::<usize>() % 3;
        let new = build_hashed(points.to_vec(), cells, &specs(), classify, hash);
        let old = reference_build(points.to_vec(), cells, &specs(), classify);
        match (new, old) {
            (Ok(a), Ok(b)) if same_mesh(&a, &b) => Ok(()),
            (Ok(_), Ok(_)) => Err("the meshes differ".into()),
            (Err(a), Err(b)) if a == b => Ok(()),
            (a, b) => Err(format!("new {:?}, old {:?}", a.map(|m| m.n_faces()), b.map(|m| m.n_faces()))),
        }
    }

    type Hash = fn(&[usize]) -> u64;

    /// The hashes the tests run with: the real one, one that only tells the number of points (so
    /// that different faces share hashes in runs of two or more), and one that never tells.
    fn hashes() -> Vec<(&'static str, Hash)> {
        vec![("real", key_hash), ("by length", |k| k.len() as u64), ("by first point", |k| k[0] as u64 % 5), ("constant", |_| 0)]
    }

    #[test]
    fn the_sorted_matching_gives_the_same_mesh_as_the_maps_on_every_kind_of_cell() {
        for seed in 1..=12u64 {
            let mut rng = Rng(0x9e37_79b9_7f4a_7c15 ^ seed.wrapping_mul(0x2545_f491_4f6c_dd1d));
            let n = [1 + rng.below(4), 1 + rng.below(4), 1 + rng.below(3)];
            let (sides, count) = (5 + 5 * rng.below(4), 1 + rng.below(4));
            let flat = [1 + rng.below(4), 1 + rng.below(4)];
            let meshes = [hex_block(&mut rng, n), prism_block(&mut rng, n), cylinders(&mut rng, sides, count), honeycomb(&mut rng, flat), l_prisms(&mut rng, count)];
            for (kind, (mut points, mut cells)) in meshes.into_iter().enumerate() {
                scramble(&mut rng, &mut points, &mut cells, seed % 3 == 0);
                for (name, hash) in hashes() {
                    agree(&points, &cells, hash).unwrap_or_else(|e| panic!("seed {seed}, kind {kind}, hash {name}: {e}"));
                }
            }
        }
    }

    #[test]
    fn cells_that_do_not_close_are_oriented_by_the_side_of_their_centre_as_before() {
        for seed in 1..=12u64 {
            let mut rng = Rng(0xdead_beef ^ seed.wrapping_mul(0x2545_f491_4f6c_dd1d));
            let (mut points, mut cells) = hex_block(&mut rng, [3, 2, 2]);
            // leave a face out of some cells, so that their edges are run once, and of a neighbour
            // of one of them, so that a face stays unmatched on both sides
            for cell in cells.iter_mut() {
                if rng.below(3) == 0 {
                    let i = rng.below(cell.len());
                    cell.remove(i);
                }
            }
            scramble(&mut rng, &mut points, &mut cells, false);
            for (name, hash) in hashes() {
                agree(&points, &cells, hash).unwrap_or_else(|e| panic!("seed {seed}, hash {name}: {e}"));
            }
        }
    }

    #[test]
    fn a_mesh_with_one_mistake_gets_the_same_error_as_before() {
        let mut rng = Rng(7);
        // a face that repeats a point, in the last cell
        let (mut points, mut cells) = hex_block(&mut rng, [2, 2, 1]);
        let last = cells.len() - 1;
        cells[last][0][1] = cells[last][0][0];
        scramble(&mut rng, &mut points, &mut cells, false);
        for (name, hash) in hashes() {
            agree(&points, &cells, hash).unwrap_or_else(|e| panic!("repeated point, hash {name}: {e}"));
            let m = build_hashed(points.clone(), &cells, &specs(), |_, _| 0, hash);
            assert!(matches!(m, Err(MeshError::Topology(ref s)) if s.ends_with("has a face that repeats a point")), "{m:?}");
        }
        // the same face twice in a cell, on the boundary
        let (points, mut cells) = hex_block(&mut rng, [1, 1, 1]);
        let again = cells[0][2].clone();
        cells[0].push(again);
        for (name, hash) in hashes() {
            agree(&points, &cells, hash).unwrap_or_else(|e| panic!("same face twice, hash {name}: {e}"));
            let m = build_hashed(points.clone(), &cells, &specs(), |_, _| 0, hash);
            assert_eq!(m.err(), Some(MeshError::Topology("cell 0 has the same face twice".into())));
        }
        // a face of two cells in a third one
        let (points, mut cells) = hex_block(&mut rng, [2, 1, 1]);
        let shared = cells[0][5].clone();
        cells.push(vec![shared]);
        for (name, hash) in hashes() {
            agree(&points, &cells, hash).unwrap_or_else(|e| panic!("shared by three, hash {name}: {e}"));
            let m = build_hashed(points.clone(), &cells, &specs(), |_, _| 0, hash);
            assert_eq!(m.err(), Some(MeshError::Topology("a face is shared by more than two cells".into())));
        }
        // a boundary face sorted into a patch that is not there
        let (points, cells) = hex_block(&mut rng, [2, 1, 1]);
        for (name, hash) in hashes() {
            let new = build_hashed(points.clone(), &cells, &specs(), |_, _| 3, hash);
            let old = reference_build(points.clone(), &cells, &specs(), |_, _| 3);
            assert_eq!(new.err(), old.err(), "hash {name}");
        }
    }

    #[test]
    fn cells_that_are_not_convex_come_out_with_every_face_pointing_out_of_them() {
        for seed in 1..=8u64 {
            let mut rng = Rng(0x1234_5678_9abc_def1 ^ seed.wrapping_mul(0x2545_f491_4f6c_dd1d));
            let count = 1 + rng.below(3);
            let (mut points, mut cells) = l_prisms(&mut rng, count);
            scramble(&mut rng, &mut points, &mut cells, seed % 2 == 0);
            // a face sorted by the side of the mean of its cell's points would be turned the wrong
            // way here; a cell with its faces all turned out has a positive volume
            let m = build(points, &cells, &specs(), |f, _| f.iter().sum::<usize>() % 3).unwrap();
            assert!(m.cell_volumes().iter().all(|&v| v > 0.0), "seed {seed}: {:?}", m.cell_volumes());
        }
    }

    #[test]
    fn two_faces_between_the_same_cells_come_in_the_order_the_second_cell_lists_them() {
        let points: Vec<V3> = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let (low, high) = (vec![0, 1, 2, 3], vec![4, 5, 6, 7]);
        let cells: Cells = vec![vec![low.clone(), high.clone()], vec![high, low]];
        let sorted = |f: &[usize]| {
            let mut v = f.to_vec();
            v.sort_unstable();
            v
        };
        for (name, hash) in hashes() {
            agree(&points, &cells, hash).unwrap_or_else(|e| panic!("hash {name}: {e}"));
            let m = build_hashed(points.clone(), &cells, &specs(), |_, _| 0, hash).unwrap();
            assert_eq!((m.neighbour(), sorted(m.face(0)), sorted(m.face(1))), (&[1, 1][..], vec![4, 5, 6, 7], vec![0, 1, 2, 3]), "hash {name}");
        }
    }

    #[test]
    fn faces_of_more_than_sixteen_points_are_compared_as_well() {
        assert!(same_points(&(0..20).collect::<Vec<_>>(), &(0..20).rev().collect::<Vec<_>>()));
        let mut other: Vec<usize> = (0..20).collect();
        other[7] = 40;
        assert!(!same_points(&(0..20).collect::<Vec<_>>(), &other));
        assert!(!same_points(&[1, 2, 3], &[1, 2, 3, 4]));
        assert!(same_points(&[3, 1, 2], &[2, 3, 1]));
        assert!(!same_points(&[1, 2, 3], &[1, 2, 4]));
    }
}
