//! Cell renumbering for memory locality.
//!
//! A finite-volume solver reads the values of each cell's neighbours in every loop. When
//! neighbours have nearby numbers, those reads hit the cache; when they are far apart, each one is
//! a trip to main memory. [`renumbered`] gives the mesh in reverse Cuthill–McKee order (cells
//! numbered by breadth-first fronts, which keeps the distance between neighbours' numbers small),
//! with the internal faces sorted by owner and then neighbour, as the solver's sweeps expect.

use crate::{MeshError, PolyMesh, Zone};
use std::collections::VecDeque;

/// The reverse Cuthill–McKee order of the cells: `order[new] = old`. Every connected part starts
/// from a cell of few neighbours far from the rest (a pseudo-peripheral cell), and the
/// neighbours of a cell are taken in order of their number of neighbours.
pub fn rcm_order(m: &PolyMesh) -> Vec<usize> {
    let n = m.n_cells();
    let (own, nb) = (m.owner(), m.neighbour());
    let mut start = vec![0usize; n + 1];
    for f in 0..nb.len() {
        start[own[f] + 1] += 1;
        start[nb[f] + 1] += 1;
    }
    for c in 0..n {
        start[c + 1] += start[c];
    }
    let mut adj = vec![0usize; start[n]];
    let mut fill = start.clone();
    for f in 0..nb.len() {
        adj[fill[own[f]]] = nb[f];
        fill[own[f]] += 1;
        adj[fill[nb[f]]] = own[f];
        fill[nb[f]] += 1;
    }
    let deg = |c: usize| start[c + 1] - start[c];
    let mut placed = vec![false; n];
    let mut order = Vec::with_capacity(n);
    let mut level = vec![usize::MAX; n];
    // breadth-first levels from `s` over the unplaced cells: the last cell reached and the depth
    let bfs = |s: usize, level: &mut Vec<usize>, placed: &[bool], touched: &mut Vec<usize>| -> (usize, usize) {
        for &c in touched.iter() {
            level[c] = usize::MAX;
        }
        touched.clear();
        let mut q = VecDeque::from([s]);
        level[s] = 0;
        touched.push(s);
        let (mut last, mut depth) = (s, 0);
        while let Some(c) = q.pop_front() {
            if level[c] > depth || (level[c] == depth && deg(c) < deg(last)) {
                (last, depth) = (c, level[c]);
            }
            for &o in &adj[start[c]..start[c + 1]] {
                if !placed[o] && level[o] == usize::MAX {
                    level[o] = level[c] + 1;
                    touched.push(o);
                    q.push_back(o);
                }
            }
        }
        (last, depth)
    };
    let mut touched = Vec::new();
    for seed in 0..n {
        if placed[seed] {
            continue;
        }
        // a pseudo-peripheral start: walk to the far end until the depth stops growing
        let (mut s, mut depth) = bfs(seed, &mut level, &placed, &mut touched);
        for _ in 0..8 {
            let (far, d) = bfs(s, &mut level, &placed, &mut touched);
            if d <= depth {
                break;
            }
            (s, depth) = (far, d);
        }
        let first = order.len();
        order.push(s);
        placed[s] = true;
        let mut head = first;
        let mut next: Vec<usize> = Vec::new();
        while head < order.len() {
            let c = order[head];
            head += 1;
            next.clear();
            next.extend(adj[start[c]..start[c + 1]].iter().copied().filter(|&o| !placed[o]));
            next.sort_unstable_by_key(|&o| (deg(o), o));
            next.dedup();
            for &o in &next {
                placed[o] = true;
                order.push(o);
            }
        }
        order[first..].reverse();
    }
    order
}

/// The cells in Morton (Z-curve) order of their centres: `order[new] = old`. Cells close in
/// space get close numbers at every scale, which suits caches of every size.
pub fn morton_order(m: &PolyMesh) -> Vec<usize> {
    let (lo, hi) = m.bounds();
    let cc = m.cell_centres();
    let scale: Vec<f64> = (0..3).map(|k| if hi[k] > lo[k] { ((1u64 << 21) - 1) as f64 / (hi[k] - lo[k]) } else { 0.0 }).collect();
    let spread = |mut x: u64| {
        x &= 0x1f_ffff;
        x = (x | x << 32) & 0x1f00000000ffff;
        x = (x | x << 16) & 0x1f0000ff0000ff;
        x = (x | x << 8) & 0x100f00f00f00f00f;
        x = (x | x << 4) & 0x10c30c30c30c30c3;
        (x | x << 2) & 0x1249249249249249
    };
    let mut keys: Vec<(u64, usize)> = cc
        .iter()
        .enumerate()
        .map(|(c, p)| {
            let q = |k: usize| (((p[k] - lo[k]) * scale[k]).max(0.0) as u64).min((1 << 21) - 1);
            (spread(q(0)) | spread(q(1)) << 1 | spread(q(2)) << 2, c)
        })
        .collect();
    keys.sort_unstable();
    keys.into_iter().map(|(_, c)| c).collect()
}

/// `m` with its cells numbered as `order` says (`order[new] = old`). Internal faces are sorted by
/// their new owner and neighbour (a face whose cells swap their order is turned round); boundary
/// faces keep their places, so patches are unchanged. Cell and face zones follow. A mesh with
/// coupled faces (periodic pairs, interfaces) comes back unchanged.
pub fn renumbered_with(m: &PolyMesh, order: &[usize]) -> Result<PolyMesh, MeshError> {
    let n = m.n_cells();
    if order.len() != n {
        return Err(MeshError::Topology(format!("an order of {} cells for a mesh of {n}", order.len())));
    }
    if m.coupled().is_some() {
        return Ok(m.clone());
    }
    let mut new_of = vec![usize::MAX; n];
    for (new, &old) in order.iter().enumerate() {
        if old >= n || new_of[old] != usize::MAX {
            return Err(MeshError::Topology("the cell order is not a permutation".into()));
        }
        new_of[old] = new;
    }
    let (own, nb) = (m.owner(), m.neighbour());
    let ni = nb.len();
    let nf = m.n_faces();
    // internal faces: (owner, neighbour, old face, turned)
    let mut inner: Vec<(usize, usize, usize, bool)> = (0..ni)
        .map(|f| {
            let (a, b) = (new_of[own[f]], new_of[nb[f]]);
            if a < b { (a, b, f, false) } else { (b, a, f, true) }
        })
        .collect();
    inner.sort_unstable();
    let mut faces = Vec::with_capacity(nf);
    let mut owner = Vec::with_capacity(nf);
    let mut neighbour = Vec::with_capacity(ni);
    let mut new_face = vec![0usize; nf];
    for (k, &(a, b, f, turned)) in inner.iter().enumerate() {
        let mut pts = m.face(f).to_vec();
        if turned {
            pts.reverse();
        }
        faces.push(pts);
        owner.push(a);
        neighbour.push(b);
        new_face[f] = k;
    }
    for f in ni..nf {
        faces.push(m.face(f).to_vec());
        owner.push(new_of[own[f]]);
        new_face[f] = f;
    }
    let mut out = PolyMesh::new(m.points().to_vec(), faces, owner, neighbour, m.patches().to_vec())?;
    out.cell_zones = m
        .cell_zones
        .iter()
        .map(|z| {
            let mut items: Vec<usize> = z.items.iter().map(|&c| new_of[c]).collect();
            items.sort_unstable();
            Zone { name: z.name.clone(), items }
        })
        .collect();
    out.face_zones = m
        .face_zones
        .iter()
        .map(|z| {
            let mut items: Vec<usize> = z.items.iter().map(|&f| new_face[f]).collect();
            items.sort_unstable();
            Zone { name: z.name.clone(), items }
        })
        .collect();
    Ok(out)
}

/// `m` in reverse Cuthill–McKee order ([`rcm_order`], [`renumbered_with`]).
pub fn renumbered(m: &PolyMesh) -> Result<PolyMesh, MeshError> {
    renumbered_with(m, &rcm_order(m))
}

/// `m` in reverse Cuthill–McKee order when that at least halves the mean distance between
/// neighbours' numbers ([`mean_neighbour_distance`]), else `m` as it is. Meshes from FluidCraft's
/// own meshers come in an order of their octree that is already local (there reverse
/// Cuthill–McKee measured 20 % slower); an imported mesh can come in any order (a Gmsh mesh of
/// the DFG cylinder had a mean distance of 1 547 cells and ran 13 % faster at 94).
pub fn if_better(m: PolyMesh) -> Result<PolyMesh, MeshError> {
    if m.coupled().is_some() || m.n_internal_faces() == 0 {
        return Ok(m);
    }
    let order = rcm_order(&m);
    let mut new_of = vec![0usize; order.len()];
    for (new, &old) in order.iter().enumerate() {
        new_of[old] = new;
    }
    let (own, nb) = (m.owner(), m.neighbour());
    let after = nb.iter().zip(own).map(|(&b, &a)| new_of[a].abs_diff(new_of[b]) as f64).sum::<f64>() / nb.len() as f64;
    if after <= 0.5 * mean_neighbour_distance(&m) {
        renumbered_with(&m, &order)
    } else {
        Ok(m)
    }
}

/// The mean distance between the numbers of the two cells of an internal face: what
/// renumbering makes small.
pub fn mean_neighbour_distance(m: &PolyMesh) -> f64 {
    let (own, nb) = (m.owner(), m.neighbour());
    if nb.is_empty() {
        return 0.0;
    }
    nb.iter().zip(own).map(|(&b, &a)| (b - a) as f64).sum::<f64>() / nb.len() as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;
    use crate::PatchKind;

    fn shuffled(m: &PolyMesh) -> PolyMesh {
        // a fixed scramble of the cells
        let n = m.n_cells();
        let mut order: Vec<usize> = (0..n).collect();
        let mut s = 12345u64;
        for i in (1..n).rev() {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            order.swap(i, (s >> 33) as usize % (i + 1));
        }
        renumbered_with(m, &order).unwrap()
    }

    #[test]
    #[allow(clippy::needless_range_loop)]
    fn renumbering_keeps_the_geometry_and_brings_neighbours_close() {
        let m = BlockMesh::new([12, 9, 5], [0.0; 3], [1.0, 0.8, 0.4]).side(0, "in", PatchKind::Wall).build().unwrap();
        let s = shuffled(&m);
        let r = renumbered(&s).unwrap();
        for x in [&s, &r] {
            assert_eq!(x.n_cells(), m.n_cells());
            assert_eq!(x.n_internal_faces(), m.n_internal_faces());
            assert!((x.volume() - m.volume()).abs() < 1e-12);
            // every internal face points from its owner to its neighbour
            let (cc, fa) = (x.cell_centres(), x.face_areas());
            for f in 0..x.n_internal_faces() {
                let (a, b) = (x.owner()[f], x.neighbour()[f]);
                assert!(a < b);
                let d = [cc[b][0] - cc[a][0], cc[b][1] - cc[a][1], cc[b][2] - cc[a][2]];
                assert!(d[0] * fa[f][0] + d[1] * fa[f][1] + d[2] * fa[f][2] > 0.0);
                if f > 0 {
                    assert!((x.owner()[f - 1], x.neighbour()[f - 1]) < (a, b));
                }
            }
            // the same cell volumes, permuted
            let mut v0: Vec<u64> = m.cell_volumes().iter().map(|v| (v * 1e12).round() as u64).collect();
            let mut v1: Vec<u64> = x.cell_volumes().iter().map(|v| (v * 1e12).round() as u64).collect();
            v0.sort_unstable();
            v1.sort_unstable();
            assert_eq!(v0, v1);
            assert_eq!(x.patches(), m.patches());
        }
        // a scramble spreads neighbours over the whole mesh; the order brings them back to about
        // the width of a front (the block's own order: one x-y layer, 108 cells)
        let (ds, dr, dm) = (mean_neighbour_distance(&s), mean_neighbour_distance(&r), mean_neighbour_distance(&m));
        assert!(ds > 4.0 * dr && dr < 1.2 * dm, "scrambled {ds}, renumbered {dr}, block {dm}");
    }
}
