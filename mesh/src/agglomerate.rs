//! Merge sliver cells into a neighbour.
//!
//! Snapping an octree to a curved body and growing prism layers into it leaves a few cells far
//! smaller than every cell around them (a cut corner of a hex, a prism over a pinched face).
//! Such a cell sets the time step of an explicit free-surface step and is where a run first
//! loses its balance. Cut-cell meshers merge them into a neighbour; this does the same: each
//! cell smaller than `fraction` of its largest neighbour joins the neighbour it shares the
//! largest face with, as one polyhedron (the faces between them go).

use crate::build::{build, PatchSpec};
use crate::geom::norm;
use crate::{MeshError, PolyMesh};
use std::collections::HashMap;

/// What merging did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MergeReport {
    /// Cells merged into a neighbour.
    pub merged: usize,
    /// Smallest cell volume before and after.
    pub min_volume_before: f64,
    pub min_volume_after: f64,
}

/// Merge every cell smaller than `fraction` of its largest face neighbour into the neighbour
/// it shares the largest face with. A cell takes part in one merge at most per call.
pub fn merge_small_cells(mesh: &PolyMesh, fraction: f64) -> Result<(PolyMesh, MergeReport), MeshError> {
    let (vol, own, nb, fa) = (mesh.cell_volumes(), mesh.owner(), mesh.neighbour(), mesh.face_areas());
    let (n, ni) = (mesh.n_cells(), mesh.n_internal_faces());
    let mut report = MergeReport {
        min_volume_before: vol.iter().copied().fold(f64::INFINITY, f64::min),
        ..Default::default()
    };
    let mut largest = vec![0.0f64; n];
    for f in 0..ni {
        largest[own[f]] = largest[own[f]].max(vol[nb[f]]);
        largest[nb[f]] = largest[nb[f]].max(vol[own[f]]);
    }
    let mut small: Vec<usize> = (0..n).filter(|&c| vol[c] < fraction * largest[c]).collect();
    small.sort_by(|a, b| vol[*a].total_cmp(&vol[*b]));
    // root[c]: the cell c is merged into (itself when not merged)
    let mut root: Vec<usize> = (0..n).collect();
    let mut taken = vec![false; n];
    for &c in &small {
        if taken[c] {
            continue;
        }
        let best = mesh
            .cell_faces(c)
            .iter()
            .filter(|&&f| f < ni)
            .map(|&f| (f, if own[f] == c { nb[f] } else { own[f] }))
            .filter(|&(_, o)| !taken[o])
            .max_by(|a, b| norm(fa[a.0]).total_cmp(&norm(fa[b.0])));
        if let Some((_, o)) = best {
            root[c] = o;
            taken[c] = true;
            taken[o] = true;
            report.merged += 1;
        }
    }
    if report.merged == 0 {
        report.min_volume_after = report.min_volume_before;
        return Ok((mesh.clone(), report));
    }
    // the new cells: each root with the faces of its members, less those between them
    let mut new_index = vec![usize::MAX; n];
    let mut k = 0;
    for c in 0..n {
        if root[c] == c {
            new_index[c] = k;
            k += 1;
        }
    }
    let mut cells: Vec<Vec<Vec<usize>>> = vec![Vec::new(); k];
    for c in 0..n {
        let r = new_index[root[c]];
        for &f in mesh.cell_faces(c) {
            if f < ni {
                let o = if own[f] == c { nb[f] } else { own[f] };
                if root[o] == root[c] {
                    continue;
                }
            }
            cells[r].push(mesh.face(f).to_vec());
        }
    }
    let mut old_patch: HashMap<Vec<usize>, usize> = HashMap::new();
    for (pi, p) in mesh.patches().iter().enumerate() {
        for f in p.faces() {
            let mut key = mesh.face(f).to_vec();
            key.sort_unstable();
            old_patch.insert(key, pi);
        }
    }
    let specs: Vec<PatchSpec> = mesh
        .patches()
        .iter()
        .map(|p| PatchSpec::new(p.name.clone(), p.kind))
        .collect();
    let m = build(mesh.points().to_vec(), &cells, &specs, |f, _| {
        let mut key = f.to_vec();
        key.sort_unstable();
        old_patch.get(&key).copied().unwrap_or(0)
    })?;
    report.min_volume_after = m.cell_volumes().iter().copied().fold(f64::INFINITY, f64::min);
    Ok((m, report))
}
