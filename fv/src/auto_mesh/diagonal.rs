// SPDX-License-Identifier: AGPL-3.0-or-later
//! Additional adaptive retry for CAD panels coincident with leaf diagonals.
//! The octree verifies both sides of the CAD/mesh overlap. Keep those walls
//! exactly fixed through the snap checkpoint and partition them in-plane.
use super::{
    adaptive, mesh_error, trimmed, AutoMesh, MeshPlan, OctreeSpec, PolyMesh, Progress, TrimmedStage,
};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use fluidcraft_mesh::octree::generate_diagonal;
use std::collections::{BTreeMap, HashMap};

/// A cheap prefilter for planar solids. The actual dimension, position,
/// coverage and side checks happen on the refined lattice.
pub(super) fn eligible(spec: &OctreeSpec) -> bool {
    if spec.two_d {
        return false;
    }
    let mut diagonal = false;
    for &[a, b, c] in spec
        .surfaces
        .iter()
        .filter(|s| s.remove_inside)
        .flat_map(|s| &s.triangles)
    {
        let normal = cross(sub(b, a), sub(c, a));
        let tol = 1e-10 * norm(normal);
        match normal.iter().filter(|x| x.abs() > tol).count() {
            1 => {}
            2 => diagonal = true,
            _ => return false,
        }
    }
    diagonal
}

pub(super) fn retry(
    plan: &MeshPlan,
    spec: &OctreeSpec,
    progress: &Progress,
    observe: &mut impl FnMut(TrimmedStage, &PolyMesh),
    previous: usize,
) -> Result<AutoMesh, String> {
    let (out, cuts) = generate_diagonal(spec, progress).map_err(mesh_error)?;
    let mut trial = adaptive::Trial {
        feature_retry: true,
        exact_diagonal: true,
        ..Default::default()
    };
    let mut m = trimmed(plan, out, 0, &mut trial, progress, observe)?;
    m.adaptation = Some(adaptive::Adaptation {
        split_wall_cells: cuts,
        relaxation_passes: 0,
        attempts: previous + 1,
    });
    Ok(m)
}

pub(super) fn partition(
    plan: &MeshPlan,
    mesh: &PolyMesh,
    progress: &Progress,
) -> Result<PolyMesh, String> {
    if plan.prism_layers.value == 0 {
        return Ok(mesh.clone());
    }
    let walls: Vec<_> = plan
        .parts
        .iter()
        .enumerate()
        .filter(|(i, _)| plan.surfaces.get(*i).is_none_or(|s| s.layers))
        .map(|(_, (name, _))| name.as_str())
        .collect();
    strips(mesh, &walls, progress)
}

// Two thin columns of equal width L on a convex ridge with included
// angle alpha have limiting skew 0.5*cot(alpha/2) on their common side.
// Narrow one column so the centre line passes closer to the ridge.
// This is a trial width only. Every resulting face still has to pass
// the same 3D quality checks after the stack is grown.
const WIDTH_RATIO: f64 = 0.205;

type Edge = (usize, usize);

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

fn strips(mesh: &PolyMesh, walls: &[&str], progress: &Progress) -> Result<PolyMesh, String> {
    let mut adjacent = HashMap::new();
    let mut split = BTreeMap::new();
    let mut points = mesh.points().to_vec();
    let mut new_points = HashMap::<Edge, usize>::new();
    let areas = mesh.face_areas();
    for f in walls
        .iter()
        .filter_map(|w| mesh.patch(w))
        .flat_map(|p| p.faces())
    {
        if f.is_multiple_of(4096) {
            progress.check().map_err(mesh_error)?;
        }
        let face = mesh.face(f);
        if face.len() != 4 {
            continue;
        }
        for i in 0..4 {
            let (a, b) = (face[i], face[(i + 1) % 4]);
            let Some((g, j)) = adjacent.insert(edge(a, b), (f, i)) else {
                continue;
            };
            let (af, ag) = (norm(areas[f]), norm(areas[g]));
            // Wall area vectors point into the solid. A concave crease
            // needs room for opposing stacks, never this convex treatment.
            if dot(areas[f], areas[g]) >= -0.5 * af * ag
                || dot(
                    areas[f],
                    sub(mesh.face_centres()[g], mesh.face_centres()[f]),
                ) <= 0.0
            {
                continue;
            }
            let (target, k) = if af < ag || (af == ag && f < g) {
                (f, i)
            } else {
                (g, j)
            };
            let ratio = WIDTH_RATIO * af.max(ag) / af.min(ag);
            if !(0.0..0.5).contains(&ratio) {
                continue;
            }
            let q = mesh.face(target);
            let mut insert = |near: usize, far: usize| -> Result<usize, String> {
                let p = add(points[near], scale(sub(points[far], points[near]), ratio));
                let key = edge(near, far);
                if let Some(&id) = new_points.get(&key) {
                    if norm(sub(points[id], p)) > 1e-10 * norm(sub(points[near], points[far])) {
                        return Err("incompatible strip widths along ridge".into());
                    }
                    return Ok(id);
                }
                let id = points.len();
                points.push(p);
                new_points.insert(key, id);
                Ok(id)
            };
            let u = insert(q[k], q[(k + 3) % 4])?;
            let v = insert(q[(k + 1) % 4], q[(k + 2) % 4])?;
            if split.insert(target, (u, v)).is_some() {
                return Err("multiple acute ridges on one wall quad".into());
            }
        }
    }
    if split.is_empty() {
        return Ok(mesh.clone());
    }

    // Insert each split point in *all* incident faces (including the ends
    // and the internal faces). Each half keeps its owner and orientation.
    let mut faces = Vec::with_capacity(mesh.n_faces() + split.len());
    let mut owner = Vec::with_capacity(faces.capacity());
    let mut patches = mesh.patches().to_vec();
    let mut start = mesh.n_internal_faces();
    for p in &mut patches {
        p.len += split.range(p.faces()).count();
        p.start = start;
        start += p.len;
    }
    for (f, face) in mesh.faces().enumerate() {
        if f.is_multiple_of(4096) {
            progress.check().map_err(mesh_error)?;
        }
        let mut poly = Vec::with_capacity(face.len());
        for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
            poly.push(a);
            if let Some(&p) = new_points.get(&edge(a, b)) {
                poly.push(p);
            }
        }
        if let Some(&(u, v)) = split.get(&f) {
            let i = poly
                .iter()
                .position(|&p| p == u)
                .ok_or("missing strip edge")?;
            poly.rotate_left(i);
            let j = poly
                .iter()
                .position(|&p| p == v)
                .ok_or("missing opposite strip edge")?;
            let mut other = poly.split_off(j);
            poly.push(v);
            other.push(u);
            faces.push(other);
            owner.push(mesh.owner()[f]);
        }
        faces.push(poly);
        owner.push(mesh.owner()[f]);
    }
    PolyMesh::new(points, faces, owner, mesh.neighbour().to_vec(), patches).map_err(mesh_error)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::{octree::Surface, quality::audit};

    #[test]
    fn ridge_strips_are_conforming_and_conserve_the_solid() {
        let mut spec = OctreeSpec::new([-0.5; 3], [1.5, 1.0, 1.0], 0.125);
        assert!(!eligible(&spec));
        let base = [[0., 0., 0.], [1., 0., 0.], [0.5, 0.5, 0.]];
        let top = base.map(|[x, y, _]| [x, y, 0.5]);
        let mut triangles = vec![[base[0], base[2], base[1]], top];
        for i in 0..3 {
            let j = (i + 1) % 3;
            triangles.extend([[base[i], base[j], top[j]], [base[i], top[j], top[i]]]);
        }
        spec.surfaces.push(Surface {
            name: "ridge".into(),
            triangles,
            size: None,
            remove_inside: true,
        });
        assert!(eligible(&spec));
        let m = generate_diagonal(&spec, &Progress::NONE).unwrap().0.mesh;
        let s = strips(&m, &["ridge"], &Progress::NONE).unwrap();
        assert_eq!(s.n_points(), m.n_points() + 10);
        assert_eq!(s.n_cells(), m.n_cells());
        assert_eq!(s.n_internal_faces(), m.n_internal_faces());
        let wall = s.patch("ridge").unwrap();
        assert_eq!(wall.len, m.patch("ridge").unwrap().len + 8);
        let area: f64 = wall.faces().map(|f| norm(s.face_areas()[f])).sum();
        assert!((area - (1.0 + 0.5 * 2.0_f64.sqrt())).abs() < 1e-11);
        assert!(s
            .cell_volumes()
            .iter()
            .zip(m.cell_volumes())
            .all(|(a, b)| (a - b).abs() < 1e-12));
        assert!(audit::inspect(&s).valid());
        for c in 0..s.n_cells() {
            let mut uses = HashMap::new();
            for &f in s.cell_faces(c) {
                let points = s.face(f);
                for (&u, &v) in points.iter().zip(points.iter().cycle().skip(1)) {
                    *uses.entry(edge(u, v)).or_insert(0) += 1;
                }
            }
            assert!(uses.values().all(|&n| n == 2), "non-conforming cell {c}");
        }
    }
}
