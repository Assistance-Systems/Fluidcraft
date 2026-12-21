// SPDX-License-Identifier: AGPL-3.0-or-later
//! Additional checks for generated and imported meshes. These do not change
//! the historic definition of Quality::n_bad_cells used by the mesher.
use super::{
    face_metrics, MAX_ASPECT_RATIO, MAX_NON_ORTHOGONALITY, MAX_SKEWNESS, MIN_VOLUME_CHANGE,
};
use crate::geom::{dot, norm, sub};
use crate::PolyMesh;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Jump {
    pub face: usize,
    pub small: usize,
    pub large: usize,
    pub ratio: f64,
}

/// Test in volume units, including equality. Invalid volumes are geometry faults.
pub(crate) fn jump(m: &PolyMesh, volumes: &[f64], f: usize) -> Option<Jump> {
    let (a, b) = (m.owner()[f], m.neighbour()[f]);
    let (small, large) = if volumes[a] <= volumes[b] {
        (a, b)
    } else {
        (b, a)
    };
    let (lo, hi) = (volumes[small], volumes[large]);
    (lo > 0.0 && hi.is_finite() && lo <= MIN_VOLUME_CHANGE * hi).then(|| Jump {
        face: f,
        small,
        large,
        ratio: lo / hi,
    })
}

/// Distinguish an unfit FV geometry from a valid mesh needing numerical care.
/// Face and cell indices always refer to this mesh, never to a previous stage.
#[derive(Debug, Default, PartialEq)]
pub struct Audit {
    pub invalid_cells: Vec<usize>,
    pub invalid_internal: Vec<usize>,
    pub invalid_boundary: Vec<usize>,
    pub severe_internal: usize,
    pub severe_boundary: usize,
    pub max_boundary_angle: f64,
    pub skew_faces: usize,
    pub stretched_cells: usize,
    /// All failing pairs, ordered by smaller cell then worst ratio, then face.
    pub jumps: Vec<Jump>,
}

impl Audit {
    /// Positive volumes, closed cells and forward face projections. This is
    /// not a general self-intersection test for arbitrary polygon soups.
    pub fn valid(&self) -> bool {
        self.invalid_cells.is_empty()
            && self.invalid_internal.is_empty()
            && self.invalid_boundary.is_empty()
    }

    /// One witness per flagged smaller cell, even if multiple faces fail.
    pub fn worst_jumps(&self) -> impl Iterator<Item = &Jump> {
        self.jumps
            .chunk_by(|a, b| a.small == b.small)
            .map(|group| &group[0])
    }
}

pub fn inspect(m: &PolyMesh) -> Audit {
    let mut a = Audit::default();
    for c in 0..m.n_cells() {
        let v = m.cell_volumes()[c];
        let mut sum = [0.0; 3];
        let mut total = 0.0;
        for &f in m.cell_faces(c) {
            let area = m.face_areas()[f];
            let sign = if m.owner()[f] == c { 1.0 } else { -1.0 };
            for k in 0..3 {
                sum[k] += sign * area[k];
            }
            total += norm(area);
        }
        if !v.is_finite()
            || v <= 0.0
            || !m.cell_centres()[c].iter().all(|x| x.is_finite())
            || !total.is_finite()
            || norm(sum) >= 1e-6 * total
        {
            a.invalid_cells.push(c);
        }
        if super::aspect_ratio(m, c) > MAX_ASPECT_RATIO {
            a.stretched_cells += 1;
        }
    }
    for f in 0..m.n_faces() {
        let internal = f < m.n_internal_faces();
        let end = if internal {
            m.neighbour_centre(f)
        } else {
            m.face_centres()[f]
        };
        let d = sub(end, m.cell_centres()[m.owner()[f]]);
        let s = m.face_areas()[f];
        let projected = dot(s, d);
        let denom = norm(d) * norm(s);
        let invalid = !projected.is_finite()
            || projected <= 0.0
            || !denom.is_finite()
            || denom <= 0.0
            || !m.face_centres()[f].iter().all(|x| x.is_finite());
        if internal {
            if invalid {
                a.invalid_internal.push(f);
            }
            let (angle, skew) = face_metrics(m, f);
            a.severe_internal += usize::from(angle > MAX_NON_ORTHOGONALITY);
            a.skew_faces += usize::from(skew > MAX_SKEWNESS);
            if let Some(pair) = jump(m, m.cell_volumes(), f) {
                a.jumps.push(pair);
            }
        } else {
            if invalid {
                a.invalid_boundary.push(f);
            }
            let angle = (projected / denom).clamp(-1.0, 1.0).acos().to_degrees();
            a.max_boundary_angle = a.max_boundary_angle.max(angle);
            a.severe_boundary += usize::from(angle > MAX_NON_ORTHOGONALITY);
        }
    }
    a.jumps.sort_unstable_by(|a, b| {
        a.small
            .cmp(&b.small)
            .then(a.ratio.total_cmp(&b.ratio))
            .then(a.face.cmp(&b.face))
    });
    a
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    #[test]
    fn equality_and_multiple_large_neighbours() {
        let m = BlockMesh::new([3, 1, 1], [0.0; 3], [3.0, 1.0, 1.0])
            .build()
            .unwrap();
        let mut a = Audit::default();
        for f in 0..2 {
            a.jumps.push(jump(&m, &[100.0, 1.0, 100.0], f).unwrap());
            assert!(jump(&m, &[99.0, 1.0, 99.0], f).is_none());
            assert!(jump(&m, &[100.0, 0.0, 100.0], f).is_none());
        }
        assert_eq!(a.worst_jumps().map(|j| j.small).collect::<Vec<_>>(), [1]);
    }

    #[test]
    fn boundary_projection_is_independent_of_internal_angles() {
        let mut m = BlockMesh::new([1; 3], [0.0; 3], [1.0; 3]).build().unwrap();
        assert!(inspect(&m).valid());
        let mut pts = m.points().to_vec();
        *pts.iter_mut().find(|p| **p == [1.0; 3]).unwrap() = [0.1; 3];
        m.set_points(pts);
        assert!(m.cell_volumes()[0] > 0.0);
        assert!(!inspect(&m).invalid_boundary.is_empty());
        assert!(inspect(&m).invalid_internal.is_empty());
    }

    #[test]
    fn imported_overlapping_quads_can_be_closed_but_face_backwards() {
        // Synthetic Gmsh 2.2 fixture. Both quadrilaterals have positive area.
        let input = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n6\n1 0 0 0\n2 1 0 0\n3 1 4 0\n4 -4 -8 0\n5 1 -4 0\n6 -4.2 8 0\n$EndNodes\n$Elements\n2\n11 3 0 1 2 3 4\n29 3 0 1 2 5 6\n$EndElements\n";
        let m = crate::gmsh::parse(input, 1.0).unwrap();
        let q = crate::quality::check(&m);
        assert!(q.ok() && q.max_non_orthogonality > 174.0, "{q:?}");
        assert_eq!(inspect(&m).invalid_internal, [0]);
    }
}
