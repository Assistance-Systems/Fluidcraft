// SPDX-License-Identifier: AGPL-3.0-or-later
//! Geometry diagnostics, independent of aspect ratio and the historic bad-cell count.
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::PolyMesh;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shape {
    /// Maximum tilt of a face's triangle planes from its mean plane, 0..90.
    pub warpage_deg: f64,
    /// Fraction of projected width outside a face, excluding its own vertices.
    pub concavity: f64,
    /// Largest angle between an outward normal and the cell-to-face vector.
    pub non_ortho_deg: f64,
}

impl Shape {
    pub fn worst(self, other: Self) -> Self {
        Self {
            warpage_deg: self.warpage_deg.max(other.warpage_deg),
            concavity: self.concavity.max(other.concavity),
            non_ortho_deg: self.non_ortho_deg.max(other.non_ortho_deg),
        }
    }
}

/// For a valid mesh. A coupled neighbour lacks its own polygon in this frame,
/// so skip its remote vertices and use its local face plane for projections.
pub fn cell(m: &PolyMesh, c: usize) -> Shape {
    let mut q = Shape::default();
    let p = m.points();
    let remote = |f: usize| m.owner()[f] != c && m.coupled_face(f).is_some();
    for &f in m.cell_faces(c) {
        let fc = m.face_centre_seen_by(f, c);
        let n = if m.owner()[f] == c {
            m.face_areas()[f]
        } else {
            scale(
                m.coupled_face(f).map_or(m.face_areas()[f], |a| a.area),
                -1.0,
            )
        };
        let d = sub(fc, m.cell_centres()[c]);
        let angle = norm(cross(n, d)).atan2(dot(n, d)).to_degrees();
        q.non_ortho_deg = q.non_ortho_deg.max(angle);
        let face = m.face(f);
        if face.len() > 3 && !remote(f) {
            // Same fan as geom::polygon. A flat reflex corner isn't warpage.
            let sum = face.iter().fold([0.0; 3], |s, &i| add(s, p[i]));
            let mean = scale(sum, 1.0 / face.len() as f64);
            for (i, &a) in face.iter().enumerate() {
                let b = face[(i + 1) % face.len()];
                let t = cross(sub(p[a], mean), sub(p[b], mean));
                let tilt = norm(cross(n, t)).atan2(dot(n, t).abs());
                q.warpage_deg = q.warpage_deg.max(tilt.to_degrees());
            }
        }
        // A convex cell lies inside all outward half-spaces. Repeated
        // vertices don't affect extrema. The length of n cancels out.
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for &g in m.cell_faces(c) {
            if g == f || remote(g) {
                continue;
            }
            for &i in m.face(g) {
                if !face.contains(&i) {
                    let h = dot(n, sub(p[i], fc));
                    lo = lo.min(h);
                    hi = hi.max(h);
                }
            }
        }
        if hi > 0.0 {
            q.concavity = q.concavity.max(hi / (hi - lo));
        }
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    #[test]
    fn thin_straight_cells_on_both_sides_of_a_face() {
        let m = BlockMesh::new([1, 1, 2], [0.0; 3], [1.0, 1.0, 0.0002])
            .build()
            .unwrap();
        for c in 0..2 {
            let q = cell(&m, c);
            assert!(
                q.warpage_deg < 1e-8 && q.non_ortho_deg < 1e-8 && q.concavity < 1e-12,
                "{q:?}"
            );
        }
    }

    #[test]
    fn a_twisted_wall_tilts_the_fan() {
        let mut m = BlockMesh::new([1; 3], [0.0; 3], [1.0; 3]).build().unwrap();
        let mut p = m.points().to_vec();
        p.iter_mut().find(|v| **v == [1.0; 3]).unwrap()[2] = 0.5;
        m.set_points(p);
        let q = cell(&m, 0);
        assert!(q.warpage_deg > 10.0 && q.non_ortho_deg > 5.0, "{q:?}");
    }

    #[test]
    fn planar_facets_can_bound_a_concave_cell() {
        let mut m = BlockMesh::new([1; 3], [0.0; 3], [1.0; 3]).build().unwrap();
        let mut p = m.points().to_vec();
        for v in &mut p {
            if v[0] == 1.0 && v[1] == 1.0 {
                *v = [0.4, 0.4, v[2]];
            }
        }
        m.set_points(p);
        let q = cell(&m, 0);
        assert!(q.warpage_deg < 1e-8 && q.concavity > 0.1, "{q:?}");
    }
}
