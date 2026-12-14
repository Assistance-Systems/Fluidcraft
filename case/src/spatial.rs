// SPDX-License-Identifier: AGPL-3.0-or-later
//! Point location, shared by overset donor search, probes, field initialisation and the mesher.

/// A search structure over the cells of one mesh (and, for `inside`, a closed surface).
pub trait SpatialIndex {
    /// The cell containing point `p`, if any.
    fn locate(&self, p: [f64; 3]) -> Option<usize>;
    /// True if `p` lies inside the indexed region (domain or closed body surface).
    fn inside(&self, p: [f64; 3]) -> bool {
        self.locate(p).is_some()
    }
}

/// Point location in a polyhedral mesh (BVH + exact point-in-cell test).
impl SpatialIndex for fluidcraft_mesh::search::CellIndex {
    fn locate(&self, p: [f64; 3]) -> Option<usize> {
        fluidcraft_mesh::search::CellIndex::locate(self, p)
    }
}

/// Inside/outside a closed surface; a surface holds no cells, so `locate` is always `None`.
impl SpatialIndex for fluidcraft_mesh::search::SurfaceIndex {
    fn locate(&self, _p: [f64; 3]) -> Option<usize> {
        None
    }
    fn inside(&self, p: [f64; 3]) -> bool {
        fluidcraft_mesh::search::SurfaceIndex::inside(self, p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unit cube split into n³ cells: the simplest index, used to pin the contract.
    struct Grid(usize);

    impl SpatialIndex for Grid {
        fn locate(&self, p: [f64; 3]) -> Option<usize> {
            if p.iter().any(|&x| !(0.0..1.0).contains(&x)) {
                return None;
            }
            let n = self.0;
            let [i, j, k] = p.map(|x| (x * n as f64) as usize);
            Some(i + n * (j + n * k))
        }
    }

    #[test]
    fn locate() {
        let g = Grid(4);
        assert_eq!(g.locate([0.1, 0.1, 0.1]), Some(0));
        assert_eq!(g.locate([0.9, 0.1, 0.3]), Some(3 + 16));
        assert!(g.inside([0.5; 3]) && !g.inside([1.5, 0.0, 0.0]));
    }
}
