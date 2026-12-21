// SPDX-License-Identifier: AGPL-3.0-or-later
//! Diagnostics on the actual mesh, in patch and wall-face order.
use super::{dot, norm, protected, scale, sub, Columns, LayerReport, PolyMesh, TARGET};
use crate::quality::shape::{cell, Shape};

#[derive(Clone, Debug, PartialEq)]
pub struct Column {
    pub wall: usize,
    pub core: usize,
    pub area: f64,
    pub cells: Vec<usize>,
    pub first: f64,
    pub thickness: f64,
    pub last: f64,
    pub core_height: f64,
    pub ratio: f64,
    pub shape: Shape,
    /// No free vertices if the prism stack is held fixed.
    pub locked: bool,
    /// Lowest adjacent core volume ratio within 1, 2 and 3 face hops.
    pub rings: [f64; 3],
}

impl Column {
    pub fn weak(&self) -> bool {
        self.ratio < TARGET
    }
}

/// Minimum across all core-only paths, including lateral branches.
/// Keep separate buffers so the answer is independent of face numbering.
fn neighbourhood(m: &PolyMesh, layers: &[bool]) -> Vec<[f64; 3]> {
    let v = m.cell_volumes();
    let mut result = vec![[1.0_f64; 3]; m.n_cells()];
    for k in 0..3 {
        for f in 0..m.n_internal_faces() {
            let (a, b) = (m.owner()[f], m.neighbour()[f]);
            if layers[a] || layers[b] {
                continue;
            }
            let lo = if k == 0 {
                v[a].min(v[b]) / v[a].max(v[b])
            } else {
                result[a][k - 1].min(result[b][k - 1])
            };
            result[a][k] = result[a][k].min(lo);
            result[b][k] = result[b][k].min(lo);
        }
    }
    result
}

/// Every requested column or an explicit error. Incomplete coverage must
/// never make the fraction of weak walls look better.
pub fn examine(
    m: &PolyMesh,
    patches: &[String],
    r: &LayerReport,
) -> Result<Vec<Column>, &'static str> {
    let mut stacks = Vec::<(usize, Vec<usize>)>::new();
    let cols = Columns::visit(m, patches, r, |_, k, c, top| {
        if k == 0 {
            stacks.push((top, Vec::with_capacity(r.layers)));
        }
        stacks.last_mut().unwrap().1.push(c);
    })
    .ok_or("expected complete uncoupled prism columns")?;
    let fixed = protected(m, &cols.locked);
    let rings = neighbourhood(m, &cols.locked);
    let mut out = Vec::with_capacity(cols.caps.len());
    for (cap, (first_cap, cells)) in cols.caps.into_iter().zip(stacks) {
        let wall = cap.wall;
        let area = norm(m.face_areas()[wall]);
        let inward = scale(m.face_areas()[wall], -1.0 / area);
        let y = |f: usize| dot(inward, sub(m.face_centres()[f], m.face_centres()[wall]));
        let first = y(first_cap);
        let thickness = y(cap.face);
        if !(first.is_finite() && first > 0. && thickness.is_finite() && thickness > 0.) {
            return Err("invalid projected height in column profile");
        }
        let shape = cells
            .iter()
            .map(|&c| cell(m, c))
            .fold(Shape::default(), Shape::worst);
        out.push(Column {
            wall,
            area,
            cells,
            first,
            thickness,
            shape,
            core: cap.core,
            last: cap.last,
            core_height: cap.height(m.cell_centres()),
            ratio: cap.ratio(m.cell_centres()),
            locked: m.cell_face_points(cap.core).all(|p| fixed[p]),
            rings: rings[cap.core],
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;
    #[test]
    fn a_jump_two_rows_back_is_not_a_handoff_gain() {
        let mut m = BlockMesh::new([5, 1, 1], [0.; 3], [5., 1., 1.])
            .build()
            .unwrap();
        let mut p = m.points().to_vec();
        for v in &mut p {
            if v[0] == 4. {
                v[0] = 3.25;
            }
        }
        m.set_points(p);
        let r = LayerReport {
            layers: 1,
            prism_cells: 1,
            ..Default::default()
        };
        let old = m.points().to_vec();
        let a = examine(&m, &["xmin".into()], &r).unwrap();
        assert_eq!(a.len(), 1);
        assert!((a[0].first - 1.).abs() < 1e-12 && !a[0].weak());
        assert!((a[0].rings[0] - 1.).abs() < 1e-12);
        assert!((a[0].rings[1] - 0.25).abs() < 1e-12);
        assert!((a[0].rings[2] - 1. / 7.).abs() < 1e-12);
        assert!(examine(&m, &["xmin".into(), "xmax".into()], &r).is_err());
        assert_eq!(m.points(), old);
    }
}
