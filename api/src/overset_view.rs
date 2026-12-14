// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset meshes in the Studio mesh scene: every cell coloured by what the assembly made of
//! it (solved, interpolated, cut out, no donor), so a user sees where the meshes hand over,
//! where the body mesh cuts the background and where a donor is missing. Boundary faces are
//! drawn by patch as for any polyhedral mesh.

use fluidcraft::meshview::{poly_kind, KindInfo, MeshDisplay, Polygons};
use fluidcraft_mesh::{PolyMesh, V3};
use fluidcraft_overset::{Assembly, CellKind, Composite};

/// An overset composite with the cell kinds of its assembly.
pub struct OversetView {
    mesh: PolyMesh,
    kinds: Vec<CellKind>,
    /// Mesh (component) of each cell.
    comp: Vec<usize>,
    names: Vec<String>,
    facts: Vec<(String, String)>,
}

const N_KINDS: usize = CellKind::ALL.len();

impl OversetView {
    pub fn new(composite: &Composite, assembly: &Assembly) -> OversetView {
        let mut comp = vec![0; composite.mesh.n_cells()];
        for (k, p) in composite.parts.iter().enumerate() {
            for c in p.cells.clone() {
                comp[c] = k;
            }
        }
        OversetView {
            mesh: composite.mesh.clone(),
            kinds: assembly.kinds.clone(),
            comp,
            names: composite.components.iter().map(|c| c.name.clone()).collect(),
            facts: assembly.describe(),
        }
    }

    fn kind_index(&self, cell: u32) -> u16 {
        CellKind::ALL.iter().position(|k| *k == self.kinds[cell as usize]).unwrap_or(0) as u16
    }
}

impl MeshDisplay for OversetView {
    fn bounds(&self) -> (V3, V3) {
        self.mesh.bounds()
    }

    fn kinds(&self) -> Vec<KindInfo> {
        let mut v: Vec<KindInfo> = CellKind::ALL.iter().map(|k| KindInfo { name: k.label().into(), color: k.color(), solid: *k == CellKind::Hole }).collect();
        v.extend(MeshDisplay::kinds(&self.mesh).into_iter().skip(poly_kind::N_SHAPES));
        v
    }

    fn counts(&self) -> Vec<usize> {
        let mut n = vec![0usize; N_KINDS + self.mesh.patches().len()];
        for c in 0..self.kinds.len() {
            n[self.kind_index(c as u32) as usize] += 1;
        }
        n
    }

    fn section(&self, axis: usize, pos: f64) -> Polygons {
        let mut s = self.mesh.section(axis, pos);
        for p in &mut s.polys {
            p.kind = self.kind_index(p.cell);
        }
        s
    }

    fn surface(&self) -> Polygons {
        let mut s = self.mesh.surface();
        for p in &mut s.polys {
            p.kind = p.kind - poly_kind::N_SHAPES as u16 + N_KINDS as u16;
        }
        s
    }

    fn describe(&self) -> Vec<(String, String)> {
        let mut v = vec![("Type".into(), format!("Overset meshes: {}", self.names.join(", ")))];
        v.extend(MeshDisplay::describe(&self.mesh).into_iter().skip(1));
        v.extend(self.facts.iter().cloned());
        v
    }

    fn cell_info(&self, cell: u32) -> String {
        let c = cell as usize;
        format!("{}; mesh \"{}\", {}", self.mesh.cell_info(cell), self.names[self.comp[c]], self.kinds[c].label().to_lowercase())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_overset::{shapes, Component, Settings};

    #[test]
    fn cells_are_coloured_by_what_the_assembly_made_of_them() {
        let bg = BlockMesh::new_2d(40, 40, [-2.0, -2.0], [2.0, 2.0], 0.1).build().unwrap();
        let ring = shapes::ring_2d(0.25, 1.0, 48, 12, 2.0, 0.1).unwrap();
        let c = Composite::new(vec![Component::background("Background", bg), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap();
        let a = Assembly::new(&c, Settings::default());
        let v = OversetView::new(&c, &a);
        let kinds = v.kinds();
        assert_eq!(kinds[0].name, "Solved");
        assert!(kinds[2].solid, "holes can be hidden");
        let n = v.counts();
        let total: usize = n[..N_KINDS].iter().sum();
        assert_eq!(total, c.mesh.n_cells());
        assert!(n[1] > 0 && n[2] > 0, "fringes and holes: {n:?}");
        // a section through the middle shows all three kinds, the surface only patches
        let s = v.section(2, 0.05);
        for k in 0..3u16 {
            assert!(s.polys.iter().any(|p| p.kind == k), "kind {k} missing in the section");
        }
        assert!(v.surface().polys.iter().all(|p| p.kind as usize >= N_KINDS && (p.kind as usize) < kinds.len()));
        let ring_cell = c.parts[1].cells.start as u32;
        assert!(v.cell_info(ring_cell).contains("mesh \"Cylinder\""), "{}", v.cell_info(ring_cell));
    }
}
