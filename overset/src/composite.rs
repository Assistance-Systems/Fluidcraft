// SPDX-License-Identifier: AGPL-3.0-or-later
//! The union of all component meshes of an overset case.
//!
//! The solver sees one [`PolyMesh`]: the cells, faces and patches of every component, one after
//! the other. Components never share faces; they are coupled only through the fringe cells of
//! the [`Assembly`](crate::Assembly). Patch names are kept as they are, so boundary conditions
//! are set by name as usual; two components may share a patch name (e.g. `frontAndBack`) and
//! then share its condition.
//!
//! Each component is placed by a [`Rigid`] transform of its reference mesh. Moving a body only
//! moves its points; the search structures of the assembly stay in the reference frame.

use crate::transform::Rigid;
use fluidcraft_mesh::{MeshError, Patch, PolyMesh, V3};
use std::ops::Range;

/// One mesh of an overset case.
#[derive(Clone, Debug)]
pub struct Component {
    /// Name shown to the user (`Background`, `Cylinder`, `Lifeboat`, …).
    pub name: String,
    /// The mesh in its own reference frame.
    pub mesh: PolyMesh,
    /// Patches on the outer edge of the component, where it hands over to the mesh behind it.
    /// Empty for the background mesh.
    pub overset_patches: Vec<String>,
    /// Wall patches that enclose a solid body; the cells of lower-priority meshes inside them are
    /// cut out as holes.
    pub wall_patches: Vec<String>,
    /// Placement of the reference mesh in the case.
    pub placement: Rigid,
}

/// `mesh` with its patches renamed by `name` (a meshed zone's outer sides become its overset
/// boundary, e.g. `domain/x-` → `overset/x-`).
pub fn rename_patches(mesh: &PolyMesh, name: impl Fn(&str) -> String) -> Result<PolyMesh, MeshError> {
    let faces: Vec<Vec<usize>> = mesh.faces().map(|f| f.to_vec()).collect();
    let patches = mesh.patches().iter().map(|p| Patch { name: name(&p.name), ..p.clone() }).collect();
    PolyMesh::new(mesh.points().to_vec(), faces, mesh.owner().to_vec(), mesh.neighbour().to_vec(), patches)
}

impl Component {
    /// A background mesh: no overset boundary, nothing cut by it.
    pub fn background(name: &str, mesh: PolyMesh) -> Component {
        Component { name: name.into(), mesh, overset_patches: Vec::new(), wall_patches: Vec::new(), placement: Rigid::IDENTITY }
    }

    /// A body mesh with its overset boundary and its walls.
    pub fn body(name: &str, mesh: PolyMesh, overset: &[&str], walls: &[&str]) -> Component {
        Component {
            name: name.into(),
            mesh,
            overset_patches: overset.iter().map(|s| s.to_string()).collect(),
            wall_patches: walls.iter().map(|s| s.to_string()).collect(),
            placement: Rigid::IDENTITY,
        }
    }

    pub fn placed(mut self, r: Rigid) -> Component {
        self.placement = r;
        self
    }
}

/// Where a component's items sit in the composite mesh.
#[derive(Clone, Debug)]
pub struct Part {
    pub name: String,
    pub cells: Range<usize>,
    pub points: Range<usize>,
    /// Patch indices in the composite mesh.
    pub patches: Range<usize>,
}

/// All components merged into one mesh. Components are in priority order: a later component
/// cuts holes into earlier ones (background first, bodies after it).
#[derive(Clone, Debug)]
pub struct Composite {
    pub mesh: PolyMesh,
    pub components: Vec<Component>,
    pub parts: Vec<Part>,
}

impl Composite {
    pub fn new(components: Vec<Component>) -> Result<Composite, MeshError> {
        if components.is_empty() {
            return Err(MeshError::Topology("an overset case needs at least one mesh".into()));
        }
        for c in &components {
            for name in c.overset_patches.iter().chain(&c.wall_patches) {
                if c.mesh.patch(name).is_none() {
                    return Err(MeshError::Topology(format!("mesh {} has no patch {name}", c.name)));
                }
            }
        }
        let mut points = Vec::new();
        let mut parts = Vec::new();
        let (mut cell0, mut point0, mut patch0) = (0, 0, 0);
        for c in &components {
            let m = &c.mesh;
            points.extend(m.points().iter().map(|p| c.placement.apply(*p)));
            parts.push(Part { name: c.name.clone(), cells: cell0..cell0 + m.n_cells(), points: point0..point0 + m.n_points(), patches: patch0..patch0 + m.patches().len() });
            cell0 += m.n_cells();
            point0 += m.n_points();
            patch0 += m.patches().len();
        }
        let mut faces: Vec<Vec<usize>> = Vec::new();
        let mut owner = Vec::new();
        let mut neighbour = Vec::new();
        for (c, part) in components.iter().zip(&parts) {
            let m = &c.mesh;
            for f in 0..m.n_internal_faces() {
                faces.push(m.face(f).iter().map(|p| p + part.points.start).collect());
                owner.push(m.owner()[f] + part.cells.start);
                neighbour.push(m.neighbour()[f] + part.cells.start);
            }
        }
        let mut patches = Vec::new();
        for (c, part) in components.iter().zip(&parts) {
            let m = &c.mesh;
            for p in m.patches() {
                patches.push(Patch { name: p.name.clone(), kind: p.kind, start: faces.len(), len: p.len });
                for f in p.faces() {
                    faces.push(m.face(f).iter().map(|q| q + part.points.start).collect());
                    owner.push(m.owner()[f] + part.cells.start);
                }
            }
        }
        let mesh = PolyMesh::new(points, faces, owner, neighbour, patches)?;
        Ok(Composite { mesh, components, parts })
    }

    pub fn n_components(&self) -> usize {
        self.parts.len()
    }

    /// The component a composite cell belongs to.
    pub fn component_of(&self, cell: usize) -> usize {
        self.parts.iter().position(|p| p.cells.contains(&cell)).expect("cell out of range")
    }

    /// Move component `k` to a new placement (its reference mesh is kept).
    pub fn place(&mut self, k: usize, r: Rigid) {
        self.components[k].placement = r;
        let mut pts: Vec<V3> = self.mesh.points().to_vec();
        let range = self.parts[k].points.clone();
        for (dst, src) in pts[range].iter_mut().zip(self.components[k].mesh.points()) {
            *dst = r.apply(*src);
        }
        self.mesh.set_points(pts);
    }
}
