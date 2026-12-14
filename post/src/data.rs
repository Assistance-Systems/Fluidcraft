// SPDX-License-Identifier: AGPL-3.0-or-later
//! An owned snapshot of a solution: every zone's cells, cell mask and fields. It is taken from a
//! running solver through [`FieldSource`] (or read back from a run's history), so scenes can be
//! drawn on another thread while the solver goes on.
//!
//! Values are per cell. A scalar has one value per cell, a vector three (x, y, z), a tensor nine
//! (row-major: xx, xy, xz, yx, ..., zz), interleaved per cell.

use fluidcraft_case::field::{CellType, FieldSource, MeshView};
use fluidcraft_case::motion::Transform;
use fluidcraft_case::scene::{Component, FieldRef};
use fluidcraft_mesh::PolyMesh;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FieldKind {
    Scalar,
    Vector,
    Tensor,
}

impl FieldKind {
    pub fn components(self) -> usize {
        match self {
            FieldKind::Scalar => 1,
            FieldKind::Vector => 3,
            FieldKind::Tensor => 9,
        }
    }

    pub fn of_components(n: usize) -> Option<FieldKind> {
        match n {
            1 => Some(FieldKind::Scalar),
            3 => Some(FieldKind::Vector),
            9 => Some(FieldKind::Tensor),
            _ => None,
        }
    }

    /// The components a picker offers for a field of this kind.
    pub fn picker_components(self) -> &'static [Component] {
        match self {
            FieldKind::Scalar => &[Component::Magnitude],
            FieldKind::Vector => &Component::VECTOR,
            FieldKind::Tensor => &Component::TENSOR,
        }
    }
}

/// One field of a zone.
#[derive(Clone, Debug)]
pub struct Field {
    pub name: String,
    /// SI unit, e.g. "m/s"; empty for fractions and ratios.
    pub unit: String,
    pub kind: FieldKind,
    /// `kind.components()` values per cell, interleaved.
    pub values: Arc<Vec<f64>>,
}

impl Field {
    pub fn new(name: impl Into<String>, unit: impl Into<String>, kind: FieldKind, values: Vec<f64>) -> Field {
        Field { name: name.into(), unit: unit.into(), kind, values: Arc::new(values) }
    }

    /// The values of cell `c`.
    pub fn cell(&self, c: usize) -> &[f64] {
        let n = self.kind.components();
        &self.values[c * n..(c + 1) * n]
    }

    /// One number per cell for `component` (see [`component_of`]); None when the component does
    /// not fit the kind (a vector has no `xy`).
    pub fn scalar(&self, component: Component) -> Option<Vec<f64>> {
        let n = self.kind.components();
        if component_of(&self.values[..n.min(self.values.len())], self.kind, component).is_none() && !self.values.is_empty() {
            return None;
        }
        Some(self.values.chunks_exact(n).map(|v| component_of(v, self.kind, component).unwrap_or(f64::NAN)).collect())
    }
}

/// One number from the values of one cell: a scalar itself; a vector's length or one component;
/// a tensor's Frobenius norm, one component, trace or determinant.
pub fn component_of(v: &[f64], kind: FieldKind, c: Component) -> Option<f64> {
    match (kind, c) {
        (FieldKind::Scalar, Component::Magnitude) => Some(v[0]),
        (FieldKind::Scalar, _) => None,
        (FieldKind::Vector, Component::Magnitude) => Some((v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()),
        (FieldKind::Vector, c) => c.vector_index().map(|i| v[i]),
        (FieldKind::Tensor, Component::Magnitude) => Some(v.iter().map(|a| a * a).sum::<f64>().sqrt()),
        (FieldKind::Tensor, Component::Trace) => Some(v[0] + v[4] + v[8]),
        (FieldKind::Tensor, Component::Determinant) => Some(v[0] * (v[4] * v[8] - v[5] * v[7]) - v[1] * (v[3] * v[8] - v[5] * v[6]) + v[2] * (v[3] * v[7] - v[4] * v[6])),
        (FieldKind::Tensor, c) => c.tensor_index().map(|i| v[i]),
    }
}

/// The cells of a zone.
#[derive(Clone, Debug)]
pub enum ZoneMesh {
    /// A uniform lattice: cell (i, j, k) has index i + nx (j + ny k) and its centre at
    /// origin + spacing · (i + ½, j + ½, k + ½).
    Lattice { dims: [usize; 3], origin: [f64; 3], spacing: f64 },
    /// A polyhedral mesh. Shared, so snapshots of a mesh that does not change cost nothing.
    Poly(Arc<PolyMesh>),
}

impl ZoneMesh {
    pub fn n_cells(&self) -> usize {
        match self {
            ZoneMesh::Lattice { dims, .. } => dims[0] * dims[1] * dims[2],
            ZoneMesh::Poly(m) => m.n_cells(),
        }
    }

    /// Bounding box in the zone's own frame.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        match self {
            ZoneMesh::Lattice { dims, origin, spacing } => (*origin, [0, 1, 2].map(|a| origin[a] + spacing * dims[a] as f64)),
            ZoneMesh::Poly(m) => m.bounds(),
        }
    }

    pub fn cell_centre(&self, c: usize) -> [f64; 3] {
        match self {
            ZoneMesh::Lattice { dims, origin, spacing } => {
                let (i, j, k) = (c % dims[0], (c / dims[0]) % dims[1], c / (dims[0] * dims[1]));
                [origin[0] + spacing * (i as f64 + 0.5), origin[1] + spacing * (j as f64 + 0.5), origin[2] + spacing * (k as f64 + 0.5)]
            }
            ZoneMesh::Poly(m) => m.cell_centres()[c],
        }
    }
}

/// One zone of a solution: its cells, which of them hold flow, and its fields.
#[derive(Clone, Debug)]
pub struct Zone {
    pub name: String,
    pub mesh: ZoneMesh,
    /// Places the zone in the global frame (moving bodies, whole-domain motion).
    pub transform: Transform,
    /// What each cell is; only [`CellType::drawn`] cells are drawn.
    pub mask: Arc<Vec<CellType>>,
    pub fields: Vec<Field>,
}

impl Zone {
    pub fn field(&self, name: &str) -> Option<&Field> {
        self.fields.iter().find(|f| f.name == name)
    }

    pub fn n_cells(&self) -> usize {
        self.mesh.n_cells()
    }

    /// True when cell `c` holds a value worth drawing.
    pub fn drawn(&self, c: usize) -> bool {
        self.mask.get(c).copied().unwrap_or_default().drawn()
    }
}

/// Physical reference values for derived fields (pressure coefficient, y+, ...).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reference {
    /// kg/m³
    pub density: f64,
    /// m/s, usually the inlet speed.
    pub speed: f64,
    /// Pa, gauge pressure far away.
    pub pressure: f64,
    /// Kinematic viscosity, m²/s.
    pub viscosity: f64,
    /// m, the part's size across the flow.
    pub length: f64,
    /// m², frontal area.
    pub area: f64,
}

impl Default for Reference {
    fn default() -> Self {
        Reference { density: 1.2, speed: 1.0, pressure: 0.0, viscosity: 1.5e-5, length: 1.0, area: 1.0 }
    }
}

/// A new [`FieldSet::revision`]: every snapshot taken or read in this process gets a larger one,
/// so drawings cached on a revision never mix up two snapshots.
pub fn next_revision() -> u64 {
    static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(1);
    NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
}

/// A solution at one moment: all zones with their fields.
#[derive(Clone, Debug, Default)]
pub struct FieldSet {
    pub zones: Vec<Zone>,
    /// Physical time, s (steady runs: the iteration).
    pub time: f64,
    /// A steady run: `time` is the iteration, which a picture says instead of a time.
    pub steady: bool,
    pub step: u64,
    pub reference: Reference,
    /// Changes whenever the values change, so drawings can be cached on it.
    pub revision: u64,
    /// The run's Lagrangian particles at this moment (tracks, parcels in flight, fates), when
    /// the case has particles.
    pub particles: Option<Arc<fluidcraft_case::particles::ParticleResults>>,
}

impl FieldSet {
    /// Copy every zone and field a source has. Polyhedral meshes are copied once; pass the meshes
    /// of the previous snapshot in `meshes` (by zone) to share them when they have not moved.
    pub fn from_source(src: &dyn FieldSource, time: f64, step: u64, reference: Reference, meshes: &mut Vec<Option<Arc<PolyMesh>>>) -> FieldSet {
        let mut zones = vec![];
        for (z, info) in src.zones().into_iter().enumerate() {
            let (mesh, transform) = match src.mesh_view(z) {
                MeshView::Lattice { dims, origin, spacing, transform } => (ZoneMesh::Lattice { dims, origin, spacing }, transform),
                MeshView::Poly { mesh, transform } => {
                    if meshes.len() <= z {
                        meshes.resize(z + 1, None);
                    }
                    let same = meshes[z].as_ref().is_some_and(|m| m.n_cells() == mesh.n_cells() && m.n_points() == mesh.n_points() && m.points() == mesh.points());
                    if !same {
                        meshes[z] = Some(Arc::new(mesh.clone()));
                    }
                    (ZoneMesh::Poly(meshes[z].clone().unwrap()), transform)
                }
            };
            let fields = src
                .names(z)
                .into_iter()
                .filter_map(|f| {
                    let kind = FieldKind::of_components(f.components)?;
                    let v = src.cell_values(z, &f.name)?;
                    Some(Field::new(f.name, f.unit, kind, v.into_owned()))
                })
                .collect();
            zones.push(Zone { name: info.name, mesh, transform, mask: Arc::new(src.cell_mask(z).into_owned()), fields });
        }
        FieldSet { zones, time, steady: false, step, reference, revision: 0, particles: None }
    }

    /// Bounding box of all zones in the global frame.
    pub fn bounds(&self) -> Option<([f64; 3], [f64; 3])> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for z in &self.zones {
            let (a, b) = z.mesh.bounds();
            for corner in 0..8 {
                let p = [if corner & 1 == 0 { a[0] } else { b[0] }, if corner & 2 == 0 { a[1] } else { b[1] }, if corner & 4 == 0 { a[2] } else { b[2] }];
                let q = z.transform.apply(p);
                for k in 0..3 {
                    lo[k] = lo[k].min(q[k]);
                    hi[k] = hi[k].max(q[k]);
                }
            }
        }
        (lo[0] <= hi[0]).then_some((lo, hi))
    }

    /// Names, units and kinds of the solver's own fields (zone 0 first, then fields only other
    /// zones have).
    pub fn field_names(&self) -> Vec<(String, String, FieldKind)> {
        let mut v: Vec<(String, String, FieldKind)> = vec![];
        for z in &self.zones {
            for f in &z.fields {
                if !v.iter().any(|(n, _, _)| *n == f.name) {
                    v.push((f.name.clone(), f.unit.clone(), f.kind));
                }
            }
        }
        v
    }

    /// One number per cell of `zone` for a solver field. Derived fields and field functions go
    /// through `derived::evaluate`, which falls back to this.
    pub fn solver_scalar(&self, zone: usize, f: &FieldRef) -> Option<Vec<f64>> {
        self.zones.get(zone)?.field(&f.name)?.scalar(f.component)
    }

    /// Smallest and largest value of `f` over drawn cells of all zones (solver fields only).
    pub fn solver_range(&self, f: &FieldRef) -> Option<(f64, f64)> {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for (zi, z) in self.zones.iter().enumerate() {
            let Some(v) = self.solver_scalar(zi, f) else { continue };
            for (c, x) in v.iter().enumerate() {
                if z.drawn(c) && x.is_finite() {
                    lo = lo.min(*x);
                    hi = hi.max(*x);
                }
            }
        }
        (lo <= hi).then_some((lo, hi))
    }
}

/// Values of fields per cell, whatever they come from: the solver, a derived field or a field function.
pub trait Values {
    /// One number per cell of `zone` (NaN where undefined).
    fn scalar(&self, zone: usize, f: &FieldRef) -> Result<Vec<f64>, String>;
    /// One vector per cell of `zone`.
    fn vector(&self, zone: usize, name: &str) -> Result<Vec<[f64; 3]>, String>;
    /// Unit of a field ("" when unknown).
    fn unit(&self, name: &str) -> String;
    /// Smallest and largest value over drawn cells of all zones.
    fn range(&self, f: &FieldRef) -> Option<(f64, f64)>;
}

/// The solver's own fields only; `derived::Evaluator` adds derived fields and field functions.
impl Values for FieldSet {
    fn scalar(&self, zone: usize, f: &FieldRef) -> Result<Vec<f64>, String> {
        let z = self.zones.get(zone).ok_or_else(|| format!("there is no zone {zone}"))?;
        let field = z.field(&f.name).ok_or_else(|| format!("no field \"{}\" in {}", f.name, z.name))?;
        field.scalar(f.component).ok_or_else(|| format!("\"{}\" has no component \"{}\"", f.name, f.component.suffix().unwrap_or("magnitude")))
    }

    fn vector(&self, zone: usize, name: &str) -> Result<Vec<[f64; 3]>, String> {
        let z = self.zones.get(zone).ok_or_else(|| format!("there is no zone {zone}"))?;
        let field = z.field(name).ok_or_else(|| format!("no field \"{name}\" in {}", z.name))?;
        if field.kind != FieldKind::Vector {
            return Err(format!("\"{name}\" is not a vector field"));
        }
        Ok(field.values.as_chunks::<3>().0.to_vec())
    }

    fn unit(&self, name: &str) -> String {
        self.zones.iter().find_map(|z| z.field(name)).map(|f| f.unit.clone()).unwrap_or_default()
    }

    fn range(&self, f: &FieldRef) -> Option<(f64, f64)> {
        self.solver_range(f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 2×2×1 lattice with a uniform velocity and a linear pressure.
    pub(crate) fn tiny() -> FieldSet {
        let mesh = ZoneMesh::Lattice { dims: [2, 2, 1], origin: [0.0; 3], spacing: 0.5 };
        let vel = Field::new("Velocity", "m/s", FieldKind::Vector, [3.0, 4.0, 0.0].repeat(4));
        let p = Field::new("Pressure", "Pa", FieldKind::Scalar, vec![0.0, 1.0, 2.0, 3.0]);
        let mut mask = vec![CellType::Active; 4];
        mask[3] = CellType::Solid;
        let z = Zone { name: "Tunnel".into(), mesh, transform: Transform::default(), mask: Arc::new(mask), fields: vec![vel, p] };
        FieldSet { zones: vec![z], ..Default::default() }
    }

    #[test]
    fn solver_values() {
        let s = tiny();
        assert_eq!(Values::scalar(&s, 0, &FieldRef::new("Velocity")).unwrap(), vec![5.0; 4]);
        assert_eq!(Values::vector(&s, 0, "Velocity").unwrap()[2], [3.0, 4.0, 0.0]);
        assert!(Values::vector(&s, 0, "Pressure").is_err());
        assert!(Values::scalar(&s, 0, &FieldRef::new("Presure")).unwrap_err().contains("Presure"));
        assert_eq!(s.unit("Pressure"), "Pa");
        // the solid cell (3.0) is not drawn
        assert_eq!(Values::range(&s, &FieldRef::new("Pressure")), Some((0.0, 2.0)));
    }

    #[test]
    fn components_and_ranges_of_solver_fields() {
        let s = tiny();
        assert_eq!(s.solver_scalar(0, &FieldRef::new("Velocity")).unwrap(), vec![5.0; 4]);
        assert_eq!(s.solver_scalar(0, &FieldRef::component("Velocity", Component::Y)).unwrap()[0], 4.0);
        assert!(s.solver_scalar(0, &FieldRef::component("Velocity", Component::Xy)).is_none());
        // the solid cell (3.0) is not drawn, so not in the range
        assert_eq!(s.solver_range(&FieldRef::new("Pressure")), Some((0.0, 2.0)));
        assert_eq!(s.bounds(), Some(([0.0; 3], [1.0, 1.0, 0.5])));
        assert_eq!(s.zones[0].mesh.cell_centre(3), [0.75, 0.75, 0.25]);
    }

    #[test]
    fn tensor_invariants() {
        let t = [1.0, 2.0, 3.0, 0.0, 1.0, 4.0, 5.0, 6.0, 0.0];
        assert_eq!(component_of(&t, FieldKind::Tensor, Component::Trace), Some(2.0));
        assert_eq!(component_of(&t, FieldKind::Tensor, Component::Determinant), Some(1.0));
        assert_eq!(component_of(&t, FieldKind::Tensor, Component::Yz), Some(4.0));
    }
}
