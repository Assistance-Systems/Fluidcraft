// SPDX-License-Identifier: AGPL-3.0-or-later
//! How post-processing reads a solver's results without knowing which solver it is. Scenes,
//! probes and exports draw through [`FieldSource`]; overset hole cells are masked out.

use crate::motion::Transform;
use fluidcraft_mesh::PolyMesh;
use serde::{Deserialize, Serialize};
use std::borrow::Cow;

/// What a cell is this time step.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[repr(u8)]
pub enum CellType {
    /// Solved normally.
    #[default]
    Active,
    /// Inside a solid (lattice solvers mark body cells this way). Not drawn.
    Solid,
    /// Cut out by an overlapping body mesh (overset). Not drawn, not solved.
    Hole,
    /// Takes its value from donor cells of another mesh (overset). Drawn.
    Fringe,
    /// Should be a fringe cell but no donor was found (overset); drawn and flagged, because
    /// its value is not trustworthy. Preflight reports these with their location.
    Orphan,
}

impl CellType {
    /// True for cells that hold a flow value worth drawing.
    pub fn drawn(self) -> bool {
        matches!(self, CellType::Active | CellType::Fringe | CellType::Orphan)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ZoneInfo {
    pub name: String,
    pub cells: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FieldInfo {
    /// Plain name, e.g. "Velocity", "Pressure", "Water fraction".
    pub name: String,
    /// SI unit, e.g. "m/s"; empty for fractions.
    pub unit: String,
    /// 1 for scalars, 3 for vectors (values interleaved x, y, z per cell).
    pub components: usize,
}

/// The cells of one zone, as the drawing code needs them. `transform` places the zone in the
/// global frame (moving bodies, whole-domain motion).
#[derive(Clone, Debug)]
pub enum MeshView<'a> {
    /// A uniform lattice; cell (i, j, k) is at index i + nx (j + ny k) with centre
    /// origin + spacing · (i + ½, j + ½, k + ½).
    Lattice {
        dims: [usize; 3],
        origin: [f64; 3],
        spacing: f64,
        transform: Transform,
    },
    Poly {
        mesh: &'a PolyMesh,
        transform: Transform,
    },
}

impl MeshView<'_> {
    pub fn cells(&self) -> usize {
        match self {
            MeshView::Lattice { dims, .. } => dims[0] * dims[1] * dims[2],
            MeshView::Poly { mesh, .. } => mesh.n_cells(),
        }
    }
}

pub trait FieldSource {
    fn zones(&self) -> Vec<ZoneInfo>;
    /// Fields available in `zone`.
    fn names(&self, zone: usize) -> Vec<FieldInfo>;
    /// Cell values of field `name` in `zone`, `components` values per cell.
    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>>;
    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]>;
    fn mesh_view(&self, zone: usize) -> MeshView<'_>;

    /// Fields defined on boundary faces of `zone` (wall y+, wall shear stress). Lattice
    /// solvers and solvers without them return none.
    fn boundary_names(&self, _zone: usize) -> Vec<FieldInfo> {
        vec![]
    }

    /// Values of boundary field `name`: `components` values per boundary face, in mesh face
    /// order starting at the first boundary face (face index minus the number of internal
    /// faces). Faces where the field is not defined (not on a wall) hold NaN.
    fn boundary_values(&self, _zone: usize, _name: &str) -> Option<Cow<'_, [f64]>> {
        None
    }
}

/// Smallest and largest value (vector fields: magnitude) over drawn cells, for colour scales.
pub fn field_range(src: &dyn FieldSource, zone: usize, name: &str) -> Option<(f64, f64)> {
    let info = src.names(zone).into_iter().find(|f| f.name == name)?;
    let v = src.cell_values(zone, name)?;
    let mask = src.cell_mask(zone);
    let n = info.components.max(1);
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (c, vals) in v.chunks_exact(n).enumerate() {
        if !mask.get(c).copied().unwrap_or_default().drawn() {
            continue;
        }
        let x = if n == 1 { vals[0] } else { vals.iter().map(|a| a * a).sum::<f64>().sqrt() };
        if x.is_finite() {
            lo = lo.min(x);
            hi = hi.max(x);
        }
    }
    (lo <= hi).then_some((lo, hi))
}
