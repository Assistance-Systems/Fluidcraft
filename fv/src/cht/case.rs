// SPDX-License-Identifier: AGPL-3.0-or-later
//! The solids of a case ([`fluidcraft_case::solid`]) in a fluid run: the conduction meshes of
//! the parts' insides and the coupler ([`super::Cht`]) built from the case.
//!
//! A solid part is meshed from its own surface: the part's triangles (those the automated
//! fluid mesh is made around), or, when the fluid mesh came from elsewhere, the fluid mesh's
//! own faces on the part's surfaces ([`fluidcraft_mesh::solid::mesh_inside`]). Its cells are
//! about twice the fluid's faces on the part (conduction needs no boundary-layer cells), at least
//! four across the part's thinnest side and small enough for its fins and other thin places, unless
//! the solid gives its own size.
//!
//! Every surface of a part without a condition of its own is open: it exchanges heat with the
//! fluid where that wets it, with another solid part where they touch ([`super::contact`]), and
//! has the solid's condition for the outside where nothing touches it.

use super::{Cht, SolidBc, SolidRegion};
use crate::simple::Simple;
use crate::{FvMesh, V3};
use fluidcraft_case::setup::{Boundary, Setup, ThermalBc};
use fluidcraft_case::solid::{self as case_solid, SolidShape};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use fluidcraft_mesh::solid::{mesh_inside, size_text, CellSize};
use fluidcraft_mesh::PolyMesh;

/// Most cells of one solid's conduction mesh: the cell size grows beyond it.
pub const MAX_SOLID_CELLS: usize = 400_000;

/// Where the meshes of the solid parts come from.
#[derive(Clone, Debug, Default)]
pub enum SolidMeshes {
    /// Mesh each part's inside from the fluid mesh's faces on the part's surfaces.
    #[default]
    FromFluidMesh,
    /// Mesh each part's inside from these surfaces (patch name "<part>/<surface>", triangles
    /// in metres), as the automated fluid mesh was made from.
    Surfaces(Vec<(String, Vec<[V3; 3]>)>),
    /// The same for parts with the fluid inside them: these are the surfaces around the parts'
    /// own material ("<part>/<surface>"), and a pipe's wall gets cells across its thickness.
    Walls(Vec<(String, Vec<[V3; 3]>)>),
    /// Meshes ready made, by solid name; their patches are named after the part's surfaces.
    Ready(Vec<(String, PolyMesh)>),
}

/// The surfaces of `part` among `surfaces` (patch name "<part>/<surface>", triangles).
pub fn part_surfaces<'a>(
    surfaces: &'a [(String, Vec<[V3; 3]>)],
    part: &str,
) -> Vec<(&'a str, &'a [[V3; 3]])> {
    let prefix = format!("{part}/");
    surfaces
        .iter()
        .filter(|(n, t)| n.starts_with(&prefix) && !t.is_empty())
        .map(|(n, t)| (n.as_str(), t.as_slice()))
        .collect()
}

/// The faces of mesh `m` on the surfaces of `part` as triangles facing out of the part (a
/// fluid mesh's boundary faces face out of the fluid, into the part).
pub fn surfaces_from_mesh(m: &PolyMesh, part: &str) -> Vec<(String, Vec<[V3; 3]>)> {
    let prefix = format!("{part}/");
    let pts = m.points();
    let fc = m.face_centres();
    m.patches()
        .iter()
        .filter(|p| p.name.starts_with(&prefix) && p.len > 0)
        .map(|p| {
            let mut tris = vec![];
            for f in p.faces() {
                let face = m.face(f);
                for i in 0..face.len() {
                    tris.push([fc[f], pts[face[(i + 1) % face.len()]], pts[face[i]]]);
                }
            }
            (p.name.clone(), tris)
        })
        .collect()
}

/// Whether the faces of mesh `m` on the surfaces of `part` close up: every edge shared by
/// two of them (not so where the part touches the domain's boundary or leaves it).
pub fn closed_in_mesh(m: &PolyMesh, part: &str) -> bool {
    let prefix = format!("{part}/");
    let mut edges: std::collections::HashMap<(usize, usize), u32> = Default::default();
    for p in m.patches().iter().filter(|p| p.name.starts_with(&prefix)) {
        for f in p.faces() {
            let face = m.face(f);
            for i in 0..face.len() {
                let (a, b) = (face[i], face[(i + 1) % face.len()]);
                *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    !edges.is_empty() && edges.values().all(|&n| n == 2)
}

/// Typical size of the faces of mesh `m` on the surfaces of `part`, m: half of the area has faces no wider (√area). One by
/// one the faces would not do: where a part stands on a floor, the floor's prism layers end in a dozen thin ones on its foot
/// for each of the others.
pub fn face_size(m: &PolyMesh, part: &str) -> Option<f64> {
    let prefix = format!("{part}/");
    let sf = m.face_areas();
    let mut areas: Vec<f64> = m.patches().iter().filter(|p| p.name.starts_with(&prefix)).flat_map(|p| p.faces()).map(|f| norm(sf[f])).collect();
    areas.sort_by(f64::total_cmp);
    let half = 0.5 * areas.iter().sum::<f64>();
    let mut so_far = 0.0;
    let typical = areas.into_iter().find(|a| {
        so_far += a;
        so_far >= half
    })?;
    Some(typical.sqrt())
}

/// The automatic cell size of a solid bounded by `surfaces`: twice the fluid's faces on it
/// (`fluid_face`), at most a quarter of the thinnest side of its box, m. Where the solid is thinner
/// than that, its cells are made less across it ([`CellSize::AtMost`]).
pub fn auto_cell_size(surfaces: &[(&str, &[[V3; 3]])], fluid_face: Option<f64>) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in surfaces.iter().flat_map(|(_, t)| t.iter()).flatten() {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let thinnest = (0..3).map(|a| hi[a] - lo[a]).fold(f64::INFINITY, f64::min);
    let across = thinnest / 4.0;
    match fluid_face {
        Some(f) if f > 0.0 => across.min(2.0 * f),
        _ => across,
    }
}

/// Cells across the wall of a part the fluid is inside of.
const ACROSS_WALL: f64 = 3.0;

/// The mean thickness of the solid `surfaces` enclose, m: twice its volume over its area, which is
/// the distance between the two sides of a plate or a pipe's wall.
pub fn thickness(surfaces: &[(&str, &[[V3; 3]])]) -> f64 {
    let (mut volume, mut area) = (0.0, 0.0);
    for t in surfaces.iter().flat_map(|(_, t)| t.iter()) {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        volume += dot(t[0], n) / 6.0;
        area += 0.5 * norm(n);
    }
    2.0 * volume.abs() / area.max(1e-300)
}

/// Solid meshes with their solids' names.
pub type NamedMeshes = Vec<(String, PolyMesh)>;

/// Mesh the inside of every solid part of `setup` (thin walls need none) from `source`, next
/// to the fluid mesh `fluid`. Returns each solid's mesh by name, and notes for the run.
pub fn mesh_solids(
    setup: &Setup,
    source: SolidMeshes,
    fluid: &PolyMesh,
) -> Result<(NamedMeshes, Vec<String>), String> {
    let mut out = vec![];
    let mut notes = vec![];
    let (given, walls) = match source {
        SolidMeshes::Ready(m) => return Ok((m, notes)),
        SolidMeshes::Surfaces(s) => (s, false),
        SolidMeshes::Walls(s) => (s, true),
        SolidMeshes::FromFluidMesh => (vec![], false),
    };
    for s in setup.solids.iter() {
        let Some(part) = s.part_name() else { continue };
        let from_fluid;
        let mut list = part_surfaces(&given, part);
        if list.is_empty() {
            if !closed_in_mesh(fluid, part) {
                return Err(format!(
                    "solid {}: the surfaces of part {part} in the fluid mesh do not close up (does the part touch the domain's boundary?), so its inside cannot be meshed from them: use the automated mesh, which meshes it from the part itself",
                    s.name
                ));
            }
            from_fluid = surfaces_from_mesh(fluid, part);
            list = from_fluid
                .iter()
                .map(|(n, t)| (n.as_str(), t.as_slice()))
                .collect();
        }
        if list.is_empty() {
            return Err(format!(
                "solid {}: part {part} has no surface in the mesh to mesh its inside from",
                s.name
            ));
        }
        let size = s.cell_size.map_or_else(
            || {
                let size = auto_cell_size(&list, face_size(fluid, part));
                CellSize::AtMost(if walls { size.min(thickness(&list) / ACROSS_WALL) } else { size })
            },
            CellSize::Given,
        );
        let m = mesh_inside(&list, size, MAX_SOLID_CELLS).map_err(|e| format!("solid {}: {e}", s.name))?;
        notes.extend(m.warnings.iter().map(|w| format!("solid {}: {w}", s.name)));
        notes.push(format!("solid {}: conduction mesh of {} cells of {}", s.name, m.mesh.n_cells(), size_text(m.size)));
        out.push((s.name.clone(), m.mesh));
    }
    Ok((out, notes))
}

/// The solver's form of a case condition.
pub fn condition(bc: &case_solid::SolidBc) -> SolidBc {
    match *bc {
        case_solid::SolidBc::Temperature { value } => SolidBc::Temperature(value),
        case_solid::SolidBc::HeatFlux { value } => SolidBc::HeatFlux(value),
        case_solid::SolidBc::Convection {
            coefficient,
            ambient,
        } => SolidBc::Convection {
            h: coefficient,
            ambient,
        },
        case_solid::SolidBc::Adiabatic => SolidBc::Adiabatic,
    }
}

/// Give the fluid's walls that a solid shares with it (`boundaries`: mesh patch, case
/// boundary) a fixed temperature, the solid's starting one: the coupling sets it from then on.
/// `initial` is the physics' starting temperature, K.
pub fn fix_interface_walls(setup: &Setup, initial: f64, boundaries: &mut [(String, Boundary)]) {
    for s in setup.solids.iter() {
        let t0 = s.start_temperature(initial);
        for surface in s.interface_surfaces(setup) {
            for (_, b) in boundaries.iter_mut().filter(|(p, _)| *p == surface) {
                b.thermal = Some(ThermalBc::Temperature { value: t0 });
                // (nothing else sets it: no table, no function)
                b.tables.temperature = None;
                b.tables.temperature_profile = None;
                b.set_function("thermal.value", None);
            }
        }
    }
}

/// The coupler for the solids of `setup` on the fluid `flow`, whose temperature is scalar
/// `scalar` with ρ c_p `rho_cp` (J/(m³·K)) and starts at `initial` (K). `meshes` are the solid
/// parts' meshes by solid name ([`mesh_solids`]). The fluid's shared walls must already hold a
/// fixed temperature ([`fix_interface_walls`]). A `steady` run is refused when a solid makes heat
/// that has nowhere to go. Returns the coupler, started, and notes.
pub fn build(
    setup: &Setup,
    flow: &mut Simple,
    scalar: usize,
    rho_cp: f64,
    initial: f64,
    steady: bool,
    mut meshes: Vec<(String, PolyMesh)>,
) -> Result<(Cht, Vec<String>), String> {
    let mut cht = Cht::new(rho_cp, scalar);
    cht.fluid_inside = setup.regions.iter().any(|r| r.domain.is_inside());
    // what is said of each solid part if nothing but the fluid touches it
    let mut alone: Vec<Vec<String>> = vec![];
    for s in setup.solids.iter() {
        let p = s.properties.value;
        if let Some(e) = p.problem() {
            return Err(format!("solid {}: {e}", s.name));
        }
        let solid_rho_cp = p.density * p.specific_heat;
        let t0 = s.start_temperature(initial);
        match &s.shape {
            SolidShape::Part { .. } => {
                let i = meshes
                    .iter()
                    .position(|(n, _)| *n == s.name)
                    .ok_or_else(|| format!("solid {} has no conduction mesh", s.name))?;
                let (_, mesh) = meshes.swap_remove(i);
                let m = FvMesh::new(mesh);
                let source = s.heat_source.map_or(0.0, |h| h.per_volume(m.mesh.volume()));
                let mut bcs = vec![];
                let mut open = vec![];
                for patch in m.mesh.patches() {
                    // the front and back of a one-cell-thick mesh carry no heat
                    if patch.kind == fluidcraft_mesh::PatchKind::Empty {
                        continue;
                    }
                    match s.condition_of(&patch.name) {
                        Some(bc) => bcs.push((patch.name.clone(), condition(&bc))),
                        None => open.push(patch.name.clone()),
                    }
                }
                let (wet, dry): (Vec<String>, Vec<String>) = open
                    .iter()
                    .cloned()
                    .partition(|n| flow.m.mesh.patch(n).is_some());
                let mut region = SolidRegion::new(
                    &s.name,
                    m,
                    solid_rho_cp,
                    p.conductivity_xyz(),
                    source,
                    t0,
                    &bcs,
                )?;
                region.open(&open);
                region.outside = s.outside.as_ref().map_or(SolidBc::Adiabatic, condition);
                let unmatched = cht.add_solid(flow, region, &wet)?;
                let hidden = dry.iter().map(|n| format!("surface {n} is not in the fluid mesh, so no heat crosses it"));
                alone.push(hidden.chain(unmatched).map(|n| format!("solid {}: {n}", s.name)).collect());
            }
            SolidShape::ThinWall {
                surfaces,
                thickness,
                outside,
            } => {
                let sf = flow.m.mesh.face_areas();
                let area: f64 = surfaces
                    .iter()
                    .filter_map(|n| flow.m.mesh.patch(n))
                    .flat_map(|p| p.faces())
                    .map(|f| norm(sf[f]))
                    .sum();
                let source = s
                    .heat_source
                    .map_or(0.0, |h| h.per_volume(area * thickness));
                cht.add_thin_wall(
                    flow,
                    &s.name,
                    surfaces,
                    *thickness,
                    p.conductivity,
                    solid_rho_cp,
                    source,
                    condition(outside),
                    t0,
                )?;
            }
        }
    }
    let joint = |a: &str, b: &str| case_solid::joint(setup, a, b).map_or(0.0, |j| j.resistance());
    let found = cht.connect(flow, &joint)?;
    let mut notes: Vec<String> = alone.into_iter().zip(&found.anew).filter(|(_, anew)| !**anew).flat_map(|(said, _)| said).collect();
    notes.extend(found.notes);
    let touch = |c: &case_solid::SolidContact| cht.contacts.iter().any(|x| c.is_of(&cht.solids[x.solids[0]].name, &cht.solids[x.solids[1]].name));
    for c in setup.solid_contacts.iter().filter(|c| !touch(c)) {
        let [a, b] = &c.solids;
        notes.push(format!("solids {a} and {b} are given a contact, but they touch nowhere: they pass each other no heat"));
    }
    if steady {
        if let Some(why) = cht.trapped_heat() {
            return Err(why);
        }
    }
    cht.start(flow);
    Ok((cht, notes))
}
