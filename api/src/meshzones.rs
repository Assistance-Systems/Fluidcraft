// SPDX-License-Identifier: AGPL-3.0-or-later
//! The refinement zones of an automated mesh as objects of their own (STAR-CCM+'s volumetric
//! controls, Fluent's bodies of influence): `mesh.zone.add`, `mesh.zone.set` and
//! `mesh.zone.delete` add, change and delete one, so each change is undone, journaled and open to
//! agents. Studio shows them under the mesh in a "Refinement zones" folder (node
//! `meshes/<mesh>/zones/<zone>`). Nothing changes when the result cannot make a mesh.

use crate::automesh::{automated_case, length};
use crate::commands::{cmd, ApiError, CommandSpec, Output};
use crate::session::Session;
use fluidcraft::case::{Case, MeshKind, MeshZone, PolySource, ZoneShape};
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{json, Value};

fn bad(m: impl Into<String>) -> ApiError {
    ApiError { code: "bad_params", message: m.into() }
}

pub fn commands() -> Vec<CommandSpec> {
    vec![
        cmd(
            "mesh.zone.add",
            false,
            "Add a refinement zone to an automated mesh (the solver's mesh when `mesh` is left out): a sphere, box or cylinder, in metres, whose cells are the base size halved until they are at most `size`, for finer cells where the flow needs them (a nose, a gap, a jet, a propeller). Leave the shape out for a ball at the parts' centre with a radius of a fifth of their length, or give only its kind (\"sphere\", \"box\", \"cylinder\") for one there; leave the size out for the mesh's surface cell size. Returns the zone with the cell size it gets and about how many cells it makes, all of the mesh's zones and what to know about them.",
            zone_add,
        ),
        cmd(
            "mesh.zone.set",
            false,
            "Change a refinement zone of an automated mesh: rename it, give it a new shape (replaced as a whole; or only a kind, \"sphere\", \"box\" or \"cylinder\", to switch in the same place, as large as the new shape allows) or a new cell size inside (\"8 mm\", or metres). Nothing changes when the result cannot make a mesh.",
            zone_set,
        ),
        cmd("mesh.zone.delete", false, "Delete a refinement zone of an automated mesh: its cells grow to the sizes the rest of the mesh asks for again.", zone_delete),
    ]
}

/// A zone's shape as `mesh.zone.add` and `mesh.zone.set` take it.
#[derive(Deserialize, JsonSchema, Clone, Debug)]
#[serde(untagged)]
pub enum ShapeArg {
    /// The shape in full, in metres: {"type": "sphere", "centre": [x, y, z], "radius": r},
    /// {"type": "box", "min": [x, y, z], "max": [x, y, z]}, {"type": "turned_box", "centre":
    /// [x, y, z], "size": [length, width, height], "turn": degrees from X towards Y} or
    /// {"type": "cylinder", "centre": [x, y, z], "axis": [x, y, z], "radius": r, "length": l}
    /// (half the length on each side of the centre).
    Shape(ZoneShape),
    /// Only its kind.
    Kind(ShapeKind),
}

/// The kind of a zone's shape.
#[derive(Deserialize, JsonSchema, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ShapeKind {
    Sphere,
    Box,
    Cylinder,
    /// A box turned about the vertical.
    TurnedBox,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ZoneAdd {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// Its name; leave it out for "Zone 1", "Zone 2", …
    #[serde(default)]
    pub name: Option<String>,
    /// Its shape, in metres, or only its kind for one at the parts' centre; leave it out for a
    /// ball there.
    #[serde(default)]
    pub shape: Option<ShapeArg>,
    /// Cell size inside: metres or a length with its unit ("8 mm"); leave it out for the mesh's
    /// surface cell size.
    #[serde(default)]
    pub size: Option<Value>,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ZoneSet {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// The refinement zone to change.
    pub name: String,
    /// A new name for it.
    #[serde(default)]
    pub rename: Option<String>,
    /// Its new shape in full (metres), or only a kind to switch to in the same place.
    #[serde(default)]
    pub shape: Option<ShapeArg>,
    /// Cell size inside: metres or a length with its unit ("8 mm").
    #[serde(default)]
    pub size: Option<Value>,
}

#[derive(Deserialize, JsonSchema, Default)]
#[serde(deny_unknown_fields)]
pub struct ZonePick {
    /// The automated mesh; leave it out for the mesh the solver uses.
    #[serde(default)]
    pub mesh: Option<String>,
    /// The refinement zone.
    pub name: String,
}

/// The refinement zones of automated mesh `name`, to change them; or why it has none: it is
/// another kind of mesh, or a lifeboat drop's, which its region's sea mesh plan sizes.
pub fn zones_of<'a>(case: &'a mut Case, name: &str) -> Result<&'a mut Vec<MeshZone>, String> {
    let m = case.meshes.by_name(name).ok_or_else(|| format!("there is no mesh \"{name}\""))?;
    if !matches!(m.kind, MeshKind::Polyhedral { source: PolySource::Automated { .. } }) {
        return Err(format!("mesh \"{name}\" is a {}: only an automated mesh has refinement zones", m.kind.describe()));
    }
    automated_case(case, Some(name))?;
    match case.meshes.find(name).and_then(|i| case.meshes.get_mut(i)).map(|m| &mut m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } }) => Ok(zones),
        _ => Err(format!("there is no mesh \"{name}\"")),
    }
}

/// `shape` as a shape of `kind` in the same place, as large as the new shape allows: a ball
/// round a box's or a cylinder's middle as wide as its widest side, the box round a ball or a
/// cylinder (a turned box starts along X), a cylinder along X as long and as wide as the old shape
/// (Studio's shape buttons do the same).
pub fn reshape(shape: &ZoneShape, kind: ShapeKind) -> ZoneShape {
    let (lo, hi) = shape.bounds();
    let centre = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
    let half = (0..3).map(|a| 0.5 * (hi[a] - lo[a])).fold(0.0, f64::max);
    match (kind, shape) {
        (ShapeKind::Sphere, ZoneShape::Sphere { .. })
        | (ShapeKind::Box, ZoneShape::Box { .. })
        | (ShapeKind::Cylinder, ZoneShape::Cylinder { .. })
        | (ShapeKind::TurnedBox, ZoneShape::TurnedBox { .. }) => shape.clone(),
        (ShapeKind::Sphere, _) => ZoneShape::Sphere { centre, radius: half },
        (ShapeKind::Box, _) => ZoneShape::Box { min: lo, max: hi },
        (ShapeKind::Cylinder, _) => ZoneShape::Cylinder { centre, axis: [1.0, 0.0, 0.0], radius: half, length: half },
        (ShapeKind::TurnedBox, _) => ZoneShape::TurnedBox { centre, size: [0, 1, 2].map(|a| hi[a] - lo[a]), turn: 0.0 },
    }
}

/// Where a new zone goes and its cells' size: the parts' centre, a radius of a fifth of their length
/// (as wide as the passages, when the fluid is inside them), with the mesh's surface cell size; none
/// before the mesh can be planned.
fn new_zone_place(case: &Case, mesh: &str) -> Result<([f64; 3], f64, f64), String> {
    let p = automated_case(case, Some(mesh)).and_then(|c| crate::fv::automated_plan(&c))?;
    let (lo, hi) = p.part_bounds();
    let radius = if p.inside.is_some() { 0.5 } else { 0.2 } * p.body_length;
    Ok(([0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a])), radius, p.surface_size.value))
}

/// A cell size inside a zone, m.
fn zone_size(v: &Value) -> Result<f64, ApiError> {
    crate::values::mesh_length(v, false).map(|l| l.metres(0.0)).map_err(|e| bad(format!("size: {e}")))
}

/// The index of zone `name` in `list`, or why there is none.
fn zone_index(list: &[MeshZone], mesh: &str, name: &str) -> Result<usize, String> {
    list.iter().position(|z| z.name == name).ok_or_else(|| {
        let names: Vec<&str> = list.iter().map(|z| z.name.as_str()).collect();
        let has = if names.is_empty() { "it has none".to_string() } else { format!("it has: {}", names.join(", ")) };
        format!("mesh \"{mesh}\" has no refinement zone \"{name}\" ({has})")
    })
}

/// Change the refinement zones of automated mesh `mesh` with `f`, which names the zone to answer
/// with (none after a delete). Nothing changes when the result cannot make a mesh.
fn edit_zones(s: &mut Session, mesh: &str, f: impl FnOnce(&mut Vec<MeshZone>) -> Result<Option<String>, String>) -> Result<Output, ApiError> {
    let zones = zones_of(&mut s.case, mesh).map_err(bad)?;
    let mut next = zones.clone();
    let name = f(&mut next).map_err(bad)?;
    if let Some(e) = next.iter().find_map(MeshZone::problem) {
        return Err(bad(e));
    }
    if next.iter().any(|z| z.name.trim().is_empty()) {
        return Err(bad("a refinement zone needs a name"));
    }
    *zones = next;
    Ok(zone_result(&s.case, mesh, name.as_deref()).into())
}

fn mesh_arg(s: &Session, mesh: Option<&str>) -> Result<String, ApiError> {
    let name = mesh.map_or_else(|| s.case.solver.mesh.clone(), str::to_string);
    if s.case.meshes.by_name(&name).is_none() {
        return Err(bad(format!("there is no mesh \"{name}\"")));
    }
    Ok(name)
}

fn zone_add(s: &mut Session, p: ZoneAdd) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    let size = p.size.as_ref().map(zone_size).transpose()?;
    // only an automated mesh has zones; then the parts' centre and surface cells, when the zone
    // needs them
    zones_of(&mut s.case, &mesh).map_err(bad)?;
    let place = match (&p.shape, size) {
        (Some(ShapeArg::Shape(_)), Some(_)) => None,
        _ => Some(new_zone_place(&s.case, &mesh).map_err(|e| bad(format!("give the zone's shape and size: the mesh cannot be planned yet ({e})")))?),
    };
    edit_zones(s, &mesh, |list| {
        let name = match p.name.as_deref().map(str::trim) {
            Some(n) => n.to_string(),
            None => (1..).map(|i| format!("Zone {i}")).find(|n| list.iter().all(|z| &z.name != n)).expect("a free name"),
        };
        if list.iter().any(|z| z.name == name) {
            return Err(format!("mesh \"{mesh}\" already has a refinement zone \"{name}\""));
        }
        let (centre, radius, surface) = place.unwrap_or(([0.0; 3], 0.0, 0.0));
        let ball = ZoneShape::Sphere { centre, radius };
        let shape = match p.shape {
            Some(ShapeArg::Shape(s)) => s,
            Some(ShapeArg::Kind(k)) => reshape(&ball, k),
            None => ball,
        };
        list.push(MeshZone { name: name.clone(), shape, size: size.unwrap_or(surface) });
        Ok(Some(name))
    })
}

fn zone_set(s: &mut Session, p: ZoneSet) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    let size = p.size.as_ref().map(zone_size).transpose()?;
    edit_zones(s, &mesh, |list| {
        let i = zone_index(list, &mesh, &p.name)?;
        let name = p.rename.as_deref().map_or(p.name.clone(), |n| n.trim().to_string());
        if name != p.name && list.iter().any(|z| z.name == name) {
            return Err(format!("mesh \"{mesh}\" already has a refinement zone \"{name}\""));
        }
        let z = &mut list[i];
        z.name = name.clone();
        match p.shape {
            Some(ShapeArg::Shape(s)) => z.shape = s,
            Some(ShapeArg::Kind(k)) => z.shape = reshape(&z.shape, k),
            None => {}
        }
        if let Some(v) = size {
            z.size = v;
        }
        Ok(Some(name))
    })
}

fn zone_delete(s: &mut Session, p: ZonePick) -> Result<Output, ApiError> {
    let mesh = mesh_arg(s, p.mesh.as_deref())?;
    edit_zones(s, &mesh, |list| {
        list.remove(zone_index(list, &mesh, &p.name)?);
        Ok(None)
    })
}

/// What the `mesh.zone.*` commands answer: zone `name` as it is now (none after a delete), all
/// of the mesh's zones with the cell size each gets and about how many cells it makes, and what
/// to know about them. Before the mesh can be planned (no part yet), the zones as you made them.
pub fn zone_result(case: &Case, mesh: &str, name: Option<&str>) -> Value {
    let node = match name {
        Some(n) => format!("meshes/{mesh}/zones/{n}"),
        None => format!("meshes/{mesh}"),
    };
    let mut r = json!({"mesh": mesh, "node": node});
    match automated_case(case, Some(mesh)).and_then(|c| crate::fv::automated_plan(&c)) {
        Ok(p) => {
            r["zones"] = crate::automesh::zones_json(&p);
            let named: Vec<String> = p.zones.iter().map(|z| format!("zone \"{}\"", z.name)).collect();
            r["warnings"] = json!(p.warnings().into_iter().filter(|w| named.iter().any(|n| w.starts_with(n.as_str()))).collect::<Vec<_>>());
            if let Some(z) = name.and_then(|n| p.zones.iter().find(|z| z.name == n)) {
                r["text"] = json!(format!("{}: cells of {} inside", z.name, length(z.cell_size(p.base_size.value))));
            }
        }
        Err(e) => {
            let zones = match case.meshes.by_name(mesh).map(|m| &m.kind) {
                Some(MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } }) => json!(zones),
                _ => json!([]),
            };
            r["zones"] = zones;
            r["note"] = json!(format!("the cell size each zone gets shows once the mesh can be planned: {e}"));
        }
    }
    if let Some(n) = name {
        r["zone"] = r["zones"].as_array().and_then(|l| l.iter().find(|z| z["name"] == n)).cloned().unwrap_or(Value::Null);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_shape_switches_kind_in_the_same_place() {
        let ball = ZoneShape::Sphere { centre: [1.0, 2.0, 3.0], radius: 0.5 };
        assert_eq!(reshape(&ball, ShapeKind::Sphere), ball);
        assert_eq!(reshape(&ball, ShapeKind::Box), ZoneShape::Box { min: [0.5, 1.5, 2.5], max: [1.5, 2.5, 3.5] });
        assert_eq!(reshape(&ball, ShapeKind::Cylinder), ZoneShape::Cylinder { centre: [1.0, 2.0, 3.0], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.5 });
        let slab = ZoneShape::Box { min: [0.0; 3], max: [4.0, 1.0, 2.0] };
        assert_eq!(reshape(&slab, ShapeKind::Sphere), ZoneShape::Sphere { centre: [2.0, 0.5, 1.0], radius: 2.0 });
        // a turned box starts along X, and back again it is the box round it
        let hedge = ZoneShape::TurnedBox { centre: [2.0, 0.5, 1.0], size: [4.0, 1.0, 2.0], turn: 0.0 };
        assert_eq!(reshape(&slab, ShapeKind::TurnedBox), hedge);
        let ZoneShape::TurnedBox { centre, size, .. } = hedge else { unreachable!() };
        let slant = ZoneShape::TurnedBox { centre, size, turn: 90.0 };
        assert_eq!(reshape(&slant, ShapeKind::TurnedBox), slant);
        assert_eq!(reshape(&slant, ShapeKind::Box), ZoneShape::Box { min: [1.5, -1.5, 0.0], max: [2.5, 2.5, 2.0] });
        // the words a shape is given by
        let k: ShapeArg = serde_json::from_value(json!("cylinder")).unwrap();
        assert!(matches!(k, ShapeArg::Kind(ShapeKind::Cylinder)));
        let k: ShapeArg = serde_json::from_value(json!("turned_box")).unwrap();
        assert!(matches!(k, ShapeArg::Kind(ShapeKind::TurnedBox)));
        let s: ShapeArg = serde_json::from_value(json!({"type": "sphere", "centre": [0.0, 0.0, 0.0], "radius": 1.0})).unwrap();
        assert!(matches!(s, ShapeArg::Shape(ZoneShape::Sphere { .. })));
    }
}
