// SPDX-License-Identifier: AGPL-3.0-or-later
//! Import a volume mesh (`mesh.import`, Studio's Import mesh): a Gmsh or OpenFOAM mesh with the
//! unit its coordinates are in (STAR-CCM+'s Scale Mesh, Fluent's "Mesh Was Created In") and the
//! thickness a 2D mesh is extruded to. Its extents are checked against the part and the flow,
//! so a mesh read in the wrong unit shows at once: "the domain is 3200 m long: is the unit mm?".
//! Each of its surfaces gets a boundary named after it, its type guessed from its name, unless
//! a boundary takes it already.

use crate::automesh::length;
use crate::mesh::PartBox;
use fluidcraft::case::{Case, MeshKind, MeshSurface, PolySource};
use fluidcraft::parts::LengthUnit;
use fluidcraft_case::setup::Boundary;
use fluidcraft_case::units::In;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::path::Path;

/// What a mesh file holds, in its own units.
#[derive(Clone, Debug, PartialEq)]
pub struct Preview {
    pub cells: usize,
    pub faces: usize,
    pub points: usize,
    /// The box around its points, in the file's units.
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// A 2D mesh: extruded one cell thick along Z, with empty front and back faces.
    pub two_d: bool,
    /// Its surfaces: name, type ("wall", "patch", …) and faces.
    pub patches: Vec<(String, String, usize)>,
}

impl Preview {
    /// Read mesh file `path` to see what it holds.
    pub fn read(path: &Path) -> Result<Preview, String> {
        // a 2D mesh made 1 file unit thick: its Z is the thickness, which is set apart
        let m = fluidcraft::model::poly_mesh(&PolySource::File { path: path.to_path_buf(), unit: LengthUnit::M, thickness_2d: Some(1.0), surfaces: vec![] }, None, None)?;
        Ok(Preview::of(&m, is_2d(path, &m)))
    }

    /// What mesh `m` holds; `two_d` when it was made from a 2D file.
    pub fn of(m: &PolyMesh, two_d: bool) -> Preview {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in m.points() {
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
        if m.points().is_empty() {
            (lo, hi) = ([0.0; 3], [0.0; 3]);
        }
        let patches = m.patches().iter().map(|p| (p.name.clone(), p.kind.foam_name().to_string(), p.len)).collect();
        Preview { cells: m.n_cells(), faces: m.n_faces(), points: m.n_points(), lo, hi, two_d, patches }
    }

    /// The longest side of the mesh in the file's units; of a 2D mesh, along X or Y.
    pub fn longest(&self) -> f64 {
        let size = [0, 1, 2].map(|a| (self.hi[a] - self.lo[a]).max(0.0));
        if self.two_d {
            size[0].max(size[1])
        } else {
            size.into_iter().fold(0.0, f64::max)
        }
    }

    /// The corners of the mesh in metres, read in `unit`; a 2D mesh is `thickness` (m) thick.
    pub fn bounds(&self, unit: LengthUnit, thickness: f64) -> ([f64; 3], [f64; 3]) {
        let s = unit.metres();
        let (mut lo, mut hi) = (self.lo.map(|v| v * s), self.hi.map(|v| v * s));
        if self.two_d {
            (lo[2], hi[2]) = (0.0, thickness);
        }
        (lo, hi)
    }
}

/// The longest side of the part, m.
fn part_length(part_box: Option<PartBox>) -> Option<f64> {
    part_box.map(|(lo, hi)| (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max)).filter(|p| *p > 0.0)
}

/// A unit other than `unit` that gives a domain whose longest side is `raw` file units a
/// usual size: a few to a few hundred part lengths, or without a part a room to a city.
/// Millimetres first, as CAD programs write them, then metres.
pub fn better_unit(part_box: Option<PartBox>, raw: f64, unit: LengthUnit) -> Option<LengthUnit> {
    let part = part_length(part_box);
    let fits = |l: f64| match part {
        Some(p) => (2.0..=200.0).contains(&(l / p)),
        None => (0.01..=1000.0).contains(&l),
    };
    [LengthUnit::Mm, LengthUnit::M, LengthUnit::Cm, LengthUnit::In, LengthUnit::Ft].into_iter().find(|&u| u != unit && fits(raw * u.metres()))
}

/// Whether mesh `m` read from `path` came from a 2D Gmsh file (made one cell thick).
pub fn is_2d(path: &Path, m: &PolyMesh) -> bool {
    path.extension().is_some_and(|e| e.eq_ignore_ascii_case("msh")) && m.patches().iter().any(|p| p.kind == PatchKind::Empty && p.name == "frontAndBack")
}

/// The surfaces of mesh `m`, as an imported mesh keeps them.
/// `unit` is the one the mesh was read in: the reach of each along X is kept in file units.
pub fn surfaces_of(m: &PolyMesh, unit: LengthUnit) -> Vec<MeshSurface> {
    m.patches()
        .iter()
        .map(|p| {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for f in p.faces() {
                for &i in m.face(f) {
                    let x = m.points()[i][0];
                    lo = lo.min(x);
                    hi = hi.max(x);
                }
            }
            let x_extent = (lo <= hi).then(|| [lo / unit.metres(), hi / unit.metres()]);
            MeshSurface { name: p.name.clone(), kind: p.kind.foam_name().to_string(), faces: p.len, x_extent }
        })
        .collect()
}

/// Keep `surfaces` with imported mesh `name`, so boundaries may list them and the case check
/// sees one no boundary takes.
pub fn keep_surfaces(case: &mut Case, name: &str, surfaces: Vec<MeshSurface>) {
    if let Some(MeshKind::Polyhedral { source: PolySource::File { surfaces: s, .. } }) = case.meshes.find(name).and_then(|i| case.meshes.get_mut(i)).map(|m| &mut m.kind) {
        *s = surfaces;
    }
    case.note_meshes();
}

/// Give each of `surfaces` that nothing takes in a run of the first region a boundary of its
/// own, named after it, its type guessed from its name ([`Boundary::for_mesh_surface`]). A
/// surface a boundary takes already (named after it or listing it) keeps that boundary; the
/// empty front and back of a 2D mesh, and a surface a periodic pair or a mesh interface joins,
/// need none. One row per surface: `surface`, its `faces`, the `boundary` that takes it (null
/// when none does) with its `type`, and whether it was `added` now.
pub fn map_surfaces(case: &mut Case, surfaces: &[MeshSurface]) -> Vec<Value> {
    let speed = case.tunnel.speed;
    let Some(r) = case.setup.regions.0.first_mut() else {
        return surfaces.iter().map(|s| json!({"surface": s.name, "faces": s.faces, "boundary": null, "type": s.kind, "added": false})).collect();
    };
    let mut rows = vec![];
    for s in surfaces {
        let mut row = json!({"surface": s.name, "faces": s.faces, "boundary": null, "type": s.kind, "added": false});
        if s.kind == "empty" {
            row["note"] = json!("the front and back of a 2D mesh need no boundary: the flow is not solved along Z");
        } else if r.joins(&s.name) {
            row["note"] = json!("joined by a periodic pair or a mesh interface");
        } else if let Some(b) = r.boundary_for(&s.name) {
            (row["boundary"], row["type"]) = (json!(b.name), json!(b.kind.type_of().id()));
        } else {
            let i = r.boundaries.add(Boundary::for_mesh_surface(&s.name, &s.kind, speed));
            let b = &r.boundaries.0[i];
            (row["boundary"], row["type"], row["added"]) = (json!(b.name), json!(b.kind.type_of().id()), json!(true));
        }
        rows.push(row);
    }
    rows
}

/// What looks wrong about a mesh whose longest side is `raw` file units read in `unit`, next to
/// the part (`part_box`, m) and the flow: a domain far longer than the part or shorter than it,
/// a domain kilometres long or under a millimetre without a part, or one whose Reynolds number
/// no flow has. Each says which unit would make it fit, when one does.
pub fn size_warnings(case: &Case, part_box: Option<PartBox>, raw: f64, unit: LengthUnit) -> Vec<String> {
    let l = raw * unit.metres();
    if !(l > 0.0 && l.is_finite()) {
        return vec!["the mesh has no size: its points all lie in one place".into()];
    }
    let part = part_length(part_box);
    let other = better_unit(part_box, raw, unit);
    let ask = |what: String| match other {
        Some(u) => format!("{what}: is the unit {}? (the domain would be {} long)", u.label(), length(raw * u.metres())),
        None => format!("{what}: check the mesh unit"),
    };
    let mut v = vec![];
    match part {
        Some(p) if l > 1000.0 * p => v.push(ask(format!("the domain is {} long, {:.0} times the part", length(l), l / p))),
        Some(p) if l < p => v.push(ask(format!("the domain is {} long, shorter than the part ({})", length(l), length(p)))),
        None if !(1e-3..=1000.0).contains(&l) => v.push(ask(format!("the domain is {} long", length(l)))),
        _ => {}
    }
    let (speed, nu) = (case.tunnel.speed, case.tunnel.nu);
    if v.is_empty() && speed > 0.0 && nu > 0.0 && speed * l / nu > 1e10 {
        v.push(ask(format!(
            "the domain is {} long: at {speed} its Reynolds number would be {:.1e}, more than a ship or an aircraft has",
            length(l),
            speed * l / nu,
            speed = In(speed, "m/s")
        )));
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_mesh_in_the_wrong_unit_is_caught() {
        let c = Case::default();
        let part = Some(([0.0; 3], [4.6, 1.8, 1.4]));
        // 36 m around a 4.6 m car, but read as metres from a file in mm
        let w = size_warnings(&c, part, 36000.0, LengthUnit::M);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].starts_with("the domain is 36000 m long, 7826 times the part: is the unit mm?"), "{w:?}");
        assert!(size_warnings(&c, part, 36000.0, LengthUnit::Mm).is_empty());
        // without a part: kilometres, or under a millimetre
        let w = size_warnings(&c, None, 3200.0, LengthUnit::M);
        assert!(w[0].starts_with("the domain is 3200 m long: is the unit mm? (the domain would be 3.200 m long)"), "{w:?}");
        assert!(size_warnings(&c, None, 3.2, LengthUnit::M).is_empty());
        let w = size_warnings(&c, None, 0.5, LengthUnit::Mm);
        assert!(w[0].contains("is the unit"), "{w:?}");
        // shorter than the part
        let w = size_warnings(&c, part, 3.6, LengthUnit::M);
        assert!(w[0].contains("shorter than the part (4.600 m)"), "{w:?}");
    }
}
