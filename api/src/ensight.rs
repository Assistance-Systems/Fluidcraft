// SPDX-License-Identifier: AGPL-3.0-or-later
//! EnSight Gold export of flow fields, for EnSight and the programs that read its case files.
//!
//! Written from the public EnSight Gold file format description, in its **C Binary** form
//! (little-endian, 32-bit integers and floats, 80-byte text records padded with NUL):
//!
//! - `<name>.case`: the case file (FORMAT, GEOMETRY, VARIABLE, and TIME for several states);
//! - `<name>.geo` (or `<name>.NNNN.geo` when the mesh moves between the states): one part per
//!   zone. A polyhedral zone is an `nfaced` element block (every cell as its faces, each seen
//!   from outside the cell, so any cell shape works as in the VTK export); a lattice zone is a
//!   structured `block`. Node and element ids are off (implicit, from 1);
//! - `<name>.<variable>` (or `<name>.<variable>.NNNN`): one file per variable, `scalar per
//!   element` or `vector per element`, the value of each cell. A tensor goes as nine scalars
//!   (`<name> xx` ...), and a zone with cells that are not all solved also gets "Cell type".
//!
//! The states are the time steps of a time set. The case file lists `time values` and the
//! file numbers (0, 1, ...; `****` in the names stands for the four digits).

use crate::fields::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use serde::Serialize;
use std::path::{Path, PathBuf};

/// What an export wrote.
#[derive(Debug, Serialize)]
pub struct Written {
    /// The case file: the file to open in EnSight.
    pub case_file: PathBuf,
    /// Every file written, by name (in the folder of the case file).
    pub files: Vec<String>,
    /// The variables, by name as the case file lists them.
    pub variables: Vec<String>,
    /// The parts (one per mesh zone).
    pub parts: Vec<String>,
    /// Number of states (time steps) written.
    pub states: usize,
    /// The solver time step and the time (s) of each state.
    pub steps: Vec<u64>,
    pub times_s: Vec<f64>,
}

struct Out(Vec<u8>);

impl Out {
    fn text(&mut self, s: &str) {
        let mut b = s.as_bytes().to_vec();
        b.truncate(79);
        b.resize(80, 0);
        self.0.extend(b);
    }
    fn int(&mut self, v: usize) {
        self.0.extend((v as i32).to_le_bytes());
    }
    fn float(&mut self, v: f64) {
        self.0.extend((v as f32).to_le_bytes());
    }
}

/// A name safe in a file name and in a case file's lines (no spaces).
fn safe(name: &str) -> String {
    name.chars().map(|c| if c.is_alphanumeric() || c == '-' { c } else { '_' }).collect()
}

fn placed(z: &Zone) -> Vec<[f64; 3]> {
    match &z.mesh {
        ZoneMesh::Poly(m) if z.transform == Transform::default() => m.points().to_vec(),
        ZoneMesh::Poly(m) => m.points().iter().map(|p| z.transform.apply(*p)).collect(),
        ZoneMesh::Lattice { dims, origin, spacing } => {
            let [nx, ny, nz] = *dims;
            let mut v = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
            for k in 0..=nz {
                for j in 0..=ny {
                    for i in 0..=nx {
                        v.push([origin[0] + spacing * i as f64, origin[1] + spacing * j as f64, origin[2] + spacing * k as f64]);
                    }
                }
            }
            v
        }
    }
}

/// The geometry file of `set`: every zone with cells as a part (numbered from 1 in the order of
/// the zones that have cells).
fn geometry(set: &FieldSet, title: &str) -> Vec<u8> {
    let mut o = Out(vec![]);
    o.text("C Binary");
    o.text(&format!("FluidCraft flow field: {title}"));
    o.text(&format!("step {}, time {} s", set.step, set.time));
    o.text("node id off");
    o.text("element id off");
    for (n, z) in set.zones.iter().filter(|z| z.n_cells() > 0).enumerate() {
        o.text("part");
        o.int(n + 1);
        o.text(&z.name);
        match &z.mesh {
            ZoneMesh::Lattice { dims, .. } => {
                let pts = placed(z);
                o.text("block");
                for d in dims {
                    o.int(d + 1);
                }
                for a in 0..3 {
                    pts.iter().for_each(|p| o.float(p[a]));
                }
            }
            ZoneMesh::Poly(m) => {
                let pts = placed(z);
                o.text("coordinates");
                o.int(pts.len());
                for a in 0..3 {
                    pts.iter().for_each(|p| o.float(p[a]));
                }
                let nc = m.n_cells();
                o.text("nfaced");
                o.int(nc);
                for c in 0..nc {
                    o.int(m.cell_faces(c).len());
                }
                for c in 0..nc {
                    m.cell_faces(c).iter().for_each(|&f| o.int(m.face(f).len()));
                }
                for c in 0..nc {
                    for &f in m.cell_faces(c) {
                        let p = m.face(f);
                        // every face points out of the cell: the owner's own order, the neighbour's reversed
                        if m.owner()[f] == c {
                            p.iter().for_each(|&i| o.int(i + 1));
                        } else {
                            p.iter().rev().for_each(|&i| o.int(i + 1));
                        }
                    }
                }
            }
        }
    }
    o.0
}

/// One variable on one zone: its name and one component list (1 for a scalar, 3 for a vector).
struct Var {
    name: String,
    vector: bool,
}

/// The variables a zone gives: `(name, components)` with a component's values per cell.
fn zone_vars(z: &Zone, wanted: &dyn Fn(&str) -> bool) -> Vec<(Var, Vec<Vec<f64>>)> {
    let n = z.n_cells();
    let mut v = vec![];
    for f in &z.fields {
        if !wanted(&f.name) || f.values.len() != n * f.kind.components() {
            continue;
        }
        v.extend(split(f));
    }
    if wanted("Cell type") && z.mask.iter().any(|t| *t != CellType::Active) {
        v.push((Var { name: "Cell type".into(), vector: false }, vec![(0..n).map(|c| z.mask.get(c).copied().unwrap_or_default() as u8 as f64).collect()]));
    }
    v
}

fn split(f: &Field) -> Vec<(Var, Vec<Vec<f64>>)> {
    let comp = |k: usize, m: usize| -> Vec<f64> { f.values.iter().skip(k).step_by(m).copied().collect() };
    match f.kind {
        FieldKind::Scalar => vec![(Var { name: f.name.clone(), vector: false }, vec![f.values.to_vec()])],
        FieldKind::Vector => vec![(Var { name: f.name.clone(), vector: true }, (0..3).map(|k| comp(k, 3)).collect())],
        FieldKind::Tensor => ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"].iter().enumerate().map(|(k, c)| (Var { name: format!("{} {c}", f.name), vector: false }, vec![comp(k, 9)])).collect(),
    }
}

fn same_geometry(a: &FieldSet, b: &FieldSet) -> bool {
    let (za, zb): (Vec<&Zone>, Vec<&Zone>) = (a.zones.iter().filter(|z| z.n_cells() > 0).collect(), b.zones.iter().filter(|z| z.n_cells() > 0).collect());
    za.len() == zb.len()
        && za.iter().zip(&zb).all(|(x, y)| {
            x.name == y.name
                && match (&x.mesh, &y.mesh) {
                    (ZoneMesh::Poly(p), ZoneMesh::Poly(q)) => (std::sync::Arc::ptr_eq(p, q) && x.transform == y.transform) || (p.n_cells() == q.n_cells() && placed(x) == placed(y)),
                    (ZoneMesh::Lattice { .. }, ZoneMesh::Lattice { .. }) => x.mesh.n_cells() == y.mesh.n_cells() && placed(x) == placed(y),
                    _ => false,
                }
        })
}

/// Write `sets` (one per state, in time order) as an EnSight Gold case at `path` (its extension
/// becomes `.case`). `fields`: only these fields by name (any case); all when None. One set
/// gives a case without a time set; several give a time set with their times.
pub fn write(sets: &[&FieldSet], path: &Path, fields: Option<&[String]>) -> Result<Written, String> {
    let first = sets.first().ok_or("there are no fields to write: no state was given")?;
    if !first.zones.iter().any(|z| z.n_cells() > 0) {
        return Err("there are no fields to write: the solver has no zones yet".into());
    }
    let case_file = path.with_extension("case");
    let dir = case_file.parent().filter(|p| !p.as_os_str().is_empty()).map_or_else(|| PathBuf::from("."), Path::to_path_buf);
    let stem = case_file.file_stem().map(|s| safe(&s.to_string_lossy())).filter(|s| !s.is_empty()).unwrap_or_else(|| "flow".into());
    let wanted = |n: &str| fields.is_none_or(|f| f.iter().any(|w| w.eq_ignore_ascii_case(n) || n.split(' ').next().is_some_and(|b| w.eq_ignore_ascii_case(b))));
    if let Some(f) = fields {
        let have: Vec<String> = first.zones.iter().flat_map(|z| z.fields.iter().map(|x| x.name.clone())).collect();
        if let Some(bad) = f.iter().find(|w| !have.iter().any(|h| h.eq_ignore_ascii_case(w)) && !w.eq_ignore_ascii_case("Cell type")) {
            return Err(format!("there is no field \"{bad}\": the fields are {}", have.join(", ")));
        }
    }
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let transient = sets.len() > 1;
    let moving = sets.iter().skip(1).any(|s| !same_geometry(first, s));
    let num = |i: usize| if transient { format!(".{i:04}") } else { String::new() };
    let pat = if transient { ".****" } else { "" };
    let mut files: Vec<String> = vec![];
    let mut put = |name: String, bytes: Vec<u8>| -> Result<(), String> {
        std::fs::write(dir.join(&name), bytes).map_err(|e| format!("{}: {e}", dir.join(&name).display()))?;
        files.push(name);
        Ok(())
    };
    let title = case_file.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    // variables in order of first appearance: (name, vector)
    let mut vars: Vec<(String, bool)> = vec![];
    for (i, set) in sets.iter().enumerate() {
        if i == 0 || moving {
            put(format!("{stem}{}.geo", if moving { num(i) } else { String::new() }), geometry(set, &title))?;
        }
        let per_zone: Vec<Vec<(Var, Vec<Vec<f64>>)>> = set.zones.iter().filter(|z| z.n_cells() > 0).map(|z| zone_vars(z, &wanted)).collect();
        let mut names: Vec<(String, bool)> = vec![];
        for v in per_zone.iter().flatten() {
            if !names.iter().any(|n| n.0 == v.0.name) {
                names.push((v.0.name.clone(), v.0.vector));
            }
        }
        for (name, vector) in names {
            if !vars.iter().any(|v| v.0 == name) {
                vars.push((name.clone(), vector));
            }
            let mut o = Out(vec![]);
            o.text(&format!("{name} (step {})", set.step));
            for (n, zv) in per_zone.iter().enumerate() {
                let Some((_, comps)) = zv.iter().find(|v| v.0.name == name) else { continue };
                let z = set.zones.iter().filter(|z| z.n_cells() > 0).nth(n).unwrap();
                o.text("part");
                o.int(n + 1);
                o.text(if matches!(z.mesh, ZoneMesh::Lattice { .. }) { "block" } else { "nfaced" });
                for c in comps {
                    c.iter().for_each(|x| o.float(*x));
                }
            }
            put(format!("{stem}.{}{}", safe(&name), num(i)), o.0)?;
        }
    }
    // the case file
    let mut c = String::from("FORMAT\ntype: ensight gold\n\nGEOMETRY\n");
    let ts = if transient { "1 " } else { "" };
    if moving {
        c += &format!("model: {ts}{stem}.****.geo\n");
    } else {
        c += &format!("model: {stem}.geo\n");
    }
    if !vars.is_empty() {
        c += "\nVARIABLE\n";
        for (name, vector) in &vars {
            c += &format!("{} per element: {ts}{} {stem}.{}{pat}\n", if *vector { "vector" } else { "scalar" }, safe(name), safe(name));
        }
    }
    if transient {
        let times: Vec<String> = sets.iter().map(|s| format!("{:e}", s.time)).collect();
        c += &format!("\nTIME\ntime set: 1\nnumber of steps: {}\nfilename start number: 0\nfilename increment: 1\ntime values: {}\n", sets.len(), times.join(" "));
    }
    let cf = case_file.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    std::fs::write(&case_file, c).map_err(|e| format!("{}: {e}", case_file.display()))?;
    files.insert(0, cf);
    Ok(Written {
        case_file,
        files,
        variables: vars.iter().map(|v| safe(&v.0)).collect(),
        parts: first.zones.iter().filter(|z| z.n_cells() > 0).map(|z| z.name.clone()).collect(),
        states: sets.len(),
        steps: sets.iter().map(|s| s.step).collect(),
        times_s: sets.iter().map(|s| s.time).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use std::sync::Arc;

    fn set(step: u64, time: f64, p: f64, shift: f64) -> FieldSet {
        let m = Arc::new(BlockMesh::new([2, 1, 1], [shift, 0.0, 0.0], [2.0 + shift, 1.0, 1.0]).build().unwrap());
        let n = m.n_cells();
        let z = Zone {
            name: "Fluid".into(),
            mesh: ZoneMesh::Poly(m),
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![p, p + 1.0]), Field::new("Velocity", "m/s", FieldKind::Vector, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0])],
        };
        let lattice = Zone {
            name: "Box".into(),
            mesh: ZoneMesh::Lattice { dims: [2, 1, 1], origin: [0.0; 3], spacing: 0.5 },
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active, CellType::Solid]),
            fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![7.0, 8.0])],
        };
        FieldSet { zones: vec![z, lattice], time, step, ..Default::default() }
    }

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-ensight-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    /// A reader of the binary files for the tests: records and numbers in order.
    struct R<'a>(&'a [u8], usize);
    impl R<'_> {
        fn text(&mut self) -> String {
            let s = &self.0[self.1..self.1 + 80];
            self.1 += 80;
            String::from_utf8_lossy(s).trim_end_matches('\0').to_string()
        }
        fn int(&mut self) -> i32 {
            let v = i32::from_le_bytes(self.0[self.1..self.1 + 4].try_into().unwrap());
            self.1 += 4;
            v
        }
        fn float(&mut self) -> f32 {
            let v = f32::from_le_bytes(self.0[self.1..self.1 + 4].try_into().unwrap());
            self.1 += 4;
            v
        }
    }

    #[test]
    fn one_state_gives_case_geometry_and_variable_files() {
        let d = tmp("one");
        let w = write(&[&set(10, 0.5, 100.0, 0.0)], &d.join("sub/flow.vtk"), None).unwrap();
        assert_eq!(w.case_file, d.join("sub/flow.case"));
        let case = std::fs::read_to_string(&w.case_file).unwrap();
        assert!(case.starts_with("FORMAT\ntype: ensight gold\n"), "{case}");
        assert!(case.contains("GEOMETRY\nmodel: flow.geo\n") && !case.contains("TIME"), "{case}");
        assert!(case.contains("scalar per element: Pressure flow.Pressure\n") && case.contains("vector per element: Velocity flow.Velocity\n"), "{case}");

        let g = std::fs::read(d.join("sub/flow.geo")).unwrap();
        let mut r = R(&g, 0);
        assert_eq!(r.text(), "C Binary");
        r.text();
        r.text();
        assert_eq!((r.text().as_str(), r.text().as_str()), ("node id off", "element id off"));
        assert_eq!((r.text().as_str(), r.int(), r.text().as_str()), ("part", 1, "Fluid"));
        assert_eq!(r.text(), "coordinates");
        assert_eq!(r.int(), 12, "a 2 x 1 x 1 block has 12 points");
        let xs: Vec<f32> = (0..12).map(|_| r.float()).collect();
        assert_eq!(xs.iter().cloned().fold(f32::MAX, f32::min), 0.0);
        assert_eq!(xs.iter().cloned().fold(f32::MIN, f32::max), 2.0);
        (0..24).for_each(|_| {
            r.float();
        });
        assert_eq!(r.text(), "nfaced");
        assert_eq!(r.int(), 2, "two cells");
        assert_eq!((r.int(), r.int()), (6, 6), "six faces each");
        let nodes: Vec<i32> = (0..12).map(|_| r.int()).collect();
        assert!(nodes.iter().all(|&n| n == 4), "quadrilateral faces");
        let ids: Vec<i32> = (0..48).map(|_| r.int()).collect();
        assert!(ids.iter().all(|&i| (1..=12).contains(&i)), "node numbers count from 1");
        assert_eq!((r.text().as_str(), r.int(), r.text().as_str()), ("part", 2, "Box"));
        assert_eq!(r.text(), "block");
        assert_eq!((r.int(), r.int(), r.int()), (3, 2, 2), "node counts of the lattice block");
        assert_eq!(r.0.len() - r.1, 3 * 12 * 4, "its coordinates and nothing more");

        // the pressure file: header, the nfaced part with one value per cell, the block with its cells
        let p = std::fs::read(d.join("sub/flow.Pressure")).unwrap();
        assert_eq!(p.len(), 80 + (80 + 4 + 80 + 8) + (80 + 4 + 80 + 8));
        let mut r = R(&p, 0);
        assert!(r.text().starts_with("Pressure"));
        assert_eq!((r.text().as_str(), r.int(), r.text().as_str()), ("part", 1, "nfaced"));
        assert_eq!((r.float(), r.float()), (100.0, 101.0));
        assert_eq!((r.text().as_str(), r.int(), r.text().as_str()), ("part", 2, "block"));
        assert_eq!((r.float(), r.float()), (7.0, 8.0));
        // the velocity file: x of both cells, then y, then z (the lattice zone has none)
        let v = std::fs::read(d.join("sub/flow.Velocity")).unwrap();
        assert_eq!(v.len(), 80 + 80 + 4 + 80 + 24);
        let mut r = R(&v, 80 + 80 + 4 + 80);
        let got: Vec<f32> = (0..6).map(|_| r.float()).collect();
        assert_eq!(got, vec![1.0f32, 4.0, 2.0, 5.0, 3.0, 6.0]);
        // the solid cell of the lattice is marked
        assert!(w.variables.contains(&"Cell_type".to_string()));
        assert_eq!(w.parts, vec!["Fluid", "Box"]);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn two_states_give_a_time_set() {
        let d = tmp("two");
        let (a, b) = (set(5, 0.1, 1.0, 0.0), set(10, 0.2, 2.0, 0.0));
        let w = write(&[&a, &b], &d.join("run.case"), Some(&["pressure".to_string()])).unwrap();
        assert_eq!((w.states, w.steps.clone()), (2, vec![5, 10]));
        let case = std::fs::read_to_string(&w.case_file).unwrap();
        assert!(case.contains("model: run.geo\n"), "the mesh does not move: one geometry file\n{case}");
        assert!(case.contains("scalar per element: 1 Pressure run.Pressure.****\n") && !case.contains("Velocity"), "{case}");
        assert!(case.contains("TIME\ntime set: 1\nnumber of steps: 2\nfilename start number: 0\nfilename increment: 1\ntime values: 1e-1 2e-1\n"), "{case}");
        assert!(d.join("run.Pressure.0000").is_file() && d.join("run.Pressure.0001").is_file() && !d.join("run.Pressure.0002").exists());
        assert!(!d.join("run.Velocity.0000").exists(), "only the fields asked for");
        let second = std::fs::read(d.join("run.Pressure.0001")).unwrap();
        assert_eq!(f32::from_le_bytes(second[80 + 164..80 + 168].try_into().unwrap()), 2.0);

        // a mesh that moves between the states gets a geometry file for each
        let c = set(15, 0.3, 3.0, 1.0);
        let w = write(&[&a, &c], &d.join("moving.case"), None).unwrap();
        let case = std::fs::read_to_string(&w.case_file).unwrap();
        assert!(case.contains("model: 1 moving.****.geo\n"), "{case}");
        assert!(d.join("moving.0000.geo").is_file() && d.join("moving.0001.geo").is_file());

        assert!(write(&[&a], &d.join("x.case"), Some(&["nothing".to_string()])).is_err());
        assert!(write(&[], &d.join("x.case"), None).is_err());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
