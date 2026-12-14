// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tables of both kinds. File tables: measurements imported from CSV, kept with the case,
//! reloaded, and drawn in a plot beside the results (table.import, table.reload, table.get,
//! table.set_unit, monitor.table_series). Extracted tables: the values of fields on boundaries
//! and derived parts, read from saved fields (`table.extract`) and written as CSV with the units
//! in the headings (`table.export`).

use fluidcraft_api::fields::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
use fluidcraft_api::nodeactions::{actions, State};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::results::{RunManifest, RunWriter};
use fluidcraft_case::setup::DOMAIN_SURFACES;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn folder(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-tables-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn a_csv_becomes_a_table_that_plots_with_the_results() {
    let dir = folder("plot");
    let csv = dir.join("tank data.csv");
    std::fs::write(&csv, "# towing tank, run 4\nt [s],Drag (N),Notes\n0,0,1\n1,2.5,2\n2,5,3\n").unwrap();
    let mut s = Session::default();
    let r = execute(&mut s, "table.import", json!({"path": csv})).unwrap().json;
    assert_eq!((r["name"].as_str(), r["rows"].as_u64(), r["node"].as_str()), (Some("tank data"), Some(3), Some("tables/tank data")));
    assert_eq!(r["columns"], json!([{"name": "t", "unit": "s"}, {"name": "Drag", "unit": "N"}, {"name": "Notes"}]));
    let g = execute(&mut s, "table.get", json!({"name": "tank data", "from": 1, "limit": 1})).unwrap().json;
    assert_eq!(g["data"], json!([[1.0, 2.5, 2.0]]));
    // a second import of the same file is a table of its own
    let r2 = execute(&mut s, "table.import", json!({"path": csv, "name": "tank data"})).unwrap().json;
    assert_eq!(r2["name"], "tank data 2");
    assert_ne!(r2["file"], r["file"]);
    execute(&mut s, "object.delete", json!({"kind": "table", "name": "tank data 2"})).unwrap();

    // the plot draws it beside the reports
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Compare", "reports": ["Drag force"]}})).unwrap();
    execute(&mut s, "monitor.table_series", json!({"name": "Compare", "table": "tank data", "y": "Drag"})).unwrap();
    // a column that is not there is refused with the columns
    let e = execute(&mut s, "monitor.table_series", json!({"name": "Compare", "table": "tank data", "y": "Lift"})).unwrap_err();
    assert!(e.message.contains("t, Drag, Notes"), "{e}");
    let out = dir.join("compare.csv");
    let p = execute(&mut s, "plot.export", json!({"name": "Compare", "path": out})).unwrap().json;
    let names: Vec<&str> = p["series"].as_array().unwrap().iter().map(|x| x["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Drag force", "tank data: Drag"]);
    assert_eq!(p["series"][1]["points"], 3);
    assert_eq!(p["series"][1]["unit"], "N");
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("tank data: Drag [N]"), "{text}");
    assert!(s.case.issues().iter().all(|i| !i.rule.starts_with("table.")));

    // renaming the table follows into the plot; deleting it takes the series out
    execute(&mut s, "object.rename", json!({"kind": "table", "name": "tank data", "new_name": "Tank"})).unwrap();
    assert_eq!(s.case.monitors.by_name("Compare").unwrap().tables[0].table, "Tank");
    execute(&mut s, "monitor.table_series", json!({"name": "Compare", "table": "Tank", "y": "Drag", "remove": true})).unwrap();
    assert!(s.case.monitors.by_name("Compare").unwrap().tables.is_empty());
    execute(&mut s, "monitor.table_series", json!({"name": "Compare", "table": "Tank"})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "table", "name": "Tank"})).unwrap();
    assert!(s.case.monitors.by_name("Compare").unwrap().tables.is_empty());
    // undo brings the table and its series back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.monitors.by_name("Compare").unwrap().tables.len(), 1);
    assert_eq!(s.case.tables.by_name("Tank").unwrap().rows.len(), 3);
}

#[test]
fn reload_reads_the_file_again_and_keeps_your_units() {
    let dir = folder("reload");
    let csv = dir.join("m.csv");
    std::fs::write(&csv, "x,y\n1,2\n2,4\n").unwrap();
    let mut s = Session::default();
    execute(&mut s, "table.import", json!({"path": csv, "name": "M"})).unwrap();
    execute(&mut s, "table.set_unit", json!({"name": "M", "column": "y", "unit": "N"})).unwrap();
    std::fs::write(&csv, "x,y\n1,2\n2,4\n3,6\n").unwrap();
    let r = execute(&mut s, "table.reload", json!({"name": "M"})).unwrap().json;
    assert_eq!((r["rows"].as_u64(), r["rows_before"].as_u64()), (Some(3), Some(2)));
    assert_eq!(s.case.tables.by_name("M").unwrap().columns[1].unit, "N");
    // the file moved
    let moved = dir.join("moved.csv");
    std::fs::rename(&csv, &moved).unwrap();
    assert!(execute(&mut s, "table.reload", json!({"name": "M"})).is_err());
    execute(&mut s, "table.reload", json!({"name": "M", "path": moved})).unwrap();
    assert!(s.case.tables.by_name("M").unwrap().source.ends_with("moved.csv"));
    // a file that does not read changes nothing
    std::fs::write(&moved, "x,y\n1,oops\n").unwrap();
    let e = execute(&mut s, "table.reload", json!({"name": "M"})).unwrap_err();
    assert!(e.message.contains("not a number"), "{e}");
    assert_eq!(s.case.tables.by_name("M").unwrap().rows.len(), 3);
    // the delimiter can be given
    let semi = dir.join("semi.csv");
    std::fs::write(&semi, "a|b\n1|2\n").unwrap();
    assert!(execute(&mut s, "table.import", json!({"path": semi, "delimiter": "pipe"})).is_err());
}

#[test]
fn the_case_keeps_a_copy_of_its_tables_and_old_cases_open() {
    let dir = folder("keep");
    let csv = dir.join("m.csv");
    std::fs::write(&csv, "x [m],y [N]\n1,2\n2,4\n").unwrap();
    let mut s = Session::default();
    execute(&mut s, "table.import", json!({"path": csv, "name": "M"})).unwrap();
    execute(&mut s, "monitor.table_series", json!({"name": "Force monitor", "table": "M"})).unwrap();
    let case = dir.join("case").join("a.fluidcraft.toml");
    std::fs::create_dir_all(case.parent().unwrap()).unwrap();
    execute(&mut s, "case.save", json!({"path": case})).unwrap();
    assert!(dir.join("case/tables/M.csv").exists());
    // the original may go: the case opens from its copy, in another session
    std::fs::remove_file(&csv).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": case})).unwrap();
    let m = t.case.tables.by_name("M").unwrap();
    assert_eq!((m.rows.len(), m.columns[0].unit.as_str()), (2, "m"));
    assert_eq!(t.case.monitors.by_name("Force monitor").unwrap().tables.len(), 1);
    // a lost copy is a warning, and the case opens
    std::fs::remove_file(dir.join("case/tables/M.csv")).unwrap();
    let mut u = Session::default();
    execute(&mut u, "case.open", json!({"path": case})).unwrap();
    assert!(u.case.issues().iter().any(|i| i.rule == "table.no_data"));
    // a case file from before tables has none
    let text = std::fs::read_to_string(&case).unwrap();
    assert!(text.contains("[[tables]]"));
    let old = fluidcraft::case::Case::default().to_toml().unwrap();
    assert!(!old.contains("tables"));
    assert!(fluidcraft::case::Case::from_toml(&old).unwrap().tables.is_empty());
}

#[test]
fn a_table_menu_reloads_and_shows_in_plots() {
    let dir = folder("menu");
    let csv = dir.join("m.csv");
    std::fs::write(&csv, "x,y\n1,2\n").unwrap();
    let mut s = Session::default();
    execute(&mut s, "table.import", json!({"path": csv, "name": "M"})).unwrap();
    let list = execute(&mut s, "node.actions", json!({"path": "tables/M"})).unwrap().json;
    let labels: Vec<&str> = list["actions"].as_array().unwrap().iter().map(|a| a["label"].as_str().unwrap()).collect();
    assert!(labels.contains(&"Reload file") && labels.contains(&"Show in plot"), "{labels:?}");
    let plot = list["actions"].as_array().unwrap().iter().find(|a| a["label"] == "Show in plot").unwrap();
    assert!(plot["items"].as_array().unwrap().iter().any(|i| i["command"] == "monitor.table_series"), "{plot}");
    let folder = execute(&mut s, "node.actions", json!({"path": "tables"})).unwrap().json;
    assert_eq!(folder["actions"][0]["label"], "Import CSV…");
}

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-tables-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The fields of a box 4 × 2 × 2 m in 4 × 2 × 2 cells, its sides named as a wind tunnel's
/// (domain/x- …), at `step`: Pressure is the step number plus x, Velocity (step, 0, 0).
fn fields_at(step: u64) -> FieldSet {
    let mut b = BlockMesh::new([4, 2, 2], [0.0; 3], [4.0, 2.0, 2.0]);
    for (i, name) in DOMAIN_SURFACES.iter().enumerate() {
        b = b.side(i, name, PatchKind::Patch);
    }
    let m = Arc::new(b.build().unwrap());
    let n = m.n_cells();
    let p: Vec<f64> = m.cell_centres().iter().map(|c| step as f64 + c[0]).collect();
    let u: Vec<f64> = (0..n).flat_map(|_| [step as f64, 0.0, 0.0]).collect();
    let zone = Zone {
        name: "Fluid".into(),
        mesh: ZoneMesh::Poly(m),
        transform: Transform::default(),
        mask: Arc::new(vec![CellType::Active; n]),
        fields: vec![Field::new("Velocity", "m/s", FieldKind::Vector, u), Field::new("Pressure", "Pa", FieldKind::Scalar, p)],
    };
    FieldSet { zones: vec![zone], time: step as f64 * 0.1, step, ..Default::default() }
}

/// A session whose output folder has run 1, which saved its fields at steps 10, 20 and 30.
fn session(dir: &Path) -> Session {
    let mut s = Session::default();
    let out = dir.join("out");
    execute(&mut s, "case.set", json!({ "out": out })).unwrap();
    let mut w = RunWriter::create(&out, RunManifest::new(0, "fv_rans"), "").unwrap();
    for step in [10, 20, 30] {
        let f = fluidcraft_post::io::write(&w.dir.join("post"), &fields_at(step), fluidcraft_post::io::ValueType::F32).unwrap();
        w.add_post(step, step as f64 * 0.1, format!("post/{}", f.file_name().unwrap().to_string_lossy())).unwrap();
    }
    w.finish("finished", None).unwrap();
    s
}

/// The boundary of the case's setup on the side at x = 0 (the wind tunnel's inlet).
fn inlet(s: &Session) -> String {
    s.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).find(|b| b.surfaces.iter().any(|x| x == "domain/x-")).expect("a boundary on domain/x-").name.clone()
}

fn table(name: &str, parts: &[&str], fields: Value, at: &str) -> Value {
    json!({"table": {"name": name, "extract": {"parts": parts, "fields": fields, "at": at}}})
}

fn rows(r: &Value) -> Vec<Vec<f64>> {
    r["rows"].as_array().unwrap_or_else(|| panic!("{r}")).iter().map(|row| row.as_array().unwrap().iter().map(|v| v.as_f64().unwrap_or(f64::NAN)).collect()).collect()
}

/// Set where the rows of table `name` are.
fn at(s: &mut Session, name: &str, at: &str) {
    let mut t = execute(s, "object.get", json!({"kind": "table", "name": name})).unwrap().json["object"].clone();
    t["extract"]["at"] = json!(at);
    execute(s, "object.set", json!({"kind": "table", "name": name, "object": t})).unwrap();
}

#[test]
fn a_boundary_gives_its_face_centres_cell_centres_and_vertices() {
    let dir = tmp("boundary");
    let mut s = session(&dir);
    let b = inlet(&s);
    let fields = json!([{"name": "Pressure"}, {"name": "Velocity", "component": "x"}]);
    execute(&mut s, "table.add", table("Inlet values", &[&b], fields, "face_centres")).unwrap();

    // the latest saved fields when nothing else is named: the inlet's 2 × 2 faces at x = 0
    let r = execute(&mut s, "table.extract", json!({"name": "Inlet values"})).unwrap().json;
    assert_eq!(r["columns"], json!(["X [m]", "Y [m]", "Z [m]", "Pressure [Pa]", "Velocity: x [m/s]"]), "{r}");
    assert_eq!((r["step"].as_u64(), r["row_count"].as_u64()), (Some(30), Some(4)), "{r}");
    for row in rows(&r) {
        assert_eq!(row[0], 0.0, "{row:?}");
        assert!([row[1], row[2]].iter().all(|v| (v - 0.5).abs() < 1e-9 || (v - 1.5).abs() < 1e-9), "{row:?}");
        // the pressure carried from the cells (30.5 at x = 0.5, rising 1 Pa/m) to the face
        assert!((row[3] - 30.0).abs() < 0.51, "{row:?}");
        assert_eq!(row[4], 30.0);
    }

    // at the cells beside it: their centres and their own values
    at(&mut s, "Inlet values", "cell_centres");
    let r = execute(&mut s, "table.extract", json!({"name": "Inlet values"})).unwrap().json;
    assert_eq!(r["row_count"], 4, "{r}");
    assert!(rows(&r).iter().all(|row| (row[0] - 0.5).abs() < 1e-9 && (row[3] - 30.5).abs() < 1e-4), "{r}");

    // at the vertices: the 3 × 3 corners of the faces
    at(&mut s, "Inlet values", "vertices");
    let r = execute(&mut s, "table.extract", json!({"name": "Inlet values"})).unwrap().json;
    assert_eq!(r["row_count"], 9, "{r}");
    assert!(rows(&r).iter().all(|row| row[0].abs() < 1e-12 && row[3].is_finite()), "{r}");

    // another saved step of the run
    let mut t = execute(&mut s, "object.get", json!({"kind": "table", "name": "Inlet values"})).unwrap().json["object"].clone();
    t["extract"]["run"] = json!(1);
    t["extract"]["step"] = json!(10);
    execute(&mut s, "object.set", json!({"kind": "table", "name": "Inlet values", "object": t})).unwrap();
    let r = execute(&mut s, "table.extract", json!({"name": "Inlet values"})).unwrap().json;
    assert_eq!(r["step"], 10, "{r}");
    assert!(rows(&r).iter().all(|row| row[4] == 10.0), "{r}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn derived_parts_give_their_pieces_points_and_the_cells_they_pass_through() {
    let dir = tmp("derived");
    let mut s = session(&dir);
    for part in [
        json!({"name": "Cut", "shape": {"type": "plane", "origin": [1.25, 1.0, 1.0], "normal": [1.0, 0.0, 0.0]}}),
        json!({"name": "Along X", "shape": {"type": "line", "from": [0.5, 0.5, 0.5], "to": [3.5, 0.5, 0.5], "points": 4}}),
        json!({"name": "Probe", "shape": {"type": "point", "at": [1.2, 0.6, 0.6]}}),
    ] {
        execute(&mut s, "derived_part.add", json!({ "part": part })).unwrap();
    }
    execute(&mut s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)"}})).unwrap();
    let fields = json!([{"name": "Pressure"}, {"name": "Speed"}]);
    execute(&mut s, "table.add", table("Cut values", &["Cut"], fields.clone(), "face_centres")).unwrap();

    // a piece per cell the plane cuts (2 × 2 cells of the second layer), with that cell's values
    let r = execute(&mut s, "table.extract", json!({"name": "Cut values"})).unwrap().json;
    assert_eq!(r["columns"], json!(["X [m]", "Y [m]", "Z [m]", "Pressure [Pa]", "Speed [m/s]"]), "{r}");
    let v = rows(&r);
    assert_eq!(v.len(), 4, "{r}");
    assert!(v.iter().all(|row| (row[0] - 1.25).abs() < 1e-6 && (row[3] - 31.5).abs() < 1e-4 && (row[4] - 30.0).abs() < 1e-4), "{v:?}");
    let mut yz: Vec<(f64, f64)> = v.iter().map(|row| ((row[1] * 100.0).round() / 100.0, (row[2] * 100.0).round() / 100.0)).collect();
    yz.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(yz, [(0.5, 0.5), (0.5, 1.5), (1.5, 0.5), (1.5, 1.5)]);
    at(&mut s, "Cut values", "cell_centres");
    let v = rows(&execute(&mut s, "table.extract", json!({"name": "Cut values"})).unwrap().json);
    assert!(v.len() == 4 && v.iter().all(|row| row[0] == 1.5), "{v:?}");
    at(&mut s, "Cut values", "vertices");
    let v = rows(&execute(&mut s, "table.extract", json!({"name": "Cut values"})).unwrap().json);
    assert!(v.len() >= 9 && v.iter().all(|row| (row[0] - 1.25).abs() < 1e-6 && row[3] > 30.0 && row[3] < 34.0), "{v:?}");

    // a line probe's points, the cells they lie in; a point probe
    execute(&mut s, "table.add", table("Line values", &["Along X", "Probe"], fields, "vertices")).unwrap();
    let v = rows(&execute(&mut s, "table.extract", json!({"name": "Line values"})).unwrap().json);
    assert_eq!(v.len(), 5, "{v:?}");
    assert_eq!(v[4][..3], [1.2, 0.6, 0.6]);
    at(&mut s, "Line values", "cell_centres");
    let v = rows(&execute(&mut s, "table.extract", json!({"name": "Line values"})).unwrap().json);
    assert_eq!(v.iter().map(|row| row[0]).collect::<Vec<_>>(), [0.5, 1.5, 2.5, 3.5, 1.5], "{v:?}");
    assert!(v.iter().all(|row| (row[3] - (30.0 + row[0])).abs() < 1e-4));

    // what is not there is said; a table with nothing to read says what to give it
    execute(&mut s, "table.add", table("Odd", &["Cut", "Nowhere"], json!([{"name": "Pressure"}]), "face_centres")).unwrap();
    let r = execute(&mut s, "table.extract", json!({"name": "Odd"})).unwrap().json;
    assert_eq!(r["row_count"], 4);
    assert!(r["notes"].to_string().contains("No boundary or surface \\\"Nowhere\\\""), "{r}");
    execute(&mut s, "table.add", table("Empty", &[], json!([{"name": "Pressure"}]), "face_centres")).unwrap();
    let e = execute(&mut s, "table.extract", json!({"name": "Empty"})).unwrap_err();
    assert!(e.message.contains("no parts"), "{e}");
    let e = execute(&mut s, "table.extract", json!({"name": "Missing"})).unwrap_err();
    assert!(e.message.contains("Cut values"), "{e}");

    // renames follow into the table; a field function a table reads stays until it does not
    execute(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Cut", "new_name": "Mid cut"})).unwrap();
    execute(&mut s, "object.rename", json!({"kind": "field_function", "name": "Speed", "new_name": "Speed ratio"})).unwrap();
    let t = execute(&mut s, "object.get", json!({"kind": "table", "name": "Cut values"})).unwrap().json;
    assert_eq!((t["object"]["extract"]["parts"][0].as_str(), t["object"]["extract"]["fields"][1]["name"].as_str()), (Some("Mid cut"), Some("Speed ratio")), "{t}");
    let e = execute(&mut s, "object.delete", json!({"kind": "field_function", "name": "Speed ratio"})).unwrap_err();
    assert!(e.message.contains("table \"Cut values\""), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_table_is_written_as_csv_with_units_and_once_per_saved_step() {
    let dir = tmp("csv");
    let mut s = session(&dir);
    let b = inlet(&s);
    execute(&mut s, "table.add", table("Inlet", &[&b], json!([{"name": "Pressure"}, {"name": "Velocity", "component": "x"}]), "cell_centres")).unwrap();
    let r = execute(&mut s, "table.export", json!({"name": "Inlet", "path": dir.join("inlet.csv")})).unwrap().json;
    assert_eq!(r["wrote"].as_str().map(PathBuf::from), Some(dir.join("inlet.csv")), "{r}");
    let text = std::fs::read_to_string(dir.join("inlet.csv")).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "X [m],Y [m],Z [m],Pressure [Pa],Velocity: x [m/s]");
    assert_eq!(lines.len(), 5, "{text}");
    assert!(lines[1].starts_with("0.5,") && lines[1].ends_with(",30"), "{text}");

    // every saved step of the run, numbered by step
    let r = execute(&mut s, "table.export", json!({"name": "Inlet", "path": dir.join("steps/inlet.csv"), "every_step": true})).unwrap().json;
    let files: Vec<PathBuf> = r["wrote"].as_array().unwrap().iter().map(|f| PathBuf::from(f.as_str().unwrap())).collect();
    assert_eq!(files, [10, 20, 30].map(|n| dir.join(format!("steps/inlet_0000{n}.csv"))), "{r}");
    let first = std::fs::read_to_string(&files[0]).unwrap();
    assert!(first.lines().nth(1).unwrap().ends_with(",10"), "{first}");
    // the journal has the exports; they change nothing to undo
    assert!(s.history.entries().iter().any(|e| e.command == "table.export" && e.ok && !e.undoable));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_boundary_or_derived_part_extracts_its_values_to_a_table_from_its_menu() {
    let dir = tmp("extract-menu");
    let mut s = session(&dir);
    let b = inlet(&s);
    let region = s.case.setup.regions.iter().find(|r| r.boundaries.find(&b).is_some()).unwrap().name.clone();
    let path = format!("regions/{region}/{b}");
    let list = actions(&s.case, &path, State::of(&s)).unwrap();
    let a = list.iter().find(|a| a.label == "Extract values to table").unwrap_or_else(|| panic!("{path}: {:?}", list.iter().map(|a| &a.label).collect::<Vec<_>>()));
    assert!(a.enabled);
    execute(&mut s, a.command.as_deref().unwrap(), a.params.clone().unwrap()).unwrap();
    let name = format!("{b} values");
    let t = s.case.tables.by_name(&name).unwrap_or_else(|| panic!("no table {name}"));
    assert_eq!(t.extraction().unwrap().parts, std::slice::from_ref(&b));
    let r = execute(&mut s, "table.extract", json!({ "name": name })).unwrap().json;
    assert_eq!(r["columns"], json!(["X [m]", "Y [m]", "Z [m]", "Pressure [Pa]", "Velocity: x [m/s]", "Velocity: y [m/s]", "Velocity: z [m/s]"]), "{r}");
    assert_eq!(r["row_count"], 4);

    // the table's own menu: Open (its tab), Extract, Export CSV…; the folder's New extracted
    // table; nothing of a file table's
    let list = actions(&s.case, &format!("tables/{name}"), State::of(&s)).unwrap();
    let labels: Vec<&str> = list.iter().map(|a| a.label.as_str()).collect();
    for l in ["Open", "Import CSV…", "New extracted table", "Rename", "Duplicate", "Copy", "Delete", "Extract", "Export CSV…", "What is this?"] {
        assert!(labels.contains(&l), "{labels:?}");
    }
    assert!(!labels.contains(&"Reload file") && !labels.contains(&"Show in plot"), "{labels:?}");
    let extract = list.iter().find(|a| a.label == "Extract").unwrap();
    let r = execute(&mut s, extract.command.as_deref().unwrap(), extract.params.clone().unwrap()).unwrap().json;
    assert_eq!(r["row_count"], 4);
    let new = actions(&s.case, "tables", State::of(&s)).unwrap().into_iter().find(|a| a.label == "New extracted table").unwrap();
    execute(&mut s, "table.add", new.params.clone().unwrap()).unwrap();
    assert_eq!(s.case.tables.len(), 2);

    // a derived part's menu too; undo takes a table back; the case file keeps them
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Cut", "shape": {"type": "plane", "origin": [2.5, 1.0, 1.0], "normal": [1.0, 0.0, 0.0]}}})).unwrap();
    let a = actions(&s.case, "derived_parts/Cut", State::of(&s)).unwrap().into_iter().find(|a| a.label == "Extract values to table").unwrap();
    execute(&mut s, a.command.as_deref().unwrap(), a.params.clone().unwrap()).unwrap();
    assert!(s.case.tables.by_name("Cut values").is_some());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.tables.by_name("Cut values").is_none());
    let file = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": file })).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("[[tables]]"), "{text}");
    let back = fluidcraft::case::Case::load(&file).unwrap();
    assert_eq!(back.tables, s.case.tables);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn each_kind_of_table_refuses_what_only_the_other_does() {
    let dir = tmp("kinds");
    let mut s = session(&dir);
    let b = inlet(&s);
    execute(&mut s, "table.add", table("Extracted", &[&b], json!([{"name": "Pressure"}]), "face_centres")).unwrap();
    let csv = dir.join("m.csv");
    std::fs::write(&csv, "x [m],y [N]\n1,2\n2,4\n").unwrap();
    execute(&mut s, "table.import", json!({"path": csv, "name": "Measured"})).unwrap();
    // file tables only: reload, rows, units, plots
    for (cmd, p) in [
        ("table.reload", json!({"name": "Extracted"})),
        ("table.get", json!({"name": "Extracted"})),
        ("table.set_unit", json!({"name": "Extracted", "column": "X", "unit": "mm"})),
        ("monitor.table_series", json!({"name": "Force monitor", "table": "Extracted"})),
    ] {
        let e = execute(&mut s, cmd, p).unwrap_err();
        assert!(e.message.contains("extracted from the solution"), "{cmd}: {e}");
    }
    // extracted tables only: extract and every saved step
    let e = execute(&mut s, "table.extract", json!({"name": "Measured"})).unwrap_err();
    assert!(e.message.contains("read from a file") && e.message.contains("table.get"), "{e}");
    let e = execute(&mut s, "table.export", json!({"name": "Measured", "path": dir.join("steps/m.csv"), "every_step": true})).unwrap_err();
    assert!(e.message.contains("every_step"), "{e}");
    // a file table exports as the case keeps its copy
    let r = execute(&mut s, "table.export", json!({"name": "Measured", "path": dir.join("out.csv")})).unwrap().json;
    assert_eq!(r["row_count"], 2, "{r}");
    assert_eq!(std::fs::read_to_string(dir.join("out.csv")).unwrap(), "x [m],y [N]\n1,2\n2,4\n");
    // the case file keeps both kinds; each reads back as it was
    let file = dir.join("both.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": file })).unwrap();
    let back = fluidcraft::case::Case::load(&file).unwrap();
    let (x, f) = (back.tables.by_name("Extracted").unwrap(), back.tables.by_name("Measured").unwrap());
    assert!(x.extraction().is_some() && x.file.as_os_str().is_empty());
    assert!(f.extraction().is_none() && f.rows.len() == 2 && f.columns[1].unit == "N");
    std::fs::remove_dir_all(&dir).ok();
}
