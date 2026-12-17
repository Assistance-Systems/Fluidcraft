// SPDX-License-Identifier: AGPL-3.0-or-later
//! Part surface operations (rename, split by angle, split apart, combine) and feature curves,
//! through the command layer: kept on the part, replayed on re-import, followed by boundaries.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};

/// A unit cube in one ASCII solid called "box", in `dir`.
fn cube_stl(dir: &Path, name: &str) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join(name);
    let q = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| [[a, b, c], [a, c, d]];
    let faces = [
        q([0., 0., 0.], [0., 1., 0.], [1., 1., 0.], [1., 0., 0.]),
        q([0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]),
        q([0., 0., 0.], [1., 0., 0.], [1., 0., 1.], [0., 0., 1.]),
        q([0., 1., 0.], [0., 1., 1.], [1., 1., 1.], [1., 1., 0.]),
        q([0., 0., 0.], [0., 0., 1.], [0., 1., 1.], [0., 1., 0.]),
        q([1., 0., 0.], [1., 1., 0.], [1., 1., 1.], [1., 0., 1.]),
    ];
    let mut f = std::fs::File::create(&stl).unwrap();
    writeln!(f, "solid box").unwrap();
    for t in faces.iter().flatten() {
        writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
        for v in t {
            writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
        }
        writeln!(f, "endloop\nendfacet").unwrap();
    }
    writeln!(f, "endsolid box").unwrap();
    stl
}

fn surfaces(s: &mut Session, part: &str) -> Vec<String> {
    let l = execute(s, "parts.list", json!({})).unwrap().json;
    let p = l["parts"].as_array().unwrap().iter().find(|p| p["name"] == part).unwrap().clone();
    p["surfaces"].as_array().unwrap().iter().map(|x| x.as_str().unwrap().strip_prefix(&format!("{part}/")).unwrap().to_string()).collect()
}

fn session(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-surfaces-{tag}-{}", std::process::id()));
    let stl = cube_stl(&dir, "cube.stl");
    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Cube", "source": {"type": "discrete", "file": stl, "unit": "m"}})).unwrap();
    (s, dir)
}

#[test]
fn split_by_angle_previews_splits_renames_combines_and_boundaries_follow() {
    let (mut s, _dir) = session("ops");
    assert_eq!(surfaces(&mut s, "Cube"), ["box"]);
    // preview counts without changing anything
    let before = s.case.clone();
    let p = execute(&mut s, "part.surface.preview", json!({"part": "Cube", "surface": "box"})).unwrap().json;
    assert_eq!(p["pieces"], 6);
    assert_eq!(p["angle_deg"], 89.0);
    assert_eq!(execute(&mut s, "part.surface.preview", json!({"part": "Cube", "surface": "box", "angle_deg": 91})).unwrap().json["pieces"], 1);
    assert_eq!(execute(&mut s, "part.surface.preview", json!({"part": "Cube", "surface": "box", "by": "apart"})).unwrap().json["pieces"], 1);
    assert!(s.case == before);

    // a boundary of its own on the part's surface follows the split
    execute(&mut s, "boundary.add", json!({"region": "Fluid", "boundary": {"name": "Cube wall", "surfaces": ["Cube/box"], "type": "wall"}})).ok();
    let r = execute(&mut s, "part.surface.split", json!({"part": "Cube", "surface": "box"})).unwrap().json;
    assert_eq!(r["pieces"], 6);
    assert_eq!(surfaces(&mut s, "Cube"), ["box_1", "box_2", "box_3", "box_4", "box_5", "box_6"]);
    s.case.sync_setup();
    let all: Vec<String> = s.case.setup.surfaces().into_iter().filter(|x| x.starts_with("Cube/")).collect();
    assert_eq!(all.len(), 6);
    if let Some(b) = s.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).find(|b| b.name == "Cube wall") {
        assert_eq!(b.surfaces.len(), 6, "the boundary took all the pieces: {:?}", b.surfaces);
    }
    // the setup and a boundary both name the pieces: the report picker lists each name once
    // (`Cube/*` there says "matches 6", not 12)
    let listed = s.case.report_surfaces();
    let once: std::collections::HashSet<&String> = listed.iter().collect();
    assert_eq!(listed.len(), once.len(), "a surface is listed twice: {listed:?}");

    // rename and combine
    execute(&mut s, "part.surface.rename", json!({"part": "Cube", "from": "box_1", "to": "floor"})).unwrap();
    let c = execute(&mut s, "part.surface.combine", json!({"part": "Cube", "surfaces": ["box_3", "box_4"], "into": "walls"})).unwrap().json;
    assert_eq!(c["surfaces"], json!(["floor", "box_2", "walls", "box_5", "box_6"]));
    assert!(execute(&mut s, "part.surface.rename", json!({"part": "Cube", "from": "nope", "to": "x"})).is_err());
    assert!(execute(&mut s, "part.surface.combine", json!({"part": "Cube", "surfaces": ["floor"], "into": "x"})).is_err());

    // the operations are kept on the part and replayed when it is made again
    assert_eq!(s.case.tunnel.parts[0].surface_ops.len(), 3);
    let saved = toml::to_string(&s.case.tunnel.parts[0]).unwrap();
    let back: fluidcraft::parts::Part = toml::from_str(&saved).unwrap();
    assert_eq!(back.surface_names(Path::new(".")).unwrap(), ["floor", "box_2", "walls", "box_5", "box_6"]);

    // undo takes the last operation back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(surfaces(&mut s, "Cube"), ["floor", "box_2", "box_3", "box_4", "box_5", "box_6"]);
}

#[test]
fn a_reimport_keeps_the_operations_and_a_missing_surface_is_skipped() {
    let (mut s, dir) = session("reimport");
    execute(&mut s, "part.surface.split", json!({"part": "Cube", "surface": "box"})).unwrap();
    execute(&mut s, "part.surface.rename", json!({"part": "Cube", "from": "box_2", "to": "top"})).unwrap();
    // the file is exported again (same name, same solid): the operations are replayed
    cube_stl(&dir, "cube.stl");
    fluidcraft::parts::forget_failed_surface_names();
    let p = s.case.tunnel.parts[0].clone();
    assert_eq!(p.surface_names(Path::new(".")).unwrap()[1], "top");
    // an operation naming a surface the file no longer has is skipped, not an error
    let mut q = p.clone();
    q.surface_ops.push(fluidcraft::surfaceops::SurfaceOp::Rename { from: "gone".into(), to: "x".into() });
    assert_eq!(q.surface_names(Path::new(".")).unwrap().len(), 6);
}

#[test]
fn the_cases_one_stl_part_becomes_a_part_of_its_own_on_its_first_operation() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-surfaces-one-{}", std::process::id()));
    let stl = cube_stl(&dir, "cube.stl");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    s.case.sync_setup();
    let name = s.case.setup.parts.get(0).unwrap().name.clone();
    let r = execute(&mut s, "part.surface.split", json!({"part": name, "surface": "box"}));
    let r = r.unwrap().json;
    assert_eq!(r["pieces"], 6, "{r}");
    assert!(r["note"].as_str().unwrap().contains("part of its own"));
    assert_eq!(s.case.tunnel.parts.len(), 1);
}

#[test]
fn the_cases_one_stl_part_answers_to_the_name_its_setup_gives_its_surface() {
    // the tree and the surface panel name the one surface of the case's STL part as the setup
    // does (`surface`), whatever the file's solid is called; Preview, Split, Rename and what
    // names the surface must all work with that name
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-surfaces-alias-{}", std::process::id()));
    let stl = cube_stl(&dir, "cube.stl");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    s.case.sync_setup();
    let part = s.case.setup.parts.get(0).unwrap().clone();
    assert_eq!(part.surfaces, ["surface"], "the setup's name for the one surface");
    let on = format!("{}/surface", part.name);
    execute(&mut s, "report.add", json!({"report": {"type": "force", "name": "Drag of the cube", "direction": [1, 0, 0], "surfaces": [on]}})).unwrap();
    let surfaces_of_report = |s: &Session| s.case.reports.0.iter().find(|r| r.name == "Drag of the cube").unwrap().surfaces.clone();
    assert_eq!(surfaces_of_report(&s), std::slice::from_ref(&on));

    // Preview counts the pieces and changes nothing
    let before = s.case.clone();
    let p = execute(&mut s, "part.surface.preview", json!({"part": part.name, "surface": "surface"})).unwrap().json;
    assert_eq!(p["pieces"], 6, "{p}");
    assert!(s.case == before);

    // Split by angle: the pieces come, and the report on the surface takes all of them
    let r = execute(&mut s, "part.surface.split", json!({"part": part.name, "surface": "surface"})).unwrap().json;
    assert_eq!(r["pieces"], 6, "{r}");
    assert_eq!(s.case.tunnel.parts.len(), 1);
    let pieces: Vec<String> = (1..=6).map(|i| format!("{}/box_{i}", part.name)).collect();
    assert_eq!(surfaces_of_report(&s), pieces, "the report follows the split");
    s.case.sync_setup();
    assert_eq!(s.case.setup.parts.get(0).unwrap().surfaces, ["box_1", "box_2", "box_3", "box_4", "box_5", "box_6"]);

    // Undo takes the split back, and the one surface answers to the setup's name again (the names
    // the part gave while it was split are not remembered for it)
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.tunnel.parts.is_empty());
    assert_eq!(surfaces_of_report(&s), std::slice::from_ref(&on));
    let p = execute(&mut s, "part.surface.preview", json!({"part": part.name, "surface": "surface"})).unwrap().json;
    assert_eq!(p["pieces"], 6, "{p}");
    execute(&mut s, "part.surface.rename", json!({"part": part.name, "from": "surface", "to": "cube"})).unwrap();
    assert_eq!(surfaces_of_report(&s), [format!("{}/cube", part.name)]);
}

#[test]
fn the_setups_name_of_the_one_surface_also_renames_it_and_the_files_name_still_works() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-surfaces-alias-rename-{}", std::process::id()));
    let stl = cube_stl(&dir, "cube.stl");
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    s.case.sync_setup();
    let name = s.case.setup.parts.get(0).unwrap().name.clone();
    execute(&mut s, "report.add", json!({"report": {"type": "force", "name": "Drag of the cube", "direction": [1, 0, 0], "surfaces": [format!("{name}/surface")]}})).unwrap();
    // Rename by the setup's name: the surface and what names it take the new name
    execute(&mut s, "part.surface.rename", json!({"part": name, "from": "surface", "to": "cube"})).unwrap();
    assert_eq!(s.case.reports.0.iter().find(|r| r.name == "Drag of the cube").unwrap().surfaces, [format!("{name}/cube")]);
    assert_eq!(s.case.tunnel.parts[0].surface_names(Path::new(".")).unwrap(), ["cube"]);
    // a name that is neither is refused in words
    let e = execute(&mut s, "part.surface.preview", json!({"part": name, "surface": "nope"})).unwrap_err().to_string();
    assert!(e.contains("no surface \"nope\""), "{e}");
    // the file's own name works for a case that has not been touched yet
    let mut t = Session::default();
    execute(&mut t, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    t.case.sync_setup();
    let name = t.case.setup.parts.get(0).unwrap().name.clone();
    assert_eq!(execute(&mut t, "part.surface.preview", json!({"part": name, "surface": "box"})).unwrap().json["pieces"], 6);
}

#[test]
fn feature_angle_is_automatic_30_until_set_and_feature_curves_follow_it() {
    let (mut s, _dir) = session("feature");
    let c = execute(&mut s, "part.feature_curves", json!({"part": "Cube"})).unwrap().json;
    assert_eq!(c["angle_deg"], 30.0);
    assert_eq!(c["edges"], 12);
    assert!(c["polylines"].as_array().unwrap().len() <= 200);
    // a loose angle: no sharp edge on a cube
    assert_eq!(execute(&mut s, "part.feature_curves", json!({"part": "Cube", "angle_deg": 100})).unwrap().json["edges"], 0);
    let r = execute(&mut s, "part.feature_angle", json!({"part": "Cube", "angle_deg": 95})).unwrap().json;
    assert_eq!(r["automatic"], false);
    assert_eq!(r["edges"], 0);
    assert!(r["explain"].as_str().unwrap().contains("locked"));
    // split by angle can take the part's feature angle
    assert_eq!(execute(&mut s, "part.surface.preview", json!({"part": "Cube", "surface": "box", "use_feature_angle": true})).unwrap().json["pieces"], 1);
    let r = execute(&mut s, "part.feature_angle", json!({"part": "Cube", "reset": true})).unwrap().json;
    assert_eq!(r["automatic"], true);
    assert_eq!(r["angle_deg"], 30.0);
    assert!(execute(&mut s, "part.feature_angle", json!({"part": "Cube"})).is_err());
    assert!(execute(&mut s, "part.feature_angle", json!({"part": "Cube", "angle_deg": 0})).is_err());
}

#[test]
fn old_parts_open_without_the_new_fields_and_save_without_them() {
    let p: fluidcraft::parts::Part = serde_json::from_value(json!({"name": "B", "source": {"type": "box", "size": [1.0, 1.0, 1.0]}})).unwrap();
    assert!(p.surface_ops.is_empty() && p.feature_angle.is_auto() && p.feature_angle.value == 30.0);
    let v: Value = serde_json::to_value(&p).unwrap();
    assert!(v.get("surface_ops").is_none() && v.get("feature_angle").is_none());
}
