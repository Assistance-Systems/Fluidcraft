// SPDX-License-Identifier: AGPL-3.0-or-later
//! `mesh.export`: any mesh of the case written as a VTU file or an OpenFOAM polyMesh folder,
//! the automated mesh and an imported one, and its right-click entry.

use fluidcraft_api::nodeactions::{actions, State};
use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn any_mesh_is_exported_as_vtu_and_as_an_openfoam_polymesh() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mesh-export-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let mesh = s.case.solver.mesh.clone();
    execute(&mut s, "value.set", json!({"node": format!("meshes/{mesh}"), "field": "base_size", "value": "0.5 m"})).unwrap();

    // the right-click entry: greyed until the automated mesh is generated
    let entry = |s: &Session| actions(&s.case, &format!("meshes/{mesh}"), State::of(s)).unwrap().into_iter().find(|a| a.label == "Export mesh").unwrap();
    let e = entry(&s);
    assert!(!e.enabled && e.why_not.as_deref().unwrap().contains("Generate the mesh first"), "{e:?}");
    execute(&mut s, "mesh.make", json!({"mesh": mesh})).unwrap();
    let e = entry(&s);
    assert!(e.enabled, "{e:?}");
    assert_eq!(e.items.len(), 2);
    assert!(e.items.iter().all(|i| i.command.as_deref() == Some("mesh.export") && i.studio == Some("export_mesh") && i.fill == Some("path")));

    // VTU: the format from the extension or given
    let vtu = dir.join("auto.vtu");
    let r = execute(&mut s, "mesh.export", json!({"mesh": mesh, "path": vtu})).unwrap().json;
    assert_eq!(r["format"], "vtu", "{r}");
    let cells = r["cells"].as_u64().unwrap();
    assert!(cells > 100);
    assert!(std::fs::read_to_string(&vtu).unwrap().starts_with("<?xml"));
    // OpenFOAM polyMesh
    let foam = dir.join("constant").join("polyMesh");
    let r = execute(&mut s, "mesh.export", json!({"mesh": mesh, "path": foam, "format": "openfoam"})).unwrap().json;
    assert_eq!((r["format"].as_str(), r["cells"].as_u64()), (Some("openfoam"), Some(cells)), "{r}");
    for f in ["points", "faces", "owner", "neighbour", "boundary"] {
        assert!(foam.join(f).is_file(), "{f}");
    }
    assert!(execute(&mut s, "mesh.export", json!({"mesh": mesh, "path": vtu, "format": "stl"})).is_err());
    assert!(execute(&mut s, "mesh.export", json!({"mesh": "Nope", "path": vtu})).is_err());

    // an imported mesh: the polyMesh just written, read back and exported in both formats
    execute(&mut s, "mesh.import", json!({"path": foam, "name": "Imported"})).unwrap();
    let again = dir.join("again");
    let r = execute(&mut s, "mesh.export", json!({"mesh": "Imported", "path": again, "format": "openfoam"})).unwrap().json;
    assert_eq!(r["cells"].as_u64(), Some(cells), "{r}");
    assert!(again.join("owner").is_file());
    let r = execute(&mut s, "mesh.export", json!({"mesh": "Imported", "path": dir.join("imported.vtu")})).unwrap().json;
    assert_eq!(r["format"], "vtu");
    assert!(dir.join("imported.vtu").is_file());
    let e = actions(&s.case, "meshes/Imported", State::of(&s)).unwrap().into_iter().find(|a| a.label == "Export mesh").unwrap();
    assert!(e.enabled, "{e:?}");
    std::fs::remove_dir_all(&dir).ok();
}
