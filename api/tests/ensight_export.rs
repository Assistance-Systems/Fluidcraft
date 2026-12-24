//! `export.ensight` through the command layer: the saved states of a stored run as an EnSight
//! Gold case with a time set (reads the files back as bytes; no EnSight needed).

use fluidcraft_api::fields::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::results::{RunManifest, RunWriter};
use fluidcraft_mesh::block::BlockMesh;
use serde_json::json;
use std::sync::Arc;

#[test]
fn a_stored_run_becomes_a_time_set() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-ensight-api-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let m = Arc::new(BlockMesh::new([2, 2, 1], [0.0; 3], [2.0, 2.0, 1.0]).build().unwrap());
    let n = m.n_cells();
    let mut w = RunWriter::create(&dir.join("out"), RunManifest::new(0, "fv_rans"), "").unwrap();
    for (step, t) in [(5u64, 0.1), (10, 0.2), (15, 0.3)] {
        let zone = Zone {
            name: "Fluid".into(),
            mesh: ZoneMesh::Poly(m.clone()),
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![Field::new("Pressure", "Pa", FieldKind::Scalar, vec![t; n]), Field::new("Velocity", "m/s", FieldKind::Vector, vec![t; 3 * n])],
        };
        let set = FieldSet { zones: vec![zone], time: t, step, ..Default::default() };
        fluidcraft_api::fields::save_post(&mut w, &set, 0, &|_| {});
    }
    let run = fluidcraft_case::results::list(&dir.join("out"))[0].0;

    let all = execute(&mut s, "export.ensight", json!({"path": dir.join("ens/flow.case"), "run": run})).unwrap().json;
    assert_eq!(all["states"], 3, "{all}");
    assert_eq!(all["steps"], json!([5, 10, 15]));
    let case = std::fs::read_to_string(dir.join("ens/flow.case")).unwrap();
    assert!(case.contains("number of steps: 3") && case.contains("time values: 1e-1 2e-1 3e-1"), "{case}");
    assert_eq!(std::fs::read(dir.join("ens/flow.Pressure.0002")).unwrap().len(), 80 + 80 + 4 + 80 + 4 * n);
    assert_eq!(std::fs::read(dir.join("ens/flow.Velocity.0000")).unwrap().len(), 80 + 80 + 4 + 80 + 12 * n);

    let some = execute(&mut s, "export.ensight", json!({"path": dir.join("two"), "run": run, "steps": [5, 15], "fields": ["Pressure"]})).unwrap().json;
    assert_eq!(some["steps"], json!([5, 15]));
    assert!(dir.join("two.case").is_file() && !dir.join("two.Velocity.0000").exists());
    let last = execute(&mut s, "export.ensight", json!({"path": dir.join("last"), "run": run, "steps": "latest"})).unwrap().json;
    assert_eq!(last["states"], 1);
    assert!(!std::fs::read_to_string(dir.join("last.case")).unwrap().contains("TIME"));

    assert!(execute(&mut s, "export.ensight", json!({"path": dir.join("x"), "run": run, "steps": [99]})).is_err(), "a step that was not saved");
    assert!(execute(&mut s, "export.ensight", json!({"path": dir.join("x"), "run": 42})).is_err(), "no such run");
    assert!(execute(&mut s, "export.ensight", json!({"path": dir.join("x"), "steps": "all"})).is_err(), "steps needs run");
    assert!(execute(&mut s, "export.ensight", json!({"path": dir.join("x")})).is_err(), "nothing has been run");
    std::fs::remove_dir_all(&dir).unwrap();
}
