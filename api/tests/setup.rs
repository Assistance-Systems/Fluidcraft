//! The general run model through the command layer: templates, physics picker, boundaries.

use fluidcraft_api::{execute, registry, Session};
use serde_json::json;

#[test]
fn setup_commands_exist_with_schemas() {
    let ids: Vec<_> = registry().iter().map(|c| c.id).collect();
    for id in ["physics.set", "boundary.set", "body.add", "frame.add", "setup.delete", "setup.get", "physics.choices", "template.apply"] {
        assert!(ids.contains(&id), "{id} missing");
    }
    let mut seen = std::collections::HashSet::new();
    assert!(ids.iter().all(|i| seen.insert(*i)), "command ids are unique");
}

#[test]
fn tunnel_speed_reaches_the_inlet_and_physics_rules_explain_themselves() {
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 22.0})).unwrap();
    let g = execute(&mut s, "setup.get", json!({})).unwrap().json;
    let inlet = &g["setup"]["regions"][0]["boundaries"][0];
    assert_eq!(inlet["name"], "Inlet");
    assert_eq!(inlet["speed"], 22.0);
    assert_eq!(inlet["provenance"]["kind"], "template");

    // turning on a free surface brings gravity (the run is already transient for LBM)
    let r = execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}})).unwrap().json;
    assert_eq!(r["changes"][0]["field"], "gravity", "{r}");
    assert!(r["changes"][0]["reason"].as_str().unwrap().contains("free surface"));
    let c = execute(&mut s, "physics.choices", json!({"name": "Fluid"})).unwrap().json;
    let off = c["choices"].as_array().unwrap().iter().find(|c| c["field"] == "gravity" && c["value"] == "off").unwrap().clone();
    assert_eq!(off["allowed"], false);
    // undo takes it back in one step
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.setup.physics.get(0).unwrap().gravity.is_none());

    // a boundary on a surface that does not exist is an error at its node
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Wing/surface"]})).unwrap();
    let k = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(k["status"]["regions"], "error", "{k}");
}

#[test]
fn lifeboat_template() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    let r = execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap().json;
    assert!(r["notes"][0].as_str().unwrap().contains("could not be read"));
    assert_eq!(r["setup"]["bodies"][0]["name"], "Lifeboat");
    assert_eq!(r["setup"]["bodies"][0]["launch"]["friction"]["source"]["kind"], "auto");
    // switching the speed in the tunnel table does not touch the lifeboat's objects
    execute(&mut s, "case.set", json!({"speed": 3.0})).unwrap();
    assert_eq!(s.case.setup.bodies.len(), 1);
    assert!(s.case.setup.regions.find("Tunnel").is_none());
    execute(&mut s, "case.undo", json!({})).unwrap();
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.setup.regions.find("Tunnel").is_some(), "undo returns to the wind tunnel");
}

/// Every fix a check offers must be a command that exists and accepts its parameters' shape.
#[test]
fn every_fix_is_a_real_command() {
    let ids: Vec<_> = registry().iter().map(|c| c.id).collect();
    let mut cases = vec![];
    let mut a = fluidcraft::case::Case::default();
    a.stopping.0[0].enabled = false;
    a.solver.method = fluidcraft::case::SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
    a.monitors.0[0].reports.push("Gone".into());
    let p = &mut a.setup.physics.0[0];
    p.phases = fluidcraft_case::setup::Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: true };
    p.time = fluidcraft_case::setup::Time::Steady;
    a.setup.regions.0[0].physics = "Nope".into();
    cases.push(a);
    let mut b = fluidcraft::case::Case::default();
    b.stopping.0.clear();
    cases.push(b);
    let mut n = 0;
    for c in &cases {
        let mut synced = c.clone();
        synced.template_inputs = synced.tunnel_opts();
        for i in synced.issues() {
            if let Some(f) = &i.fix {
                n += 1;
                assert!(ids.contains(&f.command.as_str()), "fix of {} uses unknown command {}", i.rule, f.command);
                // and the command accepts the parameters
                let mut s = Session::default();
                s.case = synced.clone();
                execute(&mut s, &f.command, f.params.clone()).unwrap_or_else(|e| panic!("fix of {} failed: {e}", i.rule));
            }
        }
    }
    assert!(n >= 6, "only {n} fixes checked");
}

#[test]
fn auto_values_explain_override_and_reset() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let l = execute(&mut s, "value.list", json!({})).unwrap().json;
    let nodes: Vec<String> = l["values"].as_array().unwrap().iter().map(|v| format!("{}:{}", v["node"].as_str().unwrap(), v["field"].as_str().unwrap())).collect();
    assert!(nodes.contains(&"bodies/Lifeboat/launch:friction".to_string()), "{nodes:?}");
    assert!(nodes.contains(&"panels/Hull panels:size".to_string()), "{nodes:?}");
    let e = execute(&mut s, "value.explain", json!({"node": "bodies/Lifeboat/launch", "field": "handoff_height"})).unwrap().json;
    assert!(e["explain"].as_str().unwrap().contains("automatic") && e["explain"].as_str().unwrap().contains("drop height = 32 m"), "{e}");

    // override with a unit, then it shows as changed and locked
    let r = execute(&mut s, "value.set", json!({"node": "panels/Hull panels", "field": "size", "value": "150 mm"})).unwrap().json;
    assert!((r["value"].as_f64().unwrap() - 0.15).abs() < 1e-12);
    assert_eq!(r["locked"], true);
    assert!(execute(&mut s, "value.set", json!({"node": "panels/Hull panels", "field": "size", "value": "3 s"})).is_err(), "a time is not a length");
    let c = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    assert_eq!(c["values"].as_array().unwrap().len(), 1);
    // reset hands it back
    let r = execute(&mut s, "value.reset", json!({"node": "panels/Hull panels", "field": "size"})).unwrap().json;
    assert_eq!(r["value"], 0.25);
    assert_eq!(r["auto"], true);
    // undo goes back to the user value
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!((s.case.setup.panels.get(0).unwrap().size.value - 0.15).abs() < 1e-12);
    // plain settings are not automatic values
    assert!(execute(&mut s, "value.explain", json!({"node": "bodies/Lifeboat", "field": "mass"})).is_err());
    assert!(execute(&mut s, "value.explain", json!({"node": "bodies/Nope", "field": "mass"})).unwrap_err().message.contains("Nope"));
}

#[test]
fn time_step_is_an_explainable_value() {
    let mut s = Session::default();
    let e = execute(&mut s, "value.explain", json!({"node": "physics/Fluid", "field": "time_step"})).unwrap().json;
    assert_eq!(e["auto"], true);
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": "0.5 ms"})).unwrap();
    assert!((s.case.setup.physics.get(0).unwrap().time_step.value - 5e-4).abs() < 1e-15);
    let r = execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "time_step"})).unwrap().json;
    assert_eq!(r["auto"], true);
}

#[test]
fn the_lifeboat_sea_is_open_with_wave_damping() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let g = execute(&mut s, "setup.get", json!({})).unwrap().json;
    let sea = g["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().find(|b| b["name"] == "Open sea").unwrap().clone();
    assert_eq!((sea["type"].as_str().unwrap(), sea["level"].as_f64().unwrap()), ("calm_sea", 0.0), "{sea}");
    assert_eq!(sea["damping"]["length"]["source"]["kind"], "auto");

    // the damping values are automatic values like any other: explain, override with a unit, reset
    let node = "regions/Sea/Open sea/damping";
    let e = execute(&mut s, "value.explain", json!({"node": node, "field": "length"})).unwrap().json;
    assert!(e["explain"].as_str().unwrap().contains("wavelength"), "{e}");
    execute(&mut s, "value.set", json!({"node": node, "field": "length", "value": "15 m"})).unwrap();
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Open sea").unwrap().damping.as_ref().unwrap().length.value, 15.0);
    execute(&mut s, "value.reset", json!({"node": node, "field": "length"})).unwrap();
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Open sea").unwrap().damping.as_ref().unwrap().length.is_auto());

    // damping on a wall does nothing: a warning whose fix removes it
    execute(&mut s, "boundary.set", json!({"region": "Sea", "name": "Sea floor", "damping": true})).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    let i = c["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "boundary.damping_unused").unwrap().clone();
    execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Sea floor").unwrap().damping.is_none());
}

#[test]
fn the_lifeboat_sea_and_its_mesh_size_themselves() {
    let mut s = Session::default();
    let dir = std::env::temp_dir().join(format!("fluidcraft-sea-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // an 8 m long "hull": the template reads its length
    let hull = dir.join("hull.stl");
    let mut tris = fluidcraft::stl::icosphere([0.0; 3], 1.0, 1);
    for t in &mut tris {
        for v in t.iter_mut() {
            v[0] *= 4.0;
        }
    }
    fluidcraft::stl::write_stl(&hull, &tris).unwrap();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 14000.0, "cg": [0.0, 0.0, 0.0], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert!((m.hull_length - 8.0).abs() < 0.2, "{}", m.hull_length);
    // 10 L + 2 H = 144 m: in the 100–150 m range people use
    assert!((m.domain_length.value - (10.0 * m.hull_length + 64.0)).abs() < 1e-9 && m.domain_length.value > 100.0 && m.domain_length.value < 150.0);
    let node = "regions/Sea/sea_mesh";
    let e = execute(&mut s, "value.explain", json!({"node": node, "field": "domain_length"})).unwrap().json;
    let text = e["explain"].as_str().unwrap();
    assert!(text.contains("hull length") && text.contains("drop height") && text.contains("calm water"), "{e}");

    // the mesh level scales the cells, not the sea
    let standard = m.band_cell.value;
    execute(&mut s, "case.level", json!({"level": "final"})).unwrap();
    let f = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert!((f.band_cell.value - standard / 2.0).abs() < 1e-12 && (f.hull_cell.value - m.hull_cell.value / 2.0).abs() < 1e-12);
    assert_eq!(f.domain_length.value, m.domain_length.value);

    // waves make a bigger sea; a value you set stays
    execute(&mut s, "value.set", json!({"node": node, "field": "domain_depth", "value": "60 m"})).unwrap();
    execute(&mut s, "sea.set", json!({"region": "Sea", "waves": true})).unwrap();
    let w = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert!((w.domain_length.value - 1.5 * m.domain_length.value).abs() < 1e-9);
    assert_eq!(w.domain_depth.value, 60.0);
    assert!(w.band.value > m.band.value);
    // the region's domain follows the plan
    let d = &s.case.setup.regions.get(0).unwrap().domain;
    assert!((d.z_min - 60.0).abs() < 1e-9 && d.unit == fluidcraft_case::setup::DomainUnit::Metres, "{d:?}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_sea_is_drawn_in_the_hand_off_pose_with_a_fine_entry_and_warns_of_large_pitch() {
    let mut s = Session::default();
    let dir = std::env::temp_dir().join(format!("fluidcraft-sea-pose-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let hull = dir.join("hull.stl");
    let mut tris = fluidcraft::stl::icosphere([0.0; 3], 1.0, 1);
    for t in &mut tris {
        for v in t.iter_mut() {
            v[0] *= 4.0;
        }
    }
    fluidcraft::stl::write_stl(&hull, &tris).unwrap();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 14000.0, "cg": [0.0, 0.0, 0.0], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert_eq!(m.pose.value, fluidcraft_case::setup::SeaPose::HandOff);
    assert!((m.entry_radius.value - 0.5 * m.hull_length).abs() < 1e-12);
    assert!((m.entry_cell.value - m.band_cell.value).abs() < 1e-12);
    assert_eq!(m.body_mesh_motion.value, fluidcraft_case::setup::BodyMeshMotion::WholeDomain);
    let node = "regions/Sea/sea_mesh";
    for f in ["pose", "entry_radius", "entry_cell", "body_mesh_motion"] {
        let e = execute(&mut s, "value.explain", json!({"node": node, "field": f})).unwrap().json;
        assert!(e["explain"].as_str().unwrap().contains("automatic"), "{f}: {e}");
    }

    // a 35° ramp: the whole sea would pitch with the boat by more than 15°
    let issues = s.case.setup.issues();
    let w = issues.iter().find(|i| i.rule == "sea.pitch_change").expect("pitch warning");
    assert!(w.message.contains("35°"), "{}", w.message);
    let fix = w.fix.clone().expect("one-click fix");
    execute(&mut s, &fix.command, fix.params).unwrap();
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert_eq!(m.body_mesh_motion.value, fluidcraft_case::setup::BodyMeshMotion::Overset);
    let issues = s.case.setup.issues();
    assert!(!issues.iter().any(|i| i.rule == "sea.pitch_change"));
    // overset needs its hull zone
    execute(&mut s, "value.set", json!({"node": node, "field": "hull_zone", "value": "0 m"})).unwrap();
    let issues = s.case.setup.issues();
    let e = issues.iter().find(|i| i.rule == "motion.overset_needs_hull_zone").expect("hull zone error");
    let fix = e.fix.clone().unwrap();
    execute(&mut s, &fix.command, fix.params).unwrap();
    assert!(!s.case.setup.issues().iter().any(|i| i.rule == "motion.overset_needs_hull_zone"));
    // the sea's cells around the hull zone follow the zone's outer cells
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert!((m.background_cell_at_hull_zone.value - m.hull_zone_outer_cell()).abs() < 1e-12);
    execute(&mut s, "value.set", json!({"node": node, "field": "hull_zone", "value": "6 m"})).unwrap();
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert!((m.background_cell_at_hull_zone.value - m.hull_zone_outer_cell()).abs() < 1e-12, "follows a hull zone you set");
    assert!(m.background_cell_at_hull_zone.value > m.hull_cell.value, "a 6 m zone grows past the hull cell");
    execute(&mut s, "value.set", json!({"node": node, "field": "background_cell_at_hull_zone", "value": "20 m"})).unwrap();
    let issues = s.case.setup.issues();
    let w = issues.iter().find(|i| i.rule == "sea.hull_zone_hand_over").expect("hand-over warning");
    let fix = w.fix.clone().unwrap();
    execute(&mut s, &fix.command, fix.params).unwrap();
    assert!(!s.case.setup.issues().iter().any(|i| i.rule == "sea.hull_zone_hand_over"));
    execute(&mut s, "value.reset", json!({"node": node, "field": "hull_zone"})).unwrap();
    // back to whole-domain by hand; waves choose overset automatically
    execute(&mut s, "value.reset", json!({"node": node, "field": "body_mesh_motion"})).unwrap();
    execute(&mut s, "sea.set", json!({"region": "Sea", "waves": true})).unwrap();
    let m = s.case.setup.regions.get(0).unwrap().sea_mesh.clone().unwrap();
    assert_eq!(m.body_mesh_motion.value, fluidcraft_case::setup::BodyMeshMotion::Overset);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn setup_objects_rename_with_their_references_and_materials_change() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let r = execute(&mut s, "setup.rename", json!({"kind": "body", "name": "Lifeboat", "new_name": "Boat"})).unwrap().json;
    assert_eq!(r["node"], "bodies/Boat");
    assert_eq!(s.case.setup.panels.get(0).unwrap().body, "Boat", "the panels follow their body");
    let r = execute(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Sea", "name": "Top", "new_name": "Sky"})).unwrap().json;
    assert_eq!(r["node"], "regions/Sea/Sky");
    assert_eq!(execute(&mut s, "setup.rename", json!({"kind": "boundary", "name": "Sky", "new_name": "Top"})).unwrap_err().code, "bad_params", "a boundary needs its region");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.find("Top").is_some(), "undo takes a rename back");
    // a built-in material is copied into the case to change it
    let r = execute(&mut s, "material.set", json!({"material": {"name": "Sea water", "density": 1027.0, "viscosity": 1.22e-3}})).unwrap().json;
    assert_eq!(r["node"], "materials/Sea water");
    assert_eq!(s.case.setup.material("Sea water").unwrap().density, 1027.0);
    assert_eq!(execute(&mut s, "material.set", json!({"material": {"name": "Oil", "density": 900.0, "viscosity": 0.1}})).unwrap_err().code, "bad_params");
}
