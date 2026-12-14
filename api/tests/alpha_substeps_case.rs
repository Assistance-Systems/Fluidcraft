// SPDX-License-Identifier: AGPL-3.0-or-later
//! The free surface's alpha sub-steps as a setting of the case. `value.set` on the physics'
//! time stepping takes `{"max_alpha_substeps": N}` and merges it into the free surface's own
//! adaptive steps (their Courant numbers, largest time step and growth stay), locks the time
//! stepping, and says so; the run takes it with the free surface's own limits; the case file
//! keeps it, and a file from before it loads as 1. The `value.set` text names it, and the
//! glossary's entry says where the case sets it.

use fluidcraft::case::Case;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
use fluidcraft_case::setup::{Setup, TimeStepping};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

/// A free-fall lifeboat case: its physics has a free surface, so it steps adaptively by itself.
fn lifeboat() -> Session {
    let mut s = Session::default();
    let inputs = json!({
        "template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2],
        "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0,
    });
    execute(&mut s, "template.apply", json!({ "inputs": inputs })).unwrap();
    s
}

fn node(s: &Session) -> String {
    format!("physics/{}", s.case.setup.physics.iter().next().expect("a physics").name)
}

/// `value.explain` of the physics' time stepping.
fn explain(s: &mut Session) -> Value {
    let node = node(s);
    execute(s, "value.explain", json!({"node": node, "field": "time_stepping"})).unwrap().json
}

fn set(s: &mut Session, value: Value) -> Result<Value, String> {
    let node = node(s);
    execute(s, "value.set", json!({"node": node, "field": "time_stepping", "value": value})).map(|o| o.json).map_err(|e| format!("{e:?}"))
}

/// The time stepping the physics' run takes.
fn stepping(case: &Case) -> TimeStepping {
    case.setup.physics.iter().next().expect("a physics").stepping()
}

/// What a free surface does on its own, with the cap on the alpha sub-steps `n`.
fn own(n: u64) -> Value {
    json!({"type": "adaptive", "target_mean_courant": 0.5, "target_max_courant": 0.5, "min_dt": 0.0, "max_dt": 0.01, "max_change_factor": 1.2, "max_alpha_substeps": n})
}

#[test]
fn the_most_alpha_sub_steps_are_set_in_the_object_form_and_keep_the_free_surfaces_own_steps() {
    let mut s = lifeboat();
    let e = explain(&mut s);
    assert_eq!((e["auto"].as_bool(), e["locked"].as_bool()), (Some(true), Some(false)), "{e}");
    assert_eq!(e["value"], own(1), "a free surface steps adaptively by itself, with no sub-steps: {e}");

    // the object form changes that one value: the Courant numbers 0.5, the largest time step
    // 0.01 s and the growth 1.2 of the free surface stay (the generic adaptive ones are 2, none and 1.2)
    let out = set(&mut s, json!({"max_alpha_substeps": 4})).unwrap();
    assert_eq!(out["value"], own(4), "{out}");
    let e = explain(&mut s);
    assert_eq!((e["auto"].as_bool(), e["locked"].as_bool()), (Some(false), Some(true)), "{e}");
    assert_eq!(e["value"], own(4), "{e}");
    assert!(e["value"]["max_alpha_substeps"].is_u64(), "a whole number, not 4.0: {e}");
    let TimeStepping::Adaptive { target_max_courant, max_dt, max_alpha_substeps, .. } = stepping(&s.case) else { panic!("{:?}", stepping(&s.case)) };
    assert_eq!((target_max_courant, max_dt, max_alpha_substeps), (0.5, 0.01, 4));
    assert!(s.case.setup.physics.iter().next().unwrap().time_stepping.locked, "the run takes the time stepping as yours");

    // another value changes alone too: the sub-steps stay
    set(&mut s, json!({"max_dt": 0.05})).unwrap();
    let mut want = own(4);
    want["max_dt"] = json!(0.05);
    assert_eq!(explain(&mut s)["value"], want);
    // and a larger count keeps the rest
    set(&mut s, json!({"max_alpha_substeps": 16})).unwrap();
    want["max_alpha_substeps"] = json!(16);
    assert_eq!(explain(&mut s)["value"], want);

    // handed back to FluidCraft: the free surface's own steps again, with none
    let node = node(&s);
    execute(&mut s, "value.reset", json!({"node": node, "field": "time_stepping"})).unwrap();
    let e = explain(&mut s);
    assert_eq!((e["auto"].as_bool(), e["locked"].as_bool()), (Some(true), Some(false)), "{e}");
    assert_eq!(e["value"], own(1), "{e}");
}

/// Picking the kind first gives the generic adaptive steps, not the free surface's own: the
/// object form is the way to keep them.
#[test]
fn the_kind_alone_gives_the_generic_adaptive_steps_and_the_object_form_keeps_the_free_surfaces() {
    let mut s = lifeboat();
    set(&mut s, json!("adaptive")).unwrap();
    let e = explain(&mut s);
    assert_eq!(e["value"]["target_max_courant"], 2.0, "{e}");
    assert_eq!(e["value"]["max_dt"], 0.0, "{e}");
    set(&mut s, json!({"max_alpha_substeps": 8})).unwrap();
    let e = explain(&mut s);
    assert_eq!((e["value"]["target_max_courant"].as_f64(), e["value"]["max_alpha_substeps"].as_u64()), (Some(2.0), Some(8)), "{e}");
}

#[test]
fn a_count_that_is_not_a_whole_number_is_refused_and_changes_nothing() {
    let mut s = lifeboat();
    for bad in [json!({"max_alpha_substeps": 2.5}), json!({"max_alpha_substeps": -1}), json!({"max_alpha_substeps": -4.0}), json!({"max_alpha_substeps": "many"})] {
        let e = set(&mut s, bad.clone()).unwrap_err();
        assert!(e.contains("does not fit"), "{bad}: {e}");
        let e = explain(&mut s);
        assert_eq!((e["auto"].as_bool(), e["locked"].as_bool()), (Some(true), Some(false)), "{bad}: nothing changed: {e}");
        assert_eq!(e["value"], own(1), "{bad}: {e}");
    }
}

/// A client that writes 4 as 4.0 (Python's json for a float) sets the count too: a whole number is a
/// whole number, as the text says.
#[test]
fn a_whole_valued_float_is_a_whole_number() {
    let mut s = lifeboat();
    let out = set(&mut s, json!({"max_alpha_substeps": 4.0})).unwrap();
    assert_eq!(out["value"], own(4), "{out}");
    assert!(explain(&mut s)["value"]["max_alpha_substeps"].is_u64());
    // also with the kind in the object, which starts from that kind's values
    let out = set(&mut s, json!({"type": "adaptive", "max_alpha_substeps": 8.0})).unwrap();
    assert_eq!((out["value"]["max_alpha_substeps"].as_u64(), out["value"]["target_max_courant"].as_f64()), (Some(8), Some(2.0)), "{out}");
    // the other numbers stay as they are: a float is a float
    let out = set(&mut s, json!({"target_max_courant": 1.0})).unwrap();
    assert_eq!((out["value"]["max_alpha_substeps"].as_u64(), out["value"]["target_max_courant"].as_f64()), (Some(8), Some(1.0)), "{out}");
}

/// The case file keeps the cap, and one from before it (no such key) loads as 1: no sub-steps.
#[test]
fn the_case_file_keeps_the_cap_and_a_file_without_it_loads_as_one() {
    let mut s = lifeboat();
    set(&mut s, json!({"max_alpha_substeps": 4})).unwrap();
    let text = s.case.to_toml().unwrap();
    assert!(text.contains("max_alpha_substeps = 4"), "{text}");
    let back = Case::from_toml(&text).unwrap();
    assert_eq!(serde_json::to_value(stepping(&back)).unwrap(), own(4));
    assert!(back.setup.physics.iter().next().unwrap().time_stepping.locked);

    // the file as it was written before: its time stepping has no such key
    fn strip(v: &mut toml::Value) -> usize {
        match v {
            toml::Value::Table(t) => usize::from(t.remove("max_alpha_substeps").is_some()) + t.iter_mut().map(|(_, v)| strip(v)).sum::<usize>(),
            toml::Value::Array(a) => a.iter_mut().map(strip).sum(),
            _ => 0,
        }
    }
    let mut file: toml::Value = toml::from_str(&text).unwrap();
    assert!(strip(&mut file) >= 1, "the key is in the file");
    let old = toml::to_string(&file).unwrap();
    assert!(!old.contains("max_alpha_substeps"));
    let old = Case::from_toml(&old).unwrap();
    assert_eq!(serde_json::to_value(stepping(&old)).unwrap(), own(1), "no sub-steps, the rest of the stepping as it was");
    assert!(old.setup.physics.iter().next().unwrap().time_stepping.locked, "still yours");
}

/// An agent finds it: the text of `value.set` and the schema of its value name the key.
#[test]
fn value_set_names_the_alpha_sub_steps() {
    let c = fluidcraft_api::commands::find("value.set").expect("a command");
    assert!(c.summary.contains("max_alpha_substeps"), "{}", c.summary);
    assert!(c.summary.contains("free surface"), "{}", c.summary);
    let schema = c.input_schema().to_string();
    assert!(schema.contains("max_alpha_substeps") && schema.contains("whole number"), "{schema}");
    let t = fluidcraft_api::glossary::lookup("max_alpha_substeps").expect("a glossary entry");
    assert!(t.plain.contains("time_stepping") && t.plain.contains("value.set"), "{}", t.plain);
}

/// What the free-surface run takes from the setup's time stepping: (most alpha sub-steps, largest
/// Courant number, largest time step, growth) of its time-step control, on a plain box mesh.
fn run_control(setup: &Setup, region: &str, physics: &str) -> (usize, f64, f64, f64) {
    let mesh = BlockMesh::new([8, 8, 4], [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Patch)
        .side(3, "domain/y+", PatchKind::Patch)
        .side(4, "domain/z-", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, _) = fluidcraft_fv::vof::case::free_surface_run(setup, region, mesh).unwrap();
    fluidcraft_api::fv::free_surface_limits(setup.physics.by_name(physics), &mut run);
    let c = &run.control;
    (c.max_alpha_substeps, c.max_courant, c.max_dt, c.max_growth)
}

/// The cap set on the case's time stepping, as `value.set` does, reaches the free-surface run's
/// time-step control with the free surface's own limits; 0 counts as 1, and a time stepping left
/// automatic leaves the run's own control as it is.
#[test]
fn the_cap_reaches_the_free_surface_run_with_its_own_limits() {
    let lifeboat = Lifeboat {
        hull: "hull.stl".into(),
        scale: 1.0,
        mass: 14000.0,
        cg: [0.0, 0.0, 6.0],
        inertia: [2e4, 1e5, 1e5],
        drop_height: 20.0,
        ramp_angle: 35f64.to_radians(),
        slide_length: 6.0,
        water: "Sea water".into(),
        hull_length: None,
    };
    let mut setup = free_fall_lifeboat(&lifeboat);
    setup.refresh_auto();
    let region = setup.regions.get(0).expect("a region").clone();
    let node = format!("physics/{}", region.physics);
    let control = |setup: &Setup| run_control(setup, &region.name, &region.physics);
    let set = |v: Value| fluidcraft_api::values::change(&setup, &node, "time_stepping", Some(&v)).unwrap();

    assert_eq!(control(&setup), (1, 0.5, 0.01, 1.2), "automatic: the run's own control");
    // the object form keeps the free surface's own limits
    assert_eq!(control(&set(json!({"max_alpha_substeps": 4}))), (4, 0.5, 0.01, 1.2));
    assert_eq!(control(&set(json!({"max_alpha_substeps": 16, "target_max_courant": 0.3, "max_dt": 0.02, "max_change_factor": 1.1}))), (16, 0.3, 0.02, 1.1));
    // 0 counts as 1
    assert_eq!(control(&set(json!({"max_alpha_substeps": 0}))), (1, 0.5, 0.01, 1.2));
}
