//! Values of the case's objects that follow a rule of FluidCraft's until you set them, as
//! `value.list` rows that `value.set`, `value.reset` and `value.explain` take: a region's domain
//! sides, a coefficient's reference values, and the settings of stopping criteria FluidCraft
//! suggests.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn row(s: &mut Session, node: &str, field: &str) -> Value {
    let all = execute(s, "value.list", json!({})).unwrap().json;
    all["values"].as_array().unwrap().iter().find(|r| r["node"] == node && r["field"] == field).cloned().unwrap_or_else(|| panic!("no row {node} {field}"))
}

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {e}")).json
}

#[test]
fn a_domain_side_is_automatic_until_you_set_it() {
    let mut s = Session::default();
    for f in ["domain.x_min", "domain.x_max", "domain.y_min", "domain.y_max", "domain.z_min", "domain.z_max"] {
        let r = row(&mut s, "regions/Tunnel", f);
        assert_eq!((r["auto"].clone(), r["unit"].clone()), (json!(true), json!("part lengths")), "{r}");
        assert!(r["explain"].as_str().unwrap().contains("each solver sizes the domain itself"), "{r}");
    }
    assert_eq!(row(&mut s, "regions/Tunnel", "domain.x_max")["value"], 6.0);
    // one side of your own: the others keep their lengths, all six are yours
    let r = ok(&mut s, "value.set", json!({"node": "regions/Tunnel", "field": "domain.x_max", "value": 8}));
    assert_eq!((r["value"].clone(), r["auto"].clone()), (json!(8.0), json!(false)), "{r}");
    assert!(!s.case.setup.regions.get(0).unwrap().domain.automatic);
    assert_eq!(row(&mut s, "regions/Tunnel", "domain.y_min")["value"], 2.0);
    assert!(row(&mut s, "regions/Tunnel", "domain.y_min")["explain"].as_str().unwrap().contains("set by you"));
    let yours = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    assert_eq!(yours["values"].as_array().unwrap().iter().filter(|r| r["node"] == "regions/Tunnel").count(), 6, "{yours}");
    // Reset: each solver sizes it again; one undo takes it back
    ok(&mut s, "value.reset", json!({"node": "regions/Tunnel", "field": "domain.z_min"}));
    assert!(s.case.setup.regions.get(0).unwrap().domain.automatic);
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(s.case.setup.regions.get(0).unwrap().domain.x_max, 8.0);
    let e = execute(&mut s, "value.set", json!({"node": "regions/Tunnel", "field": "domain.x_min", "value": -1})).unwrap_err();
    assert!(e.message.contains("0 or more"), "{e}");
    let e = ok(&mut s, "value.explain", json!({"node": "regions/Tunnel", "field": "domain.x_min"}));
    assert_eq!(e["auto"], false);
}

#[test]
fn a_coefficients_reference_values_follow_the_case_until_you_set_them() {
    let mut s = Session::default();
    for f in ["reference_area", "reference_speed", "reference_density"] {
        let r = row(&mut s, "reports/Drag coefficient", f);
        assert_eq!(r["auto"], true, "{r}");
    }
    let speed = row(&mut s, "reports/Drag coefficient", "reference_speed");
    assert!(speed["explain"].as_str().unwrap().contains("the inlet's speed"), "{speed}");
    // a force report has none
    let all = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(!all["values"].as_array().unwrap().iter().any(|r| r["node"] == "reports/Drag force"));
    // a speed of your own, typed with its unit
    let r = ok(&mut s, "value.set", json!({"node": "reports/Drag coefficient", "field": "reference_speed", "value": "72 km/h"}));
    assert_eq!((r["value"].clone(), r["auto"].clone()), (json!(20.0), json!(false)), "{r}");
    let r = ok(&mut s, "value.set", json!({"node": "reports/Drag coefficient", "field": "reference_area", "value": 0.5}));
    assert_eq!((r["value"].clone(), r["auto"].clone()), (json!(0.5), json!(false)), "{r}");
    ok(&mut s, "value.reset", json!({"node": "reports/Drag coefficient", "field": "reference_speed"}));
    assert_eq!(row(&mut s, "reports/Drag coefficient", "reference_speed")["auto"], true);
    assert_eq!(row(&mut s, "reports/Drag coefficient", "reference_area")["auto"], false);
    let e = execute(&mut s, "value.set", json!({"node": "reports/Drag coefficient", "field": "reference_length", "value": 1})).unwrap_err();
    assert!(e.message.contains("only a moment coefficient"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": "reports/Drag coefficient", "field": "reference_density", "value": 0})).unwrap_err();
    assert!(e.message.contains("above 0"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": "reports/Lift", "field": "reference_speed", "value": 3})).unwrap_err();
    assert!(e.message.contains("there is no report \"Lift\""), "{e}");
    let e = execute(&mut s, "value.explain", json!({"node": "reports/Lift", "field": "reference_speed"})).unwrap_err();
    assert!(e.message.contains("there is no report \"Lift\""), "{e}");
}

#[test]
fn stopping_criteria_take_fluidcrafts_suggestion_back() {
    let mut s = Session::default();
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Converged", "type": "asymptotic", "report": "Drag coefficient"}}));
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Residuals", "type": "residual", "below": 1e-5}}));
    let t = row(&mut s, "stopping/Converged", "tolerance");
    assert_eq!(t["auto"], true, "{t}");
    assert!(t["explain"].as_str().unwrap().contains("FluidCraft's suggestion"), "{t}");
    assert_eq!(t["keep"], false, "a suggestion is not kept as yours unchanged");
    for f in ["window", "start"] {
        assert_eq!(row(&mut s, "stopping/Converged", f)["auto"], true, "{f}");
    }
    let suggested = t["value"].as_f64().unwrap();
    let r = ok(&mut s, "value.set", json!({"node": "stopping/Converged", "field": "tolerance", "value": 0.05}));
    assert_eq!((r["value"].clone(), r["auto"].clone()), (json!(0.05), json!(false)), "{r}");
    ok(&mut s, "value.reset", json!({"node": "stopping/Converged", "field": "tolerance"}));
    assert_eq!(row(&mut s, "stopping/Converged", "tolerance")["value"].as_f64(), Some(suggested));
    // a residual limit: 1e-5 is the suggestion
    assert_eq!(row(&mut s, "stopping/Residuals", "below")["auto"], true);
    ok(&mut s, "value.set", json!({"node": "stopping/Residuals", "field": "below", "value": 1e-6}));
    assert_eq!(row(&mut s, "stopping/Residuals", "below")["auto"], false);
    let yours = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    assert!(yours["values"].as_array().unwrap().iter().any(|r| r["node"] == "stopping/Residuals"), "{yours}");
    ok(&mut s, "value.reset", json!({"node": "stopping/Residuals", "field": "below"}));
    assert_eq!(row(&mut s, "stopping/Residuals", "below")["value"], 1e-5);
    // a criterion with no suggestion of FluidCraft's
    let e = execute(&mut s, "value.set", json!({"node": "stopping/Residuals", "field": "tolerance", "value": 1})).unwrap_err();
    assert!(e.message.contains("no value \"tolerance\""), "{e}");
    let e = execute(&mut s, "value.reset", json!({"node": "stopping/Gone", "field": "below"})).unwrap_err();
    assert!(e.message.contains("there is no stopping criterion \"Gone\""), "{e}");
}

/// How closely the drag settles at a fidelity is the fidelity's, and not a setting of yours.
#[test]
fn a_fidelity_has_its_own_suggestion_for_when_the_drag_has_settled() {
    let mut s = Session::default();
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 10.0}}));
    let stop = |s: &Session| {
        s.case.stopping.iter().find(|c| matches!(&c.kind, fluidcraft::case::StopKind::Asymptotic { .. })).map(|c| format!("stopping/{}", c.name)).expect("a criterion on the drag")
    };
    let yours = |s: &mut Session| {
        execute(s, "value.list", json!({"changed_only": true})).unwrap().json["values"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["node"].as_str().unwrap().starts_with("stopping/"))
            .count()
    };
    for (level, within) in [("draft", 0.01), ("standard", 0.005), ("final", 0.002)] {
        ok(&mut s, "case.level", json!({"level": level}));
        let node = stop(&s);
        let t = row(&mut s, &node, "tolerance");
        assert_eq!((t["value"].as_f64(), t["auto"].clone()), (Some(within), json!(true)), "{t}");
        assert!(t["explain"].as_str().unwrap().to_lowercase().contains(&format!("at {level} a steady run's report settles within {} %", within * 100.0)), "{t}");
        assert_eq!(yours(&mut s), 0);
        // one of your own, and back to the fidelity's
        ok(&mut s, "value.set", json!({"node": node, "field": "tolerance", "value": 0.03}));
        assert_eq!((row(&mut s, &node, "tolerance")["auto"].clone(), yours(&mut s)), (json!(false), 1));
        ok(&mut s, "value.reset", json!({"node": node, "field": "tolerance"}));
        assert_eq!(row(&mut s, &node, "tolerance")["value"].as_f64(), Some(within));
    }
    // at Standard, what is suggested for any case is not yours either: older cases have it
    ok(&mut s, "case.level", json!({"level": "standard"}));
    let node = stop(&s);
    ok(&mut s, "value.set", json!({"node": node, "field": "tolerance", "value": 0.002}));
    assert_eq!(row(&mut s, &node, "tolerance")["auto"], true);
}
