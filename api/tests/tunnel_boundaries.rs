//! A wind tunnel's boundaries are yours, as in STAR-CCM+: rename them, change their type, split
//! one into a boundary per surface and combine them again, through the command layer that Studio's
//! tree and an agent both use. The lattice solver follows what you made.

use fluidcraft::solver::Face;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn names(s: &Session) -> Vec<String> {
    s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect()
}

fn inlet_speed(g: &Value, name: &str) -> f64 {
    let b = g["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().find(|b| b["name"] == name).unwrap().clone();
    b["speed"].as_f64().unwrap()
}

#[test]
fn a_wind_tunnels_boundaries_are_yours_to_name_type_split_and_combine() {
    let mut s = Session::default();
    let ok = |s: &mut Session, id: &str, p: Value| execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json;

    // rename the inlet: it is still the tunnel's inlet
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": "Inlet", "new_name": "Upstream"}));
    // its speed is the tunnel's: set it on the boundary, and the tunnel's speed follows
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Upstream", "kind": {"type": "inlet", "speed": 7.0, "direction": [1.0, 0.0, 0.0]}}));
    assert_eq!(s.case.tunnel.speed, 7.0);
    // and the other way round, with no conflict to report
    let r = ok(&mut s, "case.set", json!({"speed": 9.0}));
    assert!(r["conflicts"].as_array().is_none_or(|c| c.is_empty()), "{r}");
    assert_eq!(inlet_speed(&ok(&mut s, "setup.get", json!({})), "Upstream"), 9.0);

    // split the sides into one boundary per side, and make the top an outlet
    let r = ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    assert_eq!(r["node"], "regions/Tunnel/Tunnel sides \u{2212}Y", "{r}");
    assert_eq!(names(&s), ["Upstream", "Outlet", "Tunnel sides \u{2212}Y", "Tunnel sides +Y", "Tunnel sides \u{2212}Z", "Tunnel sides +Z", "Part surface"]);
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides +Z", "kind": {"type": "outlet", "pressure": 0.0}}));
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": "Tunnel sides +Z", "new_name": "Roof vent"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "kind": {"type": "wall", "slip": false}}));

    // the lattice solver takes the boundaries as they are now
    let faces = s.case.tunnel_opts().faces.expect("the tunnel's faces come from its boundaries");
    assert_eq!(faces.kinds, [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Symmetry], [Face::Wall, Face::Pressure]]);
    // the case is still a wind tunnel, shown in its own tree, and runs
    assert!(!fluidcraft_api::setupedit::is_setup_case(&s.case.setup));
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());

    // combine the three slip sides again; the first keeps its settings and takes their surfaces
    let r = ok(&mut s, "boundary.merge", json!({"region": "Tunnel", "names": ["Tunnel sides \u{2212}Y", "Tunnel sides +Y"]}));
    assert_eq!(r["node"], "regions/Tunnel/Tunnel sides \u{2212}Y");
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": "Tunnel sides \u{2212}Y", "new_name": "Walls"}));
    assert_eq!(names(&s), ["Upstream", "Outlet", "Walls", "Tunnel sides \u{2212}Z", "Roof vent", "Part surface"]);
    let walls = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Walls").unwrap().surfaces.clone();
    assert_eq!(walls, ["domain/y-", "domain/y+"]);

    // every step undoes, one at a time
    ok(&mut s, "case.undo", json!({}));
    ok(&mut s, "case.undo", json!({}));
    assert!(names(&s).contains(&"Tunnel sides +Y".to_string()), "{:?}", names(&s));

    // a split of a boundary on one surface says why it cannot
    let e = execute(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Upstream"})).unwrap_err();
    assert!(format!("{e:?}").contains("two or more"), "{e:?}");
}

/// Types the lattice solver does not have block a lattice run, at the boundary, with the fix.
#[test]
fn the_lattice_says_which_boundaries_it_cannot_do() {
    let mut s = Session::default();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "calm_sea", "level": 0.0, "pressure": 0.0}})).unwrap();
    let i = s.case.issues().into_iter().find(|i| i.rule == "lbm.boundary_unsupported").expect("flagged");
    assert!(i.is_error());
    assert_eq!(i.node.0, "regions/Tunnel/Outlet");
    let fix = i.fix.expect("a fix");
    assert_eq!(fix.command, "solver.set");
}

/// Copy conditions from one boundary to others, as STAR-CCM+'s copy and paste of boundary
/// conditions: the targets keep their names and surfaces, and it is one undo step.
#[test]
fn a_boundarys_conditions_copy_onto_others_and_undo() {
    let mut s = Session::default();
    execute(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"})).unwrap();
    let top = |s: &mut Session| {
        let g = execute(s, "setup.get", json!({})).unwrap().json;
        g["setup"]["regions"][0]["boundaries"].as_array().unwrap().iter().find(|b| b["name"] == "Tunnel sides +Z").unwrap().clone()
    };
    let before = top(&mut s);
    let r = execute(&mut s, "boundary.copy_conditions", json!({"region": "Tunnel", "from": "Outlet", "to": ["Tunnel sides +Z"]})).unwrap().json;
    assert_eq!(r["node"], "regions/Tunnel/Tunnel sides +Z", "{r}");
    let after = top(&mut s);
    assert_eq!(after["type"], "outlet", "{after}");
    assert_eq!(after["surfaces"], json!(["domain/z+"]));
    let faces = s.case.tunnel_opts().faces.unwrap();
    assert_eq!(faces.kinds[2], [Face::Symmetry, Face::Pressure], "the lattice takes the copied outlet");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(top(&mut s), before, "one undo step");
    let e = execute(&mut s, "boundary.copy_conditions", json!({"region": "Tunnel", "from": "Outlet", "to": ["Outlet"]})).unwrap_err();
    assert!(format!("{e:?}").contains("come from"), "{e:?}");
}
