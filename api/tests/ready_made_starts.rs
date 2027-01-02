// SPDX-License-Identifier: AGPL-3.0-or-later
//! The templates that set up more than the flow around a part: the wind on a building, and the
//! cooling of a part that makes heat. What each makes of a few inputs, that nothing of it is against
//! the advice, and that a step that fails leaves the session as it was.

use fluidcraft::case::{Case, ReportKind, Severity, StopKind};
use fluidcraft::model::WindOnBuilding;
use fluidcraft_api::changes::{between, Shape};
use fluidcraft_api::{execute, study, Session};
use fluidcraft_case::resolved::Source;
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::{AxisDirection, BoundaryKind, Domain, HeatSource, Turbulence, STANDARD_GRAVITY};
use fluidcraft_report::study::{Design, Parameter};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// A folder of the test's own with a block of `size` in it, one corner in the origin, as `<name>.stl`. (Two tests that run at
/// the same time may call theirs the same.)
fn block(name: &str, size: [f64; 3]) -> (PathBuf, PathBuf) {
    static MADE: AtomicUsize = AtomicUsize::new(0);
    let dir = std::env::temp_dir().join(format!("fluidcraft-ready-{name}-{}-{}", std::process::id(), MADE.fetch_add(1, Ordering::Relaxed)));
    std::fs::create_dir_all(&dir).unwrap();
    let corner = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 1 { size[a] } else { 0.0 });
    let faces = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    let tris: Vec<[[f64; 3]; 3]> = faces.iter().flat_map(|f| [[f[0], f[1], f[2]], [f[0], f[2], f[3]]].map(|t| t.map(corner))).collect();
    let file = dir.join(format!("{name}.stl"));
    fluidcraft::stl::write_stl(&file, &tris).unwrap();
    (dir, file)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6 * b.abs().max(1.0)
}

/// How large the part is along X, Y and Z, m, and its lowest point.
fn size(s: &Session) -> ([f64; 3], f64) {
    let (lo, hi) = s.part_box().unwrap();
    ([0, 1, 2].map(|a| hi[a] - lo[a]), lo[2])
}

/// What the checks and the advice have against the case.
fn against(s: &Session) -> Vec<String> {
    s.issues().iter().filter(|i| i.severity != Severity::Info).map(|i| format!("{}: {}", i.rule, i.message)).collect()
}

#[test]
fn a_building_stands_on_the_ground_in_a_wind_from_where_it_blows() {
    let (dir, house) = block("house", [8.0, 12.0, 8.0]);
    let mut s = Session::default();
    let made = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_on_building", "part": house, "speed": 12.0, "wind_from": 180.0}}));
    // a wind from the south blows along the drawing's +Y, where the house is 12 m long: it is turned a
    // quarter of a circle to stand that way in the tunnel
    let (across, lowest) = size(&s);
    assert!(close(across[0], 12.0) && close(across[1], 8.0) && close(across[2], 8.0), "{across:?}");
    assert!(lowest.abs() < 1e-9);
    let notes: Vec<&str> = made["notes"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect();
    assert!(notes.iter().any(|n| n.contains("12 m along the wind, 8 m across it and 8 m high")), "{notes:?}");
    assert!(notes.iter().any(|n| n.contains("from the south runs along +X")), "{notes:?}");

    // the room around it, on ground as rough as farmland, and a wind that knows that ground
    let r = s.case.setup.regions.get(0).unwrap();
    assert_eq!(r.domain, WindOnBuilding::domain(across));
    let [long, wide, high] = [0, 1, 2].map(|a| r.domain.metres(across)[a].iter().sum::<f64>() + across[a]);
    assert!(close(long, 194.4) && close(wide, 89.6) && close(high, 48.8), "{long} x {wide} x {high} m");
    let on = |surface: &str| r.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == surface)).unwrap_or_else(|| panic!("nothing on {surface}"));
    assert_eq!(on("domain/z-").name, "Ground");
    let BoundaryKind::Wall { slip, .. } = &on("domain/z-").kind else { panic!("the ground is a wall") };
    assert!(!slip);
    assert!(matches!(on("domain/z-").roughness, Some(WallRoughness::RoughnessLength { length }) if close(length, 0.1)), "{:?}", on("domain/z-").roughness);
    assert_eq!(on("domain/y-").surfaces, ["domain/y-", "domain/y+", "domain/z+"], "the sides and the roof slip past, and are no ground");
    let wind = on("domain/x-").wind.as_ref().expect("a wind that grows with the height");
    assert!(close(wind.roughness_length, 0.1) && close(wind.reference_height, 10.0));
    assert!(close(s.case.tunnel.speed, 12.0));

    // what the wind does to it
    let reports: Vec<&str> = s.case.reports.iter().map(|r| r.name.as_str()).collect();
    for of in ["Drag force", "Drag coefficient", "Overturning moment", "Highest pressure on house", "Strongest suction on house"] {
        assert!(reports.contains(&of), "{of}: {reports:?}");
    }
    assert!(s.case.scenes.iter().any(|c| c.name == "Pressure on house"));
    assert_eq!(against(&s), Vec::<String>::new());

    // one step, for Undo as well
    run(&mut s, "case.undo", json!({}));
    assert!(s.case.tunnel.parts.is_empty() && s.case.setup.regions.get(0).unwrap().boundaries.iter().all(|b| b.name != "Ground"));
    std::fs::remove_dir_all(&dir).ok();
}

/// What a ready-made start can set itself it sets. A button that puts something right is left only for what the file alone tells,
/// such as a part whose surface is one piece, and for what the part's user has to say, such as whether the wind it meets is a car's.
#[test]
fn a_ready_made_start_leaves_nothing_to_put_right() {
    let (dir, part) = block("plain", [4.0, 2.0, 2.0]);
    for (inputs, wanted) in [
        (json!({"template": "wind_tunnel", "part": part}), vec!["bp.reports.split_parts"]),
        (json!({"template": "wind_tunnel", "part": part, "ground": true}), vec!["bp.boundary.wind_profile", "bp.reports.split_parts"]),
        (json!({"template": "wind_on_building", "part": part}), vec!["bp.reports.split_parts"]),
        (json!({"template": "hot_part", "part": part}), vec![]),
        (json!({"template": "hot_part", "part": part, "speed": 0}), vec![]),
    ] {
        let mut s = Session::default();
        run(&mut s, "template.apply", json!({ "inputs": inputs }));
        let issues = s.issues();
        let mut left: Vec<&str> = issues.iter().filter(|i| i.fix.is_some()).map(|i| i.rule.as_str()).collect();
        left.sort();
        assert_eq!(left, wanted, "{inputs}: {:?}", issues.iter().map(|i| &i.message).collect::<Vec<_>>());
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// The wind from elsewhere is the same house turned: what is on the site turns with it and the room
/// round it fits it as it stands then. It is one change, one step to undo, and a study's to try.
#[test]
fn the_wind_can_be_tried_from_every_side() {
    let (dir, house) = block("cabin", [12.0, 8.0, 6.0]);
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "wind_on_building", "part": house}}));
    run(&mut s, "report.add", json!({"report": {"name": "At the door", "type": "probe", "at": [6.0, -1.0, 1.0]}}));
    let from = |s: &mut Session| run(s, "case.get", json!({}))["derived"]["wind_from"].clone();
    assert_eq!(from(&mut s), 270.0);
    let west = s.case.clone();
    let room = |c: &Case| c.setup.regions.get(0).unwrap().domain.clone();
    let place = |c: &Case, report: &str| match c.reports.by_name(report).unwrap().kind {
        ReportKind::Moment { about, .. } => about,
        ReportKind::Probe { at, .. } => at,
        _ => panic!("{report} has no place"),
    };

    // from the south onto the long wall, where the door is
    let made = run(&mut s, "case.set", json!({"wind_from": 180.0}));
    assert_eq!(made["derived"]["wind_from"], 180.0);
    let (now, lowest) = size(&s);
    assert!(close(now[0], 8.0) && close(now[1], 12.0) && close(now[2], 6.0) && lowest.abs() < 1e-9, "{now:?}");
    assert_eq!(room(&s.case), WindOnBuilding::domain(now));
    assert_eq!((place(&s.case, "Overturning moment"), place(&s.case, "At the door")), ([6.0, 4.0, 0.0], [1.0, 4.0, 1.0]));
    let told: Vec<String> = between(&west, &s.case, Shape::Another, &["Overturning moment", "At the door"]).iter().map(|c| c.text()).collect();
    assert_eq!(told, ["Wind from the west → the south"]);
    assert_eq!(against(&s), Vec::<String>::new());
    run(&mut s, "case.undo", json!({}));
    assert_eq!((from(&mut s), &s.case.tunnel.parts), (json!(270.0), &west.tunnel.parts));

    // onto a corner, which makes it wider; a room of your own stays as it is
    run(&mut s, "case.set", json!({"wind_from": 225.0}));
    let (now, _) = size(&s);
    assert!(close(now[0], 20.0 / 2f64.sqrt()) && close(now[1], now[0]), "{now:?}");
    assert_eq!(room(&s.case), WindOnBuilding::domain(now));
    let mine = Domain::part_lengths([4.0, 12.0, 4.0, 4.0, 0.0, 4.0]);
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    run(&mut s, "region.set", json!({"name": region, "domain": mine}));
    run(&mut s, "case.set", json!({"wind_from": 270.0}));
    assert_eq!((room(&s.case), &s.case.tunnel.parts), (mine, &west.tunnel.parts));

    // the four sides of the house are what a study of it starts with
    let inputs = run(&mut s, "study.inputs", json!({}));
    let first = &inputs["inputs"][0];
    assert_eq!((&first["key"], &first["label"], &first["now"]), (&json!("wind_from"), &json!("Wind from"), &json!(270.0)), "{first}");
    assert_eq!(first["try"], json!([0.0, 90.0, 180.0, 270.0]));
    let plan = run(&mut s, "study.plan", json!({"parameters": [{"key": "wind_from", "values": [30, "north-east", 270]}]}));
    let plan = plan["variants"].as_array().unwrap();
    let words: Vec<&str> = plan.iter().filter_map(|v| v["in_words"].as_str()).collect();
    assert_eq!(words, ["Wind from 30°", "Wind from the north-east", "Wind from the west"], "{plan:?}");
    assert!(plan.iter().all(|v| v.get("cannot_run").is_none()) && plan[2]["is_the_case_as_it_is"] == true, "{plan:?}");

    // a study of the wind comfort runs the wind from every direction by itself
    run(&mut s, "wind_comfort.set", json!({}));
    let e = execute(&mut s, "case.set", json!({"wind_from": 90.0})).unwrap_err().message;
    assert!(e.contains("Tools > Wind comfort") && from(&mut s) == 270.0, "{e}");

    // without a wind there is nowhere it comes from, and nothing of what was asked is done
    run(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": house, "speed": 5.0}}));
    assert_eq!(from(&mut s), Value::Null);
    let e = execute(&mut s, "case.set", json!({"speed": 7.0, "wind_from": 90.0})).unwrap_err().message;
    assert!(e.contains("wind profile") && close(s.case.tunnel.speed, 5.0), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_tall_building_is_in_metres_and_a_small_one_drawn_in_millimetres_is_not() {
    for (size_in_the_file, said, metres) in [([30.0, 30.0, 300.0], "m", 300.0), ([8000.0, 12000.0, 6000.0], "mm", 12.0)] {
        let (dir, file) = block(if metres > 100.0 { "tower" } else { "shed" }, size_in_the_file);
        let mut s = Session::default();
        let made = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_on_building", "part": file}}));
        let note = made["notes"][0].as_str().unwrap();
        assert!(note.ends_with(&format!(" is taken to be {said}")), "{note}");
        let (across, _) = size(&s);
        assert!(close(across.iter().copied().fold(0.0, f64::max), metres), "{across:?}");
        // the unit it is told is the one it takes
        let made = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_on_building", "part": file, "scale": 0.01}}));
        assert!(!made["notes"][0].as_str().unwrap().contains("taken to be"), "{}", made["notes"]);
        assert!(close(size(&s).0[0], 0.01 * size_in_the_file[0]));
        std::fs::remove_dir_all(&dir).ok();
    }
}

#[test]
fn the_room_around_a_building_follows_its_height_and_how_wide_it_is() {
    // in heights where that asks for more, else as any part on the ground has it: never so narrow
    // or so short that a blunt building's drag comes out over 6 % too high
    for of in [[12.0, 8.0, 8.0], [40.0, 10.0, 4.0], [10.0, 80.0, 25.0], [20.0, 20.0, 100.0], [10.0, 200.0, 8.0]] {
        let l = fluidcraft_case::setup::part_length(of);
        let lengths = WindOnBuilding::domain(of).sides();
        let [before, behind, left, right, under, above] = lengths.map(|x| x * l);
        let [_, wide, high] = of;
        // in tenths, which read well in the region's panel
        assert!(lengths.iter().all(|x| (10.0 * x - (10.0 * x).round()).abs() < 1e-9), "{of:?}: {lengths:?}");
        assert!(before >= 5.0 * high - 1e-9 && behind >= 15.0 * high - 1e-9 && above >= 5.0 * high - 1e-9 && left >= 5.0 * high - 1e-9, "{of:?}: {lengths:?}");
        assert_eq!((left, under), (right, 0.0));
        let filled = wide * high / ((wide + left + right) * (high + above));
        assert!(filled <= 0.02 + 1e-9, "{of:?} fills {filled}");
        let held_up = fluidcraft_case::room::too_high(wide * high, true, before + 0.5 * of[0], wide * high / filled);
        assert!(held_up < 0.06, "{of:?} has {held_up} more drag in {lengths:?}");
        assert!(before >= 2.0 * l - 1e-9 && behind >= 6.0 * l - 1e-9 && left == above, "{of:?}: {lengths:?}");
    }
}

#[test]
fn a_hot_part_makes_its_heat_and_the_run_waits_for_its_temperature() {
    let (dir, file) = block("sink", [40.0, 40.0, 20.0]);
    let mut s = Session::default();
    let made = run(&mut s, "template.apply", json!({"inputs": {"template": "hot_part", "part": file, "heat": 15.0, "material": "Copper", "speed": 3.0, "temperature": 303.15}}));
    let turn = "sink is 0.04 m along the flow, 0.04 m across it and 0.02 m high; turn the part when it should meet the flow another way";
    assert_eq!(made["notes"], json!(["the unit of sink.stl is taken to be mm", turn]));
    assert!(close(size(&s).0[0], 0.04));
    let solid = s.case.setup.solids.iter().next().expect("the part is a solid");
    assert_eq!((solid.name.as_str(), solid.material.as_str()), ("sink", "Copper"));
    assert!(matches!(solid.heat_source, Some(HeatSource::Total { value }) if close(value, 15.0)), "{:?}", solid.heat_source);
    assert!(close(s.case.tunnel.speed, 3.0));

    // the air comes in as warm as it was said to be, and that is where the part starts
    let shown = run(&mut s, "case.get", json!({}));
    let text = shown.to_string();
    assert!(text.contains("303.15"), "{text}");

    // the answer is how hot it gets, in degrees people read, and the run is over when that has settled
    let answer = s.case.headline_report().expect("an answer");
    assert_eq!((answer.name.as_str(), answer.display_unit.as_deref()), ("Highest temperature of sink", Some("°C")));
    let watched: Vec<&str> = s.case.stopping.iter().filter_map(|c| c.kind.report()).collect();
    assert_eq!(watched, ["Highest temperature of sink"]);
    assert!(s.case.scenes.iter().any(|c| c.name == "Temperature on sink"));
    // the first plot shows it settle
    let plot = s.case.monitors.get(0).unwrap();
    assert_eq!((plot.name.as_str(), &plot.reports[..]), ("Temperature monitor", &["Highest temperature of sink".to_string()][..]));
    assert_eq!(against(&s), Vec::<String>::new());
    std::fs::remove_dir_all(&dir).ok();
}

/// Nothing blows on a part that cools in still air: the box round it is open, the air rises by the part's warmth, and what that
/// weighs on the part is no answer.
#[test]
fn a_hot_part_cools_in_still_air() {
    let (dir, file) = block("plate", [10.0, 150.0, 150.0]);
    let mut s = Session::default();
    let made = run(&mut s, "template.apply", json!({"inputs": {"template": "hot_part", "part": file, "speed": 0}}));
    let stands = "plate is 0.01 m along X, 0.15 m along Y and 0.15 m high, along Z; nothing blows, and what its warmth sets in motion rises along +Z and leaves through the top of the box: turn the part when it should stand another way";
    assert_eq!(made["notes"][1], stands);
    let physics = |s: &Session| s.case.setup.physics.get(0).unwrap().clone();
    let p = physics(&s);
    assert!(p.gravity == Some(STANDARD_GRAVITY) && p.energy.as_ref().is_some_and(|e| e.buoyancy), "{p:?}");
    let kinds = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.clone(), b.kind.type_of().id(), b.surfaces.len())).collect::<Vec<_>>();
    let open = [("Open sides".to_string(), "total_pressure_inlet", 5), ("Open top".into(), "outlet", 1), ("Part surface".into(), "wall", 1)];
    assert_eq!(kinds(&s), open);
    let names = |s: &Session| (s.case.reports.iter().map(|r| r.name.clone()).collect::<Vec<_>>(), s.case.monitors.iter().map(|m| m.name.clone()).collect::<Vec<_>>());
    let (reports, plots) = names(&s);
    assert_eq!(reports, ["Highest temperature of plate"]);
    assert!(plots[0] == "Temperature monitor" && !plots.iter().any(|n| n.contains("Drag") || n.contains("Force")), "{plots:?}");
    assert_eq!(s.case.headline_report().map(|r| r.name.as_str()), Some("Highest temperature of plate"));
    // the run shows how warm the air is in the section that it rises in
    let shown = |s: &Session| fluidcraft_api::scenes::live_scene(&s.case, s.part.as_ref().map(|p| p.size)).unwrap().name.clone();
    assert_eq!(shown(&s), "Temperature, Y section");

    // the air gets to some 0.4 m/s, upwards, and stays laminar along so low a part
    assert!((0.3..0.5).contains(&s.case.tunnel.speed), "{} m/s", s.case.tunnel.speed);
    let rule = |s: &Session| match &physics(s).turbulence_choice.unwrap().source {
        Source::Auto { rule, .. } => rule.clone(),
        Source::User => "yours".into(),
    };
    assert_eq!((p.turbulence, rule(&s).as_str()), (Turbulence::Laminar, "physics.turbulence.rising"));
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    assert_eq!(plan.wake.direction.value, AxisDirection::PlusZ);
    // in still air a part loses about as much by radiation as to the air, and a run leaves that out: this alone is told
    let told = against(&s);
    assert!(
        matches!(&told[..], [one] if one.starts_with("bp.cht.radiation_left_out: the flow alone would leave solid \"plate\" at about 328 K, but it also radiates")),
        "{told:?}"
    );

    // a heater as high as a man, and it does not
    let (tall, heater) = block("heater", [0.1, 1.0, 1.8]);
    let mut t = Session::default();
    run(&mut t, "template.apply", json!({"inputs": {"template": "hot_part", "part": heater, "speed": 0, "heat": 1000}}));
    assert_eq!((physics(&t).turbulence, rule(&t).as_str()), (Turbulence::KOmegaSst, "physics.turbulence.rising"));

    // an outlet that lets air back in gives it a speed for nothing, and a stream of its own grows: the advice says so, and its
    // button opens the box as it was
    let asked = |s: &Session| s.issues().into_iter().find(|i| i.rule == "bp.heat.open_sides");
    assert!(asked(&s).is_none());
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Open sides", "type": "outlet"}));
    let i = asked(&s).expect("the advice");
    assert!(i.message.starts_with("nothing blows here, and \"Open sides\" lets fluid back in for nothing: "), "{}", i.message);
    let fix = i.fix.unwrap();
    run(&mut s, &fix.command, fix.params);
    assert_eq!(kinds(&s), open);
    assert!(asked(&s).is_none());

    // a fan is set before one side: it blows again, and so the part has a drag
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Open sides", "surface": "domain/x-", "type": "inlet"}));
    let (reports, _) = names(&s);
    assert!(reports.contains(&"Drag coefficient".to_string()) && reports.contains(&"Highest temperature of plate".to_string()), "{reports:?}");
    assert_eq!((rule(&s).as_str(), shown(&s).as_str()), ("physics.turbulence.regime", "Temperature on plate"));
    for d in [dir, tall] {
        std::fs::remove_dir_all(&d).ok();
    }
}

/// Warm fluid rises only where there is gravity, so buoyancy brings that with it, and says so. In a flow as slow as a draught the
/// advice asks for it.
#[test]
fn buoyancy_brings_gravity_with_it() {
    let (dir, file) = block("plate", [10.0, 150.0, 150.0]);
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "hot_part", "part": file, "speed": 0.05}}));
    let asked = |s: &Session| s.issues().into_iter().find(|i| i.rule == "bp.heat.buoyancy_off");
    let i = asked(&s).expect("the advice");
    assert!(i.message.contains("the flow is slow, 0.05 m/s, and what is about ") && i.message.contains(" K warmer rises through it by itself"), "{}", i.message);
    let fix = i.fix.unwrap();
    let done = run(&mut s, &fix.command, fix.params);
    assert_eq!(done["changes"], json!([{"field": "gravity", "value": "9.81 m/s² down", "reason": "warm fluid rises only where there is gravity"}]));
    let p = s.case.setup.physics.get(0).unwrap();
    assert!(p.gravity == Some(STANDARD_GRAVITY) && p.energy.as_ref().is_some_and(|e| e.buoyancy) && asked(&s).is_none());
    assert!(against(&s).iter().all(|t| t.starts_with("bp.cht.radiation_left_out: ")), "{:?}", against(&s));

    // a gravity of your own stays, and one that you take away after stays away
    run(&mut s, "physics.set", json!({"name": "Fluid", "gravity": [0.0, 9.0, 0.0]}));
    let on = |t: f64| json!({"physics": "Fluid", "energy": {"initial_temperature": t, "buoyancy": true}});
    assert!(run(&mut s, "energy.set", on(300.0))["changes"].as_array().is_none_or(|c| c.is_empty()));
    assert_eq!(s.case.setup.physics.get(0).unwrap().gravity, Some([0.0, 9.0, 0.0]));

    // a fan's stream blows it away
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "hot_part", "part": file, "speed": 5.0}}));
    assert!(asked(&s).is_none());
    std::fs::remove_dir_all(&dir).ok();
}

/// What a hot part gives off is as much what its case is about as the speed of the air, so a study offers it beside the speed,
/// with its unit, and each of its variants is the case with another heat.
#[test]
fn a_study_varies_the_heat_of_a_hot_part() {
    const HEAT: &str = "solids/hot/heat_source.value";
    let (dir, file) = block("hot", [40.0, 40.0, 20.0]);
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "hot_part", "part": file, "heat": 15.0, "speed": 3.0}}));
    let all = run(&mut s, "study.inputs", json!({}))["inputs"].as_array().unwrap().clone();
    let told = |i: &Value| ["key", "label", "unit", "group"].map(|k| i[k].as_str().unwrap_or_default().to_string());
    let first: Vec<[String; 4]> = all.iter().take(3).map(told).collect();
    assert_eq!(first, [["speed", "Inlet speed", "m/s", ""], [HEAT, "hot: heat made", "W", ""], ["fidelity", "Fidelity", "", ""]]);
    assert_eq!((&all[1]["now"], &all[1]["try"]), (&json!(15.0), &json!([12.0, 15.0, 18.0])));
    let of = |k: &str| all.iter().find(|i| i["key"] == k).map(told);
    let conductivity = "solids/hot/properties.value.conductivity";
    assert_eq!(of(conductivity).unwrap()[1..], ["hot: thermal conductivity", "W/(m·K)", "hot"]);
    let names: Vec<&str> = all.iter().filter_map(|i| i["label"].as_str()).collect();
    for name in ["Air: specific heat", "Air: constant of Sutherland's law, in K", "Fluid: turbulent Prandtl number", "Automated mesh: spread angle, in degrees"] {
        assert!(names.contains(&name), "{name} in {names:?}");
    }
    // a steady flow says nothing of what the part stores, nor of where it starts
    let solids: Vec<&str> = all.iter().filter_map(|i| i["key"].as_str()).filter(|k| k.starts_with("solids/")).collect();
    assert_eq!(solids, [HEAT, conductivity]);

    let of_study = |s: &Session, key: &str, values: Value| {
        let mut params: Vec<Parameter> = serde_json::from_value(json!([{"key": key, "values": values}])).unwrap();
        let variants = study::plan(&mut params, Design::Full, s).unwrap();
        let cases: Vec<Case> = variants.iter().map(|v| study::variant_session(s, &params, v).unwrap().case.clone()).collect();
        (variants.iter().map(|v| study::words(v, &params)).collect::<Vec<_>>(), cases)
    };
    let (words, cases) = of_study(&s, HEAT, json!(["10 W", "0.02 kW"]));
    assert_eq!(words, ["hot: heat made 10 W", "hot: heat made 20 W"]);
    let heats: Vec<Option<HeatSource>> = cases.iter().map(|c| c.setup.solids.get(0).unwrap().heat_source).collect();
    assert_eq!(heats, [Some(HeatSource::Total { value: 10.0 }), Some(HeatSource::Total { value: 20.0 })]);
    let (_, cases) = of_study(&s, conductivity, json!([50.0]));
    let made_of = &cases[0].setup.solids.get(0).unwrap().properties;
    assert_eq!((made_of.value.conductivity, made_of.locked), (50.0, true));
    assert!(cases[0].bindings.is_empty(), "the number stays by itself");

    // what is given off in each cubic metre is another thing, and is offered as such where the case has that
    let e = execute(&mut s, "study.plan", json!({"parameters": [{"key": HEAT, "values": ["5e5 W/m³"]}]})).unwrap_err().to_string();
    assert!(e.contains(" = 5e5 W/m³: a power per volume was typed, a power is expected (in W)"), "{e}");
    run(&mut s, "solid.heat_source", json!({"name": "hot", "heat_source": {"type": "per_volume", "value": 5e5}}));
    let all = run(&mut s, "study.inputs", json!({}))["inputs"].as_array().unwrap().clone();
    assert_eq!(told(&all[1]), [HEAT, "hot: heat made per volume", "W/m³", ""]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_start_that_cannot_be_made_leaves_the_session_as_it_was() {
    let (dir, file) = block("post", [0.2, 0.2, 0.4]);
    let mut s = Session::default();
    s.case = Case::starting(Default::default());
    run(&mut s, "geometry.import", json!({"path": file, "unit": "m"}));
    run(&mut s, "case.save", json!({"path": dir.join("mine.fluidcraft.toml")}));
    let (before, path) = (s.case.clone(), s.case_path.clone());
    let flat = {
        let f = dir.join("flat.stl");
        fluidcraft::stl::write_stl(&f, &[[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]]).unwrap();
        f
    };
    let missing: &Path = Path::new("no such file.stl");
    for (inputs, says) in [
        (json!({"template": "hot_part", "part": file, "material": "Cheese"}), "Aluminium"),
        (json!({"template": "hot_part", "part": file, "fluid": "Honey"}), "Sea water"),
        (json!({"template": "hot_part", "part": file, "heat": -3.0}), "heat"),
        (json!({"template": "hot_part", "part": missing}), "no such file"),
        (json!({"template": "wind_on_building", "part": missing}), "no such file"),
        (json!({"template": "wind_on_building", "part": flat}), "no volume"),
        (json!({"template": "wind_on_building", "part": file, "scale": 7.0}), "0.001 (mm)"),
        (json!({"template": "wind_on_building", "part": file, "land": "moon"}), "farmland"),
    ] {
        let e = execute(&mut s, "template.apply", json!({ "inputs": inputs })).expect_err(&inputs.to_string());
        assert!(e.message.contains(says), "{inputs}: {}", e.message);
        assert!(s.case == before && s.case_path == path, "{inputs} changed the case");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// What the run is watched for to end it, and how closely.
fn watched(s: &Session) -> Vec<(String, f64)> {
    s.case.stopping.iter().filter_map(|c| if let StopKind::Asymptotic { report, tolerance, .. } = &c.kind { Some((report.clone(), *tolerance)) } else { None }).collect()
}

#[test]
fn a_run_ends_on_the_temperature_as_long_as_a_part_makes_heat() {
    let (dir, file) = block("chip", [20.0, 20.0, 10.0]);
    let mut s = Session::default();
    s.case = Case::starting(Default::default());
    run(&mut s, "geometry.import", json!({"path": file, "unit": "mm"}));
    run(&mut s, "case.level", json!({"level": "draft"}));
    let on = |report: &str, tolerance: f64| vec![(report.to_string(), tolerance)];
    assert_eq!(watched(&s), on("Drag coefficient", 0.01));
    let physics = s.case.setup.physics.get(0).unwrap().name.clone();
    run(&mut s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}}));
    run(&mut s, "solid.add", json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "Part"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}}}));
    // a part that makes heat, and nobody has asked how hot it gets yet
    assert_eq!(watched(&s), on("Drag coefficient", 0.01));
    run(&mut s, "report.add", json!({"report": {"name": "Hottest", "type": "volume", "statistic": "maximum", "field": "Temperature", "parts": ["Chip"]}}));
    assert_eq!(watched(&s), on("Hottest", 0.01));
    // under another name, and at another fidelity
    run(&mut s, "object.rename", json!({"kind": "report", "name": "Hottest", "new_name": "Chip temperature"}));
    assert_eq!(watched(&s), on("Chip temperature", 0.01));
    run(&mut s, "case.level", json!({"level": "standard"}));
    assert_eq!(watched(&s), on("Chip temperature", 0.005));
    // without heat the run is made for the flow again, and with it once more for the part
    run(&mut s, "solid.heat_source", json!({"name": "Chip", "heat_source": null}));
    assert_eq!(watched(&s), on("Drag coefficient", 0.005));
    run(&mut s, "solid.heat_source", json!({"name": "Chip", "heat_source": {"type": "total", "value": 5.0}}));
    assert_eq!(watched(&s), on("Chip temperature", 0.005));
    // so it is when the report goes, and each is one step for Undo
    run(&mut s, "object.delete", json!({"kind": "report", "name": "Chip temperature"}));
    assert_eq!(watched(&s), on("Drag coefficient", 0.005));
    run(&mut s, "case.undo", json!({}));
    assert_eq!(watched(&s), on("Chip temperature", 0.005));
    // a criterion you changed stays where you put it
    let mine = s.case.stopping.iter().find(|c| c.kind.report().is_some()).unwrap().name.clone();
    run(&mut s, "object.patch", json!({"kind": "stop", "name": mine, "path": "/tolerance", "value": 0.002}));
    run(&mut s, "solid.heat_source", json!({"name": "Chip", "heat_source": null}));
    assert_eq!(watched(&s), on("Chip temperature", 0.002));
    std::fs::remove_dir_all(&dir).ok();
}
