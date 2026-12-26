//! A lifeboat drop on overset meshes through the run engine: `body_mesh_motion = overset`
//! meshes the sea and the hull zone from the sea plan, couples the hull zone to the free body,
//! and runs (here a few steps of the fall, on a coarse plan).

use fluidcraft::case::{StopCriterion, StopKind};
use fluidcraft_api::fv::{run, FvJob};
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::results::{read_panels, RunManifest, RunWriter};
use serde_json::json;
use std::cell::RefCell;
use std::path::Path;

/// A session with the lifeboat template on a coarse overset sea plan, its hull in `dir`.
fn overset_session(dir: &std::path::Path) -> Session {
    sea_session(dir, "overset")
}

/// A session with the lifeboat template on a coarse sea plan with body mesh motion `motion`.
fn sea_session(dir: &std::path::Path, motion: &str) -> Session {
    let mut s = Session::default();
    let hull = dir.join("hull.stl");
    // an 8 m × 2 m × 2 m ellipsoid around its CG
    let mut tris = fluidcraft::stl::icosphere([0.0; 3], 1.0, 2);
    for t in &mut tris {
        for v in t.iter_mut() {
            v[0] *= 4.0;
        }
    }
    fluidcraft::stl::write_stl(&hull, &tris).unwrap();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 14000.0, "cg": [0.0, 0.0, 0.0], "inertia": [2e4, 1e5, 1e5], "drop_height": 4.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let node = "regions/Sea/sea_mesh";
    for (field, value) in
        [("body_mesh_motion", json!(motion)), ("hull_cell", json!("0.4 m")), ("band_cell", json!("0.4 m")), ("entry_cell", json!("0.4 m")), ("hull_zone", json!("3.2 m"))]
    {
        execute(&mut s, "value.set", json!({"node": node, "field": field, "value": value})).unwrap();
    }
    s
}

#[test]
fn overset_meshes_show_their_cell_kinds() {
    use fluidcraft::meshview::MeshDisplay;
    let dir = std::env::temp_dir().join(format!("fluidcraft-overset-view-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let s = overset_session(&dir);
    assert!(fluidcraft_api::fv::overset_sea_plan(&s.case).is_some());
    let (v, _) = fluidcraft_api::fv::overset_view(&s.case).unwrap();
    let kinds = v.kinds();
    let n = v.counts();
    assert_eq!(kinds[0].name, "Solved");
    assert!(n[0] > 0 && n[1] > 0 && n[2] > 0, "solved, interpolated and cut-out cells: {n:?}");
    assert!(v.describe()[0].1.contains("Sea") && v.describe()[0].1.contains("Hull zone"), "{:?}", v.describe());
    // whole-domain motion has no overset view
    let mut c = s.case.clone();
    c.setup.regions.get_mut(0).unwrap().sea_mesh.as_mut().unwrap().body_mesh_motion.value = fluidcraft_case::setup::BodyMeshMotion::WholeDomain;
    c.setup.regions.get_mut(0).unwrap().sea_mesh.as_mut().unwrap().body_mesh_motion.locked = true;
    assert!(fluidcraft_api::fv::overset_view(&c).is_err());
    std::fs::remove_dir_all(&dir).ok();
}

/// A run folder in `out`, for a run started with [`run`].
fn run_folder(out: &Path) -> RunWriter {
    RunWriter::create(out, RunManifest::new(0, "fv_rans"), "").unwrap()
}

/// The panels a drop recorded cover the 8 m × 2 m × 2 m hull in its own coordinates (round
/// its CG at the origin), whatever pose the drop started in: laid out through the body's pose,
/// not where the hull was in the sea.
fn panels_cover_the_hull(folder: &Path) {
    let rec = read_panels(folder).unwrap();
    assert!(!rec.panels.is_empty() && !rec.times.is_empty(), "{rec:?}");
    let (lo, hi) = rec.panels.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
        (std::array::from_fn(|i| lo[i].min(p.min[i])), std::array::from_fn(|i| hi[i].max(p.max[i])))
    });
    // the faces lie on the meshed hull, within about a cell of the drawn surface
    for (i, half) in [4.0, 1.0, 1.0].into_iter().enumerate() {
        let span = hi[i] - lo[i];
        assert!(lo[i] > -half - 0.3 && hi[i] < half + 0.3 && span > 2.0 * half - 1.0 && span < 2.0 * half + 0.6, "axis {i}: {lo:?} to {hi:?}");
    }
    assert!(rec.panels.iter().any(|p| p.name.starts_with('P')) && rec.panels.iter().any(|p| p.name.starts_with('S')), "port and starboard apart");
}

/// Run `case` for its stopping criteria, recording into `rec` when given; the run's summary
/// and the largest Courant number of every sample.
fn run_briefly(case: &fluidcraft::case::Case, rec: Option<RunWriter>) -> (String, Vec<f64>) {
    let events = RefCell::new(Vec::new());
    let (tx, rx) = std::sync::mpsc::channel();
    run(
        FvJob { case: case.clone(), part_box: None },
        case.stopping.clone(),
        case.reports.clone(),
        rec.map(|w| (w, fluidcraft_case::results::SaveFieldsSettings::OFF)),
        &|e| {
            if matches!(e, RunEvent::Finished { .. }) {
                let _ = tx.send(fluidcraft_api::run::RunRequest::Stop);
            }
            events.borrow_mut().push(e)
        },
        rx,
    );
    let mut summary = None;
    let mut samples = Vec::new();
    for e in events.into_inner() {
        match e {
            RunEvent::Error(m) => panic!("run failed: {m}"),
            RunEvent::Ready { summary: s, .. } => summary = Some(s),
            RunEvent::Sample { sample, .. } => samples.push(sample.courant[0]),
            _ => {}
        }
    }
    (summary.expect("the run started"), samples)
}

#[test]
fn whole_domain_drop_meshes_the_sea_with_the_hull_and_runs_on_it() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-sea-drop-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let s = sea_session(&dir, "whole_domain");
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());
    let (mesh, warnings, _) = fluidcraft_api::fv::whole_domain_mesh(&s.case).unwrap();
    println!("{} cells; {warnings:?}", mesh.n_cells());
    // the hull is cut in as its own wall patch, next to the six sea sides
    let hull = s.case.setup.bodies.iter().next().unwrap().surfaces[0].clone();
    assert!(mesh.patches().iter().any(|p| p.name == hull && p.len > 0), "{:?}", mesh.patches().iter().map(|p| &p.name).collect::<Vec<_>>());
    assert!(mesh.patches().iter().any(|p| p.name == "domain/z+"));
    // the run uses the same mesh
    let mut case = s.case.clone();
    case.stopping = [StopCriterion::new(StopKind::Steps { steps: 2 })].into_iter().collect();
    let w = run_folder(&dir.join("out"));
    let folder = w.dir.clone();
    let (summary, samples) = run_briefly(&case, Some(w));
    assert!(summary.contains(&format!("{} cells", mesh.n_cells())), "{summary}");
    // the hull is a no-slip wall in this mesh: the physics' k-ω SST runs, as the run's name says
    assert!(summary.split(';').next().unwrap().contains("k-ω SST") && !summary.contains("warning: k-ω SST"), "{summary}");
    assert_eq!(samples.len(), 2);
    // the hull panels, laid out at the hand-off pose
    panels_cover_the_hull(&folder);
    assert_eq!(read_panels(&folder).unwrap().times.len(), 2);
    std::fs::remove_dir_all(&dir).ok();
}

/// A sea plan can have its cells drawn along the level boat (pose "drawn") instead of along the water at the hand-off. The mesh that goes
/// with the boat, all of it or the hull zone alone, still starts where the launch leaves the boat, its bow far down: it used to turn there
/// within the first time step, at a Courant number of 70 and 23.
#[test]
fn a_mesh_drawn_along_the_level_boat_starts_with_the_boat_too() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-sea-drawn-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for motion in ["whole_domain", "overset"] {
        let mut s = sea_session(&dir, motion);
        execute(&mut s, "value.set", json!({"node": "regions/Sea/sea_mesh", "field": "pose", "value": "drawn"})).unwrap();
        s.case.stopping = [StopCriterion::new(StopKind::Steps { steps: 2 })].into_iter().collect();
        let w = run_folder(&dir.join(motion));
        let folder = w.dir.clone();
        let (summary, courant) = run_briefly(&s.case, Some(w));
        println!("{motion}: {summary}: Courant numbers {courant:?}");
        assert!(courant.len() == 2 && courant.iter().all(|c| *c < 1.0), "{motion}: Courant numbers {courant:?}");
        panels_cover_the_hull(&folder);
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_hull_held_in_calm_water_records_hydrostatic_panel_pressures() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-sea-panels-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = sea_session(&dir, "whole_domain");
    // the boat held where it is drawn, half in the water (its CG at the calm-water level),
    // with panels of about 0.5 m: four rows over the hull's mesh faces (whose centres lie up to
    // a cell inside the drawn hull), the lowest and the highest more than a cell (0.4 m) from
    // the surface
    let b = s.case.setup.bodies.get_mut(0).unwrap();
    b.motion = fluidcraft_case::setup::BodyMotion::Fixed;
    b.launch = None;
    s.case.setup.panels.get_mut(0).unwrap().size = fluidcraft_case::Resolved::user(0.5);
    s.case.stopping = [StopCriterion::new(StopKind::Steps { steps: 2 })].into_iter().collect();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    let folder = std::path::PathBuf::from(g["folder"].as_str().unwrap());
    let rec = read_panels(&folder).unwrap();
    assert_eq!(rec.times.len(), 2, "one record per step");
    let last = rec.times.len() - 1;
    let (mut dry, mut deep) = (0, 0);
    for (j, p) in rec.panels.iter().enumerate() {
        let (pressure, wet) = (rec.pressure[last][j], rec.wetted[last][j]);
        if p.min[2] > 0.4 {
            dry += 1;
            assert_eq!(wet, 0.0, "above the water: {p:?}");
        }
        if p.max[2] < -0.4 {
            deep += 1;
            assert!((wet - p.area).abs() <= 1e-3 * p.area, "under the water: {p:?} wet {wet}");
            // hydrostatic: ρ g × depth, between the box's top and bottom (sea water)
            let (top, bottom) = (-p.max[2], -p.min[2]);
            assert!(pressure > 0.8 * 1000.0 * 9.81 * top - 100.0 && pressure < 1.2 * 1030.0 * 9.81 * bottom + 100.0, "{p:?}: {pressure} Pa");
        }
    }
    assert!(dry > 0 && deep > 0, "{dry} panels above the water, {deep} under it");
    // the report's panel section: the deepest panels worst, and how many got wet
    let r = execute(&mut s, "report.html", json!({"path": dir.join("report.html")})).unwrap().json;
    let rows = r["panels"]["rows"].as_array().unwrap_or_else(|| panic!("{r}"));
    assert!(!rows.is_empty() && rows[0]["peak"].as_f64().unwrap() > 0.5 * 1000.0 * 9.81 * 0.5, "{r}");
    assert!(r["panels"]["notes"][0].as_str().unwrap().contains("of them got wet"), "{r}");
    assert!(std::fs::read_to_string(dir.join("report.html")).unwrap().contains("id=\"panels\""));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn overset_lifeboat_drop_runs() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-overset-drop-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let s = overset_session(&dir);
    let mut case = s.case.clone();
    // the template's automated mesh: the overset path meshes the sea plan itself
    case.stopping = [StopCriterion::new(StopKind::Steps { steps: 3 })].into_iter().collect();
    let events = RefCell::new(Vec::new());
    // the run keeps answering requests after it finishes, until it is told to stop
    let (tx, rx) = std::sync::mpsc::channel();
    let t0 = std::time::Instant::now();
    let w = run_folder(&dir.join("out"));
    let folder = w.dir.clone();
    run(
        FvJob { case: case.clone(), part_box: None },
        case.stopping.clone(),
        case.reports.clone(),
        Some((w, fluidcraft_case::results::SaveFieldsSettings::OFF)),
        &|e| {
            if matches!(e, RunEvent::Finished { .. }) {
                let _ = tx.send(fluidcraft_api::run::RunRequest::Stop);
            }
            events.borrow_mut().push(e)
        },
        rx,
    );
    let events = events.into_inner();
    let mut ready = None;
    let mut samples = 0;
    let mut finished = None;
    for e in &events {
        match e {
            RunEvent::Error(m) => panic!("run failed: {m}"),
            RunEvent::Ready { summary, .. } => ready = Some(summary.clone()),
            RunEvent::Finished { stopped, reason } => finished = Some((*stopped, reason.clone())),
            RunEvent::Sample { sample, .. } => {
                samples += 1;
                assert!(sample.force.iter().all(|f| f.is_finite()), "{sample:?}");
            }
            _ => {}
        }
    }
    let summary = ready.expect("the run started");
    println!("{summary}; {samples} samples in {:.0} s", t0.elapsed().as_secs_f64());
    assert_eq!(samples, 3);
    assert!(finished.as_ref().is_some_and(|(stopped, _)| !stopped), "{finished:?}");
    // the template's physics has k-ω SST; on overset meshes the run is laminar for now (the wall
    // distance is not measured across the meshes), and says so, as a warning in its summary
    let (name, warnings) = summary.split_once("; warning: ").unwrap_or((&summary, ""));
    assert!(!name.contains("SST"), "{summary}");
    assert!(warnings.contains("k-ω SST is on in the physics, but the run is laminar") && warnings.contains("overset"), "{summary}");
    // the hull zone's panels, laid out at the hand-off pose
    panels_cover_the_hull(&folder);
    std::fs::remove_dir_all(&dir).ok();
}
