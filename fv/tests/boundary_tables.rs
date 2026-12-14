//! Boundary values given by a case table ("Given as: Table" and profiles from tables): an
//! inlet's speed and a wall's temperature that follow a table in time, and the velocity,
//! temperature and turbulence over a boundary read from the columns of a table. Without a table
//! the setup runs as it always did (the bit-for-bit tests of the other solvers say so too).

use fluidcraft_case::given::TableColumns;
use fluidcraft_case::profile::{InletProfile, ProfileMethod};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_case::table::{Table, TableColumn};
use fluidcraft_fv::solver::FvSolver;
use serde_json::{json, Value};
use std::sync::Arc;

fn mesh() -> fluidcraft_mesh::PolyMesh {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap()
}

/// The channel of the cylinder (laminar), `time` steady or transient, its inlet `inlet` and its
/// walls `walls`.
fn setup(time: &str, turbulence: &str, inlet: Value, walls: Value, energy: bool) -> Setup {
    let mut physics = json!({"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": time,
                             "turbulence": turbulence, "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}});
    if energy {
        physics["energy"] = json!({"initial_temperature": 300.0});
    }
    let mut inflow = inlet;
    inflow["name"] = json!("Inflow");
    inflow["surfaces"] = json!(["inlet"]);
    let mut wall = walls;
    wall["name"] = json!("Channel walls");
    wall["surfaces"] = json!(["walls", "cylinder"]);
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0, "thermal": {"specific_heat": 4000.0, "conductivity": 0.6, "expansion": 0.0002}}],
        "physics": [physics],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"x_min": 1.0, "x_max": 1.0, "y_min": 1.0, "y_max": 1.0, "z_min": 1.0, "z_max": 1.0},
                     "boundaries": [inflow, {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}, wall]}]
    }))
    .unwrap()
}

fn table(name: &str, columns: &[&str], rows: Vec<Vec<f64>>) -> Table {
    let mut t = Table::extracted(name, vec![], vec![]);
    t.extract = None;
    t.columns = columns.iter().map(|c| TableColumn { name: c.to_string(), unit: String::new() }).collect();
    t.rows = Arc::new(rows);
    t
}

/// The tables of the case read into the boundaries, as a run does.
fn bake(s: &mut Setup, tables: &[Table]) -> Result<(), String> {
    let find = |n: &str| tables.iter().find(|t| t.name == n).cloned();
    for b in s.regions.0.iter_mut().flat_map(|r| r.boundaries.0.iter_mut()) {
        b.bake_tables(&find)?;
    }
    Ok(())
}

fn inlet_values(s: &FvSolver) -> Vec<[f64; 3]> {
    let m = &s.flow.m;
    let ni = m.n_internal();
    m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces().map(|f| [0, 1, 2].map(|i| s.flow.u[i].boundary[f - ni])).collect()
}

#[test]
fn a_transient_inlet_follows_its_speed_table_at_each_step() {
    let ramp = table("Ramp", &["t", "U"], vec![vec![0.0, 0.2], vec![1.0, 0.6]]);
    let inlet = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0], "tables": {"speed": {"name": "Ramp", "time": "t", "value": "U"}}});
    let mut st = setup("transient", "laminar", inlet, json!({"type": "wall"}), false);
    bake(&mut st, &[ramp]).unwrap();
    let mut s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    // the run starts with the table's value at time 0
    assert!(inlet_values(&s).iter().all(|v| (v[0] - 0.2).abs() < 1e-12), "{:?}", inlet_values(&s)[0]);
    let dt = 0.25;
    for step in 1..=5 {
        s.begin_step(dt).unwrap();
        // the value of the time the step ends at; held at the last row after t = 1
        let want = 0.2 + 0.4 * (step as f64 * dt).min(1.0);
        for v in inlet_values(&s) {
            assert!((v[0] - want).abs() < 1e-12 && v[1] == 0.0 && v[2] == 0.0, "step {step}: {v:?} against {want}");
        }
        // the flux through the inlet is the table's speed over its area
        let m = &s.flow.m;
        let (ni, sf) = (m.n_internal(), m.mesh.face_areas());
        let inlet = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
        for f in inlet.faces() {
            assert!((s.flow.flux[f] - want * sf[f][0]).abs() < 1e-12 * sf[f][0].abs().max(1.0), "flux at face {}", f - ni);
        }
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    assert!((s.time() - 5.0 * dt).abs() < 1e-12);
}

#[test]
fn a_steady_run_takes_the_value_at_time_zero_and_a_setup_without_tables_is_as_before() {
    let ramp = table("Ramp", &["t", "U"], vec![vec![0.0, 0.3], vec![1.0, 0.9]]);
    let with = json!({"type": "inlet", "speed": 0.3, "direction": [1.0, 0.0, 0.0], "tables": {"speed": {"name": "Ramp", "time": "t", "value": "U"}}});
    let mut st = setup("steady", "laminar", with, json!({"type": "wall"}), false);
    bake(&mut st, &[ramp]).unwrap();
    let mut s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    for _ in 0..3 {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    assert!(inlet_values(&s).iter().all(|v| v[0] == 0.3));
    // no table: the speed is the number, from the first face to the last
    let plain = setup("steady", "laminar", json!({"type": "inlet", "speed": 0.3, "direction": [1.0, 0.0, 0.0]}), json!({"type": "wall"}), false);
    let p = FvSolver::new(&plain, "Channel", mesh()).unwrap();
    assert_eq!(inlet_values(&p), inlet_values(&s).iter().map(|_| [0.3, 0.0, 0.0]).collect::<Vec<_>>());
}

#[test]
fn a_walls_temperature_follows_its_table_in_time() {
    let heat = table("Heating", &["t", "T"], vec![vec![0.0, 300.0], vec![2.0, 340.0]]);
    let wall = json!({"type": "wall", "thermal": {"type": "temperature", "value": 300.0}, "tables": {"temperature": {"name": "Heating", "time": "t", "value": "T"}}});
    let mut st = setup("transient", "laminar", json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]}), wall, true);
    bake(&mut st, &[heat]).unwrap();
    let mut s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    let wall_faces = |s: &FvSolver| -> Vec<f64> {
        let m = &s.flow.m;
        let ni = m.n_internal();
        m.mesh.patches().iter().find(|p| p.name == "walls").unwrap().faces().map(|f| s.flow.scalars[0].field.boundary[f - ni]).collect()
    };
    assert!(wall_faces(&s).iter().all(|t| *t == 300.0));
    for step in 1..=3 {
        s.begin_step(1.0).unwrap();
        let want = 300.0 + 20.0 * (step as f64).min(2.0);
        assert!(wall_faces(&s).iter().all(|t| (t - want).abs() < 1e-9), "step {step}: want {want}");
        s.end_step().unwrap();
    }
}

/// The inlet profile: x, y, z and the three velocities of a few points across the inlet.
fn points() -> Vec<Vec<f64>> {
    (0..9).map(|k| vec![0.0, 0.05 + 0.04 * k as f64, 0.0, 0.1 + 0.05 * k as f64, 0.01 * k as f64, 0.0]).collect()
}

#[test]
fn a_profile_from_a_table_gives_the_face_values_of_the_same_profile_from_a_file() {
    let pts = points();
    let dir = std::env::temp_dir().join(format!("fluidcraft-profile-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("inlet.csv");
    let mut csv = String::from("x,y,z,u,v,w\n");
    for r in &pts {
        csv += &format!("{},{},{},{},{},{}\n", r[0], r[1], r[2], r[3], r[4], r[5]);
    }
    std::fs::write(&file, csv).unwrap();
    // a table of the case with its columns in another order and other names
    let rows: Vec<Vec<f64>> = pts.iter().map(|r| vec![r[3], r[2], r[1], r[0], r[5], r[4]]).collect();
    let t = table("Outlet faces", &["Ux", "Z", "Y", "X", "Uz", "Uy"], rows);
    for method in [ProfileMethod::Nearest, ProfileMethod::InverseDistance] {
        let from_file = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]});
        let mut a = setup("steady", "laminar", from_file.clone(), json!({"type": "wall"}), false);
        a.regions.0[0].boundaries.0[0].profile = Some(InletProfile { file: file.clone(), table: None, method });
        let mut b = setup("steady", "laminar", from_file, json!({"type": "wall"}), false);
        b.regions.0[0].boundaries.0[0].profile = Some(InletProfile { file: Default::default(), table: Some(TableColumns::new("Outlet faces", "X", "Y", "Z", &["Ux", "Uy", "Uz"])), method });
        bake(&mut b, std::slice::from_ref(&t)).unwrap();
        let (fa, fb) = (FvSolver::new(&a, "Channel", mesh()).unwrap(), FvSolver::new(&b, "Channel", mesh()).unwrap());
        let (va, vb) = (inlet_values(&fa), inlet_values(&fb));
        assert_eq!(va, vb, "{method:?}");
        assert!(va.iter().any(|v| (v[0] - 0.2).abs() > 0.01), "the profile varies over the inlet: {:?}", va[0]);
    }
    std::fs::remove_dir_all(dir).ok();
}

#[test]
fn a_walls_temperature_comes_from_a_table_over_its_surface() {
    // 300 K at y = 0 up to 340 K at y = 0.41, along the walls (nearest point)
    let rows: Vec<Vec<f64>> = (0..9).map(|k| vec![0.0, 0.05 * k as f64, 0.0, 300.0 + 5.0 * k as f64]).collect();
    let t = table("Wall T", &["X", "Y", "Z", "T"], rows.clone());
    let wall = json!({"type": "wall", "thermal": {"type": "temperature", "value": 300.0},
                      "tables": {"temperature_profile": {"table": {"name": "Wall T", "x": "X", "y": "Y", "z": "Z", "value": ["T"]}, "method": "nearest"}}});
    let mut st = setup("steady", "laminar", json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]}), wall, true);
    bake(&mut st, &[t]).unwrap();
    let s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let fc = m.mesh.face_centres();
    let mut seen = std::collections::BTreeSet::new();
    for p in m.mesh.patches().iter().filter(|p| p.name == "walls" || p.name == "cylinder") {
        for f in p.faces() {
            let want = rows.iter().min_by(|a, b| {
                let d = |r: &Vec<f64>| (r[1] - fc[f][1]).powi(2) + (r[0] - fc[f][0]).powi(2) + (r[2] - fc[f][2]).powi(2);
                d(a).total_cmp(&d(b))
            }).unwrap()[3];
            assert_eq!(s.flow.scalars[0].field.boundary[f - ni], want);
            seen.insert(want as i64);
        }
    }
    assert!(seen.len() >= 3, "the temperature varies along the wall: {seen:?}");
}

#[test]
fn an_inlets_turbulence_comes_from_a_table_over_its_surface() {
    // k and omega at each point across the inlet
    let rows: Vec<Vec<f64>> = (0..9).map(|k| vec![0.0, 0.05 + 0.04 * k as f64, 0.0, 1e-3 * (1.0 + k as f64), 5.0 + k as f64]).collect();
    let t = table("Turb", &["X", "Y", "Z", "k", "w"], rows.clone());
    let inlet = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0],
                       "tables": {"turbulence_profile": {"table": {"name": "Turb", "x": "X", "y": "Y", "z": "Z", "value": ["k", "w"]}, "second": "omega", "method": "nearest"}}});
    let mut st = setup("steady", "k_omega_sst", inlet, json!({"type": "wall"}), false);
    bake(&mut st, &[t]).unwrap();
    let s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let fc = m.mesh.face_centres();
    let turb = s.flow.turbulence.as_ref().unwrap();
    let k_field = turb.model.fields().into_iter().find(|f| f.name == "k").unwrap();
    let inlet = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap();
    let mut distinct = std::collections::BTreeSet::new();
    for f in inlet.faces() {
        let want = rows.iter().min_by(|a, b| (a[1] - fc[f][1]).abs().total_cmp(&(b[1] - fc[f][1]).abs())).unwrap()[3];
        assert!((k_field.boundary[f - ni] - want).abs() < 1e-15, "k at face {}", f - ni);
        distinct.insert((want * 1e6) as i64);
    }
    assert!(distinct.len() > 3, "k varies over the inlet");
    // the two ways of giving the second quantity agree: epsilon = 0.09 k omega
    let eps_rows: Vec<Vec<f64>> = rows.iter().map(|r| vec![r[0], r[1], r[2], r[3], 0.09 * r[3] * r[4]]).collect();
    let t = table("Turb", &["X", "Y", "Z", "k", "e"], eps_rows);
    let inlet = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0],
                       "tables": {"turbulence_profile": {"table": {"name": "Turb", "x": "X", "y": "Y", "z": "Z", "value": ["k", "e"]}, "second": "epsilon", "method": "nearest"}}});
    let mut st = setup("steady", "k_omega_sst", inlet, json!({"type": "wall"}), false);
    bake(&mut st, &[t]).unwrap();
    let e = FvSolver::new(&st, "Channel", mesh()).unwrap();
    let omega = |s: &FvSolver| s.flow.turbulence.as_ref().unwrap().model.fields().into_iter().find(|f| f.name == "omega").unwrap().boundary.clone();
    let inlet_faces: Vec<usize> = m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces().collect();
    for f in inlet_faces {
        let (a, b) = (omega(&s)[f - ni], omega(&e)[f - ni]);
        assert!((a - b).abs() < 1e-9 * a.abs(), "omega at face {}: {a} against {b}", f - ni);
    }
}

#[test]
fn an_intensity_profile_sizes_k_by_the_speed_at_each_face() {
    let rows: Vec<Vec<f64>> = (0..9).map(|k| vec![0.0, 0.05 + 0.04 * k as f64, 0.0, 0.02]).collect();
    let t = table("Intensity", &["X", "Y", "Z", "I"], rows);
    let inlet = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0],
                       "tables": {"turbulence_profile": {"table": {"name": "Intensity", "x": "X", "y": "Y", "z": "Z", "value": ["I"]}}}});
    let mut st = setup("steady", "k_omega_sst", inlet, json!({"type": "wall"}), false);
    bake(&mut st, &[t]).unwrap();
    let s = FvSolver::new(&st, "Channel", mesh()).unwrap();
    let m = &s.flow.m;
    let ni = m.n_internal();
    let k = s.flow.turbulence.as_ref().unwrap().model.fields().into_iter().find(|f| f.name == "k").unwrap();
    for f in m.mesh.patches().iter().find(|p| p.name == "inlet").unwrap().faces() {
        let want = 1.5 * (0.02f64 * 0.2).powi(2);
        assert!((k.boundary[f - ni] - want).abs() < 1e-12 * want, "{} against {want}", k.boundary[f - ni]);
    }
}

#[test]
fn a_table_that_was_not_read_stops_the_run_before_it_starts() {
    let inlet = json!({"type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0], "tables": {"speed": {"name": "Ramp", "time": "t", "value": "U"}}});
    let st = setup("transient", "laminar", inlet, json!({"type": "wall"}), false);
    // the rows of a table are read when a run starts: a setup that was not given them is refused
    let e = FvSolver::new(&st, "Channel", mesh()).err().expect("refused");
    assert!(e.message.contains("Ramp") && e.message.contains("not read"), "{}", e.message);
}
