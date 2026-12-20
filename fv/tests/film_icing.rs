// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat, evaporation and icing in liquid wall films through the case contract
//! ([`fluidcraft_fv::film`]): runs of films without them are unchanged bit for bit.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// A 2D box: xmin on the left, xmax on the right, walls below and above.
fn channel_mesh() -> PolyMesh {
    BlockMesh::new_2d(12, 6, [0.0, 0.0], [1.2, 0.3], 0.1)
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// FNV-1a over the bits of every cell and boundary field the solver shows, and its run notes.
fn fingerprint(s: &FvSolver) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |bytes: &[u8]| {
        for b in bytes {
            h ^= *b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    };
    let f = s.fields();
    // the Courant number every run in time shows, and the wall shear stress in the wall cells
    // (for the skin friction coefficient), shown since these fingerprints were taken (#229), are
    // left out: the solver works them out from the same state
    for info in f.names(0).into_iter().filter(|i| i.name != "Courant number" && i.name != "Wall shear stress") {
        for x in f.cell_values(0, &info.name).unwrap().iter() {
            eat(&x.to_bits().to_le_bytes());
        }
    }
    // the flow on every boundary face (velocity, pressure, mass flux), shown for surface reports
    // since these fingerprints were taken (#228), is left out: the solver works it out from the same state
    for info in f.boundary_names(0).into_iter().filter(|i| !REPORT_FACE_FIELDS.contains(&i.name.as_str())) {
        for x in f.boundary_values(0, &info.name).unwrap().iter() {
            eat(&x.to_bits().to_le_bytes());
        }
    }
    for l in s.report_lines() {
        eat(l.as_bytes());
    }
    h
}

/// The boundary-face fields the solver shows for surface reports.
const REPORT_FACE_FIELDS: [&str; 3] = ["Velocity", "Pressure", "Mass flux"];

/// Still air in the box with `physics` merged into the physics: a feeder wall on the left, a
/// drain on the right, the floor and the roof walls.
fn room(time: &str, gravity: [f64; 3], physics: Value) -> Setup {
    let mut p = json!({"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                       "gravity": gravity, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}});
    for (k, v) in physics.as_object().unwrap() {
        p[k] = v.clone();
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [p],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Feeder", "surfaces": ["xmin"], "type": "wall"},
                        {"name": "Drain", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall"},
                        {"name": "Roof", "surfaces": ["top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.resolve();
    s
}

/// Air through the channel at 1 m/s (inlet left, outlet right), with `physics` merged in.
fn channel(time: &str, physics: Value) -> Setup {
    let mut p = json!({"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time, "turbulence": "laminar",
                       "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}});
    for (k, v) in physics.as_object().unwrap() {
        p[k] = v.clone();
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [p],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["xmin"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall"},
                        {"name": "Roof", "surfaces": ["top"], "type": "wall"}]}]
    }))
    .unwrap();
    s.resolve();
    s
}

fn run(setup: &Setup, steps: usize, dt: f64, outer: usize) -> FvSolver {
    let mut s = FvSolver::new(setup, "Channel", channel_mesh()).unwrap();
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, outer, 0.0).unwrap();
    }
    s
}

/// Three film runs without heat, evaporation or icing: a steady falling film fed at the top of
/// a tilted floor and settled, a transient film on it with a feed and a starting film, and a
/// steady film the air's shear drives along the floor, settled.
fn film_fingerprints() -> [u64; 3] {
    let theta = 30f64.to_radians();
    let tilted = [9.81 * theta.sin(), -9.81 * theta.cos(), 0.0];
    let falling = room("steady", tilted, json!({"film": {"walls": [{"boundary": "Floor"}], "feeds": [{"boundary": "Feeder", "mass_flow": 1e-3}]}}));
    let a = run(&falling, 3, 1.0, 1);
    a.film().unwrap().lock().settle();
    let transient = room("transient", tilted, json!({"film": {"walls": [{"boundary": "Floor", "initial_thickness": 2e-4}], "feeds": [{"boundary": "Feeder", "mass_flow": 1e-3}]}}));
    let b = run(&transient, 4, 0.05, 4);
    let sheared = channel("steady", json!({"film": {"walls": [{"boundary": "Floor", "initial_thickness": 1e-4}]}}));
    let c = run(&sheared, 10, 1.0, 1);
    c.film().unwrap().lock().settle();
    [fingerprint(&a), fingerprint(&b), fingerprint(&c)]
}

/// The fingerprints of these runs before heat, evaporation and icing went into the film
/// (computed with the code of e2959fb on the reference machine's floating point, see
/// `golden/mod.rs`).
/// Retaken 2026-12-20: one pressure solve to an iteration on orthogonal meshes and AMG from 4,000 cells changed every run that
/// went through either (no other change of the solver moved them; a build without those two gave the old values).
const FILMS_BEFORE: [u64; 3] = [517612029811563897, 5264249733872997609, 12123939355446145242];

/// Film runs without heat, evaporation or icing give the same results as before, bit for bit.
#[test]
fn films_without_heat_are_unchanged_bit_for_bit() {
    let now = film_fingerprints();
    println!("film fingerprints: {now:?}");
    golden::check("film runs without heat", now, FILMS_BEFORE, film_fingerprints);
}

/// The air in the box with heat on at `t` K and the floor held at `floor` K (None: adiabatic).
fn with_heat(mut s: Setup, t: f64, floor: Option<f64>) -> Setup {
    let p = &mut s.physics.0[0];
    p.energy = Some(fluidcraft_case::thermal::Energy::at(t));
    if let Some(film) = p.film.as_mut() {
        film.liquid.temperature = t;
    }
    if let Some(tw) = floor {
        let b = s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Floor").unwrap();
        b.thermal = Some(fluidcraft_case::setup::ThermalBc::Temperature { value: tw });
    }
    s
}

/// The values of boundary field `name` on the floor's faces.
fn on_floor(s: &FvSolver, name: &str) -> Vec<f64> {
    let v = s.fields().boundary_values(0, name).unwrap_or_else(|| panic!("no field {name}"));
    let m = channel_mesh();
    let ni = m.n_internal_faces();
    m.patch("bottom").unwrap().faces().map(|f| v[f - ni]).collect()
}

/// A film 0.2 mm thick on a floor held at 320 K under still air at 290 K, run in time: the film
/// warms the air above it (its surface temperature is the gas's on the floor), its heat budget
/// closes, and its fields show.
#[test]
fn heated_floor_film_warms_the_air() {
    let film = json!({"film": {"walls": [{"boundary": "Floor", "initial_thickness": 2e-4}], "heat": {}}});
    let s = with_heat(room("transient", [0.0, -9.81, 0.0], film), 290.0, Some(320.0));
    assert!(s.issues().iter().all(|i| i.rule != "film.heat_no_energy"));
    let solver = run(&s, 5, 0.2, 4);
    let ts = on_floor(&solver, "Film surface temperature");
    let tf = on_floor(&solver, "Film temperature");
    assert_eq!(ts.len(), 12);
    for (s, f) in ts.iter().zip(&tf) {
        assert!(*s > 290.0 && *s < 320.0 && *f > *s, "surface {s} K, film {f} K");
    }
    // the gas's temperature on the floor is the film's surface temperature (as the last
    // iteration took it)
    let tw = on_floor(&solver, "Wall temperature");
    for (a, b) in tw.iter().zip(&ts) {
        assert!((a - b).abs() < 1.0, "{a} {b}");
    }
    let r = solver.film().unwrap().lock().results(1.0);
    let h = r.heat.unwrap();
    assert!(h.two_way && !h.steady);
    assert!(h.from_walls > 0.0 && h.from_gas < 0.0, "{h:?}");
    assert!(h.imbalance().abs() < 1e-9 * h.initial, "{}", h.imbalance());
    assert!(solver.report_lines().iter().any(|l| l.starts_with("film heat budget")));
}

/// An evaporating film on a warm floor with water vapour in the gas: the vapour it gives off
/// goes into the gas's water vapour (two-way, a time step later).
#[test]
fn evaporating_film_feeds_the_gas_vapour() {
    let physics = json!({
        "film": {"walls": [{"boundary": "Floor", "initial_thickness": 2e-4}], "evaporation": {}},
        "species": {"components": [{"gas": "H2O", "initial": 0.0}]}
    });
    let s = with_heat(room("transient", [0.0, -9.81, 0.0], physics), 300.0, Some(310.0));
    let issues = s.issues();
    assert!(!issues.iter().any(|i| i.rule == "film.evaporation_vapour"), "{issues:?}");
    // first order in time: the gas's vapour is then the sum of its sources over the steps
    let mut solver = FvSolver::new(&s, "Channel", channel_mesh()).unwrap();
    solver.set_numerics(&fluidcraft_case::numerics::FvNumerics { time_order: Some(fluidcraft_case::numerics::Order::First), ..Default::default() });
    for _ in 0..4 {
        step_coupled(&mut solver, &mut [], 0.2, 8, 0.0).unwrap();
    }
    let rate = on_floor(&solver, "Film evaporation rate");
    assert!(rate.iter().all(|r| *r > 0.0), "{rate:?}");
    let film = solver.film().unwrap().lock();
    let evaporated = film.thermal.as_ref().unwrap().budget.evaporated;
    let last: f64 = film.thermal.as_ref().unwrap().vapour_out.iter().sum();
    drop(film);
    // the vapour in the gas: Σ Y ρ V, with the gas's own density
    let y = solver.fields().cell_values(0, "H2O mass fraction").unwrap();
    let vol = channel_mesh().cell_volumes().to_vec();
    let air = fluidcraft_case::setup::material("Air").unwrap().density;
    let rho = solver.fields().cell_values(0, "Density").map(|d| d.to_vec()).unwrap_or_else(|| vec![air; vol.len()]);
    let gas: f64 = y.iter().zip(&vol).zip(&rho).map(|((y, v), r)| y * v * r).sum();
    // the gas has what the film gave off before the last step (the last step's comes next)
    let given = evaporated - last;
    assert!(given > 0.0 && (gas - given).abs() < 0.02 * given, "gas {gas} kg, film gave {given} kg");
}

/// Without heat on, icing is a set-up error with a fix, and the solver will not start.
#[test]
fn icing_needs_heat() {
    let s = room("transient", [0.0, -9.81, 0.0], json!({"film": {"walls": [{"boundary": "Floor"}], "icing": {}}}));
    let i = s.issues().into_iter().find(|i| i.rule == "film.heat_no_energy").expect("an error with a fix");
    assert_eq!(i.fix.unwrap().command, "energy.set");
    assert!(FvSolver::new(&s, "Channel", channel_mesh()).is_err());
}

/// Cold air over a floor fed with water at its leading edge, settled steady: part of the water
/// freezes into glaze, the rest runs off, and the ice after an hour shows.
#[test]
fn steady_icing_in_a_cold_channel() {
    let physics = json!({"film": {"walls": [{"boundary": "Floor"}], "feeds": [{"boundary": "Inlet", "mass_flow": 2e-5}], "icing": {"airspeed": 0.0}}});
    let mut s = with_heat(channel("steady", physics), 253.15, None);
    s.physics.0[0].film.as_mut().unwrap().liquid.temperature = 274.0;
    let solver = run(&s, 10, 1.0, 1);
    assert!(solver.film().unwrap().lock().settle());
    let ice = on_floor(&solver, "Ice mass per area");
    let n = on_floor(&solver, "Freezing fraction");
    assert!(ice.iter().any(|m| *m > 0.0), "{ice:?}");
    assert!(n.iter().all(|x| (0.0..=1.0).contains(x)));
    let r = solver.film().unwrap().lock().results(10.0);
    let h = r.heat.unwrap();
    assert!(h.steady && h.frozen > 0.0 && h.ice_mass > 0.0);
    assert!(h.frozen <= 2e-5 * (1.0 + 1e-9), "no more freezes than was fed");
    assert!(h.imbalance().abs() < 1e-4 * h.brought, "{}", h.imbalance());
    let lines = solver.report_lines();
    assert!(lines.iter().any(|l| l.contains("ice") && l.contains("after 3600 s of icing")), "{lines:?}");
}
