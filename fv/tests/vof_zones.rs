// SPDX-License-Identifier: AGPL-3.0-or-later
//! Physics zones in free-surface runs (`fluidcraft_fv::vof::zones`), built from the case like
//! single-phase ones: a porous slab in a channel of water takes the pressure drop of the
//! single-phase test (fv/tests/porous.rs), and in a channel half full of air the mixture's own
//! law; reeds take their drag from the water and the air and make turbulence;
//! a propeller disk under the free surface puts exactly its thrust into the momentum
//! equation, and one across the surface pushes only the water and says so; rotating frames are
//! refused with what to do instead.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// The single-phase porous test's channel, 1 m long and 0.1 m high (40 × 4 cells, 2D in x–y),
/// 0.1 m deep, gravity along −y.
fn channel() -> PolyMesh {
    BlockMesh::new_2d(40, 4, [0.0, 0.0], [1.0, 0.1], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Water (1000 kg/m³, 1 mPa·s) flowing in at 1 m/s under air, calm water up to `level`, with
/// the physics zones `zones`; the outlet is a calm sea at the same level.
fn channel_setup(level: f64, zones: Value) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": 1000.0, "viscosity": 1e-3}],
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": level}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": zones,
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": level, "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "wall", "slip": true}]}]
    }))
    .unwrap()
}

/// The single-phase test's filter: 1/K = 2·10⁴ 1/m², C2 = 0.04 1/m, from x = 0.25 to 0.75 m.
fn filter() -> Value {
    json!([{"name": "Filter", "shape": {"type": "box", "min": [0.25, -1, -1], "max": [0.75, 1, 1]},
            "model": {"type": "porous", "viscous": [2e4, 2e4, 2e4], "inertial": [0.04, 0.04, 0.04]}}])
}

/// The number after `label` in the note of zone `zone`.
fn figure(notes: &[String], zone: &str, label: &str) -> f64 {
    let line = notes.iter().find(|n| n.starts_with(&format!("Zone {zone}:"))).unwrap_or_else(|| panic!("no note for {zone}: {notes:?}"));
    let rest = &line[line.find(label).unwrap_or_else(|| panic!("no {label} in {line}")) + label.len()..];
    rest.split_whitespace().next().unwrap().trim_end_matches(',').parse().unwrap()
}

/// Mean of cell values `p` over the cells whose centre x lies in `[a, b]` (and `keep`).
fn mean_over(m: &fluidcraft_fv::FvMesh, p: &[f64], a: f64, b: f64, keep: impl Fn(usize) -> bool) -> f64 {
    let cc = m.mesh.cell_centres();
    let cells: Vec<usize> = (0..m.n_cells()).filter(|&c| cc[c][0] >= a && cc[c][0] <= b && keep(c)).collect();
    cells.iter().map(|&c| p[c]).sum::<f64>() / cells.len() as f64
}

#[test]
fn a_porous_slab_in_a_channel_of_water_takes_the_single_phase_pressure_drop() {
    // full of water (the level above the top): Δp = μ/K u L + ½ ρ C2 u² L = 10 + 10 Pa, the
    // single-phase test's figure, and the force Δp A = 0.2 N
    let setup = channel_setup(1.0, filter());
    let (mut run, _) = free_surface_run(&setup, "Channel", channel()).unwrap();
    assert!(run.solver.zones.is_some());
    for _ in 0..20 {
        run.solver.step(2e-3);
    }
    let notes = run.report_lines();
    let dp = figure(&notes, "Filter", "pressure drop");
    assert!((dp - 20.0).abs() < 0.1, "Δp = {dp} Pa: {notes:?}");
    let fx = figure(&notes, "Filter", "force x");
    assert!((fx - 0.2).abs() < 0.001, "{notes:?}");
    // the pressure itself drops by it across the slab (slip walls: nothing else takes any)
    let p = run.fields().cell_values(0, "Pressure").unwrap().to_vec();
    let m = &run.solver.m;
    // (close to it: nearer the inlet a little of the start is still on its way through)
    let drop = mean_over(m, &p, 0.2, 0.24, |_| true) - mean_over(m, &p, 0.8, 0.9, |_| true);
    println!("porous slab full of water: {notes:?}; pressure drop across it {drop:.4} Pa");
    assert!((drop - 20.0).abs() < 0.2, "pressure drop across the slab {drop} Pa");
    // the water keeps the speed it comes in with: the cells beside the inlet were 8 % off it
    let slowest = run.solver.u[0].cells.iter().copied().fold(f64::INFINITY, f64::min);
    let fastest = run.solver.u[0].cells.iter().copied().fold(0.0, f64::max);
    println!("speed along the channel from {slowest:.4} to {fastest:.4} m/s, 1 comes in");
    assert!(slowest > 0.997 && fastest < 1.003, "{slowest} to {fastest} m/s");
    // the zone's resistance is a field for scenes: 2·10⁻² 1/s (Darcy) + 0.02 1/s (Forchheimer)
    let names: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
    assert!(names.iter().any(|n| n == "Zone resistance"), "{names:?}");
    let r = run.fields().cell_values(0, "Zone resistance").unwrap();
    let inside = mean_over(m, &r, 0.3, 0.7, |_| true);
    assert!((inside - 0.04).abs() < 1e-3, "{inside}");
    assert_eq!(mean_over(m, &r, 0.0, 0.2, |_| true), 0.0);
    assert!(run.warnings().is_empty(), "{:?}", run.warnings());
}

#[test]
fn a_porous_slab_across_the_free_surface_takes_each_fluid_s_share() {
    // water up to half the height, air above: each fluid takes the law with its own density and
    // viscosity, F = −Σ β_k (μ_k/K + ½ ρ_k C2 |u|) u
    let setup = channel_setup(0.05, filter());
    let (mut run, _) = free_surface_run(&setup, "Channel", channel()).unwrap();
    for _ in 0..5 {
        run.solver.step(1e-3);
    }
    let notes = run.report_lines();
    let s = &run.solver;
    let (mu_w, rho_w) = (1e-3, 1000.0);
    let (mu_a, rho_a) = (s.settings.phases.mu_air, s.settings.phases.rho_air);
    let vol = s.m.mesh.cell_volumes();
    let cc = s.m.mesh.cell_centres();
    let mut fx = 0.0;
    for c in 0..s.m.n_cells() {
        if cc[c][0] < 0.25 || cc[c][0] > 0.75 {
            continue;
        }
        let u = [0, 1, 2].map(|i| s.u[i].cells[c]);
        let speed = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let b = s.alpha.cells[c].clamp(0.0, 1.0);
        let k = b * (mu_w * 2e4 + 0.5 * rho_w * 0.04 * speed) + (1.0 - b) * (mu_a * 2e4 + 0.5 * rho_a * 0.04 * speed);
        fx += vol[c] * k * u[0];
    }
    let reported = figure(&notes, "Filter", "force x");
    println!("porous slab across the surface: {notes:?}; expected force x {fx:.6} N");
    assert!((reported - fx).abs() < 1e-3 * fx.abs(), "{reported} against {fx}");
    // the flow takes the easy way, through the air: the water half of the slab resists a
    // thousand times more, so the force is far below the single-phase 0.2 N
    let mean_u = |water: bool| {
        let cells: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.3 && cc[c][0] < 0.7 && (s.alpha.cells[c] > 0.5) == water).collect();
        cells.iter().map(|&c| s.u[0].cells[c]).sum::<f64>() / cells.len() as f64
    };
    assert!(mean_u(true) < 0.5 * mean_u(false), "{} {}", mean_u(true), mean_u(false));
    assert!(reported > 0.0 && reported < 0.2, "{reported}");
    let water = figure(&notes, "Filter", "volume in Water");
    let air = figure(&notes, "Filter", "volume in Air");
    assert!((water - 50.0).abs() < 5.0 && (water + air - 100.0).abs() < 0.2, "{notes:?}");
}

#[test]
fn reeds_in_the_water_hold_it_back_and_make_turbulence() {
    // full of water: C_d a = 0.2 · 1.5 = 0.3 1/m on 5·10⁻³ m³ at 1 m/s, 1000 · 0.3 · 0.005 = 1.5 N
    let reeds = |turbulence: &str| {
        json!([{"name": "Reeds", "shape": {"type": "box", "min": [0.25, -1, -1], "max": [0.75, 1, 1]},
                "model": {"type": "vegetation", "leaf_area_density": 1.5, "drag": 0.2, "turbulence": {"constants": turbulence}}}])
    };
    let run = |level: f64, turbulence: &str, model: &str, slip: bool, steps: usize| {
        let mut setup = channel_setup(level, reeds(turbulence));
        setup.physics.get_mut(0).unwrap().turbulence = serde_json::from_value(json!(model)).unwrap();
        setup.regions.get_mut(0).unwrap().boundaries.get_mut(2).unwrap().kind = serde_json::from_value(json!({"type": "wall", "slip": slip})).unwrap();
        let (mut run, _) = free_surface_run(&setup, "Channel", channel()).unwrap();
        for _ in 0..steps {
            run.solver.step(2e-3);
        }
        run
    };
    let wet = run(1.0, "katul2004", "laminar", true, 20);
    let notes = wet.report_lines();
    assert!((figure(&notes, "Reeds", "force x") - 1.5).abs() < 0.01, "{notes:?}");
    assert!((figure(&notes, "Reeds", "mean speed among the leaves") - 1.0).abs() < 0.01, "{notes:?}");
    // the turbulence model takes the plants' terms here too (it needs a wall that is not smooth)
    let (made, bare) = (run(1.0, "katul2004", "k_omega_sst", false, 50), run(1.0, "drag_only", "k_omega_sst", false, 50));
    let k = |r: &fluidcraft_fv::vof::run::FreeSurfaceRun| {
        let model = &r.solver.turbulence.as_ref().unwrap().model;
        mean_over(&r.solver.m, model.k().unwrap(), 0.5, 0.75, |_| true)
    };
    println!("reeds in water: {notes:?}; k among them {:.4} m²/s², {:.2e} with the drag alone", k(&made), k(&bare));
    assert!(k(&made) > 5.0 * k(&bare), "{} against {}", k(&made), k(&bare));
    assert!(made.warnings().iter().all(|w| !w.contains("vegetation")), "{:?}", made.warnings());
    // half in the air: each fluid takes the law with its own density
    let shore = run(0.05, "katul2004", "laminar", true, 5);
    let s = &shore.solver;
    let (rho_w, rho_a) = (1000.0, s.settings.phases.rho_air);
    let (vol, cc) = (s.m.mesh.cell_volumes(), s.m.mesh.cell_centres());
    let expected: f64 = (0..s.m.n_cells())
        .filter(|&c| cc[c][0] > 0.25 && cc[c][0] < 0.75)
        .map(|c| {
            let u = [0, 1, 2].map(|i| s.u[i].cells[c]);
            let b = s.alpha.cells[c].clamp(0.0, 1.0);
            vol[c] * (b * rho_w + (1.0 - b) * rho_a) * 0.3 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt() * u[0]
        })
        .sum();
    let reported = figure(&shore.report_lines(), "Reeds", "force x");
    assert!((reported - expected).abs() < 2e-3 * expected.abs(), "{reported} against {expected}");
}

/// A tank 2 m × 1 m × 1 m (20 × 10 × 10 cells), water up to 0.7 m, slip walls and an open
/// top, with the physics zones `zones`.
fn tank(zones: Value) -> (fluidcraft_fv::vof::run::FreeSurfaceRun, Setup) {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Sea", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.7}}],
        "regions": [{"name": "Tank", "physics": "Sea",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": zones,
                     "boundaries": [
                        {"name": "Walls", "surfaces": ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-"], "type": "wall", "slip": true},
                        {"name": "Top", "surfaces": ["domain/z+"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new([20, 10, 10], [0.0, 0.0, 0.0], [2.0, 1.0, 1.0])
        .side(0, "domain/x-", PatchKind::Wall)
        .side(1, "domain/x+", PatchKind::Wall)
        .side(2, "domain/y-", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .side(4, "domain/z-", PatchKind::Wall)
        .side(5, "domain/z+", PatchKind::Patch)
        .build()
        .unwrap();
    let (run, _) = free_surface_run(&setup, "Tank", mesh).unwrap();
    (run, setup)
}

/// A propeller disk of 10 N thrust and 1 N·m torque along +x, centred at height `z`.
fn disk(z: f64) -> Value {
    json!([{"name": "Prop", "shape": {"type": "cylinder", "centre": [1.0, 0.5, z], "axis": [1.0, 0.0, 0.0], "radius": 0.25, "length": 0.2},
            "model": {"type": "actuator_disk", "thrust": 10.0, "torque": 1.0}}])
}

/// The integral of a force field (three components per cell) over the cells, N.
fn integral(run: &fluidcraft_fv::vof::run::FreeSurfaceRun, field: &str) -> [f64; 3] {
    let f = run.fields().cell_values(0, field).unwrap();
    let vol = run.solver.m.mesh.cell_volumes();
    let mut t = [0.0; 3];
    for c in 0..run.solver.m.n_cells() {
        for i in 0..3 {
            t[i] += vol[c] * f[3 * c + i];
        }
    }
    t
}

#[test]
fn a_propeller_disk_under_the_free_surface_puts_its_thrust_into_the_water() {
    let (mut run, _) = tank(disk(0.3));
    // fully under the surface: no note, and the momentum equation takes exactly the thrust
    assert!(!run.warnings().iter().any(|w| w.contains("free surface") || w.contains("holds")), "{:?}", run.warnings());
    run.solver.step(1e-3);
    let t = integral(&run, "Propeller force");
    assert!((t[0] - 10.0).abs() < 1e-9 * 10.0, "{t:?}");
    assert!(t[1].abs() < 1e-9 && t[2].abs() < 1e-9, "{t:?}");
    let notes = run.report_lines();
    println!("disk under the surface: {notes:?}");
    assert!((figure(&notes, "Prop", "Thrust") - 10.0).abs() < 1e-9, "{notes:?}");
    assert!(!notes.iter().any(|n| n.contains("force applied in")), "{notes:?}");
    // the water starts to move along the axis, the air does not
    let ux = &run.solver.u[0].cells;
    let cc = run.solver.m.mesh.cell_centres();
    let mean = |lo: f64, hi: f64| {
        let v: Vec<f64> = (0..ux.len()).filter(|&c| cc[c][2] > lo && cc[c][2] < hi && (cc[c][0] - 1.0).abs() < 0.1).map(|c| ux[c]).collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    assert!(mean(0.2, 0.4) > 0.0, "{}", mean(0.2, 0.4));
}

#[test]
fn a_propeller_disk_across_the_free_surface_pushes_only_the_water_and_says_so() {
    // centred on the surface: about half of it in air at the start
    let (mut run, _) = tank(disk(0.7));
    let w = run.warnings();
    assert!(w.iter().any(|x| x.contains("propeller disk \"Prop\" works in Water but holds") && x.contains("Air")), "{w:?}");
    run.solver.step(1e-3);
    let t = integral(&run, "Propeller force");
    assert!(t[0] > 3.0 && t[0] < 7.0, "{t:?}");
    let notes = run.report_lines();
    println!("disk across the surface: {notes:?}; force on the flow {t:?}");
    let share = figure(&notes, "Prop", "force applied in Water (the rest of the zone holds another fluid)");
    assert!((share - 10.0 * t[0]).abs() < 0.05, "{share} % against {t:?}");
    assert!(figure(&notes, "Prop", "volume in Air") > 30.0, "{notes:?}");
}

#[test]
fn rotating_frames_are_taken_and_warned_of_where_the_surface_crosses_them() {
    let rotor = json!([{"name": "Rotor", "shape": {"type": "cylinder", "centre": [1.0, 0.5, 0.3], "axis": [1.0, 0.0, 0.0], "radius": 0.25, "length": 0.2},
                        "model": {"type": "rotating", "rpm": 300.0}}]);
    let setup = |level: f64| -> Setup {
        serde_json::from_value(json!({
            "physics": [{"name": "Sea", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                         "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": level}}],
            "regions": [{"name": "Tank", "physics": "Sea",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "zones": rotor,
                         "boundaries": [
                            {"name": "Walls", "surfaces": ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-"], "type": "wall", "slip": true},
                            {"name": "Top", "surfaces": ["domain/z+"], "type": "outlet", "pressure": 0.0}]}]
        }))
        .unwrap()
    };
    let mesh = || {
        BlockMesh::new([10, 5, 5], [0.0, 0.0, 0.0], [2.0, 1.0, 1.0])
            .side(0, "domain/x-", PatchKind::Wall)
            .side(1, "domain/x+", PatchKind::Wall)
            .side(2, "domain/y-", PatchKind::Wall)
            .side(3, "domain/y+", PatchKind::Wall)
            .side(4, "domain/z-", PatchKind::Wall)
            .side(5, "domain/z+", PatchKind::Patch)
            .build()
            .unwrap()
    };
    // the case check takes the zone: no error at it
    let deep = setup(0.7);
    assert!(!deep
        .issues()
        .iter()
        .any(|i| i.rule == "zone.rotating_free_surface" || (i.node.0 == "regions/Tank/zones/Rotor" && i.severity == fluidcraft_case::issue::Severity::Error)));
    // under the calm water, a frozen rotor turns its frame and says nothing of the surface
    let (r, _) = free_surface_run(&deep, "Tank", mesh()).unwrap();
    let rot = r.solver.rotation.as_ref().unwrap();
    assert!(rot.has_frames() && rot.zones.len() == 1);
    assert!(!r.warnings().iter().any(|w| w.contains("free surface")), "{:?}", r.warnings());
    assert!(r.name().contains("rotating zones: Rotor"), "{}", r.name());
    // with the calm water through it, the run warns that a frozen rotor holds the surface
    let (r, _) = free_surface_run(&setup(0.3), "Tank", mesh()).unwrap();
    let w = r.warnings();
    assert!(w.iter().any(|w| w.contains("the free surface crosses frozen-rotor zone Rotor") && w.contains("sliding mesh")), "{w:?}");
    // a sliding mesh without an interface to slide along is refused, with what to do
    let mut sliding = setup(0.7);
    sliding.regions.0[0].zones.0[0].model = serde_json::from_value(json!({"type": "rotating", "rpm": 300.0, "mode": "sliding_mesh"})).unwrap();
    assert!(sliding.issues().iter().any(|i| i.rule == "zone.sliding_mesh"));
    let e = match free_surface_run(&sliding, "Tank", mesh()) {
        Ok(_) => panic!("a sliding mesh needs an interface"),
        Err(e) => e,
    };
    assert!(e.node.as_ref().is_some_and(|n| n.0.starts_with("regions/Tank")), "{e:?}");
    assert!(e.hint.is_some(), "{e:?}");
}
