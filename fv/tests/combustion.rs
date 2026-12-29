// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reacting flow through the case contract: a perfectly stirred reactor (one cell) against its
//! exact steady state, a hot premixed cell that burns to its adiabatic flame temperature, and a
//! turbulent eddy-dissipation flame on a tiny mesh whose sources keep the elements.

use fluidcraft_case::combustion::kinetics::{psr, Kinetics};
use fluidcraft_case::combustion::thermo::air_oxygen;
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

const P: f64 = 101_325.0;

fn mesh(nx: usize, ny: usize, size: [f64; 2], kinds: [PatchKind; 4]) -> PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], size, 0.1).side(0, "xmin", kinds[0]).side(1, "xmax", kinds[1]).side(2, "bottom", kinds[2]).side(3, "top", kinds[3]).build().unwrap()
}

/// Stoichiometric methane in air (nitrogen and oxygen): CH4 and O2 mass fractions.
fn stoichiometric() -> (f64, f64) {
    let (wf, wo) = (0.016_042_46, 0.031_998_8);
    let o2 = air_oxygen();
    let yf = 1.0 / (1.0 + 2.0 * wo / wf / o2);
    (yf, (1.0 - yf) * o2)
}

/// A gas physics of nitrogen with methane, oxygen and the products, with `extra` merged in,
/// burning the library's one-step methane.
fn setup(extra: Value, boundaries: Value, ignition: Option<Value>) -> Setup {
    let (yf, yo) = stoichiometric();
    let mut physics = json!({"name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "laminar",
                             "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "density": {"type": "ideal_gas"},
                             "energy": {"initial_temperature": 300.0},
                             "species": {"carrier": "n2", "components": [{"gas": "ch4", "initial": yf}, {"gas": "o2", "initial": yo}, {"gas": "co2"}, {"gas": "h2o"}]}});
    for (k, v) in extra.as_object().unwrap() {
        physics[k] = v.clone();
    }
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [physics],
        "regions": [{"name": "Box", "physics": "Gas",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap();
    s.resolve();
    s.apply(SetupEdit::PresetReactions { physics: "Gas".into(), mechanism: "methane_1step".into(), rate: None }).unwrap();
    if let Some(z) = ignition {
        s.apply(SetupEdit::SetIgnition { physics: "Gas".into(), ignition: serde_json::from_value(z).unwrap() }).unwrap();
    }
    s
}

fn kinetics(s: &Setup) -> Kinetics {
    let sp = s.physics.0[0].species.as_ref().unwrap();
    Kinetics::new(sp.reactions.as_ref().unwrap(), sp).unwrap()
}

fn cell(solver: &FvSolver, name: &str, c: usize) -> f64 {
    solver.flow.scalar(name).unwrap().cells[c]
}

/// The composition of cell `c`, in the order of the kinetics (the carrier last).
fn composition(solver: &FvSolver, c: usize) -> Vec<f64> {
    let mut y: Vec<f64> = ["CH4", "O2", "CO2", "H2O"].iter().map(|g| cell(solver, &format!("{g} mass fraction"), c)).collect();
    y.push(1.0 - y.iter().sum::<f64>());
    y
}

/// One cell with an inlet and an outlet is a perfectly stirred reactor: at steady state its
/// temperature and methane are those of the reactor's exact balance (Turns 2012, §6.4) for the
/// cell's volume and the mass flow through it, on the burning branch the ignition zone puts it
/// on. The residence time, about 0.4 ms, leaves some 7 % of the methane unburned.
#[test]
fn one_cell_is_a_perfectly_stirred_reactor() {
    let (yf, yo) = stoichiometric();
    let (u, l) = (5.0, 0.02);
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": u, "direction": [1.0, 0.0, 0.0],
         "thermal": {"type": "temperature", "value": 300.0}, "species": [{"gas": "ch4", "mass_fraction": yf}, {"gas": "o2", "mass_fraction": yo}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [-1.0, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "temperature": 2000.0, "iterations": 20});
    let s = setup(json!({}), boundaries, Some(zone));
    let mut solver = FvSolver::new(&s, "Box", mesh(1, 1, [l, 0.02], [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall])).unwrap();
    for _ in 0..400 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let kin = kinetics(&s);
    let d = solver.flow.density.as_ref().unwrap();
    let inlet: Vec<usize> = solver.flow.m.mesh.patch("xmin").unwrap().faces().collect();
    let mdot: f64 = -inlet.iter().map(|&f| d.mass_flux[f]).sum::<f64>() * d.rho_ref;
    let v = solver.flow.m.mesh.cell_volumes()[0];
    let y_in = [yf, yo, 0.0, 0.0, 1.0 - yf - yo];
    let (_, t_exact, y_exact) = psr(&kin, P, &y_in, 300.0, v, mdot).unwrap();
    let (t, y) = (cell(&solver, "T", 0), composition(&solver, 0));
    println!("T {t} against {t_exact}; CH4 {} against {}; mdot {mdot}", y[0], y_exact[0]);
    assert!(y_exact[0] > 0.03 * yf && y_exact[0] < 0.2 * yf, "the test's reactor burns {} of the methane", 1.0 - y_exact[0] / yf);
    assert!((t - t_exact).abs() < 0.005 * t_exact, "T {t} against {t_exact}");
    assert!((y[0] / y_exact[0] - 1.0).abs() < 0.05, "CH4 {} against {}", y[0], y_exact[0]);
    // what flows out holds the elements that flow in (but for what the gases' own diffusion
    // at the inlet, each at its own diffusivity, moves: some 10⁻⁴)
    let (z_in, z_out) = (kin.elements(&y_in), kin.elements(&y));
    for e in 0..4 {
        assert!((z_out[e] - z_in[e]).abs() < 1e-3 * z_in[e].max(1e-3), "element {e}: {} in, {} out", z_in[e], z_out[e]);
    }
    // the notes give the heat release and how much of the fuel burned
    let notes = solver.report_lines().join("\n");
    assert!(notes.contains("Reactions (methane_1step") && notes.contains("CH4 burned"), "{notes}");
}

/// The same reactor `l` m long with the gas coming in at `u` m/s and `t_in` K: the temperature
/// and the composition it settles at, and those of the exact balance (none where nothing burns).
#[allow(clippy::type_complexity)]
fn reactor(l: f64, u: f64, t_in: f64) -> (f64, Vec<f64>, Option<(f64, Vec<f64>)>) {
    let (yf, yo) = stoichiometric();
    let boundaries = json!([
        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": u, "direction": [1.0, 0.0, 0.0],
         "thermal": {"type": "temperature", "value": t_in}, "species": [{"gas": "ch4", "mass_fraction": yf}, {"gas": "o2", "mass_fraction": yo}]},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]);
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [-1.0, -1.0, -1.0], "max": [9.0, 1.0, 1.0]}, "temperature": 2000.0, "iterations": 20});
    let s = setup(json!({"energy": {"initial_temperature": t_in}}), boundaries, Some(zone));
    let mut solver = FvSolver::new(&s, "Box", mesh(1, 1, [l, 0.02], [PatchKind::Patch, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall])).unwrap();
    let mut before = 0.0;
    for step in 0..20_000 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
        let t = cell(&solver, "T", 0);
        if step > 400 && (t - before).abs() < 1e-7 {
            break;
        }
        before = t;
    }
    let d = solver.flow.density.as_ref().unwrap();
    let mdot: f64 = -solver.flow.m.mesh.patch("xmin").unwrap().faces().map(|f| d.mass_flux[f]).sum::<f64>() * d.rho_ref;
    let v = solver.flow.m.mesh.cell_volumes()[0];
    let exact = psr(&kinetics(&s), P, &[yf, yo, 0.0, 0.0, 1.0 - yf - yo], t_in, v, mdot).map(|(_, t, y)| (t, y));
    (cell(&solver, "T", 0), composition(&solver, 0), exact)
}

/// The reactor on its burning branch, from one that takes 0.4 s to fill with the cold feed and burns
/// it out to one that takes 1.7 ms and has hardly the time to: the temperature within 0.5 % and the
/// unburned methane within 5 % of the exact balance. A little faster still and nothing burns, in the
/// balance as in the run.
#[test]
fn a_stirred_reactor_burns_down_to_its_blow_out() {
    let (yf, _) = stoichiometric();
    let mut left = 0.0;
    for (l, u) in [(2.0, 5.0), (0.2, 5.0), (0.05, 5.0), (0.02, 5.0), (0.02, 10.0), (0.02, 12.0)] {
        let (t, y, exact) = reactor(l, u, 300.0);
        let (te, ye) = exact.expect("the balance burns");
        println!("filled in {:.2} ms: T {t:.1} against {te:.1} K; CH4 left {:.4} against {:.4}", 1e3 * l / u, y[0] / yf, ye[0] / yf);
        assert!((t / te - 1.0).abs() < 0.005, "{u} m/s: T {t} against {te}");
        assert!((y[0] / ye[0] - 1.0).abs() < 0.05, "{u} m/s: CH4 {} against {}", y[0], ye[0]);
        assert!(ye[0] > left, "a shorter stay leaves more");
        left = ye[0];
    }
    for u in [13.0, 14.0, 60.0] {
        let (t, y, exact) = reactor(0.02, u, 300.0);
        println!("filled in {:.2} ms: T {t:.1} K, CH4 left {:.4}; the balance burns: {}", 20.0 / u, y[0] / yf, exact.is_some());
        assert!(exact.is_none() && (t - 300.0).abs() < 1.0 && (y[0] / yf - 1.0).abs() < 1e-3, "{u} m/s: {t} K, {exact:?}");
    }
}

/// validation/fv-adiabatic-flame-methane: gas from 298.15 K that stays in the reactor until its
/// methane has burned leaves it at the temperature the NIST-JANAF tables give for complete
/// burning, 2327.2 K (`reference.csv`).
#[test]
fn a_slow_reactor_reaches_the_flame_temperature_of_the_tables() {
    let (yf, _) = stoichiometric();
    let (t, y, _) = reactor(8.0, 2.0, 298.15);
    println!("T {t:.1} K against 2327.2 K, CH4 left {:.1e} of what came in", y[0] / yf);
    assert!(y[0] < 2e-3 * yf, "CH4 left {}", y[0] / yf);
    assert!((t / 2327.2 - 1.0).abs() < 0.005, "{t}");
}

/// A cell of stoichiometric methane–air at 1500 K, with an outlet for the expansion, burns
/// through time to the temperature at which the burnt gas has the unburnt gas's enthalpy: the
/// adiabatic flame temperature from 1500 K, with the mixture's own specific heat (the solver's
/// temperature equation alone, with the specific heat of air, would give hundreds of kelvin
/// more).
#[test]
fn hot_premixed_cell_burns_to_its_adiabatic_flame_temperature() {
    let boundaries = json!([
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Walls", "surfaces": ["xmin", "bottom", "top"], "type": "wall"}]);
    let s = setup(json!({"time": "transient", "energy": {"initial_temperature": 1500.0}}), boundaries, None);
    let mut solver = FvSolver::new(&s, "Box", mesh(1, 1, [0.01, 0.01], [PatchKind::Wall, PatchKind::Patch, PatchKind::Wall, PatchKind::Wall])).unwrap();
    for _ in 0..40 {
        step_coupled(&mut solver, &mut [], 5e-4, 8, 1e-9).unwrap();
    }
    let kin = kinetics(&s);
    let (yf, yo) = stoichiometric();
    let y0 = [yf, yo, 0.0, 0.0, 1.0 - yf - yo];
    let burnt = kin.burnt(&y0);
    let t_ad = kin.temperature(&burnt, kin.enthalpy(1500.0, &y0), 2500.0);
    let (t, y) = (cell(&solver, "T", 0), composition(&solver, 0));
    println!("T {t} against {t_ad}; CH4 left {}", y[0]);
    assert!(y[0] < 1e-3 * yf, "CH4 left {}", y[0]);
    let (z0, z1) = (kin.elements(&y0), kin.elements(&y));
    for e in 0..4 {
        assert!((z1[e] - z0[e]).abs() < 1e-9 * z0[e].max(1e-3), "element {e}: {} to {}", z0[e], z1[e]);
    }
    assert!((t - t_ad).abs() < 0.003 * t_ad, "T {t} against T_ad {t_ad}");
    assert!(t_ad > 3200.0 && t_ad < 3450.0, "{t_ad}");
}

/// A turbulent methane jet flame with eddy dissipation on a tiny mesh, piloted like Sandia
/// flame D (Barlow & Frank 1998; its fuel too, 25 % methane in air by volume): a planar jet at
/// 4 m/s from a slot on the axis (a symmetry plane), a pilot of lean burnt gas at 1880 K beside
/// it and air co-flowing at 2 m/s. Eddy dissipation needs hot products to burn, and the
/// pilot's light the jet's edge: the flame holds, more CO2 leaves than the pilot brings, the
/// mixture fraction stays within [0, 1] and the notes give the heat released.
#[test]
fn eddy_dissipation_jet_flame_runs_on_a_tiny_mesh() {
    // the pilot: methane–air at an equivalence ratio of 0.8 burnt completely
    let pilot =
        json!([{"gas": "ch4", "mass_fraction": 0.0}, {"gas": "o2", "mass_fraction": 0.0445}, {"gas": "co2", "mass_fraction": 0.1225}, {"gas": "h2o", "mass_fraction": 0.1002}]);
    let boundaries = json!([
        {"name": "Fuel", "surfaces": ["slot"], "type": "inlet", "speed": 4.0, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 300.0},
         "species": [{"gas": "ch4", "mass_fraction": 0.156}, {"gas": "o2", "mass_fraction": 0.1965}]},
        {"name": "Pilot", "surfaces": ["pilot"], "type": "inlet", "speed": 3.0, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 1880.0}, "species": pilot},
        {"name": "Air", "surfaces": ["xmin"], "type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 300.0}},
        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let o2 = air_oxygen();
    let extra = json!({"turbulence": "standard_k_epsilon", "initial": {"type": "uniform", "velocity": [2.0, 0.0, 0.0]},
                       "species": {"carrier": "n2", "components": [{"gas": "ch4"}, {"gas": "o2", "initial": o2}, {"gas": "co2"}, {"gas": "h2o"}]}});
    let mut s = setup(extra, boundaries, None);
    s.apply(SetupEdit::SetReactionRate { physics: "Gas".into(), rate: Some(fluidcraft_case::combustion::RateModel::EddyDissipation) }).unwrap();
    let m = mesh(24, 6, [1.2, 0.3], [PatchKind::Patch, PatchKind::Patch, PatchKind::Symmetry, PatchKind::Symmetry])
        .split_patch("xmin", "slot", |x| x[1] < 0.05)
        .unwrap()
        .split_patch("xmin", "pilot", |x| x[1] < 0.1)
        .unwrap();
    let mut solver = FvSolver::new(&s, "Box", m).unwrap();
    for _ in 0..80 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let f = solver.fields();
    let get = |name: &str| f.cell_values(0, name).unwrap_or_else(|| panic!("no field {name}"));
    let (t, q, z) = (get("Temperature"), get("Heat release rate"), get("Mixture fraction"));
    let hottest = t.iter().cloned().fold(0.0, f64::max);
    let power: f64 = q.iter().zip(solver.flow.m.mesh.cell_volumes()).map(|(q, v)| q * v).sum();
    // CO2 through the pilot and the outlet, kg/s
    let d = solver.flow.density.as_ref().unwrap();
    let i = solver.flow.scalar_index("CO2 mass fraction").unwrap();
    let ni = solver.flow.m.n_internal();
    let co2 = |patch: &str| -> f64 {
        solver.flow.m.mesh.patch(patch).unwrap().faces().map(|f| d.mass_flux[f] * d.rho_ref * solver.flow.scalars[i].field.boundary[f - ni]).sum::<f64>().abs()
    };
    let (co2_in, co2_out) = (co2("pilot"), co2("xmax"));
    println!("hottest {hottest} K, heat release {power} W, CO2 {co2_in} kg/s in, {co2_out} kg/s out");
    assert!(t.iter().chain(q.iter()).all(|v| v.is_finite()));
    assert!(hottest > 1500.0 && hottest < 2400.0, "hottest {hottest}");
    assert!(power > 5e3, "heat release {power} W");
    assert!(co2_out > 1.5 * co2_in, "CO2 {co2_in} kg/s in, {co2_out} kg/s out");
    assert!(z.iter().all(|z| (0.0..=1.0).contains(z)));
    let notes = solver.report_lines().join("\n");
    println!("{notes}");
    assert!(notes.contains("Reactions (methane_1step, eddy dissipation") && notes.contains("CH4 burned"), "{notes}");
}

/// A laminar premixed flame runs down a tube of stoichiometric methane–air from its open end
/// towards the closed one, the unburnt gas at rest: lit at the open end by an ignition zone, the
/// front moves into the fresh gas at the laminar burning velocity. Behind it the burnt gas holds
/// the elements of the fresh gas and reaches its adiabatic flame temperature (complete
/// burning). The one-step rate (Westbrook & Dryer 1981) with the solver's constant conductivity
/// and diffusivities gives a burning velocity well below the measured 0.36–0.38 m/s
/// (docs/models/combustion.md): the test checks its order and reports it.
#[test]
fn premixed_flame_runs_down_a_tube() {
    let (l, n) = (0.01, 100);
    let boundaries = json!([
        {"name": "Closed end", "surfaces": ["xmin"], "type": "wall"},
        {"name": "Open end", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [0.75 * l, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "temperature": 2300.0, "duration": 1e-3});
    let s = setup(json!({"time": "transient"}), boundaries, Some(zone));
    let m = mesh(n, 1, [l, 1e-3], [PatchKind::Wall, PatchKind::Patch, PatchKind::Symmetry, PatchKind::Symmetry]);
    let mut solver = FvSolver::new(&s, "Box", m).unwrap();
    let dx = l / n as f64;
    // the front: where the temperature first rises above 1300 K from the closed end
    let front = |solver: &FvSolver| -> f64 {
        let t = &solver.flow.scalar("T").unwrap().cells;
        let i = t.iter().position(|t| *t > 1300.0).expect("a flame");
        let f = if i == 0 { 0.0 } else { (1300.0 - t[i - 1]) / (t[i] - t[i - 1]) };
        (i as f64 - 0.5 + f) * dx
    };
    let (dt, steps) = (2e-4, 120);
    let mut at = vec![];
    for step in 1..=steps {
        step_coupled(&mut solver, &mut [], dt, 8, 1e-9).unwrap();
        if step == 50 || step == steps {
            at.push((step as f64 * dt, front(&solver)));
        }
    }
    let speed = -(at[1].1 - at[0].1) / (at[1].0 - at[0].0);
    // the burnt gas 1.5 mm behind the front against complete burning at constant enthalpy
    let kin = kinetics(&s);
    let (yf, yo) = stoichiometric();
    let y0 = [yf, yo, 0.0, 0.0, 1.0 - yf - yo];
    let burnt = kin.burnt(&y0);
    let t_ad = kin.temperature(&burnt, kin.enthalpy(300.0, &y0), 2000.0);
    let c = ((at[1].1 + 1.5e-3) / dx) as usize;
    let (t, y) = (cell(&solver, "T", c), composition(&solver, c));
    println!("front at {at:?}: burning velocity {speed:.3} m/s; burnt gas {t:.0} K against T_ad {t_ad:.0} K, CO2 {:.4} against {:.4}", y[2], burnt[2]);
    assert!(at[0].1 < 0.74 * l && at[1].1 < at[0].1 - 10.0 * dx, "the flame moves into the fresh gas: {at:?}");
    assert!((0.05..0.3).contains(&speed), "burning velocity {speed} m/s");
    assert!((t - t_ad).abs() < 0.01 * t_ad, "burnt gas at {t} K, T_ad {t_ad} K");
    let (z0, z1) = (kin.elements(&y0), kin.elements(&y));
    for e in 0..3 {
        assert!((z1[e] - z0[e]).abs() < 2e-3 * z0[e], "element {e}: {} burnt, {} fresh", z1[e], z0[e]);
    }
    // the fresh gas at the closed end is still cold and unburnt
    assert!(cell(&solver, "T", 0) < 310.0 && (composition(&solver, 0)[0] - yf).abs() < 1e-6);
}

/// A flame saved in the middle of its run goes on from the file as if it had not stopped: every number of the steps
/// that follow is the same to the last bit. (The step after a flame's has two densities to know of: the one it ended
/// with, and the one its gases were last solved with. Without the second in the file, the next step took the cold
/// gas the solver had been made with for the density of the step before, and drew a flame's worth of gas in.)
#[test]
fn a_flame_goes_on_from_its_restart_file_as_if_it_had_not_stopped() {
    use fluidcraft_case::checkpoint::{Reader, Writer};
    // (the multigrid keeps its levels from step to step on the thread, and a resumed run makes them anew)
    fluidcraft_fv::solve::set_sym_solver(fluidcraft_fv::solve::SymSolver::Dic);
    let l = 0.01;
    let boundaries = json!([
        {"name": "Closed end", "surfaces": ["xmin"], "type": "wall"},
        {"name": "Open end", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [0.75 * l, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "temperature": 2300.0, "duration": 1e-3});
    let s = setup(json!({"time": "transient"}), boundaries, Some(zone));
    let make = || FvSolver::new(&s, "Box", mesh(50, 1, [l, 1e-3], [PatchKind::Wall, PatchKind::Patch, PatchKind::Symmetry, PatchKind::Symmetry])).unwrap();
    let go = |solver: &mut FvSolver| {
        for _ in 0..3 {
            step_coupled(solver, &mut [], 2e-4, 8, 1e-9).unwrap();
        }
    };
    let mut a = make();
    (0..5).for_each(|_| go(&mut a));
    let mut w = Writer::new();
    w.object("flow", &a);
    let mut b = make();
    Reader::new(w.finish()).unwrap().object("flow", &mut b).unwrap();
    go(&mut a);
    go(&mut b);
    let (da, db) = (a.flow.density.as_ref().unwrap(), b.flow.density.as_ref().unwrap());
    assert!(a.flow.scalar("T").unwrap().cells.iter().any(|t| *t > 2000.0), "a flame");
    let worst = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
    println!(
        "density {:.1e}, mass flux {:.1e}, temperature {:.1e} K",
        worst(&da.cells, &db.cells),
        worst(&da.mass_flux, &db.mass_flux),
        worst(&a.flow.scalar("T").unwrap().cells, &b.flow.scalar("T").unwrap().cells)
    );
    assert_eq!(a.flow.p.cells, b.flow.p.cells);
    assert_eq!(da.mass_flux, db.mass_flux);
    assert_eq!(da.cells, db.cells);
    assert_eq!(a.flow.scalar("T").unwrap().cells, b.flow.scalar("T").unwrap().cells);
}

/// Methane and oxygen mass fractions of methane–air (nitrogen and oxygen) at equivalence
/// ratio `phi`.
fn at_equivalence_ratio(phi: f64) -> (f64, f64) {
    let (yf, yo) = stoichiometric();
    let fuel = phi * yf / yo;
    let o2 = air_oxygen();
    // fuel per oxygen mass is φ (Y_F/Y_O)_st; Y_O = (1 − Y_F) o2
    let y_o = o2 / (1.0 + fuel * o2);
    (fuel * y_o, y_o)
}

/// The tube of [`premixed_flame_runs_down_a_tube`] at equivalence ratio `phi`, with the
/// mixture's transport (`species.transport`, mixture-averaged diffusion and the diffusion's
/// enthalpy flux) or the constant diffusivities: the burning velocity (m/s), from the front's
/// positions at 10 ms and at the end, and the burnt gas's temperature 1.5 mm behind the front.
fn tube(phi: f64, transport: bool, steps: usize, n: usize) -> (f64, f64) {
    tube_dt(phi, transport, steps, n, 2e-4)
}

fn tube_dt(phi: f64, transport: bool, steps: usize, n: usize, dt: f64) -> (f64, f64) {
    let l = 0.01;
    let boundaries = json!([
        {"name": "Closed end", "surfaces": ["xmin"], "type": "wall"},
        {"name": "Open end", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "symmetry"}]);
    let zone = json!({"name": "Spark", "shape": {"type": "box", "min": [0.75 * l, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}, "temperature": 2300.0, "duration": 1e-3});
    let (yf, yo) = at_equivalence_ratio(phi);
    let species = json!({"carrier": "n2", "components": [{"gas": "ch4", "initial": yf}, {"gas": "o2", "initial": yo}, {"gas": "co2"}, {"gas": "h2o"}]});
    let mut s = setup(json!({"time": "transient", "species": species}), boundaries, Some(zone));
    if transport {
        s.apply(SetupEdit::SetSpeciesTransport { physics: "Gas".into(), transport: Some(Default::default()) }).unwrap();
    }
    let m = mesh(n, 1, [l, 1e-3], [PatchKind::Wall, PatchKind::Patch, PatchKind::Symmetry, PatchKind::Symmetry]);
    let mut solver = FvSolver::new(&s, "Box", m).unwrap();
    let dx = l / n as f64;
    let front = |solver: &FvSolver| -> f64 {
        let t = &solver.flow.scalar("T").unwrap().cells;
        let i = t.iter().position(|t| *t > 1300.0).unwrap_or(t.len() - 1);
        let f = if i == 0 { 0.0 } else { (1300.0 - t[i - 1]) / (t[i] - t[i - 1]) };
        (i as f64 - 0.5 + f) * dx
    };
    let mut at = vec![];
    let first = (0.01 / dt).round() as usize;
    for step in 1..=steps {
        step_coupled(&mut solver, &mut [], dt, 8, 1e-9).unwrap();
        if step == first || step == steps {
            at.push((step as f64 * dt, front(&solver)));
        }
    }
    let speed = -(at[1].1 - at[0].1) / (at[1].0 - at[0].0);
    let c = (((at[1].1 + 1.5e-3) / dx) as usize).min(n - 1);
    println!("φ {phi}, transport {transport}, {n} cells: front at {at:?}, burning velocity {speed:.3} m/s, burnt gas {:.0} K", cell(&solver, "T", c));
    (speed, cell(&solver, "T", c))
}

/// The same tube with the mixture's transport: the gases' conductivity, viscosity and
/// diffusivities from kinetic theory at the local temperature and composition (Wilke,
/// Mathur–Saxena, mixture-averaged diffusion) and the enthalpy the diffusing gases carry. The
/// conductivity of the hot gas, three to four times the cold one's, roughly doubles the burning
/// velocity of the constant transport: 0.153 m/s at these steps (0.173 at Δt = 0.1 ms, 0.181 at
/// 0.05 ms; the same on 0.05 and 0.025 mm cells), still half the measured 0.36–0.38 m/s of
/// stoichiometric methane–air (docs/models/combustion.md): what is left is the one-step rate's.
/// The burnt gas still reaches its adiabatic flame temperature.
#[test]
fn premixed_flame_with_mixture_transport_burns_faster() {
    let (speed, t) = tube(1.0, true, 100, 100);
    assert!((0.13..0.18).contains(&speed), "burning velocity {speed} m/s");
    assert!((t - 2327.0).abs() < 0.01 * 2327.0, "burnt gas at {t} K");
}

/// The burning velocity against the equivalence ratio, with and without the mixture's
/// transport, at Δt = 0.1 ms on 0.1 mm cells (a measurement for the validation case
/// fv-premixed-flame-speed-methane, about a minute: `cargo test -p fluidcraft-fv --profile fast
/// --test combustion -- --ignored`). Measured: φ 0.8 0.072 and 0.103 m/s, φ 1 0.098 and 0.173,
/// φ 1.2 0.093 and 0.182 (constant, mixture-averaged).
#[test]
#[ignore]
fn burning_velocity_against_the_equivalence_ratio() {
    for phi in [0.8, 1.0, 1.2] {
        for transport in [false, true] {
            tube_dt(phi, transport, 240, 100, 1e-4);
        }
    }
}
