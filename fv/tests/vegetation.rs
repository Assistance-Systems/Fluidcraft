// SPDX-License-Identifier: AGPL-3.0-or-later
//! Trees and other vegetation in the wind (`fluidcraft_fv::vegetation`) against exact solutions.
//!
//! * **Drag.** Along a channel that plants fill the pressure falls by ρ C_d a u² per metre.
//! * **Turbulence among plants in a uniform wind.** Far inside, what the leaves make and what
//!   they break up balance the dissipation. Without shear the k and ε equations leave
//!   ε = C_d a (β_p u³ − β_d u k) and C2 ε = C_d a (C_ε4 β_p u³ − C_ε5 β_d u k), so
//!
//!   ```text
//!   k/u² = (β_p/β_d) (C2 − C_ε4) / (C2 − C_ε5)
//!   ```
//!
//!   and the k-ω models give the same with 1 + β/β* for C2.
//! * **The wind deep in a forest.** In a uniform forest much deeper than its drag length and
//!   without a pressure gradient the wind dies out downwards from the treetops (z = 0) as
//!   U = U_h exp(b z), with k = K U², ε = E C_d a U³ and so ν_t = C_μ K² U / (E C_d a). The three
//!   equations then say, with B = b/(C_d a),
//!
//!   ```text
//!   momentum:  2 C_μ K² B² = E
//!   k:         ½ + β_p + (3/σ_k − β_d) K = E
//!   ε:         ½ C1 + C_ε4 β_p + (6/σ_ε − C_ε5 β_d) K = C2 E
//!   ```
//!
//!   (the ½ is the shear's production, 3/σ_k and 6/σ_ε the diffusion), two linear equations for K
//!   and E, and B from the first. With ω = W C_d a U the k-ω models give 2 K B² = W,
//!   ½ + β_p + (3σ_k − β_d) K = β* K W and
//!   ½ γ + (C_ε4 − 1) β_p + (σ_ω + σ_d − (C_ε5 − 1) β_d) K = β K W.
//!
//! The exponential wind is the profile that Inoue (1963, J. Meteorol. Soc. Japan 41, 317–326)
//! gives for the inside of canopies from a mixing length that does not change with the height;
//! here it comes out of the turbulence model.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::vegetation::{CanopyConstants, CanopyTurbulence};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vegetation::{join_turbulence, Leaves};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};

/// So small that nothing but the turbulence mixes, not even in the realizable k-ε model's √(ν ε).
const NU: f64 = 1e-9;

/// A channel from x = 0 to `size[0]` and y = −`size[1]` to 0 in `n` cells, 1 m deep.
fn channel(n: [usize; 2], size: [f64; 2], sides: PatchKind) -> PolyMesh {
    BlockMesh::new_2d(n[0], n[1], [0.0, -size[1]], [size[0], 0.0], 1.0)
        .shape(CellShape::Hex)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", sides)
        .side(3, "top", sides)
        .build()
        .unwrap()
}

/// Fill `s` with plants of C_d a = `rate` (1/m) whose turbulence is `turbulence`.
fn plant(s: &mut Simple, rate: f64, turbulence: &str) {
    let zone: fluidcraft_case::zones::PhysicsZone = serde_json::from_value(json!({
        "name": "Forest", "shape": {"type": "box", "min": [-1e3, -1e3, -1e3], "max": [1e3, 1e3, 1e3]},
        "model": {"type": "vegetation", "leaf_area_density": rate / 0.2, "drag": 0.2, "turbulence": {"constants": turbulence}}}))
    .unwrap();
    let fluidcraft_case::zones::ZoneModel::Vegetation(v) = &zone.model else { unreachable!() };
    let leaves = Leaves::from_zone(&zone, v, &s.m, [0.0, 1.0, 0.0]).unwrap();
    assert!(leaves.canopy().cd_a.iter().all(|r| (r - rate).abs() < 1e-12 * rate));
    assert_eq!(join_turbulence(s.turbulence.as_mut(), vec![leaves.canopy()]), None);
    s.add_momentum_source(Box::new(leaves));
}

/// No wall anywhere near: the distances the models blend their constants with are far.
fn far_from_walls(s: &mut Simple) {
    s.turbulence.as_mut().unwrap().y.iter_mut().for_each(|y| *y = 1e9);
}

fn constants(id: &str) -> CanopyConstants {
    serde_json::from_value::<CanopyTurbulence>(json!({"constants": id})).unwrap().constants().unwrap()
}

/// k and ω in every cell, ω = ε/(β* k) with a k-ε model.
fn turbulence_of(s: &Simple) -> (Vec<f64>, Vec<f64>) {
    let model = &s.turbulence.as_ref().unwrap().model;
    let k = model.k().unwrap().to_vec();
    let omega = match model.omega() {
        Some(w) => w.into_owned(),
        None => model.epsilon().unwrap().iter().zip(&k).map(|(e, k)| e / (0.09 * k)).collect(),
    };
    (k, omega)
}

/// k/u² far inside plants of C_d a = 0.5 1/m in a uniform wind of 2 m/s that arrives with much
/// less turbulence.
fn far_inside(model: Model) -> f64 {
    let (u, rate) = (2.0, 0.5);
    let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0))];
    let settings = Settings { nu: NU, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(channel([200, 2], [20.0, 0.2], PatchKind::Symmetry)), &bcs, settings).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s.enable_turbulence(model, WallTreatment::WallFunctions, Inflow { k: 0.01 * u * u, omega: 5.0 }, &[]).unwrap();
    far_from_walls(&mut s);
    plant(&mut s, rate, "liu1996");
    let (it, r) = s.solve(1e-8, 1000, |_, _| {});
    assert!(r.finite(), "{model:?}: {r:?}");
    // the drag alone moves the pressure: C_d a u² per metre
    let cc = s.m.mesh.cell_centres();
    let at = |x: f64| (0..s.m.n_cells()).min_by(|&a, &b| (cc[a][0] - x).abs().total_cmp(&(cc[b][0] - x).abs())).unwrap();
    let (a, b) = (at(5.0), at(15.0));
    let gradient = (s.p.cells[a] - s.p.cells[b]) / (cc[b][0] - cc[a][0]);
    assert!((gradient / (rate * u * u) - 1.0).abs() < 2e-3, "{model:?}: {gradient} m/s² of pressure gradient");
    let k = turbulence_of(&s).0[at(19.0)] / (u * u);
    println!("{}: {it} iterations, k/u² = {k:.6} far inside", model.label());
    k
}

#[test]
fn the_turbulence_far_inside_plants_is_the_balance_of_their_terms() {
    let q = constants("liu1996");
    let exact = |c2: f64| q.beta_p / q.beta_d * (c2 - q.c_e4) / (c2 - q.c_e5);
    for (model, c2) in [
        (Model::StandardKEpsilon { kato_launder: false }, 1.92),
        (Model::RngKEpsilon { kato_launder: false }, 1.68),
        (Model::RealizableKEpsilon, 1.9),
        (Model::KOmega, 1.0 + 0.0708 / 0.09),
        (Model::KOmegaSst, 1.0 + 0.0828 / 0.09),
        (Model::Earsm, 1.0 + 0.0828 / 0.09),
    ] {
        let (k, e) = (far_inside(model), exact(c2));
        assert!((k / e - 1.0).abs() < 5e-3, "{model:?}: k/u² = {k:.5}, exact {e:.5}");
    }
}

/// The wind deep in a uniform forest: U = U_h exp(rate C_d a z), k = `k` U², ω = `omega` C_d a U.
#[derive(Clone, Copy, Debug)]
struct Deep {
    rate: f64,
    k: f64,
    omega: f64,
}

/// The exact solution of a k-ε model with constants [C_μ, C1, C2, σ_k, σ_ε] (above).
fn deep_k_epsilon([c_mu, c1, c2, sigma_k, sigma_e]: [f64; 5], q: CanopyConstants) -> Deep {
    let (a, b) = (0.5 + q.beta_p, 3.0 / sigma_k - q.beta_d);
    let k = (c2 * a - 0.5 * c1 - q.c_e4 * q.beta_p) / (6.0 / sigma_e - q.c_e5 * q.beta_d - c2 * b);
    let e = a + b * k;
    Deep { rate: (e / (2.0 * c_mu)).sqrt() / k, k, omega: e / (c_mu * k) }
}

/// The exact solution of a k-ω model with constants [β*, β, γ, σ_k, σ_ω, σ_d] (above).
fn deep_k_omega([beta_star, beta, gamma, sigma_k, sigma_w, sigma_d]: [f64; 6], q: CanopyConstants) -> Deep {
    let (a, b, c) = (0.5 + q.beta_p, 3.0 * sigma_k - q.beta_d, beta / beta_star);
    let k = (c * a - 0.5 * gamma - (q.c_e4 - 1.0) * q.beta_p) / (sigma_w + sigma_d - (q.c_e5 - 1.0) * q.beta_d - c * b);
    let omega = (a + b * k) / (beta_star * k);
    Deep { rate: (omega / (2.0 * k)).sqrt(), k, omega }
}

/// Run the top of a deep forest with `model`, its treetops, its floor and its inflow at the
/// exact solution, and give the largest errors of U, k and ω in the downwind half.
fn deep_forest(model: Model, plants: &str, exact: Deep) -> [f64; 3] {
    let (rate, uh) = (0.5, 3.0);
    let height = 1.5 / (exact.rate * rate);
    let wind = move |y: f64| uh * (exact.rate * rate * y).exp();
    let air = move |y: f64| Inflow { k: exact.k * wind(y).powi(2), omega: exact.omega * rate * wind(y) };
    let along = || FlowBc::inlet(move |x| [wind(x[1]), 0.0, 0.0]);
    let bcs = [("inlet", along()), ("outlet", FlowBc::Outlet(0.0)), ("bottom", along()), ("top", along())];
    let settings = Settings { nu: NU, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() };
    let mut s = Simple::new(FvMesh::new(channel([20, 40], [20.0, height], PatchKind::Patch)), &bcs, settings).unwrap();
    // a start that is not the answer: the treetops' wind and turbulence everywhere
    s.set_velocity(move |_| [uh, 0.0, 0.0]);
    s.enable_turbulence(model, WallTreatment::WallFunctions, air(0.0), &[]).unwrap();
    far_from_walls(&mut s);
    for patch in [0, 2, 3] {
        s.turbulence.as_mut().unwrap().set_inflow(&s.m, patch, NU, &|x| air(x[1]));
    }
    plant(&mut s, rate, plants);
    let (it, r) = s.solve(1e-8, 4000, |_, _| {});
    assert!(r.finite(), "{model:?}: {r:?}");
    let (k, omega) = turbulence_of(&s);
    let mut worst = [0.0f64; 3];
    for (c, x) in s.m.mesh.cell_centres().iter().enumerate().filter(|(_, x)| x[0] > 10.0) {
        let e = air(x[1]);
        for (w, v) in worst.iter_mut().zip([s.u[0].cells[c] / wind(x[1]), k[c] / e.k, omega[c] / e.omega]) {
            *w = w.max((v - 1.0).abs());
        }
    }
    println!(
        "{} with {plants}: U = U_h exp({:.4} C_d a z), k = {:.5} U², u*/U_h = {:.3}; {it} iterations, largest errors {:.2} % (U), {:.2} % (k), {:.2} % (ω)",
        model.label(),
        exact.rate,
        exact.k,
        (0.5 / exact.rate).sqrt(),
        100.0 * worst[0],
        100.0 * worst[1],
        100.0 * worst[2]
    );
    worst
}

const STANDARD: [f64; 5] = [0.09, 1.44, 1.92, 1.0, 1.3];

#[test]
fn the_wind_dies_out_exponentially_into_a_deep_forest() {
    let model = Model::StandardKEpsilon { kato_launder: false };
    for plants in ["katul2004", "liu1996", "green1992"] {
        let worst = deep_forest(model, plants, deep_k_epsilon(STANDARD, constants(plants)));
        assert!(worst.iter().all(|e| *e < 0.01), "{plants}: {worst:?}");
    }
    // the outer constants of k-ω SST (no wall near), its cross-diffusion 2 σ_ω2 ∇k·∇ω/ω
    let sst = [0.09, 0.0828, 0.44, 1.0, 0.856, 2.0 * 0.856];
    // Wilcox 2006
    let wilcox = [0.09, 0.0708, 13.0 / 25.0, 0.6, 0.5, 0.125];
    for (model, c) in [(Model::KOmegaSst, sst), (Model::KOmega, wilcox)] {
        let worst = deep_forest(model, "katul2004", deep_k_omega(c, constants("katul2004")));
        assert!(worst.iter().all(|e| *e < 0.01), "{model:?}: {worst:?}");
    }
}

/// The air of the case tests: 1.2 kg/m³, c_p 1000 J/(kg·K).
fn setup(turbulence: &str, energy: bool, model: Value) -> Setup {
    let mut physics = json!({"name": "Wind", "phases": {"type": "single", "material": "Air"}, "time": "steady",
        "turbulence": turbulence, "gravity": [0.0, -9.81, 0.0], "initial": {"type": "uniform", "velocity": [2.0, 0.0, 0.0]}});
    if energy {
        physics["energy"] = json!({"initial_temperature": 300.0});
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5,
                       "thermal": {"conductivity": 0.025, "specific_heat": 1000.0, "expansion": 0.0}}],
        "physics": [physics],
        "regions": [{"name": "Street", "physics": "Wind",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": [{"name": "Trees", "shape": {"type": "box", "min": [5.0, -10.0, -10.0], "max": [15.0, 10.0, 10.0]}, "model": model}],
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["bottom", "top"], "type": "wall", "slip": true}]}]
    }))
    .unwrap()
}

fn run(setup: &Setup, steps: usize) -> FvSolver {
    let mut s = FvSolver::new(setup, "Street", channel([100, 2], [20.0, 0.4], PatchKind::Symmetry)).unwrap();
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    s
}

/// The number after `label` in the note of the zone.
fn figure(notes: &[String], label: &str) -> f64 {
    let line = notes.iter().find(|n| n.starts_with("Zone Trees:")).unwrap_or_else(|| panic!("no note: {notes:?}"));
    let rest = &line[line.find(label).unwrap_or_else(|| panic!("no {label} in {line}")) + label.len()..];
    rest.split_whitespace().next().unwrap().trim_end_matches(',').parse().unwrap()
}

/// The mean of field `name` over the cells with their centre between x = `a` and `b`.
fn mean(s: &FvSolver, name: &str, a: f64, b: f64) -> f64 {
    use fluidcraft_case::field::FieldSource;
    let v = s.cell_values(0, name).unwrap_or_else(|| panic!("no field {name}: {:?}", s.names(0)));
    let cc = s.flow.m.mesh.cell_centres();
    let cells: Vec<usize> = (0..cc.len()).filter(|&c| cc[c][0] > a && cc[c][0] < b).collect();
    cells.iter().map(|&c| v[c]).sum::<f64>() / cells.len() as f64
}

#[test]
fn trees_across_a_channel_take_their_pressure_drop_and_cool_the_air() {
    // C_d a = 0.2 · 1.5 = 0.3 1/m over 10 m at 2 m/s: Δp = 1.2 · 0.3 · 4 · 10 = 14.4 Pa, a force
    // of 14.4 Pa · 0.4 m²; 300 W/m³ over 10 m cool the air by 300 · 10/(1.2 · 1000 · 2) = 1.25 K
    let trees = json!({"type": "vegetation", "plant": "tree", "leaf_area_density": 1.5, "drag": 0.2, "cooling": 300.0});
    let s = run(&setup("k_omega_sst", true, trees), 400);
    let notes = s.report_lines();
    println!("{notes:#?}");
    let force = figure(&notes, "force x");
    assert!((force / (14.4 * 0.4) - 1.0).abs() < 2e-3, "{notes:?}");
    assert!((figure(&notes, "mean speed among the leaves") - 2.0).abs() < 2e-3, "{notes:?}");
    assert!((figure(&notes, "heat taken from the air") - 300.0 * 4.0).abs() < 0.5, "{notes:?}");
    let drop = mean(&s, "Pressure", 0.0, 4.0) - mean(&s, "Pressure", 16.0, 20.0);
    assert!((drop / 14.4 - 1.0).abs() < 2e-3, "Δp = {drop} Pa");
    let cooler = mean(&s, "Temperature", 0.0, 4.0) - mean(&s, "Temperature", 16.0, 20.0);
    assert!((cooler / 1.25 - 1.0).abs() < 2e-3, "ΔT = {cooler} K");
    // the trees make turbulence: from 6e-4 m²/s² at the inlet to what their terms balance at
    let k = mean(&s, "Turbulent kinetic energy", 13.0, 15.0);
    assert!(k > 0.3, "k = {k} m²/s² among the trees");
}

#[test]
fn a_model_without_the_terms_takes_the_drag_and_says_so() {
    let trees = json!({"type": "vegetation", "leaf_area_density": 1.5, "drag": 0.2});
    for (turbulence, why) in [("spalart_allmaras", "has no terms for the turbulence that plants make"), ("ssg_lrr_rsm", "has no terms for the turbulence that plants make")] {
        let s = run(&setup(turbulence, false, trees.clone()), 200);
        let notes = s.report_lines();
        assert!((figure(&notes, "force x") / (14.4 * 0.4) - 1.0).abs() < 1e-2, "{turbulence}: {notes:?}");
        let said = s.warnings();
        assert!(said.iter().any(|w| w.contains("vegetation \"Trees\"") && w.contains(why) && w.contains("only the plants' drag acts")), "{turbulence}: {said:?}");
    }
    // with drag alone asked for there is nothing to say, and nothing for a laminar flow
    let drag_only = json!({"type": "vegetation", "leaf_area_density": 1.5, "drag": 0.2, "turbulence": {"constants": "drag_only"}});
    for (turbulence, model) in [("spalart_allmaras", &drag_only), ("laminar", &trees), ("k_omega_sst", &trees)] {
        let s = run(&setup(turbulence, false, model.clone()), 5);
        assert!(s.warnings().is_empty(), "{turbulence}: {:?}", s.warnings());
    }
}
