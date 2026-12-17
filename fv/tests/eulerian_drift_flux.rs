// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Eulerian model's gas hold-up against the drift-flux relation of Zuber & Findlay (1965) with
//! Ishii's (1977, ANL-77-47) constants for bubbly flow (validation case `eulerian-drift-flux-ishii`):
//!
//! ⟨α⟩ = ⟨j_g⟩ / (C₀ ⟨j⟩ + V_gj),  C₀ = 1.2 − 0.2 √(ρ_g/ρ_f) (round tubes, ANL-77-47 eq. 68),
//! V_gj = √2 (σ g Δρ/ρ_f²)^(1/4) (1 − α)^(3/2) (distorted-bubble regime),
//!
//! in a column of still water fed with gas through the floor at the superficial velocity j_g, with
//! bubbles of 6 mm (in the distorted regime) and the Ishii–Zuber drag law. The constants are read
//! from the case's `reference.csv`.

use fluidcraft_case::eulerian::{column_holdup, Pair};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::eulerian_run;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

fn column(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

fn setup(eulerian: Value, boundaries: Value) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": boundaries}]
    }))
    .unwrap()
}

fn pair_of(s: &Setup) -> Pair {
    let phys = s.physics.by_name("Water").unwrap();
    let mut e = phys.eulerian.clone().unwrap();
    e.refresh(s, phys);
    e.phases[0].pair(s, phys).unwrap()
}

/// A number of the case's `reference.csv`.
fn reference(metric: &str) -> f64 {
    let path = format!("{}/../validation/eulerian-drift-flux-ishii/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).skip(1) {
        let mut f = line.splitn(4, ',');
        let (_, m, v) = (f.next().unwrap(), f.next().unwrap(), f.next().unwrap());
        if m == metric {
            return v.parse().unwrap_or_else(|_| panic!("{path}: {metric}: {v}"));
        }
    }
    panic!("{path}: no row for {metric}");
}

/// Zuber & Findlay's relation with Ishii's C₀ and drift velocity, by fixed point: the hold-up
/// for superficial velocities `j_g` and `j_l` (m/s) of air bubbles in water.
fn zuber_findlay_holdup(pair: &Pair, j_g: f64, j_l: f64) -> f64 {
    let g = 9.80665;
    let c0 = 1.2 - 0.2 * (pair.rho_d / pair.rho_c).sqrt();
    let v_inf = 2f64.sqrt() * (pair.surface_tension * g * (pair.rho_c - pair.rho_d) / pair.rho_c.powi(2)).powf(0.25);
    let mut a: f64 = 0.05;
    for _ in 0..500 {
        let next = j_g / (c0 * (j_g + j_l) + v_inf * (1.0 - a).powf(1.5));
        a = 0.5 * (a + next);
    }
    a
}

/// A 2-D column 0.08 m × 0.32 m of 8 × 32 cells, air through the whole floor at `jg`, a
/// degassing top: the hold-up after `t_end` s and its mean across the width in eight strips, with
/// the Ishii–Zuber drag law for bubbles of 6 mm (the lift and wall-lubrication forces off when
/// `lateral_forces` is false).
fn column_run(jg: f64, t_end: f64, lateral_forces: bool) -> (f64, Pair, Vec<f64>) {
    let interaction = if lateral_forces {
        json!({"drag": {"type": "ishii_zuber"}})
    } else {
        json!({"drag": {"type": "ishii_zuber"}, "lift": {"type": "none"}, "wall_lubrication": {"type": "none"}})
    };
    let s = setup(
        json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006, "interaction": interaction}]}),
        json!([{"name": "Sparger", "surfaces": ["bottom"], "type": "inlet", "speed": 0.0, "direction": [0.0, 1.0, 0.0],
                "eulerian": {"type": "inflow", "phases": [{"phase": "Air", "fraction": 1.0, "velocity": [0.0, jg, 0.0]}]}},
               {"name": "Walls", "surfaces": ["left", "right"], "type": "wall"},
               {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "eulerian": {"type": "degassing"}}]),
    );
    let pair = pair_of(&s);
    let (mut run, notes) = eulerian_run(&s, "Column", column(8, 32, 0.08, 0.32)).unwrap();
    assert!(notes.iter().any(|n| n.contains("Ishii")), "{notes:?}");
    let mut t = 0.0;
    let mut history = Vec::new();
    while t < t_end {
        let dt = run.max_dt().unwrap().min(0.02);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        t += dt;
        if history.len() < 3 && t >= t_end * (history.len() + 1) as f64 / 3.0 - 1e-9 {
            history.push((t, run.solver.holdup()));
        }
    }
    // how uniform the column is: the mean over each fifth of the height, and across the width
    let cc = run.solver.m.mesh.cell_centres();
    let (mut rows, mut cols) = ([(0.0, 0.0); 5], [(0.0, 0.0); 8]);
    for (c, p) in cc.iter().enumerate() {
        let (r, k) = (((p[1] / 0.32 * 5.0) as usize).min(4), ((p[0] / 0.08 * 8.0) as usize).min(7));
        rows[r] = (rows[r].0 + run.solver.alpha[c], rows[r].1 + 1.0);
        cols[k] = (cols[k].0 + run.solver.alpha[c], cols[k].1 + 1.0);
    }
    let fmt = |v: &[(f64, f64)]| v.iter().map(|(a, n)| format!("{:.4}", a / n)).collect::<Vec<_>>().join(" ");
    let width: Vec<f64> = cols.iter().map(|(a, n)| a / n).collect();
    println!(
        "  hold-up at t = {}; fifths of the height from the floor: {}; across the width: {}",
        history.iter().map(|(t, a)| format!("{t:.1} s {a:.5}")).collect::<Vec<_>>().join(", "),
        fmt(&rows),
        fmt(&cols)
    );
    let (ed, ec) = run.solver.imbalance();
    let l = run.solver.ledger;
    assert!(ed.abs() < 1e-12 * l.dispersed_in.max(1e-12) && ec.abs() < 1e-12 * l.continuous0, "what came in left or is held up: {ed} {ec}");
    assert!(run.solver.last.alpha_min >= 0.0 && run.solver.last.alpha_max <= 1.0);
    (run.solver.holdup(), pair, width)
}

/// The constants and the reference hold-ups of the case file are what the correlation gives for
/// the model's own fluid properties.
#[test]
fn the_reference_numbers_are_the_correlation_of_the_published_constants() {
    let s = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.006}]}), json!([]));
    let pair = pair_of(&s);
    let c0 = 1.2 - 0.2 * (pair.rho_d / pair.rho_c).sqrt();
    assert!((c0 / reference("c0_round_tube") - 1.0).abs() < 1e-3, "{c0}");
    let v_inf = 2f64.sqrt() * (pair.surface_tension * 9.80665 * (pair.rho_c - pair.rho_d) / pair.rho_c.powi(2)).powf(0.25);
    assert!((v_inf / reference("vgj_distorted_m_per_s") - 1.0).abs() < 1e-3, "{v_inf}");
    for (jg, key) in [(0.01, "holdup_jg0.01"), (0.02, "holdup_jg0.02")] {
        let a = zuber_findlay_holdup(&pair, jg, 0.0);
        assert!((a / reference(key) - 1.0).abs() < 2e-3, "{key}: {a}");
    }
}

/// Bubbles of 6 mm in a still column: the hold-up follows Zuber & Findlay's relation with Ishii's
/// constants within 12 % (the scatter of the data behind the correlation is of that size, and the
/// two exponents of (1 − α) that the literature gives differ by up to 2.5 % at these hold-ups).
#[test]
fn a_bubble_column_holds_up_what_zuber_and_findlay_with_ishiis_constants_say() {
    let mut worst: f64 = 0.0;
    for (jg, key) in [(0.01, "holdup_jg0.01"), (0.02, "holdup_jg0.02")] {
        let (holdup, pair, _) = column_run(jg, 6.0, true);
        let published = reference(key);
        let own = column_holdup(&pair, jg);
        let e = holdup / published - 1.0;
        println!(
            "j_g {jg} m/s: hold-up {holdup:.5}; Zuber-Findlay with Ishii's constants {published:.5} ({:+.1} %); the drag law's own drift-flux balance {own:.5} ({:+.1} %)",
            100.0 * e,
            100.0 * (holdup / own - 1.0)
        );
        worst = worst.max(e.abs());
        assert!((holdup / own - 1.0).abs() < 0.15, "against the drag law's own balance: {holdup} {own}");
    }
    println!("worst error against the correlation: {:.1} %", 100.0 * worst);
    assert!(worst < 0.12, "{worst}");
}

/// With the lift and wall-lubrication forces off the column is one-dimensional and holds up what
/// the drag law's own balance says (and, the drag being Ishii and Zuber's, what the correlation
/// says with C₀ = 1): the shortfall of the full run is the lateral profile and the recirculation
/// that those forces start, not the drag law.
#[test]
fn without_the_lateral_forces_the_column_is_one_dimensional_and_holds_up_the_drag_balance() {
    let jg = 0.01;
    let (holdup, pair, width) = column_run(jg, 6.0, false);
    let own = column_holdup(&pair, jg);
    let published = reference("holdup_jg0.01");
    println!(
        "lateral forces off: hold-up {holdup:.5}; the drag law's own balance {own:.5} ({:+.2} %); Zuber-Findlay with Ishii's constants {published:.5} ({:+.1} %)",
        100.0 * (holdup / own - 1.0),
        100.0 * (holdup / published - 1.0)
    );
    assert!((holdup / own - 1.0).abs() < 0.02, "{holdup} {own}");
    let (lo, hi) = width.iter().fold((f64::MAX, f64::MIN), |(l, h), a| (l.min(*a), h.max(*a)));
    assert!(hi / lo < 1.05, "uniform across the width: {width:?}");
    assert!((holdup / published - 1.0).abs() < 0.05, "{holdup} {published}");
}
