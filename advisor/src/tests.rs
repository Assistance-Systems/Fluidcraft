// SPDX-License-Identifier: AGPL-3.0-or-later
use super::*;
use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};

fn fv(turbulence: Turbulence, speed: f64) -> Facts {
    Facts {
        solver: SolverKind::Fv,
        flow: Some(Flow { speed, nu: 1.5e-5, length: 1.0, frontal: 1.0, frontal_area: 1.0 }),
        physics: Some(Physics { name: "Fluid".into(), time: Time::Steady, turbulence, wall_treatment: WallTreatment::AllYPlus, free_surface: false, moving_body: false }),
        domain: Some(DomainFacts {
            region: "Tunnel".into(),
            x_min: 6.0,
            x_max: 6.0,
            y_min: 3.5,
            y_max: 3.5,
            z_min: 3.5,
            z_max: 3.5,
            body: 1.0,
            cross_section: 64.0,
            size: [1.0; 3],
        }),
        stopping: StoppingFacts { watched: vec!["Drag coefficient".into()], suggest: None },
        ..Default::default()
    }
}

fn rules(f: &Facts) -> Vec<String> {
    advise(f).into_iter().map(|i| i.rule).collect()
}

#[test]
fn catalog_ids_are_unique_and_every_raised_rule_is_in_it() {
    let mut ids: Vec<&str> = RULES.iter().map(|r| r.id).collect();
    ids.sort();
    ids.dedup();
    assert_eq!(ids.len(), RULES.len());
    assert!(RULES.iter().all(|r| r.id.starts_with("bp.") && !r.why.is_empty() && !r.source.is_empty()));
    // a deliberately bad case raises many rules: all must be catalogued
    let mut f = fv(Turbulence::Laminar, 50.0);
    f.domain.as_mut().unwrap().x_min = 0.5;
    f.domain.as_mut().unwrap().cross_section = 4.0;
    f.inlet = Some(InletFacts { region: "Tunnel".into(), boundary: "Inlet".into(), intensity: 0.2, viscosity_ratio: 1000.0, wind: false });
    f.run = Some(RunFacts { finished: true, steady: true, residual_drop: Some(("Ux".into(), 1.5)), ..Default::default() });
    for i in advise(&f) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn default_wind_tunnel_follows_best_practice() {
    // 10 m/s over 1 m of air: Re 6.7e5, the transition model, template domain, a criterion on drag
    let f = fv(Turbulence::KOmegaSstGamma, 10.0);
    assert!(advise(&f).iter().all(|i| i.severity == Severity::Info), "{:?}", advise(&f));
    let v = verdict(&advise(&f), None, &f.study);
    assert_eq!(v.stage, Stage::ReadyToRun);
}

#[test]
fn reynolds_number_picks_the_regime() {
    // 100 m/s over 1 m of air: Re 6.7e6, transition at Re_x 6.4e5 (1 %), so 90 % is turbulent
    let high = advise(&fv(Turbulence::Laminar, 100.0));
    let i = high.iter().find(|i| i.rule == "bp.physics.laminar_at_high_re").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["turbulence"], "k_omega_sst_gamma");
    // 10 m/s: laminar over 96 % of the body, so a laminar run is not flagged as wrong
    assert!(!rules(&fv(Turbulence::Laminar, 10.0)).contains(&"bp.physics.laminar_at_high_re".to_string()));
    assert!(!rules(&fv(Turbulence::Laminar, 0.01)).contains(&"bp.physics.laminar_at_high_re".to_string()));
    // Re = 0.01 · 1 / 1.5e-5 = 667: laminar
    let low = advise(&fv(Turbulence::KOmegaSst, 0.01));
    let i = low.iter().find(|i| i.rule == "bp.physics.turbulence_at_low_re").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().params["turbulence"], "laminar");
    // Re 6.7e4: transitional tip
    assert!(rules(&fv(Turbulence::KOmegaSst, 1.0)).contains(&"bp.physics.transitional".to_string()));
    // the lattice Boltzmann solver has no model to pick
    let mut lbm = fv(Turbulence::Laminar, 100.0);
    lbm.solver = SolverKind::Lbm;
    assert!(!rules(&lbm).iter().any(|r| r.starts_with("bp.physics")));
}

#[test]
fn small_domain_and_blockage_get_fixes_that_meet_the_rule() {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    let d = f.domain.as_mut().unwrap();
    d.x_min = 1.0;
    d.x_max = 3.0;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.domain.size").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("−X 1.0 (at least 2), +X 3.0 (at least 5)"), "{}", i.message);
    let fix = i.fix.unwrap();
    assert_eq!(fix.command, "region.set");
    let d = &fix.params["domain"];
    assert_eq!((d["x_min"].as_f64(), d["x_max"].as_f64(), d["y_min"].as_f64(), d["z_max"].as_f64()), (Some(2.0), Some(5.0), Some(3.5), Some(3.5)));
    assert_eq!((d["unit"].as_str(), d["automatic"].as_bool()), (Some("part_lengths"), Some(false)));
    // the fix is a domain region.set takes
    let _: fluidcraft_case::setup::Domain = serde_json::from_value(d.clone()).unwrap();
    // a cube with 2 of its lengths before it, to its sides, under it and over it: what every wind tunnel had once
    let room = |x: f64, sides: f64, ground: bool| {
        let mut f = fv(Turbulence::KOmegaSst, 10.0);
        let d = f.domain.as_mut().unwrap();
        (d.x_min, d.y_min, d.y_max, d.z_min, d.z_max) = (x, sides, sides, if ground { 0.0 } else { sides }, sides);
        d.cross_section = (1.0 + 2.0 * sides) * (1.0 + sides + d.z_min);
        advise(&f).into_iter().find(|i| i.rule == "bp.domain.blockage")
    };
    let i = room(2.0, 2.0, false).unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("the inlet is 2.0 body lengths before it, and it fills 4.0 % of the flow's way") && i.message.contains("about 20 % too high"), "{}", i.message);
    // the fix is the room it needs, and no advice is left with it
    let p = &i.fix.unwrap().params["domain"];
    let side = |k: &str| p[k].as_f64().unwrap();
    assert_eq!([side("x_min"), side("x_max"), side("y_min"), side("y_max"), side("z_min"), side("z_max")], [5.5, 6.0, 3.1, 3.1, 3.1, 3.1]);
    assert!(room(5.5, 3.1, false).is_none());
    // on the ground the air sees twice as much of it
    let i = room(2.0, 2.0, true).unwrap();
    assert!(i.message.contains("6.7 %") && i.message.contains("about 37 % too high"), "{}", i.message);
    assert_eq!(i.fix.unwrap().params["domain"]["z_min"], 0.0);
    // more to the sides alone does not do: the inlet is as close
    assert_eq!(room(2.0, 8.0, true).unwrap().severity, Severity::Warning);
    // a little small: told, not warned about
    assert_eq!(room(5.0, 3.0, true).unwrap().severity, Severity::Info);
}

#[test]
fn a_body_on_the_floor_is_not_asked_for_room_below() {
    // a platform standing on the sea: nothing below it, and the floor stays where it is
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    let d = f.domain.as_mut().unwrap();
    d.z_min = 0.0;
    assert!(!rules(&f).contains(&"bp.domain.size".to_string()));
    let d = f.domain.as_mut().unwrap();
    d.x_min = 1.0;
    d.cross_section = 9.0;
    let a = advise(&f);
    let i = a.iter().find(|i| i.rule == "bp.domain.size").unwrap();
    assert!(!i.message.contains("−Z"), "{}", i.message);
    assert_eq!(i.fix.as_ref().unwrap().params["domain"]["z_min"], 0.0);
    let i = a.iter().find(|i| i.rule == "bp.domain.blockage").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["domain"]["z_min"], 0.0);
}

#[test]
fn a_grounded_body_in_uniform_wind_is_offered_a_wind_profile() {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.inlet = Some(InletFacts { region: "Tunnel".into(), boundary: "Inlet".into(), intensity: 0.01, viscosity_ratio: 10.0, wind: false });
    assert!(!rules(&f).contains(&"bp.boundary.wind_profile".to_string()));
    f.domain.as_mut().unwrap().z_min = 0.0;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.boundary.wind_profile").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().command, "boundary.wind");
    assert!(i.message.contains("right for a car") && i.message.contains("A building"), "{}", i.message);
    // a road that moves with the air is a car's, and needs none
    let road = fluidcraft_case::rotation::WallMotion::Slides { velocity: [10.0, 0.0, 0.0] };
    f.rotation = Some(crate::RotationFacts { moving_walls: vec![("Tunnel".into(), "Road".into(), road)], ..Default::default() });
    assert!(!rules(&f).contains(&"bp.boundary.wind_profile".to_string()));
    f.rotation = None;
    f.inlet.as_mut().unwrap().wind = true;
    assert!(!rules(&f).contains(&"bp.boundary.wind_profile".to_string()));
}

/// A drag that stands still has not settled while the lift is on its way down: one line tells of it, for the drag
/// and its coefficient, and a report of the lift tells it itself.
#[test]
fn a_force_has_not_settled_while_the_rest_of_it_is_on_its_way() {
    use crate::rest_on_its_way;
    let force = |lift: fn(f64) -> f64| (1..=400).map(|k| (k as f64, [10.0, 0.0, lift(k as f64)])).collect::<Vec<_>>();
    let falls = rest_on_its_way(&force(|k| 12.0 - 0.01 * k), Ended::Cut).unwrap();
    // 0.99 N in its last 100 iterations, of 13.1 N
    assert!(falls.0 == 2 && (falls.1 - 0.0754).abs() < 1e-3, "{falls:?}");
    assert_eq!(rest_on_its_way(&force(|k| 12.0 - 0.01 * k), Ended::InTime), None, "a run in time may move");
    assert_eq!(rest_on_its_way(&force(|k| 8.0 + (0.4 * k).sin()), Ended::Cut), None, "it swings about 8 N");
    assert_eq!(rest_on_its_way(&force(|k| 8.0 - 0.004 * k), Ended::Cut), None, "3 % of the force");
    assert_eq!(rest_on_its_way(&force(|_| 0.0), Ended::Cut), None);
    assert_eq!(rest_on_its_way(&[], Ended::Cut), None);

    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.stopping.watched = vec!["Drag coefficient".into()];
    let still =
        |report: &str| Settling { report: report.into(), mean: 0.43, spread: 0.004, drift: 0.003, scale: None, of_largest: None, change: None, over: Some(100), rest: Some(falls) };
    let run = |settled: Vec<Settling>| Some(RunFacts { finished: true, steady: true, steps: 330, residual_drop: Some(("p".into(), 3.4)), settled, ..Default::default() });
    let told = |f: &Facts| advise(f).into_iter().filter(|i| i.rule == "bp.convergence.settled").map(|i| i.message).collect::<Vec<_>>();
    f.run = run(vec![still("Drag coefficient"), still("Drag force")]);
    let said =
        "Drag coefficient stands still, but the force along Z moved by 7.5 % of the whole force over the last 100 iterations: the flow is still on its way, and may take it along";
    assert_eq!(told(&f), [said]);
    let lift = Settling { report: "Lift force".into(), mean: 8.5, spread: 0.117, drift: 0.117, of_largest: Some(0.85), rest: None, ..still("") };
    f.run = run(vec![still("Drag force"), lift]);
    let told = told(&f);
    assert!(told.len() == 1 && told[0].starts_with("Lift force still moves by 11.7 %"), "{told:?}");
}

#[test]
fn run_checks_residuals_settling_and_y_plus() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.run = Some(RunFacts {
        finished: true,
        stopped_early: false,
        steady: true,
        draft: false,
        steps: 500,
        residual_drop: Some(("Ux".into(), 2.0)),
        settled: vec![Settling { report: "Drag coefficient".into(), mean: 0.3, spread: 0.03, drift: 0.03, scale: None, of_largest: None, change: None, over: None, rest: None }],
        wall_y_plus: YPlus::of(&[0.5, 0.8, 40.0, 400.0, 500.0], WallTreatment::AllYPlus.y_plus_range()),
        failed: None,
        laminar_share: None,
        viscosity_at_bounds: None,
        unyielded_share: None,
        inner_at_max: None,
        courant: None,
        energy_spot: None,
    });
    let r = rules(&f);
    for want in ["bp.convergence.residuals", "bp.convergence.settled", "bp.mesh.wall_y_plus", "bp.verification.grid_study"] {
        assert!(r.contains(&want.to_string()), "{want} missing from {r:?}");
    }
    let v = verdict(&advise(&f), f.run.as_ref(), &f.study);
    assert_eq!(v.stage, Stage::AgainstBestPractice);
    // flat forces, 4 orders: valid; with a grid study: verified
    f.run = Some(RunFacts {
        finished: true,
        steady: true,
        residual_drop: Some(("Ux".into(), 4.0)),
        settled: vec![Settling { report: "Drag coefficient".into(), mean: 0.3, spread: 0.002, drift: 0.001, scale: None, of_largest: None, change: None, over: None, rest: None }],
        ..Default::default()
    });
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::Valid);
    // the same checks passed on a Draft's coarse mesh make no valid simulation
    let v = verdict(&advise(&f), Some(&RunFacts { draft: true, ..f.run.clone().unwrap() }), &f.study);
    assert_eq!((v.stage, v.label.as_str(), v.next.contains("run at Standard")), (Stage::ReadyToRun, "Rough answer", true), "{v:?}");
    assert_eq!(verdict(&advise(&f), None, &f.study).label, "Ready to run");
    f.study.uncertainty = true;
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::Verified);
}

/// Advice in `°C`, km/h and mm, as who prefers those reads it.
fn in_everyday_units<R>(f: impl FnOnce() -> R) -> R {
    let mut p = fluidcraft_case::units::Preferred::default();
    for (kind, unit) in [("temperature", "°C"), ("speed", "km/h"), ("length", "mm")] {
        p.set(kind, unit).unwrap();
    }
    fluidcraft_case::units::preferring(p, f)
}

#[test]
fn advice_speaks_in_the_units_people_prefer() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    let spot = fluidcraft_case::solver::EnergySpot { at: [1.02, 0.03, 0.0], speed: 100.0, times: 246.2, cells: 12, gained: None };
    f.run = Some(RunFacts { finished: true, steady: true, steps: 500, energy_spot: Some(spot), ..Default::default() });
    let said = in_everyday_units(|| advise(&f).into_iter().find(|i| i.rule == "bp.convergence.energy").unwrap().message);
    assert!(said.contains("wrong near (1020, 30, 0) mm: it moves at 360 km/h there"), "{said}");
}

#[test]
fn a_flow_with_more_energy_than_drives_it_leaves_no_answer_to_use() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    let spot = fluidcraft_case::solver::EnergySpot { at: [1.02, 0.03, 0.0], speed: 471.3, times: 246.2, cells: 12, gained: None };
    let run = RunFacts { finished: true, steady: true, draft: true, steps: 500, energy_spot: Some(spot.clone()), ..Default::default() };
    let told = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.convergence.energy");
    f.run = Some(run.clone());
    let i = told(&f).unwrap();
    assert!(i.severity == Severity::Warning && i.message.contains("wrong near (1.02, 0.03, 0) m: it moves at 471 m/s there and holds 246 times more energy"), "{}", i.message);
    assert!(i.message.contains("(12 cells like it)") && i.hint.as_ref().unwrap().contains("Standard"), "{i:?}");
    assert!(plain_for(&i).unwrap().starts_with("Run at a finer fidelity, or make the cells finer"));
    // a Draft that found no more than a rough answer is not where this case stands
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::AgainstBestPractice);
    // from Standard on the way out is finer cells where it is wrong
    f.run = Some(RunFacts { draft: false, ..run.clone() });
    assert!(told(&f).unwrap().hint.unwrap().starts_with("make the cells finer there"));
    // no cell alone, but the flow as a whole: water that gains pressure in a pipe that nothing drives it in
    f.run = Some(RunFacts { energy_spot: Some(fluidcraft_case::solver::EnergySpot { times: 0.4, cells: 0, gained: Some(0.26), ..spot }), ..run.clone() });
    let i = told(&f).unwrap();
    assert!(i.severity == Severity::Warning && i.message.starts_with("the flow leaves with more energy than it came in with, by 26 % of what drives it."), "{}", i.message);
    assert!(i.hint.as_ref().unwrap().contains("the same Base size and Surface size") && plain_for(&i).unwrap().starts_with("The flow comes out with more energy"), "{i:?}");
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::AgainstBestPractice);
    // nothing before the run has ended
    f.run = Some(RunFacts { finished: false, ..run });
    assert!(told(&f).is_none());
}

#[test]
fn a_draft_that_ends_before_all_has_settled_is_sent_on_to_standard() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    let still = |report: &str| Settling { report: report.into(), mean: 0.3, spread: 0.03, drift: 0.03, scale: None, of_largest: None, change: None, over: None, rest: None };
    let run = RunFacts { finished: true, steady: true, steps: 250, residual_drop: Some(("Uy".into(), 2.1)), settled: vec![still("Side force")], ..Default::default() };
    let convergence = |f: &Facts| {
        advise(f).into_iter().filter(|i| i.rule.starts_with("bp.convergence.") && i.rule != "bp.convergence.criterion").map(|i| (i.rule.clone(), i.severity)).collect::<Vec<_>>()
    };
    f.run = Some(run.clone());
    assert_eq!(convergence(&f), [("bp.convergence.residuals".to_string(), Severity::Warning), ("bp.convergence.settled".to_string(), Severity::Warning)]);
    // a Draft ends when its headline value has roughly settled: that the rest has not is told,
    // but the next step is Standard, not more iterations on the coarse mesh
    let drag = Settling { spread: 0.004, drift: 0.004, ..still("Drag coefficient") };
    f.stopping.watched = vec![drag.report.clone()];
    f.run = Some(RunFacts { draft: true, settled: vec![drag.clone(), still("Side force")], ..run });
    assert_eq!(convergence(&f), [("bp.convergence.residuals".to_string(), Severity::Info), ("bp.convergence.settled".to_string(), Severity::Info)]);
    let v = verdict(&advise(&f), f.run.as_ref(), &f.study);
    assert_eq!((v.stage, v.next.contains("run at Standard")), (Stage::ReadyToRun, true), "{v:?}");
    let residuals = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.convergence.residuals").map(|i| i.message);
    assert!(residuals(&f).unwrap().ends_with("a Draft stops as soon as its answer has roughly settled"));
    // or when its iterations are up
    f.run.as_mut().unwrap().settled[0].drift = 0.09;
    assert!(residuals(&f).unwrap().ends_with("this Draft ended before its answer had settled"));
}

#[test]
fn a_small_load_that_hardly_counts_leaves_a_settled_result_valid() {
    // a bracket at Standard, ended by its criterion on the drag: the side force is a twentieth of
    // the drag and still moves by 4 % of itself, which is 0.2 % of the drag
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.stopping.watched = vec!["Drag coefficient".into()];
    let drag = Settling { report: "Drag coefficient".into(), mean: 1.14, spread: 0.0046, drift: 0.004, scale: None, of_largest: None, change: None, over: None, rest: None };
    let side = |moves: f64| Settling {
        report: "Side force".into(),
        mean: 0.0154,
        spread: moves,
        drift: moves,
        scale: None,
        of_largest: Some(0.046),
        change: None,
        over: None,
        rest: None,
    };
    let run =
        |side: Settling| RunFacts { finished: true, steady: true, steps: 360, residual_drop: Some(("Uy".into(), 2.1)), settled: vec![drag.clone(), side], ..Default::default() };
    f.run = Some(run(side(0.042)));
    let all = advise(&f);
    let of = |all: &[Issue], rule: &str| all.iter().find(|i| i.rule == rule).map(|i| (i.severity, i.message.clone()));
    let (severity, text) = of(&all, "bp.convergence.settled").unwrap();
    assert!(severity == Severity::Info && text.contains("moves by 4.2 %") && text.contains("only 0.2 % of the case's largest load"), "{text}");
    let (severity, text) = of(&all, "bp.convergence.residuals").unwrap();
    assert!(severity == Severity::Info && text.contains("the forces are flat"), "{text}");
    let plainly = |rule: &str| plain_for(all.iter().find(|i| i.rule == rule).unwrap()).unwrap();
    assert!(plainly("bp.convergence.settled").contains("The answer holds") && plainly("bp.convergence.residuals").contains("have come to rest"));
    // inside a pipe nobody asks for forces
    let pipe = Facts { passage: Some(fluidcraft_case::regime::Passage { speed: 1.0, nu: 1e-6, diameter: 0.05 }), ..f.clone() };
    let (_, text) = of(&advise(&pipe), "bp.convergence.residuals").unwrap();
    assert!(text.contains("but the answer has settled"), "{text}");
    // nor of a part whose temperature is the answer
    let warm = Settling { report: "Highest temperature of chip".into(), mean: 330.0, spread: 0.002, drift: 0.001, change: Some(37.0), ..drag.clone() };
    let hot = Facts { run: Some(RunFacts { settled: vec![warm], ..f.run.clone().unwrap() }), ..f.clone() };
    let (_, text) = of(&advise(&hot), "bp.convergence.residuals").unwrap();
    assert!(text.contains("but the answer has settled"), "{text}");
    assert_eq!(verdict(&all, f.run.as_ref(), &f.study).stage, Stage::Valid);
    // swinging as little it says nothing about the flow, and moving by 1.4 % of the drag it counts
    f.run = Some(run(Settling { drift: 0.01, ..side(0.1) }));
    assert!(of(&advise(&f), "bp.physics.unsteady_flow").is_none());
    f.run = Some(run(side(0.3)));
    assert_eq!(of(&advise(&f), "bp.convergence.settled").unwrap().0, Severity::Warning);
    // so does one that a criterion watches, however small it is
    f.stopping.watched.push("Side force".into());
    f.run = Some(run(side(0.042)));
    assert_eq!(of(&advise(&f), "bp.convergence.settled").unwrap().0, Severity::Warning);
}

#[test]
fn an_answer_that_has_settled_stands_although_a_load_beside_it_swings() {
    // a heat sink in a slow stream at Standard, ended by its criterion on how hot it gets: the lift is
    // a third of the drag and swings by a third of itself, an eighth of the drag
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.stopping.watched = vec!["Highest temperature of Sink".into()];
    let warm = |moves: f64| Settling {
        report: "Highest temperature of Sink".into(),
        mean: 325.6,
        spread: moves,
        drift: moves,
        scale: None,
        of_largest: None,
        change: Some(32.4),
        over: None,
        rest: None,
    };
    let drag = Settling { report: "Drag force".into(), mean: 1.4e-3, spread: 0.009, drift: 0.004, scale: None, of_largest: None, change: None, over: None, rest: None };
    let lift = |swings: f64| Settling {
        report: "Lift force".into(),
        mean: -4.7e-4,
        spread: swings,
        drift: 0.02,
        scale: None,
        of_largest: Some(0.34),
        change: None,
        over: None,
        rest: None,
    };
    let run = |warm: Settling, lift: Settling| {
        Some(RunFacts { finished: true, steady: true, steps: 313, residual_drop: Some(("Uz".into(), 1.9)), settled: vec![warm, drag.clone(), lift], ..Default::default() })
    };
    let of = |f: &Facts, rule: &str| advise(f).into_iter().find(|i| i.rule == rule);
    f.run = run(warm(0.0034), lift(0.32));
    assert!(of(&f, "bp.physics.unsteady_flow").is_none(), "{:?}", advise(&f));
    let i = of(&f, "bp.convergence.settled").unwrap();
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Info, "reports/Lift force"));
    assert_eq!(i.message, "Lift force keeps swinging by 32 % at the end of the steady run, but the answer has settled (Highest temperature of Sink)");
    assert!(plain_for(&i).unwrap().contains("has come to rest"), "{:?}", plain_for(&i));
    let i = of(&f, "bp.convergence.residuals").unwrap();
    assert!(i.severity == Severity::Info && i.message.ends_with("but the answer has settled"), "{}", i.message);
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::Valid);
    // the lift of a drone, a thirtieth of its drag, swings by more than itself
    f.run = run(warm(0.0034), Settling { of_largest: Some(0.033), ..lift(1.21) });
    let i = of(&f, "bp.convergence.settled").unwrap();
    assert!(i.message.starts_with("Lift force keeps swinging by 121 %, 4.0 % of the case's largest load, at the end of the steady run, but"), "{}", i.message);
    // one that sways by less than the flow of an unsteady run does leaves it standing too, but not one that keeps falling
    for (drift, severity, says) in [(0.01, Severity::Info, "Lift force keeps swinging by 4 %"), (0.03, Severity::Warning, "Lift force still moves by 4.0 %")] {
        f.run = run(warm(0.0034), Settling { drift, of_largest: Some(0.6), ..lift(0.04) });
        let i = of(&f, "bp.convergence.settled").unwrap();
        assert!(i.severity == severity && i.message.starts_with(says), "{i:?}");
    }
    // the drag itself stands beside a temperature too, but not beside a load that the run is made for
    let swings = Settling { spread: 0.07, drift: 0.01, ..drag.clone() };
    let two = |of: Settling| Some(RunFacts { finished: true, steady: true, steps: 347, settled: vec![of, swings.clone()], ..Default::default() });
    f.run = two(warm(0.008));
    assert!(of(&f, "bp.physics.unsteady_flow").is_none(), "{:?}", advise(&f));
    let i = of(&f, "bp.convergence.settled").unwrap();
    assert_eq!(
        (i.severity, i.message.as_str()),
        (Severity::Info, "Drag force keeps swinging by 7 % at the end of the steady run, but the answer has settled (Highest temperature of Sink)")
    );
    f.run = two(Settling { change: None, ..warm(0.008) });
    assert!(of(&f, "bp.physics.unsteady_flow").is_some(), "{:?}", advise(&f));
    // a lift about zero swings by a share of the drag itself
    let about_zero = |swings: f64| Settling { scale: Some(("Drag force".into(), 1.4e-3)), of_largest: None, ..lift(swings) };
    f.run = run(warm(0.0034), about_zero(0.12));
    assert!(of(&f, "bp.convergence.settled").unwrap().message.contains("swinging by 12 % of \"Drag force\""));
    // the flow is told to be unsteady when the swing is large beside the drag, when the answer moves
    // too, and when the load that swings is what the run watches or nothing is watched
    let unsteady = |f: &Facts| of(f, "bp.physics.unsteady_flow").is_some_and(|i| i.severity == Severity::Warning && i.message.starts_with("Lift force keeps swinging"));
    f.run = run(warm(0.0034), lift(0.7));
    assert!(unsteady(&f));
    f.run = run(warm(0.0034), about_zero(0.3));
    assert!(unsteady(&f));
    f.run = run(warm(0.03), lift(0.32));
    assert!(unsteady(&f));
    f.run = run(warm(0.0034), lift(0.32));
    for watched in [vec!["Highest temperature of Sink".to_string(), "Lift force".into()], vec![]] {
        f.stopping.watched = watched;
        assert!(unsteady(&f), "{:?}", f.stopping.watched);
    }
}

#[test]
fn where_a_report_stands_at_the_end_of_a_run() {
    let at = |spread: f64, drift: f64, steady: bool| {
        Settling { report: "Drag".into(), mean: 1.0, spread, drift, scale: None, of_largest: None, change: None, over: None, rest: None }.trend(steady)
    };
    assert_eq!((at(0.004, 0.002, true), at(0.004, 0.002, false)), (Trend::Settled, Trend::Settled));
    // a steady run that moves more is on its way, or swings and never settles
    assert_eq!((at(0.03, 0.03, true), at(0.03, 0.001, true), at(0.3, 0.05, true)), (Trend::Changing, Trend::Changing, Trend::Swings));
    // a run in time may swing, as long as its mean stays
    assert_eq!((at(0.3, 0.015, false), at(0.03, 0.001, false), at(0.3, 0.05, false)), (Trend::Swings, Trend::Swings, Trend::Changing));
}

#[test]
fn a_run_stopped_during_its_start_up_is_not_judged() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    let swinging = Settling { report: "Drag coefficient".into(), mean: 0.3, spread: 0.4, drift: 0.05, scale: None, of_largest: None, change: None, over: None, rest: None };
    let run = RunFacts { steady: true, steps: 51, residual_drop: Some(("Ux".into(), 0.8)), settled: vec![swinging], ..Default::default() };
    // ended there it would be told that the flow never settles, and to run in time
    f.run = Some(RunFacts { finished: true, ..run.clone() });
    assert!(rules(&f).contains(&"bp.physics.unsteady_flow".to_string()));
    f.run = Some(RunFacts { stopped_early: true, ..run.clone() });
    let r = rules(&f);
    assert!(!r.iter().any(|x| x == "bp.physics.unsteady_flow" || x.starts_with("bp.convergence.") || x.starts_with("bp.verification.")), "{r:?}");
    let next = |r: RunFacts| {
        let v = verdict(&advise(&f), Some(&r), &f.study);
        assert_eq!(v.stage, Stage::ReadyToRun, "a run that was stopped shows nothing about the result: {v:?}");
        v.next
    };
    assert!(next(RunFacts { stopped_early: true, ..run.clone() }).starts_with("the run was stopped before its result had settled: Run goes on from there"));
    // stopped before its first step there is nothing to go on from
    assert!(next(RunFacts { stopped_early: true, ..Default::default() }).starts_with("run the case;"));
    assert!(next(run).starts_with("the run is going;"));
}

#[test]
fn oscillating_steady_run_points_to_transient() {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.run = Some(RunFacts {
        finished: true,
        steady: true,
        residual_drop: Some(("p".into(), 1.2)),
        settled: vec![Settling { report: "Lift coefficient".into(), mean: 0.1, spread: 0.4, drift: 0.01, scale: None, of_largest: None, change: None, over: None, rest: None }],
        ..Default::default()
    });
    let all = advise(&f);
    let i = all.iter().find(|i| i.rule == "bp.physics.unsteady_flow").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["time"], "transient");
    // the residual and settling warnings follow from it and are not repeated
    assert!(!all.iter().any(|i| i.rule == "bp.convergence.residuals" || i.rule == "bp.convergence.settled"));
}

#[test]
fn accepted_deviation_turns_green_and_keeps_the_reason() {
    let f = fv(Turbulence::Laminar, 100.0);
    let issues = advise(&f);
    assert_eq!(verdict(&issues, None, &f.study).stage, Stage::AgainstBestPractice);
    let a = Accepted { rule: "bp.physics.laminar_at_high_re".into(), node: "physics/Fluid".into(), reason: "tripped wind-tunnel model, comparing with laminar data".into() };
    let after = apply_accepted(issues, &[a]);
    let i = after.iter().find(|i| i.rule == "bp.physics.laminar_at_high_re").unwrap();
    assert_eq!(i.severity, Severity::Info);
    assert!(i.message.contains("tripped wind-tunnel model") && i.fix.is_none() && is_accepted(i));
    let v = verdict(&after, None, &f.study);
    assert_eq!(v.stage, Stage::ReadyToRun);
    assert_eq!(v.accepted, 1);
    let phys = v.categories.iter().find(|c| c.category == Category::Physics).unwrap();
    assert_eq!((phys.worst, phys.accepted), (None, 1));
}

#[test]
fn errors_cannot_be_accepted() {
    let e = Issue::error("geometry", "no part").rule("geometry.none");
    let after = apply_accepted(vec![e.clone()], &[Accepted { rule: "geometry.none".into(), node: "geometry".into(), reason: "x".into() }]);
    assert_eq!(after, vec![e]);
    assert_eq!(verdict(&after, None, &StudyFacts::default()).stage, Stage::NotRunnable);
}

#[test]
fn lattice_resolution_and_short_runs() {
    let f = Facts {
        solver: SolverKind::Lbm,
        flow: Some(Flow { speed: 10.0, nu: 1.5e-5, length: 1.0, frontal: 1.0, frontal_area: 1.0 }),
        lattice: Some(Lattice {
            mesh: "Lattice".into(),
            cells_across: 12,
            upstream: 2.0,
            downstream: 5.0,
            sides: 1.5,
            cross_section: 16.0,
            on_ground: false,
            les_at_reynolds: None,
            wall_law: false,
        }),
        time: TimeFacts { user_dt: None, flow_throughs: Some(1.0), ..Default::default() },
        ..Default::default()
    };
    let all = advise(&f);
    let res = all.iter().find(|i| i.rule == "bp.mesh.lattice_resolution").unwrap();
    assert_eq!(res.severity, Severity::Warning);
    assert_eq!(res.fix.as_ref().unwrap().command, "case.level");
    assert!(all.iter().any(|i| i.rule == "bp.time.run_length"));
    // a cube in the lattice's own tunnel: 1/16 of the flow's way and an inlet 2 of its sizes before it, a tip only
    let b = all.iter().find(|i| i.rule == "bp.domain.blockage").unwrap();
    assert_eq!(b.severity, Severity::Info);
    assert!(b.message.contains("2.0 frontal sizes before it") && b.message.contains("6.2 %") && b.message.contains("about 24 % too high"), "{}", b.message);
    // on the ground the air sees its mirror image too, and a slender body is not worth a word
    let mut g = f.clone();
    let l = g.lattice.as_mut().unwrap();
    (l.cross_section, l.on_ground) = (10.0, true);
    let b = advise(&g).into_iter().find(|i| i.rule == "bp.domain.blockage").unwrap();
    assert!(b.message.contains("about 43 % too high"), "{}", b.message);
    let mut slender = f;
    slender.flow.as_mut().unwrap().frontal_area = 0.2;
    assert!(!rules(&slender).contains(&"bp.domain.blockage".to_string()));
}

#[test]
fn settling_and_y_plus_statistics() {
    let flat: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1.0 + if i % 2 == 0 { 0.001 } else { -0.001 })).collect();
    let s = Settling::of("Cd", &flat, Ended::InTime).unwrap();
    assert!(s.spread < 0.003 && s.drift < 0.001, "{s:?}");
    let ramp: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1.0 + 0.01 * i as f64)).collect();
    let s = Settling::of("Cd", &ramp, Ended::InTime).unwrap();
    assert!(s.drift > 0.09, "{s:?}");
    assert!(Settling::of("Cd", &ramp[..20], Ended::InTime).is_none());
    // the drag of a wing section, which rests for a while after its start and then falls slowly:
    // stopped there it moved by less than 1 % in the last fifth, and is 28 % off
    let after = |k: usize, start: usize, over: f64| (-(k.saturating_sub(start) as f64) / over).exp();
    let drag = |n: usize| (1..=n).map(|k| (k as f64, 0.0091 + 0.0026 * after(k, 60, 250.0) + 0.02 * after(k, 0, 8.0))).collect::<Vec<_>>();
    let at = |n: usize, ended: Ended| Settling::of("Cd", &drag(n), ended).unwrap();
    assert_eq!((at(60, Ended::AtRest).trend(true), at(60, Ended::Cut).trend(true)), (Trend::Settled, Trend::Changing), "{:?}", at(60, Ended::Cut));
    assert_eq!([60, 150, 300, 500, 1500].map(|n| at(n, Ended::Cut).over), [Some(30), Some(75), Some(100), None, None]);
    assert_eq!((at(300, Ended::Cut).trend(true), at(1500, Ended::Cut).trend(true)), (Trend::Changing, Trend::Settled));
    // one that falls and rises again there does not swing yet: half a wave is no wave
    let wave = |n: usize| (1..=n).map(|k| (k as f64, 0.016 + 0.001 * (k as f64 * std::f64::consts::PI / 30.0).sin())).collect::<Vec<_>>();
    assert_eq!([60, 300].map(|n| Settling::of("Cd", &wave(n), Ended::Cut).unwrap().trend(true)), [Trend::Changing, Trend::Swings]);
    assert_eq!((crate::judged_over(None), crate::judged_over(Some(30))), ("the last fifth of the run".into(), "the last 30 iterations".into()));
    // a car's drag that went off once more after 450 iterations and came back: a criterion on it ended
    // the run when it had stood still for 100, and a fifth of the run is 170
    let car = |k: usize| 758.0 + 25.0 * (-((k as f64 - 615.0) / 80.0).powi(2)).exp();
    let car: Vec<(f64, f64)> = (1..=850).map(|k| (k as f64, car(k))).collect();
    let end = |ended: Ended| Settling::of("Drag force", &car, ended).map(|s| (s.trend(true), s.over)).unwrap();
    assert_eq!((end(Ended::AtRest), end(Ended::Cut)), ((Trend::Settled, Some(crate::STANDS_STILL)), (Trend::Changing, None)));
    // one that creeps on by 0.3 % in 100 iterations is not at rest, however little that is: the run of
    // 2500 has moved it by 1.5 % in its last fifth
    let creeps: Vec<(f64, f64)> = (1..=2500).map(|k| (k as f64, 1.0 + 3e-5 * k as f64)).collect();
    let s = Settling::of("Lift", &creeps, Ended::AtRest).unwrap();
    assert_eq!((s.trend(true), s.over), (Trend::Changing, None), "{s:?}");
    // nor is a chip that gets 0.1 K warmer in 100 iterations, of the 10 K it has got in 1000
    let chip: Vec<(f64, f64)> = (1..=1000).map(|k| (k as f64, 303.0 + 1e-3 * k as f64)).collect();
    let s = Settling::of_temperature("Chip", &chip, Ended::AtRest, 293.15).unwrap();
    assert_eq!((s.trend(true), s.over), (Trend::Changing, None), "{s:?}");
    let y = YPlus::of(&[f64::NAN, 1.0, 2.0, 3.0, 50.0], (0.0, 2.0)).unwrap();
    assert_eq!((y.min, y.median, y.max), (1.0, 3.0, 50.0));
    assert!((y.above - 0.5).abs() < 1e-12);
}

/// Where the layers of one wall end at another that has none, each has a strip of it with a y+ of thousands: as many as there are
/// layers, and next to nothing of the wall.
#[test]
fn the_wall_y_plus_is_told_by_the_area_of_the_wall() {
    let range = WallTreatment::AllYPlus.y_plus_range();
    // nine tenths of the pieces have y+ 2 or 15, the others are strips
    let wall = |strips: f64| (0..1000).map(move |i| if i % 10 == 0 { (4000.0, strips) } else { (if i % 2 == 0 { 2.0 } else { 15.0 }, 0.04) });
    let y = YPlus::by_area(wall(0.0002), range).unwrap();
    assert_eq!((y.min, y.max), (2.0, 15.0));
    assert!(y.above < 0.001 && y.below == 0.0, "{y:?}");
    assert_eq!(y.in_words(1), "2.0–15.0 over 98 % of the wall (median 15.0)");
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.run = Some(RunFacts { finished: true, wall_y_plus: Some(y), ..Default::default() });
    let told = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus").expect("a line on the wall y+");
    assert!(told(&f).severity == Severity::Info && told(&f).message.contains("in the range the automatic wall treatment handles"), "{}", told(&f).message);
    // as large as the others they are a tenth of the wall
    f.run.as_mut().unwrap().wall_y_plus = YPlus::by_area(wall(0.05), range);
    assert!(told(&f).severity == Severity::Warning && told(&f).message.contains("12 % of the wall is above y+ 300"), "{}", told(&f).message);
}

#[test]
fn long_runs_need_restart_files() {
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};
    let drop = |minutes: f64| Facts {
        solver: SolverKind::Fv,
        physics: Some(Physics { name: "Sea".into(), time: Time::Transient, turbulence: Turbulence::KOmegaSst, wall_treatment: WallTreatment::AllYPlus, free_surface: true, moving_body: true }),
        time: TimeFacts { autosave_minutes: minutes, ..Default::default() },
        ..Default::default()
    };
    let off = advise(&drop(0.0));
    let a = off.iter().find(|i| i.rule == "bp.time.autosave").expect("restart files off for a moving-body run");
    assert_eq!(a.severity, Severity::Warning);
    let fix = a.fix.as_ref().unwrap();
    assert_eq!((fix.command.as_str(), &fix.params["every_minutes"]), ("run.autosave", &serde_json::json!(15.0)));
    assert!(a.message.contains("moving-body"), "{}", a.message);
    assert!(!advise(&drop(15.0)).iter().any(|i| i.rule == "bp.time.autosave"));
    let rare = advise(&drop(240.0));
    assert_eq!(rare.iter().find(|i| i.rule == "bp.time.autosave").unwrap().severity, Severity::Info);
    // a short lattice run: nothing to say; a long one without restart files: a warning
    let lbm = |hours: f64| Facts { solver: SolverKind::Lbm, time: TimeFacts { expected_hours: Some(hours), ..Default::default() }, ..Default::default() };
    assert!(!advise(&lbm(0.2)).iter().any(|i| i.rule == "bp.time.autosave"));
    let long = advise(&lbm(6.0));
    assert!(long.iter().find(|i| i.rule == "bp.time.autosave").unwrap().message.contains("6 hours"));
}

#[test]
fn transition_model_advice() {
    // 10 m/s over 1 m at 1 %: laminar over about 96 % of the body; SST is fully turbulent
    let sst = advise(&fv(Turbulence::KOmegaSst, 10.0));
    let i = sst.iter().find(|i| i.rule == "bp.physics.transitional").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().params["turbulence"], "k_omega_sst_gamma");
    // the transition model itself is what the regime asks for
    let mut f = fv(Turbulence::KOmegaSstGamma, 10.0);
    assert!(!rules(&f).contains(&"bp.physics.transitional".to_string()));
    // after a run: y+ 3 is too coarse for it, and a nearly all-turbulent wall points back to SST
    f.run = Some(RunFacts {
        finished: true,
        steady: true,
        residual_drop: Some(("Ux".into(), 4.0)),
        wall_y_plus: YPlus::of(&[3.0, 3.0, 3.0, 1.0], (0.0, 2.0)),
        laminar_share: Some(0.02),
        ..Default::default()
    });
    let all = advise(&f);
    let y = all.iter().find(|i| i.rule == "bp.mesh.wall_y_plus").unwrap();
    assert!(y.message.contains("transition model"), "{}", y.message);
    let t = all.iter().find(|i| i.rule == "bp.physics.transition_unneeded").unwrap();
    assert_eq!(t.fix.as_ref().unwrap().params["turbulence"], "k_omega_sst");
}

#[test]
fn a_sea_mesh_run_is_not_told_to_make_a_first_prism_layer_thinner() {
    // a hull in a free surface at y+ in the thousands, as the sea mesh gives it
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.physics.as_mut().unwrap().free_surface = true;
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[1500.0, 2000.0, 2500.0], WallTreatment::AllYPlus.y_plus_range()), ..Default::default() });
    let wall_y_plus = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus").expect("y+ advice for a hull");
    // a mesh with prism layers: make the first one thinner
    let i = wall_y_plus(&f);
    assert!(i.message.contains("make the first prism layer thinner"), "{}", i.message);
    // the sea mesh has none: the advice says what to read from the run instead
    f.sea = Some(SeaFacts {
        region: "Sea".into(),
        mesh: fluidcraft_case::setup::SeaMesh::new(7.0, 0.0, false, fluidcraft_case::setup::MeshLevel::Standard),
    });
    let i = wall_y_plus(&f);
    assert!(i.message.contains("wall y+ was 1500") && i.message.contains("no prism layers on the hull"), "{}", i.message);
    assert!(!i.message.contains("make the first prism layer"), "{}", i.message);
}

/// A house on rough ground needs no prism layers. Its owner says so, and the wall y+ of the run is
/// not held against the case a second time.
#[test]
fn a_mesh_without_prism_layers_is_told_once() {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    let mesh = |none: bool| FvMesh {
        mesh: "Automated mesh".into(),
        source: FvSource::Automated,
        automated_alternative: None,
        layers: Some(PlannedLayers { none, ..Default::default() }),
        thin: None,
    };
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[32.0, 900.0, 911.0, 7700.0], WallTreatment::AllYPlus.y_plus_range()), ..Default::default() });
    f.fv_mesh = Some(mesh(false));
    let wall = |f: &Facts| advise(f).into_iter().filter(|i| i.rule == "bp.mesh.wall_y_plus" || i.rule == "bp.mesh.prism_layers").collect::<Vec<_>>();
    let layered = wall(&f);
    assert_eq!((layered.len(), layered[0].severity), (1, Severity::Warning), "{layered:?}");
    assert!(layered[0].message.ends_with("beyond the log layer; make the first prism layer thinner"), "{}", layered[0].message);

    f.fv_mesh = Some(mesh(true));
    let bare = wall(&f);
    let warnings: Vec<&str> = bare.iter().filter(|i| i.severity == Severity::Warning).map(|i| i.rule.as_str()).collect();
    assert_eq!((bare.len(), &warnings[..]), (2, &["bp.mesh.prism_layers"][..]), "{bare:?}");
    let y = bare.iter().find(|i| i.rule == "bp.mesh.wall_y_plus").unwrap();
    assert!(y.message.contains("(median 911.00)") && y.message.ends_with("beyond the log layer; the mesh has no prism layers, so these are its surface cells"), "{}", y.message);
    let reason = Accepted { rule: "bp.mesh.prism_layers".into(), node: "meshes/Automated mesh".into(), reason: "rough ground and sharp edges".into() };
    assert!(apply_accepted(bare, &[reason]).iter().all(|i| i.severity == Severity::Info));

    // a study of the wind round it has none on purpose, and neither has the case of one of its directions
    f.run = None;
    let mut told = |study: bool, for_people: bool| {
        let study = buildings().wind.unwrap().study.filter(|_| study);
        f.wind = Some(WindFacts { region: "Town".into(), starts_from_it: true, gusts: false, study, for_people });
        wall(&f).len()
    };
    assert_eq!([told(false, false), told(true, true), told(false, true)], [1, 0, 0]);
}

/// "Make them thinner or thicker" leaves the reader to find out which.
#[test]
fn the_plain_words_on_the_wall_say_which_way() {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    let mut words = |treatment: WallTreatment, y: &[f64]| {
        f.physics.as_mut().unwrap().wall_treatment = treatment;
        f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(y, treatment.y_plus_range()), ..Default::default() });
        plain_for(advise(&f).iter().find(|i| i.rule == "bp.mesh.wall_y_plus").unwrap()).unwrap()
    };
    let (thick, thin) = (words(WallTreatment::AllYPlus, &[500.0; 4]), words(WallTreatment::WallFunctions, &[8.0; 4]));
    assert!(thick.contains("too thick") && thick.ends_with("Make the first prism layer thinner."), "{thick}");
    assert!(thin.contains("too thin") && thin.contains("Make the first prism layer thicker"), "{thin}");
    // a wall the automatic treatment handles is no fault
    let handled = words(WallTreatment::AllYPlus, &[60.0, 70.0, 80.0, 310.0]);
    assert!(handled.starts_with("The cells next to the wall are thick enough to blur"), "{handled}");
    assert!(plain("bp.mesh.wall_y_plus").unwrap().contains("thinner or thicker"));
}

fn heated(buoyancy: bool, t_hot: f64, speed: f64) -> Facts {
    let mut f = fv(Turbulence::KOmegaSst, speed);
    let mut e = fluidcraft_case::setup::Energy::at(288.15);
    e.buoyancy = buoyancy;
    f.heat = Some(HeatFacts {
        made_warmer: None,
        let_in_for_nothing: None,
        physics: "Fluid".into(),
        energy: Some(e),
        g: Some(9.81),
        beta: Some(1.0 / 288.15),
        nu: 1.5e-5,
        alpha: Some(2.1e-5),
        t_range: Some((288.15, t_hot)),
        heated_walls: vec![("Tunnel".into(), "Hot wall".into())],
        length: 1.0,
        speed,
        scalars_without_source: vec![],
        scalars: vec![],
        even: false,
    });
    f
}

/// Heat that is solved with nothing in the case that is warmer or colder than the rest answers nothing.
#[test]
fn heat_with_the_same_temperature_everywhere_is_told() {
    let mut f = heated(false, 288.15, 5.0);
    let id = "bp.heat.nothing_warmer";
    let told = |f: &Facts| advise(f).into_iter().find(|i| i.rule == id);
    assert!(told(&f).is_none());
    f.heat.as_mut().unwrap().even = true;
    let i = told(&f).unwrap();
    assert!(i.message.contains("stays at the 288.15 K it starts with"), "{}", i.message);
    let fix = i.fix.unwrap();
    assert_eq!((fix.label.as_str(), fix.command.as_str(), &fix.params), ("Switch heat off", "energy.set", &serde_json::json!({"physics": "Fluid", "energy": null})));
    // the lattice leaves all heat out, which is told instead
    f.solver = SolverKind::Lbm;
    assert!(told(&f).is_none());
}

/// Where nothing blows, an outlet that lets fluid back in sets up a stream of its own.
#[test]
fn outlets_that_let_still_fluid_back_in_are_told() {
    let mut f = heated(true, 308.15, 0.0);
    let id = "bp.heat.open_sides";
    let told = |f: &Facts| advise(f).into_iter().find(|i| i.rule == id);
    assert!(told(&f).is_none());
    f.heat.as_mut().unwrap().let_in_for_nothing = Some(("Tunnel".into(), vec!["Outlet".into(), "Tunnel sides".into()]));
    let i = told(&f).unwrap();
    assert!(i.severity == Severity::Warning && i.message.starts_with("nothing blows here, and \"Outlet\" and \"Tunnel sides\" let fluid back in for nothing: "), "{}", i.message);
    let fix = i.fix.unwrap();
    assert_eq!((fix.label.as_str(), fix.command.as_str(), &fix.params), ("Open the sides to fluid at rest", "case.still_air", &serde_json::json!({"region": "Tunnel"})));
}

#[test]
fn heat_rules_speak_where_the_physics_needs_them() {
    let has = |f: &Facts, r: &str| rules(f).contains(&r.to_string());
    // a hot exhaust 300 K above the air: far beyond Boussinesq
    assert!(has(&heated(true, 588.0, 5.0), "bp.heat.boussinesq"));
    assert!(!has(&heated(true, 298.0, 5.0), "bp.heat.boussinesq"));
    // 20 K over 1 m at 0.5 m/s: Ri ≈ 2.7, buoyancy matters; its fix switches it on
    let f = heated(false, 308.15, 0.5);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.heat.buoyancy_off").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["energy"]["buoyancy"], true);
    assert!(i.message.starts_with("the flow is slow, 0.5 m/s, and temperatures 20 K apart set the fluid in motion by themselves: "), "{}", i.message);
    // at 20 m/s it does not
    assert!(!has(&heated(false, 308.15, 20.0), "bp.heat.buoyancy_off"));
    // so it is for a part that makes heat, whose temperature is an estimate, and where gravity is off too
    let made = |speed: f64, g: Option<f64>| {
        let mut f = heated(false, 288.15, speed);
        let h = f.heat.as_mut().unwrap();
        (h.t_range, h.made_warmer, h.g, h.length) = (None, Some(30.0), g, 0.1);
        f
    };
    let i = advise(&made(0.05, None)).into_iter().find(|i| i.rule == "bp.heat.buoyancy_off").unwrap();
    assert!(i.severity == Severity::Warning && i.message.contains("what is about 30 K warmer rises through it by itself"), "{}", i.message);
    assert!(has(&made(0.5, Some(9.81)), "bp.heat.buoyancy_off") && !has(&made(2.0, None), "bp.heat.buoyancy_off"));
    // natural convection in a 1 m room at 20 K: Ra ≈ 2e9, turbulent; laminar is flagged
    let mut f = heated(true, 308.15, 0.0);
    f.physics.as_mut().unwrap().turbulence = Turbulence::Laminar;
    assert!(has(&f, "bp.heat.natural_convection_regime"));
    // a 5 cm cavity at 20 K: Ra ≈ 2.6e5, laminar; a RANS model is flagged
    let mut f = heated(true, 308.15, 0.0);
    f.heat.as_mut().unwrap().length = 0.05;
    assert!(has(&f, "bp.heat.natural_convection_regime"));
    // wall functions on a heated wall
    let mut f = heated(true, 298.0, 5.0);
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::WallFunctions;
    assert!(has(&f, "bp.heat.wall_functions"));
    // a scalar nothing brings in
    let mut f = heated(true, 298.0, 5.0);
    f.heat.as_mut().unwrap().scalars_without_source = vec!["CO2".into()];
    assert!(has(&f, "bp.heat.scalar_source"));
    for i in advise(&heated(true, 588.0, 0.5)) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

fn stream(solver: SolverKind, fluid: &str, speed: f64, density: f64) -> Facts {
    Facts { solver, stream: Some(StreamFacts { physics: "Fluid".into(), fluid: fluid.into(), speed, density, mach: None, reflecting_sides: vec![], free_stream: None, constant_viscosity: None, laminar_flux: None }), ..Default::default() }
}

#[test]
fn mach_number_warns_above_0_3_and_names_shock_waves_from_0_7() {
    // 400 m/s in air on the lattice: Mach 1.18
    let all = advise(&stream(SolverKind::Lbm, "Air", 400.0, 1.2));
    assert_eq!(all.len(), 1, "{all:?}");
    let i = &all[0];
    assert_eq!((i.rule.as_str(), i.severity), ("bp.physics.shock_waves", Severity::Warning));
    assert_eq!(i.node.0, "physics/Fluid");
    assert!(i.message.contains("Mach 1.18 (400 m/s in air at 15 °C)") && i.message.contains("shock waves"), "{}", i.message);
    assert!(i.message.contains("the lattice runs at Mach 0.09 whatever the speed, so the result is the incompressible flow"), "{}", i.message);
    // the hint says to pick the density-based solver, and the fix does
    let fix = i.fix.as_ref().expect("a fix");
    assert_eq!((fix.command.as_str(), &fix.params), ("solver.set", &serde_json::json!({"method": {"method": "fv_density", "flux": "hllc"}})));
    assert!(i.hint.as_deref().unwrap().contains("density based"), "{i:?}");
    assert_eq!(verdict(&all, None, &StudyFacts::default()).stage, Stage::AgainstBestPractice);
    // the same on finite volume, without the lattice sentence
    let fv = advise(&stream(SolverKind::Fv, "Air", 400.0, 1.225));
    assert_eq!(fv[0].rule, "bp.physics.shock_waves");
    assert!(!fv[0].message.contains("lattice"), "{}", fv[0].message);
    // 150 m/s: Mach 0.44, density changes of M²/2 = 10 %
    let mid = advise(&stream(SolverKind::Fv, "Air", 150.0, 1.225));
    assert_eq!((mid[0].rule.as_str(), mid[0].severity), ("bp.physics.compressibility", Severity::Warning));
    assert!(mid[0].message.contains("Mach 0.44") && mid[0].message.contains("about 10 %"), "{}", mid[0].message);
    let lbm = advise(&stream(SolverKind::Lbm, "Air", 150.0, 1.2));
    assert!(lbm[0].rule == "bp.physics.compressibility" && lbm[0].message.contains("lattice runs at Mach 0.09"), "{lbm:?}");
    // a gas of its own is taken as air, and says so
    let he = advise(&stream(SolverKind::Fv, "Helium", 150.0, 0.17));
    assert!(he[0].message.contains("in \"Helium\", taken as air at 15 °C"), "{}", he[0].message);
    // 30 m/s: nothing; 100 m/s is Mach 0.29, still nothing
    assert!(advise(&stream(SolverKind::Lbm, "Air", 30.0, 1.2)).is_empty());
    assert!(advise(&stream(SolverKind::Fv, "Air", 100.0, 1.225)).is_empty());
    // water is a liquid: no Mach rule at any speed
    assert!(advise(&stream(SolverKind::Lbm, "Water", 400.0, 998.0)).is_empty());
    assert!(advise(&stream(SolverKind::Fv, "Sea water", 400.0, 1025.9)).is_empty());
    // no inlet (speed 0): nothing
    assert!(advise(&stream(SolverKind::Fv, "Air", 0.0, 1.225)).is_empty());
    // accepting the density changes at 150 m/s does not accept shock waves at 400 m/s
    let a = Accepted { rule: "bp.physics.compressibility".into(), node: "physics/Fluid".into(), reason: "a first look".into() };
    let after = apply_accepted(advise(&stream(SolverKind::Fv, "Air", 400.0, 1.225)), &[a]);
    assert_eq!(after[0].severity, Severity::Warning);
    for i in all.iter().chain(mid.iter()) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn mach_bands_start_at_0_3_and_0_7_each_with_its_hint() {
    use fluidcraft_case::regime::{AIR_SOUND_SPEED, INCOMPRESSIBLE_BELOW_MACH, SHOCKS_FROM_MACH};
    // just either side of each edge (about 102 and 238 m/s in air): one rule or none
    let at = |m: f64| advise(&stream(SolverKind::Fv, "Air", m * AIR_SOUND_SPEED, 1.225));
    assert!(at(INCOMPRESSIBLE_BELOW_MACH - 1e-3).is_empty());
    for m in [INCOMPRESSIBLE_BELOW_MACH + 1e-3, SHOCKS_FROM_MACH - 1e-3] {
        let v = at(m);
        assert_eq!(v.len(), 1, "Mach {m}: {v:?}");
        assert_eq!(v[0].rule, "bp.physics.compressibility", "Mach {m}");
        assert!(v[0].hint.as_deref().unwrap().contains("first look"), "{:?}", v[0].hint);
    }
    for m in [SHOCKS_FROM_MACH + 1e-3, 1.5, 3.0] {
        let v = at(m);
        assert_eq!(v.len(), 1, "Mach {m}: {v:?}");
        assert_eq!(v[0].rule, "bp.physics.shock_waves", "Mach {m}");
        let hint = v[0].hint.as_deref().unwrap();
        assert!(hint.contains("do not use its forces or pressures") && !hint.contains("first look"), "{hint}");
    }
}

#[test]
fn the_density_based_solver_is_warned_only_in_slow_flow() {
    // a free stream that lets the gas compress: Mach 3.5 at -10 °C (1138 m/s) needs no warning
    let gas = |mach: f64, speed: f64| Facts {
        solver: SolverKind::Fv,
        stream: Some(StreamFacts { physics: "Air".into(), fluid: "Air".into(), speed, density: 1.34, mach: Some(mach), reflecting_sides: vec![], free_stream: None, constant_viscosity: None, laminar_flux: None }),
        ..Default::default()
    };
    assert!(advise(&gas(3.5, 1138.0)).is_empty(), "{:?}", advise(&gas(3.5, 1138.0)));
    assert!(advise(&gas(0.8, 260.0)).is_empty());
    // Mach 0.15: slow for a density-based solver, which says so and names the switch
    let slow = advise(&gas(0.15, 51.0));
    assert_eq!(slow.len(), 1, "{slow:?}");
    assert_eq!((slow[0].rule.as_str(), slow[0].severity), ("bp.physics.density_based_at_low_mach", Severity::Warning));
    assert!(slow[0].message.contains("Mach 0.15 (51 m/s)") && slow[0].message.contains("converges slowly"), "{}", slow[0].message);
    assert!(slow[0].hint.as_deref().unwrap().contains("pressure based"), "{:?}", slow[0].hint);
    assert!(rule(&slow[0].rule).is_some(), "{} is not in the catalog", slow[0].rule);
    // no free-stream speed yet: nothing
    assert!(advise(&gas(0.0, 0.0)).is_empty());
    // the incompressible solvers' shock warning names the density-based solver
    let fast = advise(&stream(SolverKind::Fv, "Air", 400.0, 1.225));
    assert!(fast[0].message.contains("the pressure-based solver keeps the density constant"), "{}", fast[0].message);
    assert!(fast[0].hint.as_deref().unwrap().contains("Finite volume, density based"), "{:?}", fast[0].hint);
}

#[test]
fn far_sides_that_reflect_shocks_are_flagged_from_mach_0_7() {
    use fluidcraft_case::setup::BoundaryKind;
    let free = BoundaryKind::free_stream(2.0, [1.0, 0.0, 0.0]);
    let gas = |mach: f64, free_stream: Option<BoundaryKind>| Facts {
        solver: SolverKind::Fv,
        stream: Some(StreamFacts {
            physics: "Air".into(),
            fluid: "Air".into(),
            speed: mach * 340.3,
            density: 1.225,
            mach: Some(mach),
            reflecting_sides: vec![("Tunnel".into(), "Tunnel sides".into())],
            free_stream,
            constant_viscosity: None,
            laminar_flux: None,
        }),
        ..Default::default()
    };
    // Mach 2: the bow shock reflects; the fix puts the free stream on the sides
    let v = advise(&gas(2.0, Some(free.clone())));
    assert_eq!(v.len(), 1, "{v:?}");
    let i = &v[0];
    assert_eq!((i.rule.as_str(), i.severity, i.node.0.as_str()), ("bp.boundary.reflecting_sides", Severity::Warning, "regions/Tunnel/Tunnel sides"));
    assert!(i.message.contains("Mach 2.00") && i.message.contains("\"Tunnel sides\"") && i.message.contains("bow shock"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!((fix.command.as_str(), fix.params["region"].as_str(), fix.params["name"].as_str()), ("boundary.set", Some("Tunnel"), Some("Tunnel sides")));
    assert_eq!(serde_json::from_value::<BoundaryKind>(fix.params["kind"].clone()).unwrap(), free);
    assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    // transonic: the walls hold the flow in; without a free stream to copy, a hint
    let t = advise(&gas(0.85, None));
    assert!(t.len() == 1 && t[0].message.contains("choke") && t[0].fix.is_none() && t[0].hint.is_some(), "{t:?}");
    // below Mach 0.7 no shocks form: nothing
    assert!(advise(&gas(0.5, Some(free))).is_empty());
}

#[test]
fn heat_on_the_lattice_boltzmann_method_has_the_rules_that_hold_there() {
    let on_lattice = |f: Facts| Facts { solver: SolverKind::Lbm, ..f };
    let heat = |f: &Facts| rules(f).into_iter().filter(|r| r.starts_with("bp.heat") || r.starts_with("bp.radiation")).collect::<Vec<_>>();
    // the lattice carries heat and what follows the stream: what holds for them holds there too
    let mut f = on_lattice(heated(true, 588.0, 5.0));
    f.heat.as_mut().unwrap().scalars_without_source = vec!["Smoke".into()];
    assert_eq!(heat(&f), ["bp.heat.scalar_source", "bp.heat.boussinesq"]);
    assert_eq!(heat(&on_lattice(heated(false, 308.15, 0.5))), ["bp.heat.buoyancy_off"]);
    // the turbulence model and the wall functions are the finite volumes'
    let mut f = on_lattice(heated(true, 298.0, 0.0));
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::WallFunctions;
    assert!(heat(&f).is_empty(), "{:?}", heat(&f));
    // it has no radiation; without any switched on there is nothing to leave out
    let on = fluidcraft_case::radiation::Radiation::new(fluidcraft_case::radiation::RadiationModel::DiscreteOrdinates);
    let i = advise(&on_lattice(radiating(Some(on), 298.0, 5.0, None))).into_iter().find(|i| i.rule == "bp.radiation.ignored_by_lbm").unwrap();
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Warning, "physics/Fluid/energy"));
    assert_eq!(i.fix.as_ref().unwrap().params["method"]["method"], "fv_rans");
    assert!(rule(&i.rule).is_some());
    assert!(heat(&on_lattice(radiating(None, 298.0, 5.0, None))).is_empty());
}

#[test]
fn laminar_compressible_flow_wants_a_viscosity_that_follows_the_temperature() {
    use fluidcraft_case::setup::{material, BoundaryKind, Material, Sutherland};
    // what the case reports for a gas whose viscosity is constant: the fix, its material with
    // Sutherland's law for air
    let with = Material { sutherland: Some(Sutherland::AIR), ..material("Air").unwrap() };
    let gas = |mach: f64, turbulence: Turbulence, constant_viscosity: Option<Material>| Facts {
        solver: SolverKind::Fv,
        physics: Some(Physics { name: "Air".into(), time: Time::Steady, turbulence, wall_treatment: WallTreatment::AllYPlus, free_surface: false, moving_body: false }),
        stream: Some(StreamFacts {
            physics: "Air".into(),
            fluid: "Air".into(),
            speed: mach * 340.3,
            density: 1.225,
            mach: Some(mach),
            reflecting_sides: vec![],
            free_stream: Some(BoundaryKind::FreeStream { mach, direction: [1.0, 0.0, 0.0], pressure: 0.0, temperature: 263.15 }),
            constant_viscosity,
            laminar_flux: None,
        }),
        ..Default::default()
    };
    // Mach 3.5 at -10 °C: up to 908 K by the walls, where air is 2.4 times as viscous
    let v: Vec<Issue> = advise(&gas(3.5, Turbulence::Laminar, Some(with.clone()))).into_iter().filter(|i| i.rule == "bp.physics.constant_viscosity_compressible").collect();
    assert_eq!(v.len(), 1, "{v:?}");
    let i = &v[0];
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Warning, "materials/Air"));
    assert!(i.message.contains("Mach 3.5") && i.message.contains("908 K") && i.message.contains("2.4 times"), "{}", i.message);
    let said = in_everyday_units(|| {
        advise(&gas(3.5, Turbulence::Laminar, Some(with.clone()))).into_iter().find(|i| i.rule == "bp.physics.constant_viscosity_compressible").unwrap().message
    });
    assert!(said.contains("towards 635 °C, where") && said.contains("as at -10 °C:"), "{said}");
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "material.set");
    assert_eq!(fix.params["material"]["sutherland"]["constant"], 110.4);
    assert!(rule(&i.rule).is_some());
    // inviscid flow has no viscosity; a law already there, or slow flow, needs nothing
    let none = |f: &Facts| advise(f).iter().all(|i| i.rule != "bp.physics.constant_viscosity_compressible");
    assert!(none(&gas(3.5, Turbulence::Inviscid, Some(with.clone()))));
    assert!(none(&gas(3.5, Turbulence::Laminar, None)));
    assert!(none(&gas(0.5, Turbulence::Laminar, Some(with))));
}

#[test]
fn laminar_compressible_flow_with_a_flux_that_smears_the_thermal_layer_is_warned() {
    // what the case reports for laminar flow on the density-based solver with HLLE or Rusanov:
    // the flux's name
    let gas = |laminar_flux: Option<&str>| Facts {
        solver: SolverKind::Fv,
        stream: Some(StreamFacts {
            physics: "Air".into(),
            fluid: "Air".into(),
            speed: 3.5 * 325.2,
            density: 0.0132,
            mach: Some(3.5),
            reflecting_sides: vec![],
            free_stream: None,
            constant_viscosity: None,
            laminar_flux: laminar_flux.map(String::from),
        }),
        ..Default::default()
    };
    let v: Vec<Issue> = advise(&gas(Some("HLLE"))).into_iter().filter(|i| i.rule == "bp.physics.laminar_gas_flux").collect();
    assert_eq!(v.len(), 1, "{v:?}");
    let i = &v[0];
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Warning, "solvers/solver"));
    assert!(i.message.contains("the HLLE flux") && i.message.contains("heat flux"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "solver.set");
    assert_eq!(fix.params["method"], serde_json::json!({"method": "fv_density", "flux": "hllc"}));
    assert!(rule(&i.rule).is_some());
    // HLLC, AUSM+-up or inviscid flow: nothing to say
    assert!(advise(&gas(None)).iter().all(|i| i.rule != "bp.physics.laminar_gas_flux"));
}

/// The stream facts of a Mach 2 free stream of air on the density-based solver.
fn density_stream() -> StreamFacts {
    StreamFacts {
        physics: "Fluid".into(),
        fluid: "Air".into(),
        speed: 700.0,
        density: 1.2,
        mach: Some(2.0),
        reflecting_sides: vec![],
        free_stream: None,
        constant_viscosity: None,
        laminar_flux: None,
    }
}

#[test]
fn laminar_flow_at_high_reynolds_numbers_on_the_density_based_solver_is_offered_k_omega_sst() {
    // the density-based solver has k-ω SST and no transition model: the warning stays, with that fix
    let mut f = fv(Turbulence::Laminar, 100.0);
    let warned = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.physics.laminar_at_high_re");
    assert!(warned(&f).unwrap().fix.is_some(), "the pressure-based solver offers a turbulence model");
    f.stream = Some(density_stream());
    let i = warned(&f).expect("the laminar warning");
    let fix = i.fix.as_ref().expect("a fix");
    assert_eq!((fix.command.as_str(), fix.params["turbulence"].as_str()), ("physics.set", Some("k_omega_sst")), "{fix:?}");
    assert!(i.hint.as_deref().unwrap().contains("y+ of about 1"), "{:?}", i.hint);
}

#[test]
fn k_omega_sst_on_the_density_based_solver_has_no_wall_functions_and_needs_y_plus_2() {
    let mut f = fv(Turbulence::KOmegaSst, 700.0);
    f.stream = Some(density_stream());
    let wall = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus");
    // the run's wall y+ is judged against 2, whatever wall treatment the physics has (all y+ would take 300)
    f.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: YPlus::of(&[5.0, 8.0, 12.0], (0.0, 2.0)), ..Default::default() });
    let i = wall(&f).expect("advice on the coarse wall");
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("no wall functions") && i.message.contains("y+ about 1"), "{}", i.message);
    assert!(i.fix.is_none(), "all y+ is not a fix on this solver: {:?}", i.fix);
    f.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: YPlus::of(&[0.4, 0.9, 1.6], (0.0, 2.0)), ..Default::default() });
    assert!(wall(&f).is_none(), "{:?}", wall(&f));
    // the same wall y+ on the pressure-based solver is within what all y+ handles
    f.stream = None;
    f.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: YPlus::of(&[5.0, 8.0, 12.0], WallTreatment::AllYPlus.y_plus_range()), ..Default::default() });
    assert!(wall(&f).is_none_or(|i| i.severity != Severity::Warning), "{:?}", wall(&f));
    // first cells inside the viscous sublayer everywhere (water through a pipe): nothing to make thinner
    f.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: YPlus::of(&[0.12, 0.52, 1.33], WallTreatment::AllYPlus.y_plus_range()), ..Default::default() });
    assert!(wall(&f).is_none(), "{:?}", wall(&f));
}

/// A transient LES or DES of the 1 m body at `speed` in air, one flow-through a second.
fn scale_resolving(turbulence: Turbulence, speed: f64) -> Facts {
    let mut f = fv(turbulence, speed);
    f.physics.as_mut().unwrap().time = Time::Transient;
    f.scale_resolving = Some(ScaleResolvingFacts { physics: "Fluid".into(), turbulence, settings: Default::default(), flow_through: Some(1.0), end_time: None, courant: None });
    f
}

/// A non-Newtonian fluid of `law` (density 1000) flowing at 1 m/s past a 0.1 m body.
fn non_newtonian(turbulence: Turbulence, law: fluidcraft_case::rheology::ViscosityLaw, reference: f64) -> Facts {
    let mut f = fv(turbulence, 1.0);
    let material = fluidcraft_case::setup::Material {
        name: "Slurry".into(),
        density: 1000.0,
        viscosity: reference,
        thermal: None,
        sutherland: None,
        vapour_pressure: None,
        non_newtonian: Some(fluidcraft_case::rheology::NonNewtonian::new(law)),
        phase_change: None,
        laws: Default::default(),
        provenance: Default::default(),
    };
    f.rheology = Some(RheologyFacts { material, speed: 1.0, length: Some(0.1) });
    f
}

/// A still gas (no forced flow) between a hot wall at `t_hot` and the 288 K start, with
/// `radiation`, the hot wall of emissivity `e`.
fn radiating(radiation: Option<fluidcraft_case::radiation::Radiation>, t_hot: f64, speed: f64, e: Option<f64>) -> Facts {
    let mut f = heated(true, t_hot, speed);
    f.radiation = Some(RadiationFacts {
        physics: "Fluid".into(),
        radiation,
        available: true,
        gas: true,
        conductivity: Some(0.026),
        beam_length: None,
        cells_across: None,
        walls: vec![RadiatingWall { region: "Tunnel".into(), boundary: "Hot wall".into(), temperature: Some(t_hot), emissivity: e }],
    });
    f
}

fn flag_fsi(explicit: bool, solid_density: f64, fluid_density: f64, dt: f64) -> Facts {
    use fluidcraft_case::fsi::{BeamSpec, BeamSupport, CouplingScheme, FsiCoupling, Structure};
    // a flag 0.35 m long, 2 cm thick, as in Turek & Hron's benchmark
    let beam = BeamSpec {
        root: [0.0; 3],
        tip: [0.35, 0.0, 0.0],
        normal: [0.0, 1.0, 0.0],
        support: BeamSupport::Cantilever,
        elements: 20,
        youngs_modulus: 1.4e6,
        poisson_ratio: 0.4,
        density: solid_density,
        area: 0.02 * 0.05,
        second_moment: [0.05 * 0.02f64.powi(3) / 12.0, 0.02 * 0.05f64.powi(3) / 12.0],
        torsion_constant: None,
        damping_ratio: 0.0,
    };
    let structure = Structure::Beam(beam);
    let mut c = FsiCoupling::new("Flag", vec!["Flag/surface".into()], structure.clone());
    if explicit {
        c.coupling = CouplingScheme::Explicit;
    }
    let mut f = fv(Turbulence::Laminar, 1.0);
    f.physics.as_mut().unwrap().time = Time::Transient;
    f.fsi = Some(FsiFacts {
        coupling: c,
        physics: "Fluid".into(),
        transient: true,
        dt: Some(dt),
        frequency: structure.first_frequency(),
        added_mass_ratio: structure.added_mass_ratio(fluid_density),
        record: None,
        folded: false,
    });
    f
}

/// Water at `speed` m/s past a 1 m body, cavitating at reference pressure `p_ref` (Pa).
fn cavitating(model: fluidcraft_case::setup::CavitationModel, p_ref: f64, speed: f64) -> Facts {
    use fluidcraft_case::setup::Cavitation;
    let mut f = fv(Turbulence::KOmegaSst, speed);
    let p = f.physics.as_mut().unwrap();
    (p.time, p.free_surface) = (Time::Transient, true);
    let mut settings = Cavitation::new(model);
    settings.vapour_pressure = fluidcraft_case::Resolved::user(2339.2);
    settings.reference_speed = fluidcraft_case::Resolved::user(speed);
    settings.reference_pressure = p_ref;
    f.cavitation = Some(CavitationFacts { physics: "Fluid".into(), settings, density: 998.2, g: None, height: Some(1.0), mesh_zones: None });
    f
}

#[test]
fn cavitation_rules_follow_the_cavitation_number_the_depth_and_the_model() {
    use fluidcraft_case::setup::CavitationModel;
    let has = |f: &Facts, id: &str| rules(f).iter().any(|r| r == id);
    // 200 kPa at 10 m/s: σ = 3.96, gravity's 2 g h / U² = 0.196 is 5 % of it; every finding is
    // advice (info), the time-scale note always comes
    let f = cavitating(CavitationModel::default(), 2e5, 10.0);
    assert!((f.cavitation.as_ref().unwrap().sigma().unwrap() - 3.96034).abs() < 1e-4);
    let found = advise(&f);
    assert!(found.iter().filter(|i| i.rule.starts_with("bp.cavitation.")).all(|i| i.severity == Severity::Info), "{found:?}");
    assert!(has(&f, "bp.cavitation.time_scales"));
    for id in ["bp.cavitation.regime", "bp.cavitation.reference_pressure", "bp.cavitation.hydrostatics", "bp.cavitation.empirical_constants", "bp.cavitation.mesh"] {
        assert!(!has(&f, id), "{id} spoke for a plain case");
    }
    // the standard atmosphere is a reminder to set the absolute pressure at the body
    assert!(has(&cavitating(CavitationModel::default(), 101_325.0, 10.0), "bp.cavitation.reference_pressure"));
    // σ = 40.0 at 2 MPa: no cavity to expect; σ = 0.033 at 4 kPa: supercavitation
    let high = advise(&cavitating(CavitationModel::default(), 2e6, 10.0));
    assert!(high.iter().any(|i| i.rule == "bp.cavitation.regime" && i.message.contains("little or no cavity")));
    let low = advise(&cavitating(CavitationModel::default(), 4e3, 10.0));
    assert!(low.iter().any(|i| i.rule == "bp.cavitation.regime" && i.message.contains("supercavitation")));
    // slow and tall: at 3 m/s over 1 m, 2 g h / U² = 2.18 against σ = 3.93 (20 kPa): a warning
    // with the fix that switches gravity on; with gravity on it is quiet
    let mut slow = cavitating(CavitationModel::default(), 2e4, 3.0);
    let i = advise(&slow).into_iter().find(|i| i.rule == "bp.cavitation.hydrostatics").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.unwrap();
    assert_eq!((fix.command.as_str(), fix.params["gravity"][2].as_f64()), ("physics.set", Some(-9.80665)));
    slow.cavitation.as_mut().unwrap().g = Some(9.80665);
    assert!(!has(&slow, "bp.cavitation.hydrostatics"));
    // an empirical model: calibrate, or switch to Schnerr–Sauer keeping the other settings
    let kunz = cavitating(CavitationModel::from_id("kunz").unwrap(), 2e5, 10.0);
    let i = advise(&kunz).into_iter().find(|i| i.rule == "bp.cavitation.empirical_constants").unwrap();
    let fix = i.fix.unwrap();
    assert_eq!(fix.command, "cavitation.set");
    assert_eq!(fix.params["cavitation"]["model"]["type"], "schnerr_sauer");
    assert_eq!(fix.params["cavitation"]["reference_pressure"], 2e5);
    // an automated mesh without refinement zones
    let mut meshed = cavitating(CavitationModel::default(), 2e5, 10.0);
    meshed.fv_mesh = Some(FvMesh { mesh: "Automated mesh".into(), source: FvSource::Automated, automated_alternative: None, layers: None, thin: None });
    meshed.cavitation.as_mut().unwrap().mesh_zones = Some(0);
    let i = advise(&meshed).into_iter().find(|i| i.rule == "bp.cavitation.mesh").unwrap();
    assert_eq!(i.node.to_string(), "meshes/Automated mesh");
    meshed.cavitation.as_mut().unwrap().mesh_zones = Some(1);
    assert!(!has(&meshed, "bp.cavitation.mesh"));
    // every cavitation finding is in the catalog
    for i in advise(&kunz).into_iter().chain(low).chain(high) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

/// Water, oil (850 kg/m³) and air in a tank, the oil starting `thick` m thick on cells of `cell` m.
fn layered(thick: f64, cell: Option<f64>) -> Facts {
    let mut f = fv(Turbulence::Laminar, 1.0);
    let p = f.physics.as_mut().unwrap();
    (p.time, p.free_surface) = (Time::Transient, true);
    let fluids = vec![("Water".into(), 998.2), ("Oil".into(), 850.0), ("Air".into(), 1.204)];
    f.multiphase = Some(MultiphaseFacts { physics: "Fluid".into(), fluids, starts: vec![("Oil".into(), thick)], cell, g: Some(9.80665) });
    f
}

#[test]
fn les_courant_number_and_wall_resolution() {
    let mut f = scale_resolving(Turbulence::Les, 1.0);
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.les.") || r.starts_with("bp.des.")), "{:?}", rules(&f));
    // a tenth of the resolved cells above Courant 1 at the end of the run
    f.scale_resolving.as_mut().unwrap().courant = Some(CourantFacts { max: 2.4, above_one: 0.1 });
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.les.courant").unwrap();
    assert!(i.severity == Severity::Warning && i.fix.is_none() && i.hint.is_some(), "{i:?}");
    // with a time step you set, the fix hands it back to the solver
    f.time.user_dt = Some(0.01);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.les.courant").unwrap();
    assert_eq!(i.fix.unwrap().command, "value.reset");
    // a few cells above 1 are fine
    f.scale_resolving.as_mut().unwrap().courant = Some(CourantFacts { max: 1.2, above_one: 0.01 });
    assert!(!rules(&f).contains(&"bp.les.courant".to_string()));
    // the first cells at y+ 8: not a wall-resolved LES
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[5.0, 8.0, 12.0], (0.0, 300.0)), ..Default::default() });
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.les.wall_resolution").unwrap();
    assert_eq!(i.fix.unwrap().params["turbulence"], "des");
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[0.3, 0.8, 1.5], (0.0, 300.0)), ..Default::default() });
    assert!(!rules(&f).contains(&"bp.les.wall_resolution".to_string()));
    // Re 2·10⁶ on the body: DES is the practical choice
    assert!(rules(&scale_resolving(Turbulence::Les, 30.0)).contains(&"bp.les.reynolds".to_string()));
    for i in advise(&f) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

fn porous_zone(net: bool) -> PorousFacts {
    PorousFacts {
        region: "Tunnel".into(),
        zone: if net { "Cage".into() } else { "Filter".into() },
        net,
        across: Some(0.5),
        cell: Some(0.05),
        loss: Some(2.0),
        typed: (!net).then_some((1e6, 10.0)),
        mu: 1e-3,
        rho: 1000.0,
        solidity: net.then_some(0.2),
        screen: net.then_some(fluidcraft_case::porous::ScreenModel::Loland),
        twine_re: net.then_some(1000.0),
        zone_json: serde_json::json!({"name": "Cage", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 5, "length": 5},
                                      "model": {"type": "net", "twine_diameter": 0.003, "bar_length": 0.025, "screen": "loland"}}),
        ignored_by: None,
    }
}

#[test]
fn porous_and_net_rules_speak_where_they_should() {
    let has = |f: &Facts, r: &str| rules(f).contains(&r.to_string());
    let with = |p: PorousFacts| {
        let mut f = fv(Turbulence::KOmegaSst, 1.0);
        f.porous = vec![p];
        f
    };
    // ten cells across, ordinary resistances, a net in range: no advice
    for net in [false, true] {
        let f = with(porous_zone(net));
        assert!(!rules(&f).iter().any(|r| r.starts_with("bp.porous.")), "{:?}", rules(&f));
    }
    // two cells across the zone
    let mut p = porous_zone(false);
    p.across = Some(0.1);
    assert!(has(&with(p.clone()), "bp.porous.cells_across"));
    // a solver that does not include the zone: that alone is said
    p.ignored_by = Some("the density-based solver".into());
    let f = with(p);
    assert!(has(&f, "bp.porous.solver") && !has(&f, "bp.porous.cells_across"));
    // an automatic net layer (three cells) is never too thin
    let mut p = porous_zone(true);
    p.across = None;
    assert!(!has(&with(p), "bp.porous.cells_across"));
    // a dense net, and a Løland net in slow flow (with a fix to the Reynolds-dependent model)
    let mut p = porous_zone(true);
    p.solidity = Some(0.45);
    assert!(has(&with(p), "bp.porous.screen_range"));
    let mut p = porous_zone(true);
    p.twine_re = Some(80.0);
    let i = advise(&with(p)).into_iter().find(|i| i.rule == "bp.porous.screen_range").unwrap();
    let fix = i.fix.unwrap();
    assert_eq!(fix.command, "zone.set");
    assert_eq!(fix.params["zone"]["model"]["screen"], "kristiansen_faltinsen");
    serde_json::from_value::<fluidcraft_case::zones::PhysicsZone>(fix.params["zone"].clone()).unwrap();
    // the Reynolds-dependent model beyond its fit
    let mut p = porous_zone(true);
    p.screen = Some(fluidcraft_case::porous::ScreenModel::KristiansenFaltinsen);
    p.twine_re = Some(5e4);
    assert!(has(&with(p), "bp.porous.screen_range"));
    // STAR-CCM+'s P_v typed as 1/K, and a zone that is nearly a wall
    let mut p = porous_zone(false);
    p.typed = Some((20.0, 0.0));
    assert!(has(&with(p), "bp.porous.units"));
    let mut p = porous_zone(false);
    p.loss = Some(5e4);
    assert!(has(&with(p), "bp.porous.units"));
    // three dynamic pressures per cell: the jump at the zone's faces costs a share of the drop
    let mut p = porous_zone(false);
    p.loss = Some(30.0);
    let f = with(p);
    assert!(has(&f, "bp.porous.cell_loss") && !has(&f, "bp.porous.steady_convergence"));
    // a very resistive zone in a steady run
    let mut p = porous_zone(false);
    p.loss = Some(500.0);
    let f = with(p);
    assert!(has(&f, "bp.porous.steady_convergence"));
    for i in advise(&f) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn des_formulation_grey_area_and_statistics_time() {
    use fluidcraft_case::setup::DesVariant;
    let mut f = scale_resolving(Turbulence::Des, 10.0);
    let r = rules(&f);
    assert!(r.contains(&"bp.des.grey_area".to_string()) && !r.contains(&"bp.des.grid_induced_separation".to_string()), "{r:?}");
    f.scale_resolving.as_mut().unwrap().settings.des = DesVariant::Des;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.des.grid_induced_separation").unwrap();
    let fix = i.fix.unwrap();
    assert_eq!((fix.command.as_str(), fix.params["des"].as_str()), ("scale_resolving.set", Some("ddes")));
    // statistics after 2 flow-throughs of wash-out: 3 flow-throughs average over 1, 1.5 never start
    let stats = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.les.statistics_time");
    f.time.flow_throughs = Some(3.0);
    let i = stats(&f).unwrap();
    assert!(i.severity == Severity::Info && i.message.contains("over 1 flow-through"), "{}", i.message);
    f.time.flow_throughs = Some(1.5);
    assert_eq!(stats(&f).unwrap().severity, Severity::Warning);
    f.time.flow_throughs = Some(20.0);
    assert!(stats(&f).is_none());
    // a simulated-time limit counts in flow-through times too, and a start you set moves it
    f.time.flow_throughs = None;
    let sr = f.scale_resolving.as_mut().unwrap();
    sr.end_time = Some(8.0);
    sr.settings.statistics_start.set(6.0);
    assert!(stats(&f).unwrap().message.contains("over 2 flow-through"));
    // no statistics, no rule
    f.scale_resolving.as_mut().unwrap().settings.statistics = fluidcraft_case::setup::Statistics::Off;
    assert!(stats(&f).is_none());
}

#[test]
fn sst_sas_courant_number_instability_and_statistics() {
    let mut f = scale_resolving(Turbulence::KOmegaSstSas, 10.0);
    let r = rules(&f);
    // where SAS resolves eddies, and none of the DES or LES rules
    assert!(r.contains(&"bp.sas.instability".to_string()), "{r:?}");
    assert!(!r.iter().any(|r| r.starts_with("bp.des.") || r == "bp.les.wall_resolution" || r == "bp.les.reynolds"), "{r:?}");
    // the Courant number where the SAS source acts
    f.scale_resolving.as_mut().unwrap().courant = Some(CourantFacts { max: 3.0, above_one: 0.2 });
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.les.courant").unwrap();
    assert!(i.message.contains("an SST-SAS run needs it below 1 there") && i.message.contains("unsteady RANS"), "{}", i.message);
    f.time.user_dt = Some(0.01);
    f.scale_resolving.as_mut().unwrap().courant = None;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.les.courant").unwrap();
    assert!(i.message.contains("time step of an SST-SAS run") && i.message.contains("at 1 "), "{}", i.message);
    // its time statistics are on by default, as for LES and DES
    f.time.flow_throughs = Some(3.0);
    assert!(rules(&f).contains(&"bp.les.statistics_time".to_string()));
    for i in advise(&f) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn every_k_epsilon_model_hears_that_separation_needs_sst() {
    // 10 m/s over 1 m of air (Re 6.7e5); laminar flow below the threshold says nothing
    for t in [Turbulence::RealizableKEpsilon, Turbulence::StandardKEpsilon, Turbulence::RngKEpsilon] {
        let i = advise(&fv(t, 10.0)).into_iter().find(|i| i.rule == "bp.physics.separation_model").unwrap_or_else(|| panic!("{t}"));
        assert!(i.message.starts_with(t.label()), "{}", i.message);
        assert_eq!(i.fix.unwrap().params["turbulence"], "k_omega_sst");
    }
    assert!(!rules(&fv(Turbulence::KOmegaSst, 10.0)).contains(&"bp.physics.separation_model".to_string()));
}

#[test]
fn a_turbulence_model_gets_the_viscosity_the_fluid_has_in_the_flow() {
    use fluidcraft_case::rheology::ViscosityLaw;
    // a power law with K = 0.5, n = 0.5: at 8V/D = 80 1/s the Metzner–Reed viscosity is
    // 0.5 ((3·0.5 + 1)/(4·0.5))^0.5 80^-0.5 = 0.0625 Pa·s
    let law = ViscosityLaw::PowerLaw { consistency: 0.5, index: 0.5 };
    let r = non_newtonian(Turbulence::KOmegaSst, law, 1e-3).rheology.unwrap();
    let (mu, re) = r.metzner_reed().unwrap();
    assert!((mu - 0.5 * (1.25f64).sqrt() / 80f64.sqrt()).abs() < 1e-12, "{mu}");
    assert!((re - 1000.0 * 0.1 / mu).abs() < 1e-9);
    let a = advise(&non_newtonian(Turbulence::KOmegaSst, law, 1e-3));
    let i = a.iter().find(|i| i.rule == "bp.physics.non_newtonian_reynolds").expect("the reference viscosity is 60 times too low");
    assert_eq!(i.node.0, "materials/Slurry");
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "material.set");
    let set = fix.params["material"]["viscosity"].as_f64().unwrap();
    assert!((set / mu - 1.0).abs() < 1e-3, "{set} {mu}");
    assert!(fix.params["material"]["non_newtonian"]["law"] == "power_law", "the law stays");
    // close enough, or laminar: nothing to say
    assert!(!rules(&non_newtonian(Turbulence::KOmegaSst, law, 0.05)).contains(&"bp.physics.non_newtonian_reynolds".to_string()));
    assert!(!rules(&non_newtonian(Turbulence::Laminar, law, 1e-3)).contains(&"bp.physics.non_newtonian_reynolds".to_string()));
}

#[test]
fn wall_functions_are_newtonian() {
    use fluidcraft_case::rheology::ViscosityLaw;
    let law = ViscosityLaw::Carreau { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568 };
    let mut f = non_newtonian(Turbulence::KOmegaSst, law, 0.004);
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::WallFunctions;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.physics.non_newtonian_wall_functions").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().params["wall_treatment"], "low_y_plus");
    // all y+ resolves the wall on a fine mesh, and falls back to a wall law on a coarse one
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::AllYPlus;
    assert!(!rules(&f).contains(&"bp.physics.non_newtonian_wall_functions".to_string()));
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[20.0, 30.0, 40.0], WallTreatment::AllYPlus.y_plus_range()), ..Default::default() });
    assert!(rules(&f).contains(&"bp.physics.non_newtonian_wall_functions".to_string()));
}

#[test]
fn a_yield_stress_fluid_is_told_about_its_regularisation_and_bounds() {
    use fluidcraft_case::rheology::ViscosityLaw;
    let law = ViscosityLaw::Bingham { yield_stress: 10.0, plastic_viscosity: 0.1 };
    let mut f = non_newtonian(Turbulence::Laminar, law, 0.1);
    // automatic regularisation, no run: nothing to say
    assert!(!rules(&f).iter().any(|r| r.contains("regularisation") || r.contains("bounds")), "{:?}", rules(&f));
    // a weak one set by hand: γ̇_y = 100 1/s, m = 0.5 s gives m γ̇_y = 50
    let mat = &mut f.rheology.as_mut().unwrap().material;
    mat.non_newtonian.as_mut().unwrap().regularisation = Some(0.5);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.physics.yield_stress_regularisation").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.unwrap();
    assert_eq!(fix.command, "material.non_newtonian");
    assert!(fix.params["non_newtonian"].get("regularisation").is_none(), "{}", fix.params);
    // after a run: unyielded cells and the viscosity at its highest bound
    f.rheology.as_mut().unwrap().material.non_newtonian.as_mut().unwrap().regularisation = None;
    f.run = Some(RunFacts { finished: true, viscosity_at_bounds: Some((0.0, 0.3)), unyielded_share: Some(0.25), ..Default::default() });
    let a = advise(&f);
    let i = a.iter().find(|i| i.rule == "bp.physics.yield_stress_regularisation").unwrap();
    assert_eq!(i.severity, Severity::Info);
    assert!(i.message.contains("25 %"), "{}", i.message);
    let b: Vec<_> = a.iter().filter(|i| i.rule == "bp.physics.viscosity_bounds").collect();
    assert_eq!(b.len(), 1);
    assert!(b[0].message.contains("highest") && b[0].message.contains("30 %"), "{}", b[0].message);
    for i in &a {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn fsi_coupling_follows_the_added_mass_and_the_structures_period() {
    let raised = |f: &Facts, id: &str| advise(f).into_iter().find(|i| i.rule == id);
    // a flag as dense as water, in water, coupled once per step: unstable, iterate instead
    let f = flag_fsi(true, 1000.0, 1000.0, 1e-3);
    let i = raised(&f, "bp.fsi.added_mass_explicit").expect("added-mass warning");
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.unwrap();
    assert_eq!((fix.command.as_str(), fix.params["fsi"]["coupling"].as_str()), ("fsi.set", Some("implicit")));
    // a steel flag in air is fine explicitly, and nothing is said when it iterates
    assert!(raised(&flag_fsi(true, 7800.0, 1.2, 1e-3), "bp.fsi.added_mass_explicit").is_none());
    assert!(raised(&flag_fsi(false, 1000.0, 1000.0, 1e-3), "bp.fsi.added_mass_explicit").is_none());
    // the first period (about 1 s for this flag) in about one step of 1 s: too few; 1 ms is plenty
    let i = raised(&flag_fsi(false, 1000.0, 1000.0, 1.0), "bp.fsi.steps_per_period").expect("time step warning");
    let fix = i.fix.unwrap();
    assert_eq!(fix.command, "value.set");
    let dt = fix.params["value"].as_f64().unwrap();
    let fr = flag_fsi(false, 1000.0, 1000.0, 1.0).fsi.unwrap().frequency.unwrap();
    assert!((dt * fr - 1.0 / 40.0).abs() < 1e-12, "{dt} {fr}");
    assert!(raised(&flag_fsi(false, 1000.0, 1000.0, 1e-3), "bp.fsi.steps_per_period").is_none());
    for i in advise(&flag_fsi(true, 1000.0, 1000.0, 1.0)) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

#[test]
fn radiation_is_asked_for_where_it_carries_the_heat_and_off_where_it_does_not() {
    use fluidcraft_case::radiation::{Radiation, RadiationModel};
    // an 800 K wall in still air: radiation about 45 W/(m²·K), natural convection about 11
    let f = radiating(None, 800.0, 0.0, None);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.radiation.needed").expect("radiation needed");
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Warning, "physics/Fluid/energy"));
    assert!(i.message.contains("80 %"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "radiation.set");
    let on: Radiation = serde_json::from_value(fix.params["radiation"].clone()).unwrap();
    assert_eq!(on.model, RadiationModel::DiscreteOrdinates);
    assert!(rule(&i.rule).is_some());
    // a few kelvin in fast flow: convection outweighs it; and a liquid, the lattice Boltzmann
    // method or the density-based solver are not asked
    assert!(!rules(&radiating(None, 293.15, 30.0, None)).iter().any(|r| r.starts_with("bp.radiation")));
    let mut water = radiating(None, 800.0, 0.0, None);
    water.radiation.as_mut().unwrap().gas = false;
    assert!(!rules(&water).iter().any(|r| r.starts_with("bp.radiation")));
    let mut lbm = radiating(None, 800.0, 0.0, None);
    lbm.solver = SolverKind::Lbm;
    assert!(!rules(&lbm).iter().any(|r| r.starts_with("bp.radiation")));
    let mut density_based = radiating(None, 800.0, 0.0, None);
    density_based.radiation.as_mut().unwrap().available = false;
    assert!(!rules(&density_based).iter().any(|r| r.starts_with("bp.radiation")));
    // on between shiny walls 10 K apart in a 30 m/s flow: it changes little
    let f = radiating(Some(Radiation::new(RadiationModel::DiscreteOrdinates)), 298.15, 30.0, Some(0.1));
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.radiation.negligible").expect("negligible");
    assert_eq!(i.severity, Severity::Info);
    assert!(i.fix.as_ref().unwrap().params["radiation"].is_null());
    // the same with black walls carries about 6 %: kept
    let f = radiating(Some(Radiation::new(RadiationModel::DiscreteOrdinates)), 298.15, 30.0, Some(1.0));
    assert!(!rules(&f).contains(&"bp.radiation.negligible".to_string()));
}

#[test]
fn radiation_models_are_checked_against_the_gas_and_the_mesh() {
    use fluidcraft_case::radiation::{Radiation, RadiationModel};
    let found = |f: &Facts, id: &str| advise(f).into_iter().find(|i| i.rule == id);
    // P-1 in thin gas: a 2 m domain at κ = 0.05 1/m, τ = 0.1
    let mut f = radiating(Some(Radiation::p1(0.05)), 800.0, 0.0, Some(0.9));
    f.radiation.as_mut().unwrap().beam_length = Some(2.0);
    let i = found(&f, "bp.radiation.p1_optically_thin").expect("P-1 thin");
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("optical thickness is 0.10"), "{}", i.message);
    let dom: Radiation = serde_json::from_value(i.fix.as_ref().unwrap().params["radiation"].clone()).unwrap();
    assert_eq!((dom.model, dom.absorption), (RadiationModel::DiscreteOrdinates, 0.05));
    // without the domain's size a coefficient this low is thin anyway; thick gas is fine
    f.radiation.as_mut().unwrap().beam_length = None;
    assert!(found(&f, "bp.radiation.p1_optically_thin").is_some());
    f.radiation.as_mut().unwrap().radiation = Some(Radiation::p1(5.0));
    assert!(found(&f, "bp.radiation.p1_optically_thin").is_none());
    // S4 in clear gas with a hot wall: the ray effect, fixed with order 6; S8 is left alone
    let mut f = radiating(Some(Radiation::discrete_ordinates(4, 0.0)), 800.0, 0.0, Some(0.9));
    let i = found(&f, "bp.radiation.ray_effect").expect("ray effect");
    assert_eq!(i.fix.as_ref().unwrap().params["radiation"]["order"], 6);
    f.radiation.as_mut().unwrap().radiation = Some(Radiation::discrete_ordinates(8, 0.0));
    assert!(found(&f, "bp.radiation.ray_effect").is_none());
    // coarse cells: false scattering
    assert!(found(&f, "bp.radiation.false_scattering").is_none());
    f.radiation.as_mut().unwrap().cells_across = Some(12.0);
    assert!(found(&f, "bp.radiation.false_scattering").unwrap().message.contains("12 cells"));
    // a hot wall without an emissivity radiates as a black one
    assert!(found(&f, "bp.radiation.emissivity_missing").is_none());
    let f = radiating(Some(Radiation::discrete_ordinates(8, 0.0)), 800.0, 0.0, None);
    let i = found(&f, "bp.radiation.emissivity_missing").expect("emissivity missing");
    assert_eq!(i.node.0, "regions/Tunnel/Hot wall");
    assert!(i.message.contains("800 K"), "{}", i.message);
    for id in ["bp.radiation.p1_optically_thin", "bp.radiation.ray_effect", "bp.radiation.false_scattering", "bp.radiation.emissivity_missing"] {
        assert!(rule(id).is_some(), "{id}");
    }
}

#[test]
fn periodic_pairs_need_a_drive_a_joining_solver_and_a_closing_angle() {
    use fluidcraft_case::periodic::{FlowDrive, PeriodicPair, PeriodicTransform};
    let channel = PeriodicPair::translation("Channel", &["domain/x-"], &["domain/x+"]);
    let joins = |pairs: Vec<PeriodicPair>, driven_otherwise: bool, unjoined_by: Option<&str>| Facts {
        solver: if unjoined_by == Some("lattice Boltzmann method") { SolverKind::Lbm } else { SolverKind::Fv },
        joins: Some(JoinFacts { region: "Duct".into(), pairs, interfaces: vec![], driven_otherwise, unjoined_by: unjoined_by.map(String::from), speed: 2.0 }),
        ..Default::default()
    };
    // a closed periodic channel with nothing to move the fluid: the fix holds the start speed
    let all = advise(&joins(vec![channel.clone()], false, None));
    assert_eq!(all.len(), 1, "{all:?}");
    let i = &all[0];
    assert_eq!((i.rule.as_str(), i.severity, i.node.0.as_str()), ("bp.boundaries.periodic_flow_without_drive", Severity::Warning, "regions/Duct/periodic/Channel"));
    let fix = i.fix.as_ref().unwrap();
    assert_eq!((fix.command.as_str(), fix.label.as_str()), ("periodic.set", "Hold a bulk velocity of 2.00 m/s"));
    let held: PeriodicPair = serde_json::from_value(fix.params["pair"].clone()).unwrap();
    assert_eq!(held.drive, Some(FlowDrive::BulkVelocity { velocity: 2.0 }));
    // a drive, or an inlet, or a fan: nothing to say
    let driven = PeriodicPair { drive: Some(FlowDrive::PressureDrop { per_metre: 3.0 }), ..channel.clone() };
    assert!(advise(&joins(vec![driven], false, None)).is_empty());
    assert!(advise(&joins(vec![channel.clone()], true, None)).is_empty());
    // a solver that does not join them; the lattice Boltzmann method can switch
    let lbm = advise(&joins(vec![channel.clone()], true, Some("lattice Boltzmann method")));
    assert_eq!(lbm[0].rule, "bp.physics.periodic_solver");
    assert_eq!(lbm[0].fix.as_ref().unwrap().command, "solver.set");
    let gas = advise(&joins(vec![channel.clone()], true, Some("density-based solver")));
    assert!(gas[0].message.contains("density-based solver does not join") && gas[0].fix.is_none(), "{gas:?}");
    // a sector of 7 in a ring is 51.43°; 50° does not close
    let sector = |angle: f64| PeriodicPair { transform: PeriodicTransform::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: Some(angle) }, ..channel.clone() };
    assert!(advise(&joins(vec![sector(360.0 / 7.0)], true, None)).is_empty());
    let open = advise(&joins(vec![sector(50.0)], true, None));
    assert_eq!(open.len(), 1, "{open:?}");
    assert!(open[0].rule == "bp.domain.sector_angle" && open[0].message.contains("7.200 times"), "{}", open[0].message);
    for i in all.iter().chain(&lbm).chain(&gas).chain(&open) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

/// A run in time whose every time step ran out of inner iterations gets a warning, with a fix
/// that lets the time step adapt; one step that converged is enough to say nothing.
#[test]
fn time_steps_that_all_run_out_of_inner_iterations_are_flagged() {
    let mut f = fv(Turbulence::KOmegaSst, 100.0);
    f.physics.as_mut().unwrap().time = Time::Transient;
    f.run = Some(RunFacts { finished: true, steps: 10, inner_at_max: Some((10, 10)), ..Default::default() });
    let all = advise(&f);
    let i = all.iter().find(|i| i.rule == "bp.convergence.inner_iterations").expect("flagged");
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!((fix.command.as_str(), &fix.params["field"], &fix.params["value"]), ("value.set", &serde_json::json!("time_stepping"), &serde_json::json!("adaptive")));
    f.run = Some(RunFacts { finished: true, steps: 10, inner_at_max: Some((9, 10)), ..Default::default() });
    assert!(!rules(&f).contains(&"bp.convergence.inner_iterations".to_string()));
    f.run = Some(RunFacts { finished: true, steps: 3, inner_at_max: Some((3, 3)), ..Default::default() });
    assert!(!rules(&f).contains(&"bp.convergence.inner_iterations".to_string()), "too few steps to tell");
}

fn conducting(name: &str, density: f64, k: f64, length: Option<f64>, h: Option<f64>) -> SolidFacts {
    SolidFacts { name: name.into(), thin_wall: false, density, specific_heat: 900.0, conductivity: k, length, h, coupled: true, unwatched: false, across: None, radiating: None }
}

/// An aluminium block of 20 × 20 × 4 mm that gives 20 W to air at 3 m/s and 20 °C is at 405 °C in its run. A black one radiates
/// so much that it would be at 290 °C: 46.3 W/(m²·K) of the air and σ (T⁴ − T₀⁴) make its 17 837 W/m² there. The run knows nothing
/// of that, so the advice says it.
#[test]
fn the_heat_a_hot_part_radiates_is_told() {
    let rule = "bp.cht.radiation_left_out";
    let told = |f: &Facts| advise(f).into_iter().find(|i| i.rule == rule).map(|i| (i.severity, i.message));
    let mut f = fv(Turbulence::KOmegaSst, 3.0);
    f.solids = vec![SolidFacts {
        radiating: Some(RadiatingSolid { gas: 293.15, flux: 17_837.0, open: 1.0, alone: true, report: Some("Highest temperature of Block".into()) }),
        ..conducting("Block", 2700.0, 237.0, Some(1.43e-3), Some(48.0))
    }];
    // before the run: by the air's 48 W/(m²·K) along a plate
    let (severity, says) = told(&f).expect("before the run");
    assert!(severity == Severity::Warning && says.contains("the flow alone would leave solid \"Block\" at about 665 K") && says.contains("at about 559 K"), "{says}");
    // after it: by what the run found
    let mut run = RunFacts { finished: true, steady: true, ..Default::default() };
    run.settled = vec![Settling {
        report: "Highest temperature of Block".into(),
        mean: 678.4,
        spread: 0.001,
        drift: 0.001,
        scale: None,
        of_largest: None,
        change: Some(385.2),
        over: None,
        rest: None,
    }];
    f.run = Some(run);
    let (severity, says) = told(&f).expect("after the run");
    assert!(severity == Severity::Warning && says.contains("the run has solid \"Block\" at 678 K") && says.contains("at about 564 K"), "{says}");
    let says = in_everyday_units(|| told(&f)).unwrap().1;
    assert!(says.contains("at 405 °C") && says.contains("at about 291 °C"), "{says}");
    // half the surface sees only the rest of the part: it loses less
    f.solids[0].radiating.as_mut().unwrap().open = 0.5;
    assert!(told(&f).unwrap().1.contains("at about 602 K"), "{:?}", told(&f));
    // a fast stream takes the heat before the part gets hot enough to radiate
    f.run.as_mut().unwrap().settled[0].mean = 325.0;
    assert_eq!(told(&f), None);
    // one of several parts: nobody knows how hot it gets before the run
    f.solids[0].radiating.as_mut().unwrap().alone = false;
    f.run = None;
    assert_eq!(told(&f), None);
}

#[test]
fn conducting_solids_get_biot_wall_law_time_and_unit_advice() {
    // an aluminium block (V/A = 10 mm, k = 200) in air with h = 50: Bi = 50 · 0.01 / 200 =
    // 0.0025, so it stays at one temperature and follows the air in ρ c_p L / h = 486 s
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.solids = vec![conducting("Block", 2700.0, 200.0, Some(0.01), Some(50.0))];
    let v = advise(&f);
    let biot = v.iter().find(|i| i.rule == "bp.cht.biot").unwrap();
    assert_eq!(biot.severity, Severity::Info);
    assert_eq!(biot.node.to_string(), "solids/Block");
    assert!(biot.message.contains("about 0.0025") && biot.message.contains("8.1 min"), "{}", biot.message);
    // steady, all y+, no run: nothing else about the solid
    assert!(v.iter().filter(|i| i.rule.starts_with("bp.cht.")).count() == 1, "{v:?}");
    // a poor conductor (k = 0.2, PVC-like) has Bi = 2.5: no lumped hint
    f.solids[0].conductivity = 0.2;
    assert!(!rules(&f).contains(&"bp.cht.biot".to_string()));
    // a solid that does not touch the fluid, or a thin wall, gets no Biot hint either
    f.solids[0].conductivity = 200.0;
    f.solids[0].coupled = false;
    assert!(!rules(&f).contains(&"bp.cht.biot".to_string()));
    f.solids[0].coupled = true;
    f.solids[0].thin_wall = true;
    assert!(!rules(&f).contains(&"bp.cht.biot".to_string()));
    f.solids[0].thin_wall = false;

    // wall functions at a fluid–solid interface: warned, with the all-y+ fix
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::WallFunctions;
    let v = advise(&f);
    let i = v.iter().find(|i| i.rule == "bp.cht.interface_wall_law").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "physics.set");
    assert_eq!(fix.params["wall_treatment"], WallTreatment::AllYPlus.id());
    // all y+ with the first cells at y+ 30 after a run: a hint to make them thinner
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::AllYPlus;
    f.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: YPlus::of(&[30.0; 10], (1.0, 300.0)), ..Default::default() });
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.cht.interface_wall_law").unwrap();
    assert_eq!(i.severity, Severity::Info);
    // a laminar flow resolves the wall: nothing
    let mut lam = f.clone();
    lam.physics.as_mut().unwrap().turbulence = Turbulence::Laminar;
    assert!(!rules(&lam).contains(&"bp.cht.interface_wall_law".to_string()));
    f.run = None;

    // a transient run of 20 flow-throughs (2 s) against the block's 486 s: run steady
    f.physics.as_mut().unwrap().time = Time::Transient;
    f.time = TimeFacts { flow_throughs: Some(20.0), ..Default::default() };
    let v = advise(&f);
    let i = v.iter().find(|i| i.rule == "bp.cht.time_scales").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().params["time"], "steady");
    // a run that long is fine
    f.time.flow_throughs = Some(20000.0);
    assert!(!rules(&f).contains(&"bp.cht.time_scales".to_string()));

    // a solid that makes heat and whose temperature nothing reports: a report of it, one click away
    assert!(!rules(&f).contains(&"bp.cht.temperature_report".to_string()));
    f.solids[0].unwatched = true;
    let v = advise(&f);
    let i = v.iter().find(|i| i.rule == "bp.cht.temperature_report").unwrap();
    assert_eq!((i.severity, i.node.to_string().as_str()), (Severity::Info, "solids/Block"));
    let fix = i.fix.as_ref().unwrap();
    assert_eq!((fix.command.as_str(), &fix.params["report"]["parts"]), ("report.add", &serde_json::json!(["Block"])));
    f.solids[0].unwatched = false;

    // a density in g/cm³ is flagged, and so is a conductivity in W/(mm·K)
    let mut g = fv(Turbulence::KOmegaSst, 10.0);
    g.solids = vec![conducting("Steel", 7.9, 0.05, None, None), conducting("Glass", 2500.0, 1.4, None, None)];
    let odd: Vec<Issue> = advise(&g).into_iter().filter(|i| i.rule == "bp.cht.material_values").collect();
    assert_eq!(odd.len(), 1, "{odd:?}");
    assert_eq!(odd[0].node.to_string(), "solids/Steel");
    assert!(odd[0].message.contains("density 7.90 kg/m³") && !odd[0].message.contains("conductivity"), "{}", odd[0].message);

    // two parts that touch with nothing said of the joint: one piece, which the fix can say
    g.touching = vec![["Steel".into(), "Glass".into()]];
    let i = advise(&g).into_iter().find(|i| i.rule == "bp.cht.perfect_contact").unwrap();
    assert_eq!((i.severity, i.node.to_string().as_str()), (Severity::Info, "solids/Steel"));
    assert!(i.message.contains("solids \"Steel\" and \"Glass\" have no contact"), "{}", i.message);
    let fix = i.fix.unwrap();
    assert_eq!((fix.command.as_str(), &fix.params), ("solid.contact", &serde_json::json!({"solids": ["Steel", "Glass"], "contact": {"type": "perfect"}})));
    // several pairs are named together, with no fix for just one of them
    g.touching.extend([["A", "B"], ["B", "C"], ["C", "D"], ["D", "E"]].map(|p| p.map(String::from)));
    let i = advise(&g).into_iter().find(|i| i.rule == "bp.cht.perfect_contact").unwrap();
    assert!(i.fix.is_none() && i.message.contains("\"B\" and \"C\" (and 2 more pairs)"), "{}", i.message);

    // none of it on the lattice Boltzmann method, which has no solids
    f.solver = SolverKind::Lbm;
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.cht.")));
}

#[test]
fn fsi_run_record_shows_the_morphing_limit_and_unconverged_steps() {
    let raised = |f: &Facts, id: &str| advise(f).into_iter().find(|i| i.rule == id);
    let mut f = flag_fsi(false, 1000.0, 1000.0, 1e-3);
    f.fsi.as_mut().unwrap().record = Some(FsiRecord { steps: 100, unconverged: 0, min_volume_ratio: 0.8, max_displacement: 0.01 });
    assert!(raised(&f, "bp.fsi.morphing_limit").is_none() && raised(&f, "bp.fsi.coupling_unconverged").is_none());
    f.fsi.as_mut().unwrap().record = Some(FsiRecord { steps: 100, unconverged: 7, min_volume_ratio: 0.2, max_displacement: 0.05 });
    assert!(raised(&f, "bp.fsi.morphing_limit").unwrap().message.contains("20 %"));
    let i = raised(&f, "bp.fsi.coupling_unconverged").unwrap();
    // IQN-ILS already: allow more iterations
    assert_eq!(i.fix.unwrap().params["fsi"]["max_iterations"], 40);
    f.fsi.as_mut().unwrap().record = None;
    f.fsi.as_mut().unwrap().folded = true;
    assert!(raised(&f, "bp.fsi.morphing_limit").unwrap().message.contains("folded"));
}

fn particles(model: fluidcraft_case::particles::ParticleModel, phi: f64, parcels: u32, tau: f64, re: f64, dt: Option<f64>) -> Facts {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.particles = Some(ParticleFacts {
        physics: "Fluid".into(),
        model,
        turbulent: true,
        injectors: vec![InjectorFacts { name: "Spray".into(), parcels, relaxation_time: tau, reynolds: re }],
        volume_fraction: Some(phi),
        time_step: dt,
    });
    f
}

fn gases(density: fluidcraft_case::species::DensityModel, g: Option<f64>, source: f64) -> Facts {
    let mut f = fv(Turbulence::KOmegaSst, 1.0);
    f.physics.as_mut().unwrap().time = Time::Transient;
    f.species = Some(SpeciesFacts {
        physics: "Fluid".into(),
        density,
        g,
        mixture: Some(fluidcraft_case::species::Species::in_air(&["co2"])),
        source_densities: vec![("CO2".into(), source)],
        turbulent: true,
        transient: true,
        releases: vec![],
    });
    f
}

#[test]
fn particle_loading_coupling_parcels_and_drag() {
    use fluidcraft_case::particles::{Coupling, DragLaw, ParticleModel};
    // a light dust load with enough parcels: nothing to say
    let ok = particles(ParticleModel::default(), 1e-8, 5000, 1e-3, 0.5, None);
    assert!(!rules(&ok).iter().any(|r| r.starts_with("bp.particles.")), "{:?}", rules(&ok));
    // Elghobashi (1994): two-way coupling from 1e-6, collisions from 1e-3
    let loaded = advise(&particles(ParticleModel::default(), 1e-4, 5000, 1e-3, 0.5, None));
    let i = loaded.iter().find(|i| i.rule == "bp.particles.volume_fraction").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "particles.set");
    assert_eq!(fix.params["particles"]["coupling"], "two_way");
    let two_way = ParticleModel { coupling: Coupling::TwoWay, ..Default::default() };
    assert!(!rules(&particles(two_way.clone(), 1e-4, 5000, 1e-3, 0.5, None)).contains(&"bp.particles.volume_fraction".to_string()));
    assert!(rules(&particles(two_way.clone(), 1e-2, 5000, 1e-3, 0.5, None)).contains(&"bp.particles.volume_fraction".to_string()));
    // two-way coupling with a step longer than the relaxation time
    assert!(rules(&particles(two_way.clone(), 1e-4, 5000, 1e-3, 0.5, Some(1e-2))).contains(&"bp.particles.time_step".to_string()));
    assert!(!rules(&particles(two_way, 1e-4, 5000, 1e-3, 0.5, Some(1e-4))).contains(&"bp.particles.time_step".to_string()));
    // few parcels with the random walk
    let few = advise(&particles(ParticleModel::default(), 1e-8, 200, 1e-3, 0.5, None));
    let i = few.iter().find(|i| i.rule == "bp.particles.few_parcels").unwrap();
    assert_eq!(i.node.0, "injectors/Spray");
    assert!(i.message.contains("±4 %"), "{}", i.message);
    // Stokes drag at Re 20
    let stokes = ParticleModel { drag: DragLaw::Stokes, ..Default::default() };
    let s = advise(&particles(stokes, 1e-8, 5000, 1e-3, 20.0, None));
    let i = s.iter().find(|i| i.rule == "bp.particles.stokes_drag").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["particles"]["drag"], "schiller_naumann");
}

/// A transient finite-volume run with far-field noise: time step `dt`, a sample every `every`
/// steps, 0.4 s of record in 8 blocks.
fn noisy(dt: f64, every: u32, max_frequency: Option<f64>) -> Facts {
    Facts {
        solver: SolverKind::Fv,
        acoustics: Some(AcousticFacts {
            physics: "Air".into(),
            transient: true,
            dt: Some(dt),
            sample_every: every,
            max_frequency,
            c0: 340.0,
            curle: false,
            body: Some(0.1),
            run_time: Some(0.5),
            start: 0.1,
            skip: 0.0,
            blocks: 8,
            cells: vec![],
        }),
        ..Default::default()
    }
}

fn acoustic_rules(f: &Facts) -> Vec<String> {
    rules(f).into_iter().filter(|r| r.starts_with("bp.acoustics")).collect()
}

#[test]
fn far_field_noise_follows_its_highest_frequency() {
    // 1e-5 s steps (5 kHz at 20 a period), every 5th recorded (2.5 kHz at 8 samples a period),
    // lines 11 Hz apart: nothing to say at 2 kHz
    assert!(acoustic_rules(&noisy(1e-5, 5, Some(2000.0))).is_empty(), "{:?}", acoustic_rules(&noisy(1e-5, 5, Some(2000.0))));
    // a steady run records nothing; the fix makes it transient
    let mut f = noisy(1e-5, 5, Some(2000.0));
    f.acoustics.as_mut().unwrap().transient = false;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.acoustics.transient").unwrap();
    assert_eq!((i.severity, i.fix.unwrap().command.as_str()), (Severity::Warning, "physics.set"));
    f.solver = SolverKind::Lbm;
    assert_eq!(acoustic_rules(&f), ["bp.acoustics.solver"]);
    // a coarse time step and a sparse record, each with its fix
    let coarse = advise(&noisy(1e-4, 4, Some(2000.0)));
    for id in ["bp.acoustics.time_step", "bp.acoustics.sampling"] {
        let i = coarse.iter().find(|i| i.rule == id).unwrap_or_else(|| panic!("no {id}"));
        assert_eq!(i.fix.as_ref().unwrap().command, "value.set");
    }
    // without a highest frequency of interest only a tip
    assert_eq!(acoustic_rules(&noisy(1e-4, 4, None)), ["bp.acoustics.max_frequency"]);
    // 0.05 s of record in 8 blocks: lines 90 Hz apart, too coarse below 100 Hz
    let mut f = noisy(1e-5, 5, Some(100.0));
    f.acoustics.as_mut().unwrap().run_time = Some(0.15);
    assert_eq!(acoustic_rules(&f), ["bp.acoustics.record_length"]);
    // two blocks: a tip on the random error
    let mut f = noisy(1e-5, 5, Some(2000.0));
    f.acoustics.as_mut().unwrap().blocks = 2;
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.acoustics.record_length").unwrap();
    assert_eq!(i.severity, Severity::Info);
    // 2 cm cells at a permeable surface carry 850 Hz: too coarse for 2 kHz; walls are not checked
    let mut f = noisy(1e-5, 5, Some(2000.0));
    f.acoustics.as_mut().unwrap().cells = vec![("Box".into(), true, 0.02, 0.01), ("Walls".into(), false, 0.5, 0.5)];
    let cells: Vec<Issue> = advise(&f).into_iter().filter(|i| i.rule == "bp.acoustics.cells_per_wavelength").collect();
    assert_eq!(cells.len(), 1);
    assert_eq!(cells[0].node, NodePath::new(&["acoustics", "sources", "Box"]));
    // Curle: a 0.1 m body is not compact at 2 kHz (k L = 3.7), it is at 200 Hz (0.37)
    let mut f = noisy(1e-5, 5, Some(2000.0));
    f.acoustics.as_mut().unwrap().curle = true;
    assert_eq!(acoustic_rules(&f), ["bp.acoustics.compactness"]);
    f.acoustics.as_mut().unwrap().max_frequency = Some(200.0);
    assert!(acoustic_rules(&f).is_empty());
}

#[test]
fn multiphase_rules_follow_the_cells_across_a_layer_and_the_densities() {
    let has = |f: &Facts, id: &str| rules(f).iter().any(|r| r == id);
    // 0.3 m of oil on 5 cm cells: six cells, enough; oil on water differ by 15 %: the slow
    // interface is advice; water against air (829) is no large density ratio
    let f = layered(0.3, Some(0.05));
    assert!(!has(&f, "bp.multiphase.interface_resolution") && !has(&f, "bp.multiphase.density_ratio"));
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.multiphase.reduced_gravity").unwrap();
    assert_eq!(i.severity, Severity::Info);
    assert_eq!(i.node.to_string(), "physics/Fluid/multiphase");
    // g' = 9.80665 · 148.2 / 998.2 = 1.456 m/s², √(g/g') = 2.60
    assert!(i.message.contains("1.46 m/s²") && i.message.contains("2.60 times"), "{}", i.message);
    // 10 cm on 5 cm cells: two cells, a warning; with the cells not known yet, how fine to make them
    let i = advise(&layered(0.1, Some(0.05))).into_iter().find(|i| i.rule == "bp.multiphase.interface_resolution").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    let i = advise(&layered(0.1, None)).into_iter().find(|i| i.rule == "bp.multiphase.interface_resolution").unwrap();
    assert!(i.severity == Severity::Info && i.message.contains("0.02 m or finer"), "{}", i.message);
    // mercury under water under air: 11 241 times as dense as the air
    let mut heavy = layered(0.3, Some(0.05));
    heavy.multiphase.as_mut().unwrap().fluids = vec![("Mercury".into(), 13534.0), ("Water".into(), 998.2), ("Air".into(), 1.204)];
    assert!(has(&heavy, "bp.multiphase.density_ratio"));
    assert!(!has(&heavy, "bp.multiphase.reduced_gravity"));
    // nothing on the lattice Boltzmann solver, and every finding is in the catalog
    let mut lbm = layered(0.1, Some(0.05));
    lbm.solver = SolverKind::Lbm;
    assert!(!rules(&lbm).iter().any(|r| r.starts_with("bp.multiphase.")));
    for i in advise(&heavy).into_iter().chain(advise(&layered(0.1, Some(0.05)))) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

fn species_rules(f: &Facts) -> Vec<String> {
    rules(f).into_iter().filter(|r| r.starts_with("bp.species.")).collect()
}

#[test]
fn species_rules_speak_where_the_gases_need_them() {
    use fluidcraft_case::species::DensityModel;
    // helium (a seventh of air's density) with Boussinesq density: far beyond 10 %
    let f = gases(DensityModel::Boussinesq, Some(9.81), 0.14);
    let r = advise(&f);
    let i = r.iter().find(|i| i.rule == "bp.species.boussinesq_limit").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().command, "density.set");
    assert_eq!(i.fix.as_ref().unwrap().params["density"]["type"], "ideal_gas");
    // 5 % heavier with Boussinesq is fine, and with variable density nothing is said
    assert!(species_rules(&gases(DensityModel::Boussinesq, Some(9.81), 1.05)).is_empty());
    assert!(species_rules(&gases(DensityModel::ideal_gas(), Some(9.81), 0.14)).is_empty());
    // constant density: the gas has no weight; a warning beyond 10 %, a hint to Boussinesq below
    let heavy = advise(&gases(DensityModel::Constant, Some(9.81), 1.52));
    let i = heavy.iter().find(|i| i.rule == "bp.species.buoyancy_off").unwrap();
    assert_eq!((i.severity, i.fix.as_ref().unwrap().params["density"]["type"].as_str()), (Severity::Warning, Some("ideal_gas")));
    let slight = advise(&gases(DensityModel::Constant, Some(9.81), 1.05));
    let i = slight.iter().find(|i| i.rule == "bp.species.buoyancy_off").unwrap();
    assert_eq!((i.severity, i.fix.as_ref().unwrap().params["density"]["type"].as_str()), (Severity::Info, Some("boussinesq")));
    // a density model without gravity
    let r = advise(&gases(DensityModel::ideal_gas(), None, 0.14));
    let i = r.iter().find(|i| i.rule == "bp.species.gravity_off").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().command, "physics.set");
    // a heavy gas with variable density: refine near the ground
    assert_eq!(species_rules(&gases(DensityModel::ideal_gas(), Some(9.81), 1.52)), ["bp.species.heavy_gas_ground"]);
    // the turbulent Schmidt number outside 0.2 to 1.3, with a fix back to 0.7
    let mut f = gases(DensityModel::ideal_gas(), Some(9.81), 0.9);
    f.species.as_mut().unwrap().mixture.as_mut().unwrap().turbulent_schmidt = 2.0;
    let r = advise(&f);
    let i = r.iter().find(|i| i.rule == "bp.species.schmidt").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["species"]["turbulent_schmidt"], 0.7);
    f.species.as_mut().unwrap().turbulent = false;
    assert!(species_rules(&f).is_empty(), "a laminar run has no turbulent diffusion");
    // a release zone 0.2 m across in 0.1 m cells, and a puff in a steady run
    let mut f = gases(DensityModel::ideal_gas(), Some(9.81), 1.0);
    f.species.as_mut().unwrap().releases = vec![ReleaseFacts { name: "Leak".into(), size: 0.2, duration: Some(5.0), cell: Some(0.1) }];
    assert_eq!(species_rules(&f), ["bp.species.release_resolution"]);
    f.species.as_mut().unwrap().transient = false;
    let r = advise(&f);
    let i = r.iter().find(|i| i.rule == "bp.species.puff_steady").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["time"], "transient");
    f.species.as_mut().unwrap().releases[0].cell = Some(0.04);
    assert_eq!(species_rules(&f), ["bp.species.puff_steady"]);
    // the lattice Boltzmann method always runs in time, and lets a gas be as quick as it is light down to a quarter of the density
    let mut f = gases(DensityModel::ideal_gas(), Some(9.81), 0.6);
    f.solver = SolverKind::Lbm;
    assert_eq!(species_rules(&f), Vec::<String>::new());
    let mut f = gases(DensityModel::ideal_gas(), Some(9.81), 0.14);
    f.solver = SolverKind::Lbm;
    f.species.as_mut().unwrap().transient = false;
    f.species.as_mut().unwrap().releases = vec![ReleaseFacts { name: "Leak".into(), size: 0.2, duration: Some(5.0), cell: Some(0.1) }];
    assert_eq!(species_rules(&f), ["bp.species.lattice_inertia", "bp.species.release_resolution"]);
    for f in [f, gases(DensityModel::Boussinesq, Some(9.81), 0.14), gases(DensityModel::Constant, None, 3.0)] {
        for i in advise(&f) {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
    }
}

/// A room heated by a warm wall, with ventilation and (when `comfort`) comfort results.
fn room(comfort: bool, buoyancy: bool, gravity: bool) -> Facts {
    use fluidcraft_case::ventilation::{Comfort, Ventilation};
    let mut f = heated(buoyancy, 296.15, 0.0);
    f.ventilation = Some(VentilationFacts {
        physics: "Fluid".into(),
        settings: Ventilation { comfort: comfort.then(Comfort::default), ..Ventilation::default() },
        energy: true,
        buoyancy,
        gravity,
        start_temperature: Some(293.15),
        heated_walls: vec![("Room".into(), "Window".into())],
        transient: false,
        age_at_end: None,
    });
    f
}

/// Water under air in a tank, with a part `length` m small and cells of `cell` m at the free
/// surface; surface tension `on` (σ of water against air).
fn capillary(on: bool, length: Option<f64>, speed: f64, cell: Option<f64>, dt: Option<f64>) -> Facts {
    let mut f = fv(Turbulence::Laminar, 1.0);
    let p = f.physics.as_mut().unwrap();
    (p.time, p.free_surface) = (Time::Transient, true);
    f.surface_tension = Some(SurfaceTensionFacts {
        physics: "Fluid".into(),
        on,
        sigma: 0.0728,
        rho_liquid: 998.2,
        rho_gas: 1.204,
        mu_liquid: 1.002e-3,
        g: Some(9.80665),
        speed,
        length,
        cell,
        dt,
    });
    f
}

fn ventilation_rules(f: &Facts) -> Vec<String> {
    rules(f).into_iter().filter(|r| r.starts_with("bp.ventilation.") || r.starts_with("bp.comfort.")).collect()
}

#[test]
fn ventilation_rules_speak_where_rooms_need_them() {
    use fluidcraft_case::ventilation::{Comfort, OccupiedZone};
    // a room with buoyancy, judged in its occupied zone: nothing to say
    let mut quiet = room(true, true, true);
    quiet.ventilation.as_mut().unwrap().settings.occupied_zone = OccupiedZone::room();
    assert!(ventilation_rules(&quiet).is_empty(), "{:?}", ventilation_rules(&quiet));
    // buoyancy off: switch it on; gravity off: switch gravity on
    let r = advise(&room(true, false, true));
    let i = r.iter().find(|i| i.rule == "bp.ventilation.buoyancy").unwrap();
    assert_eq!((i.severity, i.fix.as_ref().unwrap().command.as_str()), (Severity::Warning, "energy.set"));
    assert_eq!(i.fix.as_ref().unwrap().params["energy"]["buoyancy"], true);
    let r = advise(&room(false, true, false));
    let i = r.iter().find(|i| i.rule == "bp.ventilation.buoyancy").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().command, "physics.set");
    // where the heat rules already ask for buoyancy (a forced flow at Ri ≈ 1), they speak alone
    let mut forced = room(false, false, true);
    forced.heat.as_mut().unwrap().speed = 0.5;
    let r = rules(&forced);
    assert!(r.contains(&"bp.heat.buoyancy_off".to_string()) && !r.contains(&"bp.ventilation.buoyancy".to_string()), "{r:?}");
    // the whole region as occupied zone: offer the room's
    let r = advise(&room(true, true, true));
    let i = r.iter().find(|i| i.rule == "bp.ventilation.occupied_zone").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["zone"]["type"], "room");
    assert_eq!(i.fix.as_ref().unwrap().params["zone"]["height"], 1.8);
    // occupants beyond ISO 7730's ranges, and a room that starts at 35 °C
    let mut hot = quiet.clone();
    let v = hot.ventilation.as_mut().unwrap();
    v.settings.comfort = Some(Comfort { metabolic_rate: 5.0, ..Comfort::default() });
    v.start_temperature = Some(308.15);
    let r = advise(&hot);
    let found: Vec<_> = r.iter().filter(|i| i.rule == "bp.comfort.validity").map(|i| i.severity).collect();
    assert_eq!(found, [Severity::Warning, Severity::Info]);
    // all y+ on a coarse wall mesh at the warm wall: resolve it
    let mut coarse = quiet.clone();
    coarse.run = Some(RunFacts { finished: true, steady: true, wall_y_plus: Some(YPlus { min: 8.0, median: 20.0, max: 40.0, above: 0.0, below: 0.0 }), ..Default::default() });
    let r = advise(&coarse);
    let i = r.iter().find(|i| i.rule == "bp.ventilation.heated_walls").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().params["wall_treatment"], "low_y_plus");
    assert_eq!(i.node, NodePath::new(&["regions", "Room", "Window"]));
    coarse.physics.as_mut().unwrap().wall_treatment = WallTreatment::LowYPlus;
    assert!(!rules(&coarse).contains(&"bp.ventilation.heated_walls".to_string()));
    // a transient run whose mean age is still above a third of the time run
    let mut young = quiet.clone();
    let v = young.ventilation.as_mut().unwrap();
    v.transient = true;
    v.age_at_end = Some((100.0, 50.0));
    assert_eq!(ventilation_rules(&young), ["bp.ventilation.age_developing"]);
    young.ventilation.as_mut().unwrap().age_at_end = Some((1000.0, 50.0));
    assert!(ventilation_rules(&young).is_empty());
    // the lattice Boltzmann method computes none of it
    let mut lbm = room(true, false, true);
    lbm.solver = SolverKind::Lbm;
    assert_eq!(ventilation_rules(&lbm), ["bp.ventilation.ignored_by_lbm"]);
    for f in [room(true, false, false), hot, coarse, young] {
        for i in advise(&f) {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
    }
}

#[test]
fn surface_tension_is_asked_for_where_it_shapes_the_flow_and_off_where_it_does_not() {
    let has = |f: &Facts, id: &str| rules(f).iter().any(|r| r == id);
    // a 2 mm drop falling at 0.2 m/s: We = 998.2 · 0.04 · 0.002 / 0.0728 = 1.10, Bo = 0.54
    let f = capillary(false, Some(0.002), 0.2, None, None);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.surface_tension.needed").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("Weber number is 1.1") && i.message.contains("Bond number is 0.54"), "{}", i.message);
    let fix = i.fix.unwrap();
    assert_eq!((fix.command.as_str(), &fix.params["physics"]), ("surface_tension.set", &serde_json::json!("Fluid")));
    // a 2 m hull at 1 m/s: We 2.7e4, Bo 5.4e5; with it on, it is said to be negligible, with
    // a fix to switch it off, and nothing else about it
    assert!(!has(&capillary(false, Some(2.0), 1.0, None, None), "bp.surface_tension.needed"));
    let f = capillary(true, Some(2.0), 1.0, Some(0.05), Some(1e-2));
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.surface_tension.negligible").unwrap();
    assert_eq!(i.severity, Severity::Info);
    assert!(i.fix.unwrap().params["surface_tension"].is_null());
    assert!(!has(&f, "bp.surface_tension.cells") && !has(&f, "bp.surface_tension.time_step"));
    // between the two (a 1 cm part: Bo 13.4): neither
    let f = capillary(false, Some(0.01), 0.0, None, None);
    assert!(!has(&f, "bp.surface_tension.needed") && !has(&f, "bp.surface_tension.negligible"));
    // no part: no numbers to judge by
    assert!(!rules(&capillary(false, None, 1.0, None, None)).iter().any(|r| r.starts_with("bp.surface_tension.")));
}

#[test]
fn surface_tension_wants_cells_across_its_radius_and_a_time_step_below_the_capillary_limit() {
    let has = |f: &Facts, id: &str| rules(f).iter().any(|r| r == id);
    // a meniscus (no part): the capillary length is 2.73 mm; 0.5 mm cells give 5.5 across it
    let f = capillary(true, None, 0.0, Some(5e-4), None);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.surface_tension.cells").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("5.5 across the capillary length"), "{}", i.message);
    assert!(i.hint.unwrap().contains("2.73e-4 m or finer"));
    // 0.2 mm cells: 13.7 across it, enough
    assert!(!has(&capillary(true, None, 0.0, Some(2e-4), None), "bp.surface_tension.cells"));
    // a 2 mm drop: its radius, 1 mm, is the smaller
    let f = capillary(true, Some(0.002), 0.2, Some(2e-4), None);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.surface_tension.cells").unwrap();
    assert!(i.message.contains("5.0 across half the part's smallest size"), "{}", i.message);
    // the capillary limit of 0.2 mm cells: √(499.7 · 8e-12 / (2π · 0.0728)) = 9.35e-5 s
    let f = capillary(true, None, 0.0, Some(2e-4), Some(1e-4));
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.surface_tension.time_step").unwrap();
    assert!(i.message.contains("9.35e-5 s"), "{}", i.message);
    assert_eq!(i.fix.unwrap().command, "value.reset");
    assert!(!has(&capillary(true, None, 0.0, Some(2e-4), Some(5e-5)), "bp.surface_tension.time_step"));
    // σ not known: the set-up check asks for it, the advisor says nothing
    let mut f = capillary(true, None, 0.0, Some(5e-4), Some(1.0));
    f.surface_tension.as_mut().unwrap().sigma = 0.0;
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.surface_tension.")));
    // nothing on the lattice Boltzmann solver; every finding is in the catalog
    let mut lbm = capillary(true, None, 0.0, Some(5e-4), Some(1.0));
    lbm.solver = SolverKind::Lbm;
    assert!(!rules(&lbm).iter().any(|r| r.starts_with("bp.surface_tension.")));
    for i in advise(&capillary(true, None, 0.0, Some(5e-4), Some(1.0))) {
        assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
    }
}

fn trees() -> VegetationFacts {
    VegetationFacts {
        region: "Street".into(),
        zone: "Lime".into(),
        physics: "Fluid".into(),
        turbulence: Turbulence::KOmegaSst,
        density: 1.0,
        leaf_area_index: 4.0,
        drag: 0.2,
        makes_turbulence: true,
        cooling: 0.0,
        height: 6.0,
        across: 6.0,
        cell: Some(0.75),
        room: None,
        zone_json: serde_json::json!({"name": "Lime", "shape": {"type": "sphere", "centre": [0, 0, 6], "radius": 3}, "model": {"type": "vegetation"}}),
        ignored_by: None,
    }
}

#[test]
fn vegetation_rules_speak_where_they_should() {
    let found = |p: VegetationFacts| {
        let mut f = fv(p.turbulence, 5.0);
        f.vegetation = vec![p];
        advise(&f).into_iter().filter(|i| i.rule.starts_with("bp.vegetation.")).collect::<Vec<_>>()
    };
    let one = |p: VegetationFacts, r: &str| {
        let mut v = found(p);
        assert_eq!(v.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), [r]);
        let i = v.remove(0);
        assert_eq!(i.node.to_string(), "regions/Street/zones/Lime");
        i
    };
    let zone = |i: &Issue| serde_json::from_value::<fluidcraft_case::zones::PhysicsZone>(i.fix.as_ref().unwrap().params["zone"].clone()).unwrap();
    let model = |i: &Issue| match zone(i).model {
        fluidcraft_case::zones::ZoneModel::Vegetation(v) => v,
        m => panic!("{m:?}"),
    };
    // eight cells across, a street tree's leaves, k-ω SST: nothing to say
    assert!(found(trees()).is_empty(), "{:?}", found(trees()));
    // three cells across: advice with a refinement of the zone; a row thinner than two cells: a warning
    let i = one(VegetationFacts { cell: Some(2.0), ..trees() }, "bp.vegetation.cells_across");
    assert!(i.severity == Severity::Info && zone(&i).refine == fluidcraft_case::setup::ZoneRefine::Size(1.5), "{i:?}");
    assert_eq!(one(VegetationFacts { across: 0.8, ..trees() }, "bp.vegetation.cells_across").severity, Severity::Warning);
    assert!(found(VegetationFacts { cell: None, ..trees() }).is_empty());
    // models without the terms, with a fix to one that has them; not where only the drag is asked for
    for t in [Turbulence::SpalartAllmaras, Turbulence::SsgLrrRsm, Turbulence::EllipticBlendingKEpsilon, Turbulence::Laminar] {
        let i = one(VegetationFacts { turbulence: t, ..trees() }, "bp.vegetation.turbulence");
        assert_eq!(i.fix.unwrap().params["turbulence"], "k_omega_sst");
        assert!(found(VegetationFacts { turbulence: t, makes_turbulence: false, ..trees() }).is_empty());
    }
    // a large-eddy simulation makes the eddies itself
    for t in [Turbulence::Les, Turbulence::Des, Turbulence::KOmegaSstSas, Turbulence::KOmega, Turbulence::RealizableKEpsilon] {
        assert!(found(VegetationFacts { turbulence: t, ..trees() }).is_empty(), "{t:?}");
    }
    // a street tree's density in a crown 20 m high: 20 m² of leaves per m² of ground
    let i = one(VegetationFacts { height: 20.0, across: 20.0, leaf_area_index: 20.0, ..trees() }, "bp.vegetation.leaf_area");
    assert_eq!(model(&i).leaf_area_density, Some(0.25));
    // a box hedge is dense and low
    assert!(found(VegetationFacts { height: 2.0, across: 2.0, cell: Some(0.2), density: 8.0, leaf_area_index: 16.0, ..trees() }).is_empty());
    // C_d with the ½, and more cooling than the sun gives
    assert_eq!(model(&one(VegetationFacts { drag: 0.5, ..trees() }, "bp.vegetation.drag")).drag, Some(0.25));
    assert!(one(VegetationFacts { cooling: 2500.0, ..trees() }, "bp.vegetation.cooling").fix.is_none());
    // a solver that leaves them out: that alone is said
    let i = one(VegetationFacts { ignored_by: Some("the density-based solver".into()), cooling: 2500.0, drag: 0.5, ..trees() }, "bp.vegetation.solver");
    assert!(i.severity == Severity::Warning && i.fix.unwrap().params["method"]["method"] == "fv_rans");
    // the lattice Boltzmann solver makes the plants' eddies itself; its cells follow from the parts
    let lattice = |p: VegetationFacts| {
        let mut f = fv(p.turbulence, 5.0);
        (f.solver, f.vegetation) = (SolverKind::Lbm, vec![p]);
        advise(&f).into_iter().filter(|i| i.rule.starts_with("bp.vegetation.")).collect::<Vec<_>>()
    };
    assert!(lattice(VegetationFacts { turbulence: Turbulence::Laminar, ..trees() }).is_empty());
    assert_eq!(lattice(VegetationFacts { cooling: 2500.0, ..trees() })[0].rule, "bp.vegetation.cooling");
    let v = lattice(VegetationFacts { cell: Some(2.0), drag: 0.5, ..trees() });
    assert_eq!(v.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), ["bp.vegetation.cells_across", "bp.vegetation.drag"]);
    assert!(v[0].fix.is_none() && v[0].hint.as_deref().unwrap().contains("cells across the part"), "{v:?}");
}

/// Wind along +X past plants on the floor of a box that lies 20 m around the part.
#[test]
fn plants_need_room_for_the_wind_to_turn_aside() {
    use fluidcraft_case::setup::Domain;
    let around = [20.0, 60.0, 20.0, 20.0, 0.0, 20.0];
    let zone = |name: &str, size: f64, to: [f64; 6]| VegetationFacts { zone: name.into(), room: Some(crate::RoomFacts { to, size, inlet: 0, floor: 4, around }), ..trees() };
    let found = |p: Vec<VegetationFacts>| {
        let mut f = fv(Turbulence::KOmegaSst, 5.0);
        f.vegetation = p;
        advise(&f).into_iter().filter(|i| i.rule == "bp.vegetation.room").collect::<Vec<_>>()
    };
    let domain = |i: &Issue| {
        let fix = i.fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params["name"]), ("region.set", &serde_json::json!("Street")));
        let d: Domain = serde_json::from_value(fix.params["domain"].clone()).unwrap();
        assert!(!d.automatic && d.unit == fluidcraft_case::setup::DomainUnit::Metres);
        d.sides()
    };
    // room enough: four heights in front, to the sides and above, however near the outlet
    assert!(found(vec![zone("Belt", 8.0, [32.0, 1.0, 32.0, 32.0, 0.0, 32.0])]).is_empty());
    // 6 m from the inlet: a warning, and a fix that puts it and the other sides 40 m away
    let v = found(vec![zone("Belt", 8.0, [6.0, 50.0, 32.0, 32.0, 0.0, 32.0])]);
    assert!(v.len() == 1 && v[0].severity == Severity::Warning && v[0].node.to_string() == "regions/Street", "{v:?}");
    assert!(v[0].message.contains("6 m from the inlet (−X), 0.75 times their size of 8 m"), "{}", v[0].message);
    assert_eq!(domain(&v[0]), [54.0, 60.0, 28.0, 28.0, 0.0, 28.0]);
    // a little short above: said, not warned about, and what has room stays
    let v = found(vec![zone("Belt", 8.0, [41.0, 50.0, 41.0, 41.0, 0.0, 24.0])]);
    assert!(v.len() == 1 && v[0].severity == Severity::Info && v[0].message.contains("24 m from the +Z side"), "{v:?}");
    assert_eq!(domain(&v[0]), [20.0, 60.0, 20.0, 20.0, 0.0, 36.0]);
    // two zones: one finding, about the one with the least room, whose fix is enough for both
    let v = found(vec![zone("Hedge", 2.0, [7.0, 50.0, 2.0, 30.0, 0.0, 30.0]), zone("Belt", 8.0, [6.0, 50.0, 40.0, 40.0, 0.0, 40.0])]);
    assert!(v.len() == 1 && v[0].message.contains("\"Belt\"") && v[0].message.ends_with("1 more zone has too little room"), "{v:?}");
    assert_eq!(domain(&v[0]), [54.0, 60.0, 28.0, 20.0, 0.0, 20.0]);
    // a row right across a slice: the wind still has to get over it, but the sides are its own
    let v = found(vec![zone("Row", 8.0, [6.0, 50.0, 0.0, -1.0, 0.0, 40.0])]);
    assert!(v.len() == 1 && domain(&v[0]) == [54.0, 60.0, 20.0, 20.0, 0.0, 20.0], "{v:?}");
    // a forest that begins at the inlet, and plants across a whole channel: nothing to give room
    assert!(found(vec![zone("Forest", 20.0, [0.0, 0.0, 0.0, 0.0, 0.0, 100.0])]).is_empty());
    assert!(found(vec![zone("Channel", 2.0, [1.0, 1.0, 0.0, 0.0, 0.0, 0.0])]).is_empty());
    // a solver that leaves them out says only that
    assert!(found(vec![VegetationFacts { ignored_by: Some("the density-based solver".into()), ..zone("Belt", 8.0, [6.0, 50.0, 16.0, 16.0, 0.0, 16.0]) }]).is_empty());
}

#[test]
fn zones_through_the_free_surface_are_said() {
    let zone = |kind, bottom: f64, top: f64| SurfaceZoneFacts { region: "Sea".into(), zone: "Z".into(), kind, bottom, top, level: 0.0 };
    let with = |z: SurfaceZoneFacts| {
        let mut f = fv(Turbulence::Laminar, 1.0);
        f.surface_zones = vec![z];
        advise(&f).into_iter().filter(|i| i.rule == "bp.free_surface.zone_crossing").collect::<Vec<_>>()
    };
    // a propeller disk a quarter out of the water: a warning, 75 % of its height pushes
    let v = with(zone(SurfaceZoneKind::Disk, -0.3, 0.1));
    assert_eq!(v.len(), 1);
    assert_eq!(v[0].severity, Severity::Warning);
    assert_eq!(v[0].node.to_string(), "regions/Sea/zones/Z");
    assert!(v[0].message.contains("75 % of its height") && v[0].message.contains("ventilation"), "{}", v[0].message);
    // a fan mostly in the air pushes the air
    let v = with(zone(SurfaceZoneKind::Fan, -0.1, 0.3));
    assert!(v[0].message.contains("only on the air, which fills 75 %"), "{}", v[0].message);
    // a net through the surface: each fluid takes its share, which is advice only
    let v = with(zone(SurfaceZoneKind::Net, -5.0, 1.0));
    assert!(v[0].severity == Severity::Info && v[0].message.starts_with("net \"Z\""), "{}", v[0].message);
    // so do reeds
    let v = with(zone(SurfaceZoneKind::Vegetation, -1.0, 1.0));
    assert!(v[0].severity == Severity::Info && v[0].message.starts_with("the plants of zone \"Z\" reach from -1 m to 1 m"), "{}", v[0].message);
    // under water, or on the lattice Boltzmann solver: nothing
    assert!(with(zone(SurfaceZoneKind::Disk, -1.0, -0.2)).is_empty());
    let mut f = fv(Turbulence::Laminar, 1.0);
    f.solver = SolverKind::Lbm;
    f.surface_zones = vec![zone(SurfaceZoneKind::Disk, -0.3, 0.1)];
    assert!(!rules(&f).iter().any(|r| r == "bp.free_surface.zone_crossing"));
}

/// Water boiling at 1 atm in a free-surface run: cells of `cell` m at the surface, the
/// evaporation coefficient set by hand (None: automatic), a time step set by hand and a wall at
/// `wall` K.
fn boiling(cell: f64, r_e: Option<f64>, dt: Option<f64>, wall: f64) -> Facts {
    use fluidcraft_case::evaporation::{Evaporation, BOILING_WATER, STEAM};
    let mut ev = Evaporation::default();
    ev.refresh(Some((BOILING_WATER, STEAM)));
    if let Some(r) = r_e {
        ev.evaporation_coefficient = fluidcraft_case::Resolved::user(r);
    }
    Facts {
        solver: SolverKind::Fv,
        evaporation: Some(EvaporationFacts {
            physics: "Flow".into(),
            evaporation: ev,
            rho_liquid: 958.37,
            rho_vapour: 0.5976,
            k_liquid: 0.679,
            k_vapour: 0.0251,
            cell: Some(cell),
            dt,
            walls: vec![HeatedWall { region: "Tank".into(), boundary: "Hot wall".into(), temperature: Some(wall), heat_flux: None }],
        }),
        ..Default::default()
    }
}

#[test]
fn a_lee_coefficient_too_small_for_the_mesh_is_flagged_and_the_automatic_one_is_not() {
    let t_sat = fluidcraft_case::evaporation::water_saturation_temperature(101_325.0);
    // 10 1/s on cells of 50 µm: the surface cell evaporates at a fifth of the rate heat crosses it
    let f = boiling(5e-5, Some(10.0), None, t_sat);
    let a = advise(&f);
    let i = a.iter().find(|i| i.rule == "bp.lee.coefficient").expect("flagged");
    assert_eq!(i.severity, Severity::Warning);
    assert!(i.message.contains("0.213"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "evaporation.set");
    assert!(fix.params["evaporation"]["evaporation_coefficient"]["source"]["kind"] == "auto", "{}", fix.params);
    // ten thousand: well above; automatic: FluidCraft's own
    assert!(!rules(&boiling(5e-5, Some(1e4), None, t_sat)).contains(&"bp.lee.coefficient".to_string()));
    assert!(!rules(&boiling(5e-5, None, None, t_sat)).contains(&"bp.lee.coefficient".to_string()));
    // the same 10 1/s on centimetre cells is plenty
    assert!(!rules(&boiling(1e-2, Some(10.0), None, t_sat)).contains(&"bp.lee.coefficient".to_string()));
    for r in RULES.iter().filter(|r| r.id.starts_with("bp.lee.")) {
        assert!(r.source.contains("19") || r.source.contains("20"), "{} cites a year", r.id);
    }
}

#[test]
fn a_wall_in_the_nucleate_boiling_range_is_flagged_as_not_modelled() {
    let t_sat = fluidcraft_case::evaporation::water_saturation_temperature(101_325.0);
    let boils = |superheat: f64| rules(&boiling(1e-3, None, None, t_sat + superheat)).contains(&"bp.lee.wall_boiling".to_string());
    assert!(boils(10.0) && boils(60.0));
    // below the onset it conducts; beyond the Leidenfrost point a vapour film covers it
    assert!(!boils(2.0) && !boils(200.0));
    let mut f = boiling(1e-3, None, None, t_sat);
    let e = f.evaporation.as_mut().unwrap();
    e.walls[0].temperature = None;
    e.walls[0].heat_flux = Some(1e5);
    assert!(rules(&f).contains(&"bp.lee.wall_boiling".to_string()));
}

#[test]
fn a_time_step_longer_than_a_film_takes_to_grow_a_cell_is_flagged() {
    let t_sat = fluidcraft_case::evaporation::water_saturation_temperature(101_325.0);
    // a steam film of 50 µm on a wall 10 K above saturation grows by a cell in about 13 ms
    let a = advise(&boiling(5e-5, None, Some(0.1), t_sat + 10.0));
    let i = a.iter().find(|i| i.rule == "bp.lee.time_step").expect("flagged");
    assert_eq!(i.fix.as_ref().unwrap().params["value"], 0.01);
    assert!(!rules(&boiling(5e-5, None, Some(5e-3), t_sat + 10.0)).contains(&"bp.lee.time_step".to_string()));
    assert!(!rules(&boiling(5e-5, None, None, t_sat + 10.0)).contains(&"bp.lee.time_step".to_string()));
    // a cold wall grows a film of condensate, with the water's properties: about 10 s a cell
    assert!(!rules(&boiling(5e-5, None, Some(0.1), t_sat - 10.0)).contains(&"bp.lee.time_step".to_string()));
}

/// The broadband noise sources: what they are good for, the converged steady RANS run they
/// need, the model's ε, and the solver that computes them.
#[test]
fn broadband_noise_rules_speak_when_the_sources_are_on() {
    use fluidcraft_case::broadband::BroadbandNoise;
    let with = |turbulence: Turbulence, run: Option<RunFacts>| {
        let mut f = fv(turbulence, 30.0);
        f.broadband = Some(BroadbandFacts { physics: "Air".into(), settings: BroadbandNoise::default(), turbulence, transient: false, sound_speed: Some(340.3) });
        f.run = run;
        f
    };
    let mine = |f: &Facts| rules(f).into_iter().filter(|r| r.starts_with("bp.broadband.")).collect::<Vec<_>>();
    // off: nothing
    assert!(mine(&fv(Turbulence::KOmegaSst, 30.0)).is_empty());
    // on, before a run: what they are, and the model's ε
    let f = with(Turbulence::KOmegaSst, None);
    assert_eq!(mine(&f), ["bp.broadband.ranking", "bp.broadband.epsilon_model"]);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.broadband.epsilon_model").unwrap();
    assert!(i.message.contains("0.09 k ω") && i.node.to_string() == "physics/Air/broadband_noise", "{}", i.message);
    // a converged steady run is fine; one that fell 1.5 orders, failed or ran in time is not
    let ok = RunFacts { finished: true, steady: true, residual_drop: Some(("k".into(), 4.0)), ..Default::default() };
    assert!(!mine(&with(Turbulence::KOmegaSst, Some(ok.clone()))).contains(&"bp.broadband.converged".to_string()));
    for run in [
        RunFacts { residual_drop: Some(("k".into(), 1.5)), ..ok.clone() },
        RunFacts { failed: Some("diverged".into()), ..ok.clone() },
        RunFacts { steady: false, residual_drop: None, ..ok.clone() },
    ] {
        let f = with(Turbulence::RealizableKEpsilon, Some(run));
        let i = advise(&f).into_iter().find(|i| i.rule == "bp.broadband.converged").expect("converged rule");
        assert_eq!(i.severity, Severity::Warning);
        assert!(i.message.contains("converged steady RANS"), "{}", i.message);
    }
    // the lattice Boltzmann method does not compute them
    let mut f = with(Turbulence::KOmegaSst, None);
    f.solver = SolverKind::Lbm;
    assert_eq!(mine(&f), ["bp.broadband.ignored_by_lbm"]);
    for r in mine(&with(Turbulence::KOmegaSst, Some(RunFacts { failed: Some("x".into()), ..Default::default() }))) {
        assert!(rule(&r).is_some(), "{r} is not in the catalog");
    }
}

/// The solar load: the energy equation it heats, a sun below the horizon, the model's north,
/// black walls, and the solver that applies it.
#[test]
fn solar_rules_speak_when_the_sun_is_on() {
    let with = |x: SolarFacts| {
        let mut f = fv(Turbulence::KOmegaSst, 1.0);
        f.solar = Some(x);
        f
    };
    let mine = |f: &Facts| rules(f).into_iter().filter(|r| r.starts_with("bp.solar.")).collect::<Vec<_>>();
    let good = SolarFacts {
        physics: "Air".into(),
        energy: true,
        elevation: Some(52.0),
        azimuth: Some(181.0),
        when: Some("21 June 2026 at 13:30 (UTC+2), Oslo".into()),
        sun_times: Some(("03:54".into(), "22:44".into())),
        calendar: true,
        default_north: false,
        black_walls: vec![],
        transient: false,
    };
    // off: nothing; on and set up well: nothing either
    assert!(mine(&fv(Turbulence::KOmegaSst, 1.0)).is_empty());
    assert!(mine(&with(good.clone())).is_empty());
    // no energy equation: a warning with the fix that switches heat on
    let i = advise(&with(SolarFacts { energy: false, ..good.clone() })).into_iter().find(|i| i.rule == "bp.solar.needs_energy").unwrap();
    assert_eq!(i.severity, Severity::Warning);
    assert_eq!(i.fix.as_ref().unwrap().command, "energy.set");
    assert_eq!(i.node.to_string(), "physics/Air/solar");
    // the sun below the horizon, with the day's sunrise and sunset
    let night = SolarFacts { elevation: Some(-8.4), when: Some("21 June 2026 at 02:00 (UTC+2), Oslo".into()), ..good.clone() };
    let i = advise(&with(night)).into_iter().find(|i| i.rule == "bp.solar.sun_below_horizon").unwrap();
    assert!(i.message.contains("8.4° below the horizon on 21 June") && i.message.contains("from 03:54 to 22:44"), "{}", i.message);
    // north left at +Y for a sun from the calendar, and walls left black
    let f = with(SolarFacts { default_north: true, black_walls: vec!["Roof".into(), "Walls".into()], ..good.clone() });
    assert_eq!(mine(&f), ["bp.solar.north", "bp.solar.absorptivity"]);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.solar.absorptivity").unwrap();
    assert!(i.message.starts_with("Roof, Walls absorb all the sun"), "{}", i.message);
    // a sun given as a direction needs no north
    assert!(mine(&with(SolarFacts { calendar: false, default_north: true, ..good.clone() })).is_empty());
    // the lattice Boltzmann method leaves it out
    let mut f = with(SolarFacts { energy: false, ..good });
    f.solver = SolverKind::Lbm;
    assert_eq!(mine(&f), ["bp.solar.ignored_by_lbm"]);
    for r in ["bp.solar.ignored_by_lbm", "bp.solar.needs_energy", "bp.solar.sun_below_horizon", "bp.solar.north", "bp.solar.absorptivity"] {
        assert!(rule(r).is_some(), "{r} is not in the catalog");
    }
}

/// The pressure solver rule: a forced DIC solver on a large mesh, a forced AMG solver on a
/// small mesh; automatic, a mesh of unknown size and the lattice Boltzmann solver stay quiet.
#[test]
fn pressure_solver_rule_fires_only_for_a_poor_forced_choice() {
    let with = |forced: ForcedSolver, cells: Option<usize>| {
        let mut f = fv(Turbulence::KOmegaSst, 30.0);
        f.pressure_solver = Some(PressureSolverFacts { forced, cells });
        f
    };
    let mine = |f: &Facts| advise(f).into_iter().filter(|i| i.rule == "bp.mesh.pressure_solver").collect::<Vec<_>>();
    assert!(mine(&fv(Turbulence::KOmegaSst, 30.0)).is_empty());
    let slow = mine(&with(ForcedSolver::Dic, Some(1_500_000)));
    assert_eq!(slow.len(), 1);
    assert_eq!(slow[0].severity, Severity::Warning);
    assert!(slow[0].message.contains("1500000") && slow[0].message.contains("DIC"), "{}", slow[0].message);
    assert_eq!(slow[0].fix.as_ref().unwrap().command, "value.reset");
    assert!(mine(&with(ForcedSolver::Dic, Some(99_999))).is_empty());
    assert!(mine(&with(ForcedSolver::Dic, None)).is_empty());
    let small = mine(&with(ForcedSolver::Amg, Some(1_000)));
    assert_eq!((small.len(), small[0].severity), (1, Severity::Info));
    assert!(mine(&with(ForcedSolver::Amg, Some(4_000))).is_empty());
    assert!(mine(&with(ForcedSolver::Amg, Some(5_000_000))).is_empty());
    let mut lbm = with(ForcedSolver::Dic, Some(5_000_000));
    lbm.solver = SolverKind::Lbm;
    assert!(mine(&lbm).is_empty());
    let r = rule("bp.mesh.pressure_solver").unwrap();
    assert!(r.source.contains("Briggs") && r.source.contains("SIAM"));
}

/// Courant advice before a run: your own time step on the smallest cell (flow and free surface),
/// and the adaptive limits you raised; automatic steps and unknown meshes stay quiet.
#[test]
fn courant_number_of_your_time_step_and_limits_before_a_run() {
    let plan = |free_surface: bool, cell: Option<f64>, iface: Option<f64>| CourantPlanFacts {
        physics: "Fluid".into(),
        free_surface,
        speed: 2.0,
        cell,
        interface_cell: iface,
        alpha_substeps: None,
        max_inner_iterations: 1,
        target_max: None,
    };
    let case = |dt: Option<f64>, p: CourantPlanFacts| {
        let mut f = fv(Turbulence::KOmegaSst, 2.0);
        f.physics.as_mut().unwrap().time = Time::Transient;
        f.physics.as_mut().unwrap().free_surface = p.free_surface;
        f.time.user_dt = dt;
        f.courant = Some(p);
        f
    };
    let mine = |f: &Facts, id: &str| advise(f).into_iter().find(|i| i.rule == id);
    // 2 m/s x 0.05 s over 0.05 m cells: Courant 2
    let i = mine(&case(Some(0.05), plan(false, Some(0.05), None)), "bp.time.courant").unwrap();
    assert!(i.message.contains("Courant number of about 2") && i.message.contains("divergence"), "{}", i.message);
    assert_eq!(i.fix.as_ref().unwrap().command, "value.reset");
    assert!(i.hint.as_deref().unwrap().contains("0.025"), "{:?}", i.hint);
    // Courant 0.8 is fine in the flow; at the free surface the explicit transport wants 0.5
    let f = case(Some(0.02), plan(false, Some(0.05), None));
    assert!(mine(&f, "bp.time.courant").is_none());
    let i = mine(&case(Some(0.02), plan(true, Some(0.05), Some(0.05))), "bp.time.courant").unwrap();
    assert!(i.message.contains("free surface") && !i.message.contains("smallest cell"), "{}", i.message);
    // alpha sub-stepping divides the interface Courant number
    let mut p = plan(true, Some(0.05), Some(0.05));
    p.alpha_substeps = Some(4);
    assert!(mine(&case(Some(0.02), p), "bp.time.courant").is_none());
    // an automatic time step, an unknown mesh or a steady run say nothing
    assert!(mine(&case(None, plan(false, Some(0.05), None)), "bp.time.courant").is_none());
    assert!(mine(&case(Some(1.0), plan(false, None, None)), "bp.time.courant").is_none());
    let mut steady = case(Some(1.0), plan(false, Some(0.05), None));
    steady.physics.as_mut().unwrap().time = Time::Steady;
    assert!(mine(&steady, "bp.time.courant").is_none());
    // adaptive limits you raised: above 1 with few inner iterations, fine with many
    let mut p = plan(false, Some(0.05), None);
    p.target_max = Some(2.0);
    let i = mine(&case(None, p.clone()), "bp.time.courant_limit").unwrap();
    assert_eq!(i.fix.as_ref().unwrap().command, "value.set");
    assert_eq!(i.fix.as_ref().unwrap().params["value"]["target_max_courant"], 1.0);
    p.max_inner_iterations = 10;
    assert!(mine(&case(None, p.clone()), "bp.time.courant_limit").is_none());
    p.target_max = Some(0.9);
    p.max_inner_iterations = 1;
    assert!(mine(&case(None, p), "bp.time.courant_limit").is_none());
    for id in ["bp.time.courant", "bp.time.courant_limit", "bp.run.courant"] {
        let r = rule(id).unwrap();
        assert!(r.source.contains("Courant, Friedrichs & Lewy (1928)"), "{id}");
    }
}

/// Courant advice after a run: the Courant number it reached and where, and a failed run
/// whose last Courant number was high.
#[test]
fn courant_number_a_run_reached_and_a_failure_it_probably_caused() {
    let run = |failed: Option<&str>, c: CourantRunFacts| {
        let mut f = fv(Turbulence::KOmegaSst, 2.0);
        f.physics.as_mut().unwrap().time = Time::Transient;
        f.run = Some(RunFacts { finished: failed.is_none(), failed: failed.map(String::from), steps: 40, courant: Some(c), ..Default::default() });
        f
    };
    let co = |max: f64, last: f64| CourantRunFacts { max_flow: max, last_flow: last, last_dt: Some(0.01), flow_at: Some([1.5, 0.25, -0.1]), above_one: Some(0.002), ..Default::default() };
    let mine = |f: &Facts| advise(f).into_iter().find(|i| i.rule == "bp.run.courant");
    // a calm run says nothing
    assert!(mine(&run(None, co(0.8, 0.5))).is_none());
    // a run above 1: where, the share of cells, halved step and Courant limit
    let i = mine(&run(None, co(3.2, 2.0))).unwrap();
    assert!(i.message.contains("reached 3.2 near (1.5, 0.25, -0.1) m") && i.message.contains("0 % of the cells above 1"), "{}", i.message);
    let fix = i.fix.as_ref().unwrap();
    assert_eq!(fix.command, "value.set");
    assert_eq!(fix.params["value"]["max_dt"], 0.005);
    assert_eq!(fix.params["value"]["target_max_courant"], 0.5);
    // the cells it was read in are named: a report over all cells has the thin ones along walls too, with far more
    let i = mine(&run(None, CourantRunFacts { away_from_walls: true, ..co(3.2, 2.0) })).unwrap();
    assert!(i.message.contains("the Courant number away from walls reached 3.2 near"), "{}", i.message);
    // the free surface: 0.5 is the limit there, sub-steps divide it
    let mut c = co(0.4, 0.4);
    c.max_interface = Some(0.9);
    c.interface_at = Some([0.0, 0.0, 0.1]);
    let i = mine(&run(None, c.clone())).unwrap();
    assert!(i.message.contains("free surface reached 0.9 near (0, 0, 0.1) m"), "{}", i.message);
    c.alpha_substeps = Some(2);
    assert!(mine(&run(None, c)).is_none());
    // a failed run with a high Courant number: named as the likely cause; with a low one, left alone
    let i = mine(&run(Some("the velocity became infinite"), co(4.0, 4.0))).unwrap();
    assert!(i.message.starts_with("the run failed after") && i.message.contains("likely cause"), "{}", i.message);
    assert!(mine(&run(Some("the velocity became infinite"), co(0.6, 0.5))).is_none());
    // your own time step: halve it
    let mut f = run(None, co(3.0, 3.0));
    f.time.user_dt = Some(0.01);
    let fix = mine(&f).unwrap().fix.unwrap();
    assert_eq!(fix.params["field"], "time_step");
    assert_eq!(fix.params["value"], 0.005);
}

/// A lattice case: 10 m/s over a 1 mm ball in air, Re 667, `cells` across it; the Reynolds number
/// the grid cannot resolve is given when the lattice switches Smagorinsky LES on.
fn lattice(cells: usize, les_at_reynolds: Option<f64>) -> Facts {
    Facts {
        solver: SolverKind::Lbm,
        lattice: Some(Lattice { mesh: "Lattice".into(), cells_across: cells, upstream: 2.0, downstream: 5.0, sides: 1.5, cross_section: 16.0, on_ground: false, les_at_reynolds, wall_law: false }),
        time: TimeFacts { flow_throughs: Some(3.0), ..Default::default() },
        ..Default::default()
    }
}

#[test]
fn a_lattice_grid_that_cannot_resolve_the_reynolds_number_is_not_ready_to_run() {
    // 24 cells across a ball at Re 1370: the lattice switches LES on, and the forces are indicative
    let f = lattice(24, Some(1370.0));
    let all = advise(&f);
    let i = all.iter().find(|i| i.rule == "bp.mesh.lattice_under_resolved").expect("under-resolved lattice flagged");
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Warning, "meshes/Lattice"));
    let fix = i.fix.as_ref().expect("a one-click fix");
    assert_eq!((fix.label.as_str(), fix.command.as_str(), &fix.params["method"]["method"]), ("Switch to the finite-volume solver", "solver.set", &serde_json::json!("fv_rans")));
    for want in ["Good for pictures and flow patterns", "24 cells across the body", "Reynolds number 1370", "indicative, not validated", "0.75 against about 0.44", "70 % high"] {
        assert!(i.message.contains(want), "{want} missing from {}", i.message);
    }
    let hint = i.hint.as_deref().unwrap();
    assert!(hint.contains("case.level") && hint.contains("finite-volume RANS solver is validated") && hint.contains("10 to 30 % above published values"), "{hint}");
    // the rule's own numbers are VALIDATION.md's
    let info = rule("bp.mesh.lattice_under_resolved").unwrap();
    assert_eq!(info.category, Category::Mesh);
    for want in ["0.75", "0.44", "Re 1000", "16 cells per diameter", "8.5 %", "25 %", "qualitative"] {
        assert!(info.why.contains(want), "{want} missing from {}", info.why);
    }
    assert!(info.source.contains("VALIDATION.md"));
    // the case was "ready to run" before, now it is against best practice; accepting it with a
    // reason (a quick first look) puts it back, and the 24 cells' own tip stays a tip
    let v = verdict(&all, None, &f.study);
    assert_eq!(v.stage, Stage::AgainstBestPractice);
    assert!(v.next.contains("cannot resolve Reynolds number 1370") && v.next.contains("accept the deviation"), "{}", v.next);
    let a = Accepted { rule: "bp.mesh.lattice_under_resolved".into(), node: "meshes/Lattice".into(), reason: "a first look at the wake".into() };
    let after = apply_accepted(all, &[a]);
    assert_eq!(verdict(&after, None, &f.study).stage, Stage::ReadyToRun);
    // a grid that resolves it, a case without a lattice and a finite-volume case say nothing
    assert!(!rules(&lattice(48, None)).contains(&"bp.mesh.lattice_under_resolved".to_string()));
    assert!(!rules(&fv(Turbulence::KOmegaSst, 10.0)).contains(&"bp.mesh.lattice_under_resolved".to_string()));
    let mut on_fv = lattice(24, Some(1370.0));
    on_fv.solver = SolverKind::Fv;
    assert!(!rules(&on_fv).contains(&"bp.mesh.lattice_under_resolved".to_string()));
    // the default Draft level (16 cells across) is a tip: the new case is ready to run
    let draft = advise(&lattice(16, Some(82000.0)));
    let d = draft.iter().find(|i| i.rule == "bp.mesh.lattice_under_resolved").unwrap();
    assert_eq!(d.severity, Severity::Info);
    assert!(d.fix.is_some() && d.message.contains("not validated"), "{d:?}");
    assert_eq!(verdict(&draft, None, &lattice(16, Some(82000.0)).study).stage, Stage::ReadyToRun);
    // a big Reynolds number reads as a power of ten, and 99 800 is not "10.0·10^4"
    let big = advise(&lattice(32, Some(46562.0)));
    assert!(big.iter().any(|i| i.message.contains("Reynolds number 4.7·10^4")), "{big:?}");
    let edge = advise(&lattice(32, Some(99800.0)));
    assert!(edge.iter().any(|i| i.message.contains("Reynolds number 1.0·10^5")), "{edge:?}");
    // where the walls take the friction of the law of the wall it says how good the forces are then, and
    // nothing of a case without it
    let mut law = lattice(32, Some(2.8e6));
    law.lattice.as_mut().unwrap().wall_law = true;
    let all = advise(&law);
    let i = all.iter().find(|i| i.rule == "bp.mesh.lattice_under_resolved").expect("still flagged");
    assert_eq!(i.severity, Severity::Warning);
    for want in ["Good for pictures and flow patterns", "32 cells across the body", "indicative, not validated", "law of the wall", "0.27 against 0.30 measured", "0.20 against 0.35"] {
        assert!(i.message.contains(want), "{want} missing from {}", i.message);
    }
    assert!(!i.message.contains("0.75"), "{}", i.message);
    let hint = i.hint.as_deref().unwrap();
    assert!(hint.contains("case.level") && hint.contains("round body") && hint.contains("finite-volume RANS solver is validated"), "{hint}");
    assert!(info.why.contains("law of the wall") && info.why.contains("0.27 against 0.30"), "{}", info.why);
    assert_eq!(i.fix.as_ref().map(|f| f.command.as_str()), Some("solver.set"));
}

#[test]
fn the_lattice_resolution_numbers_are_at_reynolds_100() {
    let why = rule("bp.mesh.lattice_resolution").unwrap().why;
    assert!(why.contains("At Re 100") && why.contains("5.8 % off at 12 cells and 2.9 % at 20"), "{why}");
    assert!(why.contains("higher Reynolds number needs more cells") && why.contains("bp.mesh.lattice_under_resolved"), "{why}");
}

/// The start page's ball: 16 diameters of a run in time, whose wake has swung two or three times
#[test]
fn a_mean_that_stays_is_the_answer_although_a_load_across_the_flow_still_drifts() {
    let load = |report: &str, mean: f64, spread: f64, drift: f64, scale: Option<(&str, f64)>, of_largest: Option<f64>| Settling {
        report: report.into(),
        mean,
        spread,
        drift,
        scale: scale.map(|(r, l)| (r.to_string(), l)),
        of_largest,
        change: None,
        over: None,
        rest: None,
    };
    let drag = |drift: f64| [load("Drag coefficient", 0.622, 0.12, drift, None, None), load("Drag force", 2.69, 0.12, drift, None, None)];
    let across = [load("Lift force", -0.166, 0.86, 0.957, None, Some(0.062)), load("Side force", 0.0256, 0.14, 0.168, Some(("Drag force", 2.69)), None)];
    let run = |drift: f64| {
        let mut f = lattice(32, None);
        f.run = Some(RunFacts { finished: true, steps: 5200, settled: drag(drift).into_iter().chain(across.clone()).collect(), ..Default::default() });
        f
    };
    let told = |f: &Facts| advise(f).into_iter().filter(|i| i.rule == "bp.convergence.settled").collect::<Vec<_>>();
    let f = run(0.0095);
    let all = told(&f);
    assert_eq!(all.iter().map(|i| (i.severity, i.node.0.as_str())).collect::<Vec<_>>(), [(Severity::Info, "reports/Lift force"), (Severity::Info, "reports/Side force")]);
    let says = "the mean of Lift force still drifts by 95.7 % over the last fifth of the run, but that of the answer stays (Drag coefficient and Drag force)";
    assert_eq!(all[0].message, says);
    assert!(all.iter().all(|i| plain_for(i).unwrap().starts_with("The answer is a mean that stays")), "{all:?}");
    assert_eq!(verdict(&advise(&f), f.run.as_ref(), &f.study).stage, Stage::Valid);
    // with the drag on its way too, there is no answer yet
    let warned = |f: &Facts| told(f).iter().filter(|i| i.severity == Severity::Warning).count();
    let f = run(0.03);
    assert_eq!(warned(&f), 4);
    assert!(plain_for(&told(&f)[0]).unwrap().contains("not final yet"));
    // nor where the run is made for the force that drifts
    let mut f = run(0.0095);
    f.stopping.watched = vec!["Lift force".into()];
    assert_eq!(told(&f).iter().map(|i| i.severity).collect::<Vec<_>>(), [Severity::Warning, Severity::Info]);
}

fn drag_run(settled: Vec<Settling>, steady: bool) -> Facts {
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    f.physics.as_mut().unwrap().time = if steady { Time::Steady } else { Time::Transient };
    f.run = Some(RunFacts { finished: true, steady, steps: 500, residual_drop: Some(("p".into(), 4.0)), settled, ..Default::default() });
    f
}

#[test]
fn a_force_about_zero_is_judged_against_the_largest_load() {
    // the lift of a symmetric body: a mean of a hundredth of the drag's, wobbling by about half
    // of it, so 44 % of itself and 0.4 % of the drag
    let flat = |mean: f64| (0..100).map(|i| (i as f64, mean * (1.0 + if i % 2 == 0 { 0.0005 } else { -0.0005 }))).collect::<Vec<_>>();
    let wobble: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1e-6 + 0.5e-6 * ((i % 7) as f64 / 7.0 - 0.5))).collect();
    let own = Settling::of("Lift force", &wobble, Ended::InTime).unwrap();
    assert!(own.spread > 0.3 && own.scale.is_none(), "against its own mean it never settles: {own:?}");
    let scaled = Settling::of_scaled("Lift force", &wobble, Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert_eq!(scaled.scale, Some(("Drag force".to_string(), 1e-4)));
    assert!(scaled.spread < 0.01 && scaled.drift < 0.01, "{scaled:?}");
    assert_eq!(scaled.mean, own.mean);
    let drag = Settling::of_scaled("Drag force", &flat(1e-4), Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert!(drag.scale.is_none() && drag.spread < 0.01, "the largest load is its own scale: {drag:?}");
    // a force above the share is not about zero: it keeps its own mean
    let third = Settling::of_scaled("Lift force", &flat(3e-5), Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert!(third.scale.is_none(), "{third:?}");
    for steady in [true, false] {
        assert!(!rules(&drag_run(vec![scaled.clone(), drag.clone()], steady)).contains(&"bp.convergence.settled".to_string()), "steady {steady}");
    }
    // a drag that really drifts (6 % over the last fifth) still says so, in both kinds of run
    let ramp: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1e-4 * (1.0 + 0.005 * i as f64))).collect();
    let moving = Settling::of_scaled("Drag force", &ramp, Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert!(moving.drift > 0.05 && moving.scale.is_none(), "{moving:?}");
    for steady in [true, false] {
        let all = advise(&drag_run(vec![scaled.clone(), moving.clone()], steady));
        let i: Vec<&Issue> = all.iter().filter(|i| i.rule == "bp.convergence.settled").collect();
        assert_eq!(i.len(), 1, "{all:?}");
        assert_eq!(i[0].node.0, "reports/Drag force");
    }
    // a force about zero that does move against the load says so, and against what it is judged:
    // a mean of 1e-6 that rises by 4e-6 over the last fifth is 4 % of a drag of 1e-4
    let rising: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1e-6 + 4e-6 / 19.0 * (i as f64 - 89.5))).collect();
    let s = Settling::of_scaled("Lift force", &rising, Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert!(s.scale.is_some() && (0.03..0.05).contains(&s.drift), "{s:?}");
    let all = advise(&drag_run(vec![s], false));
    let i = all.iter().find(|i| i.rule == "bp.convergence.settled").unwrap();
    assert!(i.message.contains("about zero beside \"Drag force\"") && i.message.contains("so the share is of that") && i.message.contains("drifts by 4.0 %"), "{}", i.message);
    // swinging, in a steady run, is told against the load too
    let swing: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, 1e-6 + 4e-5 * if i % 2 == 0 { 1.0 } else { -1.0 })).collect();
    let s = Settling::of_scaled("Lift force", &swing, Ended::InTime, Some(("Drag force", 1e-4))).unwrap();
    assert!(s.spread > 0.5, "{s:?}");
    let all = advise(&drag_run(vec![s], true));
    assert!(all.iter().any(|i| i.rule == "bp.physics.unsteady_flow" && i.message.contains("swinging by 80 % of \"Drag force\"")), "{all:?}");
}

#[test]
fn a_run_of_an_earlier_setup_says_so_in_the_next_step() {
    let mut f = lattice(32, None);
    f.stale_run = Some(StaleRun { run: 3, changed: vec!["the setup".into(), "the reports".into()] });
    let all = advise(&f);
    let i = all.iter().find(|i| i.rule == "bp.convergence.run_outdated").expect("a stale run is told");
    assert_eq!((i.severity, i.node.0.as_str()), (Severity::Info, "solvers/solver"));
    assert!(i.message.contains("since run 3 (the setup and the reports)") && i.message.contains("run it again"), "{}", i.message);
    assert_eq!(category_of(i), Category::Convergence);
    let v = verdict(&all, None, &f.study);
    assert_eq!(v.stage, Stage::ReadyToRun);
    assert_eq!(v.next, "the case changed since the run: run it again to check the result");
    // without it, and when the run is the case's, the next step is as before
    f.stale_run = None;
    assert!(verdict(&advise(&f), None, &f.study).next.starts_with("run the case"));
    // a warning still comes first
    let mut w = lattice(24, Some(1370.0));
    w.stale_run = Some(StaleRun { run: 1, changed: vec![] });
    let v = verdict(&advise(&w), None, &w.study);
    assert_eq!(v.stage, Stage::AgainstBestPractice);
    assert!(v.next.contains("cannot resolve"), "{}", v.next);
    // the rule is in the catalog
    assert_eq!(rule("bp.convergence.run_outdated").unwrap().category, Category::Convergence);
}

#[test]
fn only_firing_advice_can_be_accepted_and_a_typo_is_told_what_it_could_be() {
    let found = vec![
        Issue::info("meshes/Lattice", "24 cells across the body gives a rough answer").rule("bp.mesh.lattice_resolution"),
        Issue::warning("reports/Drag force", "still drifts").rule("bp.convergence.settled"),
        Issue::warning("reports/Lift force", "still drifts").rule("bp.convergence.settled"),
        Issue::error("geometry", "no part").rule("geometry.none"),
        Issue::error("physics/Fluid", "an advisor error").rule("bp.physics.shock_waves"),
    ];
    // firing exactly there
    assert_eq!(check_acceptable("bp.mesh.lattice_resolution", "meshes/Lattice", &found), Ok(()));
    assert_eq!(check_acceptable("bp.convergence.settled", "reports/Lift force", &found), Ok(()));
    // a misspelt id: the closest ones, and no word about errors
    let e = check_acceptable("bp.mesh.lattice_resolutoin", "meshes/Lattice", &found).unwrap_err();
    assert!(e.contains("is not a rule of the advisor") && e.contains("did you mean bp.mesh.lattice_resolution") && !e.contains("error"), "{e}");
    let e = check_acceptable("lattice_resolution", "meshes/Lattice", &found).unwrap_err();
    assert!(e.contains("did you mean bp.mesh.lattice_resolution"), "{e}");
    let e = check_acceptable("bp.zzz.qqqq", "x", &found).unwrap_err();
    assert!(e.contains("is not a rule of the advisor") && !e.contains("did you mean"), "{e}");
    // the case's own errors cannot be accepted, and its other checks are not advice
    let e = check_acceptable("geometry.none", "geometry", &found).unwrap_err();
    assert!(e.contains("errors cannot be accepted"), "{e}");
    let e = check_acceptable("stopping.not_applicable", "stopping", &[Issue::info("stopping", "x").rule("stopping.not_applicable")]).unwrap_err();
    assert!(e.contains("not best-practice advice") && !e.contains("errors"), "{e}");
    // a rule of the advisor that is an error where it fires
    let e = check_acceptable("bp.physics.shock_waves", "physics/Fluid", &found).unwrap_err();
    assert!(e.contains("errors cannot be accepted"), "{e}");
    // the node must be where it fires, to the letter, and the error lists where it does
    let e = check_acceptable("bp.mesh.lattice_resolution", "meshes/lattice", &found).unwrap_err();
    assert!(e.contains("does not fire at \"meshes/lattice\"") && e.contains("case-sensitive") && e.ends_with("it fires at: \"meshes/Lattice\""), "{e}");
    let e = check_acceptable("bp.convergence.settled", "reports/Side force", &found).unwrap_err();
    assert!(e.ends_with("it fires at: \"reports/Drag force\", \"reports/Lift force\""), "{e}");
    // a node that comes twice, not one after the other, is named once
    let mut twice = found.clone();
    twice.push(Issue::warning("reports/Drag force", "and again").rule("bp.convergence.settled"));
    let e = check_acceptable("bp.convergence.settled", "reports/Side force", &twice).unwrap_err();
    assert!(e.ends_with("it fires at: \"reports/Drag force\", \"reports/Lift force\""), "{e}");
    // a rule that fires at many nodes does not fill the answer
    let many: Vec<Issue> = (0..11).map(|n| Issue::warning(fluidcraft_case::NodePath::new(&["reports", &format!("Report {n}")]), "still drifts").rule("bp.convergence.settled")).collect();
    let e = check_acceptable("bp.convergence.settled", "reports/Report 11", &many).unwrap_err();
    assert!(e.contains("\"reports/Report 7\"") && !e.contains("\"reports/Report 8\"") && e.ends_with(", and 3 more"), "{e}");
    // a real rule that is not firing at all
    let e = check_acceptable("bp.mesh.pressure_solver", "solvers/solver", &found).unwrap_err();
    assert!(e.contains("not firing in this case now") && e.contains("advice.list"), "{e}");
    // the suggestions are the catalog's own
    let near = similar_rules("bp.mesh.lattice_resolutoin");
    assert_eq!(near.first(), Some(&"bp.mesh.lattice_resolution"));
    assert!(near.len() <= 3 && near.iter().all(|r| rule(r).is_some()), "{near:?}");
}

#[test]
fn light_structures_need_a_quasi_newton_coupling_and_a_nearly_incompressible_solid_locks() {
    use fluidcraft_case::fsi::{Acceleration, Structure};
    use fluidcraft_case::fsi_solid::SolidSpec;
    let raised = |f: &Facts, id: &str| advise(f).into_iter().find(|i| i.rule == id);
    // Turek & Hron's flag in water-like fluid: the solid is as dense as the fluid
    let solid = |nu: f64| {
        let mut f = flag_fsi(false, 1000.0, 1000.0, 1e-3);
        let sd = SolidSpec::new([0.0; 3], [0.35, 0.02, 0.01], [16, 2, 1], 1000.0, 1.4e6, nu);
        let fsi = f.fsi.as_mut().unwrap();
        fsi.coupling.structure = Structure::Solid(sd);
        fsi.frequency = fsi.coupling.structure.first_frequency();
        fsi.added_mass_ratio = fsi.coupling.structure.added_mass_ratio(1000.0);
        f
    };
    // IQN-ILS (the default): nothing to say
    assert!(raised(&solid(0.4), "bp.fsi.low_density_ratio").is_none());
    let mut f = solid(0.4);
    f.fsi.as_mut().unwrap().coupling.acceleration = Acceleration::Aitken;
    let i = raised(&f, "bp.fsi.low_density_ratio").expect("low density ratio with Aitken");
    assert_eq!(i.fix.unwrap().params["fsi"]["acceleration"], "iqn_ils");
    // a heavy structure in air relaxes fine
    let mut f = solid(0.4);
    f.fsi.as_mut().unwrap().coupling.acceleration = Acceleration::Aitken;
    f.fsi.as_mut().unwrap().added_mass_ratio = Some(0.001);
    assert!(raised(&f, "bp.fsi.low_density_ratio").is_none());
    // locking
    assert!(raised(&solid(0.4), "bp.fsi.solid_incompressible").is_none());
    assert!(raised(&solid(0.49), "bp.fsi.solid_incompressible").is_some());
    for r in ["bp.fsi.low_density_ratio", "bp.fsi.solid_incompressible"] {
        assert!(rule(r).is_some_and(|r| !r.source.is_empty()), "{r} is not in the catalog with a source");
    }
}

#[test]
fn one_surface_part_with_a_force_report_is_offered_a_split_and_many_surfaces_a_breakdown() {
    use crate::LoadPartFacts;
    let mut f = fv(Turbulence::KOmegaSst, 1e6);
    // no load report: nothing to say
    f.load_parts = Some(LoadPartFacts { parts: vec![("Car".into(), 1, "Car".into())], ..Default::default() });
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.reports.")));
    // a report on a part that is one surface: split it, with a fix that runs
    let one = |apart: usize| LoadPartFacts { parts: vec![("Car".into(), 1, "Car".into())], apart, total_only: vec!["Drag".into()], loads: 1 };
    let split = |f: &Facts| crate::rules::all(f).into_iter().find(|i| i.rule == "bp.reports.split_parts").expect("split rule");
    // by angle where it hangs together, or is so many pieces that its triangles are not joined
    for apart in [1, 5000] {
        f.load_parts = Some(one(apart));
        let i = split(&f);
        assert_eq!(i.severity, Severity::Info);
        assert_eq!(i.fix.as_ref().map(|x| (x.command.as_str(), x.params["by"].clone())), Some(("part.surface.split", "angle".into())), "{apart}");
    }
    assert!(!crate::rules::all(&f).iter().any(|i| i.rule == "bp.reports.per_surface"));
    // three houses in one file, or a car's wheels beside its body: apart
    f.load_parts = Some(one(3));
    let i = split(&f);
    assert!(i.message.contains("one surface made of 3 separate pieces"), "{}", i.message);
    assert_eq!(i.fix.as_ref().unwrap().params["by"], "apart");
    // several surfaces and a total-only report: point at Per surface
    let five = |total_only: Vec<String>| LoadPartFacts { parts: vec![("Car".into(), 5, "Body_1".into())], apart: 0, total_only, loads: 1 };
    f.load_parts = Some(five(vec!["Drag".into()]));
    let found = crate::rules::all(&f);
    let i = found.iter().find(|i| i.rule == "bp.reports.per_surface").expect("breakdown rule");
    assert_eq!(i.fix.as_ref().map(|x| (x.command.as_str(), x.params["path"].clone())), Some(("object.patch", "/per_surface".into())));
    assert!(!found.iter().any(|i| i.rule == "bp.reports.split_parts"));
    // the lattice solver gives no breakdown: a report for each surface
    f.solver = SolverKind::Lbm;
    let found = crate::rules::all(&f);
    let i = found.iter().find(|i| i.rule == "bp.reports.per_surface").expect("breakdown rule");
    assert!(i.fix.is_none() && i.message.contains("a report of its own"), "{i:?}");
    // and nothing where one of the surfaces has its own
    f.load_parts = Some(LoadPartFacts { loads: 2, ..five(vec!["Drag".into()]) });
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.reports.")));
    f.solver = SolverKind::Fv;
    // already per surface: quiet
    f.load_parts = Some(five(vec![]));
    assert!(!rules(&f).iter().any(|r| r.starts_with("bp.reports.")));
}

#[test]
fn every_rule_has_plain_words() {
    assert!(missing_plain(RULES).is_empty(), "rules without plain words: {:?}", missing_plain(RULES));
    for r in RULES {
        let t = plain(r.id).unwrap();
        assert!(t.len() > 25 && t.len() < 400, "{}: plain text of odd length", r.id);
    }
}

#[test]
fn main_problem_is_the_worst_open_issue() {
    use fluidcraft_case::{Issue, NodePath};
    let n = NodePath::new(&["physics"]);
    let issues = vec![Issue::warning(n.clone(), "w").rule("bp.physics.compressibility"), Issue::error(n.clone(), "e"), Issue::info(n, "i")];
    assert_eq!(main_problem(&issues).unwrap().message, "e");
    assert_eq!(main_problem(&issues[..1]).unwrap().message, "w");
    assert!(main_problem(&issues[2..]).is_none());
}

#[test]
fn an_all_y_plus_wall_a_little_past_the_log_layer_is_a_tip_not_a_warning() {
    // the default finite-volume run: y+ 11–313, median 70, on the all-y+ treatment
    let mut f = fv(Turbulence::KOmegaSst, 10.0);
    let range = WallTreatment::AllYPlus.y_plus_range();
    let mut values = vec![11.27, 313.0, 312.86, 312.0];
    values.extend([60.0, 70.37, 80.0]);
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&values, range), ..Default::default() });
    let y = advise(&f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus").expect("a tip");
    assert_eq!(y.severity, Severity::Info, "{}", y.message);
    assert!(y.message.contains("range the automatic wall treatment handles"), "{}", y.message);
    // low-y+ keeps its warning, and so does a wall far beyond the log layer
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::LowYPlus;
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&values, WallTreatment::LowYPlus.y_plus_range()), ..Default::default() });
    assert_eq!(advise(&f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus").unwrap().severity, Severity::Warning);
    f.physics.as_mut().unwrap().wall_treatment = WallTreatment::AllYPlus;
    f.run = Some(RunFacts { finished: true, wall_y_plus: YPlus::of(&[200.0, 800.0, 900.0, 1000.0], range), ..Default::default() });
    assert_eq!(advise(&f).into_iter().find(|i| i.rule == "bp.mesh.wall_y_plus").unwrap().severity, Severity::Warning);
}

#[test]
fn models_not_validated_yet_get_one_tip_and_the_default_templates_get_none() {
    // the default wind tunnel (lattice) and the RANS template turn none of them on
    assert!(!rules(&lattice(16, Some(82000.0))).contains(&"bp.physics.unvalidated_models".to_string()));
    for t in [Turbulence::KOmegaSst, Turbulence::Laminar, Turbulence::SpalartAllmaras] {
        assert!(!rules(&fv(t, 10.0)).contains(&"bp.physics.unvalidated_models".to_string()), "{t:?}");
    }
    // cavitation is one of them: one tip, naming it and pointing to VALIDATION.md
    let all = advise(&cavitating(fluidcraft_case::setup::CavitationModel::default(), 2e5, 10.0));
    let tips: Vec<_> = all.iter().filter(|i| i.rule == "bp.physics.unvalidated_models").collect();
    assert_eq!(tips.len(), 1);
    assert_eq!(tips[0].severity, Severity::Info);
    assert!(tips[0].message.starts_with("These models run but are not validated yet: cavitation.") && tips[0].message.contains("VALIDATION.md"), "{}", tips[0].message);
    assert!(rule("bp.physics.unvalidated_models").is_some());
}

/// The 2D rules: no body found, scale-resolving turbulence in 2D, a transient wake above Re 190;
/// a 2D section at a low angle with RANS stays quiet, and a 3D case raises none.
#[test]
fn two_d_rules_fire_for_a_lost_body_scale_resolving_models_and_a_transient_wake() {
    let with = |turbulence: Turbulence, time: Time, chord: Option<f64>, reynolds: Option<f64>| {
        let mut f = fv(turbulence, 30.0);
        f.physics.as_mut().unwrap().time = time;
        f.two_d = Some(TwoDFacts { thickness: 0.01, chord, chord_used: true, reynolds });
        f
    };
    let mine = |f: &Facts| advise(f).into_iter().filter(|i| i.rule.contains("two_d")).map(|i| i.rule).collect::<Vec<_>>();
    assert!(mine(&fv(Turbulence::Les, 30.0)).is_empty());
    assert!(mine(&with(Turbulence::KOmegaSst, Time::Steady, Some(1.0), Some(6.0e6))).is_empty());
    let mut lost = with(Turbulence::KOmegaSst, Time::Steady, None, None);
    assert_eq!(mine(&lost), ["bp.mesh.two_d_chord"]);
    // a channel without a body, or a report with its own reference values, has no use for a chord
    lost.two_d.as_mut().unwrap().chord_used = false;
    assert!(mine(&lost).is_empty());
    assert_eq!(mine(&with(Turbulence::Les, Time::Transient, Some(1.0), Some(1.0e5))), ["bp.physics.two_d_scale_resolving"]);
    assert_eq!(mine(&with(Turbulence::KOmegaSst, Time::Transient, Some(1.0), Some(1.0e5))), ["bp.physics.two_d_unsteady"]);
    assert!(mine(&with(Turbulence::Laminar, Time::Transient, Some(0.1), Some(100.0))).is_empty());
    assert!(rule("bp.physics.two_d_unsteady").unwrap().source.contains("Williamson"));
}

/// A chip that warms up by 32 K and has 1.3 K to go when the run ends: by its value in kelvin it had
/// settled.
#[test]
fn a_temperature_is_judged_by_how_far_it_has_gone() {
    let after = |n: usize| (1..=n).map(|k| (k as f64, 325.4 - 32.25 * (-(k as f64) / 25.0).exp())).collect::<Vec<_>>();
    let at = |n: usize| Settling::of_temperature("Chip", &after(n), Ended::InTime, 293.15).unwrap();
    let (early, late) = (at(80), at(200));
    assert_eq!((early.trend(true), late.trend(true)), (Trend::Changing, Trend::Settled), "{early:?} {late:?}");
    assert_eq!((early.moves_by(early.spread).as_str(), late.moves_by(late.spread).as_str()), ("1.1 K", "0.04 K"));
    assert_eq!(Settling::of("Chip", &after(80), Ended::InTime).unwrap().trend(true), Trend::Settled, "1.1 K of 324 K");
    // one that stays where it started settles too: it moves by a hundredth of a kelvin
    let still: Vec<(f64, f64)> = (0..100).map(|k| (k as f64, 293.15 + 0.005 * (k as f64).sin())).collect();
    assert_eq!(Settling::of_temperature("Room", &still, Ended::InTime, 293.15).unwrap().trend(true), Trend::Settled);
    assert_eq!([0.004, 0.123, 3.12, 31.2].map(crate::kelvin), ["less than 0.01 K", "0.12 K", "3.1 K", "31 K"]);

    // told in kelvin at the end of a steady run; one that still warms up in a run in time is what
    // that run is for
    let f = drag_run(vec![early.clone()], true);
    let i = advise(&f).into_iter().find(|i| i.rule == "bp.convergence.settled").unwrap();
    assert!(
        i.message.starts_with("Chip still moves by 1.1 K over the last fifth of the run") && i.message.ends_with("(within 0.30 K, 1 % of how far it has gone)"),
        "{}",
        i.message
    );
    assert!(!rules(&drag_run(vec![late], true)).contains(&"bp.convergence.settled".to_string()));
    assert!(!rules(&drag_run(vec![early], false)).contains(&"bp.convergence.settled".to_string()));
}

/// A steady run round buildings 20 m high with the room and the cells the guidelines ask for.
fn buildings() -> Facts {
    let study = WindStudyFacts { tall: 20.0, room: [100.0, 300.0, 100.0, 100.0], blockage: 0.02, height: 1.75, cell: Some(0.6), draft: false };
    let mut f = fv(Turbulence::KOmegaSst, 5.0);
    f.wind = Some(WindFacts { region: "Town".into(), starts_from_it: true, gusts: false, study: Some(study), for_people: true });
    // a town 300 m long, with less than two of its lengths in front
    f.domain = Some(DomainFacts {
        region: "Town".into(),
        x_min: 0.33,
        x_max: 1.0,
        y_min: 0.33,
        y_max: 0.33,
        z_min: 0.0,
        z_max: 0.33,
        body: 300.0,
        cross_section: 50.0,
        size: [300.0, 200.0, 20.0],
    });
    f
}

#[test]
fn the_wind_round_buildings_gets_room_and_cells_by_their_height() {
    let found = |f: &Facts| advise(f).into_iter().filter(|i| ["bp.wind_comfort", "bp.domain", "bp.convergence.wind"].iter().any(|r| i.rule.starts_with(r))).collect::<Vec<_>>();
    let one = |change: &dyn Fn(&mut Facts), rule: &str| {
        let mut f = buildings();
        change(&mut f);
        let mut v = found(&f);
        assert_eq!(v.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), [rule]);
        v.remove(0)
    };
    fn study(f: &mut Facts) -> &mut WindStudyFacts {
        f.wind.as_mut().unwrap().study.as_mut().unwrap()
    }
    assert!(found(&buildings()).is_empty(), "{:?}", found(&buildings()));
    // too little in front of them and above them
    let i = one(&|f| study(f).room = [60.0, 200.0, 100.0, 50.0], "bp.wind_comfort.room");
    assert!(i.severity == Severity::Warning && i.message.ends_with("20 m high: 60 m in front of the buildings (at least 100 m), 50 m above them (at least 100 m)"), "{i:?}");
    assert_eq!(i.fix.map(|x| (x.command, x.params)), Some(("wind_comfort.prepare".into(), serde_json::json!({"solver": "finite_volume"}))));
    // the room is there, but they fill much of the cross-section
    assert_eq!(one(&|f| study(f).blockage = 0.04, "bp.wind_comfort.room").severity, Severity::Info);
    assert_eq!(one(&|f| study(f).blockage = 0.08, "bp.wind_comfort.room").severity, Severity::Warning);
    // a person's height in the second cell of a draft, and in the first
    let i = one(&|f| (study(f).cell, study(f).draft) = (Some(1.2), true), "bp.wind_comfort.cells");
    assert!(i.severity == Severity::Info && i.message.contains("1.2 m where people walk") && i.message.contains("second cell") && i.fix.unwrap().command == "case.level");
    let i = one(&|f| study(f).cell = Some(3.0), "bp.wind_comfort.cells");
    assert!(i.severity == Severity::Warning && i.message.contains("first cell"), "{i:?}");
    assert_eq!(i.fix.unwrap().params["cell_size"], 0.84);
    assert!(found(&{ let mut f = buildings(); study(&mut f).cell = None; f }).is_empty());
    // a lattice in a wind without gusts and in one that has them, with cells that see people and with larger ones
    let i = one(&|f| f.solver = SolverKind::Lbm, "bp.wind_comfort.lattice");
    assert_eq!(i.fix.unwrap().params["solver"], "lattice");
    let lattice = |f: &mut Facts| (f.solver, f.wind.as_mut().unwrap().gusts) = (SolverKind::Lbm, true);
    assert!(found(&{ let mut f = buildings(); lattice(&mut f); f }).is_empty());
    let i = one(&|f| { lattice(f); study(f).cell = Some(1.2) }, "bp.wind_comfort.cells");
    assert_eq!((i.severity, i.fix.unwrap().params), (Severity::Info, serde_json::json!({"solver": "lattice", "cell_size": 0.84})));
    // an even start, also without a study; not where the run is in time
    let even = |f: &mut Facts| f.wind.as_mut().unwrap().starts_from_it = false;
    assert_eq!(one(&even, "bp.convergence.wind_start").fix.unwrap().params["initial"]["type"], "from_inlets");
    let mut f = fv(Turbulence::KOmegaSst, 5.0);
    f.wind = Some(WindFacts { region: "Tunnel".into(), starts_from_it: false, gusts: false, study: None, for_people: false });
    assert_eq!(found(&f).len(), 1);
    f.physics.as_mut().unwrap().time = Time::Transient;
    assert!(found(&f).is_empty());
}
