// SPDX-License-Identifier: AGPL-3.0-or-later
//! Phase change on tiny meshes: Neumann's exact solution of the Stefan problem, the heat balance
//! of a closed box, a solid held still, and a liquid that stays liquid running exactly as
//! without phase change.

use super::*;
use crate::ops::TimeScheme;
use crate::scalar::{Buoyancy, BuoyancyTerm, ScalarBc, ScalarSpec};
use crate::simple::{FlowBc, Settings};
use fluidcraft_case::phase_change::PhaseChange;
use fluidcraft_case::thermal::ThermalProperties;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// erf(x) from its Taylor series (|x| ≤ 3 here; Abramowitz & Stegun 7.1.5).
fn erf(x: f64) -> f64 {
    let (mut term, mut sum) = (x, x);
    for n in 1..200 {
        term *= -x * x / n as f64;
        let add = term / (2 * n + 1) as f64;
        sum += add;
        if add.abs() < 1e-17 * sum.abs() {
            break;
        }
    }
    2.0 / std::f64::consts::PI.sqrt() * sum
}

/// λ of Neumann's one-phase melting solution, s(t) = 2λ√(αt): the root of
/// λ e^{λ²} erf(λ) = Ste/√π (Carslaw & Jaeger 1959, §11.2; Alexiades & Solomon 1993, §2.2).
fn neumann_lambda(stefan: f64) -> f64 {
    let f = |l: f64| l * (l * l).exp() * erf(l) - stefan / std::f64::consts::PI.sqrt();
    let (mut lo, mut hi) = (0.0, 2.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    0.5 * (lo + hi)
}

fn props(pc: PhaseChange, rho: f64, specific_heat: f64, conductivity: f64) -> Properties {
    Properties::new(
        &pc,
        rho,
        &ThermalProperties {
            specific_heat,
            conductivity,
            expansion: 0.0,
        },
    )
    .unwrap()
}

#[test]
fn the_properties_follow_the_material() {
    let mut pc = PhaseChange::range(300.0, 310.0, 2e5);
    pc.solid_density = Some(1100.0);
    pc.solid_specific_heat = Some(1500.0);
    pc.solid_conductivity = Some(0.6);
    let p = props(pc, 1000.0, 2000.0, 0.2);
    assert_eq!(p.latent, 100.0);
    assert!((p.capacity_ratio - 1100.0 * 1500.0 / 2e6).abs() < 1e-12);
    assert!((p.conductivity_ratio - 3.0).abs() < 1e-12);
    assert_eq!(
        p.mushy,
        fluidcraft_case::phase_change::AUTO_MUSHY_CONSTANT / 1000.0
    );
    assert_eq!(p.liquid_fraction(305.0), 0.5);
    assert_eq!(p.temperature_at(0.25), 302.5);
    // linearised in the mushy zone and where the temperature crossed; not where it is settled
    assert_eq!(
        (
            p.slope(0.0, 299.0),
            p.slope(0.5, 305.0),
            p.slope(1.0, 311.0)
        ),
        (0.0, 0.1, 0.0)
    );
    assert_eq!((p.slope(0.0, 301.0), p.slope(1.0, 309.0)), (0.1, 0.1));
    assert_eq!(p.sink(1.0), 0.0);
    assert!((p.conductivity(0.0) - 3.0).abs() < 1e-12 && p.conductivity(1.0) == 1.0);
    // a pure substance melts over the automatic range
    let q = props(PhaseChange::pure(273.15, 334_000.0), 1000.0, 4182.0, 0.6);
    assert!(
        (q.liquidus - q.solidus - fluidcraft_case::phase_change::AUTO_MELTING_RANGE).abs() < 1e-9
    );
}

/// A slab of a pure substance, solid at its melting point T_m, whose left face is held at
/// T_m + ΔT from t = 0 (one-phase Stefan problem), on `n` cells over 1 m with α = 1 m²/s. Returns
/// the melted thickness (liquid volume over the cross-section) and the exact one at a few
/// times, and the largest error of the liquid's temperature against the exact profile at the
/// end, relative to ΔT.
fn stefan(n: usize, stefan: f64, steps: usize, dt: f64) -> (Vec<(f64, f64)>, f64) {
    let (tm, dtw, alpha) = (300.0, 10.0, 1.0);
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [1.0, 0.05], 0.05)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "far", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [
        ("hot", FlowBc::Wall([0.0; 3])),
        ("far", FlowBc::Wall([0.0; 3])),
        ("bottom", FlowBc::Symmetry),
        ("top", FlowBc::Symmetry),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 1.0,
            ..Default::default()
        },
    )
    .unwrap();
    let mut spec = ScalarSpec::temperature(1.0, 1.0, tm).bc("hot", ScalarBc::Value(tm + dtw));
    spec.diffusivity = alpha;
    let t = s.add_scalar(spec).unwrap();
    // c = 1000 J/(kg·K): ℓ = L/c = ΔT/Ste
    let latent = 1000.0 * dtw / stefan;
    s.set_phase_change(
        t,
        props(PhaseChange::pure(tm, latent), 1000.0, 1000.0, 1000.0),
    )
    .unwrap();
    s.start_transient(dt, TimeScheme::Bdf2);
    let lambda = neumann_lambda(stefan);
    let area = 0.05 * 0.05;
    let mut fronts = vec![];
    for k in 1..=steps {
        let r = s.step(30, 1e-9);
        assert!(r.last.scalars.is_finite());
        if k % (steps / 4) == 0 {
            let time = s.transient.as_ref().unwrap().time;
            let melted = s.phase_change.as_ref().unwrap().liquid_volume(&s.m) / area;
            fronts.push((melted, 2.0 * lambda * (alpha * time).sqrt()));
        }
    }
    // the temperature of the liquid against T_w − ΔT erf(x/2√(αt))/erf(λ)
    let time = s.transient.as_ref().unwrap().time;
    let beta = s.phase_change.as_ref().unwrap().liquid_fraction();
    let cc = s.m.mesh.cell_centres();
    let tf = &s.scalars[t].field.cells;
    let mut worst: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        if beta[c] == 1.0 {
            let exact =
                tm + dtw - dtw * erf(cc[c][0] / (2.0 * (alpha * time).sqrt())) / erf(lambda);
            worst = worst.max((tf[c] - exact).abs() / dtw);
        }
    }
    (fronts, worst)
}

#[test]
fn stefan_melting_follows_neumanns_exact_solution() {
    // Ste = 0.1 (λ = 0.22): the front reaches about 0.5 m at t = 1.3 s
    let (fronts, worst) = stefan(50, 0.1, 128, 0.01);
    for (num, exact) in &fronts {
        println!(
            "front {num:.4} m, Neumann {exact:.4} m, error {:.2} %",
            100.0 * (num / exact - 1.0)
        );
    }
    println!(
        "largest temperature error in the liquid: {:.2} % of ΔT",
        100.0 * worst
    );
    for (num, exact) in &fronts {
        assert!(
            (num / exact - 1.0).abs() < 0.01,
            "front {num} against {exact}"
        );
    }
    assert!(worst < 0.02, "{worst}");
}

/// A closed, insulated box, half hot liquid and half cold solid, with a solid that stores and
/// conducts heat differently from the liquid; the heat it holds, sensible plus latent, after
/// every step relative to the start, as a share of the latent heat of the whole box.
fn closed_box(scheme: TimeScheme) -> Vec<f64> {
    let mesh = BlockMesh::new_2d(8, 8, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: 1e-2,
            ..Default::default()
        },
    )
    .unwrap();
    let mut spec = ScalarSpec::temperature(1e-2, 1.0, 300.0);
    spec.diffusivity = 0.1;
    let t = s.add_scalar(spec).unwrap();
    s.set_scalar(t, |x| if x[0] < 0.5 { 310.0 } else { 290.0 });
    let mut pc = PhaseChange::range(299.5, 300.5, 50_000.0);
    pc.solid_density = Some(700.0);
    pc.solid_conductivity = Some(3.0);
    let p = props(pc, 1000.0, 1000.0, 1.0);
    s.set_phase_change(t, p).unwrap();
    s.start_transient(0.05, scheme);
    let latent = p.latent * s.m.mesh.cell_volumes().iter().sum::<f64>();
    let e0 = s
        .phase_change
        .as_ref()
        .unwrap()
        .heat_content(&s.m, &s.scalars[t].field.cells);
    (0..12)
        .map(|_| {
            s.step(40, 1e-12);
            let e = s
                .phase_change
                .as_ref()
                .unwrap()
                .heat_content(&s.m, &s.scalars[t].field.cells);
            (e - e0) / latent
        })
        .collect()
}

#[test]
fn a_closed_box_keeps_its_heat_while_it_melts_and_freezes() {
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        let drift = closed_box(scheme);
        let worst = drift.iter().fold(0.0f64, |a, d| a.max(d.abs()));
        println!("{scheme:?}: largest change of the heat held, sensible plus latent: {worst:.2e} of the latent heat");
        assert!(worst < 1e-8, "{scheme:?}: {drift:?}");
    }
}

/// The buoyant cavity of the case tests: 12 × 12 cells, 0.1 m, hot wall 305 K and cold wall
/// 295 K, water-like but viscous. `pc`: the phase change of the fluid, if any.
fn cavity(pc: Option<Properties>, steps: usize) -> Simple {
    let mesh = BlockMesh::new_2d(12, 12, [0.0, 0.0], [0.1, 0.1], 0.01)
        .side(0, "hot", PatchKind::Wall)
        .side(1, "cold", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("hot", FlowBc::Wall([0.0; 3])),
        ("cold", FlowBc::Wall([0.0; 3])),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([0.0; 3])),
    ];
    let nu = 1e-4;
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            ..Default::default()
        },
    )
    .unwrap();
    let t = s
        .add_scalar(
            ScalarSpec::temperature(nu, 1.0, 300.0)
                .bc("hot", ScalarBc::Value(305.0))
                .bc("cold", ScalarBc::Value(295.0)),
        )
        .unwrap();
    s.set_buoyancy(Buoyancy {
        gravity: [0.0, -9.81, 0.0],
        terms: vec![BuoyancyTerm {
            scalar: t,
            beta: 2e-4,
            reference: 300.0,
        }],
    })
    .unwrap();
    if let Some(p) = pc {
        s.set_phase_change(t, p).unwrap();
    }
    s.start_transient(0.5, TimeScheme::Bdf2);
    for _ in 0..steps {
        s.step(20, 1e-9);
    }
    s
}

fn max_speed(s: &Simple) -> f64 {
    (0..s.m.n_cells())
        .map(|c| s.u[0].cells[c].hypot(s.u[1].cells[c]))
        .fold(0.0, f64::max)
}

#[test]
fn the_sink_holds_a_solid_still() {
    // the same cavity with a fluid that melts at 320 K: solid throughout, so it conducts only
    let p = props(PhaseChange::pure(320.0, 1e5), 1000.0, 4000.0, 0.6);
    let liquid = cavity(None, 4);
    let solid = cavity(Some(p), 4);
    let (ul, us) = (max_speed(&liquid), max_speed(&solid));
    // the speed at which the sink alone balances the largest buoyancy force g β ΔT/2
    let bound = 9.81 * 2e-4 * 5.0 / p.sink(0.0);
    println!("largest speed: liquid {ul:.3e} m/s, solid {us:.3e} m/s (sink against buoyancy {bound:.1e} m/s)");
    assert!(ul > 1e-4, "the liquid should move: {ul}");
    assert!(us < bound && us < 1e-5 * ul, "the solid should not: {us}");
    assert!(solid
        .phase_change
        .as_ref()
        .unwrap()
        .liquid_fraction()
        .iter()
        .all(|&b| b == 0.0));
}

#[test]
fn a_liquid_that_stays_liquid_runs_exactly_as_without_phase_change() {
    let plain = cavity(None, 3);
    // melts at 200 K: liquid throughout, with a solid that would conduct and store heat
    // differently
    let mut pc = PhaseChange::range(200.0, 201.0, 1e5);
    pc.solid_conductivity = Some(2.0);
    pc.solid_density = Some(1200.0);
    let liquid = cavity(Some(props(pc, 1000.0, 4000.0, 0.6)), 3);
    let bits = |s: &Simple| -> Vec<u64> {
        let mut v: Vec<u64> = vec![];
        for u in &s.u {
            v.extend(u.cells.iter().map(|x| x.to_bits()));
        }
        v.extend(s.p.cells.iter().map(|x| x.to_bits()));
        v.extend(s.scalars[0].field.cells.iter().map(|x| x.to_bits()));
        v.extend(s.flux.iter().map(|x| x.to_bits()));
        v
    };
    assert!(max_speed(&plain) > 0.0);
    assert!(
        bits(&plain) == bits(&liquid),
        "a liquid-only phase change changed the run"
    );
}
