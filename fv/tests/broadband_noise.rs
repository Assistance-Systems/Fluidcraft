// SPDX-License-Identifier: AGPL-3.0-or-later
//! Broadband noise sources in a finite-volume run:
//!
//! * Proudman's acoustic power of a uniform turbulence field is the hand calculation in every
//!   cell, and its integral over the region is that times the volume;
//! * a turbulent channel radiates where it is turbulent and nothing where k = 0, and its walls
//!   radiate a boundary-layer power that follows the wall shear stress;
//! * the flow is the same with the noise sources as without them, bit for bit.

use fluidcraft_case::broadband::BroadbandNoise;
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A 2D channel 2 m long and 0.2 m high, `nx` × `ny` cells, walls above and below.
fn channel_mesh(nx: usize, ny: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [2.0, 0.2], 0.05)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

fn channel(turbulence: &str, speed: f64) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": turbulence,
                     "gravity": null, "initial": {"type": "uniform", "velocity": [speed, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap()
}

fn with_noise(mut s: Setup, b: BroadbandNoise) -> Setup {
    s.apply(SetupEdit::SetBroadbandNoise {
        physics: "Air".into(),
        broadband_noise: Some(b),
    })
    .unwrap();
    s
}

fn cells(s: &FvSolver, name: &str) -> Vec<f64> {
    s.cell_values(0, name)
        .unwrap_or_else(|| panic!("no field {name}"))
        .into_owned()
}

fn report(s: &FvSolver, q: ReportQuantity) -> (f64, String) {
    let got = s.sample(&[ReportSpec {
        id: "r".into(),
        quantity: q,
    }]);
    let x = got.first().expect("no sample");
    (x.value, x.unit.clone())
}

/// FNV-1a over the bits of the flow's velocity, pressure, fluxes, scalars and eddy viscosity.
fn fingerprint(s: &FvSolver) -> u64 {
    let f = &s.flow;
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &f.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&f.p.cells);
    eat(&f.p.boundary);
    eat(&f.flux);
    for t in &f.scalars {
        eat(&t.field.cells);
        eat(&t.field.boundary);
    }
    if let Some(t) = &f.turbulence {
        eat(t.nut());
    }
    h
}

#[test]
fn proudman_on_uniform_turbulence_is_the_hand_calculation() {
    // k = 6 m²/s² and ε = 50 m²/s³ everywhere (SST: ω = ε/(β* k)); air at 340 m/s, 1.2 kg/m³
    let b = BroadbandNoise {
        density: Some(1.2),
        sound_speed: Some(340.0),
        ..BroadbandNoise::default()
    };
    let mut s = FvSolver::new(
        &with_noise(channel("k_omega_sst", 10.0), b),
        "Channel",
        channel_mesh(10, 4),
    )
    .unwrap();
    {
        let t = s.flow.turbulence.as_mut().unwrap();
        let mut f = t.model.fields_mut();
        assert_eq!(f[0].name, "k");
        f[0].cells.iter_mut().for_each(|v| *v = 6.0);
        f[1].cells.iter_mut().for_each(|v| *v = 50.0 / (0.09 * 6.0));
    }
    s.sync_fields();
    let hand = 0.1 * 1.2 * 50.0 * (12f64.sqrt() / 340.0).powi(5);
    let p = cells(&s, "Acoustic power");
    for v in &p {
        assert!((v - hand).abs() < 1e-12 * hand, "{v} {hand}");
    }
    for l in cells(&s, "Acoustic power level") {
        assert!((l - 28.187).abs() < 1e-3, "{l}");
    }
    // the integral over the region: P V, V = 2 × 0.2 × 0.05 m³
    let (w, unit) = report(
        &s,
        ReportQuantity::VolumeIntegral {
            field: "Acoustic power".into(),
            zone: None,
            component: 0,
        },
    );
    assert_eq!(unit, "W");
    assert!((w - hand * 0.02).abs() < 1e-12 * hand, "{w}");
}

#[test]
fn a_channel_radiates_where_it_is_turbulent() {
    let mut s = FvSolver::new(
        &with_noise(channel("k_omega_sst", 10.0), BroadbandNoise::default()),
        "Channel",
        channel_mesh(30, 10),
    )
    .unwrap();
    for _ in 0..20 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let p = cells(&s, "Acoustic power");
    assert!(p.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(
        p.iter().any(|v| *v > 0.0),
        "no acoustic power in a turbulent channel"
    );
    // each cell is Proudman's formula of its k and ε
    let b = BroadbandNoise::default();
    let setup = channel("k_omega_sst", 10.0);
    let (rho0, a0) = b
        .medium(&setup, setup.physics.get(0).unwrap())
        .map(|(d, a)| (d.value, a.value))
        .unwrap();
    let k = cells(&s, "Turbulent kinetic energy");
    let e = cells(&s, "Turbulent dissipation rate");
    for c in 0..p.len() {
        let want = b.proudman_power(rho0, a0, k[c], e[c]);
        assert!(
            (p[c] - want).abs() <= 1e-12 * want.abs().max(1e-300),
            "cell {c}: {} {want}",
            p[c]
        );
    }
    // where the turbulence is gone, so is the noise
    {
        let t = s.flow.turbulence.as_mut().unwrap();
        let mut f = t.model.fields_mut();
        for v in f[0].cells.iter_mut().take(10) {
            *v = 0.0;
        }
    }
    s.sync_fields();
    let p = cells(&s, "Acoustic power");
    let l = cells(&s, "Acoustic power level");
    for c in 0..10 {
        assert_eq!(p[c], 0.0);
        assert_eq!(l[c], 0.0);
    }
    assert!(p[10..].iter().any(|v| *v > 0.0));
    // the walls: the boundary-layer power on every wall face, positive, in the wall cells for
    // scenes and nowhere else
    let faces = s
        .boundary_values(0, "Surface acoustic power")
        .unwrap()
        .into_owned();
    let ni = s.flow.m.n_internal();
    let mut on_walls = 0;
    for p in s.flow.m.mesh.patches() {
        for f in p.faces() {
            let v = faces[f - ni];
            if p.name == "bottom" || p.name == "top" {
                assert!(v > 0.0, "{} {v}", p.name);
                on_walls += 1;
            } else {
                assert!(v.is_nan());
            }
        }
    }
    assert_eq!(on_walls, 60);
    let wc = cells(&s, "Surface acoustic power");
    assert_eq!(wc.iter().filter(|v| !v.is_nan()).count(), 60);
    // reports: what the walls radiate, in W and per area
    let (w, unit) = report(
        &s,
        ReportQuantity::SurfaceAverage {
            field: "Acoustic power".into(),
            surface: "bottom".into(),
            component: 0,
        },
    );
    assert_eq!(unit, "W");
    let (i, unit) = report(
        &s,
        ReportQuantity::SurfaceAverage {
            field: "Surface acoustic power".into(),
            surface: "bottom".into(),
            component: 0,
        },
    );
    assert_eq!(unit, "W/m²");
    assert!(
        w > 0.0 && (w / (2.0 * 0.05) - i).abs() < 1e-9 * i,
        "{w} {i}"
    );
    // the run notes name both
    let notes = s.report_lines();
    assert!(
        notes
            .iter()
            .any(|n| n.contains("Proudman's formula") && n.contains(" W (")),
        "{notes:?}"
    );
    assert!(
        notes.iter().any(
            |n| n.contains("Boundary-layer (Curle) noise of the walls") && n.contains("bottom")
        ),
        "{notes:?}"
    );
}

#[test]
fn the_flow_is_the_same_with_the_noise_sources() {
    let run = |s: &Setup| {
        let mut f = FvSolver::new(s, "Channel", channel_mesh(30, 10)).unwrap();
        for _ in 0..10 {
            step_coupled(&mut f, &mut [], 1.0, 1, 0.0).unwrap();
        }
        f
    };
    let without = run(&channel("realizable_k_epsilon", 10.0));
    let with = run(&with_noise(
        channel("realizable_k_epsilon", 10.0),
        BroadbandNoise {
            compressibility_correction: true,
            ..BroadbandNoise::default()
        },
    ));
    assert_eq!(fingerprint(&without), fingerprint(&with));
    assert!(without.cell_values(0, "Acoustic power").is_none());
    assert!(with.cell_values(0, "Acoustic power").is_some());
    // a laminar flow (which the check refuses) has no turbulence to radiate: no fields, no crash
    let lam = run(&with_noise(
        channel("laminar", 0.1),
        BroadbandNoise::default(),
    ));
    assert!(lam.cell_values(0, "Acoustic power").is_none());
    assert!(lam.boundary_values(0, "Surface acoustic power").is_none());
}
