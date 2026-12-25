// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rough walls in the finite-volume solver, set up in a case and run on small meshes.
//!
//! * A plane channel closed by a periodic pair and driven at a bulk velocity, its walls fully
//!   rough (k_s⁺ > 90) and its first cells in the log layer (wall functions): at convergence the
//!   wall cells' speed and the wall shear follow the rough-wall law the solver uses, which in
//!   the log layer is Nikuradse's fully rough u⁺ = ln(y/k_s)/κ + 8.5 (Nikuradse 1933;
//!   Schlichting & Gersten, Boundary-Layer Theory, ch. 17). The friction factor is close to
//!   Colebrook's (1939) at the hydraulic diameter 2H. For every RANS model.
//! * Sand so fine that the walls stay hydraulically smooth (k_s⁺ < 2.25) changes nothing: the
//!   fields are the smooth walls', bit for bit.
//! * An atmospheric boundary layer over ground of the inlet's roughness length keeps its
//!   profile along an empty domain (horizontal homogeneity, Richards & Hoxey 1993; Blocken,
//!   Stathopoulos & Carmeliet 2007); over smooth ground it does not.

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::roughness::{colebrook_friction_factor, WallRoughness, KAPPA};
use fluidcraft_case::setup::{
    material, templates::wind_tunnel, BoundaryKind, Initial, Material, Setup, SetupEdit, SetupKind,
    Time, Turbulence, WallTreatment,
};
use fluidcraft_case::solver::Solver;
use fluidcraft_case::Provenance;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::rough;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;

const RHO: f64 = 1.0;
const NU: f64 = 1e-5;
/// Channel height, m.
const H: f64 = 1.0;

/// A steady channel of height H between two no-slip walls (`domain/y-`, `domain/y+`) closed by
/// a periodic pair along x and driven at 1 m/s, with `model` and `treatment`, the walls rough
/// with `roughness`.
fn channel_case(
    model: Turbulence,
    treatment: WallTreatment,
    roughness: Option<WallRoughness>,
) -> Setup {
    let fluid = Material {
        name: "Fluid".into(),
        density: RHO,
        viscosity: RHO * NU,
        provenance: Provenance::User,
        ..material("Water").unwrap()
    };
    let mut s = wind_tunnel("none.stl".into(), 1.0, 1.0, fluid);
    let c = &mut s.physics.0[0];
    c.turbulence = model;
    c.wall_treatment = treatment;
    c.time = Time::Steady;
    c.initial = Initial::Uniform {
        velocity: [1.0, 0.0, 0.0],
    };
    for b in ["Inlet", "Outlet"] {
        s.apply(SetupEdit::Delete {
            kind: SetupKind::Boundary,
            name: b.into(),
            region: Some("Tunnel".into()),
        })
        .unwrap();
    }
    let walls = Some(vec!["domain/y-".to_string(), "domain/y+".to_string()]);
    s.apply(SetupEdit::SetBoundary {
        region: "Tunnel".into(),
        name: "Tunnel sides".into(),
        kind: Some(BoundaryKind::Wall { slip: false }),
        surfaces: walls,
        damping: None,
    })
    .unwrap();
    let b = fluidcraft_case::setup::Boundary {
        surfaces: vec!["domain/z-".into(), "domain/z+".into()],
        kind: BoundaryKind::Symmetry,
        ..fluidcraft_case::setup::Boundary::default_wall("Other sides")
    };
    s.apply(SetupEdit::AddBoundary {
        region: "Tunnel".into(),
        boundary: b,
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryRoughness {
        region: "Tunnel".into(),
        name: "Tunnel sides".into(),
        roughness,
    })
    .unwrap();
    let mut pair = PeriodicPair::translation("Channel", &["domain/x-"], &["domain/x+"]);
    pair.drive = Some(FlowDrive::BulkVelocity { velocity: 1.0 });
    s.apply(SetupEdit::AddPeriodic {
        region: "Tunnel".into(),
        pair,
    })
    .unwrap();
    s
}

/// A 2D channel of length 0.5 and height H, `ny` cells across.
fn channel_mesh(ny: usize) -> PolyMesh {
    BlockMesh::new_2d(2, ny, [0.0, 0.0], [0.5, H], 0.1)
        .side(0, "domain/x-", PatchKind::Patch)
        .side(1, "domain/x+", PatchKind::Patch)
        .side(2, "domain/y-", PatchKind::Wall)
        .side(3, "domain/y+", PatchKind::Wall)
        .build()
        .unwrap()
}

fn step(s: &mut FvSolver) -> f64 {
    s.begin_step(1.0).unwrap();
    let r = s.outer_iter(&[]).unwrap();
    s.end_step().unwrap();
    r.residuals.iter().find(|r| r.field == "Ux").unwrap().value
}

fn source(s: &FvSolver, label: &str) -> f64 {
    s.flow
        .source_report()
        .iter()
        .find(|r| r.1.starts_with(label))
        .map(|r| r.2)
        .unwrap()
}

/// The fully rough channel: k_s = 0.02 H, Re_b = U_b H/ν = 10⁵, k_s⁺ ≈ 130 with the first
/// cell centre at y⁺ ≈ 160.
#[test]
fn a_fully_rough_channel_follows_the_rough_wall_law() {
    let ks = 0.02 * H;
    let r = WallRoughness::sand_grain(ks);
    for model in [
        Turbulence::KOmegaSst,
        Turbulence::SpalartAllmaras,
        Turbulence::KOmega,
        Turbulence::RealizableKEpsilon,
    ] {
        let setup = channel_case(model, WallTreatment::WallFunctions, Some(r));
        assert!(
            setup.issues().iter().all(|i| !i.is_error()),
            "{:?}",
            setup.issues()
        );
        let mut s = FvSolver::new(&setup, "Tunnel", channel_mesh(20)).unwrap();
        let mut it = 0;
        while it < 4000 {
            let ux = step(&mut s);
            it += 1;
            if it > 50 && ux < 1e-8 && (source(&s, "bulk velocity") - 1.0).abs() < 1e-6 {
                break;
            }
        }
        let f = &s.flow;
        let t = f.turbulence.as_ref().unwrap();
        let w = &t.wall;
        assert!(w.has_roughness() && (0..w.faces.len()).all(|i| w.is_rough(i)));
        // the wall shear balances the pressure drop: 2 τ_w = H dp/dx
        let drop = -source(&s, "pressure gradient");
        let tau = w.u_tau.iter().map(|u| RHO * u * u).sum::<f64>() / w.u_tau.len() as f64;
        assert!(
            (2.0 * tau / (H * drop) - 1.0).abs() < 1e-3,
            "{model:?}: τ_w {tau} Pa, drop {drop} Pa/m after {it} iterations"
        );
        let law = w.law.clone();
        for i in 0..w.faces.len() {
            let (ut, d, up) = (w.u_tau[i], w.faces[i].d, w.u_t[i] / w.u_tau[i]);
            // fully rough, and the wall cell in the log layer
            let ks_plus = w.roughness_reynolds(i, NU).unwrap();
            assert!(
                ks_plus > 90.0 && d * ut / NU > 50.0,
                "{model:?}: k_s+ {ks_plus}, y+ {}",
                d * ut / NU
            );
            // the wall cell's speed is the rough law's at its u_τ
            let want = rough::u_plus(&*law, &r, d * ut / NU, ut, NU);
            assert!(
                (up / want - 1.0).abs() < 1e-8,
                "{model:?}: u+ {up} against the law's {want}"
            );
            // which is Nikuradse's fully rough log law from the virtual origin
            let nikuradse = ((d + w.origin(i)) / ks).ln() / KAPPA + 8.5;
            assert!(
                (up / nikuradse - 1.0).abs() < 0.02,
                "{model:?}: u+ {up} against {nikuradse}"
            );
            // the virtual origin: about 0.03–0.1 k_s
            assert!(
                w.origin(i) > 0.03 * ks && w.origin(i) < 0.1 * ks,
                "{model:?}: y₀ {}",
                w.origin(i)
            );
        }
        // the friction factor λ = 8 τ_w/(ρ U_b²) against Colebrook's at D_h = 2H
        let lambda = 8.0 * tau / RHO;
        let colebrook = colebrook_friction_factor(2.0 * H / NU, ks / (2.0 * H));
        assert!(
            (lambda / colebrook - 1.0).abs() < 0.2,
            "{model:?}: λ {lambda} against Colebrook's {colebrook}"
        );
        let (k_lo, k_hi) = w.roughness_reynolds_range(NU).unwrap();
        // scenes show k_s⁺ on the walls
        s.sync_fields();
        let fields = s.fields();
        let kp = fields
            .boundary_values(0, "Roughness Reynolds number")
            .expect("k_s+ field");
        assert!(
            kp.iter().filter(|v| v.is_finite()).all(|v| *v > 90.0)
                && kp.iter().any(|v| v.is_finite())
        );
        eprintln!("{model:?}: λ {lambda:.5} (Colebrook {colebrook:.5}), k_s+ {k_lo:.0}–{k_hi:.0}, {it} iterations");
    }
}

/// Smooth walls and walls of hydraulically smooth sand give the same fields, bit for bit.
#[test]
fn hydraulically_smooth_sand_changes_nothing() {
    for model in [
        Turbulence::KOmegaSst,
        Turbulence::SpalartAllmaras,
        Turbulence::KOmega,
        Turbulence::RealizableKEpsilon,
    ] {
        let run = |roughness: Option<WallRoughness>| {
            let mut s = FvSolver::new(
                &channel_case(model, WallTreatment::AllYPlus, roughness),
                "Tunnel",
                channel_mesh(12),
            )
            .unwrap();
            for _ in 0..40 {
                step(&mut s);
            }
            let f = &s.flow;
            let mut v: Vec<f64> = f.u[0].cells.clone();
            v.extend(f.u[1].cells.iter());
            v.extend(f.p.cells.iter());
            v.extend(f.turbulence.as_ref().unwrap().nut().iter());
            (v, f.turbulence.as_ref().unwrap().wall.has_roughness())
        };
        let (smooth, none) = run(None);
        let (sand, some) = run(Some(WallRoughness::sand_grain(1e-9)));
        assert!(!none && some);
        assert!(
            smooth
                .iter()
                .zip(&sand)
                .all(|(a, b)| a.to_bits() == b.to_bits()),
            "{model:?}: the fields differ"
        );
    }
}

/// An atmospheric boundary layer (z₀ = 0.1 m, 10 m/s at 10 m) over 1 km of empty ground, 200 m
/// high, with k-ω SST: over ground of the same roughness length the speed stays within a few
/// per cent of the inlet's up to 100 m; over smooth ground it grows near the ground.
#[test]
fn the_wind_profile_stays_over_ground_of_its_roughness() {
    let z0 = 0.1;
    let setup = |ground: serde_json::Value| -> Setup {
        let mut wall = json!({"name": "Ground", "surfaces": ["ground"], "type": "wall"});
        if !ground.is_null() {
            wall["roughness"] = ground;
        }
        serde_json::from_value(json!({
            "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
            "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                         "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus", "gravity": null,
                         "initial": {"type": "uniform", "velocity": [10.0, 0.0, 0.0]}}],
            "regions": [{"name": "Land", "physics": "Air",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 0.0},
                         "boundaries": [
                            {"name": "Wind", "surfaces": ["inlet"], "type": "inlet", "speed": 10.0, "direction": [1.0, 0.0, 0.0],
                             "wind": {"reference_height": 10.0, "roughness_length": z0}},
                            {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                            {"name": "Sides", "surfaces": ["sides", "top"], "type": "wall", "slip": true},
                            wall]}]
        }))
        .unwrap()
    };
    let mesh = || {
        BlockMesh::new([10, 1, 16], [0.0, 0.0, 0.0], [1000.0, 10.0, 200.0])
            .grading([1.0, 1.0, 20.0])
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "sides", PatchKind::Patch)
            .side(3, "sides", PatchKind::Patch)
            .side(4, "ground", PatchKind::Wall)
            .side(5, "top", PatchKind::Patch)
            .build()
            .unwrap()
    };
    let profile = fluidcraft_case::wind::WindProfile {
        reference_height: 10.0,
        roughness_length: z0,
        ground: Some(0.0),
        gusts: None,
    };
    // the largest departure from the inlet profile at the last column of cells, up to 100 m
    let departure = |ground: serde_json::Value| {
        let mut s = FvSolver::new(&setup(ground), "Land", mesh()).unwrap();
        for _ in 0..600 {
            step(&mut s);
        }
        let f = &s.flow;
        let xc = f.m.mesh.cell_centres();
        let x_last = xc.iter().map(|c| c[0]).fold(0.0, f64::max);
        let mut worst = 0.0f64;
        for (c, x) in xc.iter().enumerate() {
            if (x[0] - x_last).abs() < 1e-6 && x[2] < 100.0 {
                let want = profile.speed(10.0, x[2]);
                worst = worst.max((f.u[0].cells[c] / want - 1.0).abs());
            }
        }
        worst
    };
    let rough = departure(json!({"type": "roughness_length", "length": z0}));
    assert!(
        rough < 0.05,
        "over rough ground the speed departs by {:.1} % from the inlet's",
        100.0 * rough
    );
    let smooth = departure(serde_json::Value::Null);
    assert!(
        smooth > 2.0 * rough,
        "smooth ground: {:.1} %, rough: {:.1} %",
        100.0 * smooth,
        100.0 * rough
    );
    eprintln!(
        "departure from the inlet profile: rough ground {:.2} %, smooth ground {:.2} %",
        100.0 * rough,
        100.0 * smooth
    );
}
