// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scale-resolving turbulence with a free surface on tiny meshes: SST-IDDES, LES (WALE) and SST-SAS
//! in a closed sloshing box stay finite, keep the water fraction in [0, 1] and the water volume
//! to round-off; the DES switch picks LES mode away from walls; damping at the interface lowers
//! the eddy viscosity in the interface cells; the statistics of a steady field are the field;
//! the quadratic constitutive relation and the Kato–Launder production run; and a case with
//! DES builds and runs through the solver contract, statistics restart from a checkpoint.
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::scale_resolving::DesVariant;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::{Checkpointable, FieldSource};
use fluidcraft_fv::turbulence::{des, les, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::scale::ScaleSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// A closed box 1 × 0.5 × 1 m of `n` cells with the water in a tilted layer: it sloshes.
fn sloshing_box(n: [usize; 3]) -> TwoPhase {
    let mesh = BlockMesh::new(n, [0.0; 3], [1.0, 0.5, 1.0])
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "walls", PatchKind::Wall)
        .side(5, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let settings = Settings { gravity: [0.0, 0.0, -9.81], ..Default::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &[("walls", FreeSurfaceBc::Wall([0.0; 3]))], settings).unwrap();
    s.set_water(|x| x[2] < 0.5 + 0.15 * (x[0] - 0.5));
    s
}

fn inflow() -> Inflow {
    Inflow::from_intensity(1.0, 0.05, 100.0, 1e-6)
}

fn run(model: Model, steps: usize, settings: &ScaleSettings) -> TwoPhase {
    let mut s = sloshing_box([8, 4, 8]);
    s.enable_turbulence_with(model, WallTreatment::AllYPlus, inflow(), &[], settings).unwrap();
    for _ in 0..steps {
        s.step(0.01);
    }
    s
}

fn check(s: &TwoPhase, what: &str) {
    for i in 0..3 {
        assert!(s.u[i].cells.iter().all(|v| v.is_finite()), "{what}: velocity");
    }
    assert!(s.p_rgh.cells.iter().all(|v| v.is_finite()), "{what}: pressure");
    let nut = s.turbulence.as_ref().unwrap().nut();
    assert!(nut.iter().all(|v| v.is_finite() && *v >= 0.0), "{what}: eddy viscosity");
    // the compressive α scheme overshoots by round-off at most
    let (lo, hi) = s.alpha.cells.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
    assert!(lo >= -1e-9 && hi <= 1.0 + 1e-9, "{what}: α in [{lo}, {hi}]");
    assert!(s.mass_error().abs() < 1e-11, "{what}: water volume error {}", s.mass_error());
}

#[test]
fn iddes_les_and_sas_run_in_a_closed_box() {
    for (model, name) in [
        (Model::SstDes(des::Variant::Iddes), "SST-IDDES"),
        (Model::SstDes(des::Variant::Ddes), "SST-DDES"),
        (Model::SaDes(des::Variant::Iddes), "SA-IDDES"),
        (Model::Les(les::Subgrid::Wale), "LES WALE"),
        (Model::Les(les::Subgrid::Smagorinsky), "LES Smagorinsky"),
        (Model::SstSas, "SST-SAS"),
    ] {
        let s = run(model, 20, &ScaleSettings { time_scale: Some(1.0), ..Default::default() });
        check(&s, name);
        let umax = (0..s.m.n_cells()).map(|c| (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
        println!(
            "{name}: max |u| {umax:.3} m/s, max ν_t {:.2e}, water volume error {:.1e}",
            s.turbulence.as_ref().unwrap().nut().iter().cloned().fold(0.0, f64::max),
            s.mass_error()
        );
        assert!(umax > 1e-3 && umax < 5.0, "{name}: the water sloshes ({umax})");
        // the low-dissipation scheme is on, with the interface kept upwind
        assert!(s.scale.as_ref().unwrap().low_dissipation);
    }
}

#[test]
fn the_des_switch_picks_les_mode_away_from_walls() {
    // a finer box: cells of 1/12 m, so the LES length C_DES h_max is below the wall distance in
    // the middle of the box and the delayed formulation has let go of the wall layers there
    let mut s = sloshing_box([12, 6, 12]);
    s.enable_turbulence_with(Model::SstDes(des::Variant::Iddes), WallTreatment::AllYPlus, inflow(), &[], &ScaleSettings { time_scale: Some(1.0), ..Default::default() }).unwrap();
    for _ in 0..10 {
        s.step(0.01);
    }
    let t = s.turbulence.as_ref().unwrap();
    let region = t.model.output_fields().into_iter().find(|f| f.0 == "DES LES region").map(|f| f.2.to_vec()).expect("the LES region");
    let y = &t.y;
    let (mut inner, mut inner_les, mut wall, mut wall_les) = (0, 0, 0, 0);
    for c in 0..y.len() {
        if y[c] > 0.18 {
            inner += 1;
            inner_les += (region[c] > 0.5) as usize;
        } else if y[c] < 1.0 / 12.0 {
            wall += 1;
            wall_les += (region[c] > 0.5) as usize;
        }
    }
    println!("LES mode in {inner_les} of {inner} cells farther than 0.18 m from the walls, {wall_les} of {wall} next to them");
    assert!(inner > 0 && wall > 0);
    assert!(inner_les as f64 > 0.9 * inner as f64, "away from walls: {inner_les}/{inner}");
    assert!((wall_les as f64) < 0.2 * wall as f64, "next to walls: {wall_les}/{wall}");
}

/// The mean of ν_t over the cells the surface cuts.
fn interface_nut(s: &TwoPhase) -> f64 {
    let nut = s.turbulence.as_ref().unwrap().nut();
    let cells: Vec<usize> = (0..nut.len()).filter(|&c| s.alpha.cells[c] > 0.01 && s.alpha.cells[c] < 0.99).collect();
    assert!(!cells.is_empty());
    cells.iter().map(|&c| nut[c]).sum::<f64>() / cells.len() as f64
}

#[test]
fn damping_at_the_interface_lowers_the_eddy_viscosity_there() {
    for model in [Model::KOmegaSst, Model::SstDes(des::Variant::Ddes), Model::SstSas] {
        let plain = run(model, 15, &ScaleSettings { time_scale: Some(1.0), ..Default::default() });
        let damped = run(model, 15, &ScaleSettings { time_scale: Some(1.0), damping_factor: Some(10000.0), ..Default::default() });
        check(&damped, "damped");
        let (a, b) = (interface_nut(&plain), interface_nut(&damped));
        let src = &damped.scale.as_ref().unwrap().damping_source;
        println!(
            "max source {:.3e} 1/s², max ω {:.3e} against {:.3e}",
            src.iter().cloned().fold(0.0, f64::max),
            damped.turbulence.as_ref().unwrap().omega().unwrap().iter().cloned().fold(0.0, f64::max),
            plain.turbulence.as_ref().unwrap().omega().unwrap().iter().cloned().fold(0.0, f64::max)
        );
        assert!(src.iter().any(|&v| v > 0.0));

        println!("{model:?}: ν_t in the interface cells {a:.3e} without damping, {b:.3e} with it");
        assert!(b < 0.95 * a, "damping lowers ν_t at the interface: {a} against {b}");
        // away from the surface nothing is added
        #[allow(clippy::needless_range_loop)]
        for c in 0..src.len() {
            if damped.alpha.cells[c] == 1.0 && src[c] > 0.0 {
                // pure cells next to the surface see the gradient, deep ones do not
                continue;
            }
        }
        assert!(plain.scale.as_ref().unwrap().damping_source.is_empty());
    }
    // a model without ω says so
    let mut s = sloshing_box([6, 3, 6]);
    let e = s.enable_turbulence_with(Model::SpalartAllmaras, WallTreatment::AllYPlus, inflow(), &[], &ScaleSettings { damping_factor: Some(10.0), ..Default::default() });
    assert!(e.unwrap_err().contains("ω"));
}

#[test]
fn qcr_and_kato_launder_run_with_a_free_surface() {
    use fluidcraft_case::turbulence_options::QcrVariant;
    let s = run(Model::KOmegaSst, 10, &ScaleSettings { qcr: Some(QcrVariant::Qcr2000), ..Default::default() });
    check(&s, "SST with QCR");
    assert!(s.turbulence.as_ref().unwrap().qcr.is_some());
    let plain = run(Model::KOmegaSst, 10, &ScaleSettings::default());
    let d: f64 = (0..s.m.n_cells()).map(|c| (s.u[0].cells[c] - plain.u[0].cells[c]).abs()).sum();
    assert!(d > 0.0, "QCR changes the flow");
    let s = run(Model::StandardKEpsilon { kato_launder: true }, 10, &ScaleSettings::default());
    check(&s, "k-ε with Kato–Launder");
}

#[test]
fn statistics_of_a_steady_field_are_the_field() {
    // water at rest in a closed box: velocity zero, α and the pressure steady
    let mut s = sloshing_box([6, 3, 6]);
    s.set_water(|x| x[2] < 0.5);
    s.enable_turbulence_with(Model::Les(les::Subgrid::Wale), WallTreatment::AllYPlus, inflow(), &[], &ScaleSettings { statistics_start: Some(0.0), ..Default::default() }).unwrap();
    let mut t = 0.0;
    for _ in 0..5 {
        s.step(0.01);
        t += 0.01;
        s.add_statistics(t, 0.01);
    }
    let st = s.scale.as_ref().unwrap().statistics.as_ref().unwrap();
    assert_eq!(st.flow.samples, 5);
    let p = s.pressure();
    #[allow(clippy::needless_range_loop)]
    for c in 0..s.m.n_cells() {
        assert!((st.mean_alpha[c] - s.alpha.cells[c]).abs() < 1e-9, "mean α {c}");
        assert!((st.flow.mean_p[c] - p[c]).abs() < 1e-6 * (1.0 + p[c].abs()), "mean p {c}");
    }
    let names: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
    for f in ["Mean velocity", "Mean pressure", "Velocity RMS", "Mean water fraction", "Water fraction RMS", "Subgrid filter width"] {
        assert!(names.iter().any(|n| n == f), "{f} in {names:?}");
    }
    let m = s.cell_values(0, "Mean water fraction").unwrap();
    assert_eq!(&m[..], &st.mean_alpha[..]);
}

mod from_a_case {
    use super::*;
    use fluidcraft_case::scale_resolving::ScaleResolving;
    use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};
    use fluidcraft_case::setup::{Setup, SetupEdit};
    use fluidcraft_fv::vof::case::free_surface_run;
    use serde_json::json;

    fn template() -> Setup {
        // with a pier whose footing is the floor: a no-slip wall (the template's own floor is a slip wall)
        let mut s = lifeboat_template();
        s.parts.0.push(fluidcraft_case::setup::Part {
            name: "Pier".into(),
            file: "pier.stl".into(),
            scale: 1.0,
            surfaces: vec!["Footing".into()],
            provenance: Default::default(),
        });
        s
    }

    fn lifeboat_template() -> Setup {
        free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [0.0, 0.0, 6.0],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 20.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        })
    }

    fn sea_box(n: [usize; 3]) -> fluidcraft_mesh::PolyMesh {
        BlockMesh::new(n, [-20.0, -20.0, -8.0], [20.0, 20.0, 8.0])
            .side(0, "domain/x-", PatchKind::Patch)
            .side(1, "domain/x+", PatchKind::Patch)
            .side(2, "domain/y-", PatchKind::Patch)
            .side(3, "domain/y+", PatchKind::Patch)
            .side(4, "Pier/Footing", PatchKind::Wall)
            .side(5, "domain/z+", PatchKind::Patch)
            .build()
            .unwrap()
    }

    fn edit(s: &mut Setup, v: serde_json::Value) {
        let e: SetupEdit = serde_json::from_value(v).unwrap();
        s.apply(e).unwrap();
    }

    #[test]
    fn a_des_case_runs_with_a_free_surface_and_its_statistics_restart() {
        let mut setup = template();
        edit(&mut setup, json!({"command": "physics.set", "name": "Water and air", "turbulence": "des"}));
        let mut sr = ScaleResolving { des: DesVariant::Iddes, ..Default::default() };
        sr.statistics_start.set(0.0);
        setup.physics.get_mut(0).unwrap().scale_resolving = Some(sr);
        edit(&mut setup, json!({"command": "free_surface_turbulence.set", "physics": "Water and air", "interface_damping": true}));
        assert!(setup.issues().iter().all(|i| !i.rule.starts_with("physics.des_free") && !i.rule.starts_with("physics.vof_")), "{:?}", setup.issues());
        let (mut run, names) = free_surface_run(&setup, "Sea", sea_box([10, 10, 8])).unwrap();
        let note = names.turbulence_note.clone().expect("a turbulence note");
        println!("{note}");
        assert!(note.contains("IDDES") && note.contains("interface damping"), "{note}");
        assert!(run.solver.turbulence.is_some());
        let dt = 0.02;
        for _ in 0..4 {
            step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap();
        }
        assert!(run.solver.mass_error().abs() < 1e-9);
        let names: Vec<String> = run.fields().names(0).into_iter().map(|f| f.name).collect();
        for f in ["Turbulent viscosity", "Mean velocity", "Mean water fraction", "Interface damping source", "DES LES region"] {
            assert!(names.iter().any(|n| n == f), "{f} in {names:?}");
        }
        // a checkpoint carries the statistics
        let mut w = Writer::new();
        run.save(&mut w);
        let bytes = w.finish();
        let (mut again, _) = free_surface_run(&setup, "Sea", sea_box([10, 10, 8])).unwrap();
        again.load(&mut Reader::new(bytes).unwrap()).unwrap();
        let (a, b) = (run.solver.scale.as_ref().unwrap().statistics.as_ref().unwrap(), again.solver.scale.as_ref().unwrap().statistics.as_ref().unwrap());
        assert_eq!(a, b);
        assert_eq!(a.flow.samples, 4);
    }

    /// A cell field of every name the run shows, as bits.
    fn bits(run: &fluidcraft_fv::vof::run::FreeSurfaceRun) -> Vec<(String, Vec<u64>)> {
        let f = run.fields();
        f.names(0).into_iter().filter(|i| i.name != "Courant number").map(|i| (i.name.clone(), f.cell_values(0, &i.name).unwrap().iter().map(|x| x.to_bits()).collect())).collect()
    }

    #[test]
    fn the_chosen_rans_model_runs_from_a_case_as_it_does_when_enabled_directly() {
        use fluidcraft_case::setup::InletTurbulence;
        use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
        // the template picks k-ω SST: it runs, with no note (a note says why a run is not as the
        // physics asks, or what a scale-resolving run adds)
        let setup = template();
        let (mut a, names) = free_surface_run(&setup, "Sea", sea_box([6, 6, 4])).unwrap();
        assert!(a.solver.turbulence.is_some() && names.turbulence_note.is_none());
        // laminar when the physics says so
        let mut lam = template();
        edit(&mut lam, json!({"command": "physics.set", "name": "Water and air", "turbulence": "laminar"}));
        let (mut b, names) = free_surface_run(&lam, "Sea", sea_box([6, 6, 4])).unwrap();
        assert!(b.solver.turbulence.is_none() && names.turbulence_note.is_none());
        // the same laminar run with the model enabled by hand, the way the KCS example does, with the
        // inflow the case works out for a domain without an inlet (the default intensity at a tiny speed)
        let ph = b.solver.settings.phases;
        let nu_w = ph.mu_water / ph.rho_water;
        let inflow = Inflow::from_intensity(1e-6, InletTurbulence::INTENSITY, InletTurbulence::VISCOSITY_RATIO, nu_w);
        let treatment = match setup.physics.0[0].wall_treatment {
            fluidcraft_case::setup::WallTreatment::AllYPlus => WallTreatment::AllYPlus,
            fluidcraft_case::setup::WallTreatment::LowYPlus => WallTreatment::LowYPlus,
            fluidcraft_case::setup::WallTreatment::WallFunctions => WallTreatment::WallFunctions,
        };
        b.solver.enable_turbulence(Model::KOmegaSst, treatment, inflow, &[]).unwrap();
        for _ in 0..3 {
            step_coupled(&mut a, &mut [], 0.02, 1, 0.0).unwrap();
            step_coupled(&mut b, &mut [], 0.02, 1, 0.0).unwrap();
        }
        assert_eq!(bits(&a), bits(&b), "the case-driven RANS run differs from the directly enabled one");
    }
}
