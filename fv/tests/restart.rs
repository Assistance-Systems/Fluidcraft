// SPDX-License-Identifier: AGPL-3.0-or-later
//! Restart files of free-surface runs: a run saved, stopped and continued from the file gives
//! the same numbers, bit for bit, as the run that was never stopped. With turbulence (k-ω SST
//! with the all-y+ wall law), a mesh moving with a free 6-DOF body and implicit fluid–body
//! coupling (Aitken), as the KCS and lifeboat runs use.

use fluidcraft_case::motion::{MotionModel, RigidBodyState};
use fluidcraft_case::restart::{self, RestartDir};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::Checkpointable;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_motion::{v3, CouplingSettings, Dofs, Kinematics, Mat3, SixDof};

fn tank(turbulent: bool) -> TwoPhase {
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.4, 0.2], 0.4 / 24.0)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    // a dam break, so the flow is far from steady when the run is saved
    s.set_water(|x| x[0] < 0.12 && x[1] < 0.14);
    if turbulent {
        s.enable_turbulence(
            Model::KOmegaSst,
            WallTreatment::AllYPlus,
            Inflow::from_intensity(0.5, 0.05, 10.0, 1e-6),
            &[],
        )
        .unwrap();
    }
    s
}

/// The tank on springs-free rails: a body that heaves and sways with the fluid's load, and the
/// whole mesh following it.
fn moving(turbulent: bool) -> (FreeSurfaceRun, SixDof) {
    let run = FreeSurfaceRun::new(tank(turbulent), TimeStepControl::default())
        .with_whole_domain_motion(RigidBodyState::default(), vec!["walls".into()]);
    let mass = 5.0;
    let start = Kinematics {
        vel: v3(0.02, 0.0, 0.0),
        ..RigidBodyState::default().into()
    };
    let body = SixDof::new(mass, Mat3::diag(v3(mass, mass, mass)), start)
        .with_gravity(v3(0.0, 0.0, 0.0))
        .with_dofs(Dofs {
            surge: true,
            sway: true,
            ..Dofs::NONE
        })
        .with_coupling(CouplingSettings::default());
    (run, body)
}

fn step(run: &mut FreeSurfaceRun, body: &mut SixDof) {
    let dt = run.max_dt().unwrap();
    step_coupled(run, &mut [body as &mut dyn MotionModel], dt, 6, 1e-9).unwrap();
}

/// Everything that must agree after the restart.
fn state(run: &FreeSurfaceRun, body: &SixDof) -> Vec<f64> {
    let s = &run.solver;
    let mut v = vec![s.time, run.dt.value, s.mass_error()];
    v.extend(&s.alpha.cells);
    v.extend(&s.p_rgh.cells);
    for u in &s.u {
        v.extend(&u.cells);
    }
    v.extend(&s.flux);
    v.extend(s.m.mesh.points().iter().flatten());
    if let Some(t) = &s.turbulence {
        v.extend(t.nut());
        for f in t.model.fields() {
            v.extend(&f.cells);
        }
    }
    let k = body.committed();
    v.extend([k.pos.x, k.pos.y, k.vel.x, k.vel.y]);
    v
}

fn first_difference(a: &[f64], b: &[f64]) -> Option<(usize, f64, f64)> {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .enumerate()
        .find(|(_, (x, y))| x.to_bits() != y.to_bits())
        .map(|(i, (x, y))| (i, *x, *y))
}

#[test]
fn a_moving_turbulent_run_continues_bit_for_bit_from_its_restart_file() {
    for turbulent in [false, true] {
        let (mut a, mut body_a) = moving(turbulent);
        for _ in 0..12 {
            step(&mut a, &mut body_a);
        }
        let dir = RestartDir::new(
            std::env::temp_dir().join(format!("fc-vof-restart-{turbulent}-{}", std::process::id())),
            2,
        );
        let mut w = restart::writer(12, a.time());
        w.object("flow", &a);
        w.object("body", &body_a);
        dir.save(12, w).unwrap();
        for _ in 0..10 {
            step(&mut a, &mut body_a);
        }

        let (mut b, mut body_b) = moving(turbulent);
        let (info, mut r, _) = dir.latest().unwrap();
        assert_eq!(info.step, 12);
        r.object("flow", &mut b).unwrap();
        r.object("body", &mut body_b).unwrap();
        assert_eq!(b.time(), info.time);
        for _ in 0..10 {
            step(&mut b, &mut body_b);
        }
        let (sa, sb) = (state(&a, &body_a), state(&b, &body_b));
        assert!(
            first_difference(&sa, &sb).is_none(),
            "turbulent {turbulent}: first difference (index, uninterrupted, restarted) {:?}",
            first_difference(&sa, &sb)
        );
        assert!(body_a.committed().pos.x.abs() > 1e-5, "the body moved");
        let _ = std::fs::remove_dir_all(&dir.dir);
    }
}

#[test]
fn a_restart_file_of_another_run_is_refused_in_plain_words() {
    let (mut a, mut body) = moving(false);
    step(&mut a, &mut body);
    let mut w = fluidcraft_case::Writer::new();
    a.save(&mut w);
    let bytes = w.finish();
    // fixed mesh instead of a moving one
    let mut fixed = FreeSurfaceRun::new(tank(false), TimeStepControl::default());
    let e = fixed
        .load(&mut fluidcraft_case::Reader::new(bytes).unwrap())
        .unwrap_err();
    assert!(e.to_string().contains("fixed mesh"), "{e}");
    // another mesh
    let mesh = BlockMesh::new_2d(12, 6, [0.0, 0.0], [0.4, 0.2], 0.4 / 12.0)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut other = FreeSurfaceRun::new(
        TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap(),
        TimeStepControl::default(),
    );
    let mut w = fluidcraft_case::Writer::new();
    FreeSurfaceRun::new(tank(false), TimeStepControl::default()).save(&mut w);
    let e = other
        .load(&mut fluidcraft_case::Reader::new(w.finish()).unwrap())
        .unwrap_err();
    assert!(e.to_string().contains("cells"), "{e}");
}
