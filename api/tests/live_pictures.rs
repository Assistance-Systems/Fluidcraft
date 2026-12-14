// SPDX-License-Identifier: AGPL-3.0-or-later
//! The run loop keeps chunks queued and draws live pictures as each scene's update setting says.

use fluidcraft::case::{Case, ObjectList, SceneKind, SceneUpdate, StopCriterion, StopKind, UpdateUnit};
use fluidcraft_api::run::{spawn, RunEvent, RunSpec};
use std::sync::{Arc, Mutex};

#[derive(Debug, PartialEq)]
enum Ev {
    Sample(usize),
    Pic(bool, bool),
    End,
}

#[test]
fn pictures_on_their_steps_cpu() {
    pictures_on_their_steps(false);
}

/// Same on the GPU when there is one (else the run falls back to the CPU).
#[test]
fn pictures_on_their_steps_gpu() {
    pictures_on_their_steps(true);
}

fn pictures_on_their_steps(gpu: bool) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-live-{gpu}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 25.0, 2)).unwrap();
    let mut case = Case::default();
    case.tunnel.stl = stl;
    case.tunnel.scale = 0.001;
    case.tunnel.cells = 5;
    let mut scenes = case.scenes.clone();
    for s in scenes.0.iter_mut() {
        match s.kind {
            SceneKind::VelocityHorizontal => s.update = SceneUpdate { every: 7.0, unit: UpdateUnit::Steps },
            SceneKind::VelocityVertical => s.update = SceneUpdate { every: 1000.0, unit: UpdateUnit::WallSeconds },
            _ => {}
        }
    }
    let stopping: ObjectList<StopCriterion> = [StopCriterion::new(StopKind::Steps { steps: 30 })].into_iter().collect();
    let spec = RunSpec { opts: case.tunnel_opts(), gpu, stopping, reports: case.reports.clone(), live_slices: true, scenes, live_fields: false, record: None, fv: None, resume: None, surface_part: None, budget: Default::default(), normalisation: Default::default() };
    let evs = Arc::new(Mutex::new(vec![]));
    let e2 = evs.clone();
    let tx = spawn(spec, move |e| {
        let v = match e {
            RunEvent::Sample { sample, .. } => Ev::Sample(sample.step),
            RunEvent::Slice { xy, xz } => Ev::Pic(xy.is_some(), xz.is_some()),
            RunEvent::Finished { .. } => Ev::End,
            RunEvent::Error(e) => panic!("{e}"),
            _ => return,
        };
        e2.lock().unwrap().push(v);
    });
    let t = std::time::Instant::now();
    while !evs.lock().unwrap().contains(&Ev::End) {
        // generous: debug builds of the solver are some 30 times slower than release
        assert!(t.elapsed().as_secs() < 600, "run did not finish: {:?}", evs.lock().unwrap().last());
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    drop(tx);
    let evs = evs.lock().unwrap();
    let steps: Vec<usize> = evs.iter().filter_map(|e| if let Ev::Sample(s) = e { Some(*s) } else { None }).collect();
    assert_eq!(*steps.last().unwrap(), 30, "{evs:?}");
    // every sample at a multiple of 7 comes right after a horizontal-plane picture
    for (i, e) in evs.iter().enumerate() {
        if let Ev::Sample(s) = e {
            let pic = i > 0 && matches!(evs[i - 1], Ev::Pic(true, _));
            assert_eq!(pic, s % 7 == 0, "step {s}: {evs:?}");
        }
    }
    // the vertical plane (every 1000 s of wall time) is only drawn at the end
    let xz = evs.iter().filter(|e| matches!(e, Ev::Pic(_, true))).count();
    assert_eq!(xz, 1, "{evs:?}");
    std::fs::remove_dir_all(&dir).ok();
}
