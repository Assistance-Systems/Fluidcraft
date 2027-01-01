// SPDX-License-Identifier: AGPL-3.0-or-later
//! The run loop keeps chunks queued and draws live pictures as each scene's update setting says;
//! how fast the computer is does not show in the results.

use fluidcraft::case::{Basis, Case, ObjectList, SceneKind, SceneUpdate, StopCriterion, StopKind, UpdateUnit};
use fluidcraft::tunnel::TunnelOpts;
use fluidcraft_api::run::{spawn, RunEvent, RunSpec};
use fluidcraft_case::setup::Domain;
use std::sync::{Arc, Mutex};

#[derive(Debug, PartialEq)]
enum Ev {
    /// The run got to this step, with a sample there or on the way to one.
    At(usize),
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
    let spec = RunSpec {
        opts: case.tunnel_opts(),
        gpu,
        stopping,
        reports: case.reports.clone(),
        live_slices: true,
        scenes,
        live_fields: false,
        record: None,
        fv: None,
        resume: None,
        earlier: None,
        surface_part: None,
        budget: Default::default(),
        normalisation: Default::default(),
    };
    let evs = Arc::new(Mutex::new(vec![]));
    let e2 = evs.clone();
    let tx = spawn(spec, move |e| {
        let v = match e {
            RunEvent::Sample { sample, .. } => Ev::At(sample.step),
            RunEvent::Steps { step, .. } => Ev::At(step),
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
    let steps: Vec<usize> = evs.iter().filter_map(|e| if let Ev::At(s) = e { Some(*s) } else { None }).collect();
    assert_eq!(*steps.last().unwrap(), 30, "{evs:?}");
    // every multiple of 7 is reached right after a horizontal-plane picture
    for (i, e) in evs.iter().enumerate() {
        if let Ev::At(s) = e {
            let pic = i > 0 && matches!(evs[i - 1], Ev::Pic(true, _));
            assert_eq!(pic, s % 7 == 0, "step {s}: {evs:?}");
        }
    }
    // the vertical plane (every 1000 s of wall time) is only drawn at the end
    let xz = evs.iter().filter(|e| matches!(e, Ev::Pic(_, true))).count();
    assert_eq!(xz, 1, "{evs:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The same case on a computer that is busy with other things and gets less far in a tenth of a
/// second: the same samples at the same steps, and it has settled and ends at the same one. The
/// samples were as long as the computer was fast, so the averages, and when a case had settled,
/// changed from run to run.
#[test]
fn a_busy_computer_gives_the_same_results() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-busy-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 25.0, 2)).unwrap();
    let mut case = Case::default();
    (case.tunnel.stl, case.tunnel.scale, case.tunnel.cells) = (stl, 0.001, 6);
    // met as soon as there are six samples, whatever they are
    let settled = StopKind::StandardDeviation { report: "Drag coefficient".into(), samples: 6, below: 1e6, relative: true, start: 0.0, basis: Basis::Time };
    let stopping: ObjectList<StopCriterion> = [StopCriterion::new(settled), StopCriterion::new(StopKind::Steps { steps: 1000 })].into_iter().collect();
    // a small tunnel, so that a tenth of a second is many samples
    let small = Domain::part_lengths([1.5, 2.5, 1.0, 1.0, 1.0, 1.0]);
    let run = |busy: bool| {
        let spec = RunSpec {
            opts: TunnelOpts { domain: Some(small.clone()), ..case.tunnel_opts() },
            gpu: false,
            stopping: stopping.clone(),
            reports: case.reports.clone(),
            live_slices: false,
            scenes: case.scenes.clone(),
            live_fields: false,
            record: None,
            fv: None,
            resume: None,
            earlier: None,
            surface_part: None,
            budget: Default::default(),
            normalisation: Default::default(),
        };
        let (tell, told) = std::sync::mpsc::channel();
        let tx = spawn(spec, move |e| match e {
            RunEvent::Sample { sample, .. } => {
                if busy && sample.step < 100 {
                    std::thread::sleep(std::time::Duration::from_millis(30));
                }
                let _ = tell.send(Ok((sample.step, sample.force, sample.moment)));
            }
            RunEvent::Finished { reason, .. } => {
                let _ = tell.send(Err(reason));
            }
            RunEvent::Error(e) => panic!("{e}"),
            _ => {}
        });
        let mut samples = vec![];
        let reason = loop {
            // generous: debug builds of the solver are some 30 times slower than release
            match told.recv_timeout(std::time::Duration::from_secs(600)).unwrap() {
                Ok(s) => samples.push(s),
                Err(reason) => break reason,
            }
        };
        drop(tx);
        (samples, reason)
    };
    let (samples, reason) = run(false);
    println!("{} samples to step {}: {reason}", samples.len(), samples.last().unwrap().0);
    // the seventh is under way when the sixth is in
    assert!(samples.len() == 7 && samples.last().unwrap().0 < 1000, "{} samples, {reason}", samples.len());
    assert!(samples.windows(3).all(|w| w[2].0 - w[1].0 == w[1].0 - w[0].0), "{samples:?}");
    let busy = run(true);
    assert_eq!(busy.1, reason);
    assert_eq!(busy.0, samples);
    std::fs::remove_dir_all(&dir).ok();
}
