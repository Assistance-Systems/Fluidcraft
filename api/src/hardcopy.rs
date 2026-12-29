// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pictures saved as a case runs ("Save a picture every"; STAR-CCM+: a scene's hardcopy update;
//! Fluent: a solution animation written as pictures). A field scene with a [`Hardcopy`] gets a
//! PNG file in the run's folder every so many steps or seconds of simulated time,
//! `pictures/<scene>/<step>.png`, drawn on the CPU as `scene.render` draws it, from the fields of
//! that step and with the scene's stored view. A thread of its own draws them, so the solver goes
//! on meanwhile; the run's manifest lists each picture once it is written.

use crate::run::RunEvent;
use fluidcraft::case::{Case, ObjectList, Scene, SceneKind};
use fluidcraft_case::results::{FieldSaves, PictureEntry, RunWriter};
use fluidcraft_case::scene::{DerivedPart, FieldFunction, FieldScene, Hardcopy};
use fluidcraft_post::scene::Geometry;
use fluidcraft_post::FieldSet;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;

/// Moments waiting to be drawn at most. Beyond them a moment is left out rather than holding
/// the solver up, and the output window says so.
const QUEUE: usize = 3;

/// One moment to draw: the fields of a step and the scenes due then.
struct Job {
    set: Arc<FieldSet>,
    scenes: Vec<(String, FieldScene, Hardcopy)>,
}

/// What drawing a moment gave: the pictures written, and what the output window is to know.
struct Done {
    pictures: Vec<PictureEntry>,
    notes: Vec<String>,
}

/// What the pictures are drawn with besides the fields: the case's field functions, its parts and
/// its derived parts, as they are when the run starts.
struct Look {
    functions: Vec<FieldFunction>,
    geometry: Vec<Geometry>,
    parts: Vec<DerivedPart>,
    meshes: Vec<Geometry>,
}

impl Look {
    fn of(case: &Case) -> Look {
        Look { functions: crate::scenes::functions(case), geometry: crate::scenes::part_geometry(case), parts: crate::scenes::derived_parts(case), meshes: crate::scenes::part_meshes(case) }
    }
}

/// A field scene that saves pictures, and when its next one is due.
struct Timed {
    name: String,
    scene: FieldScene,
    hardcopy: Hardcopy,
    clock: FieldSaves,
}

/// The pictures of a run's scenes: when each is due, and the thread that draws them.
pub struct Pictures {
    case: Arc<Case>,
    dir: PathBuf,
    timed: Vec<Timed>,
    /// The drawing thread (made when the first picture is due): moments to it, results back.
    worker: Option<(Sender<Job>, Receiver<Done>)>,
    /// Moments sent to the drawing thread and not drawn yet.
    pending: usize,
    /// Moments left out because the drawing fell behind.
    skipped: usize,
    /// What the output window was told already.
    told: Vec<String>,
}

impl Pictures {
    /// The pictures of `case`'s field scenes for the run whose folder is `dir`, counted from
    /// step `step` at time `time` (where the run starts or continues).
    pub fn new(case: Arc<Case>, dir: &Path, step: u64, time: f64) -> Pictures {
        let scenes = case.scenes.clone();
        let mut p = Pictures { case, dir: dir.to_path_buf(), timed: vec![], worker: None, pending: 0, skipped: 0, told: vec![] };
        p.set_scenes(&scenes, step, time);
        p
    }

    /// The scenes as they are now (they may change while the case runs): a scene saving pictures
    /// as before keeps counting; one set anew counts from step `step` at time `time`.
    pub fn set_scenes(&mut self, scenes: &ObjectList<Scene>, step: u64, time: f64) {
        let mut old = std::mem::take(&mut self.timed);
        for s in scenes.iter() {
            let SceneKind::Field(f) = &s.kind else { continue };
            let Some(h) = f.hardcopy.filter(|h| h.every > 0.0 && h.every.is_finite()) else { continue };
            let clock = match old.iter().position(|t| t.name == s.name && t.hardcopy == h) {
                Some(i) => old.swap_remove(i).clock,
                None => FieldSaves::new(h.interval(), step, time),
            };
            self.timed.push(Timed { name: s.name.clone(), scene: f.clone(), hardcopy: h, clock });
        }
    }

    /// Whether a picture is due after step `step`, at time `time`.
    pub fn due(&self, step: u64, time: f64) -> bool {
        self.timed.iter().any(|t| t.clock.due(step, time))
    }

    /// How many steps of `dt` it is from `step`, at time `time`, to the one after which the next
    /// picture is due ([`FieldSaves::due_in`]).
    pub fn due_in(&self, step: u64, time: f64, dt: f64) -> Option<u64> {
        self.timed.iter().filter_map(|t| t.clock.due_in(step, time, dt)).min()
    }

    /// Draw the pictures due now from `set`, the fields after step `set.step`: they are handed to
    /// the drawing thread, and [`Pictures::collect`] lists them once they are written.
    pub fn take(&mut self, set: Arc<FieldSet>, sink: &dyn Fn(RunEvent)) {
        let (step, time) = (set.step, set.time);
        let mut scenes = vec![];
        for t in self.timed.iter_mut().filter(|t| t.clock.due(step, time)) {
            t.clock.saved(step, time);
            scenes.push((t.name.clone(), t.scene.clone(), t.hardcopy));
        }
        if scenes.is_empty() {
            return;
        }
        if self.pending >= QUEUE {
            self.skipped += 1;
            if self.skipped == 1 {
                sink(RunEvent::Note(format!(
                    "pictures: drawing them takes longer than the run between them, so the pictures of step {step} were left out; save them less often (the scene's Save a picture every)"
                )));
            }
            return;
        }
        let (tx, _) = self.worker.get_or_insert_with(|| spawn(self.case.clone(), self.dir.clone()));
        if tx.send(Job { set, scenes }).is_ok() {
            self.pending += 1;
        } else {
            self.worker = None;
            self.pending = 0;
            sink(RunEvent::Note("pictures: the thread that draws them stopped; no more pictures are saved in this stretch of the run".into()));
        }
    }

    /// List the pictures written since the last call in the run's manifest, and tell the output
    /// window what went wrong (once each).
    pub fn collect(&mut self, w: &mut RunWriter, sink: &dyn Fn(RunEvent)) {
        let mut done = vec![];
        if let Some((_, rx)) = &self.worker {
            while let Ok(d) = rx.try_recv() {
                done.push(d);
            }
        }
        for d in done {
            self.record(d, w, sink);
        }
    }

    /// Wait for the pictures still being drawn and list them: at the end of a run, or of a
    /// stretch of it.
    pub fn flush(&mut self, w: &mut RunWriter, sink: &dyn Fn(RunEvent)) {
        while self.pending > 0 {
            let Some(d) = self.worker.as_ref().and_then(|(_, rx)| rx.recv().ok()) else {
                (self.worker, self.pending) = (None, 0);
                break;
            };
            self.record(d, w, sink);
        }
        if self.skipped > 1 {
            sink(RunEvent::Note(format!("pictures: {} moments were left out because drawing them fell behind the run", self.skipped)));
        }
        self.skipped = 0;
    }

    fn record(&mut self, d: Done, w: &mut RunWriter, sink: &dyn Fn(RunEvent)) {
        self.pending = self.pending.saturating_sub(1);
        for p in d.pictures {
            let r = w.add_picture(&p.scene, p.step, p.time, p.file);
            crate::run::written(w, "the list of the run's pictures", r, sink);
        }
        for n in d.notes {
            if !self.told.contains(&n) {
                self.told.push(n.clone());
                sink(RunEvent::Note(n));
            }
        }
    }
}

/// The drawing thread: draws each moment it is sent, until the run lets go of it.
fn spawn(case: Arc<Case>, dir: PathBuf) -> (Sender<Job>, Receiver<Done>) {
    let (tx, jobs) = channel::<Job>();
    let (done, rx) = channel::<Done>();
    let _ = std::thread::Builder::new().name("scene pictures".into()).spawn(move || {
        // the case's parts and derived parts are read once, when the first picture is due
        let look = match crate::guard::caught(|| Look::of(&case)) {
            Ok(l) => l,
            Err(e) => {
                let _ = done.send(Done { pictures: vec![], notes: vec![format!("no pictures of this run: {e}")] });
                return;
            }
        };
        for job in jobs {
            if done.send(draw(&look, &dir, job)).is_err() {
                break;
            }
        }
    });
    (tx, rx)
}

/// Draw the scenes of `job` and write them as PNG files in run folder `dir`.
fn draw(look: &Look, dir: &Path, job: Job) -> Done {
    let mut out = Done { pictures: vec![], notes: vec![] };
    let (step, time) = (job.set.step, job.set.time);
    for (name, scene, h) in job.scenes {
        // a drawing that fails (a fault in the drawing code) costs that picture, not the others
        let made = crate::guard::caught(|| {
            let d = crate::scenes::drawing(&scene, &job.set, &look.functions, &look.geometry, &look.parts, &look.meshes);
            let im = crate::scenes::picture(&name, &scene, &job.set, &d, h.width.clamp(64, 4096), h.height.clamp(64, 4096));
            (im.to_png(), d.notes)
        });
        let (png, notes) = match made {
            Ok(m) => m,
            Err(e) => {
                out.notes.push(format!("pictures of \"{name}\": drawing step {step} failed. {e}"));
                continue;
            }
        };
        out.notes.extend(notes.into_iter().map(|n| format!("pictures of \"{name}\": {n}")));
        let file = format!("pictures/{}/{step:06}.png", folder(&name));
        let path = dir.join(&file);
        match path.parent().map_or(Ok(()), std::fs::create_dir_all).and_then(|_| std::fs::write(&path, png)) {
            Ok(()) => out.pictures.push(PictureEntry { scene: name, step, time, file }),
            Err(e) => out.notes.push(format!("pictures of \"{name}\": writing {}: {e}", path.display())),
        }
    }
    out
}

/// A scene's name as the name of its pictures' folder: the characters file systems refuse
/// become "_".
pub fn folder(name: &str) -> String {
    let s: String = name.chars().map(|c| if c.is_control() || "/\\:*?\"<>|".contains(c) { '_' } else { c }).collect();
    let s = s.trim().trim_end_matches('.');
    if s.is_empty() {
        "scene".into()
    } else {
        s.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_scene_name_makes_a_folder_name() {
        assert_eq!(folder("Mid plane"), "Mid plane");
        assert_eq!(folder("p/U: x?"), "p_U_ x_");
        assert_eq!(folder(" . "), "scene");
    }
}
