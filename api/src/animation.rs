// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solution-history playback: the saved states of a run as the frames of a time bar (Studio's
//! step slider, `scene.show_state`) and as an animation (`scene.animate`, File > Export
//! animation): numbered PNG pictures of a field scene at each saved state and, when ffmpeg is
//! found, an MP4 made of them.
//!
//! The list of moments is the one File > Saved states… and `results.states` show
//! ([`crate::states::list`]); here it is cut down to one picture per time step.

use crate::states::{Listing, SavedState, StateKind};
use fluidcraft::case::Case;
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::atomic::{AtomicBool, Ordering};

/// The moments of `run` ([`Listing::run_of`] when None) that can be played, oldest first: one per
/// time step, preferring the fields file over a VTU file over a restart file of the same step.
pub fn history(l: &Listing, run: Option<u32>) -> Vec<SavedState> {
    let run = l.run_of(run);
    let rank = |s: &SavedState| match s.kind {
        StateKind::Fields => 0,
        StateKind::Vtu => 1,
        StateKind::Restart => 2,
    };
    let mut v: Vec<SavedState> = vec![];
    for s in l.states.iter().filter(|s| s.run == run) {
        match v.iter_mut().find(|x| x.step == s.step && x.time == s.time) {
            Some(x) if rank(s) < rank(x) => *x = s.clone(),
            Some(_) => {}
            None => v.push(s.clone()),
        }
    }
    v.sort_by(|a, b| a.time.total_cmp(&b.time).then(a.step.cmp(&b.step)));
    v
}

/// Which of `states` an animation draws: steps `from` to `to` (the whole history when absent),
/// every `every`th of them counted from the first one, and always the last one drawn.
pub fn select(states: &[SavedState], from: Option<u64>, to: Option<u64>, every: usize) -> Vec<SavedState> {
    let inside: Vec<&SavedState> = states.iter().filter(|s| from.is_none_or(|f| s.step.is_some_and(|n| n >= f)) && to.is_none_or(|t| s.step.is_some_and(|n| n <= t))).collect();
    let every = every.max(1);
    let last = inside.len().saturating_sub(1);
    inside.iter().enumerate().filter(|(i, _)| i % every == 0 || *i == last).map(|(_, s)| (*s).clone()).collect()
}

/// What to draw and how.
#[derive(Clone, Debug)]
pub struct Request {
    pub scene: String,
    pub run: Option<u32>,
    /// First and last time step to draw (the whole history when absent).
    pub from: Option<u64>,
    pub to: Option<u64>,
    /// Draw every this many saved states.
    pub every: usize,
    pub fps: u32,
    pub width: u32,
    pub height: u32,
    /// The folder the pictures (`frame_0001.png`, …) and the video (`animation.mp4`) go to.
    pub dir: PathBuf,
    /// Make an MP4 when ffmpeg is found.
    pub mp4: bool,
}

impl Request {
    pub fn new(scene: &str, dir: PathBuf) -> Request {
        Request { scene: scene.into(), run: None, from: None, to: None, every: 1, fps: 10, width: 1280, height: 720, dir, mp4: true }
    }
}

/// What an export wrote.
#[derive(Clone, Debug, Default)]
pub struct Written {
    pub dir: PathBuf,
    /// The pictures, in order, with the step and time each shows.
    pub frames: Vec<(PathBuf, Option<u64>, f64)>,
    pub mp4: Option<PathBuf>,
    /// Anything the user should know: no ffmpeg, a state that could not be read.
    pub notes: Vec<String>,
    /// Stopped by the user before the last frame.
    pub cancelled: bool,
}

/// Where ffmpeg is: `FLUIDCRAFT_FFMPEG`, else `ffmpeg` on the PATH. None when not installed.
pub fn find_ffmpeg() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("FLUIDCRAFT_FFMPEG").map(PathBuf::from).filter(|p| p.is_file()) {
        return Some(p);
    }
    let exe = if cfg!(windows) { "ffmpeg.exe" } else { "ffmpeg" };
    std::env::split_paths(&std::env::var_os("PATH")?).map(|d| d.join(exe)).find(|p| p.is_file())
}

/// The command line that makes the video from the pictures, for the note when ffmpeg is missing.
pub fn ffmpeg_words(dir: &Path, fps: u32) -> String {
    format!("ffmpeg -framerate {fps} -i \"{}\" -c:v libx264 -pix_fmt yuv420p -y \"{}\"", dir.join("frame_%04d.png").display(), dir.join("animation.mp4").display())
}

/// Draw `r.scene` at the selected saved states of `listing` and write the pictures and, when
/// ffmpeg is there, the video. `progress` gets (done, total); `cancel` stops it after the
/// picture being drawn (what was written stays).
pub fn export(case: &Case, listing: &Listing, r: &Request, progress: &mut dyn FnMut(usize, usize), cancel: &AtomicBool) -> Result<Written, String> {
    let all = history(listing, r.run);
    if all.is_empty() {
        return Err(match r.run {
            Some(n) => format!("run {n} has no saved states: runs save them as Solver > Save fields says and when they end"),
            None => "there are no saved states to animate: run the case first (runs save fields at their end and as Save fields says)".into(),
        });
    }
    let chosen = select(&all, r.from, r.to, r.every);
    if chosen.is_empty() {
        let steps: Vec<String> = all.iter().filter_map(|s| s.step).map(|n| n.to_string()).collect();
        return Err(format!("no saved state lies between steps {} and {}; the saved steps are {}", r.from.map_or("the first".into(), |n| n.to_string()), r.to.map_or("the last".into(), |n| n.to_string()), steps.join(", ")));
    }
    // a scene that cannot be drawn is said before any file is written
    if case.scenes.by_name(&r.scene).is_none() {
        crate::scenes::field_scene(case, &r.scene)?;
    }
    std::fs::create_dir_all(&r.dir).map_err(|e| format!("{}: {e}", r.dir.display()))?;
    let (width, height) = (r.width.clamp(64, 4096) & !1, r.height.clamp(64, 4096) & !1);
    let functions = crate::scenes::functions(case);
    let geometry = crate::scenes::part_geometry(case);
    let parts = crate::scenes::derived_parts(case);
    let meshes = crate::scenes::part_meshes(case);
    let mut w = Written { dir: r.dir.clone(), ..Default::default() };
    for (i, st) in chosen.iter().enumerate() {
        if cancel.load(Ordering::Relaxed) {
            w.cancelled = true;
            break;
        }
        let set = match crate::states::load(st, Some(case), &|_| {}) {
            Ok(s) => s,
            Err(e) => {
                w.notes.push(format!("{} could not be read and is left out: {e}", st.describe()));
                progress(i + 1, chosen.len());
                continue;
            }
        };
        // a state that keeps no reference values of its own is drawn with the case's: said once
        if let Some(n) = crate::states::reference_warning(st, Some(case)).filter(|n| !w.notes.contains(n)) {
            w.notes.push(n);
        }
        let scene = crate::blender::scene_for(case, &r.scene, &set)?;
        let d = crate::scenes::drawing(&scene, &set, &functions, &geometry, &parts, &meshes);
        let im = crate::scenes::picture(&r.scene, &scene, &set, &d, width, height);
        // numbered by the pictures written, so a state left out does not leave a gap for ffmpeg
        let file = r.dir.join(format!("frame_{:04}.png", w.frames.len() + 1));
        std::fs::write(&file, im.to_png()).map_err(|e| format!("{}: {e}", file.display()))?;
        w.frames.push((file, set.step.into(), set.time));
        progress(i + 1, chosen.len());
    }
    // the frames are numbered 1, 2, 3 … from `Written`; steps are kept as numbers
    if w.frames.is_empty() {
        return Err(format!("no picture could be drawn: {}", w.notes.join("; ")));
    }
    if r.mp4 && !w.cancelled {
        match find_ffmpeg() {
            None => w.notes.push(format!(
                "ffmpeg was not found on the PATH, so there is no MP4: the {} pictures are in {}. Install ffmpeg (or set FLUIDCRAFT_FFMPEG to it) and run: {}",
                w.frames.len(),
                r.dir.display(),
                ffmpeg_words(&r.dir, r.fps.max(1))
            )),
            Some(ff) => {
                let out = r.dir.join("animation.mp4");
                let o = std::process::Command::new(&ff)
                    .args(["-y", "-loglevel", "error", "-framerate", &r.fps.max(1).to_string(), "-i"])
                    .arg(r.dir.join("frame_%04d.png"))
                    .args(["-c:v", "libx264", "-pix_fmt", "yuv420p"])
                    .arg(&out)
                    .stdin(Stdio::null())
                    .output();
                match o {
                    Ok(o) if o.status.success() && out.is_file() => w.mp4 = Some(out),
                    Ok(o) => w.notes.push(format!("ffmpeg ({}) failed, so there is no MP4; the pictures are written: {}", ff.display(), String::from_utf8_lossy(&o.stderr).trim())),
                    Err(e) => w.notes.push(format!("ffmpeg ({}) could not be started, so there is no MP4; the pictures are written: {e}", ff.display())),
                }
            }
        }
    }
    Ok(w)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn st(run: u32, step: u64, kind: StateKind) -> SavedState {
        SavedState {
            run: Some(run),
            step: Some(step),
            time: step as f64 * 0.1,
            steady: false,
            kind,
            file: PathBuf::from(format!("r{run}_{step}_{}", kind.label())),
            bytes: 1,
            saved_ms: 0,
        }
    }

    #[test]
    fn history_has_one_state_per_step_fields_first() {
        let l = Listing {
            folder: PathBuf::new(),
            kind: crate::states::FolderKind::Output,
            runs: vec![],
            states: vec![st(1, 10, StateKind::Restart), st(1, 10, StateKind::Fields), st(1, 20, StateKind::Restart), st(2, 5, StateKind::Fields)],
            mesh: None,
            meant: Default::default(),
        };
        let h = history(&l, Some(1));
        assert_eq!(h.iter().map(|s| (s.step.unwrap(), s.kind)).collect::<Vec<_>>(), [(10, StateKind::Fields), (20, StateKind::Restart)]);
        assert_eq!(history(&l, None).len(), 1, "the folder's newest run by default");
        // a study's run is newer than the case's own, which is the one that is meant
        let own = Listing { meant: crate::states::Meant::Run(1), ..l.clone() };
        assert_eq!(history(&own, None).len(), 2);
        // and of a case without one, another case's is not
        let others = Listing { meant: crate::states::Meant::NotOne, ..l.clone() };
        assert!(history(&others, None).is_empty());
        assert!(history(&l, Some(9)).is_empty());
    }

    #[test]
    fn select_cuts_by_step_and_stride_and_keeps_the_last() {
        let all: Vec<SavedState> = (1..=10).map(|n| st(1, n * 10, StateKind::Fields)).collect();
        let steps = |v: Vec<SavedState>| v.iter().map(|s| s.step.unwrap()).collect::<Vec<_>>();
        assert_eq!(steps(select(&all, None, None, 1)).len(), 10);
        assert_eq!(steps(select(&all, Some(30), Some(70), 1)), [30, 40, 50, 60, 70]);
        assert_eq!(steps(select(&all, None, None, 4)), [10, 50, 90, 100]);
        assert!(select(&all, Some(500), None, 1).is_empty());
    }
}
