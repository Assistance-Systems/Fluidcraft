// SPDX-License-Identifier: AGPL-3.0-or-later
//! Photo-realistic pictures and videos of a field scene through Blender ("Render in Blender").
//!
//! [`export`] draws a scene at each time step a run saved and writes the folder Blender reads
//! ([`fluidcraft_post::blender`]): meshes per frame, materials by role (water, paint, colour
//! maps), the camera, lights and the timeline. [`render`] then runs Blender with no window:
//! it builds `scene.blend` (to open and adjust by hand), renders every frame with Cycles, lays
//! FluidCraft's colour bars and the time over each frame, and makes an MP4 video (or one PNG
//! picture for a single step). Progress comes back line by line; a cancel flag stops Blender.
//!
//! Blender is found by [`find_blender`]: `FLUIDCRAFT_BLENDER`, then `blender` on the PATH, then
//! the usual install folders (the newest version first).

use crate::Session;
use fluidcraft::case::SceneKind;
use fluidcraft_case::scene::FieldScene;
use fluidcraft_post::blender::{Frame, Look, Options, Quality, Written};
use fluidcraft_post::Camera;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::atomic::{AtomicBool, Ordering};

/// Which time steps to export.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Steps {
    /// The last saved step: a still picture.
    Last,
    /// Every saved step (every `n`th): a video.
    Every(usize),
}

/// What to export and how to render it.
#[derive(Clone, Debug)]
pub struct Request {
    pub scene: String,
    /// The run whose saved fields to draw (its number in results.list); None = the newest run.
    pub run: Option<u32>,
    pub steps: Steps,
    pub width: u32,
    pub height: u32,
    pub fps: u32,
    pub look: Look,
    pub quality: Quality,
    /// The camera (Studio passes its view); None = the scene's view, framing everything.
    pub camera: Option<Camera>,
    /// The export folder; None = `<run folder>/blender/<scene>`.
    pub folder: Option<PathBuf>,
}

impl Default for Request {
    fn default() -> Self {
        Request {
            scene: String::new(),
            run: None,
            steps: Steps::Every(1),
            width: 1920,
            height: 1080,
            fps: 24,
            look: Look::Auto,
            quality: Quality::Good,
            camera: None,
            folder: None,
        }
    }
}

/// The field scene called `name` placed in `set` (a velocity-plane scene becomes its section).
pub fn scene_for(case: &fluidcraft::case::Case, name: &str, set: &fluidcraft_post::FieldSet) -> Result<FieldScene, String> {
    match case.scenes.by_name(name).map(|s| s.kind.clone()) {
        Some(k @ (SceneKind::VelocityHorizontal | SceneKind::VelocityVertical)) => {
            crate::scenes::velocity_plane(&k, set, case.fluid_inside()).ok_or_else(|| "the fields have no extent to place the plane in".to_string())
        }
        _ => crate::scenes::field_scene(case, name).cloned(),
    }
}

/// A file name made of `s`: letters, digits, '-', '_' and spaces kept.
fn file_safe(s: &str) -> String {
    let t: String = s.chars().map(|c| if c.is_alphanumeric() || "-_ ".contains(c) { c } else { '_' }).collect();
    let t = t.trim().to_string();
    if t.is_empty() {
        "scene".into()
    } else {
        t
    }
}

/// Draw the scene at the requested steps of the run and write the Blender folder. `progress`
/// gets (done, total) as frames are drawn.
pub fn export(s: &Session, r: &Request, progress: &mut dyn FnMut(usize, usize)) -> Result<Written, String> {
    // the case's newest run that saved some fields
    let saved = |d: &Path| fluidcraft_case::results::read_manifest(d).is_ok_and(|m| !m.post.is_empty());
    let run = r.run.or_else(|| s.runs_of_case().into_iter().rev().find(|x| saved(&x.1)).map(|x| x.0));
    export_case(&s.case, &s.output_dir(), &Request { run, ..r.clone() }, progress)
}

/// [`export`] from a case and its output folder (for a thread that has no session).
pub fn export_case(case: &fluidcraft::case::Case, output: &Path, r: &Request, progress: &mut dyn FnMut(usize, usize)) -> Result<Written, String> {
    let output = output.to_path_buf();
    let runs = fluidcraft_case::results::list(&output);
    let (run, dir) = match r.run {
        Some(n) => runs.into_iter().find(|x| x.0 == n).ok_or_else(|| format!("there is no run {n} in {}", output.display()))?,
        None => runs
            .into_iter()
            .filter(|x| fluidcraft_case::results::read_manifest(&x.1).is_ok_and(|m| !m.post.is_empty()))
            .max_by_key(|x| x.0)
            .ok_or("no run has saved fields yet: run the case first (fields are saved at the end and at every history save)")?,
    };
    let m = fluidcraft_case::results::read_manifest(&dir).map_err(|e| format!("run {run}: {e}"))?;
    if m.post.is_empty() {
        return Err(format!("run {run} saved no fields: a run saves them at its end and at every history save"));
    }
    let entries: Vec<_> = match r.steps {
        Steps::Last => m.post.last().into_iter().cloned().collect(),
        Steps::Every(n) => {
            let n = n.max(1);
            let last = m.post.len() - 1;
            m.post.iter().enumerate().filter(|(i, _)| i % n == 0 || *i == last).map(|(_, e)| e.clone()).collect()
        }
    };
    let functions = crate::scenes::functions(case);
    let geometry = crate::scenes::part_geometry(case);
    let parts = crate::scenes::derived_parts(case);
    let meshes = crate::scenes::part_meshes(case);
    let mut frames = vec![];
    let mut scene: Option<FieldScene> = None;
    for (i, e) in entries.iter().enumerate() {
        let set = crate::fields::read_post(&dir.join(&e.file))?;
        let sc = match &scene {
            Some(sc) => sc.clone(),
            None => {
                let sc = scene_for(case, &r.scene, &set)?;
                scene = Some(sc.clone());
                sc
            }
        };
        let drawing = crate::scenes::drawing(&sc, &set, &functions, &geometry, &parts, &meshes);
        frames.push(Frame { step: set.step, time: set.time, drawing });
        progress(i + 1, entries.len());
    }
    let scene = scene.ok_or("no time steps")?;
    let folder = r.folder.clone().unwrap_or_else(|| dir.join("blender").join(file_safe(&r.scene)));
    let o = Options { name: r.scene.clone(), width: r.width, height: r.height, fps: r.fps, look: r.look, quality: r.quality, camera: r.camera, outline: false, overlay: true };
    fluidcraft_post::blender::write(&folder, &scene, &frames, &o)
}

/// Where Blender is: `FLUIDCRAFT_BLENDER`, `blender` on the PATH, or the usual install folders
/// (newest version first). None when it is not installed.
pub fn find_blender() -> Option<PathBuf> {
    if let Some(p) = std::env::var_os("FLUIDCRAFT_BLENDER").map(PathBuf::from).filter(|p| p.is_file()) {
        return Some(p);
    }
    let exe = if cfg!(windows) { "blender.exe" } else { "blender" };
    if let Some(path) = std::env::var_os("PATH") {
        for d in std::env::split_paths(&path) {
            let p = d.join(exe);
            if p.is_file() {
                return Some(p);
            }
        }
    }
    let mut roots: Vec<PathBuf> = vec![];
    if cfg!(windows) {
        for var in ["ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"] {
            if let Some(pf) = std::env::var_os(var) {
                roots.push(PathBuf::from(pf).join("Blender Foundation"));
            }
        }
        if let Some(la) = std::env::var_os("LOCALAPPDATA") {
            roots.push(PathBuf::from(la).join("Programs").join("Blender Foundation"));
        }
        // Steam and the Microsoft Store keep one folder without the version
        for p in [r"C:\Program Files (x86)\Steam\steamapps\common\Blender\blender.exe", r"C:\Program Files\Steam\steamapps\common\Blender\blender.exe"] {
            if Path::new(p).is_file() {
                return Some(p.into());
            }
        }
    } else if cfg!(target_os = "macos") {
        let p = PathBuf::from("/Applications/Blender.app/Contents/MacOS/Blender");
        if p.is_file() {
            return Some(p);
        }
    } else {
        for p in ["/usr/bin/blender", "/usr/local/bin/blender", "/snap/bin/blender", "/var/lib/flatpak/exports/bin/org.blender.Blender"] {
            if Path::new(p).is_file() {
                return Some(p.into());
            }
        }
    }
    // "Blender 4.2", "Blender 4.10": newest first by version numbers, not by text
    let mut found: Vec<(Vec<u32>, PathBuf)> = vec![];
    for root in roots {
        for e in std::fs::read_dir(&root).into_iter().flatten().flatten() {
            let p = e.path().join(exe);
            if p.is_file() {
                let name = e.file_name().to_string_lossy().into_owned();
                let ver: Vec<u32> = name.split(|c: char| !c.is_ascii_digit()).filter_map(|x| x.parse().ok()).collect();
                found.push((ver, p));
            }
        }
    }
    found.sort();
    found.pop().map(|f| f.1)
}

/// What a render made.
#[derive(Clone, Debug, Default)]
pub struct Rendered {
    /// The MP4 video (several frames).
    pub video: Option<PathBuf>,
    /// The picture (one frame), or the first frame of a video.
    pub picture: Option<PathBuf>,
    /// The Blender file, to open and adjust by hand.
    pub blend: PathBuf,
    /// Every finished frame (with colour bars).
    pub frames: Vec<PathBuf>,
}

/// Progress of a render, for a progress bar.
#[derive(Clone, Debug, PartialEq)]
pub enum Stage {
    /// Blender reads the meshes and builds the scene: frames done, frames.
    Building(usize, usize),
    /// Frames rendered, frames.
    Rendering(usize, usize),
    /// Colour bars and time laid over the frames.
    Overlay,
    /// Making the video.
    Encoding,
}

/// Run Blender `blender` on the export folder `dir` (`mode` "build", "render" or "encode"),
/// reporting the script's progress lines. Err with the last lines Blender printed when it fails.
fn run_blender(blender: &Path, dir: &Path, mode: &str, cancel: &AtomicBool, on_line: &mut dyn FnMut(&str)) -> Result<(), String> {
    let script = dir.join(fluidcraft_post::blender::SCRIPT_NAME);
    let mut cmd = fluidcraft::process::command(blender);
    cmd.arg("-b").arg("--factory-startup").arg("-noaudio").arg("-P").arg(&script).arg("--").arg(dir).arg(mode);
    cmd.stdout(Stdio::piped()).stderr(Stdio::piped()).stdin(Stdio::null());
    let mut child = cmd.spawn().map_err(|e| format!("could not start Blender ({}): {e}", blender.display()))?;
    let stdout = child.stdout.take().ok_or("no output from Blender")?;
    let stderr = child.stderr.take();
    let err_tail = std::thread::spawn(move || {
        let mut tail: Vec<String> = vec![];
        if let Some(e) = stderr {
            for l in BufReader::new(e).lines().map_while(Result::ok) {
                tail.push(l);
                if tail.len() > 20 {
                    tail.remove(0);
                }
            }
        }
        tail
    });
    let mut tail: Vec<String> = vec![];
    let (tx, rx) = std::sync::mpsc::channel::<String>();
    let reader = std::thread::spawn(move || {
        for l in BufReader::new(stdout).lines().map_while(Result::ok) {
            if tx.send(l).is_err() {
                break;
            }
        }
    });
    let status = loop {
        if cancel.load(Ordering::Relaxed) {
            let _ = child.kill();
            let _ = child.wait();
            return Err("stopped".into());
        }
        match rx.recv_timeout(std::time::Duration::from_millis(200)) {
            Ok(l) => {
                on_line(&l);
                tail.push(l);
                if tail.len() > 20 {
                    tail.remove(0);
                }
            }
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                if let Some(st) = child.try_wait().map_err(|e| e.to_string())? {
                    // the rest of the output
                    for l in rx.try_iter() {
                        on_line(&l);
                        tail.push(l);
                    }
                    break st;
                }
            }
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break child.wait().map_err(|e| e.to_string())?,
        }
    };
    let _ = reader.join();
    let errs = err_tail.join().unwrap_or_default();
    // Blender exits 0 even when the script raised: look for a traceback too
    let failed = !status.success() || errs.iter().chain(&tail).any(|l| l.starts_with("Traceback") || l.contains("Error: Python"));
    if failed {
        let mut all = tail;
        all.extend(errs);
        let last: Vec<&String> = all.iter().filter(|l| !l.trim().is_empty()).rev().take(8).collect::<Vec<_>>().into_iter().rev().collect();
        return Err(format!("Blender failed ({status}):\n{}", last.iter().map(|s| s.as_str()).collect::<Vec<_>>().join("\n")));
    }
    Ok(())
}

/// Parse a progress line of the script: "FLUIDCRAFT-PROGRESS render 3 40".
fn stage_of(line: &str) -> Option<Stage> {
    let mut w = line.strip_prefix("FLUIDCRAFT-PROGRESS ")?.split_whitespace();
    let what = w.next()?;
    let a: usize = w.next()?.parse().ok()?;
    let b: usize = w.next()?.parse().ok()?;
    match what {
        "build" => Some(Stage::Building(a, b)),
        "render" => Some(Stage::Rendering(a, b)),
        _ => None,
    }
}

/// Build the Blender scene in `dir`, render every frame, lay the colour bars over them and make
/// the video (several frames) or the picture (one). `progress` gets each stage.
pub fn render(blender: &Path, dir: &Path, cancel: &AtomicBool, progress: &mut dyn FnMut(Stage)) -> Result<Rendered, String> {
    let render_dir = dir.join("render");
    if render_dir.exists() {
        std::fs::remove_dir_all(&render_dir).map_err(|e| e.to_string())?;
    }
    run_blender(blender, dir, "render", cancel, &mut |l| {
        if let Some(st) = stage_of(l) {
            progress(st);
        }
    })?;
    progress(Stage::Overlay);
    let frames = fluidcraft_post::blender::composite(dir)?;
    let mut out = Rendered { blend: dir.join("scene.blend"), picture: frames.first().cloned(), ..Default::default() };
    if frames.len() > 1 {
        progress(Stage::Encoding);
        let mut video = None;
        run_blender(blender, dir, "encode", cancel, &mut |l| {
            if let Some(p) = l.strip_prefix("FLUIDCRAFT-PROGRESS video ") {
                video = Some(PathBuf::from(p.trim()));
            }
        })?;
        out.video = video.filter(|v| v.is_file());
        if out.video.is_none() {
            return Err("Blender made no video".into());
        }
    } else if let Some(p) = &out.picture {
        // the picture beside the Blender file, named after the scene
        let text = std::fs::read_to_string(dir.join("scene.json")).unwrap_or_default();
        let name = serde_json::from_str::<serde_json::Value>(&text).ok().and_then(|m| m["name"].as_str().map(file_safe)).unwrap_or_else(|| "picture".into());
        let dst = dir.join(format!("{name}.png"));
        std::fs::copy(p, &dst).map_err(|e| e.to_string())?;
        out.picture = Some(dst);
    }
    out.frames = frames;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn progress_lines_are_read() {
        assert_eq!(stage_of("FLUIDCRAFT-PROGRESS render 3 40"), Some(Stage::Rendering(3, 40)));
        assert_eq!(stage_of("FLUIDCRAFT-PROGRESS build 1 2"), Some(Stage::Building(1, 2)));
        assert_eq!(stage_of("Fra:1 Mem:12M"), None);
        assert_eq!(file_safe("Fri overflate / skrog"), "Fri overflate _ skrog");
    }
}
