// SPDX-License-Identifier: AGPL-3.0-or-later
//! The "Render in Blender" window: a photo-realistic picture or video of a field scene.
//!
//! It draws the scene at the time steps the run saved, writes a ready-to-render Blender scene
//! (water on the free surface, paint on parts, colour maps as materials, the 3D view's camera,
//! lights, sky or studio, the timeline) and runs Blender with no window to render it with
//! Cycles; FluidCraft's colour bars and the time go over every frame, and the frames become an
//! MP4 video. The Blender file stays, to open and adjust by hand. All of it runs on a thread of
//! its own, with a progress bar and a Stop button.

use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::{Case, SceneKind};
use fluidcraft_api::blender::{export_case, find_blender, render, Rendered, Request, Stage, Steps};
use fluidcraft_api::guard;
use fluidcraft_post::blender::{Look, Quality};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;

const SIZES: [(u32, u32, &str); 4] = [(1280, 720, "1280 × 720 (HD)"), (1920, 1080, "1920 × 1080 (Full HD)"), (2560, 1440, "2560 × 1440"), (3840, 2160, "3840 × 2160 (4K)")];

enum Msg {
    Progress(String, f32),
    Done(Result<Outcome, String>),
}

/// What a finished job made.
struct Outcome {
    folder: PathBuf,
    rendered: Option<Rendered>,
}

struct Job {
    rx: Receiver<Msg>,
    cancel: Arc<AtomicBool>,
    status: String,
    fraction: f32,
    started: std::time::Instant,
}

pub struct BlenderWindow {
    pub open: bool,
    scene: String,
    video: bool,
    every: usize,
    size: usize,
    quality: Quality,
    look: Look,
    fps: u32,
    use_view: bool,
    blender: Option<PathBuf>,
    looked_for_blender: bool,
    job: Option<Job>,
    last: Option<Result<Outcome, String>>,
}

impl Default for BlenderWindow {
    fn default() -> Self {
        BlenderWindow {
            open: false,
            scene: String::new(),
            video: true,
            every: 1,
            size: 1,
            quality: Quality::Good,
            look: Look::Auto,
            fps: 24,
            use_view: true,
            blender: None,
            looked_for_blender: false,
            job: None,
            last: None,
        }
    }
}

/// Scenes that can be rendered: field scenes and velocity planes.
fn scenes(case: &Case) -> Vec<String> {
    case.scenes.iter().filter(|s| matches!(s.kind, SceneKind::Field(_) | SceneKind::VelocityHorizontal | SceneKind::VelocityVertical)).map(|s| s.name.clone()).collect()
}

/// Open a file or folder with what the system opens it with.
fn open_path(p: &Path) {
    crate::app::open_in_browser(p);
}

impl BlenderWindow {
    /// Open the window on scene `name`.
    pub fn open_for(&mut self, name: &str) {
        self.scene = name.to_string();
        self.open = true;
    }

    /// Show the window. `run` gives the run to draw ([`fluidcraft_api::blender::run_drawn`]), and
    /// `camera` the camera of a scene's 3D view, when it has been shown.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        case: &Case,
        output: &Path,
        run: &dyn Fn() -> Option<u32>,
        camera: &dyn Fn(&str) -> Option<fluidcraft_post::Camera>,
    ) -> Vec<(bool, String)> {
        let mut log = vec![];
        self.poll(&mut log);
        if !self.open {
            return log;
        }
        if !self.looked_for_blender {
            self.blender = find_blender();
            self.looked_for_blender = true;
        }
        let names = scenes(case);
        if !names.contains(&self.scene) {
            self.scene = names.first().cloned().unwrap_or_default();
        }
        let mut open = self.open;
        crate::modal::window(ctx, "Render in Blender").open(&mut open).default_width(520.0).show(ctx, |ui| {
            ui.label("A photo-realistic picture or video of a scene, rendered by Blender (Cycles): water on the free surface, painted parts, the colour maps as materials, light and shadows. The colour bars and the time go over every frame.");
            ui.add_space(6.0);
            let busy = self.job.is_some();
            ui.add_enabled_ui(!busy, |ui| {
                egui::Grid::new("blender_settings").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                    ui.label("Scene");
                    egui::ComboBox::from_id_salt("blender_scene").selected_text(if self.scene.is_empty() { "(no field scene)" } else { &self.scene }).width(260.0).show_ui(ui, |ui| {
                        for n in &names {
                            ui.selectable_value(&mut self.scene, n.clone(), n);
                        }
                    });
                    ui.end_row();

                    ui.label("Time steps");
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut self.video, true, "All saved (video)");
                        ui.radio_value(&mut self.video, false, "Last saved (picture)");
                    });
                    ui.end_row();
                    if self.video {
                        ui.label("Every");
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut self.every).range(1..=100));
                            ui.weak("saved step");
                            ui.add_space(12.0);
                            ui.add(egui::DragValue::new(&mut self.fps).range(1..=120));
                            ui.weak("frames per second");
                        });
                        ui.end_row();
                    }

                    ui.label("Size");
                    egui::ComboBox::from_id_salt("blender_size").selected_text(SIZES[self.size].2).width(260.0).show_ui(ui, |ui| {
                        for (i, s) in SIZES.iter().enumerate() {
                            ui.selectable_value(&mut self.size, i, s.2);
                        }
                    });
                    ui.end_row();

                    ui.label("Quality");
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut self.quality, Quality::Preview, "Preview").on_hover_text("EEVEE: seconds per frame, softer light");
                        ui.radio_value(&mut self.quality, Quality::Good, "Good").on_hover_text("Cycles, 64 samples, denoised");
                        ui.radio_value(&mut self.quality, Quality::Final, "Final").on_hover_text("Cycles, 256 samples, denoised: for presentations");
                    });
                    ui.end_row();

                    ui.label("Look");
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut self.look, Look::Auto, "Automatic").on_hover_text("Ocean when the scene shows a free surface, studio otherwise");
                        ui.radio_value(&mut self.look, Look::Studio, "Studio").on_hover_text("Soft light, grey backdrop, shadows on a floor: colours as on the colour bar");
                        ui.radio_value(&mut self.look, Look::Ocean, "Ocean").on_hover_text("Sky, sun and open sea around the free surface");
                    });
                    ui.end_row();

                    ui.label("Camera");
                    let has_view = camera(&self.scene).is_some();
                    ui.add_enabled(has_view, egui::Checkbox::new(&mut self.use_view, "As in the scene's 3D view"))
                        .on_hover_text("Look from where the scene's 3D view looks now")
                        .on_disabled_hover_text("Open the scene's 3D view to use its camera; otherwise the scene's view direction frames everything");
                    ui.end_row();

                    ui.label("Blender");
                    ui.horizontal(|ui| {
                        match &self.blender {
                            Some(p) => ui.label(RichText::new(p.display().to_string()).weak()),
                            None => ui.label(RichText::new("not found: install it from blender.org (free), or pick blender.exe").color(Color32::from_rgb(190, 110, 20))),
                        };
                        if ui.small_button("Pick…").on_hover_text("Pick Blender's program file").clicked() {
                            if let Some(p) = rfd::FileDialog::new().set_title("Blender program").pick_file() {
                                self.blender = Some(p);
                            }
                        }
                    });
                    ui.end_row();
                });
            });
            ui.add_space(8.0);

            match &self.job {
                Some(j) => {
                    ui.add(egui::ProgressBar::new(j.fraction).show_percentage().text(format!("{}   {:.0} s", j.status, j.started.elapsed().as_secs_f64())));
                    if ui.button("Stop").clicked() {
                        j.cancel.store(true, Ordering::Relaxed);
                    }
                    ctx.request_repaint_after(std::time::Duration::from_millis(500));
                }
                None => {
                    ui.horizontal(|ui| {
                        let can = !self.scene.is_empty();
                        let r = ui.add_enabled(can && self.blender.is_some(), egui::Button::new(RichText::new("Render").strong()));
                        if r.on_hover_text("Write the Blender scene, render it and make the video or picture").clicked() {
                            self.start(ctx, case, output, run(), camera, true);
                        }
                        if ui.add_enabled(can, egui::Button::new("Write Blender scene only")).on_hover_text("Write the folder with the Blender scene and script, to render later or on another machine").clicked() {
                            self.start(ctx, case, output, run(), camera, false);
                        }
                    });
                }
            }

            match &self.last {
                Some(Ok(o)) => {
                    ui.separator();
                    ui.horizontal_wrapped(|ui| {
                        if let Some(r) = &o.rendered {
                            if let Some(v) = &r.video {
                                if ui.button("Play video").clicked() {
                                    open_path(v);
                                }
                            }
                            if let Some(p) = &r.picture {
                                if ui.button(if r.video.is_some() { "First frame" } else { "Open picture" }).clicked() {
                                    open_path(p);
                                }
                            }
                            if let Some(b) = &self.blender {
                                if r.blend.is_file() && ui.button("Open in Blender").on_hover_text("Adjust materials, light and camera, and render again there").clicked() {
                                    let _ = fluidcraft::process::command(b).arg(&r.blend).spawn();
                                }
                            }
                        }
                        if ui.button("Show folder").clicked() {
                            open_path(&o.folder);
                        }
                    });
                }
                Some(Err(e)) => {
                    ui.separator();
                    ui.label(RichText::new(e).color(Color32::from_rgb(200, 60, 40)));
                }
                None => {}
            }
        });
        self.open = open;
        log
    }

    fn start(&mut self, ctx: &egui::Context, case: &Case, output: &Path, run: Option<u32>, camera: &dyn Fn(&str) -> Option<fluidcraft_post::Camera>, render_it: bool) {
        let (w, h, _) = SIZES[self.size];
        let req = Request {
            scene: self.scene.clone(),
            run,
            steps: if self.video { Steps::Every(self.every.max(1)) } else { Steps::Last },
            width: w,
            height: h,
            fps: self.fps,
            look: self.look,
            quality: self.quality,
            camera: if self.use_view { camera(&self.scene) } else { None },
            folder: None,
        };
        let (tx, rx) = channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let stop = cancel.clone();
        let (case, output, blender, repaint) = (case.clone(), output.to_path_buf(), self.blender.clone(), ctx.clone());
        let send = move |m: Msg| {
            let _ = tx.send(m);
            repaint.request_repaint();
        };
        std::thread::Builder::new()
            .name("render in blender".into())
            .spawn(move || {
                let r = guard::attempt(|| {
                    let w = export_case(&case, &output, &req, &mut |a, b| send(Msg::Progress(format!("Drawing time step {a} of {b}"), 0.1 * a as f32 / b as f32)))?;
                    if stop.load(Ordering::Relaxed) {
                        return Err("stopped".into());
                    }
                    let rendered = match (render_it, blender) {
                        (true, Some(b)) => Some(render(&b, &w.dir, &stop, &mut |s| {
                            let (text, f) = match s {
                                Stage::Building(a, n) => (format!("Blender builds the scene ({a} of {n})"), 0.1 + 0.1 * a as f32 / n.max(1) as f32),
                                Stage::Rendering(a, n) => (format!("Rendered frame {a} of {n}"), 0.2 + 0.75 * a as f32 / n.max(1) as f32),
                                Stage::Overlay => ("Colour bars and time".into(), 0.95),
                                Stage::Encoding => ("Making the video".into(), 0.97),
                            };
                            send(Msg::Progress(text, f));
                        })?),
                        _ => None,
                    };
                    Ok(Outcome { folder: w.dir, rendered })
                });
                send(Msg::Done(r));
            })
            .expect("render thread");
        self.last = None;
        self.job = Some(Job { rx, cancel, status: "Starting".into(), fraction: 0.0, started: std::time::Instant::now() });
    }

    fn poll(&mut self, log: &mut Vec<(bool, String)>) {
        let Some(j) = &mut self.job else { return };
        while let Ok(m) = j.rx.try_recv() {
            match m {
                Msg::Progress(s, f) => {
                    j.status = s;
                    j.fraction = f;
                }
                Msg::Done(r) => {
                    match &r {
                        Ok(o) => {
                            let what = o.rendered.as_ref().and_then(|r| r.video.clone().or(r.picture.clone())).unwrap_or_else(|| o.folder.clone());
                            log.push((true, format!("Blender: wrote {}", what.display())));
                        }
                        Err(e) => log.push((false, format!("Render in Blender: {e}"))),
                    }
                    self.last = Some(r);
                    self.job = None;
                    return;
                }
            }
        }
    }
}
