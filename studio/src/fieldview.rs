// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field scenes in Studio's view: a scene's displayers drawn from the latest fields of the run
//! (live while it runs, the last ones after it), turned, panned and zoomed with the CAD mouse.
//! The drawing is made on a worker thread by `fluidcraft_api::scenes`, the same drawing
//! `scene.render` gives agents, so the window stays responsive. With a graphics card the drawing
//! is shown by [`Render3d`]; without one the worker also makes the picture, with the CPU renderer
//! of `fluidcraft_post`.
//!
//! The hover probe: with Probe on or Ctrl held, the label beside the mouse reads the field the
//! surface under it is coloured by, as `scene.pick` reads it; a click pins a marker there that
//! follows the run, and right-clicking a marker makes a point probe report or a point part of it.
//!
//! What is selected in the tree (or what a panel's list of surfaces has the mouse over) is
//! highlighted over every field scene ([`fluidcraft_post::highlight`]): the worker makes the
//! highlight as a drawing of its own, which the graphics card draws over the scene's drawing
//! without uploading that again; the CPU picture is drawn with it.

use crate::preflight::warning_text;
use crate::render3d::Render3d;
use crate::tree::Command;
use eframe::egui::{self, Color32, Pos2, Rect, Sense, Stroke, TextureHandle, TextureOptions, Vec2};
use eframe::egui_wgpu::RenderState;
use fluidcraft_api::guard;
use fluidcraft_case::scene::{ColorBy, Component, DerivedPart, FieldFunction, FieldScene, View as Look};
use fluidcraft_post::highlight::Highlighted;
use fluidcraft_post::pick::{read, DrawingPick, Reading};
use fluidcraft_post::scene::Geometry;
use fluidcraft_post::{render, Camera, Drawing, FieldSet, RenderOptions};
use std::collections::HashMap;
use std::sync::mpsc::{channel, Receiver, Sender, TryRecvError};
use std::sync::Arc;

/// How far the CPU picture is turned, zoomed and panned from the scene's own view.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Turn {
    yaw: f32,
    pitch: f32,
    zoom: f32,
    /// Screen offset of the picture, points.
    pan: Vec2,
}

impl Default for Turn {
    fn default() -> Self {
        Turn { yaw: 0.0, pitch: 0.0, zoom: 1.0, pan: Vec2::ZERO }
    }
}

/// A picture made on the CPU (no graphics card).
#[derive(Clone, Copy, PartialEq)]
struct Picture {
    turn: Turn,
    /// Pixels.
    size: [u32; 2],
    pixels_per_point: f32,
    /// Smooth edges (off while the mouse turns the view, for speed).
    smooth: bool,
}

/// One drawing (and maybe picture) for the worker to make.
struct Job {
    /// Changes whenever the drawing must be made again: the scene, the fields, the field
    /// functions or the part.
    key: String,
    scene: FieldScene,
    set: Arc<FieldSet>,
    functions: Vec<FieldFunction>,
    geometry: Arc<Vec<Geometry>>,
    /// The case's derived parts, and the triangles of those from files.
    parts: Vec<DerivedPart>,
    meshes: Arc<Vec<Geometry>>,
    /// Without a graphics card: the picture to make of the drawing.
    picture: Option<Picture>,
    /// What to highlight over the drawing.
    highlight: Highlighted,
    /// The planes of the setup's symmetry boundaries (for "Mirror at symmetry boundaries"), and
    /// the live values of the moment shown (for the texts of annotations).
    symmetry: Vec<fluidcraft_case::scene::Mirror>,
    live: Option<fluidcraft_post::live::Live>,
}

struct Done {
    drawing: Arc<Drawing>,
    /// The highlight over it, as a drawing of its own (None: it covers nothing drawn).
    overlay: Option<Arc<Drawing>>,
    /// The CPU picture, and how it was asked for.
    image: Option<(egui::ColorImage, Picture)>,
}

/// What the last job was asked for with.
struct Asked {
    key: String,
    picture: Option<Picture>,
    highlight: Highlighted,
}

/// A marker a click of the probe left on a surface, with what it reads there.
struct Pin {
    /// Where (m), and the direction it was looked at along, to find the surface again in the
    /// drawings of later fields.
    point: [f32; 3],
    dir: [f32; 3],
    reading: Reading,
    text: String,
}

/// The view of one field scene.
struct View {
    jobs: Sender<Job>,
    done: Receiver<Done>,
    asked: Option<Asked>,
    /// With a graphics card: the 3D view, and the scene view it was last set to look from.
    gpu: Option<(Render3d, Option<Look>)>,
    /// Without one: how far the picture is turned, and the picture (and how it was made).
    turn: Turn,
    texture: Option<TextureHandle>,
    shown: Option<Picture>,
    notes: Vec<String>,
    /// The latest drawing, and its surfaces ready to be picked, made on a thread when the probe
    /// first needs them (with the drawing they were made from).
    drawing: Option<Arc<Drawing>>,
    pick: Option<(Arc<Drawing>, Arc<DrawingPick>)>,
    making_pick: Option<(Arc<Drawing>, Receiver<DrawingPick>)>,
    /// Probe on: the mouse reads values without Ctrl.
    probe: bool,
    pins: Vec<Pin>,
    /// The drawing the pins were last read on.
    pins_read: Option<Arc<Drawing>>,
    /// The pin whose menu is open.
    pin_menu: Option<usize>,
    /// With Link views: the camera this view last took from, or gave to, the other scenes.
    linked_seen: Option<Look>,
}

impl View {
    fn new(ctx: &egui::Context, gpu: bool) -> View {
        let (jobs, rx) = channel::<Job>();
        let (tx, done) = channel::<Done>();
        let repaint = ctx.clone();
        std::thread::Builder::new().name("field scene".into()).spawn(move || worker(rx, tx, repaint)).expect("field scene thread");
        let gpu = gpu.then(|| (Render3d::new(), None));
        View {
            jobs,
            done,
            asked: None,
            gpu,
            turn: Turn::default(),
            texture: None,
            shown: None,
            notes: vec![],
            drawing: None,
            pick: None,
            making_pick: None,
            probe: false,
            pins: vec![],
            pins_read: None,
            pin_menu: None,
            linked_seen: None,
        }
    }

    /// The latest drawing with its surfaces ready to be picked; None while they are being made.
    fn picker(&mut self, ctx: &egui::Context) -> Option<(Arc<Drawing>, Arc<DrawingPick>)> {
        let d = self.drawing.clone()?;
        if let Some((made_for, p)) = &self.pick {
            if Arc::ptr_eq(made_for, &d) {
                return Some((d, p.clone()));
            }
        }
        if let Some((made_for, rx)) = &self.making_pick {
            if Arc::ptr_eq(made_for, &d) {
                return match rx.try_recv() {
                    Ok(p) => {
                        let p = Arc::new(p);
                        self.pick = Some((d.clone(), p.clone()));
                        self.making_pick = None;
                        Some((d, p))
                    }
                    Err(TryRecvError::Empty) => None,
                    Err(TryRecvError::Disconnected) => {
                        self.making_pick = None;
                        None
                    }
                };
            }
        }
        let (tx, rx) = channel();
        let (of, repaint) = (d.clone(), ctx.clone());
        let made = std::thread::Builder::new().name("probe".into()).spawn(move || {
            // a drawing that cannot be read shows no values, and is not tried again
            let pick = guard::caught(|| DrawingPick::new(&of)).unwrap_or_else(|_| DrawingPick::new(&Drawing::default()));
            if tx.send(pick).is_ok() {
                repaint.request_repaint();
            }
        });
        if made.is_ok() {
            self.making_pick = Some((d, rx));
        }
        None
    }

    /// The hover probe and the pins over the view `resp`: `screen` places a point of the drawing
    /// on the screen (None behind the eye), `ray` gives the ray under a screen position (None off
    /// the scene). The pins' menus put their commands in `out`.
    #[allow(clippy::too_many_arguments)]
    fn probe_ui(
        &mut self,
        ui: &egui::Ui,
        resp: &egui::Response,
        scene: &FieldScene,
        screen: &dyn Fn([f32; 3]) -> Option<Pos2>,
        ray: &dyn Fn(Pos2) -> Option<([f32; 3], [f32; 3])>,
        out: &mut Vec<Command>,
        act: &mut Option<ViewAct>,
    ) {
        let active = self.probe || ui.input(|i| i.modifiers.command);
        if !active && self.pins.is_empty() {
            resp.context_menu(|ui| view_menu(ui, act));
            return;
        }
        let rect = resp.rect;
        let Some((d, pick)) = self.picker(ui.ctx()) else {
            if let (true, Some(p)) = (active, resp.hover_pos()) {
                crate::views3d::hover_label(ui, rect, p, "reading the scene…");
            }
            return;
        };
        let size = drawing_size(&d);
        // the pins follow newer fields: read again where they are
        if !self.pins_read.as_ref().is_some_and(|r| Arc::ptr_eq(r, &d)) {
            for pin in &mut self.pins {
                let from = [0, 1, 2].map(|k| pin.point[k] - 1e-3 * size * pin.dir[k]);
                if let Some(h) = pick.hit(&d, from, pin.dir).filter(|h| distance(h.point, pin.point) < 2e-3 * size) {
                    pin.reading = read(&d, &h);
                    pin.text = fluidcraft_api::scenes::probe_text(scene, &d, &pin.reading);
                }
            }
            self.pins_read = Some(d.clone());
        }
        // what the mouse is on
        let mut under = None;
        if let Some(p) = resp.hover_pos().filter(|_| active && !resp.dragged()) {
            if let Some((h, dir)) = ray(p).and_then(|(o, dir)| pick.hit(&d, o, dir).map(|h| (h, dir))) {
                let r = read(&d, &h);
                let text = fluidcraft_api::scenes::probe_text(scene, &d, &r);
                crate::views3d::hover_label(ui, rect, p, &text);
                under = Some(Pin { point: r.point, dir, reading: r, text });
            }
        }
        // the pins, faint where something hides them
        let painter = ui.painter_at(rect);
        let accent = ui.visuals().selection.bg_fill;
        let mut at = vec![];
        for pin in &self.pins {
            let Some(s) = screen(pin.point).filter(|s| rect.contains(*s)) else {
                at.push(None);
                continue;
            };
            let hidden = ray(s).and_then(|(o, dir)| pick.hit(&d, o, dir)).is_none_or(|h| distance(h.point, pin.point) > 5e-3 * size);
            let fade = |c: Color32| if hidden { c.gamma_multiply(0.35) } else { c };
            painter.circle(s, 5.0, fade(accent), Stroke::new(1.5, fade(Color32::WHITE)));
            let galley = painter.layout_no_wrap(pin.text.clone(), egui::FontId::proportional(12.0), fade(ui.visuals().text_color()));
            let corner = s + egui::vec2(10.0, -0.5 * galley.size().y);
            painter.rect_filled(Rect::from_min_size(corner, galley.size()).expand(3.0), 3.0, fade(ui.visuals().window_fill).gamma_multiply(0.9));
            painter.galley(corner, galley, fade(ui.visuals().text_color()));
            at.push(Some(s));
        }
        // a click pins what the probe reads; right-clicking a pin opens its menu
        if active && resp.clicked() {
            if let Some(pin) = under {
                self.pins.push(pin);
            }
        }
        if resp.secondary_clicked() {
            let near = |p: Pos2| at.iter().enumerate().filter_map(|(i, s)| s.map(|s| (i, s.distance(p)))).filter(|(_, d)| *d < 10.0).min_by(|a, b| a.1.total_cmp(&b.1)).map(|(i, _)| i);
            self.pin_menu = resp.interact_pointer_pos().and_then(near);
        }
        let mut remove = None;
        resp.context_menu(|ui| match self.pin_menu.and_then(|i| self.pins.get(i).map(|p| (i, p))) {
            Some((i, pin)) => {
                pin_menu(ui, scene, pin, size, out);
                ui.separator();
                if ui.button("Remove pin").clicked() {
                    remove = Some(Some(i));
                    ui.close();
                }
                if ui.button("Remove all pins").clicked() {
                    remove = Some(None);
                    ui.close();
                }
            }
            None => view_menu(ui, act),
        });
        match remove {
            Some(Some(i)) => {
                self.pins.remove(i);
                self.pin_menu = None;
            }
            Some(None) => {
                self.pins.clear();
                self.pin_menu = None;
            }
            None => {}
        }
    }
}

/// What the right-click menu over a scene asks for.
enum ViewAct {
    Copy,
    Paste,
}

/// The menu over a scene without a pin under the mouse: Copy view and Paste view.
fn view_menu(ui: &mut egui::Ui, act: &mut Option<ViewAct>) {
    if ui.button("Copy view").on_hover_text(glossary_tip("Copy view")).clicked() {
        *act = Some(ViewAct::Copy);
        ui.close();
    }
    if ui.button("Paste view").on_hover_text("Look from the view the clipboard holds").clicked() {
        *act = Some(ViewAct::Paste);
        ui.close();
    }
}

fn glossary_tip(word: &str) -> String {
    fluidcraft_api::glossary::lookup(word).map(fluidcraft_api::glossary::tooltip).unwrap_or_default()
}

/// Put how a scene is seen on the clipboard, as JSON that Paste view reads in any scene.
fn copy_view(ctx: &egui::Context, v: Look) {
    if let Ok(text) = serde_json::to_string_pretty(&v) {
        ctx.copy_text(text);
    }
}

/// Whether two cameras look the same (to a micrometre or so): linked views must not chase
/// each other over rounding.
fn same_look(a: &Look, b: &Look) -> bool {
    match (a, b) {
        (Look::Custom { eye: e1, target: t1, up: u1 }, Look::Custom { eye: e2, target: t2, up: u2 }) => {
            let close = |x: &[f64; 3], y: &[f64; 3]| (0..3).all(|k| (x[k] - y[k]).abs() <= 1e-4 * (1.0 + x[k].abs()));
            close(e1, e2) && close(t1, t2) && close(u1, u2)
        }
        _ => a == b,
    }
}

/// The command that sets scene `name` to `scene` (`object.set`: one undo step), when it exists.
fn set_scene_command(case: &fluidcraft::case::Case, name: &str, scene: &FieldScene) -> Option<Command> {
    let mut json = serde_json::to_value(case.scenes.by_name(name)?).ok()?;
    let new = serde_json::to_value(scene).ok()?;
    for (k, v) in new.as_object()? {
        json[k.as_str()] = v.clone();
    }
    for k in ["clip", "picture"] {
        if new.get(k).is_none() {
            json.as_object_mut()?.remove(k);
        }
    }
    Some(Command::Exec("object.set".into(), serde_json::json!({"kind": fluidcraft::case::Kind::Scene, "name": name, "object": json})))
}

/// The command that makes scene `name` look from `view`.
fn set_view_command(case: &fluidcraft::case::Case, name: &str, view: Look) -> Option<Command> {
    let Some(fluidcraft::case::SceneKind::Field(f)) = case.scenes.by_name(name).map(|s| &s.kind) else { return None };
    let mut f = f.clone();
    f.view = view;
    set_scene_command(case, name, &f)
}

/// The largest side of what `d` draws, m.
fn drawing_size(d: &Drawing) -> f32 {
    d.bounds.map_or(1.0, |(lo, hi)| (0..3).map(|k| hi[k] - lo[k]).fold(0.0f32, f32::max)).max(1e-9)
}

fn distance(a: [f32; 3], b: [f32; 3]) -> f32 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// The point probe report that reads the field a reading is of: the pressure, the velocity
/// magnitude or a component of it. None for any other field.
fn probe_quantity(scene: &FieldScene, r: &Reading) -> Option<fluidcraft::case::ProbeQuantity> {
    use fluidcraft::case::ProbeQuantity as Q;
    let ColorBy::Field { field, .. } = &scene.displayers.get(r.displayer?)?.color else { return None };
    match (field.name.as_str(), field.component) {
        ("Pressure", _) => Some(Q::Pressure),
        ("Velocity", Component::Magnitude) => Some(Q::Speed),
        ("Velocity", Component::X) => Some(Q::VelocityX),
        ("Velocity", Component::Y) => Some(Q::VelocityY),
        ("Velocity", Component::Z) => Some(Q::VelocityZ),
        _ => None,
    }
}

/// A pin's menu: a point probe report of the field shown there (of a quantity picked from a list
/// when the field is none a report can read) and a point part, a hair off the surface towards
/// the eye so they lie in the flow; both through the command layer.
fn pin_menu(ui: &mut egui::Ui, scene: &FieldScene, pin: &Pin, size: f32, out: &mut Vec<Command>) {
    let at: [f64; 3] = [0, 1, 2].map(|k| (pin.point[k] - 1e-3 * size * pin.dir[k]) as f64);
    let report = |q: fluidcraft::case::ProbeQuantity| {
        let name = format!("Probe, {}", q.label().to_lowercase());
        Command::Exec("report.add".into(), serde_json::json!({"report": {"name": name, "type": "probe", "at": at, "quantity": q}}))
    };
    let help = |t: &str| fluidcraft_api::glossary::lookup(t).map(fluidcraft_api::glossary::tooltip).unwrap_or_default();
    match probe_quantity(scene, &pin.reading) {
        Some(q) => {
            let hint = format!("A report of the {} at this point over the run, as the tree's New report > Point probe makes", q.label().to_lowercase());
            if ui.button("Create point probe report").on_hover_text(hint).clicked() {
                out.push(report(q));
                ui.close();
            }
        }
        None => {
            ui.menu_button("Create point probe report", |ui| {
                for q in fluidcraft::case::ProbeQuantity::ALL {
                    if ui.button(q.label()).clicked() {
                        out.push(report(q));
                        ui.close();
                    }
                }
            })
            .response
            .on_hover_text("A point probe report reads the pressure or the velocity: pick which");
        }
    }
    if ui.button("Create point part").on_hover_text(help("Derived part")).clicked() {
        out.push(Command::Exec("derived_part.add".into(), serde_json::json!({"part": {"name": "Point probe", "shape": {"type": "point", "at": at}}})));
        ui.close();
    }
}

/// The highlight over a drawing: what it covers, the highlight as a drawing of its own, and the
/// drawing with it for CPU pictures (made when one is asked for).
struct Lit {
    highlight: Highlighted,
    overlay: Option<Arc<Drawing>>,
    with: Option<Arc<Drawing>>,
}

/// Makes the drawing (kept while its key stays the same) of the latest job with its highlight,
/// and its picture when one is asked for.
fn worker(jobs: Receiver<Job>, done: Sender<Done>, repaint: egui::Context) {
    let mut kept: Option<(String, Arc<Drawing>)> = None;
    let mut lit: Option<Lit> = None;
    while let Ok(mut job) = jobs.recv() {
        while let Ok(newer) = jobs.try_recv() {
            job = newer;
        }
        let d = match &kept {
            Some((k, d)) if *k == job.key => d.clone(),
            _ => {
                let live = job.live.clone();
                let made =
                    guard::caught(|| fluidcraft_api::scenes::drawing_with(&job.scene, &job.set, &job.functions, &job.geometry, &job.parts, &job.meshes, &job.symmetry, live));
                let d = Arc::new(made.unwrap_or_else(|e| Drawing { notes: vec![format!("this scene could not be drawn. {e}")], ..Default::default() }));
                kept = Some((job.key.clone(), d.clone()));
                lit = None;
                d
            }
        };
        let mut l = match lit.take() {
            Some(l) if l.highlight == job.highlight => l,
            _ => Lit {
                overlay: guard::caught(|| fluidcraft_post::highlight::overlay(&d, &job.highlight)).ok().flatten().map(Arc::new),
                highlight: job.highlight.clone(),
                with: None,
            },
        };
        let image = job.picture.and_then(|p| {
            let with = l.with.get_or_insert_with(|| match &l.overlay {
                Some(o) => {
                    let mut w = (*d).clone();
                    w.primitives.extend(o.primitives.iter().cloned());
                    Arc::new(w)
                }
                None => d.clone(),
            });
            Some((guard::caught(|| picture(with, &job.scene, p)).ok()?, p))
        });
        let overlay = l.overlay.clone();
        lit = Some(l);
        if done.send(Done { drawing: d, overlay, image }).is_err() {
            return;
        }
        repaint.request_repaint();
    }
}

/// The CPU picture of `d`, turned as `p` says.
fn picture(d: &Drawing, scene: &FieldScene, p: Picture) -> egui::ColorImage {
    let opts = options(scene, &p);
    let im = render(d, &camera(d, scene, &p, &opts), &opts);
    egui::ColorImage::from_rgba_unmultiplied([im.width as usize, im.height as usize], &im.rgba)
}

/// How the CPU picture `p` of `scene` is drawn.
fn options(scene: &FieldScene, p: &Picture) -> RenderOptions {
    RenderOptions {
        width: p.size[0].max(16),
        height: p.size[1].max(16),
        axes: scene.axes,
        scale_factor: p.pixels_per_point,
        supersample: if p.smooth { 2 } else { 1 },
        ..Default::default()
    }
}

/// The camera of the CPU picture `p` of `d`: the scene's view, turned, zoomed and panned.
fn camera(d: &Drawing, scene: &FieldScene, p: &Picture, opts: &RenderOptions) -> Camera {
    let mut cam = Camera::fit(&scene.view, d.focus.unwrap_or_else(|| bounds(d)), opts.scene_aspect(d));
    cam.orbit(p.turn.yaw, -p.turn.pitch);
    cam.zoom(p.turn.zoom);
    let h = p.size[1].max(1) as f32 / p.pixels_per_point;
    cam.pan(p.turn.pan.x / h, p.turn.pan.y / h);
    cam
}

fn bounds(d: &Drawing) -> ([f32; 3], [f32; 3]) {
    d.bounds.unwrap_or(([-0.5; 3], [0.5; 3]))
}

/// The field scenes' views, and what they are drawn from.
#[derive(Default)]
pub struct FieldViews {
    views: HashMap<String, View>,
    /// The latest fields: live from the run, or its last ones.
    pub fields: Option<Arc<FieldSet>>,
    /// The part's triangles for lattice zones, with the part file and scale they came from.
    geometry: Option<(String, Arc<Vec<Geometry>>)>,
    /// The derived parts' triangles from files, with what they were read from.
    meshes: Option<(String, Arc<Vec<Geometry>>)>,
    /// The window's graphics card, when eframe draws with wgpu.
    rs: Option<RenderState>,
    /// Saved fields being read (a case was opened).
    loading: Option<Receiver<Arc<FieldSet>>>,
    /// To draw again when they have been read.
    ctx: Option<egui::Context>,
    /// What every field scene highlights: what is selected in the tree, or the surfaces a
    /// panel's list has the mouse over.
    pub highlight: Highlighted,
    /// Before any run: the solver's generated mesh as fields (its cells' volume and quality), or
    /// why it could not be read, with the hash of the mesh.
    mesh: Option<(String, Result<Arc<FieldSet>, String>)>,
    /// That mesh being read, with its hash.
    mesh_loading: Option<(String, Receiver<Result<FieldSet, String>>)>,
    /// What to do to see field scenes before a run (generate the mesh), when there is something.
    pub before_run_hint: Option<String>,
    /// The live values of the moment the fields show and the symmetry planes, made by the app
    /// when the fields or the reports change ([`FieldViews::set_extras`]).
    extras: Option<(String, fluidcraft_post::live::Live, Vec<fluidcraft_case::scene::Mirror>)>,
    /// Link views: turning one open scene turns the others (this window only, not the case).
    pub link_views: bool,
    /// The camera the linked scenes share now.
    linked: Option<Look>,
    /// Clipping switched off for a moment (this window only): the scenes draw whole.
    pub clip_off: bool,
    /// The name typed in Views > Save current view as.
    view_name: String,
}

impl FieldViews {
    pub fn new(cc: &eframe::CreationContext<'_>) -> FieldViews {
        FieldViews { rs: cc.wgpu_render_state.clone(), ctx: Some(cc.egui_ctx.clone()), ..Default::default() }
    }

    /// A different case may reuse the same scene names in another coordinate system.
    /// Keep the graphics context and window preferences, but no scene data or cameras.
    pub fn reset_case(&mut self) {
        *self = Self { rs: self.rs.clone(), ctx: self.ctx.clone(), link_views: self.link_views, clip_off: self.clip_off, ..Default::default() };
    }

    /// Where the 3D view of scene `name` looks from now (for "Render in Blender"); None when
    /// it has not been shown on the GPU.
    pub fn camera(&self, name: &str) -> Option<fluidcraft_post::Camera> {
        self.views.get(name)?.gpu.as_ref()?.0.outside_camera()
    }

    /// How scene `name`'s 3D view is turned, for linked cameras (None without a 3D view on the
    /// graphics card).
    pub fn pose(&self, name: &str) -> Option<crate::layout::Pose> {
        let c = self.views.get(name)?.gpu.as_ref()?.0.camera();
        Some(crate::layout::Pose { yaw: c.yaw, pitch: c.pitch, roll: c.roll, zoom: c.zoom, pan: c.pan })
    }

    /// Turn scene `name`'s 3D view as `p` says (what each scene looks at stays its own).
    pub fn set_pose(&mut self, name: &str, p: crate::layout::Pose) {
        if let Some((r, _)) = self.views.get_mut(name).and_then(|v| v.gpu.as_mut()) {
            let c = r.camera_mut();
            (c.yaw, c.pitch, c.roll, c.zoom, c.pan) = (p.yaw, p.pitch, p.roll, p.zoom, p.pan);
        }
    }

    /// Whether the live values and symmetry planes held are those of `key` (the app makes them
    /// again when the fields or the reports change).
    pub fn extras_are(&self, key: &str) -> bool {
        self.extras.as_ref().is_some_and(|(k, _, _)| k == key)
    }

    /// The live values of the moment the fields show and the symmetry planes of the set-up.
    pub fn set_extras(&mut self, key: String, live: fluidcraft_post::live::Live, symmetry: Vec<fluidcraft_case::scene::Mirror>) {
        self.extras = Some((key, live, symmetry));
    }

    /// New fields from the run.
    pub fn set_fields(&mut self, f: Arc<FieldSet>) {
        self.fields = Some(f);
        self.loading = None;
    }

    /// Read the latest saved fields of the case's `runs` in the output folder `output` (the last
    /// fields of the first of them that saved some) on a thread of their own, as STAR-CCM+ shows the
    /// solution kept in a case it opens. They show once read, unless a run has started or the case
    /// changed by then.
    pub fn load_saved(&mut self, output: std::path::PathBuf, runs: Vec<(u32, std::path::PathBuf)>) {
        let (tx, rx) = channel();
        let ctx = self.ctx.clone();
        std::thread::Builder::new()
            .name("saved fields".into())
            .spawn(move || {
                if let Some(f) = runs.iter().find_map(|(run, _)| guard::attempt(|| fluidcraft_api::fields::load(&output, *run, None)).ok()) {
                    if let (Ok(()), Some(ctx)) = (tx.send(Arc::new(f)), ctx) {
                        ctx.request_repaint();
                    }
                }
            })
            .expect("saved fields thread");
        self.loading = Some(rx);
    }

    /// Before any run, field scenes show the solver's generated mesh, whose hash is `hash` (None:
    /// not generated, or not a finite-volume mesh), with its cells' volume and quality as fields to
    /// colour by and threshold. It is read on a thread of its own, once per mesh.
    pub fn mesh_before_run(&mut self, case: &fluidcraft::case::Case, case_file: Option<std::path::PathBuf>, hash: Option<String>) {
        let Some(hash) = hash else {
            self.mesh = None;
            self.mesh_loading = None;
            return;
        };
        if self.mesh.as_ref().is_some_and(|(h, _)| *h == hash) || self.mesh_loading.as_ref().is_some_and(|(h, _)| *h == hash) {
            return;
        }
        let (tx, rx) = channel();
        let (case, ctx) = (case.clone(), self.ctx.clone());
        let spawned = std::thread::Builder::new().name("mesh fields".into()).spawn(move || {
            if let (Ok(()), Some(ctx)) = (tx.send(guard::attempt(|| fluidcraft_api::fields::mesh_set(&case, case_file.as_deref(), None, false))), ctx) {
                ctx.request_repaint();
            }
        });
        if spawned.is_ok() {
            self.mesh_loading = Some((hash, rx));
        }
    }

    /// Take saved fields that have been read (every frame).
    pub fn poll(&mut self) {
        if let Some((hash, rx)) = &self.mesh_loading {
            match rx.try_recv() {
                Ok(r) => {
                    self.mesh = Some((hash.clone(), r.map(Arc::new)));
                    self.mesh_loading = None;
                }
                Err(std::sync::mpsc::TryRecvError::Disconnected) => self.mesh_loading = None,
                Err(std::sync::mpsc::TryRecvError::Empty) => {}
            }
        }
        if let Some(rx) = &self.loading {
            match rx.try_recv() {
                Ok(f) => {
                    self.fields = Some(f);
                    self.loading = None;
                }
                Err(std::sync::mpsc::TryRecvError::Disconnected) => self.loading = None,
                Err(std::sync::mpsc::TryRecvError::Empty) => {}
            }
        }
    }

    /// Forget the fields (a new case, or a run that starts over). The views keep how they are
    /// turned.
    pub fn clear(&mut self) {
        self.fields = None;
        self.loading = None;
        for v in self.views.values_mut() {
            v.asked = None;
            v.texture = None;
            v.shown = None;
            v.notes.clear();
            v.drawing = None;
            v.pick = None;
            v.making_pick = None;
        }
    }

    /// The part's triangles for lattice zones, read once per part.
    pub fn part_geometry(&mut self, case: &fluidcraft::case::Case) -> Arc<Vec<Geometry>> {
        let key = format!("{:?}|{}|{:?}", case.tunnel.stl, case.tunnel.scale, case.parts_in_lab());
        match &self.geometry {
            Some((k, g)) if *k == key => g.clone(),
            _ => {
                let g = Arc::new(fluidcraft_api::scenes::part_geometry(case));
                self.geometry = Some((key, g.clone()));
                g
            }
        }
    }

    /// The triangles of the derived parts read from files, read again when a file changes.
    pub fn part_meshes(&mut self, case: &fluidcraft::case::Case) -> Arc<Vec<Geometry>> {
        let key = fluidcraft_api::scenes::part_meshes_key(case);
        match &self.meshes {
            Some((k, g)) if *k == key => g.clone(),
            _ => {
                let g = Arc::new(fluidcraft_api::scenes::part_meshes(case));
                self.meshes = Some((key, g.clone()));
                g
            }
        }
    }

    /// What the colour bars of scene `name` span as it is drawn: their titles, the lowest and the
    /// highest value.
    pub fn ranges(&self, name: &str) -> Vec<(String, f64, f64)> {
        let d = self.views.get(name).and_then(|v| v.drawing.as_ref());
        d.map_or_else(Vec::new, |d| d.scales.iter().map(|s| (s.title.clone(), s.min, s.max)).collect())
    }

    /// How the 3D view of scene `name` looks now, as a custom view (with a graphics card, once
    /// the scene has been opened).
    pub fn current_view(&self, name: &str) -> Option<fluidcraft_case::scene::View> {
        self.views.get(name).and_then(|v| v.gpu.as_ref()).map(|(r, _)| r.camera().as_view())
    }

    /// The scene `name` in `ui`: the 3D view, its notes, and the mouse to turn it. What the pins' menus
    /// ask for comes back as commands. `running`: the case's run goes; `saved`: the fields are those of
    /// a saved state that is open.
    pub fn ui(&mut self, ui: &mut egui::Ui, case: &fluidcraft::case::Case, name: &str, scene: &FieldScene, running: bool, saved: bool) -> Vec<Command> {
        let mut out = vec![];
        // before any run: the mesh, with its cells' volume and quality as fields
        let before_run = match (&self.fields, &self.mesh) {
            (None, Some((_, Ok(m)))) if !running => Some(m.clone()),
            _ => None,
        };
        let Some(set) = self.fields.clone().or(before_run.clone()) else {
            let text = match (&self.mesh, &self.before_run_hint) {
                _ if running => "The scene appears with the first fields from the run.".to_string(),
                _ if self.loading.is_some() => "Reading the fields the run saved…".to_string(),
                _ if self.mesh_loading.is_some() => "Reading the mesh…".to_string(),
                (Some((_, Err(e))), _) => format!("Run the case to see this scene: it is drawn from the solution's fields. Before a run it shows the mesh, which cannot be read now: {e}."),
                (_, Some(hint)) => format!("Run the case to see this scene: it is drawn from the solution's fields. {hint}"),
                _ => "Run the case to see this scene: it is drawn from the solution's fields.".to_string(),
            };
            ui.centered_and_justified(|ui| ui.weak(text));
            return out;
        };
        let geometry = self.part_geometry(case);
        let functions = fluidcraft_api::scenes::functions(case);
        let parts = fluidcraft_api::scenes::derived_parts(case);
        let meshes = self.part_meshes(case);
        // Clipping off (toolbar): the scene is drawn whole
        let mut whole = scene.clone();
        if self.clip_off {
            whole.clip.clear();
        }
        let scene_drawn = &whole;
        let (symmetry, live, extras_key) = match &self.extras {
            Some((k, l, s)) => (s.clone(), Some(l.clone()), k.clone()),
            None => (vec![], None, String::new()),
        };
        // (the colour bars are read in the preferred units)
        let units = fluidcraft_case::units::changes();
        let key =
            format!("{}|{:?}|{:?}|{}|{:?}|{}|{}|{units}", set.revision, scene_drawn, functions, Arc::as_ptr(&geometry) as usize, parts, Arc::as_ptr(&meshes) as usize, extras_key);
        let (link_on, saved_views) = (self.link_views, case.views.iter().map(|v| (v.name.clone(), v.camera)).collect::<Vec<_>>());
        let highlight = self.highlight.clone();
        let ctx = ui.ctx().clone();
        let gpu = self.rs.is_some();
        let view = self.views.entry(name.to_string()).or_insert_with(|| View::new(&ctx, gpu));
        while let Ok(d) = view.done.try_recv() {
            view.notes = d.drawing.notes.clone();
            view.drawing = Some(d.drawing.clone());
            if let Some((image, p)) = d.image {
                match &mut view.texture {
                    Some(t) => t.set(image, TextureOptions::LINEAR),
                    None => view.texture = Some(ctx.load_texture(format!("field scene {name}"), image, TextureOptions::LINEAR)),
                }
                view.shown = Some(p);
            }
            if let Some((r, _)) = &mut view.gpu {
                r.set_drawing(d.drawing);
                r.set_overlay(d.overlay);
            }
        }

        // caption: when the fields are from, and the probe
        ui.horizontal_wrapped(|ui| {
            if before_run.is_some() {
                ui.weak(format!("Before a run: the cells of the mesh \"{}\", with their Cell volume, Non-orthogonality, Skewness, Volume change and Aspect ratio to colour by or threshold", case.solver.mesh));
            } else {
                let live = match (saved, running) {
                    (true, _) => "saved state",
                    (false, true) => "live",
                    (false, false) => "end of the run",
                };
                let when = if set.steady { format!("Iteration {}", set.step) } else { format!("Step {}, {}", set.step, time_text(set.time)) };
                ui.weak(format!("{when}  ({live})"));
            }
            if view.gpu.is_none() {
                ui.weak("· drag to turn, right-drag to pan, wheel to zoom, double-click to reset");
            }
            ui.separator();
            let tip = fluidcraft_api::glossary::lookup("Probe").map(fluidcraft_api::glossary::tooltip).unwrap_or_default();
            ui.toggle_value(&mut view.probe, "Probe").on_hover_text(tip);
            let current = view.gpu.as_ref().map(|(r, _)| r.camera().as_view()).unwrap_or(scene.view);
            ui.menu_button("Views", |ui| {
                ui.set_min_width(200.0);
                for (n, cam) in &saved_views {
                    if ui.button(n).on_hover_text("Look from this named view").clicked() {
                        out.extend(set_view_command(case, name, *cam));
                        ui.close();
                    }
                }
                if !saved_views.is_empty() {
                    ui.separator();
                }
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(&mut self.view_name).hint_text("name").desired_width(100.0));
                    let ok = !self.view_name.trim().is_empty();
                    if ui.add_enabled(ok, egui::Button::new("Save current view")).on_hover_text("Keep how the scene is seen now under this name, for any scene to look from").clicked() {
                        out.push(Command::Edit(fluidcraft::case::Edit::AddView { name: self.view_name.trim().to_string(), from_scene: None, camera: Some(current) }));
                        self.view_name.clear();
                        ui.close();
                    }
                });
                if !saved_views.is_empty() {
                    ui.menu_button("Delete view", |ui| {
                        for (n, _) in &saved_views {
                            if ui.button(n).clicked() {
                                out.push(Command::Edit(fluidcraft::case::Edit::DeleteView { name: n.clone() }));
                                ui.close();
                            }
                        }
                    });
                }
                ui.separator();
                if ui.button("Copy view").on_hover_text(glossary_tip("Copy view")).clicked() {
                    copy_view(ui.ctx(), current);
                    ui.close();
                }
                if ui.button("Paste view").on_hover_text("Look from the view the clipboard holds").clicked() {
                    out.push(Command::PasteView(name.to_string()));
                    ui.close();
                }
            });
            ui.toggle_value(&mut self.link_views, "Link views").on_hover_text(glossary_tip("Link views"));
            if !scene.clip.is_empty() {
                let mut on = !self.clip_off;
                if ui.toggle_value(&mut on, "Clipping").on_hover_text(glossary_tip("Clip plane")).changed() {
                    self.clip_off = !on;
                }
            }
            if view.probe || !view.pins.is_empty() {
                ui.weak("hover a surface to read it, click to pin, right-click a pin for its menu");
            }
        });

        if let (Some((r, looks)), Some(rs)) = (&mut view.gpu, &self.rs) {
            // on the graphics card: the worker makes the drawing, the view turns it at once
            if *looks != Some(scene.view) {
                r.set_view(&scene.view);
                *looks = Some(scene.view);
            }
            r.show_axes = scene.axes;
            r.picture_spec = scene.picture;
            // Link views: the scene turned last gives its camera to the others
            if link_on {
                let cur = r.camera().as_view();
                match (self.linked, view.linked_seen) {
                    (Some(l), seen) if seen != Some(l) && !same_look(&l, &cur) => {
                        r.set_view(&l);
                        view.linked_seen = Some(l);
                    }
                    (_, seen) if seen.is_none_or(|x| !same_look(&x, &cur)) => {
                        self.linked = Some(cur);
                        view.linked_seen = Some(cur);
                    }
                    _ => {}
                }
            } else {
                view.linked_seen = None;
            }
            if view.asked.as_ref().is_none_or(|a| a.key != key || a.highlight != highlight) {
                let job = Job { key: key.clone(), scene: scene_drawn.clone(), set, functions, geometry, parts, meshes, picture: None, highlight: highlight.clone(), symmetry, live };
                view.asked = Some(Asked { key, picture: None, highlight });
                let _ = view.jobs.send(job);
            }
            let drawn = r.drawing().is_some();
            let resp = r.show(ui, Some(rs));
            let cam = *r.camera();
            if !drawn {
                ui.painter().text(resp.rect.center(), egui::Align2::CENTER_CENTER, "drawing…", egui::FontId::proportional(14.0), ui.visuals().weak_text_color());
            }
            let (min, size) = (resp.rect.min, resp.rect.size());
            let screen = |p: [f32; 3]| cam.project(p, size.x, size.y).map(|s| min + egui::vec2(s[0], s[1]));
            let ray = |p: Pos2| Some(cam.ray([p.x - min.x, p.y - min.y], size.x, size.y));
            if let Some(spec) = r.picture_done.take() {
                if scene.picture != Some(spec) {
                    let mut kept = scene.clone();
                    kept.picture = Some(spec);
                    out.extend(set_scene_command(case, name, &kept));
                }
            }
            let mut act = None;
            view.probe_ui(ui, &resp, scene, &screen, &ray, &mut out, &mut act);
            let current = cam.as_view();
            match act {
                Some(ViewAct::Copy) => copy_view(ui.ctx(), current),
                Some(ViewAct::Paste) => out.push(Command::PasteView(name.to_string())),
                None => {}
            }
            return out;
        }

        // without one: the worker makes the picture, again when it is turned
        for n in &view.notes {
            ui.colored_label(warning_text(ui), n);
        }
        let (rect, resp) = ui.allocate_exact_size(ui.available_size(), Sense::click_and_drag());
        crate::viewport::orbit_input(ui, rect, &resp, &mut view.turn.yaw, &mut view.turn.pitch, &mut view.turn.zoom, &mut view.turn.pan, (0.05, 100.0));
        if resp.double_clicked() {
            view.turn = Turn::default();
        }
        let ppp = ui.ctx().pixels_per_point();
        let size = [(rect.width() * ppp).round().max(16.0) as u32, (rect.height() * ppp).round().max(16.0) as u32];
        let moving = resp.dragged() || (resp.hovered() && ui.input(|i| i.smooth_scroll_delta != Vec2::ZERO));
        let want = Picture { turn: view.turn, size, pixels_per_point: ppp, smooth: !moving };
        // ask again when anything changed, and once more for smooth edges when the mouse stops
        let same = |p: &Picture| p.turn == want.turn && p.size == want.size && p.pixels_per_point == want.pixels_per_point;
        let changed = view.asked.as_ref().is_none_or(|a| a.key != key || a.highlight != highlight || !a.picture.as_ref().is_some_and(same));
        let smoother = !moving && view.asked.as_ref().and_then(|a| a.picture).is_some_and(|p| !p.smooth);
        if changed || smoother {
            let job = Job { key: key.clone(), scene: scene_drawn.clone(), set, functions, geometry, parts, meshes, picture: Some(want), highlight: highlight.clone(), symmetry, live };
            view.asked = Some(Asked { key, picture: Some(want), highlight });
            let _ = view.jobs.send(job);
        }
        match &view.texture {
            Some(t) => {
                ui.painter().image(t.id(), rect, Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)), Color32::WHITE);
            }
            None => {
                ui.painter().text(rect.center(), egui::Align2::CENTER_CENTER, "drawing…", egui::FontId::proportional(14.0), ui.visuals().weak_text_color());
            }
        }
        // the probe on the picture as it was made: its pixels are the view's points times ppp
        if let (Some(p), Some(d)) = (view.shown, view.drawing.clone()) {
            let opts = options(scene, &p);
            let cam = camera(&d, scene, &p, &opts);
            let (min, k) = (rect.min, p.pixels_per_point);
            let screen = |q: [f32; 3]| fluidcraft_post::pixel_of(&d, &cam, &opts, q).map(|s| min + egui::vec2(s[0], s[1]) / k);
            let ray = |q: Pos2| fluidcraft_post::pixel_ray(&d, &cam, &opts, [(q.x - min.x) * k, (q.y - min.y) * k]);
            let mut act = None;
            view.probe_ui(ui, &resp, scene, &screen, &ray, &mut out, &mut act);
            match act {
                Some(ViewAct::Copy) => copy_view(ui.ctx(), scene.view),
                Some(ViewAct::Paste) => out.push(Command::PasteView(name.to_string())),
                None => {}
            }
        }
        out
    }
}

/// A time for people: "0.250 s", "12.00 ms".
fn time_text(t: f64) -> String {
    if t == 0.0 || t.abs() >= 0.1 {
        format!("{t:.3} s")
    } else {
        format!("{:.2} ms", t * 1e3)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::ProbeQuantity;
    use fluidcraft_case::scene::{ColorScaleSpec, Displayer, FieldRef, Shape};

    #[test]
    fn a_pin_makes_the_point_probe_report_of_the_field_it_reads() {
        let coloured = |field: FieldRef| ColorBy::Field { field, scale: ColorScaleSpec::default() };
        let displayers = vec![
            Displayer::new("Hull", Shape::Surfaces { names: vec![] }, coloured(FieldRef::new("Pressure"))),
            Displayer::new("Plane", Shape::Section { origin: [0.0; 3], normal: [0.0, 0.0, 1.0] }, coloured(FieldRef::component("Velocity", Component::Y))),
            Displayer::new("Speed", Shape::Section { origin: [0.0; 3], normal: [1.0, 0.0, 0.0] }, coloured(FieldRef::new("Velocity"))),
            Displayer::new("Eddies", Shape::Section { origin: [0.0; 3], normal: [0.0, 1.0, 0.0] }, coloured(FieldRef::new("Turbulent kinetic energy"))),
            Displayer::new("Grey", Shape::Surfaces { names: vec![] }, ColorBy::default()),
        ];
        let scene = FieldScene { displayers, ..FieldScene::default() };
        let on = |i: Option<usize>| Reading { point: [0.0; 3], surface: None, displayer: i, field: None, shown: None, value: f64::NAN };
        assert_eq!(probe_quantity(&scene, &on(Some(0))), Some(ProbeQuantity::Pressure));
        assert_eq!(probe_quantity(&scene, &on(Some(1))), Some(ProbeQuantity::VelocityY));
        assert_eq!(probe_quantity(&scene, &on(Some(2))), Some(ProbeQuantity::Speed));
        // a field no report reads, one colour, and no displayer: the menu offers the list
        for i in [Some(3), Some(4), None, Some(9)] {
            assert_eq!(probe_quantity(&scene, &on(i)), None, "{i:?}");
        }
    }
}
