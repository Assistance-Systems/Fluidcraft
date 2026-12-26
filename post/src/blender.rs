// SPDX-License-Identifier: AGPL-3.0-or-later
//! A field scene over a run's saved time steps, written for Blender, so it can be rendered
//! photo-realistically (Cycles) as a still or a video.
//!
//! [`write`] takes one [`Drawing`] per time step and writes a folder:
//!
//! | File | What it holds |
//! |---|---|
//! | `scene.json` | the [`Manifest`]: frames (step, time), one group per displayer with its role and colour, the colour scales (one range over all frames, with the colour map's stops), camera, look, render settings |
//! | `frames/f00001.fcm` ... | each frame's meshes, one per group (format below); lines (streamlines, arrows) become tubes |
//! | `overlay/f00001.png` ... | the colour bars and the title with the frame's time, on a see-through picture the size of the render, laid over each rendered frame afterwards ([`crate::raster::overlay_only`]) |
//! | `fluidcraft_blender.py` | the Blender script that builds the scene from these files, renders it and makes the video |
//!
//! Each group becomes its own object and material in Blender, chosen by its [`Role`]: water for
//! a free surface (an isosurface of a volume fraction), paint for solid-coloured walls and parts,
//! a colour-map material reading the per-vertex scale position for field-coloured surfaces and
//! tubes. Colour scales get one range over all frames (the union of the frames' ranges) unless
//! the displayer fixes its own, so colours mean the same in every frame of a video.
//!
//! Frame file (little-endian): `FCMESH01`, u32 object count; per object: u32 group, u32 vertex
//! count, u32 triangle count, u32 flags (bit 0: values follow); f32 × 3 per vertex (position,
//! m, global frame); u32 × 3 per triangle; f32 per vertex (position on the group's colour
//! scale, 0..1; −1 = no value) when flagged.

use crate::camera::Camera;
use crate::colormap;
use crate::prim::{Drawing, LineSet, Primitive, Scale};
use crate::raster::{overlay_only, RenderOptions};
use fluidcraft_case::scene::{ColorBy, Colormap, FieldScene, RangeSpec, Shape};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

/// The Blender script, written beside the frames.
pub const SCRIPT: &str = include_str!("../blender/fluidcraft_blender.py");
/// Its file name.
pub const SCRIPT_NAME: &str = "fluidcraft_blender.py";
/// Stops of each colour map passed to Blender's colour ramp (Blender takes at most 32).
const RAMP_STOPS: usize = 32;
/// Sides of a tube around a line.
const TUBE_SIDES: usize = 8;

/// What a group of primitives is, which decides its material in Blender.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Role {
    /// An isosurface of a volume fraction: the water surface.
    FreeSurface,
    /// Walls or parts in one colour: the hull, the body.
    Body,
    /// A surface coloured by a field: sections, coloured walls, isosurfaces, thresholds.
    Field,
    /// Lines (streamlines, arrows, contour lines) as tubes, in a colour or coloured by a field.
    Lines,
    /// The edges of the domain's box.
    Outline,
}

impl Role {
    pub fn key(self) -> &'static str {
        match self {
            Role::FreeSurface => "free_surface",
            Role::Body => "body",
            Role::Field => "field",
            Role::Lines => "lines",
            Role::Outline => "outline",
        }
    }
}

/// How the Blender scene looks around the results.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Look {
    /// Ocean when the scene shows a free surface, studio otherwise.
    #[default]
    Auto,
    /// Soft studio light, light grey backdrop, a floor that takes shadows: for bodies in a tunnel.
    Studio,
    /// Sky and sun, water material on the free surface: for ships, lifeboats, waves.
    Ocean,
}

impl Look {
    pub fn parse(s: &str) -> Option<Look> {
        match s.to_ascii_lowercase().as_str() {
            "auto" | "" => Some(Look::Auto),
            "studio" => Some(Look::Studio),
            "ocean" | "sea" | "hav" => Some(Look::Ocean),
            _ => None,
        }
    }
}

/// Render quality: samples per pixel in Cycles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quality {
    /// Fast look (EEVEE where there is one).
    Preview,
    /// Cycles, 64 samples, denoised.
    Good,
    /// Cycles, 256 samples, denoised.
    Final,
}

impl Quality {
    pub fn parse(s: &str) -> Option<Quality> {
        match s.to_ascii_lowercase().as_str() {
            "preview" | "fast" => Some(Quality::Preview),
            "good" | "" => Some(Quality::Good),
            "final" | "best" => Some(Quality::Final),
            _ => None,
        }
    }
    fn key(self) -> &'static str {
        match self {
            Quality::Preview => "preview",
            Quality::Good => "good",
            Quality::Final => "final",
        }
    }
    fn samples(self) -> u32 {
        match self {
            Quality::Preview => 16,
            Quality::Good => 64,
            Quality::Final => 256,
        }
    }
}

/// One time step's drawing.
pub struct Frame {
    pub step: u64,
    pub time: f64,
    pub drawing: Drawing,
}

/// What to write.
pub struct Options {
    /// The scene's name, for titles and the video's file name.
    pub name: String,
    pub width: u32,
    pub height: u32,
    /// Frames per second of the video.
    pub fps: u32,
    pub look: Look,
    pub quality: Quality,
    /// The camera; None = the scene's view framing everything drawn in any frame.
    pub camera: Option<Camera>,
    /// Draw the domain's outline too (it is left out of photo-realistic pictures by default).
    pub outline: bool,
    /// Lay colour bars and the time over the frames.
    pub overlay: bool,
}

/// What [`write`] wrote.
#[derive(Clone, Debug)]
pub struct Written {
    pub dir: PathBuf,
    pub frames: usize,
    pub groups: Vec<(String, Role)>,
    pub look: Look,
    /// The Blender script.
    pub script: PathBuf,
}

/// A group: one displayer's surfaces, or its lines, or the outline.
#[derive(Clone, Debug)]
struct Group {
    name: String,
    role: Role,
    origin: Option<usize>,
    lines: bool,
    color: [f32; 4],
    /// Global scale index.
    scale: Option<usize>,
    /// A 3D model's material, which gives a group of its own.
    material: Option<crate::model::Material>,
}

/// One range per coloured displayer over all frames.
#[derive(Clone, Debug)]
struct GlobalScale {
    origin: usize,
    scale: Scale,
}

fn is_fraction(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n.contains("fraction") || n == "alpha" || n.contains("vof")
}

/// The role of displayer `i` of `scene` for its triangles.
fn surface_role(scene: &FieldScene, i: usize) -> Role {
    let Some(d) = scene.displayers.get(i) else { return Role::Field };
    match (&d.shape, &d.color) {
        (Shape::Isosurface { field, .. }, ColorBy::Solid { .. }) if is_fraction(&field.name) => Role::FreeSurface,
        (_, ColorBy::Solid { .. }) => Role::Body,
        _ => Role::Field,
    }
}

/// Lines of displayer `i` worth drawing as tubes: not the cell edges of a surface.
fn keeps_lines(scene: &FieldScene, i: usize) -> bool {
    let Some(d) = scene.displayers.get(i) else { return true };
    matches!(d.shape, Shape::Streamlines { .. } | Shape::Vectors { .. } | Shape::SurfaceStreamlines { .. } | Shape::ParticleTracks { .. }) || !d.edges
}

/// Value on `s` at position `t` (0..1): the inverse of [`Scale::position`].
fn value_at(s: &Scale, t: f32) -> f64 {
    let t = if s.reversed { 1.0 - t as f64 } else { t as f64 };
    if s.log && s.min > 0.0 && s.max > 0.0 {
        (s.min.ln() + t * (s.max.ln() - s.min.ln())).exp()
    } else {
        s.min + t * (s.max - s.min)
    }
}

fn map_key(m: &Colormap) -> &'static str {
    match m {
        Colormap::BlueRed => "blue-red",
        Colormap::CoolWarm => "cool-warm",
        Colormap::Viridis => "viridis",
        Colormap::Plasma => "plasma",
        Colormap::Grayscale => "grayscale",
        Colormap::Custom(_) => "custom",
    }
}

/// The colour ramp of a scale: (position, sRGB 0..1) stops; banded scales get two stops per
/// band edge so Blender's constant interpolation reproduces the bands.
fn ramp(s: &Scale) -> (Vec<(f32, [f32; 3])>, bool) {
    let c = |t: f32| colormap::rgb(&s.map, t).map(|v| v as f32 / 255.0);
    if s.levels > 0 && (s.levels as usize) <= RAMP_STOPS {
        let n = s.levels as f32;
        return ((0..s.levels).map(|k| (k as f32 / n, c((k as f32 + 0.5) / n))).collect(), true);
    }
    ((0..RAMP_STOPS).map(|k| k as f32 / (RAMP_STOPS - 1) as f32).map(|t| (t, c(t))).collect(), false)
}

/// The camera that frames everything in `frames` as the scene's view says (or the body, where it
/// is tiny in them: [`Drawing::focus`]), for a picture `aspect` wide.
fn default_camera(scene: &FieldScene, frames: &[Frame], aspect: f32) -> Camera {
    let mut lo = [f32::INFINITY; 3];
    let mut hi = [f32::NEG_INFINITY; 3];
    for f in frames {
        if let Some((a, b)) = f.drawing.focus.or(f.drawing.bounds) {
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(b[k]);
            }
        }
    }
    if lo[0] > hi[0] {
        (lo, hi) = ([-1.0; 3], [1.0; 3]);
    }
    Camera::fit(&scene.view, (lo, hi), aspect)
}

/// Size of a pixel at the camera's target, m.
fn pixel_size(cam: &Camera, height: u32) -> f32 {
    let h = if cam.fov_y > 0.0 {
        let d = (0..3).map(|k| (cam.eye[k] - cam.target[k]).powi(2)).sum::<f32>().sqrt();
        2.0 * d * (cam.fov_y / 2.0).tan()
    } else {
        cam.ortho_height
    };
    (h / height.max(1) as f32).max(1e-9)
}

/// Mesh being collected for one group in one frame.
#[derive(Default)]
struct Mesh {
    positions: Vec<[f32; 3]>,
    indices: Vec<u32>,
    values: Vec<f32>,
    has_values: bool,
}

impl Mesh {
    fn add_values(&mut self, vals: Option<Vec<f32>>, n: usize) {
        match vals {
            Some(v) => {
                if !self.has_values {
                    self.values = vec![-1.0; self.positions.len() - n];
                    self.has_values = true;
                }
                self.values.extend(v);
            }
            None if self.has_values => self.values.extend(std::iter::repeat_n(-1.0, n)),
            None => {}
        }
    }
}

/// Tubes around the polylines of `l`, `radius` m thick.
fn tubes(l: &LineSet, radius: f32, values: Option<&[f32]>, out: &mut Mesh) {
    let n = l.positions.len();
    let mut strips = l.strips.clone();
    if strips.len() < 2 {
        // no strips: pairs of points are segments
        strips = (0..=n / 2).map(|i| (2 * i) as u32).collect();
    }
    let mut vals = vec![];
    let start = out.positions.len();
    for w in strips.windows(2) {
        let (a, b) = (w[0] as usize, (w[1] as usize).min(n));
        if b < a + 2 {
            continue;
        }
        let pts = &l.positions[a..b];
        // frame carried along the line (parallel transport), so the tube does not twist
        let tangent = |i: usize| {
            let (p, q) = (pts[i.saturating_sub(1)], pts[(i + 1).min(pts.len() - 1)]);
            norm3(sub3(q, p))
        };
        let t0 = tangent(0);
        let pick = if t0[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let mut nrm = norm3(cross3(t0, pick));
        let base = out.positions.len() as u32;
        for (i, &p) in pts.iter().enumerate() {
            let t = tangent(i);
            // remove the tangent part, keep the rest
            let d = dot3(nrm, t);
            let cand = norm3(sub3(nrm, scale3(t, d)));
            if cand.iter().all(|v| v.is_finite()) && dot3(cand, cand) > 0.5 {
                nrm = cand;
            }
            let bin = cross3(t, nrm);
            for k in 0..TUBE_SIDES {
                let ang = k as f32 / TUBE_SIDES as f32 * std::f32::consts::TAU;
                let off = add3(scale3(nrm, ang.cos() * radius), scale3(bin, ang.sin() * radius));
                out.positions.push(add3(p, off));
                if let Some(v) = values {
                    vals.push(v.get(a + i).copied().unwrap_or(f32::NAN));
                }
            }
        }
        let ring = TUBE_SIDES as u32;
        for i in 0..pts.len() as u32 - 1 {
            for k in 0..ring {
                let (k1, r0, r1) = ((k + 1) % ring, base + i * ring, base + (i + 1) * ring);
                out.indices.extend([r0 + k, r1 + k, r1 + k1, r0 + k, r1 + k1, r0 + k1]);
            }
        }
    }
    let added = out.positions.len() - start;
    out.add_values(values.map(|_| vals.into_iter().map(|v| if v.is_nan() { -1.0 } else { v }).collect()), added);
}

fn sub3(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add3(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale3(a: [f32; 3], s: f32) -> [f32; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot3(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross3(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm3(a: [f32; 3]) -> [f32; 3] {
    let l = dot3(a, a).sqrt();
    if l > 0.0 {
        scale3(a, 1.0 / l)
    } else {
        [1.0, 0.0, 0.0]
    }
}

/// Write `frames` of `scene` to folder `dir` for Blender (see the module notes). The folder is
/// made; files of an earlier export there are replaced.
pub fn write(dir: &Path, scene: &FieldScene, frames: &[Frame], o: &Options) -> Result<Written, String> {
    if frames.is_empty() {
        return Err("no time steps to export: the run saved no fields".into());
    }
    let io = |e: std::io::Error| format!("writing {}: {e}", dir.display());
    for sub in ["frames", "overlay"] {
        let d = dir.join(sub);
        if d.exists() {
            std::fs::remove_dir_all(&d).map_err(io)?;
        }
        std::fs::create_dir_all(&d).map_err(io)?;
    }
    let (w, h) = (o.width.clamp(16, 8192), o.height.clamp(16, 8192));

    // one range per coloured displayer over all frames
    let mut scales: Vec<GlobalScale> = vec![];
    let fixed = |origin: usize| scene.displayers.get(origin).is_some_and(|d| matches!(&d.color, ColorBy::Field { scale, .. } if matches!(scale.range, RangeSpec::Fixed { .. })));
    for f in frames {
        let d = &f.drawing;
        for (p, origin) in d.primitives.iter().zip(d.origins.iter().chain(std::iter::repeat(&None))) {
            let si = match p {
                Primitive::Triangles(t) => t.scale,
                Primitive::Lines(l) => l.scale,
            };
            let (Some(si), Some(origin)) = (si, *origin) else { continue };
            let Some(s) = d.scales.get(si) else { continue };
            match scales.iter_mut().find(|g| g.origin == origin) {
                Some(g) if !fixed(origin) => {
                    g.scale.min = g.scale.min.min(s.min);
                    g.scale.max = g.scale.max.max(s.max);
                }
                Some(_) => {}
                None => scales.push(GlobalScale { origin, scale: s.clone() }),
            }
        }
    }

    // the camera, and the tube thickness from it
    let overlay_opts =
        RenderOptions { width: w, height: h, colour_bars: true, axes: false, title: Some(o.name.clone()), scale_factor: (h as f32 / 1080.0).max(0.5), ..Default::default() };
    let probe = Drawing { scales: scales.iter().map(|g| g.scale.clone()).collect(), ..Drawing::default() };
    let scene_rect = if o.overlay { overlay_only(&probe, &Camera::fit(&scene.view, ([0.0; 3], [1.0; 3]), 1.0), &overlay_opts).1 } else { [0, 0, w, h] };
    let scene_w = (scene_rect[2] - scene_rect[0]).max(1);
    let cam = o.camera.unwrap_or_else(|| default_camera(scene, frames, scene_w as f32 / h as f32));
    // shift the picture so the scene's middle sits in the middle of the part beside the colour bars
    let shift_x = (w - scene_w) as f32 / 2.0 / w.max(h) as f32;
    let px = pixel_size(&cam, h);

    // groups, found as frames name them
    let mut groups: Vec<Group> = vec![];
    let mut group_of = |origin: Option<usize>, lines: bool, color: [f32; 4], scale: Option<usize>, material: Option<&crate::model::Material>| -> Option<usize> {
        let same = |g: &Group| g.material.as_ref().map(|m| &m.name) == material.map(|m| &m.name);
        if let Some(i) = groups.iter().position(|g| g.origin == origin && g.lines == lines && same(g)) {
            return Some(i);
        }
        if let (Some(m), Some(i)) = (material, origin) {
            let d = scene.displayers.get(i);
            let name = d.map_or_else(|| format!("Displayer {i}"), |d| d.name.clone());
            let opacity = d.map_or(1.0, |d| d.opacity.clamp(0.0, 1.0) as f32) * m.opacity;
            let color = [m.color[0], m.color[1], m.color[2], opacity];
            groups.push(Group { name: format!("{name}: {}", m.name), role: Role::Body, origin, lines, color, scale: None, material: Some(m.clone()) });
            return Some(groups.len() - 1);
        }
        let (role, name) = match origin {
            None if !o.outline => return None,
            None => (Role::Outline, "Outline".to_string()),
            Some(i) => {
                if lines && !keeps_lines(scene, i) {
                    return None;
                }
                let name = scene.displayers.get(i).map_or_else(|| format!("Displayer {i}"), |d| d.name.clone());
                if lines {
                    (Role::Lines, format!("{name} (lines)"))
                } else {
                    (surface_role(scene, i), name)
                }
            }
        };
        let scale = origin.and(scale).and_then(|_| scales.iter().position(|g| Some(g.origin) == origin));
        // the displayer's own colour and opacity, where the primitive's may be a stand-in
        let color = match origin.and_then(|i| scene.displayers.get(i)) {
            Some(d) => {
                let rgb = match &d.color {
                    ColorBy::Solid { rgb } => *rgb,
                    ColorBy::Field { .. } => [color[0], color[1], color[2]],
                };
                [rgb[0], rgb[1], rgb[2], d.opacity.clamp(0.0, 1.0) as f32]
            }
            None => color,
        };
        groups.push(Group { name, role, origin, lines, color, scale, material: None });
        Some(groups.len() - 1)
    };

    let mut frame_rows = vec![];
    for (fi, f) in frames.iter().enumerate() {
        let d = &f.drawing;
        let mut meshes: HashMap<usize, Mesh> = HashMap::new();
        for (pi, (p, origin)) in d.primitives.iter().zip(d.origins.iter().copied().chain(std::iter::repeat(None))).enumerate() {
            let (lines, color, si) = match p {
                Primitive::Triangles(t) => (false, t.color, t.scale),
                Primitive::Lines(l) => (true, l.color, l.scale),
            };
            let Some(g) = group_of(origin, lines, color, si, d.material(pi)) else { continue };
            // positions on the frame's scale → on the global one
            let remap = |vals: &[f32]| -> Option<Vec<f32>> {
                let s = d.scales.get(si?)?;
                let gs = &scales.iter().find(|x| Some(x.origin) == origin)?.scale;
                Some(vals.iter().map(|t| if t.is_nan() { f32::NAN } else { gs.position(value_at(s, *t)) }).collect())
            };
            let m = meshes.entry(g).or_default();
            match p {
                Primitive::Triangles(t) => {
                    let base = m.positions.len() as u32;
                    let n = t.positions.len();
                    m.positions.extend_from_slice(&t.positions);
                    // slivers and triangles without area (a section cuts some cells right through a
                    // corner) are left out: Blender's smooth shading would take a wild normal from
                    // them and darken the faces around
                    let area = |tri: &[u32]| {
                        let [p, q, r] = [0, 1, 2].map(|k| t.positions.get(tri[k] as usize).copied().unwrap_or_default());
                        let (u, v) = ([q[0] - p[0], q[1] - p[1], q[2] - p[2]], [r[0] - p[0], r[1] - p[1], r[2] - p[2]]);
                        let f = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                        let w = [u, v, [r[0] - q[0], r[1] - q[1], r[2] - q[2]]].map(|e| e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
                        // twice the area against the longest edge squared: near zero for a sliver
                        (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt() / w[0].max(w[1]).max(w[2]).max(1e-30)
                    };
                    for tri in t.indices.as_chunks::<3>().0.iter().filter(|tri| area(&tri[..]) > 1e-4) {
                        m.indices.extend(tri.iter().map(|i| i + base));
                    }
                    let v = if t.values.len() == n { remap(&t.values) } else { None };
                    m.add_values(v.map(|v| v.into_iter().map(|x| if x.is_nan() { -1.0 } else { x }).collect()), n);
                }
                Primitive::Lines(l) => {
                    let r = 0.5 * l.width.max(1.5) * px;
                    let v = if l.values.len() == l.positions.len() { remap(&l.values) } else { None };
                    tubes(l, r, v.as_deref(), m);
                }
            }
        }
        // the frame's meshes
        let mut buf: Vec<u8> = b"FCMESH01".to_vec();
        let mut keys: Vec<usize> = meshes.keys().copied().filter(|k| !meshes[k].indices.is_empty()).collect();
        keys.sort();
        buf.extend((keys.len() as u32).to_le_bytes());
        for k in keys {
            let m = &meshes[&k];
            for v in [k as u32, m.positions.len() as u32, (m.indices.len() / 3) as u32, m.has_values as u32] {
                buf.extend(v.to_le_bytes());
            }
            for p in &m.positions {
                for c in p {
                    buf.extend(c.to_le_bytes());
                }
            }
            for i in &m.indices {
                buf.extend(i.to_le_bytes());
            }
            if m.has_values {
                for v in &m.values {
                    buf.extend(v.to_le_bytes());
                }
            }
        }
        let file = format!("f{:05}.fcm", fi + 1);
        std::fs::write(dir.join("frames").join(&file), &buf).map_err(io)?;

        // its colour bars and title
        let mut ov = String::new();
        if o.overlay {
            // a steady run has no time, only its iteration
            let when = match &f.drawing.live {
                Some(l) if l.steady => format!("iteration {}", f.step),
                _ => format!("t = {}", time_text(f.time)),
            };
            let title = format!("{}   {when}", o.name);
            let opts = RenderOptions { title: Some(title), ..overlay_opts.clone() };
            let dd = Drawing { scales: scales.iter().map(|g| g.scale.clone()).collect(), annotations: d.annotations.clone(), live: d.live.clone(), ..Drawing::default() };
            let (img, _) = overlay_only(&dd, &cam, &opts);
            ov = format!("overlay/f{:05}.png", fi + 1);
            std::fs::write(dir.join(&ov), img.to_png()).map_err(io)?;
        }
        frame_rows.push(json!({"file": format!("frames/{file}"), "overlay": ov, "step": f.step, "time_s": f.time}));
    }

    let look = match o.look {
        Look::Auto if groups.iter().any(|g| g.role == Role::FreeSurface) => Look::Ocean,
        Look::Auto => Look::Studio,
        l => l,
    };
    let scale_rows: Vec<Value> = scales
        .iter()
        .map(|g| {
            let (stops, constant) = ramp(&g.scale);
            let s = &g.scale;
            json!({"title": s.title, "unit": s.unit, "min": s.min, "max": s.max, "log": s.log, "reversed": s.reversed, "levels": s.levels, "map": map_key(&s.map),
                   "constant": constant, "stops": stops.iter().map(|(p, c)| json!([p, c[0], c[1], c[2]])).collect::<Vec<_>>()})
        })
        .collect();
    let group_rows: Vec<Value> = groups
        .iter()
        .map(|g| {
            let mut row = json!({"name": g.name, "role": g.role.key(), "color": g.color, "scale": g.scale});
            if let Some(m) = &g.material {
                row["material"] = json!({"emission": m.emission, "roughness": m.roughness, "metallic": m.metallic});
            }
            row
        })
        .collect();
    let (lo, hi) = frames.iter().filter_map(|f| f.drawing.bounds).fold(([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]), |(mut lo, mut hi), (a, b)| {
        for k in 0..3 {
            lo[k] = lo[k].min(a[k]);
            hi[k] = hi[k].max(b[k]);
        }
        (lo, hi)
    });
    let manifest = json!({
        "format": "fluidcraft-blender 1",
        "name": o.name,
        "frames": frame_rows,
        "groups": group_rows,
        "scales": scale_rows,
        "bounds": if lo[0] <= hi[0] { json!([lo, hi]) } else { Value::Null },
        "camera": {"eye": cam.eye, "target": cam.target, "up": cam.up, "fov_y": cam.fov_y, "ortho_height": cam.ortho_height, "shift_x": shift_x},
        "look": match look { Look::Ocean => "ocean", _ => "studio" },
        "background": scene.background,
        "render": {"width": w, "height": h, "fps": o.fps.clamp(1, 120), "quality": o.quality.key(), "samples": o.quality.samples()},
    });
    let text = serde_json::to_string_pretty(&manifest).map_err(|e| e.to_string())?;
    std::fs::File::create(dir.join("scene.json")).and_then(|mut f| f.write_all(text.as_bytes())).map_err(io)?;
    let script = dir.join(SCRIPT_NAME);
    std::fs::write(&script, SCRIPT).map_err(io)?;
    Ok(Written { dir: dir.to_path_buf(), frames: frames.len(), groups: groups.iter().map(|g| (g.name.clone(), g.role)).collect(), look, script })
}

/// Lay each frame's overlay (colour bars, title) over Blender's render of it: `render/f00001.png`
/// ... become `final/f00001.png` .... Frames without an overlay are copied. Returns the pictures made.
pub fn composite(dir: &Path) -> Result<Vec<PathBuf>, String> {
    let text = std::fs::read_to_string(dir.join("scene.json")).map_err(|e| format!("no export in {}: {e}", dir.display()))?;
    let m: Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
    let out = dir.join("final");
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let mut made = vec![];
    let frames = m["frames"].as_array().cloned().unwrap_or_default();
    for (i, f) in frames.iter().enumerate() {
        let name = format!("f{:05}.png", i + 1);
        let src = dir.join("render").join(&name);
        let bytes = std::fs::read(&src).map_err(|e| format!("Blender made no picture {}: {e}", src.display()))?;
        let mut img = crate::Image::from_png(&bytes)?;
        if let Some(ov) = f["overlay"].as_str().filter(|s| !s.is_empty()) {
            if let Ok(b) = std::fs::read(dir.join(ov)) {
                if let Ok(top) = crate::Image::from_png(&b) {
                    img.over(&top);
                }
            }
        }
        let dst = out.join(&name);
        std::fs::write(&dst, img.to_png()).map_err(|e| e.to_string())?;
        made.push(dst);
    }
    Ok(made)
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
    use crate::prim::TriSurface;
    use fluidcraft_case::scene::{ColorScaleSpec, Displayer, FieldRef};

    fn scale(min: f64, max: f64) -> Scale {
        Scale {
            title: "Pressure".into(),
            unit: "Pa".into(),
            map: Colormap::Viridis,
            min,
            max,
            levels: 0,
            log: false,
            reversed: false,
            labels: 0,
            hidden: false,
            ..Default::default()
        }
    }

    fn frame(step: u64, min: f64, max: f64) -> Frame {
        let tri = TriSurface {
            positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            indices: vec![0, 1, 2],
            values: vec![0.0, 1.0, f32::NAN],
            scale: Some(0),
            ..Default::default()
        };
        let line = LineSet { positions: vec![[0.0; 3], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0]], strips: vec![0, 3], width: 2.0, ..Default::default() };
        let mut d =
            Drawing { primitives: vec![Primitive::Triangles(tri), Primitive::Lines(line)], scales: vec![scale(min, max)], origins: vec![Some(0), Some(1)], ..Default::default() };
        d.fit_bounds();
        Frame { step, time: step as f64 * 0.1, drawing: d }
    }

    fn scene() -> FieldScene {
        let plane = Displayer::new(
            "Plane",
            Shape::Section { origin: [0.0; 3], normal: [0.0, 0.0, 1.0] },
            ColorBy::Field { field: FieldRef::new("Pressure"), scale: ColorScaleSpec::default() },
        );
        let water = Displayer::new("Water", Shape::Isosurface { field: FieldRef::new("Water fraction"), value: 0.5 }, ColorBy::Solid { rgb: [0.2, 0.4, 0.8] });
        FieldScene { displayers: vec![plane, water], ..Default::default() }
    }

    fn read_frame(path: &Path) -> Vec<(u32, u32, u32, Vec<f32>)> {
        let b = std::fs::read(path).unwrap();
        assert_eq!(&b[..8], b"FCMESH01");
        let u = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        let f = |i: usize| f32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        let mut at = 12;
        let mut out = vec![];
        for _ in 0..u(8) {
            let (g, nv, nt, fl) = (u(at), u(at + 4), u(at + 8), u(at + 12));
            at += 16 + nv as usize * 12 + nt as usize * 12;
            let mut vals = vec![];
            if fl & 1 == 1 {
                vals = (0..nv as usize).map(|k| f(at + 4 * k)).collect();
                at += nv as usize * 4;
            }
            out.push((g, nv, nt, vals));
        }
        assert_eq!(at, b.len());
        out
    }

    #[test]
    fn frames_share_one_colour_range_and_lines_become_tubes() {
        let dir = std::env::temp_dir().join(format!("fc-blender-{}", std::process::id()));
        let frames = vec![frame(10, 0.0, 10.0), frame(20, 0.0, 20.0)];
        let o = Options { name: "Test".into(), width: 320, height: 180, fps: 24, look: Look::Auto, quality: Quality::Good, camera: None, outline: false, overlay: true };
        let w = write(&dir, &scene(), &frames, &o).unwrap();
        assert_eq!(w.frames, 2);
        // the plane is a coloured field, the water displayer's lines are tubes
        assert_eq!(w.groups[0], ("Plane".to_string(), Role::Field));
        assert_eq!(w.groups[1].1, Role::Lines);
        let m: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("scene.json")).unwrap()).unwrap();
        assert_eq!(m["scales"][0]["max"], 20.0);
        assert_eq!(m["frames"].as_array().unwrap().len(), 2);
        let f1 = read_frame(&dir.join("frames/f00001.fcm"));
        // frame 1 ran 0..10 on its own scale: its top value is 10, half of the shared 0..20
        let tri = f1.iter().find(|o| o.0 == 0).unwrap();
        assert!((tri.3[1] - 0.5).abs() < 1e-6, "{:?}", tri.3);
        assert_eq!(tri.3[2], -1.0, "no value stays marked");
        let tube = f1.iter().find(|o| o.0 == 1).unwrap();
        assert_eq!(tube.1 as usize, 3 * TUBE_SIDES);
        assert_eq!(tube.2 as usize, 2 * 2 * TUBE_SIDES);
        // the overlay is see-through over the scene and has the colour bar at the right
        let ov = crate::Image::from_png(&std::fs::read(dir.join("overlay/f00001.png")).unwrap()).unwrap();
        assert_eq!((ov.width, ov.height), (320, 180));
        assert_eq!(ov.pixel(40, 120)[3], 0);
        assert!(ov.pixel(315, 90)[3] > 0);
        assert!(dir.join(SCRIPT_NAME).exists());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn the_overlays_text_reads_each_frames_live_values() {
        let dir = std::env::temp_dir().join(format!("fc-blender-live-{}", std::process::id()));
        // two frames that differ in nothing but the step their live values say
        let frames: Vec<Frame> = [7, 8]
            .into_iter()
            .map(|step| {
                let mut f = frame(10, 0.0, 10.0);
                f.drawing.live = Some(crate::live::Live { step: Some(step), ..Default::default() });
                f.drawing.annotations.push(fluidcraft_case::scene::Annotation { x: 0.5, y: 0.9, size: 14.0, text: "step {step}".into() });
                f
            })
            .collect();
        let o = Options { name: "Text".into(), width: 320, height: 180, fps: 24, look: Look::Auto, quality: Quality::Preview, camera: None, outline: false, overlay: true };
        write(&dir, &scene(), &frames, &o).unwrap();
        let png = |k: u32| std::fs::read(dir.join(format!("overlay/f{k:05}.png"))).unwrap();
        assert_ne!(png(1), png(2), "the text says each frame's own step");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_free_surface_isosurface_gets_water_and_the_ocean_look() {
        let s = scene();
        assert_eq!(surface_role(&s, 1), Role::FreeSurface);
        assert_eq!(surface_role(&s, 0), Role::Field);
        let mut d = Drawing::default();
        d.primitives.push(Primitive::Triangles(TriSurface { positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], indices: vec![0, 1, 2], ..Default::default() }));
        d.origins.push(Some(1));
        d.fit_bounds();
        let dir = std::env::temp_dir().join(format!("fc-blender-water-{}", std::process::id()));
        let o = Options { name: "Sea".into(), width: 200, height: 100, fps: 24, look: Look::Auto, quality: Quality::Preview, camera: None, outline: false, overlay: false };
        let w = write(&dir, &s, &[Frame { step: 1, time: 0.0, drawing: d }], &o).unwrap();
        assert_eq!(w.look, Look::Ocean);
        assert!(!dir.join("overlay/f00001.png").exists());
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn each_material_of_a_model_is_a_group_with_its_colour_and_glow() {
        let model = Displayer::new("Team", Shape::Model { path: "team.obj".into(), placement: Default::default() }, ColorBy::default());
        let s = FieldScene { displayers: vec![model], ..Default::default() };
        let tri =
            |c: [f32; 4]| Primitive::Triangles(TriSurface { positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], indices: vec![0, 1, 2], color: c, ..Default::default() });
        let nose = crate::model::Material { name: "Nose".into(), color: [1.0, 0.0, 0.0], emission: [4.0, 0.2, 0.1], opacity: 1.0, roughness: 0.2, metallic: 0.0 };
        let mut d = Drawing { primitives: vec![tri([0.5, 0.5, 0.5, 1.0]), tri([1.0, 0.0, 0.0, 1.0])], origins: vec![Some(0), Some(0)], ..Default::default() };
        d.materials = vec![None, Some(nose)];
        d.fit_bounds();
        let dir = std::env::temp_dir().join(format!("fc-blender-model-{}", std::process::id()));
        let o = Options { name: "Team".into(), width: 200, height: 100, fps: 24, look: Look::Auto, quality: Quality::Preview, camera: None, outline: false, overlay: false };
        let w = write(&dir, &s, &[Frame { step: 1, time: 0.0, drawing: d }], &o).unwrap();
        assert_eq!(w.groups, vec![("Team".to_string(), Role::Body), ("Team: Nose".to_string(), Role::Body)]);
        let m: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("scene.json")).unwrap()).unwrap();
        assert!(m["groups"][0].get("material").is_none());
        assert_eq!(m["groups"][1]["color"], serde_json::json!([1.0, 0.0, 0.0, 1.0]));
        assert_eq!(m["groups"][1]["material"]["emission"][0], 4.0);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn triangles_without_area_are_left_out() {
        let s = scene();
        let t = TriSurface { positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [2.0, 0.0, 0.0]], indices: vec![0, 1, 2, 0, 1, 3], color: [1.0; 4], ..Default::default() };
        let mut d = Drawing { primitives: vec![Primitive::Triangles(t)], origins: vec![Some(0)], ..Default::default() };
        d.fit_bounds();
        let dir = std::env::temp_dir().join(format!("fc-blender-flat-{}", std::process::id()));
        let o = Options { name: "Plane".into(), width: 200, height: 100, fps: 24, look: Look::Auto, quality: Quality::Preview, camera: None, outline: false, overlay: false };
        write(&dir, &s, &[Frame { step: 1, time: 0.0, drawing: d }], &o).unwrap();
        let f = read_frame(&dir.join("frames/f00001.fcm"));
        assert_eq!((f[0].1, f[0].2), (4, 1), "the second triangle lies on a line");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn scale_positions_go_back_to_values() {
        let mut s = scale(1.0, 100.0);
        assert!((value_at(&s, 0.5) - 50.5).abs() < 1e-9);
        s.log = true;
        assert!((value_at(&s, 0.5) - 10.0).abs() < 1e-9);
        s.reversed = true;
        assert!((s.position(value_at(&s, 0.25)) - 0.25).abs() < 1e-6);
    }
}
