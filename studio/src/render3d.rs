// SPDX-License-Identifier: AGPL-3.0-or-later
//! The GPU 3D view: draws a [`Drawing`] from `fluidcraft-post` (triangles and lines with a
//! colour-scale position per vertex) with a depth buffer, lighting, see-through surfaces and
//! anti-aliasing, fast enough for millions of triangles, like STAR-CCM+'s scene window.
//!
//! * [`Camera`] is the camera maths alone (no GPU, no egui): orbit angles as
//!   [`crate::viewport::orbit_input`] turns them, a zoom, a screen offset, the view presets.
//! * [`Render3d`] is one view. It uploads a drawing to the GPU once, draws it every frame into a
//!   picture of its own (multisampled, with depth) and shows that picture through an egui paint
//!   callback. Colour bars, the axes and the drawing's notes are painted on top with egui.
//!   [`Render3d::picture`] renders the same view offscreen, overlays included, for "Save picture…".
//!
//! Colours are looked up on the GPU: one row of 256 texels per colour scale in a lookup texture,
//! filled from [`colormap::lut`], banded in the shader exactly like [`colormap::banded`]. A
//! vertex without a value (NaN) is drawn in [`colormap::NO_VALUE`] grey. The light is a headlight
//! along the view (ambient and diffuse, both sides lit, a trace of highlight) applied to the sRGB
//! colours, so a surface seen face-on shows the colour of its colour bar.
//!
//! The lens (30° high), the framing of a fitted drawing and the light are those of the camera and
//! the CPU pictures of `fluidcraft-post` (`camera.rs`, `raster.rs`), so the view and the pictures
//! the command layer makes look alike.

use bytemuck::{Pod, Zeroable};
use eframe::egui::{self, pos2, vec2, Align2, Color32, ColorImage, FontId, Pos2, Rect, Sense, Shape, Stroke, StrokeKind, Vec2};
use eframe::egui_wgpu::{self, wgpu, RenderState};
use fluidcraft_case::scene::{BarOrientation, PictureSpec, View};
use fluidcraft_post::colormap;
use fluidcraft_post::{Drawing, LineSet, Primitive, Scale, TriSurface};
use std::sync::Arc;
use wgpu::util::DeviceExt;

type V3 = [f32; 3];
/// A 4 × 4 matrix by columns, as WGSL reads it.
pub type M4 = [[f32; 4]; 4];

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn mul(a: V3, k: f32) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: V3) -> f32 {
    dot(a, a).sqrt()
}

fn unit(a: V3) -> V3 {
    let l = norm(a);
    if l > 0.0 && l.is_finite() {
        mul(a, 1.0 / l)
    } else {
        [0.0; 3]
    }
}

/// Half the vertical view angle of the perspective camera: a 30° lens, STAR-CCM+'s default view
/// angle.
pub const HALF_FOV: f32 = 15.0 * std::f32::consts::PI / 180.0;
/// How much of the view a fitted drawing fills, from the centre to the edge.
const FIT_MARGIN: f32 = 0.9;
/// Zoom limits for the mouse wheel.
pub const ZOOM_RANGE: (f32, f32) = (0.02, 2000.0);

/// The view presets as the View menu lists them, with a hint each.
pub const PRESETS: [(View, &str, &str); 7] = [
    (View::Iso, "Iso", "From −X, +Y and +Z, Z up"),
    (View::Front, "+X", "Looking along +X (from the −X side), Z up"),
    (View::Back, "−X", "Looking along −X (from the +X side), Z up"),
    (View::Left, "−Y", "Looking along −Y (from the +Y side), Z up"),
    (View::Right, "+Y", "Looking along +Y (from the −Y side), Z up"),
    (View::Top, "−Z", "Looking along −Z (from above), Y up"),
    (View::Bottom, "+Z", "Looking along +Z (from below), Y up"),
];

/// The direction from the target to the eye, and the picture's up, of a view preset (z up, x
/// downstream); `None` for a custom view.
pub fn preset_direction(v: &View) -> Option<(V3, V3)> {
    const Z: V3 = [0.0, 0.0, 1.0];
    const Y: V3 = [0.0, 1.0, 0.0];
    Some(match v {
        View::Iso => (unit([-1.0, 1.0, 0.8]), Z),
        View::Front => ([-1.0, 0.0, 0.0], Z),
        View::Back => ([1.0, 0.0, 0.0], Z),
        View::Left => ([0.0, 1.0, 0.0], Z),
        View::Right => ([0.0, -1.0, 0.0], Z),
        View::Top => ([0.0, 0.0, 1.0], Y),
        View::Bottom => ([0.0, 0.0, -1.0], Y),
        View::Custom { .. } => return None,
    })
}

/// Where a 3D view looks from, and how it projects onto the screen. The orbit angles are those of
/// [`crate::viewport::orbit_input`] (the same as the CPU-painted views); zoom and screen offset
/// are applied to the projected picture, so the wheel zooms about the cursor in both projections.
/// Screen positions are in points from the top-left corner of the view.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    /// The point the camera looks at and orbits about.
    pub target: V3,
    /// From the eye to the target (perspective).
    pub dist: f32,
    /// The size that fills the view at zoom 1: a sphere of this radius about the target fits the
    /// height of the view.
    pub radius: f32,
    /// A sphere around everything drawn; it sets how near and far the depth buffer reaches.
    pub scene_centre: V3,
    pub scene_radius: f32,
    /// Orbit angles, radians.
    pub yaw: f32,
    pub pitch: f32,
    /// Turn of the picture about the view direction, radians (for a custom up direction).
    pub roll: f32,
    pub zoom: f32,
    /// Screen offset of the view centre, points (right, down).
    pub pan: [f32; 2],
    /// Perspective (far things smaller) or parallel projection.
    pub perspective: bool,
}

impl Default for Camera {
    fn default() -> Self {
        let mut c = Camera {
            target: [0.0; 3],
            dist: 1.0 / HALF_FOV.tan(),
            radius: 1.0,
            scene_centre: [0.0; 3],
            scene_radius: 1.0,
            yaw: 0.0,
            pitch: 0.0,
            roll: 0.0,
            zoom: 1.0,
            pan: [0.0; 2],
            perspective: true,
        };
        let (d, up) = preset_direction(&View::Iso).unwrap();
        c.set_direction(d, up);
        c
    }
}

/// The matrices of one frame: world (relative to an origin) → eye, eye → clip, and both.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matrices {
    pub view: M4,
    pub proj: M4,
    pub view_proj: M4,
    /// Depth range from the eye, m.
    pub near: f32,
    pub far: f32,
}

fn mat_mul(a: &M4, b: &M4) -> M4 {
    let mut m = [[0.0f32; 4]; 4];
    for (c, col) in m.iter_mut().enumerate() {
        for (r, x) in col.iter_mut().enumerate() {
            *x = (0..4).map(|k| a[k][r] * b[c][k]).sum();
        }
    }
    m
}

impl Camera {
    /// Screen right, screen up and the direction towards the eye, in world coordinates.
    pub fn basis(&self) -> [V3; 3] {
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let (sr, cr) = self.roll.sin_cos();
        // the frame of viewport.rs: z up on screen at roll 0
        let r0 = [cy, -sy, 0.0];
        let u0 = [-sp * sy, -sp * cy, cp];
        let back = [-cp * sy, -cp * cy, -sp];
        [add(mul(r0, cr), mul(u0, sr)), add(mul(r0, -sr), mul(u0, cr)), back]
    }

    /// Look along `-eye_dir` (`eye_dir` points from the target to the eye) with `up` upwards on
    /// the screen as far as it can be.
    pub fn set_direction(&mut self, eye_dir: V3, up: V3) {
        let d = unit(eye_dir);
        if d == [0.0; 3] {
            return;
        }
        let sp = (-d[2]).clamp(-1.0, 1.0);
        self.pitch = sp.asin();
        if self.pitch.cos() > 1e-4 {
            self.yaw = (-d[0]).atan2(-d[1]);
        } else {
            // straight down or up: turn so that `up` is up
            self.yaw = (-up[0] * sp.signum()).atan2(-up[1] * sp.signum());
        }
        self.roll = 0.0;
        let [r0, u0, _] = self.basis();
        let (a, b) = (dot(up, r0), dot(up, u0));
        if a * a + b * b > 1e-12 {
            self.roll = (-a).atan2(b);
        }
    }

    /// The camera as a scene's custom view: the eye, the point looked at and the screen's up,
    /// in metres. The eye sits where a 30° lens shows what the view shows now, so [`Camera::look`]
    /// gives this view back (a screen offset from panning is left out).
    pub fn as_view(&self) -> View {
        let [_, up, back] = self.basis();
        let d = self.radius / (self.zoom.max(1e-6) * HALF_FOV.tan());
        let eye = add(self.target, mul(back, d));
        let f = |v: V3| v.map(|x| ((x as f64) * 1e6).round() / 1e6);
        View::Custom { eye: f(eye), target: f(self.target), up: f(up) }
    }

    /// This view for renderers outside Studio (Blender): the eye where a 30° lens shows what
    /// the view shows now, or the height seen for a parallel projection. A screen offset from
    /// panning is left out.
    pub fn post_camera(&self) -> fluidcraft_post::Camera {
        let [_, up, back] = self.basis();
        let d = self.radius / (self.zoom.max(1e-6) * HALF_FOV.tan());
        let eye = add(self.target, mul(back, d));
        let (fov_y, ortho_height) = if self.perspective { (2.0 * HALF_FOV, 2.0 * d * HALF_FOV.tan()) } else { (0.0, 2.0 * self.radius / self.zoom.max(1e-6)) };
        fluidcraft_post::Camera { eye, target: self.target, up, fov_y, ortho_height }
    }

    /// Take the sphere around `lo..hi` as everything drawn (for the depth range).
    pub fn enclose(&mut self, lo: V3, hi: V3) {
        self.scene_centre = mul(add(lo, hi), 0.5);
        self.scene_radius = (0.5 * norm(sub(hi, lo))).max(1e-6 * (1.0 + norm(self.scene_centre)));
    }

    /// Show all of `lo..hi` in a view `w` × `h` points, keeping the direction: the target goes to
    /// the middle of the box and the eye moves along the view until every corner is inside the
    /// margin of the 30° lens (parallel projection: the height seen is the one that holds every
    /// corner), as `fluidcraft-post`'s camera frames a box.
    pub fn fit(&mut self, lo: V3, hi: V3, w: f32, h: f32) {
        self.enclose(lo, hi);
        self.target = self.scene_centre;
        self.radius = self.scene_radius;
        self.pan = [0.0; 2];
        let aspect = w.max(1.0) / h.max(1.0);
        let [r, u, b] = self.basis();
        let ty = HALF_FOV.tan() * FIT_MARGIN;
        let tx = ty * aspect;
        // perspective: the nearest eye that has a corner at (x, y) across the view and z towards
        // the eye inside, |x| ≤ (d − z) tx and |y| ≤ (d − z) ty; parallel: half the height seen
        let (mut d, mut half) = (0.0f32, 0.0f32);
        for i in 0..8 {
            let c = [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
            let q = sub(c, self.target);
            let (x, y, z) = (dot(q, r), dot(q, u), dot(q, b));
            d = d.max(z + x.abs() / tx).max(z + y.abs() / ty).max(z + 0.1 * self.radius);
            half = half.max(y.abs()).max(x.abs() / aspect);
        }
        // parallel: where a perspective eye would frame the same, for switching over
        let d = if self.perspective { d } else { half.max(1e-6 * self.radius) / ty };
        self.dist = if d.is_finite() && d > 0.0 { d } else { self.radius / HALF_FOV.tan() };
        // the 30° lens at that distance
        self.zoom = (self.radius / (self.dist * HALF_FOV.tan())).clamp(ZOOM_RANGE.0, ZOOM_RANGE.1);
    }

    /// Look from a view: a preset turns the camera and fits `lo..hi` in `w` × `h`; a custom view
    /// puts the eye, target and up where it says, at the size a 30° lens there would show.
    pub fn look(&mut self, v: &View, lo: V3, hi: V3, w: f32, h: f32) {
        match (preset_direction(v), v) {
            (Some((d, up)), _) => {
                self.set_direction(d, up);
                self.fit(lo, hi, w, h);
            }
            (None, View::Custom { eye, target, up }) => {
                self.enclose(lo, hi);
                let (e, t, u) = (eye.map(|x| x as f32), target.map(|x| x as f32), up.map(|x| x as f32));
                let d = sub(e, t);
                if norm(d) > 0.0 && norm(d).is_finite() {
                    self.set_direction(d, u);
                    self.target = t;
                    self.dist = norm(d);
                    self.radius = self.scene_radius;
                    self.pan = [0.0; 2];
                    self.zoom = (self.radius / (self.dist * HALF_FOV.tan())).clamp(ZOOM_RANGE.0, ZOOM_RANGE.1);
                } else {
                    self.fit(lo, hi, w, h);
                }
            }
            (None, _) => self.fit(lo, hi, w, h),
        }
    }

    /// Points per metre at the target for a view `h` points high.
    pub fn scale(&self, h: f32) -> f32 {
        self.zoom * h.max(1.0) / (2.0 * self.radius.max(1e-30))
    }

    /// Where the eye is for the matrices: the perspective eye, or far enough back for a parallel
    /// projection to have everything in front of it.
    fn eye(&self) -> V3 {
        let back = self.basis()[2];
        let d = if self.perspective { self.dist } else { self.dist.max(norm(sub(self.scene_centre, self.target)) + 1.1 * self.scene_radius) };
        add(self.target, mul(back, d))
    }

    /// Distances from the eye to the nearest and farthest point of the scene sphere.
    fn depth_range(&self, eye: V3) -> (f32, f32) {
        let fwd = mul(self.basis()[2], -1.0);
        let d = dot(sub(self.scene_centre, eye), fwd);
        let r = 1.02 * self.scene_radius;
        let far = (d + r).max(1e-6);
        let near = (d - r).max(far * 1e-4);
        (near, far.max(near * 1.001))
    }

    /// Screen position (points from the view's top-left corner) of `p`; `None` behind the eye. For
    /// labels and picking on a view (the tests find their pixels with it).
    #[allow(dead_code)]
    pub fn project(&self, p: V3, w: f32, h: f32) -> Option<[f32; 2]> {
        let [r, u, b] = self.basis();
        let q = sub(p, self.target);
        let (x, y, z) = (dot(q, r), dot(q, u), dot(q, b));
        let s = self.scale(h);
        let k = if self.perspective {
            let depth = self.dist - z;
            if depth <= 1e-7 * self.dist {
                return None;
            }
            s * self.dist / depth
        } else {
            s
        };
        Some([0.5 * w + self.pan[0] + x * k, 0.5 * h + self.pan[1] - y * k])
    }

    /// The ray from the eye through screen position `s` (points from the view's top-left corner)
    /// of a view `w` × `h` points: where it starts and its direction (a unit vector), for picking.
    /// Every point along it projects to `s` ([`Camera::project`]); a parallel projection's rays
    /// start behind everything drawn.
    pub fn ray(&self, s: [f32; 2], w: f32, h: f32) -> (V3, V3) {
        let [r, u, b] = self.basis();
        let k = self.scale(h);
        let (x, y) = ((s[0] - 0.5 * w - self.pan[0]) / k, -(s[1] - 0.5 * h - self.pan[1]) / k);
        // the point at the target's depth that projects to s
        let at = add(self.target, add(mul(r, x), mul(u, y)));
        if self.perspective {
            let eye = add(self.target, mul(b, self.dist));
            (eye, unit(sub(at, eye)))
        } else {
            (add(at, sub(self.eye(), self.target)), mul(b, -1.0))
        }
    }

    /// The matrices for a view `w` × `h` points, for positions given relative to `origin`.
    pub fn matrices(&self, w: f32, h: f32, origin: V3) -> Matrices {
        let [r, u, b] = self.basis();
        let eye = self.eye();
        let e = sub(eye, origin);
        let view = [[r[0], u[0], b[0], 0.0], [r[1], u[1], b[1], 0.0], [r[2], u[2], b[2], 0.0], [-dot(r, e), -dot(u, e), -dot(b, e), 1.0]];
        let (near, far) = self.depth_range(eye);
        let (hw, hh) = (0.5 * w.max(1.0), 0.5 * h.max(1.0));
        let s = self.scale(h);
        let mut p = [[0.0f32; 4]; 4];
        if self.perspective {
            let f = s * self.dist;
            p[0][0] = f / hw;
            p[1][1] = f / hh;
            // the screen offset shifts the picture: an off-centre lens
            p[2][0] = -self.pan[0] / hw;
            p[2][1] = self.pan[1] / hh;
            p[2][2] = -far / (far - near);
            p[2][3] = -1.0;
            p[3][2] = -far * near / (far - near);
        } else {
            p[0][0] = s / hw;
            p[1][1] = s / hh;
            p[3][0] = self.pan[0] / hw;
            p[3][1] = -self.pan[1] / hh;
            p[2][2] = -1.0 / (far - near);
            p[3][2] = -near / (far - near);
            p[3][3] = 1.0;
        }
        Matrices { view, proj: p, view_proj: mat_mul(&p, &view), near, far }
    }
}

/// Bounding box of every vertex of a drawing.
fn bounds_of(d: &Drawing) -> Option<(V3, V3)> {
    if d.bounds.is_some() {
        return d.bounds;
    }
    let mut lo = [f32::INFINITY; 3];
    let mut hi = [f32::NEG_INFINITY; 3];
    for p in &d.primitives {
        let pts = match p {
            Primitive::Triangles(t) => &t.positions,
            Primitive::Lines(l) => &l.positions,
        };
        for q in pts.iter().filter(|q| q.iter().all(|x| x.is_finite())) {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
    }
    (lo[0] <= hi[0]).then_some((lo, hi))
}

// ---------------------------------------------------------------------------------------------
// What the GPU reads

/// Colour format of the pictures the scene is drawn into: gamma-encoded RGBA, as the colour maps
/// give their colours.
const COLOR_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8Unorm;
const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;
/// Texels per colour-scale row of the lookup texture.
pub const LUT_SIZE: usize = 256;
/// How far lines are pulled towards the eye, as a share of their distance from it, so edges on a surface show and
/// those behind it do not. (A pull of the same size everywhere in the depth buffer grows with the square of the
/// distance: with the eye near a small part in a long tunnel it was a third of the way.)
const LINE_BIAS: f32 = 1.2e-4;
/// Light every surface gets; the headlight adds the rest times |normal · view|, so a face square
/// to the view shows its colour-bar colour. The same as `fluidcraft-post`'s CPU pictures
/// (`raster::AMBIENT`), so the two look alike.
const AMBIENT: f32 = fluidcraft_post::raster::AMBIENT;
/// The standard light as the shader reads it: ambient share, highlight strength.
const STANDARD_LIGHT: [f32; 2] = [AMBIENT, fluidcraft_case::scene::Lighting::STANDARD.highlight];

/// A triangle corner as the GPU reads it (24 bytes): position relative to the drawing's origin;
/// the scale position times "has a value"; the normal (zero for flat shading) with "has a value"
/// (0 or 1) as the fourth part. Interpolating both and dividing gives the value of the valid
/// corners, and "has a value" below one half draws the no-value grey.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Pod, Zeroable)]
struct TriVertex {
    pos: [f32; 3],
    value: f32,
    normal: [i16; 4],
}

/// A line segment as the GPU reads it (40 bytes, one instance per segment, expanded to a quad of
/// the line's width in the vertex shader); values as in [`TriVertex`].
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Pod, Zeroable)]
struct Segment {
    p0: [f32; 3],
    v0: f32,
    p1: [f32; 3],
    v1: f32,
    has: [f32; 2],
}

/// The camera of one frame (160 bytes), group 0.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Pod, Zeroable)]
struct ViewUniform {
    view_proj: M4,
    view: M4,
    /// Half the picture size in pixels, (unused, unused).
    half_px: [f32; 4],
    /// 1 for a parallel projection, what lines are pulled towards the eye by (clip space), nearest w kept for lines,
    /// pixels per point.
    params: [f32; 4],
}

/// What one primitive is drawn with (32 bytes), group 1 at a dynamic offset.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Pod, Zeroable)]
struct PrimUniform {
    /// Solid colour (sRGB) and opacity.
    color: [f32; 4],
    /// Lookup-texture row coordinate, bands (0 = smooth), 1 = coloured by value, line width (points).
    params: [f32; 4],
}

/// Value and "has a value" of corner `i`: `(0, 1)` for a solid colour, `(0, 0)` for NaN.
fn value_at(values: &[f32], i: usize, by_value: bool) -> (f32, f32) {
    if !by_value {
        return (0.0, 1.0);
    }
    match values.get(i) {
        Some(v) if v.is_finite() => (v.clamp(0.0, 1.0), 1.0),
        _ => (0.0, 0.0),
    }
}

fn snorm(x: f32) -> i16 {
    (x.clamp(-1.0, 1.0) * 32767.0).round() as i16
}

/// Is a primitive with these values and scale coloured by value?
fn colored_by_value(values: usize, scale: Option<usize>, scales: usize) -> bool {
    values > 0 && scale.is_some_and(|s| s < scales)
}

/// How a primitive shows in a frame, from its opacity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Show {
    Hidden,
    Opaque,
    SeeThrough,
}

fn show_of(alpha: f32) -> Show {
    if alpha.is_nan() || alpha <= 0.0 {
        Show::Hidden
    } else if alpha >= 0.999 {
        Show::Opaque
    } else {
        Show::SeeThrough
    }
}

/// The primitive uniforms as the GPU reads them (`stride` bytes apart) with `overrides` applied
/// (a solid colour for a primitive, by index; opacity 0 hides it), and how each primitive shows.
fn prim_bytes(base: &[PrimUniform], stride: usize, overrides: &[(usize, [f32; 4])]) -> (Vec<u8>, Vec<Show>) {
    let mut bytes = vec![0u8; stride * base.len().max(1)];
    let mut shows = Vec::with_capacity(base.len());
    for (i, b) in base.iter().enumerate() {
        let mut u = *b;
        if let Some((_, c)) = overrides.iter().rev().find(|(k, _)| *k == i) {
            u.color = *c;
            u.params[2] = 0.0;
        }
        bytes[i * stride..][..std::mem::size_of::<PrimUniform>()].copy_from_slice(bytemuck::bytes_of(&u));
        shows.push(show_of(u.color[3]));
    }
    (bytes, shows)
}

/// The corners and triangles of a surface for the GPU. Triangles with a corner out of range are
/// left out.
fn pack_surface(t: &TriSurface, by_value: bool, origin: V3) -> (Vec<TriVertex>, std::borrow::Cow<'_, [u32]>) {
    let n = t.positions.len();
    let normals = t.normals.len() == n;
    let vertices = (0..n)
        .map(|i| {
            let (v, has) = value_at(&t.values, i, by_value);
            let nr = if normals { unit(t.normals[i]) } else { [0.0; 3] };
            TriVertex { pos: sub(t.positions[i], origin), value: v, normal: [snorm(nr[0]), snorm(nr[1]), snorm(nr[2]), snorm(has)] }
        })
        .collect();
    let whole = t.indices.len().is_multiple_of(3) && t.indices.iter().all(|&i| (i as usize) < n);
    let indices = if whole { t.indices.as_slice().into() } else { t.indices.chunks_exact(3).filter(|c| c.iter().all(|&i| (i as usize) < n)).flatten().copied().collect() };
    (vertices, indices)
}

/// The segments of a line set: polyline `i` runs through `strips[i]..strips[i + 1]`; no strips
/// at all is one polyline through every point.
fn segments_of(l: &LineSet, by_value: bool, origin: V3) -> Vec<Segment> {
    let n = l.positions.len();
    let whole = [0, n as u32];
    let strips: &[u32] = if l.strips.is_empty() { &whole } else { &l.strips };
    let mut out = Vec::with_capacity(n.saturating_sub(1));
    for w in strips.windows(2) {
        let (a, b) = ((w[0] as usize).min(n), (w[1] as usize).min(n));
        for k in a..b.saturating_sub(1) {
            let (v0, h0) = value_at(&l.values, k, by_value);
            let (v1, h1) = value_at(&l.values, k + 1, by_value);
            out.push(Segment { p0: sub(l.positions[k], origin), v0, p1: sub(l.positions[k + 1], origin), v1, has: [h0, h1] });
        }
    }
    out
}

/// The lookup texture: a row of [`LUT_SIZE`] RGBA texels per scale, from [`colormap::lut`] (one
/// grey row when there is no scale), and the number of rows.
fn lut_rows(scales: &[Scale]) -> (Vec<u8>, u32) {
    if scales.is_empty() {
        return (vec![128; LUT_SIZE * 4], 1);
    }
    let mut out = Vec::with_capacity(scales.len() * LUT_SIZE * 4);
    for s in scales {
        for c in colormap::lut(&s.map, LUT_SIZE) {
            out.extend_from_slice(&c);
        }
    }
    (out, scales.len() as u32)
}

/// Cut a surface into pieces that each fit one GPU buffer: per piece, the corners it uses (as
/// indices into the surface) and its triangles (as indices into the piece). `None` when the
/// whole surface fits.
fn split_surface(indices: &[u32], n_vertices: usize, max_vertices: usize, max_indices: usize) -> Option<Vec<(Vec<u32>, Vec<u32>)>> {
    if n_vertices <= max_vertices && indices.len() <= max_indices {
        return None;
    }
    let max_vertices = max_vertices.max(3);
    let max_indices = (max_indices / 3 * 3).max(3);
    let mut local = vec![0u32; n_vertices];
    let mut owner = vec![u32::MAX; n_vertices];
    let mut out = vec![];
    let (mut verts, mut tris) = (Vec::new(), Vec::new());
    for t in indices.chunks_exact(3) {
        let piece = out.len() as u32;
        let new = (0..3).filter(|&k| owner[t[k] as usize] != piece && !t[..k].contains(&t[k])).count();
        if verts.len() + new > max_vertices || tris.len() + 3 > max_indices {
            out.push((std::mem::take(&mut verts), std::mem::take(&mut tris)));
        }
        let piece = out.len() as u32;
        for &g in t {
            let gi = g as usize;
            if owner[gi] != piece {
                owner[gi] = piece;
                local[gi] = verts.len() as u32;
                verts.push(g);
            }
            tris.push(local[gi]);
        }
    }
    if !tris.is_empty() {
        out.push((verts, tris));
    }
    Some(out)
}

// ---------------------------------------------------------------------------------------------
// Shaders

const SCENE_WGSL: &str = r#"
struct ViewU {
    view_proj: mat4x4<f32>,
    view: mat4x4<f32>,
    // half the size in pixels; the scene's ambient light share and highlight strength
    half_px: vec4<f32>,
    // 1 = parallel projection, what lines are pulled by, nearest w kept for lines, pixels per point
    params: vec4<f32>,
};

struct Prim {
    color: vec4<f32>,
    // lookup row coordinate, bands, 1 = by value, line width in points
    params: vec4<f32>,
};

@group(0) @binding(0) var<uniform> view: ViewU;
@group(1) @binding(0) var<uniform> prim: Prim;
@group(1) @binding(1) var lut: texture_2d<f32>;
@group(1) @binding(2) var lut_sampler: sampler;

const NO_VALUE: vec3<f32> = vec3<f32>(0.50196078, 0.50196078, 0.50196078);
// set from the Rust constant of that name
const AMBIENT: f32 = AMBIENT_LIGHT;

// The colour of a point from its interpolated (value times has-value, has-value).
fn colour(value: vec2<f32>) -> vec4<f32> {
    if (prim.params.z < 0.5) {
        return prim.color;
    }
    if (value.y < 0.5) {
        return vec4<f32>(NO_VALUE, prim.color.a);
    }
    var t = clamp(value.x / value.y, 0.0, 1.0);
    let n = prim.params.y;
    if (n > 0.5) {
        // colormap::banded
        t = clamp((min(floor(t * n), n - 1.0) + 0.5) / n, 0.0, 1.0);
    }
    let c = textureSampleLevel(lut, lut_sampler, vec2<f32>((t * 255.0 + 0.5) / 256.0, prim.params.x), 0.0);
    return vec4<f32>(c.rgb, prim.color.a);
}

struct TriIn {
    @location(0) pos: vec3<f32>,
    @location(1) value: f32,
    @location(2) normal: vec4<f32>,
};

// invariant: the same triangles drawn again (a highlight's see-through tint over a surface) get
// the very same depth, whichever pipeline draws them
struct TriOut {
    @builtin(position) @invariant clip: vec4<f32>,
    @location(0) vpos: vec3<f32>,
    @location(1) normal: vec3<f32>,
    @location(2) value: vec2<f32>,
};

@vertex
fn vs_tri(v: TriIn) -> TriOut {
    var o: TriOut;
    let p = vec4<f32>(v.pos, 1.0);
    o.clip = view.view_proj * p;
    o.vpos = (view.view * p).xyz;
    o.normal = (view.view * vec4<f32>(v.normal.xyz, 0.0)).xyz;
    o.value = vec2<f32>(v.value, v.normal.w);
    return o;
}

// Headlight along the view (towards the eye is +z in eye space): ambient + diffuse, both sides
// lit, a small highlight from above left.
fn shade(c: vec3<f32>, normal: vec3<f32>) -> vec3<f32> {
    let e = vec3<f32>(0.0, 0.0, 1.0);
    var n = normal;
    if (n.z < 0.0) {
        n = -n;
    }
    let ambient = view.half_px.z;
    let diffuse = ambient + (1.0 - ambient) * min(n.z, 1.0);
    let h = normalize(e + vec3<f32>(-0.36, 0.48, 0.8));
    let spec = view.half_px.w * pow(max(dot(n, h), 0.0), 64.0);
    return min(c * diffuse + vec3<f32>(spec), vec3<f32>(1.0));
}

@fragment
fn fs_tri(f: TriOut) -> @location(0) vec4<f32> {
    // the face normal, for surfaces without corner normals
    let flat_n = cross(dpdx(f.vpos), dpdy(f.vpos));
    var n = f.normal;
    if (dot(n, n) < 1e-6) {
        n = flat_n;
    }
    n = n * inverseSqrt(max(dot(n, n), 1e-30));
    let c = colour(f.value);
    return vec4<f32>(shade(c.rgb, n), c.a);
}

struct SegIn {
    @location(0) p0: vec3<f32>,
    @location(1) v0: f32,
    @location(2) p1: vec3<f32>,
    @location(3) v1: f32,
    @location(4) has: vec2<f32>,
};

struct LineOut {
    @builtin(position) clip: vec4<f32>,
    @location(0) value: vec2<f32>,
};

// A segment as a quad of the line's width on the screen: corners 0, 1 at p0, 2, 3 at p1, each
// end pushed out by half the width so the segments of a polyline join.
@vertex
fn vs_line(@builtin(vertex_index) vi: u32, s: SegIn) -> LineOut {
    var o: LineOut;
    var c0 = view.view_proj * vec4<f32>(s.p0, 1.0);
    var c1 = view.view_proj * vec4<f32>(s.p1, 1.0);
    var a0 = vec2<f32>(s.v0, s.has.x);
    var a1 = vec2<f32>(s.v1, s.has.y);
    // keep both ends in front of the eye
    let wmin = view.params.z;
    let d0 = c0.w - wmin;
    let d1 = c1.w - wmin;
    if (d0 < 0.0 && d1 < 0.0) {
        o.clip = vec4<f32>(0.0, 0.0, -1.0, 1.0);
        o.value = a0;
        return o;
    }
    if (d0 < 0.0) {
        let k = d0 / (d0 - d1);
        c0 = c0 + (c1 - c0) * k;
        a0 = a0 + (a1 - a0) * k;
    } else if (d1 < 0.0) {
        let k = d1 / (d1 - d0);
        c1 = c1 + (c0 - c1) * k;
        a1 = a1 + (a0 - a1) * k;
    }
    let s0 = c0.xy / c0.w * view.half_px.xy;
    let s1 = c1.xy / c1.w * view.half_px.xy;
    var dir = s1 - s0;
    let len = length(dir);
    if (len > 1e-6) {
        dir = dir / len;
    } else {
        dir = vec2<f32>(1.0, 0.0);
    }
    let side = vec2<f32>(-dir.y, dir.x);
    let hw = 0.5 * max(prim.params.w * view.params.w, 1.0);
    var c = c0;
    var a = a0;
    var along = -hw;
    if ((vi & 2u) != 0u) {
        c = c1;
        a = a1;
        along = hw;
    }
    var across = -hw;
    if ((vi & 1u) != 0u) {
        across = hw;
    }
    let off = (side * across + dir * along) / view.half_px.xy * c.w;
    // towards the eye, and at least by what a 32-bit depth tells apart (some of its steps at 1)
    let pull = max(view.params.y, 5e-7 * c.w);
    o.clip = vec4<f32>(c.xy + off, c.z - pull, c.w);
    o.value = a;
    return o;
}

@fragment
fn fs_line(f: LineOut) -> @location(0) vec4<f32> {
    return colour(f.value);
}
"#;

/// The scene shader with the light of [`AMBIENT`] in it.
fn scene_wgsl() -> String {
    SCENE_WGSL.replace("AMBIENT_LIGHT", &format!("{AMBIENT:?}"))
}

/// Copies the scene's picture into egui's frame, pixel for pixel: a triangle covers the paint
/// rectangle (egui cuts it to the screen), each pixel reads the picture's pixel at its offset
/// from the rectangle's top-left corner.
const BLIT_WGSL: &str = r#"
@group(0) @binding(0) var src: texture_2d<f32>;
// x, y: the paint rectangle's top-left corner in the frame, pixels
@group(0) @binding(1) var<uniform> origin: vec4<f32>;

@vertex
fn vs_blit(@builtin(vertex_index) i: u32) -> @builtin(position) vec4<f32> {
    let uv = vec2<f32>(f32((i << 1u) & 2u), f32(i & 2u));
    return vec4<f32>(uv.x * 2.0 - 1.0, 1.0 - uv.y * 2.0, 0.0, 1.0);
}

// the picture's colours come multiplied by their coverage: where the scene was cleared to
// nothing, what egui painted behind shows
fn texel(p: vec4<f32>) -> vec4<f32> {
    let last = vec2<i32>(textureDimensions(src)) - vec2<i32>(1);
    let q = clamp(vec2<i32>(floor(p.xy - origin.xy)), vec2<i32>(0), last);
    return textureLoad(src, q, 0);
}

// egui's usual frame: stores the gamma-encoded colours as they are
@fragment
fn fs_gamma(@builtin(position) p: vec4<f32>) -> @location(0) vec4<f32> {
    return texel(p);
}

fn to_linear(c: vec3<f32>) -> vec3<f32> {
    let lo = c / 12.92;
    let hi = pow((c + vec3<f32>(0.055)) / 1.055, vec3<f32>(2.4));
    return select(hi, lo, c <= vec3<f32>(0.04045));
}

// an sRGB frame encodes what it is given, so give it linear colours
@fragment
fn fs_linear(@builtin(position) p: vec4<f32>) -> @location(0) vec4<f32> {
    let t = texel(p);
    return vec4<f32>(to_linear(t.rgb / max(t.a, 0.0001)) * t.a, t.a);
}
"#;

const TRI_ATTRIBUTES: [wgpu::VertexAttribute; 3] = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32, 2 => Snorm16x4];
const SEGMENT_ATTRIBUTES: [wgpu::VertexAttribute; 5] = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32, 2 => Float32x3, 3 => Float32, 4 => Float32x2];

// ---------------------------------------------------------------------------------------------
// GPU objects

/// Pipelines and layouts, one set per device (shared by every view).
pub struct Gpu {
    /// Samples per pixel: 4 when the adapter can, else 1.
    pub samples: u32,
    view_layout: wgpu::BindGroupLayout,
    prim_layout: wgpu::BindGroupLayout,
    blit_layout: wgpu::BindGroupLayout,
    tri_opaque: wgpu::RenderPipeline,
    /// See-through triangles, back faces first, then front faces.
    tri_back: wgpu::RenderPipeline,
    tri_front: wgpu::RenderPipeline,
    line_opaque: wgpu::RenderPipeline,
    line_blend: wgpu::RenderPipeline,
    blit: wgpu::RenderPipeline,
    sampler: wgpu::Sampler,
    /// Bytes between primitives in the primitive uniform buffer.
    prim_stride: u64,
    max_buffer: u64,
    max_texture: u32,
}

impl Gpu {
    /// Pipelines for `device`; `target` is the format of the frame the view is shown in.
    pub fn new(device: &wgpu::Device, adapter: &wgpu::Adapter, target: wgpu::TextureFormat) -> Gpu {
        let msaa = |f: wgpu::TextureFormat| adapter.get_texture_format_features(f).flags.sample_count_supported(4);
        let samples = if msaa(COLOR_FORMAT) && msaa(DEPTH_FORMAT) { 4 } else { 1 };
        let limits = device.limits();
        let uniform = |binding: u32, dynamic: bool, size: u64| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::VERTEX | wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: dynamic, min_binding_size: wgpu::BufferSize::new(size) },
            count: None,
        };
        let texture = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Texture {
                sample_type: wgpu::TextureSampleType::Float { filterable: true },
                view_dimension: wgpu::TextureViewDimension::D2,
                multisampled: false,
            },
            count: None,
        };
        let sampler_entry = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
            count: None,
        };
        let view_layout = device
            .create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("render3d view"), entries: &[uniform(0, false, std::mem::size_of::<ViewUniform>() as u64)] });
        let prim_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("render3d primitive"),
            entries: &[uniform(0, true, std::mem::size_of::<PrimUniform>() as u64), texture(1), sampler_entry(2)],
        });
        let blit_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("render3d blit"), entries: &[texture(0), uniform(1, false, 16)] });
        let scene_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("render3d scene"),
            bind_group_layouts: &[Some(&view_layout), Some(&prim_layout)],
            immediate_size: 0,
        });
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("render3d scene"), source: wgpu::ShaderSource::Wgsl(scene_wgsl().into()) });
        let tri_buffers =
            [Some(wgpu::VertexBufferLayout { array_stride: std::mem::size_of::<TriVertex>() as u64, step_mode: wgpu::VertexStepMode::Vertex, attributes: &TRI_ATTRIBUTES })];
        let seg_buffers =
            [Some(wgpu::VertexBufferLayout { array_stride: std::mem::size_of::<Segment>() as u64, step_mode: wgpu::VertexStepMode::Instance, attributes: &SEGMENT_ATTRIBUTES })];
        let pipeline = |label: &str, lines: bool, cull: Option<wgpu::Face>, blend: bool| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&scene_layout),
                vertex: wgpu::VertexState {
                    module: &module,
                    entry_point: Some(if lines { "vs_line" } else { "vs_tri" }),
                    compilation_options: Default::default(),
                    buffers: if lines { &seg_buffers } else { &tri_buffers },
                },
                primitive: wgpu::PrimitiveState {
                    topology: if lines { wgpu::PrimitiveTopology::TriangleStrip } else { wgpu::PrimitiveTopology::TriangleList },
                    cull_mode: cull,
                    ..Default::default()
                },
                depth_stencil: Some(wgpu::DepthStencilState {
                    format: DEPTH_FORMAT,
                    depth_write_enabled: Some(!blend),
                    // see-through triangles also show where they are just as near: a highlight's
                    // tint lies on the surface it covers
                    depth_compare: Some(if lines || blend { wgpu::CompareFunction::LessEqual } else { wgpu::CompareFunction::Less }),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: wgpu::MultisampleState { count: samples, ..Default::default() },
                fragment: Some(wgpu::FragmentState {
                    module: &module,
                    entry_point: Some(if lines { "fs_line" } else { "fs_tri" }),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState { format: COLOR_FORMAT, blend: blend.then_some(wgpu::BlendState::ALPHA_BLENDING), write_mask: wgpu::ColorWrites::ALL })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        let tri_opaque = pipeline("render3d triangles", false, None, false);
        let tri_back = pipeline("render3d see-through back faces", false, Some(wgpu::Face::Front), true);
        let tri_front = pipeline("render3d see-through front faces", false, Some(wgpu::Face::Back), true);
        let line_opaque = pipeline("render3d lines", true, None, false);
        let line_blend = pipeline("render3d see-through lines", true, None, true);
        let blit_module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("render3d blit"), source: wgpu::ShaderSource::Wgsl(BLIT_WGSL.into()) });
        let blit_pipeline_layout =
            device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("render3d blit"), bind_group_layouts: &[Some(&blit_layout)], immediate_size: 0 });
        let blit = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("render3d blit"),
            layout: Some(&blit_pipeline_layout),
            vertex: wgpu::VertexState { module: &blit_module, entry_point: Some("vs_blit"), compilation_options: Default::default(), buffers: &[] },
            primitive: wgpu::PrimitiveState::default(),
            depth_stencil: None,
            multisample: wgpu::MultisampleState::default(),
            fragment: Some(wgpu::FragmentState {
                module: &blit_module,
                entry_point: Some(if target.is_srgb() { "fs_linear" } else { "fs_gamma" }),
                compilation_options: Default::default(),
                targets: &[Some(wgpu::ColorTargetState { format: target, blend: Some(wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING), write_mask: wgpu::ColorWrites::ALL })],
            }),
            multiview_mask: None,
            cache: None,
        });
        let sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("render3d"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            address_mode_w: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        let prim_stride = wgpu::util::align_to(std::mem::size_of::<PrimUniform>() as u64, limits.min_uniform_buffer_offset_alignment as u64);
        Gpu {
            samples,
            view_layout,
            prim_layout,
            blit_layout,
            tri_opaque,
            tri_back,
            tri_front,
            line_opaque,
            line_blend,
            blit,
            sampler,
            prim_stride,
            max_buffer: limits.max_buffer_size,
            max_texture: limits.max_texture_dimension_2d,
        }
    }

    /// The pipelines of the device behind egui's renderer, made on first use.
    fn shared(rs: &RenderState) -> Arc<Gpu> {
        let mut r = rs.renderer.write();
        if let Some(g) = r.callback_resources.get::<Arc<Gpu>>() {
            return g.clone();
        }
        let g = Arc::new(Gpu::new(&rs.device, &rs.adapter, rs.target_format));
        r.callback_resources.insert(g.clone());
        g
    }
}

/// A run of triangles in one buffer pair.
struct SurfaceDraw {
    vertices: wgpu::Buffer,
    indices: wgpu::Buffer,
    count: u32,
    /// Index of the primitive in the drawing.
    prim: usize,
}

/// A run of line segments in one buffer.
struct LineDraw {
    segments: wgpu::Buffer,
    count: u32,
    prim: usize,
}

/// A drawing on the GPU, made once per drawing.
pub struct GpuScene {
    /// Positions are uploaded relative to this point (the middle of the drawing), for precision.
    origin: V3,
    /// The scene's light: ambient share, highlight strength.
    light: [f32; 2],
    surfaces: Vec<SurfaceDraw>,
    lines: Vec<LineDraw>,
    /// Each primitive's own uniforms; what the GPU reads also has the view's overrides.
    base: Vec<PrimUniform>,
    stride: usize,
    prim_buffer: wgpu::Buffer,
    prim_bind: wgpu::BindGroup,
    pub triangles: usize,
    pub segments: usize,
}

impl GpuScene {
    pub fn new(gpu: &Gpu, device: &wgpu::Device, queue: &wgpu::Queue, d: &Drawing) -> GpuScene {
        let origin = bounds_of(d).map_or([0.0; 3], |(lo, hi)| mul(add(lo, hi), 0.5));
        GpuScene::at(gpu, device, queue, d, origin)
    }

    /// [`GpuScene::new`] with positions relative to `origin`: a drawing shown over another (an
    /// overlay) is uploaded relative to the other's origin, so both are seen by one camera.
    fn at(gpu: &Gpu, device: &wgpu::Device, queue: &wgpu::Queue, d: &Drawing, origin: V3) -> GpuScene {
        let (lut, rows) = lut_rows(&d.scales);
        let lut_texture = device.create_texture_with_data(
            queue,
            &wgpu::TextureDescriptor {
                label: Some("render3d colour scales"),
                size: wgpu::Extent3d { width: LUT_SIZE as u32, height: rows, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Rgba8Unorm,
                usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
                view_formats: &[],
            },
            wgpu::util::TextureDataOrder::LayerMajor,
            &lut,
        );
        let stride = gpu.prim_stride as usize;
        let mut base = Vec::with_capacity(d.primitives.len());
        let (mut surfaces, mut lines) = (vec![], vec![]);
        let (mut triangles, mut segments) = (0, 0);
        let max_vertices = (gpu.max_buffer / std::mem::size_of::<TriVertex>() as u64) as usize;
        let max_indices = (gpu.max_buffer / 4) as usize;
        let max_segments = ((gpu.max_buffer / std::mem::size_of::<Segment>() as u64) as usize).max(1);
        for (i, p) in d.primitives.iter().enumerate() {
            let (color, scale, by_value, width) = match p {
                Primitive::Triangles(t) => (t.color, t.scale, colored_by_value(t.values.len(), t.scale, d.scales.len()), 0.0),
                Primitive::Lines(l) => (l.color, l.scale, colored_by_value(l.values.len(), l.scale, d.scales.len()), l.width),
            };
            let row = scale.filter(|_| by_value).unwrap_or(0);
            let levels = if by_value { d.scales[row].levels as f32 } else { 0.0 };
            base.push(PrimUniform { color, params: [(row as f32 + 0.5) / rows as f32, levels, if by_value { 1.0 } else { 0.0 }, width] });
            match p {
                Primitive::Triangles(t) => {
                    let (vertices, indices) = pack_surface(t, by_value, origin);
                    triangles += indices.len() / 3;
                    let mut add_piece = |v: &[TriVertex], ix: &[u32]| {
                        if ix.is_empty() {
                            return;
                        }
                        surfaces.push(SurfaceDraw {
                            vertices: device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                                label: Some("render3d corners"),
                                contents: bytemuck::cast_slice(v),
                                usage: wgpu::BufferUsages::VERTEX,
                            }),
                            indices: device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                                label: Some("render3d triangles"),
                                contents: bytemuck::cast_slice(ix),
                                usage: wgpu::BufferUsages::INDEX,
                            }),
                            count: ix.len() as u32,
                            prim: i,
                        });
                    };
                    match split_surface(&indices, vertices.len(), max_vertices, max_indices) {
                        None => add_piece(&vertices, &indices),
                        Some(pieces) => {
                            for (corners, tris) in pieces {
                                let v: Vec<TriVertex> = corners.iter().map(|&g| vertices[g as usize]).collect();
                                add_piece(&v, &tris);
                            }
                        }
                    }
                }
                Primitive::Lines(l) => {
                    let segs = segments_of(l, by_value, origin);
                    segments += segs.len();
                    for chunk in segs.chunks(max_segments) {
                        lines.push(LineDraw {
                            segments: device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                                label: Some("render3d segments"),
                                contents: bytemuck::cast_slice(chunk),
                                usage: wgpu::BufferUsages::VERTEX,
                            }),
                            count: chunk.len() as u32,
                            prim: i,
                        });
                    }
                }
            }
        }
        let (params, _) = prim_bytes(&base, stride, &[]);
        let prim_buffer = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("render3d primitives"),
            contents: &params,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let lut_view = lut_texture.create_view(&Default::default());
        let prim_bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("render3d primitives"),
            layout: &gpu.prim_layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                        buffer: &prim_buffer,
                        offset: 0,
                        size: wgpu::BufferSize::new(std::mem::size_of::<PrimUniform>() as u64),
                    }),
                },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&lut_view) },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Sampler(&gpu.sampler) },
            ],
        });
        let light = d.light();
        GpuScene { origin, light: [light.ambient, light.highlight], surfaces, lines, base, stride, prim_buffer, prim_bind, triangles, segments }
    }

    /// Write the primitive colours with `overrides` for what is drawn next; how each primitive
    /// shows.
    fn apply(&self, queue: &wgpu::Queue, overrides: &[(usize, [f32; 4])]) -> Vec<Show> {
        let (bytes, shows) = prim_bytes(&self.base, self.stride, overrides);
        queue.write_buffer(&self.prim_buffer, 0, &bytes);
        shows
    }
}

/// The pictures a view draws into, made again when the view's size changes.
struct Targets {
    size: [u32; 2],
    /// The multisampled colour, resolved into `resolved` (absent at one sample per pixel).
    msaa: Option<wgpu::TextureView>,
    depth: wgpu::TextureView,
    resolved: wgpu::Texture,
    resolved_view: wgpu::TextureView,
    /// Where the paint rectangle starts in egui's frame (pixels, written every frame).
    blit_origin: wgpu::Buffer,
    /// `resolved` and `blit_origin` for the blit into egui's frame.
    blit_bind: wgpu::BindGroup,
}

impl Targets {
    fn new(gpu: &Gpu, device: &wgpu::Device, size: [u32; 2]) -> Targets {
        let texture = |label: &str, format: wgpu::TextureFormat, samples: u32, usage: wgpu::TextureUsages| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some(label),
                size: wgpu::Extent3d { width: size[0], height: size[1], depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: samples,
                dimension: wgpu::TextureDimension::D2,
                format,
                usage,
                view_formats: &[],
            })
        };
        let msaa = (gpu.samples > 1).then(|| texture("render3d colour", COLOR_FORMAT, gpu.samples, wgpu::TextureUsages::RENDER_ATTACHMENT).create_view(&Default::default()));
        let depth = texture("render3d depth", DEPTH_FORMAT, gpu.samples, wgpu::TextureUsages::RENDER_ATTACHMENT).create_view(&Default::default());
        let resolved = texture("render3d picture", COLOR_FORMAT, 1, wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_SRC);
        let resolved_view = resolved.create_view(&Default::default());
        let blit_origin = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("render3d blit origin"),
            size: 16,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let blit_bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("render3d blit"),
            layout: &gpu.blit_layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&resolved_view) },
                wgpu::BindGroupEntry { binding: 1, resource: blit_origin.as_entire_binding() },
            ],
        });
        Targets { size, msaa, depth, resolved, resolved_view, blit_origin, blit_bind }
    }
}

/// A camera buffer and its bind group.
fn view_binding(gpu: &Gpu, device: &wgpu::Device) -> (wgpu::Buffer, wgpu::BindGroup) {
    let buffer = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("render3d camera"),
        size: std::mem::size_of::<ViewUniform>() as u64,
        usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    let bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
        label: Some("render3d camera"),
        layout: &gpu.view_layout,
        entries: &[wgpu::BindGroupEntry { binding: 0, resource: buffer.as_entire_binding() }],
    });
    (buffer, bind)
}

/// The camera uniforms for a view `size_pt` points (`px` pixels) of positions relative to `origin`.
fn view_uniform(cam: &Camera, origin: V3, light: [f32; 2], size_pt: [f32; 2], px: [u32; 2], ppp: f32) -> ViewUniform {
    let m = cam.matrices(size_pt[0], size_pt[1], origin);
    // a share of the distance is one number for all lines before the division by w: what a perspective keeps in its
    // depth is near / distance, and a parallel projection has the eye as far off as a perspective one would be
    let deep = m.far - m.near;
    let (ortho, wmin, share) = if cam.perspective { (0.0, 0.999 * m.near, m.near * m.far / deep) } else { (1.0, 1e-6, cam.dist / deep) };
    ViewUniform { view_proj: m.view_proj, view: m.view, half_px: [0.5 * px[0] as f32, 0.5 * px[1] as f32, light[0], light[1]], params: [ortho, LINE_BIAS * share, wmin, ppp] }
}

fn wgpu_color(c: Color32) -> wgpu::Color {
    let [r, g, b, a] = c.to_srgba_unmultiplied();
    wgpu::Color { r: r as f64 / 255.0, g: g as f64 / 255.0, b: b as f64 / 255.0, a: a as f64 / 255.0 }
}

/// Record the scene pass: clear, then each of `scenes` in turn (a drawing, then what is drawn
/// over it): its opaque triangles and lines, then its see-through ones (depth-tested, not
/// written; back faces before front faces); resolved into `t.resolved`.
fn encode_scene(gpu: &Gpu, enc: &mut wgpu::CommandEncoder, t: &Targets, view_bind: &wgpu::BindGroup, scenes: &[(&GpuScene, &[Show])], clear: Color32) {
    let (view, resolve) = match &t.msaa {
        Some(m) => (m, Some(&t.resolved_view)),
        None => (&t.resolved_view, None),
    };
    let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
        label: Some("render3d scene"),
        color_attachments: &[Some(wgpu::RenderPassColorAttachment {
            view,
            depth_slice: None,
            resolve_target: resolve,
            ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu_color(clear)), store: if resolve.is_some() { wgpu::StoreOp::Discard } else { wgpu::StoreOp::Store } },
        })],
        depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
            view: &t.depth,
            depth_ops: Some(wgpu::Operations { load: wgpu::LoadOp::Clear(1.0), store: wgpu::StoreOp::Discard }),
            stencil_ops: None,
        }),
        ..Default::default()
    });
    if scenes.is_empty() {
        return;
    }
    pass.set_bind_group(0, view_bind, &[]);
    for &(s, shows) in scenes {
        let show = |p: usize| shows.get(p).copied().unwrap_or(Show::Hidden);
        let slot = |p: usize| (p * s.stride) as u32;
        let surface = |pass: &mut wgpu::RenderPass<'_>, d: &SurfaceDraw| {
            pass.set_bind_group(1, &s.prim_bind, &[slot(d.prim)]);
            pass.set_vertex_buffer(0, d.vertices.slice(..));
            pass.set_index_buffer(d.indices.slice(..), wgpu::IndexFormat::Uint32);
            pass.draw_indexed(0..d.count, 0, 0..1);
        };
        let line = |pass: &mut wgpu::RenderPass<'_>, d: &LineDraw| {
            pass.set_bind_group(1, &s.prim_bind, &[slot(d.prim)]);
            pass.set_vertex_buffer(0, d.segments.slice(..));
            pass.draw(0..4, 0..d.count);
        };
        pass.set_pipeline(&gpu.tri_opaque);
        for d in s.surfaces.iter().filter(|d| show(d.prim) == Show::Opaque) {
            surface(&mut pass, d);
        }
        pass.set_pipeline(&gpu.line_opaque);
        for d in s.lines.iter().filter(|d| show(d.prim) == Show::Opaque) {
            line(&mut pass, d);
        }
        for d in s.surfaces.iter().filter(|d| show(d.prim) == Show::SeeThrough) {
            pass.set_pipeline(&gpu.tri_back);
            surface(&mut pass, d);
            pass.set_pipeline(&gpu.tri_front);
            surface(&mut pass, d);
        }
        pass.set_pipeline(&gpu.line_blend);
        for d in s.lines.iter().filter(|d| show(d.prim) == Show::SeeThrough) {
            line(&mut pass, d);
        }
    }
}

/// The paint callback: draws the scene in `prepare` (before egui's pass), then copies the
/// picture into egui's frame in `paint`.
struct Paint {
    gpu: Arc<Gpu>,
    /// The drawing, then what is drawn over it.
    scenes: Vec<(Arc<GpuScene>, Vec<Show>)>,
    view_bind: wgpu::BindGroup,
    targets: Arc<Targets>,
    clear: Color32,
}

impl egui_wgpu::CallbackTrait for Paint {
    fn prepare(
        &self,
        _device: &wgpu::Device,
        _queue: &wgpu::Queue,
        _screen: &egui_wgpu::ScreenDescriptor,
        encoder: &mut wgpu::CommandEncoder,
        _resources: &mut egui_wgpu::CallbackResources,
    ) -> Vec<wgpu::CommandBuffer> {
        let scenes: Vec<(&GpuScene, &[Show])> = self.scenes.iter().map(|(s, shows)| (&**s, &shows[..])).collect();
        encode_scene(&self.gpu, encoder, &self.targets, &self.view_bind, &scenes, self.clear);
        Vec::new()
    }

    fn paint(&self, _info: egui::PaintCallbackInfo, pass: &mut wgpu::RenderPass<'static>, _resources: &egui_wgpu::CallbackResources) {
        pass.set_pipeline(&self.gpu.blit);
        pass.set_bind_group(0, &self.targets.blit_bind, &[]);
        pass.draw(0..3, 0..1);
    }
}

/// Read a picture back from the GPU after submitting `before` and `enc`.
fn read_back(device: &wgpu::Device, queue: &wgpu::Queue, mut enc: wgpu::CommandEncoder, before: Vec<wgpu::CommandBuffer>, texture: &wgpu::Texture) -> Option<ColorImage> {
    let (w, h) = (texture.width(), texture.height());
    let row = w * 4;
    let padded = wgpu::util::align_to(row, wgpu::COPY_BYTES_PER_ROW_ALIGNMENT);
    let buffer = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("render3d read back"),
        size: padded as u64 * h as u64,
        usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    enc.copy_texture_to_buffer(
        texture.as_image_copy(),
        wgpu::TexelCopyBufferInfo { buffer: &buffer, layout: wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(padded), rows_per_image: None } },
        wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 },
    );
    let index = queue.submit(before.into_iter().chain(std::iter::once(enc.finish())));
    let (tx, rx) = std::sync::mpsc::channel();
    buffer.slice(..).map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    device.poll(wgpu::PollType::Wait { submission_index: Some(index), timeout: None }).ok()?;
    rx.recv().ok()?.ok()?;
    let pixels = {
        let data = buffer.slice(..).get_mapped_range().ok()?;
        let mut px = Vec::with_capacity((w * h) as usize);
        for y in 0..h as usize {
            for c in data[y * padded as usize..][..row as usize].chunks_exact(4) {
                px.push(Color32::from_rgba_premultiplied(c[0], c[1], c[2], c[3]));
            }
        }
        px
    };
    buffer.unmap();
    Some(ColorImage::new([w as usize, h as usize], pixels))
}

/// egui shapes to draw on top of an offscreen picture: what and where, and the renderer that
/// draws them (made on first use).
struct Overlay<'a> {
    ctx: &'a egui::Context,
    shapes: Vec<Shape>,
    renderer: &'a mut Option<egui_wgpu::Renderer>,
}

/// Render the scene offscreen at `px` pixels (`ppp` pixels per point), draw `overlay` on top
/// and read the picture back.
#[allow(clippy::too_many_arguments)]
fn render_picture(
    gpu: &Gpu,
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    scenes: &[(&GpuScene, &[Show])],
    cam: &Camera,
    px: [u32; 2],
    ppp: f32,
    clear: Color32,
    overlay: Option<Overlay<'_>>,
) -> Option<ColorImage> {
    let targets = Targets::new(gpu, device, px);
    let (uniforms, bind) = view_binding(gpu, device);
    let size_pt = [px[0] as f32 / ppp, px[1] as f32 / ppp];
    let (origin, light) = scenes.first().map_or(([0.0; 3], STANDARD_LIGHT), |s| (s.0.origin, s.0.light));
    queue.write_buffer(&uniforms, 0, bytemuck::bytes_of(&view_uniform(cam, origin, light, size_pt, px, ppp)));
    let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("render3d picture") });
    encode_scene(gpu, &mut enc, &targets, &bind, scenes, clear);
    let mut before = vec![];
    if let Some(o) = overlay {
        let r = o.renderer.get_or_insert_with(|| {
            egui_wgpu::Renderer::new(device, COLOR_FORMAT, egui_wgpu::RendererOptions { msaa_samples: 1, depth_stencil_format: None, dithering: false, ..Default::default() })
        });
        // the whole font atlas: glyphs laid out this frame are not on the GPU yet
        let font = o.ctx.fonts(|f| f.image());
        r.update_texture(device, queue, egui::TextureId::default(), &egui::epaint::ImageDelta::full(font, egui::epaint::TextureAtlas::texture_options()));
        let clip = Rect::from_min_size(Pos2::ZERO, size_pt.into());
        let prims = o.ctx.tessellate(o.shapes.into_iter().map(|shape| egui::epaint::ClippedShape::new(clip, shape)).collect(), ppp);
        let screen = egui_wgpu::ScreenDescriptor { size_in_pixels: px, pixels_per_point: ppp };
        before = r.update_buffers(device, queue, &mut enc, &prims, &screen);
        let mut pass = enc
            .begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("render3d overlay"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &targets.resolved_view,
                    depth_slice: None,
                    resolve_target: None,
                    ops: wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store },
                })],
                ..Default::default()
            })
            .forget_lifetime();
        r.render(&mut pass, &prims, &screen);
    }
    read_back(device, queue, enc, before, &targets.resolved)
}

// ---------------------------------------------------------------------------------------------
// The view

/// The sizes the Save picture dialog offers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SizeChoice {
    /// As big as the view is on the screen.
    Screen,
    P1080,
    P2160,
    Custom,
}

impl SizeChoice {
    pub(crate) const ALL: [SizeChoice; 4] = [SizeChoice::Screen, SizeChoice::P1080, SizeChoice::P2160, SizeChoice::Custom];
    pub(crate) const LABELS: [&'static str; 4] = ["Screen", "1920 x 1080", "3840 x 2160", "Custom"];

    /// The picture's size in pixels, no side beyond `max`.
    pub(crate) fn px(self, screen: [u32; 2], custom: [u32; 2], max: u32) -> [u32; 2] {
        let s = match self {
            SizeChoice::Screen => screen,
            SizeChoice::P1080 => [1920, 1080],
            SizeChoice::P2160 => [3840, 2160],
            SizeChoice::Custom => custom,
        };
        s.map(|v| v.clamp(16, max.max(16)))
    }

    /// The text scale a picture `width` pixels across gets on a view `screen_width` pixels across.
    pub(crate) fn scale(set: Option<f32>, width: u32, screen_width: u32) -> f32 {
        PictureSpec { width, text_scale: set, ..PictureSpec::default() }.text_scale_for(screen_width as f32)
    }
}

/// What the Save picture dialog holds while it is open.
struct PictureDialog {
    size: SizeChoice,
    /// The size typed for Custom.
    custom: [u32; 2],
    spec: PictureSpec,
}

impl PictureDialog {
    /// Starts from the picture the scene saved last: its size when it is one of the presets or a
    /// custom one; the screen's when it saved none.
    fn new(saved: Option<PictureSpec>) -> PictureDialog {
        let Some(spec) = saved else { return PictureDialog { size: SizeChoice::Screen, custom: [1920, 1080], spec: PictureSpec::default() } };
        let size = match [spec.width, spec.height] {
            [1920, 1080] => SizeChoice::P1080,
            [3840, 2160] => SizeChoice::P2160,
            _ => SizeChoice::Custom,
        };
        PictureDialog { size, custom: [spec.width.max(16), spec.height.max(16)], spec }
    }
}

/// What the next frame (the first that knows the view's size) does to the camera.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pending {
    None,
    /// Look from `Render3d::view` (and fit).
    View,
    /// Fit everything in, keeping the direction.
    Fit,
    /// Fit what a view starts at in, keeping the direction: the body, when that is tiny in the drawing.
    Start,
    /// Frame the solid, keeping the tunnel in the camera's depth range.
    Part,
    /// Choose a direction and frame just the solid.
    PartView,
}

/// Colours of the overlays, from the theme of the last frame.
#[derive(Clone, Copy, Debug)]
struct Colors {
    text: Color32,
    weak: Color32,
    background: Color32,
}

/// One view's GPU objects.
struct ViewGpu {
    gpu: Arc<Gpu>,
    uniforms: wgpu::Buffer,
    view_bind: wgpu::BindGroup,
    /// The drawing on the GPU, with the drawing it was made from (to see when that changes).
    scene: Option<(Arc<Drawing>, Arc<GpuScene>)>,
    /// The overlay on the GPU, with the drawing and the origin it was made with.
    overlay_scene: Option<(Arc<Drawing>, V3, Arc<GpuScene>)>,
    targets: Option<Arc<Targets>>,
    /// egui's renderer for the overlays of pictures.
    overlay: Option<egui_wgpu::Renderer>,
    /// Seconds the last upload of a drawing took.
    upload: f64,
}

impl ViewGpu {
    fn get<'a>(slot: &'a mut Option<ViewGpu>, rs: &RenderState) -> &'a mut ViewGpu {
        slot.get_or_insert_with(|| {
            let gpu = Gpu::shared(rs);
            let (uniforms, view_bind) = view_binding(&gpu, &rs.device);
            ViewGpu { gpu, uniforms, view_bind, scene: None, overlay_scene: None, targets: None, overlay: None, upload: 0.0 }
        })
    }

    /// The drawing on the GPU, uploaded when it is not the one uploaded last.
    fn sync(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, d: Option<&Arc<Drawing>>) -> Option<Arc<GpuScene>> {
        let Some(d) = d else {
            self.scene = None;
            return None;
        };
        match &self.scene {
            Some((old, s)) if Arc::ptr_eq(old, d) => Some(s.clone()),
            _ => {
                let t0 = std::time::Instant::now();
                let s = Arc::new(GpuScene::new(&self.gpu, device, queue, d));
                self.upload = t0.elapsed().as_secs_f64();
                self.scene = Some((d.clone(), s.clone()));
                Some(s)
            }
        }
    }

    /// The overlay on the GPU, relative to `origin` (the drawing's), uploaded when it or the
    /// origin is not the one uploaded last.
    fn sync_overlay(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, d: Option<&Arc<Drawing>>, origin: V3) -> Option<Arc<GpuScene>> {
        let Some(d) = d else {
            self.overlay_scene = None;
            return None;
        };
        match &self.overlay_scene {
            Some((old, at, s)) if Arc::ptr_eq(old, d) && *at == origin => Some(s.clone()),
            _ => {
                let s = Arc::new(GpuScene::at(&self.gpu, device, queue, d, origin));
                self.overlay_scene = Some((d.clone(), origin, s.clone()));
                Some(s)
            }
        }
    }

    fn targets(&mut self, device: &wgpu::Device, size: [u32; 2]) -> Arc<Targets> {
        match &self.targets {
            Some(t) if t.size == size => t.clone(),
            _ => {
                let t = Arc::new(Targets::new(&self.gpu, device, size));
                self.targets = Some(t.clone());
                t
            }
        }
    }
}

/// Size in pixels of a paint rectangle, rounded as egui rounds its viewport.
fn pixel_size(rect: Rect, ppp: f32, max: u32) -> [u32; 2] {
    let w = (ppp * rect.max.x).round() - (ppp * rect.min.x).round();
    let h = (ppp * rect.max.y).round() - (ppp * rect.min.y).round();
    [(w.max(1.0) as u32).min(max.max(1)), (h.max(1.0) as u32).min(max.max(1))]
}

fn help(term: &str) -> String {
    fluidcraft_api::glossary::lookup(term).map(fluidcraft_api::glossary::tooltip).unwrap_or_default()
}

/// A 3D view of a [`Drawing`] on the GPU, with the CAD mouse of [`orbit_input`], view presets,
/// colour bars, axes and the drawing's notes. One per view tab.
pub struct Render3d {
    drawing: Option<Arc<Drawing>>,
    /// Drawn over the drawing, in the same place (the highlight of what is selected).
    overlay: Option<Arc<Drawing>>,
    bounds: Option<(V3, V3)>,
    /// Only the geometry view knows the bounds of the part without the wind tunnel.
    pub part_bounds: Option<(V3, V3)>,
    /// Where a view starts when the body is hardly to be seen in the drawing ([`Drawing::focus`]).
    focus: Option<(V3, V3)>,
    /// Last automatic framing and its target (Fit, Part, or View when that starts at the body). A
    /// manual camera move cancels it.
    fitted: Option<(Camera, Pending)>,
    camera: Camera,
    /// The view kept with Save view; R comes back to it.
    saved_view: Option<Camera>,
    view: View,
    pending: Pending,
    /// A drawing with something in it has come (the first one sets the view).
    seen: bool,
    /// Size of the view in points, last frame.
    size: [f32; 2],
    colors: Colors,
    ctx: Option<egui::Context>,
    gpu: Option<ViewGpu>,
    /// Solid colours replacing primitives' own, by primitive index.
    overrides: Vec<(usize, [f32; 4])>,
    /// Save picture… was pressed: the dialog opens once the view has been drawn.
    save: bool,
    /// The Save picture dialog: open, and what it holds.
    dialog: Option<PictureDialog>,
    /// The size, text scale and background the scene last saved a picture with; the dialog starts
    /// from it (set by the field scene's view from the scene).
    pub picture_spec: Option<PictureSpec>,
    /// What a picture was saved or copied with, for the scene to keep (taken by its view).
    pub picture_done: Option<PictureSpec>,
    /// What the last Save picture… did, and when.
    status: Option<(String, std::time::Instant)>,
    /// Draw the x, y, z axes in the bottom-left corner.
    pub show_axes: bool,
    /// The bar above the view (Fit, View direction, Perspective, Save picture…) and the mouse
    /// help below it.
    pub show_toolbar: bool,
}

impl Default for Render3d {
    fn default() -> Self {
        Render3d::new()
    }
}

impl Render3d {
    pub fn new() -> Render3d {
        Render3d {
            drawing: None,
            overlay: None,
            bounds: None,
            part_bounds: None,
            focus: None,
            fitted: None,
            camera: Camera::default(),
            saved_view: None,
            view: View::Iso,
            pending: Pending::None,
            seen: false,
            size: [0.0; 2],
            colors: Colors { text: Color32::from_gray(30), weak: Color32::from_gray(120), background: Color32::from_gray(248) },
            ctx: None,
            gpu: None,
            overrides: vec![],
            save: false,
            dialog: None,
            picture_spec: None,
            picture_done: None,
            status: None,
            show_axes: true,
            show_toolbar: true,
        }
    }

    /// Where the view looks from now, for renderers outside Studio (Blender); None before
    /// anything has been drawn.
    pub fn outside_camera(&self) -> Option<fluidcraft_post::Camera> {
        self.seen.then(|| self.camera.post_camera())
    }

    /// Show `d`. It goes to the GPU only when it is not the drawing shown now (`Arc::ptr_eq`):
    /// keep the `Arc` while the drawing is unchanged. The first drawing sets the view and fits.
    pub fn set_drawing(&mut self, d: Arc<Drawing>) {
        if self.drawing.as_ref().is_some_and(|o| Arc::ptr_eq(o, &d)) {
            return;
        }
        self.bounds = bounds_of(&d);
        self.focus = d.focus;
        // Updating a preview can change the depth range without moving the camera.
        if let Some((lo, hi)) = self.bounds {
            let framed = self.fitted.filter(|(camera, _)| *camera == self.camera);
            self.camera.enclose(lo, hi);
            self.fitted = framed.map(|(_, target)| (self.camera, target));
            if !self.seen {
                self.seen = true;
                self.pending = Pending::View;
            }
        }
        self.drawing = Some(d);
    }

    #[allow(dead_code)]
    pub fn drawing(&self) -> Option<&Arc<Drawing>> {
        self.drawing.as_ref()
    }

    /// Draw `d` over the drawing, in the same place: the highlight of what is selected. It goes
    /// to the GPU on its own (when it is not the overlay shown now, `Arc::ptr_eq`), so a new one
    /// leaves the drawing where it is. Saved pictures leave it out.
    pub fn set_overlay(&mut self, d: Option<Arc<Drawing>>) {
        self.overlay = d;
    }

    /// Draw some primitives (by index into the drawing's primitives) in a solid colour instead
    /// of their own, or hide them with opacity 0: for what is picked in the tree, or colours that
    /// follow the theme. Cheap: the drawing stays on the GPU as it is.
    pub fn set_overrides(&mut self, overrides: &[(usize, [f32; 4])]) {
        self.overrides.clear();
        self.overrides.extend_from_slice(overrides);
    }

    /// A replacement part has its own coordinate system. Do not restore the previous eye with R.
    pub fn replace_part(&mut self) {
        self.saved_view = None;
        self.fitted = None;
        self.pending = Pending::Start;
    }

    /// Look from `v` (a preset fits everything in, or the body when that is tiny), from the next
    /// frame on.
    pub fn set_view(&mut self, v: &View) {
        self.view = *v;
        self.pending = Pending::View;
    }

    /// What Fit part frames: the part of the geometry view, or the body a view starts at.
    fn part_box(&self) -> Option<(V3, V3)> {
        self.part_bounds.or(self.focus)
    }

    /// Fit everything in, keeping the direction ("Fit", F, double-click).
    pub fn fit(&mut self) {
        if self.pending == Pending::None {
            self.pending = Pending::Fit;
        }
    }

    /// Fit in what a view starts at, keeping the direction: everything, or the body when that is tiny.
    pub fn start(&mut self) {
        if self.pending == Pending::None {
            self.pending = Pending::Start;
        }
    }

    #[allow(dead_code)]
    pub fn camera(&self) -> &Camera {
        &self.camera
    }

    pub fn camera_mut(&mut self) -> &mut Camera {
        &mut self.camera
    }

    /// Seconds it took to send the drawing shown now to the GPU (`None` before it went).
    pub fn upload_seconds(&self) -> Option<f64> {
        self.gpu.as_ref().filter(|g| g.scene.is_some()).map(|g| g.upload)
    }

    /// The camera with what is pending done, for a view `size` points. A fit leaves the bottom
    /// of the view to the colour bars: the drawing goes in the part above them.
    fn settled(&self, size: [f32; 2]) -> Camera {
        let mut c = self.camera;
        let Some((lo, hi)) = self.bounds else { return c };
        let free = (size[1] - self.bars_height(size[0])).max(0.5 * size[1]);
        let fitted = match self.pending {
            Pending::View => {
                let preset = preset_direction(&self.view).is_some();
                // a wing section in a domain 200 chords across: start at the wing (Fit shows all)
                let (a, b) = self.focus.filter(|_| preset).unwrap_or((lo, hi));
                c.look(&self.view, a, b, size[0], free);
                c.enclose(lo, hi);
                preset
            }
            Pending::Fit => {
                c.fit(lo, hi, size[0], free);
                true
            }
            Pending::Start => {
                let (a, b) = self.focus.unwrap_or((lo, hi));
                c.fit(a, b, size[0], free);
                c.enclose(lo, hi);
                true
            }
            Pending::Part | Pending::PartView => {
                let (a, b) = self.part_box().unwrap_or((lo, hi));
                if self.pending == Pending::PartView {
                    c.look(&self.view, a, b, size[0], free);
                } else {
                    c.fit(a, b, size[0], free);
                }
                c.enclose(lo, hi);
                true
            }
            Pending::None => false,
        };
        if fitted && free < size[1] {
            // fitted to a view `free` high: shrink it to that part of the picture, and centre it
            // there
            c.zoom = (c.zoom * free / size[1]).clamp(ZOOM_RANGE.0, ZOOM_RANGE.1);
            c.pan = [0.0, -0.5 * (size[1] - free)];
        }
        c
    }

    /// How high the colour bars stacked at the bottom of the view are, points (as
    /// [`colour_bar`] draws them: numbers, bar, title and the gap between bars).
    fn bars_height(&self, width: f32) -> f32 {
        match self.drawing.as_ref().map_or(0, |d| d.scales.iter().filter(|s| !s.hidden).count()) {
            0 => 0.0,
            1 => 8.0 + BAR_SLOT,
            n => 8.0 + n.div_ceil(bar_layout(n, width - self.axes_margin()).0) as f32 * BAR_SLOT,
        }
    }

    /// Room the axes in the bottom-left corner take from the colour bars' row, points.
    fn axes_margin(&self) -> f32 {
        if self.show_axes {
            84.0
        } else {
            0.0
        }
    }

    /// The 3D view with its overlays.
    #[allow(dead_code)]
    pub fn ui(&mut self, ui: &mut egui::Ui, frame: &eframe::Frame) -> egui::Response {
        self.show(ui, frame.wgpu_render_state())
    }

    /// [`Render3d::ui`] for a caller that keeps the render state (eframe's
    /// `CreationContext::wgpu_render_state`); without one the view says it needs a GPU.
    pub fn show(&mut self, ui: &mut egui::Ui, rs: Option<&RenderState>) -> egui::Response {
        self.ctx = Some(ui.ctx().clone());
        let v = ui.visuals();
        self.colors = Colors { text: v.text_color(), weak: v.weak_text_color(), background: v.extreme_bg_color };
        if let Some(c) = self.drawing.as_ref().and_then(|d| d.background) {
            // the scene's own background, with text that reads on it
            let [r, g, b] = c.map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8);
            let light = 0.2126 * r as f32 + 0.7152 * g as f32 + 0.0722 * b as f32 > 128.0;
            let (text, weak) = if light { (Color32::from_gray(30), Color32::from_gray(110)) } else { (Color32::from_gray(235), Color32::from_gray(170)) };
            self.colors = Colors { text, weak, background: Color32::from_rgb(r, g, b) };
        }
        if self.show_toolbar {
            self.toolbar(ui, rs.is_some());
        }
        let help_h = if self.show_toolbar { 20.0 } else { 0.0 };
        let size = (ui.available_size() - vec2(0.0, help_h)).max(vec2(40.0, 40.0));
        let (rect, resp) = ui.allocate_exact_size(size, Sense::click_and_drag());
        let resized = self.size != [rect.width(), rect.height()];
        self.size = [rect.width(), rect.height()];
        let mut pan = Vec2::from(self.camera.pan);
        crate::mouse::input(ui, rect, &resp, &mut self.camera.yaw, &mut self.camera.pitch, Some(&mut self.camera.roll), &mut self.camera.zoom, &mut pan, ZOOM_RANGE);
        self.camera.pan = pan.into();
        let key_fit = resp.hovered() && !ui.ctx().egui_wants_keyboard_input() && ui.input(|i| crate::keys::pressed(i, crate::keys::Do::Fit));
        if resp.double_clicked() || key_fit {
            self.fit();
        }
        // R: back to the view you saved (Save view), else the fitted view
        if resp.hovered() && !ui.ctx().egui_wants_keyboard_input() && ui.input(|i| i.key_pressed(egui::Key::R) && !i.modifiers.command) {
            match self.saved_view {
                Some(c) => self.camera = c,
                None => self.fit(),
            }
        }
        self.update_camera(resized);
        let drawn = match rs {
            Some(rs) => self.paint(ui, rs, rect),
            None => false,
        };
        let painter = ui.painter_at(rect);
        if !drawn {
            painter.rect_filled(rect, 0.0, self.colors.background);
            let t = "The 3D view needs a graphics card that FluidCraft can use; none was found.";
            painter.text(rect.center(), Align2::CENTER_CENTER, t, FontId::proportional(14.0), self.colors.weak);
        }
        // Only the interactive geometry view has a compass. Exported pictures and
        // narrow panes retain the original axes clear of legends and annotations.
        let compass = self.show_axes && self.part_bounds.is_some() && drawn && rect.width() >= 300.0 && rect.height() >= 200.0;
        painter.extend(self.overlay_shapes(ui.ctx(), rect, &self.camera, &self.colors, self.show_axes && !compass));
        if compass {
            self.compass(ui, rect, resp.id);
        }
        if std::mem::take(&mut self.save) && self.dialog.is_none() {
            self.dialog = Some(PictureDialog::new(self.picture_spec));
        }
        if let (Some(_), Some(rs)) = (&self.dialog, rs) {
            let max = self.gpu.as_ref().map_or(rs.device.limits().max_texture_dimension_2d, |g| g.gpu.max_texture);
            self.picture_window(ui.ctx(), rs, pixel_size(rect, ui.ctx().pixels_per_point(), max), max);
        }
        if self.show_toolbar {
            ui.horizontal(|ui| {
                if let Some((s, t)) = self.status.as_ref().filter(|(_, t)| t.elapsed().as_secs() < 10) {
                    ui.add(egui::Label::new(s).truncate()).on_hover_text(s);
                    ui.ctx().request_repaint_after(std::time::Duration::from_secs(10).saturating_sub(t.elapsed()));
                } else {
                    let hint = crate::mouse::hint();
                    ui.add(egui::Label::new(egui::RichText::new(hint).small().weak()).truncate()).on_hover_text(hint);
                }
            });
        }
        resp
    }

    /// The Save picture dialog: the picture's size (the screen's, 1920 x 1080, 3840 x 2160 or your
    /// own), its text scale and background, and Save… and Copy picture. `screen` is the view's size
    /// on the screen in pixels and `max` the largest side the graphics card draws.
    fn picture_window(&mut self, ctx: &egui::Context, rs: &RenderState, screen: [u32; 2], max: u32) {
        let Some(mut d) = self.dialog.take() else { return };
        let mut open = true;
        let mut act = None;
        crate::modal::window(ctx, "Save picture").open(&mut open).collapsible(false).resizable(false).default_width(360.0).show(ctx, |ui| {
            let tip = |t: &str| fluidcraft_api::glossary::lookup(t).map(fluidcraft_api::glossary::tooltip).unwrap_or_default();
            egui::Grid::new("save_picture").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                crate::app::field(ui, "Picture size");
                ui.vertical(|ui| {
                    for (i, label) in SizeChoice::LABELS.iter().enumerate() {
                        let c = SizeChoice::ALL[i];
                        let text = if c == SizeChoice::Screen { format!("{label} ({} x {})", screen[0], screen[1]) } else { label.to_string() };
                        ui.radio_value(&mut d.size, c, text);
                    }
                    if d.size == SizeChoice::Custom {
                        ui.horizontal(|ui| {
                            ui.add(egui::DragValue::new(&mut d.custom[0]).range(16..=max).prefix("width ").suffix(" px"));
                            ui.add(egui::DragValue::new(&mut d.custom[1]).range(16..=max).prefix("height ").suffix(" px"));
                        });
                    }
                });
                ui.end_row();
                crate::app::field(ui, "Text scale");
                ui.horizontal(|ui| {
                    let mut auto = d.spec.text_scale.is_none();
                    if ui.checkbox(&mut auto, "automatic").on_hover_text("grows with the picture's width over the view's width, so a 4K picture looks like the screen").changed() {
                        d.spec.text_scale = if auto { None } else { Some(1.0) };
                    }
                    if let Some(k) = &mut d.spec.text_scale {
                        ui.add(egui::DragValue::new(k).speed(0.02).range(0.25..=8.0).max_decimals(2).prefix("x "));
                    }
                });
                ui.end_row();
                crate::app::field(ui, "Transparent background");
                ui.checkbox(&mut d.spec.transparent, "").on_hover_text(tip("Transparent background"));
                ui.end_row();
            });
            let [w, h] = d.size.px(screen, d.custom, max);
            let k = SizeChoice::scale(d.spec.text_scale, w, screen[0]);
            ui.weak(format!("{w} x {h} pixels, text {k:.2} times the screen's"));
            ui.horizontal(|ui| {
                if ui.button("Save…").on_hover_text(tip("Save picture")).clicked() {
                    act = Some(true);
                }
                if ui.button("Copy picture").on_hover_text(tip("Copy picture")).clicked() {
                    act = Some(false);
                }
            });
        });
        if let Some(save) = act {
            let [w, h] = d.size.px(screen, d.custom, max);
            let spec = PictureSpec { width: w, height: h, ..d.spec };
            self.picture_done = Some(spec);
            let scale = spec.text_scale_for(screen[0] as f32);
            let status = if save { self.save_picture(rs, spec, scale) } else { self.copy_picture(rs, ctx, spec, scale) };
            self.status = Some((status, std::time::Instant::now()));
        }
        if open && act.is_none() {
            self.dialog = Some(d);
        }
    }

    /// Ask where to save the picture as a PNG file and save it there; what it says.
    fn save_picture(&mut self, rs: &RenderState, spec: PictureSpec, scale: f32) -> String {
        let Some(path) = rfd::FileDialog::new().add_filter("PNG picture", &["png"]).set_file_name("scene.png").save_file() else { return "no picture saved".into() };
        let r = match self.picture_opts(rs, spec.width, spec.height, scale, spec.transparent) {
            Some(img) => write_png(&path, &img, spec.transparent),
            None => Err("the graphics card gave no picture".into()),
        };
        match r {
            Ok(()) => format!("saved {}", path.display()),
            Err(e) => format!("could not save {}: {e}", path.display()),
        }
    }

    /// Put the picture on the clipboard; what it says.
    fn copy_picture(&mut self, rs: &RenderState, ctx: &egui::Context, spec: PictureSpec, scale: f32) -> String {
        match self.picture_opts(rs, spec.width, spec.height, scale, spec.transparent) {
            Some(img) => {
                ctx.copy_image(img);
                format!("copied a picture of {} x {} pixels to the clipboard", spec.width, spec.height)
            }
            None => "the graphics card gave no picture".into(),
        }
    }

    fn update_camera(&mut self, resized: bool) {
        if let Some((mut previous, target)) = self.fitted {
            // A projection change needs a new eye distance, even at the same window size.
            let projection_changed = previous.perspective != self.camera.perspective;
            previous.perspective = self.camera.perspective;
            if previous != self.camera {
                self.fitted = None;
            } else if (resized || projection_changed) && self.pending == Pending::None {
                self.pending = target;
            }
        }
        if self.bounds.is_some() && self.pending != Pending::None {
            self.camera = self.settled(self.size);
            self.fitted = match self.pending {
                Pending::Part | Pending::PartView => Some((self.camera, Pending::Part)),
                Pending::View if preset_direction(&self.view).is_none() => None,
                Pending::View if self.focus.is_some() => Some((self.camera, Pending::View)),
                Pending::Start => Some((self.camera, Pending::Start)),
                Pending::View | Pending::Fit => Some((self.camera, Pending::Fit)),
                Pending::None => None,
            };
            self.pending = Pending::None;
        }
    }

    /// Project the six view directions using the same basis as the drawing.
    /// The circles name eye positions, whereas the menu names lines of sight.
    fn compass(&mut self, ui: &mut egui::Ui, rect: Rect, id: egui::Id) {
        let p = ui.painter_at(rect);
        let origin = rect.right_top() + vec2(-62.0, 64.0);
        let back = self.camera.basis()[2];
        let offsets = compass_offsets(&self.camera);
        let colours = [Color32::from_rgb(194, 55, 58), Color32::from_rgb(23, 133, 72), Color32::from_rgb(30, 103, 205)];
        let mut ends = [
            (0, 1.0, "X", View::Back),
            (0, -1.0, "−X", View::Front),
            (1, 1.0, "Y", View::Left),
            (1, -1.0, "−Y", View::Right),
            (2, 1.0, "Z", View::Top),
            (2, -1.0, "−Z", View::Bottom),
        ];
        ends.sort_by(|a, b| (a.1 * back[a.0]).total_cmp(&(b.1 * back[b.0])));
        let at = |i: usize, sign: f32| origin + offsets[i] * sign;
        for (i, colour) in colours.iter().enumerate() {
            p.line_segment([at(i, -1.0), at(i, 1.0)], Stroke::new(1.5, *colour));
        }
        for (i, sign, name, view) in ends {
            let centre = at(i, sign);
            let area = Rect::from_center_size(centre, Vec2::splat(23.0));
            let button = ui.interact(area, id.with(name), Sense::click());
            let tip = format!("View from {name}");
            button.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, &tip));
            let hot = button.hovered() || button.has_focus();
            let (bg, fg) = if hot { (colours[i], Color32::WHITE) } else { (Color32::WHITE, colours[i]) };
            p.circle(centre, 11.5, bg, Stroke::new(1.0, colours[i]));
            p.text(centre, Align2::CENTER_CENTER, name, FontId::proportional(11.0), fg);
            if button.on_hover_text(tip).clicked() {
                // The geometry for this frame has already been painted. Apply the
                // new direction next frame so picking and overlays see the same pose.
                self.set_view(&view);
                if matches!(self.fitted, Some((_, Pending::Part))) {
                    self.pending = Pending::PartView;
                }
                ui.ctx().request_repaint();
            }
        }
    }

    fn toolbar(&mut self, ui: &mut egui::Ui, gpu: bool) {
        // Wrap controls in a narrow pane but never start a row just for the counts.
        let show_counts = ui.available_width() >= 700.0;
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 5.0;
            if ui.button("Fit").on_hover_text(help("Fit")).clicked() {
                self.fit();
            }
            if self.part_box().is_some() && ui.button("Fit part").on_hover_text("Frame the part without changing the tunnel. F fits the entire view.").clicked() {
                self.pending = Pending::Part;
            }
            if ui.button("Iso").on_hover_text(PRESETS[0].2).clicked() {
                self.set_view(&View::Iso);
            }
            ui.menu_button("View direction", |ui| {
                for (v, name, hint) in PRESETS {
                    if ui.button(name).on_hover_text(hint).clicked() {
                        self.set_view(&v);
                    }
                }
            })
            .response
            .on_hover_text(help("View direction"));
            if ui.button("Save view").on_hover_text("Keep this view; R in the view comes back to it").clicked() {
                self.saved_view = Some(self.camera);
            }
            ui.checkbox(&mut self.camera.perspective, "Perspective").on_hover_text(help("Perspective"));
            if ui.add_enabled(gpu && self.drawing.is_some(), egui::Button::new("Save picture…")).on_hover_text(help("Save picture")).clicked() {
                self.save = true;
            }
            let n = self.gpu.as_ref().and_then(|g| g.scene.as_ref()).map(|s| (s.1.triangles, s.1.segments));
            if let Some((t, l)) = n.filter(|&(t, l)| t + l > 0) {
                let mut s = format!("{} triangles", count(t));
                if l > 0 {
                    s += &format!(", {} line segments", count(l));
                }
                if show_counts && ui.available_width() >= 95.0 {
                    ui.add(egui::Label::new(egui::RichText::new(&s).small().weak()).truncate()).on_hover_text(s);
                }
            }
        });
    }

    /// Draw the scene through the paint callback; false when the GPU cannot draw it.
    fn paint(&mut self, ui: &egui::Ui, rs: &RenderState, rect: Rect) -> bool {
        let ppp = ui.ctx().pixels_per_point();
        let vg = ViewGpu::get(&mut self.gpu, rs);
        let px = pixel_size(rect, ppp, vg.gpu.max_texture);
        let scene = vg.sync(&rs.device, &rs.queue, self.drawing.as_ref()).map(|s| {
            let shows = s.apply(&rs.queue, &self.overrides);
            (s, shows)
        });
        let targets = vg.targets(&rs.device, px);
        let corner = [(ppp * rect.min.x).round(), (ppp * rect.min.y).round(), 0.0, 0.0];
        rs.queue.write_buffer(&targets.blit_origin, 0, bytemuck::bytes_of(&corner));
        let (origin, light) = scene.as_ref().map_or(([0.0; 3], STANDARD_LIGHT), |s| (s.0.origin, s.0.light));
        rs.queue.write_buffer(&vg.uniforms, 0, bytemuck::bytes_of(&view_uniform(&self.camera, origin, light, [rect.width(), rect.height()], px, ppp)));
        // the overlay over the drawing, seen by the same camera
        let over = vg.sync_overlay(&rs.device, &rs.queue, self.overlay.as_ref().filter(|_| scene.is_some()), origin).map(|s| {
            let shows = s.apply(&rs.queue, &[]);
            (s, shows)
        });
        // a scene with a background of its own has that; else the theme's ground shows behind
        let clear = if self.drawing.as_ref().is_some_and(|d| d.background.is_some()) {
            self.colors.background
        } else {
            crate::theme::paint_ground(ui.painter(), rect, ui.visuals());
            Color32::TRANSPARENT
        };
        let cb = Paint { gpu: vg.gpu.clone(), scenes: scene.into_iter().chain(over).collect(), view_bind: vg.view_bind.clone(), targets, clear };
        ui.painter().add(egui_wgpu::Callback::new_paint_callback(rect, cb));
        true
    }

    /// The view as a picture of `width` × `height` pixels, colour bars, axes and notes included,
    /// framed as on the screen (for "Save picture…"). `None` without a GPU.
    #[allow(dead_code)]
    pub fn picture(&mut self, frame: &eframe::Frame, width: u32, height: u32) -> Option<ColorImage> {
        self.picture_with(frame.wgpu_render_state()?, width, height)
    }

    /// [`Render3d::picture`] with a kept render state.
    pub fn picture_with(&mut self, rs: &RenderState, width: u32, height: u32) -> Option<ColorImage> {
        self.picture_opts(rs, width, height, 1.0, false)
    }

    /// [`Render3d::picture_with`] with the text, lines and colour bars `text_scale` times the
    /// screen's size (a 4K picture at 2 looks like one of 1920 x 1080), and with `transparent` a
    /// background with no colour (the picture's opacity is 0 where nothing is drawn).
    pub fn picture_opts(&mut self, rs: &RenderState, width: u32, height: u32, text_scale: f32, transparent: bool) -> Option<ColorImage> {
        let ctx = self.ctx.clone();
        let scale = if text_scale.is_finite() && text_scale > 0.0 { text_scale } else { 1.0 };
        let ppp = ctx.as_ref().map_or(1.0, |c| c.pixels_per_point()) * scale;
        let max = self.gpu.as_ref().map_or(rs.device.limits().max_texture_dimension_2d, |g| g.gpu.max_texture);
        let px = [width.clamp(1, max), height.clamp(1, max)];
        let size_pt = [px[0] as f32 / ppp, px[1] as f32 / ppp];
        let mut cam = self.settled(if self.size[0] > 1.0 && self.size[1] > 1.0 { self.size } else { size_pt });
        if self.size[0] > 1.0 && self.size[1] > 1.0 {
            // the same framing as on the screen: the screen offset grows with the picture
            let k = size_pt[0].min(size_pt[1]) / self.size[0].min(self.size[1]);
            cam.pan = [cam.pan[0] * k, cam.pan[1] * k];
        }
        let colors = if transparent { Colors { background: Color32::TRANSPARENT, ..self.colors } } else { self.colors };
        let shapes = ctx.as_ref().map(|c| self.overlay_shapes(c, Rect::from_min_size(Pos2::ZERO, size_pt.into()), &cam, &colors, self.show_axes));
        let clear = colors.background;
        let vg = ViewGpu::get(&mut self.gpu, rs);
        let scene = vg.sync(&rs.device, &rs.queue, self.drawing.as_ref()).map(|s| {
            let shows = s.apply(&rs.queue, &self.overrides);
            (s, shows)
        });
        let overlay = match (&ctx, shapes) {
            (Some(c), Some(shapes)) => Some(Overlay { ctx: c, shapes, renderer: &mut vg.overlay }),
            _ => None,
        };
        let scenes: Vec<(&GpuScene, &[Show])> = scene.iter().map(|(s, v)| (&**s, &v[..])).collect();
        render_picture(&vg.gpu, &rs.device, &rs.queue, &scenes, &cam, px, ppp, clear, overlay)
    }

    /// Colour bars (bottom middle, the first scale lowest), the axes (bottom left) and the notes
    /// (top left), for a view filling `rect`.
    fn overlay_shapes(&self, ctx: &egui::Context, rect: Rect, cam: &Camera, col: &Colors, show_axes: bool) -> Vec<Shape> {
        let mut out = vec![];
        if let Some(d) = &self.drawing {
            for (k, n) in d.notes.iter().enumerate() {
                let at = pos2(rect.left() + 8.0, rect.top() + 6.0 + 16.0 * k as f32);
                out.push(ctx.fonts_mut(|f| Shape::text(f, at, Align2::LEFT_TOP, n, FontId::proportional(12.0), col.text)));
            }
            // side by side when the view is wide enough, in rows up from the bottom, clear of
            // the axes in the corner (one bar sits in the middle, clear of them)
            let all_shown: Vec<&Scale> = d.scales.iter().filter(|s| !s.hidden).collect();
            // a bar with its own place or a vertical bar sits where it says; the others share the row
            for s in all_shown.iter().filter(|s| s.anchor.is_some() || s.orientation == Some(BarOrientation::Vertical)) {
                placed_bar(ctx, &mut out, s, rect, col);
            }
            let shown: Vec<&Scale> = all_shown.into_iter().filter(|s| s.anchor.is_none() && s.orientation != Some(BarOrientation::Vertical)).collect();
            let n = shown.len();
            let area = if n > 1 { Rect::from_min_max(pos2(rect.left() + self.axes_margin(), rect.top()), rect.max) } else { rect };
            let (cols, w) = bar_layout(n, area.width());
            let mut taken: Vec<Rect> = vec![];
            for (i, s) in shown.into_iter().enumerate() {
                let (row, c) = (i / cols, i % cols);
                let in_row = cols.min(n - row * cols) as f32;
                let left = area.center().x - 0.5 * (in_row * w + (in_row - 1.0) * BAR_GAP);
                let centre = left + c as f32 * (w + BAR_GAP) + 0.5 * w;
                taken.push(colour_bar(ctx, &mut out, s, centre, w, rect.bottom() - 8.0 - row as f32 * BAR_SLOT, col));
            }
            // each line of text where it says; one that would lie over the bars goes above them,
            // and the next one above that when it is in its way
            let mut texts: Vec<_> = d.annotations.iter().collect();
            texts.sort_by(|a, b| a.y.total_cmp(&b.y));
            for a in texts.into_iter().rev() {
                let at = pos2(rect.left() + a.x.clamp(0.0, 1.0) * rect.width(), rect.top() + a.y.clamp(0.0, 1.0) * rect.height());
                let words = fluidcraft_post::live::expand(&a.text, d.live.as_ref());
                let round = vec2(6.0, 2.0);
                let g = note(ctx, words, a.size.clamp(6.0, 96.0), rect.width() - 2.0 * round.x, col.text);
                let said = Align2::CENTER_CENTER.anchor_size(at, g.size() + 2.0 * round);
                let mut place = said;
                while let Some(t) = taken.iter().find(|t| t.intersects(place)) {
                    place = place.translate(vec2(0.0, t.top() - 2.0 - place.bottom()));
                }
                // (in a view too small for both it stays where it says)
                if place != said && place.top() >= rect.top() {
                    taken.push(place);
                } else {
                    place = said;
                }
                panel_behind(&mut out, place, col);
                out.push(Shape::galley(place.min + round - g.rect.min.to_vec2(), g, col.text));
            }
        }
        if show_axes {
            axes(ctx, &mut out, rect, cam);
        }
        out
    }
}

/// A line of text of a scene in a view with `room` points for it: as it is, up to a third smaller
/// where that makes it fit, else broken into lines of about the same length, as in a picture.
fn note(ctx: &egui::Context, words: String, size: f32, room: f32, color: Color32) -> Arc<egui::Galley> {
    let set = |size: f32, width: f32| {
        let mut job = egui::text::LayoutJob::simple(words.clone(), FontId::proportional(size), color, width);
        job.halign = egui::Align::Center;
        ctx.fonts_mut(|f| f.layout_job(job))
    };
    let whole = set(size, f32::INFINITY);
    let over = whole.size().x / room.max(1.0);
    if over <= 1.0 {
        return whole;
    }
    // (in steps of half a point: a view that is made narrower goes through few sizes of letters)
    let smaller = (2.0 * size / over).floor() / 2.0;
    if 3.0 * smaller >= 2.0 * size {
        return set(smaller, f32::INFINITY);
    }
    let lines = set(size, room);
    let even = set(size, 1.1 * whole.size().x / lines.rows.len() as f32);
    if even.rows.len() == lines.rows.len() {
        even
    } else {
        lines
    }
}

/// Write a picture as an 8-bit PNG file: RGB, or RGBA (with its transparency) when `alpha`.
fn write_png(path: &std::path::Path, img: &ColorImage, alpha: bool) -> Result<(), String> {
    let file = std::fs::File::create(path).map_err(|e| e.to_string())?;
    let mut enc = png::Encoder::new(std::io::BufWriter::new(file), img.size[0] as u32, img.size[1] as u32);
    enc.set_color(if alpha { png::ColorType::Rgba } else { png::ColorType::Rgb });
    enc.set_depth(png::BitDepth::Eight);
    let mut w = enc.write_header().map_err(|e| e.to_string())?;
    let data: Vec<u8> = if alpha { img.pixels.iter().flat_map(|c| c.to_srgba_unmultiplied()).collect() } else { img.pixels.iter().flat_map(|c| [c.r(), c.g(), c.b()]).collect() };
    w.write_image_data(&data).map_err(|e| e.to_string())?;
    w.finish().map_err(|e| e.to_string())
}

/// "1.2 M", "35 k", "512".
fn count(n: usize) -> String {
    if n >= 1_000_000 {
        format!("{:.1} M", n as f64 / 1e6)
    } else if n >= 10_000 {
        format!("{} k", n / 1000)
    } else {
        n.to_string()
    }
}

/// Height of one row of colour bars with their numbers, titles and the gap to the next, points.
const BAR_SLOT: f32 = 60.0;
/// Space between colour bars side by side, and the narrowest a bar gets to sit beside another.
const BAR_GAP: f32 = 24.0;
const BAR_MIN: f32 = 180.0;

/// How `n` colour bars sit at the bottom of a view `width` points wide: how many side by side,
/// and how wide each is. One bar is half the view wide (140 to 380 points); more share a row
/// while each keeps at least [`BAR_MIN`], else they go in rows.
fn bar_layout(n: usize, width: f32) -> (usize, f32) {
    let single = (width * 0.5).clamp(140.0, 380.0).min(width - 20.0).max(20.0);
    if n <= 1 {
        return (1, single);
    }
    let fit = (((width - 20.0 + BAR_GAP) / (BAR_MIN + BAR_GAP)).floor() as usize).max(1);
    let cols = n.min(fit);
    let w = single.min((width - 20.0 - (cols - 1) as f32 * BAR_GAP) / cols as f32).max(20.0);
    (cols, w)
}

/// A panel in the background colour, so that what is written on it reads over the scene. None in a
/// picture without a background.
fn panel_behind(out: &mut Vec<Shape>, place: Rect, col: &Colors) {
    let [r, g, b, _] = col.background.to_srgba_unmultiplied();
    if col.background.a() > 0 {
        out.push(Shape::rect_filled(place, 4.0, Color32::from_rgba_unmultiplied(r, g, b, 200)));
    }
}

/// A horizontal colour bar for `s`, `w` points wide about `centre` with its bottom at `bottom`:
/// the gradient from the scale's lookup row (its bands when it has levels), round numbers below
/// and "title (unit)" above. The place it takes, with all of that.
fn colour_bar(ctx: &egui::Context, out: &mut Vec<Shape>, s: &Scale, centre: f32, w: f32, bottom: f32, col: &Colors) -> Rect {
    let x0 = centre - 0.5 * w;
    let bar = Rect::from_min_max(pos2(x0, bottom - 17.0 - 12.0), pos2(x0 + w, bottom - 17.0));
    let lut = colormap::lut(&s.map, LUT_SIZE);
    // colour at a fraction along the bar, as the shader colours that scale position
    let at = |f: f32| {
        let p = colormap::banded(if s.reversed { 1.0 - f } else { f }, s.levels).clamp(0.0, 1.0);
        let c = lut[(p * (LUT_SIZE - 1) as f32).round() as usize];
        Color32::from_rgb(c[0], c[1], c[2])
    };
    let mut mesh = egui::Mesh::default();
    let mut quad = |f0: f32, f1: f32, c0: Color32, c1: Color32| {
        let (xa, xb) = (bar.left() + f0 * w, bar.left() + f1 * w);
        let i = mesh.vertices.len() as u32;
        mesh.colored_vertex(pos2(xa, bar.top()), c0);
        mesh.colored_vertex(pos2(xb, bar.top()), c1);
        mesh.colored_vertex(pos2(xb, bar.bottom()), c1);
        mesh.colored_vertex(pos2(xa, bar.bottom()), c0);
        mesh.add_triangle(i, i + 1, i + 2);
        mesh.add_triangle(i, i + 2, i + 3);
    };
    if s.levels > 0 {
        let n = s.levels as f32;
        for k in 0..s.levels {
            let (f0, f1) = (k as f32 / n, (k + 1) as f32 / n);
            let c = at(0.5 * (f0 + f1));
            quad(f0, f1, c, c);
        }
    } else {
        const STEPS: usize = 64;
        for k in 0..STEPS {
            let (f0, f1) = (k as f32 / STEPS as f32, (k + 1) as f32 / STEPS as f32);
            quad(f0, f1, at(f0), at(f1));
        }
    }
    let log = s.log && s.min > 0.0 && s.max > 0.0;
    let frac = |v: f64| {
        if log {
            (v.ln() - s.min.ln()) / (s.max.ln() - s.min.ln())
        } else if s.max > s.min {
            (v - s.min) / (s.max - s.min)
        } else {
            0.5
        }
    };
    // round numbers below the bar (leaving out any that would overlap the one before)
    let target = if s.labels > 0 { (s.labels as usize).clamp(2, 30) } else { ((w / 70.0).round() as usize).clamp(2, 8) };
    let mut right = f32::NEG_INFINITY;
    let mut ticks = vec![];
    for (v, label) in s.numbers(target) {
        let f = frac(v);
        if !(-1e-6..=1.0 + 1e-6).contains(&f) {
            continue;
        }
        let x = bar.left() + f as f32 * w;
        let g = ctx.fonts_mut(|fo| fo.layout_no_wrap(label, FontId::proportional(11.0), col.text));
        let left = x - 0.5 * g.size().x;
        let shown = left >= right + 4.0;
        if shown {
            right = left + g.size().x;
        }
        ticks.push((x, shown.then_some((pos2(left, bar.bottom() + 4.0), g))));
    }
    // "title (unit)" above it
    let tg = ctx.fonts_mut(|fo| fo.layout_no_wrap(s.heading(), FontId::proportional(12.0), col.text));
    let top = bar.top() - 2.0 - tg.size().y;
    let title_at = pos2(centre - 0.5 * tg.size().x, top);
    let mut panel = Rect::from_min_max(pos2(bar.left(), top), pos2(bar.right(), bottom)).union(Rect::from_min_size(title_at, tg.size()));
    for (at, g) in ticks.iter().filter_map(|t| t.1.as_ref()) {
        panel = panel.union(Rect::from_min_size(*at, g.size()));
    }
    let panel = panel.expand2(vec2(8.0, 3.0));
    panel_behind(out, panel, col);
    out.push(Shape::mesh(mesh));
    out.push(Shape::rect_stroke(bar, 0.0, Stroke::new(1.0, col.weak), StrokeKind::Outside));
    for (x, label) in ticks {
        out.push(Shape::line_segment([pos2(x, bar.bottom()), pos2(x, bar.bottom() + 4.0)], Stroke::new(1.0, col.text)));
        if let Some((at, g)) = label {
            out.push(Shape::galley(at, g, col.text));
        }
    }
    out.push(Shape::galley(title_at, tg, col.text));
    panel
}

/// A colour bar with a place of its own: `anchor` (its middle, as fractions of `rect`, from the first
/// pixel) or the usual place for its direction (horizontal: along the picture's width at the end of
/// its height; vertical: along its height near the end of its width).
fn placed_bar(ctx: &egui::Context, out: &mut Vec<Shape>, s: &Scale, rect: Rect, col: &Colors) {
    let vertical = s.orientation == Some(BarOrientation::Vertical);
    let [fx, fy] = s.anchor.unwrap_or(if vertical { [0.9, 0.5] } else { [0.5, 0.92] });
    let at = pos2(rect.left() + fx.clamp(0.0, 1.0) * rect.width(), rect.top() + fy.clamp(0.0, 1.0) * rect.height());
    if vertical {
        let h = (rect.height() * 0.5).clamp(120.0, 360.0).min(rect.height() - 20.0).max(20.0);
        colour_bar_vertical(ctx, out, s, at, h, rect, col);
    } else {
        let w = (rect.width() * 0.5).clamp(140.0, 380.0).min(rect.width() - 20.0).max(20.0);
        // the bar's middle sits at the anchor (the gradient is 12 points high, 17 above the bottom)
        colour_bar(ctx, out, s, at.x, w, at.y + 23.0, col);
    }
}

/// A vertical colour bar for `s`, `h` points tall with its middle at `middle`: the gradient with
/// the smallest value at its bottom end, the numbers beside it, and "title (unit)" above, kept
/// inside `area`.
fn colour_bar_vertical(ctx: &egui::Context, out: &mut Vec<Shape>, s: &Scale, middle: Pos2, h: f32, area: Rect, col: &Colors) {
    const W: f32 = 14.0;
    let lut = colormap::lut(&s.map, LUT_SIZE);
    let at = |f: f32| {
        let p = colormap::banded(if s.reversed { 1.0 - f } else { f }, s.levels).clamp(0.0, 1.0);
        let c = lut[(p * (LUT_SIZE - 1) as f32).round() as usize];
        Color32::from_rgb(c[0], c[1], c[2])
    };
    let log = s.log && s.min > 0.0 && s.max > 0.0;
    let frac = |v: f64| {
        if log {
            (v.ln() - s.min.ln()) / (s.max.ln() - s.min.ln())
        } else if s.max > s.min {
            (v - s.min) / (s.max - s.min)
        } else {
            0.5
        }
    };
    let target = if s.labels > 0 { (s.labels as usize).clamp(2, 30) } else { ((h / 40.0).round() as usize).clamp(2, 10) };
    let labels: Vec<(f32, std::sync::Arc<egui::Galley>)> = s
        .numbers(target)
        .into_iter()
        .filter_map(|(v, label)| {
            let f = frac(v);
            (-1e-6..=1.0 + 1e-6).contains(&f).then(|| (f as f32, ctx.fonts_mut(|fo| fo.layout_no_wrap(label, FontId::proportional(11.0), col.text))))
        })
        .collect();
    let tg = ctx.fonts_mut(|fo| fo.layout_no_wrap(s.heading(), FontId::proportional(12.0), col.text));
    let wide = labels.iter().map(|l| l.1.size().x).fold(0.0, f32::max);
    let total_w = (W + 8.0 + wide).max(tg.size().x);
    // keep the whole bar, with its title and numbers, inside the picture
    let left = (middle.x - 0.5 * W).clamp(area.left() + 4.0, (area.right() - total_w - 4.0).max(area.left() + 4.0));
    let top = (middle.y - 0.5 * h).clamp(area.top() + 4.0 + tg.size().y + 2.0, (area.bottom() - h - 8.0).max(area.top() + 4.0 + tg.size().y + 2.0));
    let bar = Rect::from_min_max(pos2(left, top), pos2(left + W, top + h));
    let mut mesh = egui::Mesh::default();
    let mut quad = |f0: f32, f1: f32, c0: Color32, c1: Color32| {
        // f runs up the bar from its bottom end
        let (ya, yb) = (bar.bottom() - f0 * h, bar.bottom() - f1 * h);
        let i = mesh.vertices.len() as u32;
        mesh.colored_vertex(pos2(bar.left(), ya), c0);
        mesh.colored_vertex(pos2(bar.right(), ya), c0);
        mesh.colored_vertex(pos2(bar.right(), yb), c1);
        mesh.colored_vertex(pos2(bar.left(), yb), c1);
        mesh.add_triangle(i, i + 1, i + 2);
        mesh.add_triangle(i, i + 2, i + 3);
    };
    if s.levels > 0 {
        let n = s.levels as f32;
        for k in 0..s.levels {
            let (f0, f1) = (k as f32 / n, (k + 1) as f32 / n);
            let c = at(0.5 * (f0 + f1));
            quad(f0, f1, c, c);
        }
    } else {
        const STEPS: usize = 64;
        for k in 0..STEPS {
            let (f0, f1) = (k as f32 / STEPS as f32, (k + 1) as f32 / STEPS as f32);
            quad(f0, f1, at(f0), at(f1));
        }
    }
    let title_at = pos2(bar.left(), bar.top() - 2.0 - tg.size().y);
    if col.background.a() > 0 {
        let [r, g, b, _] = col.background.to_srgba_unmultiplied();
        let panel = Rect::from_min_max(title_at, pos2(bar.left() + total_w, bar.bottom())).expand2(vec2(6.0, 3.0));
        out.push(Shape::rect_filled(panel, 4.0, Color32::from_rgba_unmultiplied(r, g, b, 200)));
    }
    out.push(Shape::mesh(mesh));
    out.push(Shape::rect_stroke(bar, 0.0, Stroke::new(1.0, col.weak), StrokeKind::Outside));
    // the numbers beside it, leaving out any that would overlap the one before
    let mut above = f32::INFINITY;
    for (f, g) in labels {
        let y = bar.bottom() - f * h;
        out.push(Shape::line_segment([pos2(bar.right(), y), pos2(bar.right() + 4.0, y)], Stroke::new(1.0, col.text)));
        let top = y - 0.5 * g.size().y;
        if top + g.size().y <= above - 2.0 {
            out.push(Shape::galley(pos2(bar.right() + 8.0, top), g.clone(), col.text));
            above = top;
        }
    }
    out.push(Shape::galley(title_at, tg, col.text));
}

/// Keep opposite controls symmetric. Looking along an axis projects both ends
/// onto the origin. Looking diagonally can superimpose two different axes.
fn compass_offsets(camera: &Camera) -> [Vec2; 3] {
    let [right, up, _] = camera.basis();
    let mut tips: [Vec2; 3] = std::array::from_fn(|i| {
        let v = vec2(right[i], -up[i]);
        if v.length() < 1e-4 {
            vec2(13.0, 0.0)
        } else {
            v.normalized() * (41.0 * v.length()).max(13.0)
        }
    });
    // The three axes are orthogonal. At most one pair can coincide. Leave
    // two points of space between the 23-point circles in either direction.
    for i in 1..3 {
        for j in 0..i {
            for sign in [-1.0, 1.0] {
                let d = tips[i] - tips[j] * sign;
                let gap = d.length();
                if gap < 25.0 {
                    let dir = if gap < 1e-4 { tips[i].rot90().normalized() } else { d / gap };
                    let shift = dir * (0.5 * (25.0 - gap));
                    tips[i] += shift;
                    tips[j] -= shift * sign;
                }
            }
        }
    }
    tips
}

/// The x, y, z axes in the bottom-left corner, turned with the camera, the axis pointing away
/// drawn first.
fn axes(ctx: &egui::Context, out: &mut Vec<Shape>, rect: Rect, cam: &Camera) {
    let o = pos2(rect.left() + 44.0, rect.bottom() - 44.0);
    let [r, u, b] = cam.basis();
    let mut list = [(0usize, Color32::from_rgb(230, 80, 80), "X"), (1, Color32::from_rgb(60, 180, 80), "Y"), (2, Color32::from_rgb(80, 130, 250), "Z")];
    list.sort_by(|p, q| b[p.0].total_cmp(&b[q.0]));
    for (a, c, name) in list {
        let d = vec2(r[a], -u[a]);
        out.push(Shape::line_segment([o, o + d * 28.0], Stroke::new(2.0, c)));
        out.push(ctx.fonts_mut(|f| Shape::text(f, o + d * 38.0, Align2::CENTER_CENTER, name, FontId::proportional(12.0), c)));
    }
}

#[cfg(test)]
mod as_view_tests {
    use super::*;

    #[test]
    fn a_stored_view_looks_the_same() {
        let mut c = Camera::default();
        c.look(&View::Iso, [0.0; 3], [4.0, 2.0, 1.0], 800.0, 600.0);
        c.yaw += 0.3;
        c.pitch -= 0.2;
        c.zoom *= 1.7;
        let v = c.as_view();
        let mut d = Camera::default();
        d.look(&v, [0.0; 3], [4.0, 2.0, 1.0], 800.0, 600.0);
        // same direction and size at the point looked at; a zoomed camera's narrower lens is
        // stored as a nearer eye, so far corners move a little
        let t = c.target;
        let (a, b) = (c.project(t, 800.0, 600.0).unwrap(), d.project(t, 800.0, 600.0).unwrap());
        assert!((a[0] - b[0]).abs() < 0.5 && (a[1] - b[1]).abs() < 0.5);
        let span = |c: &Camera| {
            let (p, q) = (c.project([0.0; 3], 800.0, 600.0).unwrap(), c.project([4.0, 2.0, 1.0], 800.0, 600.0).unwrap());
            ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt()
        };
        assert!((span(&c) / span(&d) - 1.0).abs() < 0.1, "{} vs {}", span(&c), span(&d));
        assert_eq!(c.basis().map(|v| v.map(|x| (x * 1e4).round())), d.basis().map(|v| v.map(|x| (x * 1e4).round())));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::scene::Colormap;

    /// The Save picture dialog's sizes: the presets, the screen's and a custom one, kept within
    /// what the card can draw; the text grows with the picture unless a scale is set.
    #[test]
    fn picture_sizes_and_text_scale() {
        let screen = [800, 600];
        assert_eq!(SizeChoice::Screen.px(screen, [1, 1], 8192), [800, 600]);
        assert_eq!(SizeChoice::P1080.px(screen, [1, 1], 8192), [1920, 1080]);
        assert_eq!(SizeChoice::P2160.px(screen, [1, 1], 8192), [3840, 2160]);
        assert_eq!(SizeChoice::Custom.px(screen, [5000, 4], 4096), [4096, 16]);
        assert_eq!(SizeChoice::scale(None, 1600, 800), 2.0);
        assert_eq!(SizeChoice::scale(Some(1.5), 1600, 800), 1.5);
        // the dialog starts from what the scene saved last
        let kept = PictureSpec { width: 3840, height: 2160, text_scale: Some(2.0), transparent: true };
        let d = PictureDialog::new(Some(kept));
        assert_eq!((d.size, d.spec), (SizeChoice::P2160, kept));
        assert_eq!(PictureDialog::new(Some(PictureSpec { width: 1000, height: 500, ..kept })).size, SizeChoice::Custom);
        assert_eq!(PictureDialog::new(None).size, SizeChoice::Screen);
    }

    const SIZES: [[f32; 2]; 3] = [[800.0, 600.0], [300.0, 900.0], [1600.0, 400.0]];

    fn boxes() -> [(V3, V3); 3] {
        [([-0.5; 3], [0.5; 3]), ([90.0, -55.0, 2.0], [100.0, -54.0, 2.5]), ([0.0, 0.0, 0.0], [1e-3, 2e-3, 0.0])]
    }

    fn corners(lo: V3, hi: V3) -> Vec<V3> {
        (0..8).map(|i| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }]).collect()
    }

    #[test]
    fn colour_bars_share_a_row_when_the_view_is_wide() {
        assert_eq!(bar_layout(1, 400.0), (1, 200.0));
        assert_eq!(bar_layout(3, 400.0), (1, 200.0));
        let (cols, w) = bar_layout(3, 1020.0);
        assert_eq!(cols, 3);
        assert!((w - 317.333).abs() < 0.01, "{w}");
        assert_eq!(bar_layout(2, 600.0), (2, 278.0));
        let (cols, w) = bar_layout(5, 1020.0);
        assert!(cols == 5 && w >= BAR_MIN, "{cols} {w}");
        assert_eq!(bar_layout(6, 1020.0).0, 5);
    }

    #[test]
    fn all_six_directions_are_reachable_even_when_axes_line_up() {
        for yaw in 0..72 {
            for pitch in -18..=18 {
                let a = 5.0_f32.to_radians();
                let camera = Camera { yaw: yaw as f32 * a, pitch: pitch as f32 * a, ..Default::default() };
                let tips = compass_offsets(&camera);
                for (i, tip) in tips.iter().enumerate() {
                    assert!((12.0..=48.0).contains(&tip.length()));
                    for &other in &tips[..i] {
                        assert!((*tip - other).length() >= 24.9);
                        assert!((*tip + other).length() >= 24.9);
                    }
                }
            }
        }
    }

    #[test]
    fn fitting_the_part_keeps_tunnel_depth_and_fit_restores_the_scene() {
        let mut r = Render3d::new();
        let tunnel = ([-6.0; 3], [10.0; 3]);
        let part = ([-1., -0.2, -0.1], [1., 0.2, 0.1]);
        r.bounds = Some(tunnel);
        r.part_bounds = Some(part);
        for perspective in [true, false] {
            r.camera.perspective = perspective;
            r.pending = Pending::Part;
            let fitted = r.settled([800., 480.]);
            assert_eq!(fitted.target, [0.; 3]);
            assert_eq!(fitted.scene_centre, [2.; 3]);
            for p in corners(part.0, part.1) {
                let [x, y] = fitted.project(p, 800., 480.).unwrap();
                assert!((0.0..=800.).contains(&x) && (0.0..=480.).contains(&y));
            }
            r.camera = fitted;
            r.pending = Pending::None;
            r.fit();
            let full = r.settled([800., 480.]);
            assert_eq!(full.scene_radius, fitted.scene_radius);
            assert_eq!(full.target, [2.; 3]);
            assert!(full.scale(480.) < fitted.scale(480.));
        }
    }

    /// A wing section in a domain 200 chords across: its scenes start at the wing, Fit shows
    /// everything, and Fit part comes back.
    #[test]
    fn a_view_starts_at_a_body_that_is_tiny_in_the_drawing() {
        let (all, wing) = (([-100., -100., 0.], [100., 100., 0.01]), ([-1., -1., 0.], [2., 1., 0.01]));
        let mut r = Render3d::new();
        r.size = [900., 500.];
        r.set_drawing(Arc::new(Drawing { bounds: Some(all), focus: Some(wing), ..Default::default() }));
        r.set_view(&View::Top);
        r.update_camera(false);
        let start = r.camera;
        assert_eq!(start.target, [0.5, 0., 0.005]);
        assert!(start.scene_radius > 140., "the whole domain is in the depth range");
        let across = start.project([2., 0., 0.], 900., 500.).unwrap()[0] - start.project([-1., 0., 0.], 900., 500.).unwrap()[0];
        assert!(across > 300., "the box round the wing fills the view: {across}");
        // a narrower window frames the same, and so does a drawing of newer fields
        r.size = [400., 500.];
        r.update_camera(true);
        assert_eq!(r.camera.target, start.target);
        r.set_drawing(Arc::new(Drawing { bounds: Some(all), focus: Some(wing), ..Default::default() }));
        r.update_camera(false);
        assert_eq!(r.camera.target, start.target);
        r.fit();
        r.update_camera(false);
        assert_eq!(r.camera.target, [0., 0., 0.005]);
        // and a part that takes the place of another starts there too
        r.start();
        r.update_camera(false);
        assert_eq!((r.camera.target, r.fitted), (start.target, Some((r.camera, Pending::Start))));
        r.pending = Pending::Part;
        r.update_camera(false);
        assert_eq!(r.camera.target, start.target);
        // a view of your own is taken as it is, as in a drawing without such a body
        let mine = View::Custom { eye: [0., 0., 300.], target: [0., 0., 0.], up: [0., 1., 0.] };
        let mut plain = Render3d::new();
        plain.size = r.size;
        plain.set_drawing(Arc::new(Drawing { bounds: Some(all), ..Default::default() }));
        for x in [&mut r, &mut plain] {
            x.set_view(&mine);
            x.update_camera(false);
        }
        assert_eq!((r.camera, r.camera.target), (plain.camera, [0.; 3]));
    }

    #[test]
    fn changing_the_preview_keeps_the_part_framed_and_updates_depth() {
        let mut r = Render3d::new();
        let drawing = |extent: f32| Drawing { bounds: Some(([-extent; 3], [extent; 3])), ..Default::default() };
        r.set_drawing(Arc::new(drawing(3.0)));
        r.part_bounds = Some(([-1.; 3], [1.; 3]));
        r.size = [900., 640.];
        r.pending = Pending::Part;
        r.update_camera(false);
        let original = r.camera;
        r.set_drawing(Arc::new(drawing(9.0)));
        assert_eq!(r.fitted, Some((r.camera, Pending::Part)));
        assert!(r.camera.scene_radius > original.scene_radius);
        assert_eq!(r.camera.target, original.target);
        assert_eq!(r.camera.zoom, original.zoom);
    }

    #[test]
    fn a_narrower_pane_refits_the_part_until_the_camera_is_moved() {
        let mut r = Render3d::new();
        r.bounds = Some(([-8.; 3], [8.; 3]));
        r.part_bounds = Some(([-2.; 3], [2.; 3]));
        r.pending = Pending::Part;
        r.size = [1200., 600.];
        r.update_camera(false);
        r.set_view(&View::Top);
        r.pending = Pending::PartView;
        r.update_camera(false);
        assert!((r.camera.basis()[2][2] - 1.0).abs() < 1e-5);
        assert_eq!(r.fitted, Some((r.camera, Pending::Part)));
        let wide = r.camera;
        r.size = [320., 600.];
        r.update_camera(true);
        assert!(r.camera.scale(600.) < wide.scale(600.));
        r.camera.pan = [30., -15.];
        let moved = r.camera;
        r.size = [1200., 600.];
        r.update_camera(true);
        assert_eq!(r.camera, moved);
        assert!(r.fitted.is_none());
    }

    #[test]
    fn resizing_after_a_preset_or_fit_keeps_the_whole_tunnel_visible() {
        let mut r = Render3d::new();
        let bounds = ([-5., -1., -1.], [5., 1., 1.]);
        r.bounds = Some(bounds);
        for perspective in [false, true] {
            r.camera.perspective = perspective;
            for preset in [true, false] {
                r.size = [1080., 600.];
                if preset {
                    r.set_view(&View::Top);
                } else {
                    r.fit();
                }
                r.update_camera(true);
                r.size = [760., 600.];
                r.update_camera(true);
                for p in corners(bounds.0, bounds.1) {
                    let [x, y] = r.camera.project(p, 760., 600.).unwrap();
                    assert!((0.0..=760.).contains(&x) && (0.0..=600.).contains(&y));
                }
                r.camera.pan = [18., 5.];
                let manual = r.camera;
                r.size = [500., 600.];
                r.update_camera(true);
                assert_eq!(r.camera, manual);
            }
        }
        let custom = r.camera.as_view();
        r.set_view(&custom);
        r.update_camera(false);
        let saved = r.camera;
        r.size = [1000., 480.];
        r.update_camera(true);
        assert_eq!(r.camera, saved);
    }

    #[test]
    fn switching_to_perspective_keeps_the_eye_outside_a_long_part() {
        let mut r = Render3d::new();
        let part = ([-1., -0.1, -0.1], [1., 0.1, 0.1]);
        r.bounds = Some(([-6.; 3], [6.; 3]));
        r.part_bounds = Some(part);
        r.size = [900., 600.];
        r.camera.perspective = false;
        r.view = View::Front;
        r.pending = Pending::PartView;
        r.update_camera(false);
        let parallel = r.camera;
        r.camera.perspective = true;
        r.update_camera(false);
        assert!(r.camera.dist > 1.);
        for p in corners(part.0, part.1) {
            let [x, y] = r.camera.project(p, 900., 600.).unwrap();
            assert!((0.0..=900.).contains(&x) && (0.0..=600.).contains(&y));
        }
        r.camera.perspective = false;
        r.update_camera(false);
        assert_eq!(r.camera, parallel);
    }

    #[test]
    fn replacing_the_part_forgets_the_old_view_but_preview_updates_do_not() {
        let mut r = Render3d::new();
        let drawing = |offset: f32| Arc::new(Drawing { bounds: Some(([offset; 3], [offset + 2.; 3])), ..Default::default() });
        r.size = [900., 600.];
        r.set_drawing(drawing(0.));
        r.update_camera(false);
        r.saved_view = Some(r.camera);
        r.set_drawing(drawing(1.));
        assert!(r.saved_view.is_some());
        r.set_drawing(drawing(100.));
        r.replace_part();
        r.update_camera(false);
        assert!(r.saved_view.is_none());
        assert_eq!(r.camera.target, [101.; 3]);
    }

    #[test]
    fn fit_keeps_the_bounds_in_view_for_every_preset() {
        for (v, name, _) in PRESETS {
            for perspective in [true, false] {
                for [w, h] in SIZES {
                    for (lo, hi) in boxes() {
                        let mut c = Camera { perspective, ..Camera::default() };
                        c.look(&v, lo, hi, w, h);
                        let mut fill = 0.0f32;
                        for p in corners(lo, hi) {
                            let s = c.project(p, w, h).unwrap_or_else(|| panic!("{name}: corner behind the eye"));
                            assert!(s[0] >= -0.01 && s[0] <= w + 0.01 && s[1] >= -0.01 && s[1] <= h + 0.01, "{name} {perspective} {w}x{h}: {p:?} at {s:?}");
                            fill = fill.max(((s[0] - 0.5 * w) / (0.5 * w)).abs()).max(((s[1] - 0.5 * h) / (0.5 * h)).abs());
                        }
                        // tight: the drawing fills the view up to the margin
                        assert!((fill - FIT_MARGIN).abs() < 1e-3, "{name} {perspective} {w}x{h}: fills {fill}");
                        // through a 30° lens: the height seen at the target is 2 · dist · tan 15°
                        let seen = h / c.scale(h);
                        assert!((seen - 2.0 * c.dist * HALF_FOV.tan()).abs() < 1e-4 * seen, "{name} {perspective} {w}x{h}: sees {seen} m high from {}", c.dist);
                    }
                }
            }
        }
    }

    #[test]
    fn a_fitted_cube_is_seen_from_where_the_post_camera_puts_its_eye() {
        // the eye distance fluidcraft-post's Camera::frame gives a unit cube seen from the front in
        // a 4:3 picture: the nearest face (z = 0.5) holds the binding corners, |y| = 0.5 across
        // the 30° lens with a 0.9 fill
        let mut c = Camera::default();
        c.look(&View::Front, [-0.5; 3], [0.5; 3], 800.0, 600.0);
        let d = 0.5 + 0.5 / ((15.0f32).to_radians().tan() * 0.9);
        assert!((c.dist - d).abs() < 1e-4 * d, "eye {} from the target, not {d}", c.dist);
        assert!(norm(sub(c.eye(), [-d, 0.0, 0.0])) < 1e-4 * d, "{:?}", c.eye());
    }

    #[test]
    fn the_shader_gets_the_light_of_the_constant() {
        let s = scene_wgsl();
        assert!(s.contains("const AMBIENT: f32 = 0.35;") && !s.contains("AMBIENT_LIGHT"));
    }

    #[test]
    fn the_shaders_are_valid_without_a_gpu() {
        use wgpu::naga;
        for (name, src) in [("scene", scene_wgsl()), ("blit", BLIT_WGSL.to_string())] {
            let module = naga::front::wgsl::parse_str(&src).unwrap_or_else(|e| panic!("{name}: {}", e.emit_to_string(&src)));
            let mut v = naga::valid::Validator::new(naga::valid::ValidationFlags::all(), naga::valid::Capabilities::default());
            v.validate(&module).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        }
    }

    #[test]
    fn presets_look_from_their_side_with_their_up() {
        for (v, name, _) in PRESETS {
            let mut c = Camera::default();
            c.look(&v, [-1.0; 3], [1.0; 3], 800.0, 600.0);
            let (d, up) = preset_direction(&v).unwrap();
            let [r, u, b] = c.basis();
            assert!(norm(sub(b, d)) < 1e-5, "{name}: looks from {b:?}, not {d:?}");
            // up is the picture's up as far as it can be: no part of it to the right
            assert!(dot(up, r).abs() < 1e-5 && dot(up, u) > 0.5, "{name}: up {u:?}");
            assert!((dot(r, u)).abs() < 1e-6 && (norm(r) - 1.0).abs() < 1e-6 && (norm(u) - 1.0).abs() < 1e-6);
            // right-handed: right × up points to the eye
            let x = [r[1] * u[2] - r[2] * u[1], r[2] * u[0] - r[0] * u[2], r[0] * u[1] - r[1] * u[0]];
            assert!(norm(sub(x, b)) < 1e-5, "{name}");
        }
        // Front: looking downstream with z up, +y is on the left
        let mut c = Camera::default();
        c.look(&View::Front, [-1.0; 3], [1.0; 3], 800.0, 600.0);
        let l = c.project([0.0, 1.0, 0.0], 800.0, 600.0).unwrap();
        let t = c.project([0.0, 0.0, 1.0], 800.0, 600.0).unwrap();
        assert!(l[0] < 400.0 && t[1] < 300.0);
        // Top: x to the right, y up
        c.look(&View::Top, [-1.0; 3], [1.0; 3], 800.0, 600.0);
        let x = c.project([1.0, 0.0, 0.0], 800.0, 600.0).unwrap();
        let y = c.project([0.0, 1.0, 0.0], 800.0, 600.0).unwrap();
        assert!(x[0] > 400.0 && (x[1] - 300.0).abs() < 1e-3 && y[1] < 300.0);
    }

    #[test]
    fn a_custom_view_puts_the_eye_where_it_says() {
        let v = View::Custom { eye: [3.0, -4.0, 2.0], target: [1.0, 0.0, 0.5], up: [0.2, 0.0, 1.0] };
        let mut c = Camera::default();
        c.look(&v, [-1.0; 3], [1.0; 3], 800.0, 600.0);
        assert!(norm(sub(c.eye(), [3.0, -4.0, 2.0])) < 1e-4, "{:?}", c.eye());
        let [r, u, _] = c.basis();
        let up = unit([0.2, 0.0, 1.0]);
        assert!(dot(up, r).abs() < 1e-5 && dot(up, u) > 0.9);
        // the target is in the middle of the picture
        let p = c.project([1.0, 0.0, 0.5], 800.0, 600.0).unwrap();
        assert!((p[0] - 400.0).abs() < 1e-3 && (p[1] - 300.0).abs() < 1e-3);
    }

    #[test]
    fn matrices_project_like_the_camera() {
        let origin = [10.0, -3.0, 1.0];
        for perspective in [true, false] {
            let mut c = Camera { perspective, ..Camera::default() };
            c.fit([8.0, -5.0, 0.0], [12.0, -1.0, 2.0], 640.0, 480.0);
            c.yaw += 0.3;
            c.pitch -= 0.2;
            c.zoom *= 1.7;
            c.pan = [35.0, -20.0];
            let m = c.matrices(640.0, 480.0, origin);
            for p in [[8.0, -5.0, 0.0], [12.0, -1.0, 2.0], [10.0, -3.0, 1.0], [9.0, -2.0, 1.5]] {
                let q = sub(p, origin);
                let clip: Vec<f32> = (0..4).map(|r| (0..3).map(|k| m.view_proj[k][r] * q[k]).sum::<f32>() + m.view_proj[3][r]).collect();
                let (x, y, z) = (clip[0] / clip[3], clip[1] / clip[3], clip[2] / clip[3]);
                let s = c.project(p, 640.0, 480.0).unwrap();
                assert!(((x + 1.0) * 320.0 - s[0]).abs() < 0.05 && ((1.0 - y) * 240.0 - s[1]).abs() < 0.05, "{perspective}: {x} {y} vs {s:?}");
                assert!((0.0..=1.0).contains(&z), "{perspective}: depth {z} out of range");
            }
        }
    }

    #[test]
    fn a_ray_through_a_screen_point_projects_back_to_it() {
        for perspective in [true, false] {
            let mut c = Camera { perspective, ..Camera::default() };
            c.fit([8.0, -5.0, 0.0], [12.0, -1.0, 2.0], 640.0, 480.0);
            c.yaw += 0.3;
            c.pitch -= 0.2;
            c.zoom *= 1.7;
            c.pan = [35.0, -20.0];
            for s in [[320.0, 240.0], [10.0, 470.0], [600.0, 33.0]] {
                let (o, d) = c.ray(s, 640.0, 480.0);
                assert!((norm(d) - 1.0).abs() < 1e-5);
                for t in [0.5, 2.0, 9.0] {
                    let p = add(o, mul(d, t));
                    let q = c.project(p, 640.0, 480.0).unwrap();
                    assert!((q[0] - s[0]).abs() < 0.05 && (q[1] - s[1]).abs() < 0.05, "{perspective}: {s:?} came back as {q:?}");
                }
            }
            // it looks into the picture, from in front of what is drawn
            let (o, d) = c.ray([320.0, 240.0], 640.0, 480.0);
            assert!(dot(d, c.basis()[2]) < -0.9);
            assert!(dot(sub(c.scene_centre, o), d) > c.scene_radius);
        }
    }

    #[test]
    fn corners_pack_values_normals_and_drop_bad_triangles() {
        let t = TriSurface {
            positions: vec![[1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [1.0, 3.0, 3.0]],
            normals: vec![[0.0, 0.0, 2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]],
            indices: vec![0, 1, 2, 0, 1, 7],
            values: vec![0.25, f32::NAN, 1.5],
            scale: Some(0),
            color: [1.0; 4],
        };
        let (v, ix) = pack_surface(&t, true, [1.0, 2.0, 3.0]);
        assert_eq!(ix, vec![0, 1, 2], "the triangle with corner 7 is left out");
        assert_eq!(v[0].pos, [0.0, 0.0, 0.0]);
        assert_eq!(v[1].pos, [1.0, 0.0, 0.0]);
        assert_eq!((v[0].value, v[0].normal[3]), (0.25, 32767));
        assert_eq!((v[1].value, v[1].normal[3]), (0.0, 0), "NaN: no value");
        assert_eq!(v[2].value, 1.0, "clamped to the scale");
        assert_eq!(&v[0].normal[..3], &[0, 0, 32767], "normals are made unit length");
        assert_eq!(std::mem::size_of::<TriVertex>(), 24);
        // a solid colour: every corner counts as having a value; no normals: flat shading
        let flat = TriSurface { normals: vec![], values: vec![], scale: None, ..t };
        let (v, _) = pack_surface(&flat, false, [0.0; 3]);
        assert!(v.iter().all(|c| c.normal == [0, 0, 0, 32767]));
        assert!(colored_by_value(3, Some(0), 1) && !colored_by_value(3, Some(1), 1) && !colored_by_value(0, Some(0), 1) && !colored_by_value(3, None, 1));
    }

    #[test]
    fn line_strips_become_segments() {
        let pts: Vec<V3> = (0..6).map(|i| [i as f32, 0.0, 0.0]).collect();
        let l = LineSet { positions: pts.clone(), strips: vec![0, 3, 3, 6], values: vec![0.0, 0.2, 0.4, 0.6, f32::NAN, 1.0], scale: Some(0), color: [1.0; 4], width: 2.0 };
        let s = segments_of(&l, true, [0.0; 3]);
        // polylines 0..3 and 3..6 (the empty one in between draws nothing)
        let ends: Vec<(f32, f32)> = s.iter().map(|g| (g.p0[0], g.p1[0])).collect();
        assert_eq!(ends, vec![(0.0, 1.0), (1.0, 2.0), (3.0, 4.0), (4.0, 5.0)]);
        assert_eq!((s[1].v0, s[1].v1, s[1].has), (0.2, 0.4, [1.0, 1.0]));
        assert_eq!(s[2].has, [1.0, 0.0], "NaN end has no value");
        assert_eq!(std::mem::size_of::<Segment>(), 40);
        // no strips: one polyline through every point
        let one = LineSet { strips: vec![], ..l.clone() };
        assert_eq!(segments_of(&one, false, [0.0; 3]).len(), 5);
        // strips past the end are cut at the last point
        let past = LineSet { strips: vec![0, 4, 9], ..l };
        assert_eq!(segments_of(&past, false, [0.0; 3]).len(), 3 + 1);
    }

    #[test]
    fn lookup_rows_follow_the_colour_maps() {
        let scale = |map| Scale { title: "p".into(), unit: "Pa".into(), map, min: 0.0, max: 1.0, levels: 0, log: false, reversed: false, labels: 0, hidden: false, ..Default::default() };
        let (texels, rows) = lut_rows(&[scale(Colormap::BlueRed), scale(Colormap::Viridis)]);
        assert_eq!(rows, 2);
        assert_eq!(texels.len(), 2 * LUT_SIZE * 4);
        for (row, map) in [Colormap::BlueRed, Colormap::Viridis].into_iter().enumerate() {
            let expect: Vec<u8> = colormap::lut(&map, LUT_SIZE).into_iter().flatten().collect();
            assert_eq!(&texels[row * LUT_SIZE * 4..(row + 1) * LUT_SIZE * 4], &expect[..]);
        }
        assert_eq!(lut_rows(&[]).1, 1);
    }

    #[test]
    fn big_surfaces_split_into_pieces_with_every_triangle() {
        // a strip of 40 triangles over 42 corners, cut at 10 corners or 15 indices
        let mut ix = vec![];
        for i in 0..40u32 {
            ix.extend_from_slice(&[i, i + 1, i + 2]);
        }
        assert!(split_surface(&ix, 42, 42, 120).is_none());
        let pieces = split_surface(&ix, 42, 10, 15).unwrap();
        let mut back = vec![];
        for (corners, tris) in &pieces {
            assert!(corners.len() <= 10 && tris.len() <= 15);
            back.extend(tris.iter().map(|&k| corners[k as usize]));
        }
        assert_eq!(back, ix);
    }

    #[test]
    fn overrides_recolour_and_hide_primitives() {
        let base = [
            PrimUniform { color: [1.0, 0.0, 0.0, 1.0], params: [0.5, 4.0, 1.0, 0.0] },
            PrimUniform { color: [0.0, 1.0, 0.0, 0.5], params: [0.5, 0.0, 0.0, 2.0] },
            PrimUniform { color: [0.0, 0.0, 1.0, 1.0], params: [0.5, 0.0, 0.0, 0.0] },
        ];
        let (bytes, shows) = prim_bytes(&base, 256, &[]);
        assert_eq!(bytes.len(), 3 * 256);
        assert_eq!(shows, vec![Show::Opaque, Show::SeeThrough, Show::Opaque]);
        assert_eq!(bytemuck::pod_read_unaligned::<PrimUniform>(&bytes[256..288]), base[1]);
        // a solid colour instead of the colour by value; the last override of a primitive counts
        let (bytes, shows) = prim_bytes(&base, 256, &[(0, [0.5; 4]), (2, [0.0; 4]), (0, [1.0, 1.0, 0.0, 1.0])]);
        let first: PrimUniform = bytemuck::pod_read_unaligned(&bytes[..32]);
        assert_eq!((first.color, first.params[2]), ([1.0, 1.0, 0.0, 1.0], 0.0));
        assert_eq!(shows, vec![Show::Opaque, Show::SeeThrough, Show::Hidden]);
        assert_eq!(show_of(f32::NAN), Show::Hidden);
    }

    #[test]
    fn counts_read_well() {
        assert_eq!(count(512), "512");
        assert_eq!(count(35_000), "35 k");
        assert_eq!(count(5_200_000), "5.2 M");
    }

    // -- on a GPU ----------------------------------------------------------------------------

    struct Headless {
        instance: wgpu::Instance,
        adapter: wgpu::Adapter,
        device: wgpu::Device,
        queue: wgpu::Queue,
    }

    /// The GPU the tests share, without a window, and the turn to use it: `None` (with a note)
    /// when there is none. One device for the whole test program, made once, and one test on it
    /// at a time: devices made at the same time on parallel test threads deadlocked the NVIDIA
    /// driver on Windows (a thread's exit held the loader lock while others made devices).
    fn headless() -> Option<(&'static Headless, std::sync::MutexGuard<'static, ()>)> {
        static GPU: std::sync::OnceLock<Option<Headless>> = std::sync::OnceLock::new();
        static TURN: std::sync::Mutex<()> = std::sync::Mutex::new(());
        // a test that failed on the GPU leaves the turn to the next one
        let turn = TURN.lock().unwrap_or_else(|e| e.into_inner());
        let h = GPU.get_or_init(make_headless).as_ref()?;
        Some((h, turn))
    }

    fn make_headless() -> Option<Headless> {
        // the solver's instance, so the process has one (see `fluidcraft::gpu::shared_instance`)
        let instance = fluidcraft::gpu::shared_instance().clone();
        let adapter = match pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions::default())) {
            Ok(a) => a,
            Err(e) => {
                println!("no GPU adapter ({e}): skipping the GPU test");
                return None;
            }
        };
        let info = adapter.get_info();
        println!("GPU test on {} ({:?}, {:?})", info.name, info.backend, info.device_type);
        match pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("render3d test"), ..Default::default() })) {
            Ok((device, queue)) => Some(Headless { instance, adapter, device, queue }),
            Err(e) => {
                println!("no GPU device ({e}): skipping the GPU test");
                None
            }
        }
    }

    /// A square `x[0]..x[1]` × `y[0]..y[1]` at height `z`.
    fn quad(x: [f32; 2], y: [f32; 2], z: f32, values: Vec<f32>, scale: Option<usize>, color: [f32; 4]) -> Primitive {
        Primitive::Triangles(TriSurface {
            positions: vec![[x[0], y[0], z], [x[1], y[0], z], [x[1], y[1], z], [x[0], y[1], z]],
            normals: vec![],
            indices: vec![0, 1, 2, 0, 2, 3],
            values,
            scale,
            color,
        })
    }

    /// Three squares side by side seen from above: solid red, four colour bands, no value; a
    /// half-transparent white square over part of the grey one; a blue line above them and a
    /// green line lying on the red square.
    fn test_drawing() -> Drawing {
        let mut d = Drawing {
            primitives: vec![
                quad([-1.5, -0.6], [-0.5, 0.5], 0.0, vec![], None, [1.0, 0.0, 0.0, 1.0]),
                quad([-0.45, 0.45], [-0.5, 0.5], 0.0, vec![0.0, 1.0, 1.0, 0.0], Some(0), [1.0; 4]),
                quad([0.6, 1.5], [-0.5, 0.5], 0.0, vec![f32::NAN; 4], Some(0), [1.0; 4]),
                quad([1.1, 1.6], [-0.6, 0.6], 0.3, vec![], None, [1.0, 1.0, 1.0, 0.5]),
                Primitive::Lines(LineSet {
                    positions: vec![[-1.5, 0.8, 0.0], [1.5, 0.8, 0.0]],
                    strips: vec![0, 2],
                    values: vec![],
                    scale: None,
                    color: [0.0, 0.0, 1.0, 1.0],
                    width: 5.0,
                }),
                Primitive::Lines(LineSet {
                    positions: vec![[-1.05, -0.5, 0.0], [-1.05, 0.5, 0.0]],
                    strips: vec![0, 2],
                    values: vec![],
                    scale: None,
                    color: [0.0, 1.0, 0.0, 1.0],
                    width: 3.0,
                }),
            ],
            scales: vec![Scale {
                title: "Pressure".into(),
                unit: "Pa".into(),
                map: Colormap::BlueRed,
                min: 0.0,
                max: 100.0,
                levels: 4,
                log: false,
                reversed: false,
                labels: 0,
                hidden: false,
                ..Default::default()
            }],
            bounds: None,
            notes: vec!["test".into()],
            ..Default::default()
        };
        d.fit_bounds();
        d
    }

    /// The pixel of `img` (made with `cam`) where `p` is.
    fn pixel(img: &ColorImage, cam: &Camera, p: V3) -> Color32 {
        let s = cam.project(p, img.size[0] as f32, img.size[1] as f32).unwrap();
        img.pixels[s[1] as usize * img.size[0] + s[0] as usize]
    }

    /// Keep a test picture as `<name>.png` in the folder `RENDER3D_PICTURES` names, if any.
    fn save(img: &ColorImage, name: &str) {
        let Ok(dir) = std::env::var("RENDER3D_PICTURES") else { return };
        write_png(&std::path::Path::new(&dir).join(format!("{name}.png")), img, false).unwrap();
    }

    fn close(c: Color32, e: [u8; 3], tol: i32) -> bool {
        (c.r() as i32 - e[0] as i32).abs() <= tol && (c.g() as i32 - e[1] as i32).abs() <= tol && (c.b() as i32 - e[2] as i32).abs() <= tol
    }

    #[test]
    fn renders_a_drawing_offscreen() {
        let Some((h, _turn)) = headless() else { return };
        let gpu = Gpu::new(&h.device, &h.adapter, wgpu::TextureFormat::Rgba8UnormSrgb);
        let d = test_drawing();
        let scene = GpuScene::new(&gpu, &h.device, &h.queue, &d);
        assert_eq!((scene.triangles, scene.segments), (8, 2));
        let (w, hgt) = (240u32, 120u32);
        let mut cam = Camera { perspective: false, ..Camera::default() };
        let (lo, hi) = d.bounds.unwrap();
        cam.look(&View::Top, lo, hi, w as f32, hgt as f32);
        let bg = Color32::from_rgb(10, 20, 30);
        let shows = scene.apply(&h.queue, &[]);
        let img = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows)], &cam, [w, hgt], 1.0, bg, None).expect("picture");
        assert_eq!(img.size, [w as usize, hgt as usize]);
        save(&img, "offscreen");
        let at = |p: V3| pixel(&img, &cam, p);
        let expect = |t: f32| colormap::rgb(&Colormap::BlueRed, colormap::banded(t, 4));
        println!("samples {}; background {:?}", gpu.samples, img.pixels[0]);
        assert!(close(img.pixels[0], [10, 20, 30], 1), "background {:?}", img.pixels[0]);
        // face-on solid colour: the colour itself (a trace of highlight)
        assert!(close(at([-1.3, 0.0, 0.0]), [255, 0, 0], 4), "red square {:?}", at([-1.3, 0.0, 0.0]));
        // four bands across the middle square, each in the colour of its middle
        for k in 0..4 {
            let t = (k as f32 + 0.5) / 4.0;
            let p = at([-0.45 + 0.9 * t, 0.0, 0.0]);
            assert!(close(p, expect(t), 5), "band {k}: {p:?}, expected {:?}", expect(t));
        }
        // no value: grey
        assert!(close(at([0.8, 0.0, 0.0]), colormap::NO_VALUE, 4), "no value {:?}", at([0.8, 0.0, 0.0]));
        // half-transparent white over the grey square
        assert!(close(at([1.3, 0.0, 0.0]), [192, 192, 192], 5), "see-through {:?}", at([1.3, 0.0, 0.0]));
        // lines: unlit, the green one shows on the red square it lies on
        assert!(close(at([0.0, 0.8, 0.0]), [0, 0, 255], 3), "blue line {:?}", at([0.0, 0.8, 0.0]));
        assert!(close(at([-1.05, 0.0, 0.0]), [0, 255, 0], 3), "green line on the surface {:?}", at([-1.05, 0.0, 0.0]));

        // overrides: the red square drawn yellow, the banded one in its solid colour (white),
        // the see-through square hidden; nothing is uploaded again
        let shows = scene.apply(&h.queue, &[(0, [1.0, 1.0, 0.0, 1.0]), (1, [1.0; 4]), (3, [1.0, 1.0, 1.0, 0.0])]);
        assert_eq!(shows, vec![Show::Opaque, Show::Opaque, Show::Opaque, Show::Hidden, Show::Opaque, Show::Opaque]);
        let over = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows)], &cam, [w, hgt], 1.0, bg, None).expect("picture");
        save(&over, "overrides");
        let o = |p: V3| pixel(&over, &cam, p);
        assert!(close(o([-1.3, 0.0, 0.0]), [255, 255, 0], 4), "recoloured square {:?}", o([-1.3, 0.0, 0.0]));
        assert!(close(o([0.0, 0.0, 0.0]), [255, 255, 255], 4), "solid instead of by value {:?}", o([0.0, 0.0, 0.0]));
        assert!(close(o([1.3, 0.0, 0.0]), colormap::NO_VALUE, 4), "hidden square {:?}", o([1.3, 0.0, 0.0]));
        assert!(close(o([1.55, 0.0, 0.0]), [10, 20, 30], 1), "hidden square over the background {:?}", o([1.55, 0.0, 0.0]));
        let shows = scene.apply(&h.queue, &[]);

        // the same picture copied by the blit into an sRGB frame, 20 pixels from its left and 10
        // from its top, keeps its colours, pixel for pixel
        let targets = Targets::new(&gpu, &h.device, [w, hgt]);
        h.queue.write_buffer(&targets.blit_origin, 0, bytemuck::bytes_of(&[20.0f32, 10.0, 0.0, 0.0]));
        let (u, bind) = view_binding(&gpu, &h.device);
        h.queue.write_buffer(&u, 0, bytemuck::bytes_of(&view_uniform(&cam, scene.origin, scene.light, [w as f32, hgt as f32], [w, hgt], 1.0)));
        let frame = h.device.create_texture(&wgpu::TextureDescriptor {
            label: None,
            size: wgpu::Extent3d { width: w + 20, height: hgt + 10, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba8UnormSrgb,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let mut enc = h.device.create_command_encoder(&Default::default());
        encode_scene(&gpu, &mut enc, &targets, &bind, &[(&scene, &shows[..])], bg);
        {
            let view = frame.create_view(&Default::default());
            let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &view,
                    depth_slice: None,
                    resolve_target: None,
                    ops: wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color::BLACK), store: wgpu::StoreOp::Store },
                })],
                ..Default::default()
            });
            pass.set_viewport(20.0, 10.0, w as f32, hgt as f32, 0.0, 1.0);
            pass.set_pipeline(&gpu.blit);
            pass.set_bind_group(0, &targets.blit_bind, &[]);
            pass.draw(0..3, 0..1);
        }
        let shown = read_back(&h.device, &h.queue, enc, vec![], &frame).expect("frame");
        let mut diff = 0;
        for y in 0..hgt as usize {
            for x in 0..w as usize {
                let (a, b) = (shown.pixels[(y + 10) * (w as usize + 20) + x + 20], img.pixels[y * w as usize + x]);
                diff = diff.max((0..3).map(|k| (a.to_array()[k] as i32 - b.to_array()[k] as i32).abs()).max().unwrap());
            }
        }
        assert!(diff <= 1, "the blit changed colours by {diff}");
        assert_eq!(shown.pixels[5 * (w as usize + 20) + 5], Color32::BLACK, "nothing drawn outside the rectangle");
    }

    /// A line on a plate shows, and one behind it does not, also with the eye near a plate that is tiny beside the rest: a
    /// part in its wind tunnel.
    #[test]
    fn a_line_behind_a_surface_does_not_shine_through() {
        let Some((h, _turn)) = headless() else { return };
        let gpu = Gpu::new(&h.device, &h.adapter, wgpu::TextureFormat::Rgba8UnormSrgb);
        let line = |x: f32, z: f32, color: [f32; 4]| {
            Primitive::Lines(LineSet { positions: vec![[x, -20.0, z], [x, 20.0, z]], strips: vec![0, 2], values: vec![], scale: None, color, width: 3.0 })
        };
        // a red plate 1 m wide, with a green line on it, a blue one 3 cm behind and a white one 10 cm behind
        let (green, blue, white) = ([0.0, 1.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0], [1.0; 4]);
        let mut d = Drawing {
            primitives: vec![quad([-0.5, 0.5], [-0.5, 0.5], 0.0, vec![], None, [1.0, 0.0, 0.0, 1.0]), line(-0.25, 0.0, green), line(0.0, -0.03, blue), line(0.25, -0.1, white)],
            ..Default::default()
        };
        d.fit_bounds();
        let scene = GpuScene::new(&gpu, &h.device, &h.queue, &d);
        let shows = scene.apply(&h.queue, &[]);
        let (lo, hi) = d.bounds.unwrap();
        let (w, hgt) = (400u32, 300u32);
        for perspective in [true, false] {
            for (what, half) in [("near", 0.6), ("far", 12.0)] {
                let mut cam = Camera { perspective, ..Camera::default() };
                cam.look(&View::Top, [-half, -half, 0.0], [half, half, 0.0], w as f32, hgt as f32);
                cam.enclose(lo, hi);
                let img = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows)], &cam, [w, hgt], 1.0, Color32::BLACK, None).expect("picture");
                save(&img, &format!("plate-{what}-{perspective}"));
                let at = |x: f32| pixel(&img, &cam, [x, 0.0, 0.0]);
                assert!(close(at(-0.25), [0, 255, 0], 3), "{what}, perspective {perspective}: the line on the plate {:?}", at(-0.25));
                // (its neighbours are a tenth of a metre off: more than the green line's half width, but for the far view)
                if what == "near" {
                    for x in [-0.05, 0.0, 0.05, 0.25] {
                        assert!(close(at(x), [255, 0, 0], 4), "perspective {perspective}: the plate at {x} {:?}", at(x));
                    }
                }
            }
        }
    }

    #[test]
    fn an_overlay_tints_the_surface_it_lies_on() {
        let Some((h, _turn)) = headless() else { return };
        let gpu = Gpu::new(&h.device, &h.adapter, wgpu::TextureFormat::Rgba8UnormSrgb);
        // the highlight of the red square, as a drawing of its own over the test drawing
        let mut d = test_drawing();
        d.sources = vec![fluidcraft_post::prim::Source { values: vec![], surfaces: vec![(0, "Box/red".into())] }];
        let lit = fluidcraft_post::highlight::Highlighted { surfaces: vec!["Box/*".into()], derived: vec![] };
        let o = fluidcraft_post::highlight::overlay(&d, &lit).expect("the red square is drawn");
        let scene = GpuScene::new(&gpu, &h.device, &h.queue, &d);
        let over = GpuScene::at(&gpu, &h.device, &h.queue, &o, scene.origin);
        let (w, hgt) = (240u32, 120u32);
        let mut cam = Camera { perspective: false, ..Camera::default() };
        let (lo, hi) = d.bounds.unwrap();
        cam.look(&View::Top, lo, hi, w as f32, hgt as f32);
        let bg = Color32::from_rgb(10, 20, 30);
        let (shows, over_shows) = (scene.apply(&h.queue, &[]), over.apply(&h.queue, &[]));
        let plain = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows)], &cam, [w, hgt], 1.0, bg, None).expect("picture");
        let img = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows), (&over, &over_shows)], &cam, [w, hgt], 1.0, bg, None).expect("picture");
        save(&img, "overlay");
        let at = |p: V3| pixel(&img, &cam, p);
        // pink over red on the square, the outline in pink where it ends, the rest as it was
        let tint = at([-1.3, 0.0, 0.0]);
        assert!(close(tint, [247, 26, 78], 8), "tinted {tint:?}");
        let [r, g, b] = fluidcraft_post::highlight::PICK;
        assert!(close(at([-1.3, 0.5, 0.0]), [r, g, b], 6), "outline {:?}", at([-1.3, 0.5, 0.0]));
        for p in [[0.0, 0.0, 0.0], [0.8, 0.0, 0.0], [0.0, 0.8, 0.0]] {
            assert_eq!(at(p), pixel(&plain, &cam, p), "{p:?}");
        }
    }

    #[test]
    fn a_view_saves_the_picture_it_shows() {
        let Some((h, _turn)) = headless() else { return };
        // the render state eframe would hand over, on the test's device
        let renderer = egui_wgpu::Renderer::new(&h.device, wgpu::TextureFormat::Rgba8Unorm, egui_wgpu::RendererOptions::default());
        let rs = RenderState {
            adapter: h.adapter.clone(),
            available_adapters: vec![],
            instance: h.instance.clone(),
            device: h.device.clone(),
            queue: h.queue.clone(),
            target_format: wgpu::TextureFormat::Rgba8Unorm,
            renderer: Arc::new(egui::mutex::RwLock::new(renderer)),
        };
        let mut r = Render3d::new();
        r.set_drawing(Arc::new(test_drawing()));
        r.set_view(&View::Top);
        r.camera_mut().perspective = false;
        r.set_overrides(&[(0, [1.0, 1.0, 0.0, 1.0])]);
        let img = r.picture_with(&rs, 240, 120).expect("picture");
        assert_eq!(img.size, [240, 120]);
        assert!(r.upload_seconds().is_some());
        let cam = r.settled([240.0, 120.0]);
        assert!(close(pixel(&img, &cam, [-1.3, 0.0, 0.0]), [255, 255, 0], 4), "the override reaches the picture");
        assert!(close(pixel(&img, &cam, [0.8, 0.0, 0.0]), colormap::NO_VALUE, 4));
        assert!(close(img.pixels[0], [248, 248, 248], 1), "background {:?}", img.pixels[0]);
        // and the PNG file holds it
        let path = std::env::temp_dir().join(format!("render3d-test-{}.png", std::process::id()));
        write_png(&path, &img, false).unwrap();
        let mut reader = png::Decoder::new(std::io::BufReader::new(std::fs::File::open(&path).unwrap())).read_info().unwrap();
        let mut buf = vec![0; reader.output_buffer_size().unwrap()];
        let info = reader.next_frame(&mut buf).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!((info.width, info.height, info.color_type), (240, 120, png::ColorType::Rgb));
        assert_eq!(&buf[..3], &[248, 248, 248]);
    }

    #[test]
    fn a_line_of_text_goes_above_the_colour_bars() {
        use fluidcraft_case::scene::Annotation;
        let text = |words: &str, y: f32| Annotation { y, ..Annotation::new(words) };
        let mut d = test_drawing();
        d.annotations = vec![text("Time 2 s", 0.88), text("The wake", 0.94), text("At the top", 0.05)];
        let mut r = Render3d::new();
        r.set_drawing(Arc::new(d));
        let rect = Rect::from_min_size(Pos2::ZERO, vec2(400.0, 300.0));
        let ctx = egui::Context::default();
        let mut shapes = vec![];
        let out = ctx.run_ui(egui::RawInput { screen_rect: Some(rect), ..Default::default() }, |ui| shapes = r.overlay_shapes(ui.ctx(), rect, &r.camera, &r.colors, false));
        out.drop_without_applying_deltas();
        let bar = shapes.iter().find_map(|s| if let Shape::Rect(b) = s { Some(b.rect) } else { None }).expect("the panel of the colour bar");
        let place = |words: &str| {
            let of = |s: &Shape| if let Shape::Text(t) = s { (t.galley.text() == words).then(|| t.galley.rect.translate(t.pos.to_vec2())) } else { None };
            shapes.iter().find_map(of).unwrap_or_else(|| panic!("no \"{words}\""))
        };
        // both lay under the bar: they stand above it, in the order they had
        assert!(place("The wake").bottom() < bar.top(), "{:?} above {bar:?}", place("The wake"));
        assert!(place("Time 2 s").bottom() < place("The wake").top(), "{:?} above {:?}", place("Time 2 s"), place("The wake"));
        assert!(place("Time 2 s").top() > 190.0, "no further than it takes: {:?}", place("Time 2 s"));
        // a line that is clear of it stays where it says
        assert!((place("At the top").center() - pos2(200.0, 15.0)).length() < 1.0, "{:?}", place("At the top"));
        // and each reads over the scene, whatever is behind it: a panel under it, drawn first
        for words in ["Time 2 s", "The wake", "At the top"] {
            let written = shapes.iter().position(|s| matches!(s, Shape::Text(t) if t.galley.text() == words)).unwrap();
            assert!(matches!(&shapes[written - 1], Shape::Rect(b) if b.rect.contains_rect(place(words))), "{words}: {:?}", shapes[written - 1]);
        }
    }

    /// The text of a scene stays inside a narrow view, and can be read there.
    #[test]
    fn a_long_line_of_text_is_broken_in_two_in_a_narrow_view() {
        let ctx = egui::Context::default();
        let words = "10 W from the chip: through the paste into the heat sink, and into the air";
        let mut seen = vec![];
        let out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let of = |room: f32| {
                let g = note(ui.ctx(), words.to_string(), 16.0, room, Color32::BLACK);
                (g.size(), g.rows.len(), g.job.sections[0].format.font_id.size)
            };
            let (whole, ..) = of(f32::INFINITY);
            seen = [2.0, 0.8, 0.6, 0.3].map(|part| (part * whole.x, of(part * whole.x))).to_vec();
        });
        out.drop_without_applying_deltas();
        for (room, (size, ..)) in &seen {
            assert!(size.x <= *room, "{size:?} in {room}");
        }
        let [wide, less, half, narrow] = [0, 1, 2, 3].map(|i| seen[i].1);
        assert_eq!((wide.1, wide.2), (1, 16.0));
        assert!(less.1 == 1 && (11.0..16.0).contains(&less.2), "a little smaller: {less:?}");
        assert_eq!((half.1, half.2), (2, 16.0));
        assert!(half.0.x < 0.56 * wide.0.x, "two lines of about the same length: {half:?} of {wide:?}");
        assert!(narrow.1 > 2 && narrow.2 == 16.0, "{narrow:?}");
    }

    #[test]
    fn pictures_carry_the_colour_bar() {
        let Some((h, _turn)) = headless() else { return };
        let gpu = Gpu::new(&h.device, &h.adapter, wgpu::TextureFormat::Rgba8Unorm);
        let d = Arc::new(test_drawing());
        let scene = GpuScene::new(&gpu, &h.device, &h.queue, &d);
        let shows = scene.apply(&h.queue, &[]);
        let mut r = Render3d::new();
        r.set_drawing(d.clone());
        let ctx = egui::Context::default();
        let (w, hgt) = (400u32, 300u32);
        let mut renderer = None;
        let mut img = None;
        let mut out = ctx.run_ui(egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, vec2(w as f32, hgt as f32))), ..Default::default() }, |ui| {
            let cam = r.settled([w as f32, hgt as f32]);
            let rect = Rect::from_min_size(Pos2::ZERO, vec2(w as f32, hgt as f32));
            let shapes = r.overlay_shapes(ui.ctx(), rect, &cam, &r.colors, r.show_axes);
            let o = Overlay { ctx: ui.ctx(), shapes, renderer: &mut renderer };
            img = render_picture(&gpu, &h.device, &h.queue, &[(&scene, &shows)], &cam, [w, hgt], 1.0, r.colors.background, Some(o));
        });
        // the picture took the whole font atlas itself
        out.textures_delta.clear();
        let img = img.expect("picture");
        save(&img, "picture");
        // the bar is 200 points wide in the middle, its bands 25 points above the bottom margin
        let y = hgt as usize - 8 - 17 - 6;
        for k in 0..4 {
            let x = (100.0 + 200.0 * (k as f32 + 0.5) / 4.0) as usize;
            let p = img.pixels[y * w as usize + x];
            let e = colormap::rgb(&Colormap::BlueRed, colormap::banded((k as f32 + 0.5) / 4.0, 4));
            assert!(close(p, e, 3), "band {k} of the bar: {p:?}, expected {e:?}");
        }
        // some text was drawn: dark pixels where the title is
        let title_rows = (hgt as usize - 8 - 17 - 12 - 16)..(hgt as usize - 8 - 17 - 12);
        let dark = title_rows.flat_map(|y| (150..250).map(move |x| (x, y))).filter(|&(x, y)| img.pixels[y * w as usize + x].r() < 120).count();
        assert!(dark > 20, "no title text ({dark} dark pixels)");
    }
}
