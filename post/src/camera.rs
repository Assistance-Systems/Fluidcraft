// SPDX-License-Identifier: AGPL-3.0-or-later
//! The camera that looks at a scene: the view presets (Iso, Front, ...), framing a box, the view
//! and projection matrices and what the mouse does (orbit, zoom, pan). The CPU rasteriser
//! ([`crate::raster`]) and Studio's GPU renderer both use it, so a scene looks the same in both.
//!
//! Frames: z is up and x runs downstream, so "Front" looks from upstream (−x) towards +x. Matrices
//! follow wgpu: column-major (`m[column][row]`), a right-handed view space looking down −z, and
//! clip-space depth from 0 (near) to 1 (far).

use fluidcraft_case::scene::View;

/// A 4 × 4 matrix, column-major: `m[c][r]` is row `r` of column `c` (the memory layout of a WGSL
/// `mat4x4<f32>`).
pub type Mat4 = [[f32; 4]; 4];

/// Vertical field of view of a fitted camera: 30°, as STAR-CCM+'s default view angle.
pub const DEFAULT_FOV_Y: f32 = std::f32::consts::PI / 6.0;

/// Share of the picture's half-width and half-height a fitted box may fill (the rest is margin).
const FILL: f32 = 0.9;

/// Highest a turntable orbit tips the eye towards the up direction, radians (just short of 90°,
/// so "up" never lines up with the view direction).
const MAX_ELEVATION: f32 = 1.553;

/// Where the camera is and how it sees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    pub eye: [f32; 3],
    pub target: [f32; 3],
    /// Upwards on the screen (need not be square to the view direction).
    pub up: [f32; 3],
    /// Vertical field of view, radians; 0 = orthographic.
    pub fov_y: f32,
    /// Height seen when orthographic, m.
    pub ortho_height: f32,
}

/// The view presets: direction from the target to the eye, and the up direction. `None` for a
/// custom view. Studio's GPU renderer uses this same table.
pub fn preset(view: &View) -> Option<([f32; 3], [f32; 3])> {
    const Z: [f32; 3] = [0.0, 0.0, 1.0];
    const Y: [f32; 3] = [0.0, 1.0, 0.0];
    Some(match view {
        // from front-left and above
        View::Iso => (normalize([-1.0, 1.0, 0.8]), Z),
        View::Front => ([-1.0, 0.0, 0.0], Z),
        View::Back => ([1.0, 0.0, 0.0], Z),
        View::Left => ([0.0, 1.0, 0.0], Z),
        View::Right => ([0.0, -1.0, 0.0], Z),
        View::Top => ([0.0, 0.0, 1.0], Y),
        View::Bottom => ([0.0, 0.0, -1.0], Y),
        View::Custom { .. } => return None,
    })
}

impl Camera {
    /// A view preset, framed so `bounds` fills the picture with a small margin, seen in
    /// perspective ([`DEFAULT_FOV_Y`]); the target is the middle of the box. A custom view is
    /// taken as given. `aspect` is the picture's width / height.
    pub fn fit(view: &View, bounds: ([f32; 3], [f32; 3]), aspect: f32) -> Camera {
        let (dir, up) = match (view, preset(view)) {
            (View::Custom { eye, target, up }, _) => {
                let f = |v: [f64; 3]| v.map(|x| x as f32);
                let (eye, target, up) = (f(*eye), f(*target), f(*up));
                if eye.iter().chain(&target).chain(&up).all(|x| x.is_finite()) && length(sub(eye, target)) > 0.0 {
                    return Camera { eye, target, up, fov_y: DEFAULT_FOV_Y, ortho_height: 2.0 * length(sub(eye, target)) * (DEFAULT_FOV_Y / 2.0).tan() };
                }
                // an unusable custom view falls back to the iso preset
                preset(&View::Iso).unwrap_or(([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]))
            }
            (_, Some(p)) => p,
            (_, None) => ([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        };
        let mut cam = Camera { eye: dir, target: [0.0; 3], up, fov_y: DEFAULT_FOV_Y, ortho_height: 1.0 };
        cam.frame(bounds, aspect);
        cam
    }

    /// Keep the view direction and frame `bounds` with a small margin ("reset view"): the target
    /// goes to the middle of the box and the eye moves along the view (perspective) or the
    /// orthographic height changes. `aspect` is the picture's width / height.
    pub fn frame(&mut self, bounds: ([f32; 3], [f32; 3]), aspect: f32) {
        let (lo, hi) = sane_bounds(bounds);
        let centre = mid(lo, hi);
        let (s, u, b) = self.basis();
        let aspect = sane_aspect(aspect);
        let radius = 0.5 * length(sub(hi, lo));
        self.target = centre;
        if self.fov_y > 0.0 {
            let ty = (self.fov_y.min(3.0) / 2.0).tan() * FILL;
            let tx = ty * aspect;
            // the eye's distance from the target such that every corner projects inside the
            // picture: a corner at (x, y) across the view and z towards the eye needs
            // |x| ≤ (d − z) tx and |y| ≤ (d − z) ty
            let mut d: f32 = 0.0;
            for c in corners(lo, hi) {
                let r = sub(c, centre);
                let (x, y, z) = (dot(r, s), dot(r, u), dot(r, b));
                d = d.max(z + x.abs() / tx).max(z + y.abs() / ty).max(z + 0.1 * radius);
            }
            self.eye = add(centre, scale(b, d));
        } else {
            let mut half: f32 = 0.0;
            for c in corners(lo, hi) {
                let r = sub(c, centre);
                half = half.max(dot(r, u).abs()).max(dot(r, s).abs() / aspect);
            }
            self.ortho_height = 2.0 * half.max(1e-6 * radius) / FILL;
            // where a perspective camera would stand, so switching back keeps the framing
            self.eye = add(centre, scale(b, self.ortho_height / (2.0 * (DEFAULT_FOV_Y / 2.0).tan())));
        }
    }

    /// Switch between perspective (`fov_y` > 0) and orthographic (0), keeping the height seen at
    /// the target, so the picture keeps its framing.
    pub fn set_fov(&mut self, fov_y: f32) {
        let fov_y = if fov_y.is_finite() { fov_y.clamp(0.0, 3.0) } else { 0.0 };
        let o = sub(self.eye, self.target);
        let dist = length(o);
        let height = self.visible_height();
        if fov_y > 0.0 {
            let d = height / (2.0 * (fov_y / 2.0).tan());
            if dist > 0.0 && d.is_finite() && d > 0.0 {
                self.eye = add(self.target, scale(o, d / dist));
            }
        } else {
            self.ortho_height = height;
        }
        self.fov_y = fov_y;
    }

    /// Height of the view at the target's distance, m.
    pub fn visible_height(&self) -> f32 {
        if self.fov_y > 0.0 {
            2.0 * length(sub(self.eye, self.target)) * (self.fov_y / 2.0).tan()
        } else {
            self.ortho_height
        }
    }

    /// Right, up and back (from the target towards the eye) unit vectors of the view, square to
    /// each other. A degenerate camera (eye on the target, up along the view) gets sensible ones.
    pub fn basis(&self) -> ([f32; 3], [f32; 3], [f32; 3]) {
        let mut b = sub(self.eye, self.target);
        if length(b).is_nan() || length(b) <= 0.0 {
            b = [-1.0, 0.0, 0.0];
        }
        let b = normalize(b);
        let mut s = cross(self.up, b);
        let short = 1e-6 * length(self.up).max(1e-30);
        if length(s).is_nan() || length(s) <= short {
            // up runs along the view: take the axis least along it
            let a = if b[2].abs() < 0.9 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
            s = cross(a, b);
        }
        let s = normalize(s);
        (s, cross(b, s), b)
    }

    /// The ray through `ndc` (x to the right, y up, each −1 to 1 across the picture) of a picture
    /// of `aspect` (width / height): where it starts and its unit direction, for picking. A
    /// perspective ray starts at the eye; an orthographic one where the eye's plane crosses it.
    pub fn ray(&self, ndc: [f32; 2], aspect: f32) -> ([f32; 3], [f32; 3]) {
        let aspect = sane_aspect(aspect);
        let (s, u, b) = self.basis();
        if self.fov_y > 0.0 {
            let ty = (self.fov_y.min(3.0) / 2.0).tan();
            let d = add(scale(b, -1.0), add(scale(s, ndc[0] * ty * aspect), scale(u, ndc[1] * ty)));
            (self.eye, normalize(d))
        } else {
            let hh = if self.ortho_height > 0.0 { self.ortho_height / 2.0 } else { 0.5 };
            (add(self.eye, add(scale(s, ndc[0] * hh * aspect), scale(u, ndc[1] * hh))), scale(b, -1.0))
        }
    }

    /// World → view space (right-handed, looking down −z), column-major.
    pub fn view_matrix(&self) -> Mat4 {
        let (s, u, b) = self.basis();
        let e = self.eye;
        [[s[0], u[0], b[0], 0.0], [s[1], u[1], b[1], 0.0], [s[2], u[2], b[2], 0.0], [-dot(s, e), -dot(u, e), -dot(b, e), 1.0]]
    }

    /// View → clip space: wgpu convention, depth 0 (near) to 1 (far), column-major. `aspect` is
    /// width / height.
    pub fn projection(&self, aspect: f32, near: f32, far: f32) -> Mat4 {
        let aspect = sane_aspect(aspect);
        if self.fov_y > 0.0 {
            let near = if near > 0.0 { near } else { 1e-6 };
            let far = if far > near { far } else { near * 1e4 };
            let h = 1.0 / (self.fov_y.min(3.0) / 2.0).tan();
            let w = h / aspect;
            let r = far / (near - far);
            [[w, 0.0, 0.0, 0.0], [0.0, h, 0.0, 0.0], [0.0, 0.0, r, -1.0], [0.0, 0.0, r * near, 0.0]]
        } else {
            let far = if far > near { far } else { near + 1.0 };
            let hh = if self.ortho_height > 0.0 { self.ortho_height / 2.0 } else { 0.5 };
            let hw = hh * aspect;
            let r = 1.0 / (near - far);
            [[1.0 / hw, 0.0, 0.0, 0.0], [0.0, 1.0 / hh, 0.0, 0.0], [0.0, 0.0, r, 0.0], [0.0, 0.0, r * near, 1.0]]
        }
    }

    /// Near and far distances that hold `bounds`, with a little slack. Orthographic near may be
    /// negative (the eye may sit inside the box).
    pub fn near_far(&self, bounds: ([f32; 3], [f32; 3])) -> (f32, f32) {
        let (lo, hi) = sane_bounds(bounds);
        let (_, _, b) = self.basis();
        let (mut dmin, mut dmax) = (f32::INFINITY, f32::NEG_INFINITY);
        for c in corners(lo, hi) {
            let d = dot(sub(self.eye, c), b);
            dmin = dmin.min(d);
            dmax = dmax.max(d);
        }
        // a flat drawing seen face on (a section plane) has next to no depth: near and far a
        // hair apart drown its points' depths in round-off, which put some of them in front of
        // the near plane and clipped whole cells away. A thousandth of its size keeps them apart
        let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0f32, f32::max);
        let span = (dmax - dmin).max(1e-3 * size).max(1e-5 * (1.0 + dmax.abs()));
        let far = dmax + 0.01 * span;
        let near = dmin - 0.01 * span;
        if self.fov_y > 0.0 {
            (near.max(far * 1e-4), far)
        } else {
            (near, far)
        }
    }

    /// World → clip space for a picture of `aspect` (width / height), with near and far from
    /// `bounds` ([`Camera::near_far`]). Column-major, depth 0..1.
    pub fn view_proj(&self, aspect: f32, bounds: ([f32; 3], [f32; 3])) -> Mat4 {
        let (n, f) = self.near_far(bounds);
        mul(&self.projection(aspect, n, f), &self.view_matrix())
    }

    /// Turn about the target as a turntable: `yaw` about the up direction, `pitch` towards or
    /// away from it, radians. The scene turns the way a mouse dragged right (yaw > 0) or down
    /// (pitch > 0) would drag it, so Studio calls `orbit(dx * k, dy * k)` with screen pixels.
    /// The eye never tips past the up direction.
    pub fn orbit(&mut self, yaw: f32, pitch: f32) {
        if !(yaw.is_finite() && pitch.is_finite()) {
            return;
        }
        let up = if length(self.up) > 0.0 { normalize(self.up) } else { [0.0, 0.0, 1.0] };
        let o = sub(self.eye, self.target);
        let r = length(o);
        if r.is_nan() || r <= 0.0 {
            return;
        }
        // yaw > 0: the scene turns right, so the eye goes left round the up axis
        let o = rotate(o, up, -yaw);
        let along = dot(o, up);
        let mut h = sub(o, scale(up, along));
        if length(h).is_nan() || length(h) <= 1e-6 * r {
            // looking straight along up: the horizontal direction is the view's back vector
            // turned away from up
            let (_, u, _) = self.basis();
            h = scale(u, -along.signum());
        }
        let h = normalize(h);
        let elevation = (along / r).clamp(-1.0, 1.0).asin();
        let e = (elevation + pitch).clamp(-MAX_ELEVATION, MAX_ELEVATION);
        self.eye = add(self.target, add(scale(h, r * e.cos()), scale(up, r * e.sin())));
    }

    /// Zoom in by `factor` (2 = everything twice as big; below 1 zooms out): the eye moves
    /// towards the target, or the orthographic height shrinks.
    pub fn zoom(&mut self, factor: f32) {
        if !factor.is_finite() || factor <= 0.0 {
            return;
        }
        if self.fov_y > 0.0 {
            self.eye = add(self.target, scale(sub(self.eye, self.target), 1.0 / factor));
        } else {
            self.ortho_height /= factor;
        }
    }

    /// Slide the view: the scene moves `dx` right and `dy` down on the screen, as fractions of
    /// the height seen at the target; a mouse drag of (px, py) in a view h pixels tall is
    /// `pan(px / h, py / h)`.
    pub fn pan(&mut self, dx: f32, dy: f32) {
        if !(dx.is_finite() && dy.is_finite()) {
            return;
        }
        let (s, u, _) = self.basis();
        let h = self.visible_height();
        let delta = add(scale(s, -dx * h), scale(u, dy * h));
        self.eye = add(self.eye, delta);
        self.target = add(self.target, delta);
    }
}

/// Bounds made usable: finite, low ≤ high, and not a single point (a flat box is fine).
pub(crate) fn sane_bounds(bounds: ([f32; 3], [f32; 3])) -> ([f32; 3], [f32; 3]) {
    let (mut lo, mut hi) = bounds;
    if !lo.iter().chain(&hi).all(|x| x.is_finite()) || (0..3).any(|k| lo[k] > hi[k]) {
        return ([-0.5; 3], [0.5; 3]);
    }
    let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0f32, f32::max);
    if size <= 1e-12 * (1.0 + lo.iter().chain(&hi).fold(0.0f32, |m, x| m.max(x.abs()))) {
        let c = mid(lo, hi);
        let h = 0.5 * (1.0 + c.iter().fold(0.0f32, |m, x| m.max(x.abs())) * 1e-3);
        lo = c.map(|x| x - h);
        hi = c.map(|x| x + h);
    }
    (lo, hi)
}

fn sane_aspect(aspect: f32) -> f32 {
    if aspect.is_finite() && aspect > 0.0 {
        aspect
    } else {
        1.0
    }
}

pub(crate) fn corners(lo: [f32; 3], hi: [f32; 3]) -> [[f32; 3]; 8] {
    std::array::from_fn(|i| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }])
}

/// `a · b` for two column-major matrices.
pub fn mul(a: &Mat4, b: &Mat4) -> Mat4 {
    std::array::from_fn(|c| std::array::from_fn(|r| (0..4).map(|k| a[k][r] * b[c][k]).sum()))
}

/// `m · (p, 1)`: a point through a column-major matrix, giving homogeneous coordinates.
pub fn transform(m: &Mat4, p: [f32; 3]) -> [f32; 4] {
    std::array::from_fn(|r| m[0][r] * p[0] + m[1][r] * p[1] + m[2][r] * p[2] + m[3][r])
}

/// Rodrigues' rotation of `v` about the unit axis `k` by `angle` (right-handed).
fn rotate(v: [f32; 3], k: [f32; 3], angle: f32) -> [f32; 3] {
    let (sn, cs) = angle.sin_cos();
    let kxv = cross(k, v);
    let kv = dot(k, v);
    [0, 1, 2].map(|i| v[i] * cs + kxv[i] * sn + k[i] * kv * (1.0 - cs))
}

pub(crate) fn add(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn scale(a: [f32; 3], k: f32) -> [f32; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

pub(crate) fn dot(a: [f32; 3], b: [f32; 3]) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub(crate) fn length(a: [f32; 3]) -> f32 {
    dot(a, a).sqrt()
}

pub(crate) fn normalize(a: [f32; 3]) -> [f32; 3] {
    let l = length(a);
    if l > 0.0 {
        scale(a, 1.0 / l)
    } else {
        a
    }
}

fn mid(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])]
}

#[cfg(test)]
mod tests {
    use super::*;

    const PRESETS: [View; 7] = [View::Iso, View::Front, View::Back, View::Left, View::Right, View::Top, View::Bottom];

    fn ndc(m: &Mat4, p: [f32; 3]) -> [f32; 3] {
        let c = transform(m, p);
        [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
    }

    fn close(a: [f32; 3], b: [f32; 3], tol: f32) -> bool {
        (0..3).all(|k| (a[k] - b[k]).abs() <= tol)
    }

    #[test]
    fn fit_keeps_every_corner_inside_and_fills_the_picture() {
        let boxes =
            [([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]), ([0.0, -0.5, 0.0], [10.0, 0.5, 2.0]), ([-2.0, -3.0, 0.0], [5.0, 3.0, 0.0]), ([100.0, 200.0, -5.0], [100.2, 200.1, -4.9])];
        for view in PRESETS {
            for aspect in [0.5, 0.75, 1.0, 4.0 / 3.0, 16.0 / 9.0, 2.0] {
                for b in boxes {
                    // 0: perspective fit; 1: switched to orthographic (same framing at the target);
                    // 2: orthographic and framed again
                    for variant in 0..3 {
                        let mut cam = Camera::fit(&view, b, aspect);
                        if variant > 0 {
                            cam.set_fov(0.0);
                        }
                        if variant > 1 {
                            cam.frame(b, aspect);
                        }
                        let m = cam.view_proj(aspect, b);
                        let mut fill: f32 = 0.0;
                        for c in corners(b.0, b.1) {
                            let p = ndc(&m, c);
                            assert!(p[0].abs() <= 1.0 && p[1].abs() <= 1.0, "{view:?} aspect {aspect} box {b:?} variant {variant}: corner {c:?} at {p:?}");
                            assert!((0.0..=1.0).contains(&p[2]), "{view:?} depth {}", p[2]);
                            fill = fill.max(p[0].abs()).max(p[1].abs());
                        }
                        assert!(variant == 1 || fill > 0.85, "{view:?} aspect {aspect} box {b:?} variant {variant}: fills only {fill}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_ray_through_a_point_of_the_picture_passes_through_what_shows_there() {
        let b = ([-1.0, -0.5, 0.0], [3.0, 0.5, 1.0]);
        for view in [View::Iso, View::Top, View::Front] {
            for ortho in [false, true] {
                let aspect = 1.6;
                let mut cam = Camera::fit(&view, b, aspect);
                if ortho {
                    cam.set_fov(0.0);
                }
                let m = cam.view_proj(aspect, b);
                for p in [[0.0, 0.0, 0.5], [2.5, -0.4, 0.9], [-0.8, 0.3, 0.1]] {
                    let q = ndc(&m, p);
                    let (o, d) = cam.ray([q[0], q[1]], aspect);
                    assert!((length(d) - 1.0).abs() < 1e-5);
                    // p lies on the ray, ahead of where it starts (or beside the eye's plane)
                    let along = dot(sub(p, o), d);
                    let off = length(sub(sub(p, o), scale(d, along)));
                    assert!(off < 1e-4 * (1.0 + along.abs()), "{view:?} ortho {ortho}: {p:?} is {off} off the ray");
                    assert!(ortho || along > 0.0);
                }
            }
        }
    }

    #[test]
    fn presets_look_the_right_way() {
        let b = ([-1.0; 3], [1.0; 3]);
        // front: from −x, z up on the screen, −y to the right (x downstream, y to the left)
        let m = Camera::fit(&View::Front, b, 1.0).view_proj(1.0, b);
        assert!(ndc(&m, [0.0, 0.0, 1.0])[1] > 0.1 && ndc(&m, [0.0, -1.0, 0.0])[0] > 0.1);
        // top: x right, y up
        let m = Camera::fit(&View::Top, b, 1.0).view_proj(1.0, b);
        assert!(ndc(&m, [1.0, 0.0, 0.0])[0] > 0.1 && ndc(&m, [0.0, 1.0, 0.0])[1] > 0.1);
        // the nearer of two points has the smaller depth
        assert!(ndc(&m, [0.0, 0.0, 1.0])[2] < ndc(&m, [0.0, 0.0, -1.0])[2]);
        // iso: from front-left and above
        let c = Camera::fit(&View::Iso, b, 1.0);
        assert!(c.eye[0] < 0.0 && c.eye[1] > 0.0 && c.eye[2] > 0.0);
        // a custom view is taken as given
        let v = View::Custom { eye: [5.0, 1.0, 2.0], target: [0.0, 1.0, 0.0], up: [0.0, 0.0, 1.0] };
        let c = Camera::fit(&v, b, 1.0);
        assert_eq!((c.eye, c.target, c.up), ([5.0, 1.0, 2.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]));
    }

    #[test]
    fn matrices_follow_the_wgpu_convention() {
        let cam = Camera { eye: [0.0, 0.0, 10.0], target: [0.0; 3], up: [0.0, 1.0, 0.0], fov_y: DEFAULT_FOV_Y, ortho_height: 1.0 };
        let v = cam.view_matrix();
        let e = transform(&v, cam.eye);
        assert!(close([e[0], e[1], e[2]], [0.0; 3], 1e-5));
        let t = transform(&v, cam.target);
        assert!(close([t[0], t[1], t[2]], [0.0, 0.0, -10.0], 1e-5));
        let p = cam.projection(2.0, 1.0, 100.0);
        assert!(close(ndc(&p, [0.0, 0.0, -1.0]), [0.0, 0.0, 0.0], 1e-6));
        assert!(close(ndc(&p, [0.0, 0.0, -100.0]), [0.0, 0.0, 1.0], 1e-5));
        // the top edge of the view at distance 10 is at tan(15°) · 10
        let y = (DEFAULT_FOV_Y / 2.0).tan() * 10.0;
        assert!((ndc(&p, [0.0, y, -10.0])[1] - 1.0).abs() < 1e-5);
        assert!((ndc(&p, [2.0 * y, 0.0, -10.0])[0] - 1.0).abs() < 1e-5);
        let o = Camera { fov_y: 0.0, ortho_height: 4.0, ..cam }.projection(1.5, -1.0, 9.0);
        assert!(close(ndc(&o, [3.0, 2.0, 1.0]), [1.0, 1.0, 0.0], 1e-6));
        assert!(close(ndc(&o, [0.0, 0.0, -9.0]), [0.0, 0.0, 1.0], 1e-6));
        // up along the view still gives a usable matrix
        let odd = Camera { up: [0.0, 0.0, 1.0], ..cam };
        assert!(odd.view_matrix().iter().flatten().all(|x| x.is_finite()));
    }

    #[test]
    fn orbit_zoom_and_pan_move_the_camera_like_the_mouse() {
        let b = ([-1.0; 3], [1.0; 3]);
        let mut cam = Camera::fit(&View::Front, b, 1.0);
        let d0 = length(sub(cam.eye, cam.target));
        // a quarter turn right: the scene turns right, so the eye goes to the left side (+y)
        cam.orbit(std::f32::consts::FRAC_PI_2, 0.0);
        assert!(close(normalize(sub(cam.eye, cam.target)), [0.0, 1.0, 0.0], 1e-5), "{:?}", cam.eye);
        assert!((length(sub(cam.eye, cam.target)) - d0).abs() < 1e-4 * d0);
        // tipping down raises the eye but never past the top
        cam.orbit(0.0, 0.5);
        assert!(cam.eye[2] > 0.0);
        cam.orbit(0.0, 10.0);
        let dir = normalize(sub(cam.eye, cam.target));
        assert!(dir[2] < 1.0 && dir[2] > 0.99);
        assert!(cam.view_matrix().iter().flatten().all(|x| x.is_finite()));
        // zoom 2× halves the distance; orthographic halves the height
        let mut cam = Camera::fit(&View::Front, b, 1.0);
        cam.zoom(2.0);
        assert!((length(sub(cam.eye, cam.target)) - d0 / 2.0).abs() < 1e-4 * d0);
        cam.set_fov(0.0);
        let h = cam.ortho_height;
        cam.zoom(2.0);
        assert!((cam.ortho_height - h / 2.0).abs() < 1e-6 * h);
        // pan right by half the height: the target moves left on the screen (−s)
        let mut cam = Camera::fit(&View::Top, b, 1.0);
        let (s, u, _) = cam.basis();
        let (t0, h) = (cam.target, cam.visible_height());
        cam.pan(0.5, 0.25);
        let moved = sub(cam.target, t0);
        assert!((dot(moved, s) + 0.5 * h).abs() < 1e-4 && (dot(moved, u) - 0.25 * h).abs() < 1e-4);
        // the projection of a point that was at the centre is now right of and below the centre
        let m = cam.view_proj(1.0, b);
        let p = ndc(&m, t0);
        assert!(p[0] > 0.5 && p[1] < -0.2, "{p:?}");
        // switching projection keeps the height seen at the target
        let mut c = Camera::fit(&View::Iso, b, 1.0);
        let h = c.visible_height();
        c.set_fov(0.0);
        assert!((c.visible_height() - h).abs() < 1e-5 * h);
        c.set_fov(DEFAULT_FOV_Y / 2.0);
        assert!((c.visible_height() - h).abs() < 1e-4 * h);
    }

    #[test]
    fn bad_bounds_still_give_a_camera() {
        for b in [([0.0; 3], [0.0; 3]), ([f32::NAN; 3], [1.0; 3]), ([1.0; 3], [-1.0; 3])] {
            let c = Camera::fit(&View::Iso, b, 1.5);
            assert!(c.view_proj(1.5, b).iter().flatten().all(|x| x.is_finite()), "{b:?}");
        }
    }
}
