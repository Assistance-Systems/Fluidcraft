// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pictures of a [`Drawing`] without a GPU or a window: for the command layer (`scene.render`),
//! the MCP server (agents look at pictures), reports and image tests.
//!
//! A software rasteriser with a depth buffer. A triangle's colour comes from the scale position
//! interpolated at each pixel (perspective-correct) and banded there, so colour bands have sharp
//! edges; NaN draws [`colormap::NO_VALUE`] grey. Light is a headlight (Lambert, two-sided) plus
//! ambient; surfaces without normals are shaded flat. Lines are drawn after the opaque triangles
//! with a small depth bias, so lines on a surface show. Transparent surfaces are blended last,
//! their triangles sorted back to front. Colour bars, the axes, the title and the drawing's notes
//! are drawn over the picture at its final size. Work is split over rayon threads by bands of
//! rows.

use crate::camera::{self, Camera, Mat4};
use crate::colormap;
use crate::prim::{Drawing, LineSet, Primitive, TriSurface};
use fluidcraft_case::scene::View;
use rayon::prelude::*;

mod overlay;

/// Light every surface gets; a headlight (from the eye, along the view) adds `1 − AMBIENT` times
/// |normal · view|, so a face square to the camera shows exactly its colour-map colour. The GPU
/// renderer uses the same, so its pictures match these. This is the standard light; a scene can
/// set its own ([`Drawing::light`]).
pub const AMBIENT: f32 = fluidcraft_case::scene::Lighting::STANDARD.ambient;
/// Entries in each colour map's lookup table.
const LUT_SIZE: usize = 1024;
/// Rows of pixels one thread rasterises together.
const BAND: usize = 16;
/// Sub-pixel steps per pixel for triangle edges (8 bits, as GPUs use).
const SUB: i64 = 256;
/// Triangles reaching further than this outside the view (in half-widths) are clipped first, so
/// fixed-point edge sums stay small.
const GUARD: f32 = 8.0;
/// Lines are drawn this share of their distance nearer the camera than they are, so lines lying
/// on a surface win the depth test (orthographic: this share of the depth range).
const LINE_BIAS: f32 = 0.004;
/// Triangles per unit of parallel work in the set-up pass.
const JOB: usize = 8192;
/// Largest picture side, pixels.
const MAX_SIDE: u32 = 8192;
/// Most pixels drawn before averaging down; supersampling is reduced to stay under it.
const MAX_WORK_PIXELS: u64 = 1 << 26;

/// How to make a picture.
#[derive(Clone, Debug, PartialEq)]
pub struct RenderOptions {
    pub width: u32,
    pub height: u32,
    /// Red, green, blue, opacity of the background, 0..255.
    pub background: [u8; 4],
    /// A colour bar for each of the drawing's scales, stacked at the right.
    pub colour_bars: bool,
    /// The x (red), y (green), z (blue) axes in the bottom-left corner.
    pub axes: bool,
    /// Text at the top.
    pub title: Option<String>,
    /// Pixels per point: line widths, text and colour bars grow with it (2 for a high-DPI picture).
    pub scale_factor: f32,
    /// Render this many times larger and average down, for smooth edges: 1 (off), 2 or 3.
    pub supersample: u32,
    /// A background with no colour (the picture's opacity is 0 where nothing is drawn), whatever
    /// the background says: a PNG that lays over any other picture.
    pub transparent: bool,
}

impl Default for RenderOptions {
    fn default() -> Self {
        RenderOptions {
            width: 1280,
            height: 720,
            background: [255, 255, 255, 255],
            colour_bars: true,
            axes: true,
            title: None,
            scale_factor: 1.0,
            supersample: 2,
            transparent: false,
        }
    }
}

impl RenderOptions {
    /// Width / height of the part of the picture the scene is drawn in (beside the colour bars,
    /// under the title, above the notes): the aspect to give [`Camera::fit`].
    pub fn scene_aspect(&self, d: &Drawing) -> f32 {
        let [x0, y0, x1, y1] = overlay::layout(d, self).scene;
        (x1 - x0) as f32 / (y1 - y0) as f32
    }
}

/// An RGBA picture, 8 bits a channel, rows from the top.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    pub width: u32,
    pub height: u32,
    /// `width * height * 4` bytes: red, green, blue, opacity.
    pub rgba: Vec<u8>,
}

impl Image {
    /// A picture of one colour.
    pub fn new(width: u32, height: u32, fill: [u8; 4]) -> Image {
        Image { width, height, rgba: fill.repeat(width as usize * height as usize) }
    }

    /// The pixel at column `x`, row `y` (from the top).
    pub fn pixel(&self, x: u32, y: u32) -> [u8; 4] {
        let i = (y as usize * self.width as usize + x as usize) * 4;
        [self.rgba[i], self.rgba[i + 1], self.rgba[i + 2], self.rgba[i + 3]]
    }

    /// The picture as a PNG file (RGBA, 8 bits).
    pub fn to_png(&self) -> Vec<u8> {
        let mut out = Vec::new();
        let mut enc = png::Encoder::new(&mut out, self.width, self.height);
        enc.set_color(png::ColorType::Rgba);
        enc.set_depth(png::BitDepth::Eight);
        enc.set_compression(png::Compression::Fast);
        // writing to memory fails only on a size mismatch, which `Image` rules out
        let mut w = enc.write_header().expect("PNG header");
        w.write_image_data(&self.rgba).expect("PNG data");
        w.finish().expect("PNG end");
        out
    }
}

/// A picture of `d` seen by `cam`. The camera's aspect is that of the scene part of the picture
/// ([`RenderOptions::scene_aspect`]); [`render_view`] frames a view preset for you.
pub fn render(d: &Drawing, cam: &Camera, opts: &RenderOptions) -> Image {
    // the scene's own background, when it has one
    let own;
    let opts = if d.background.is_some() || opts.transparent {
        let bg = d.background_or(opts.background);
        own = RenderOptions { background: if opts.transparent { [bg[0], bg[1], bg[2], 0] } else { bg }, ..opts.clone() };
        &own
    } else {
        opts
    };
    let lay = overlay::layout(d, opts);
    let mut ss = opts.supersample.clamp(1, 3);
    while ss > 1 && lay.width as u64 * lay.height as u64 * (ss * ss) as u64 > MAX_WORK_PIXELS {
        ss -= 1;
    }
    let (w, h) = (lay.width as usize * ss as usize, lay.height as usize * ss as usize);
    let bounds = bounds_of(d);
    let [x0, y0, x1, y1] = lay.scene.map(|v| v * ss);
    let aspect = (x1 - x0) as f32 / (y1 - y0) as f32;
    let (near, far) = cam.near_far(bounds);
    let proj = cam.projection(aspect, near, far);
    let ctx = Ctx::new(d, cam, camera::mul(&proj, &cam.view_matrix()), proj, [x0, y0, x1, y1], lay.ui * ss as f32);
    let mut frame = Frame { w, h, colour: vec![opts.background; w * h], depth: vec![f32::INFINITY; w * h] };
    ctx.rasterise(d, &mut frame);
    let mut img = frame.downsample(ss as usize);
    overlay::draw(&mut img, d, cam, opts, &lay);
    img
}

/// A picture of `d` from a view preset, framed so the drawing fills the scene part.
pub fn render_view(d: &Drawing, view: &View, opts: &RenderOptions) -> Image {
    render(d, &view_camera(d, view, opts), opts)
}

/// The camera [`render_view`] sees `d` with: the view preset framed so the drawing fills the
/// scene part of the picture, or the body in it when that is tiny ([`Drawing::focus`]).
pub fn view_camera(d: &Drawing, view: &View, opts: &RenderOptions) -> Camera {
    Camera::fit(view, d.focus.unwrap_or_else(|| bounds_of(d)), opts.scene_aspect(d))
}

/// The part of the picture `opts` makes of `d` that the scene is drawn in (beside the colour
/// bars, under the title, above the notes): x0, y0, x1, y1 in pixels, ends exclusive.
pub fn scene_area(d: &Drawing, opts: &RenderOptions) -> [u32; 4] {
    overlay::layout(d, opts).scene
}

/// The ray through the point `at` (pixels from the top-left corner, as a mouse gives them; the
/// middle of pixel (i, j) is (i + 0.5, j + 0.5)) of the picture [`render`] makes of `d` with `cam`
/// and `opts`: where it starts and its unit direction, to pick what the picture shows there
/// ([`crate::pick`]). None outside the part of the picture the scene is drawn in (on a colour
/// bar, the title or the notes).
pub fn pixel_ray(d: &Drawing, cam: &Camera, opts: &RenderOptions, at: [f32; 2]) -> Option<([f32; 3], [f32; 3])> {
    let [x0, y0, x1, y1] = overlay::layout(d, opts).scene.map(|v| v as f32);
    if x1 <= x0 || y1 <= y0 || !(x0..=x1).contains(&at[0]) || !(y0..=y1).contains(&at[1]) {
        return None;
    }
    let ndc = [2.0 * (at[0] - x0) / (x1 - x0) - 1.0, 1.0 - 2.0 * (at[1] - y0) / (y1 - y0)];
    let (o, dir) = cam.ray(ndc, (x1 - x0) / (y1 - y0));
    if cam.fov_y > 0.0 {
        return Some((o, dir));
    }
    // an orthographic eye may sit inside the drawing: start behind all of it
    let (lo, hi) = camera::sane_bounds(bounds_of(d));
    let centre = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
    let back = camera::length(camera::sub(o, centre)) + camera::length(camera::sub(hi, lo));
    Some((camera::sub(o, camera::scale(dir, back)), dir))
}

/// Where the point `p` shows in the picture [`render`] makes of `d` with `cam` and `opts`, pixels
/// from its top-left corner; None behind the eye. It may lie outside the scene's part.
pub fn pixel_of(d: &Drawing, cam: &Camera, opts: &RenderOptions, p: [f32; 3]) -> Option<[f32; 2]> {
    let [x0, y0, x1, y1] = overlay::layout(d, opts).scene.map(|v| v as f32);
    let (near, far) = cam.near_far(bounds_of(d));
    let m = camera::mul(&cam.projection((x1 - x0) / (y1 - y0).max(1.0), near, far), &cam.view_matrix());
    let c = camera::transform(&m, p);
    if c[3].is_nan() || c[3] <= 0.0 {
        return None;
    }
    let (x, y) = (c[0] / c[3], c[1] / c[3]);
    Some([x0 + (x + 1.0) * 0.5 * (x1 - x0), y0 + (1.0 - y) * 0.5 * (y1 - y0)])
}

/// Only what goes over a scene (colour bars, title, the scene's text) on a see-through picture,
/// with a soft light panel behind the colour bars and the title so they read over any picture;
/// and the scene's part of the picture (x0, y0, x1, y1, pixels). For laying over pictures made
/// elsewhere, such as a Blender render ([`Image::over`]). The axes and notes are left out.
pub fn overlay_only(d: &Drawing, cam: &Camera, opts: &RenderOptions) -> (Image, [u32; 4]) {
    let clear = [255, 255, 255, 0];
    let opts = RenderOptions { background: clear, axes: false, ..opts.clone() };
    let d = Drawing { scales: d.scales.clone(), annotations: d.annotations.clone(), live: d.live.clone(), ..Drawing::default() };
    let lay = overlay::layout(&d, &opts);
    let mut img = Image::new(lay.width, lay.height, clear);
    let [x0, y0, x1, _] = lay.scene;
    let panel = |img: &mut Image, xa: u32, ya: u32, xb: u32, yb: u32| {
        for y in ya..yb.min(img.height) {
            for x in xa..xb.min(img.width) {
                let i = (y as usize * img.width as usize + x as usize) * 4;
                img.rgba[i..i + 4].copy_from_slice(&[255, 255, 255, 200]);
            }
        }
    };
    if x1 < lay.width {
        panel(&mut img, x1, 0, lay.width, lay.height);
    }
    if y0 > 0 {
        panel(&mut img, x0, 0, x1, y0);
    }
    overlay::draw(&mut img, &d, cam, &opts, &lay);
    (img, lay.scene)
}

impl Image {
    /// Read a PNG file's picture (any colour type and depth, made 8-bit RGBA).
    pub fn from_png(bytes: &[u8]) -> Result<Image, String> {
        let mut dec = png::Decoder::new(std::io::Cursor::new(bytes));
        dec.set_transformations(png::Transformations::normalize_to_color8());
        let mut r = dec.read_info().map_err(|e| format!("not a PNG picture: {e}"))?;
        let mut buf = vec![0; r.output_buffer_size().ok_or("PNG picture too large")?];
        let info = r.next_frame(&mut buf).map_err(|e| format!("broken PNG picture: {e}"))?;
        let (w, h) = (info.width, info.height);
        let n = w as usize * h as usize;
        let px = &buf[..info.buffer_size()];
        let rgba: Vec<u8> = match info.color_type {
            png::ColorType::Rgba => px.to_vec(),
            png::ColorType::Rgb => px.as_chunks::<3>().0.iter().flat_map(|c| [c[0], c[1], c[2], 255]).collect(),
            png::ColorType::GrayscaleAlpha => px.as_chunks::<2>().0.iter().flat_map(|c| [c[0], c[0], c[0], c[1]]).collect(),
            png::ColorType::Grayscale => px.iter().flat_map(|g| [*g, *g, *g, 255]).collect(),
            png::ColorType::Indexed => return Err("indexed PNG pictures are not read".into()),
        };
        if rgba.len() != n * 4 {
            return Err("PNG picture of an unexpected size".into());
        }
        Ok(Image { width: w, height: h, rgba })
    }

    /// Lay `top` over this picture (both the same size; `top`'s opacity says how much shows).
    pub fn over(&mut self, top: &Image) {
        if top.width != self.width || top.height != self.height {
            return;
        }
        for (d, t) in self.rgba.as_chunks_mut::<4>().0.iter_mut().zip(top.rgba.as_chunks::<4>().0) {
            if t[3] == 0 {
                continue;
            }
            blend_into(d, [t[0] as f32, t[1] as f32, t[2] as f32], t[3] as f32 / 255.0);
        }
    }
}

/// The drawing's bounds, or those of its vertices when it has none.
fn bounds_of(d: &Drawing) -> ([f32; 3], [f32; 3]) {
    if let Some(b) = d.bounds {
        return b;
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
    if lo[0] <= hi[0] {
        (lo, hi)
    } else {
        ([-0.5; 3], [0.5; 3])
    }
}

/// The work picture: colours and depths, `w` × `h`, rows from the top.
struct Frame {
    w: usize,
    h: usize,
    colour: Vec<[u8; 4]>,
    depth: Vec<f32>,
}

impl Frame {
    /// Average `ss` × `ss` blocks (weighted by opacity) into the final picture.
    fn downsample(self, ss: usize) -> Image {
        let (w, h) = (self.w / ss, self.h / ss);
        if ss == 1 {
            return Image { width: w as u32, height: h as u32, rgba: self.colour.into_iter().flatten().collect() };
        }
        let mut rgba = vec![0u8; w * h * 4];
        rgba.par_chunks_mut(w * 4).enumerate().for_each(|(y, row)| {
            for x in 0..w {
                let mut acc = [0.0f32; 4];
                for sy in 0..ss {
                    for sx in 0..ss {
                        let c = self.colour[(y * ss + sy) * self.w + x * ss + sx];
                        let a = c[3] as f32;
                        acc[0] += c[0] as f32 * a;
                        acc[1] += c[1] as f32 * a;
                        acc[2] += c[2] as f32 * a;
                        acc[3] += a;
                    }
                }
                let o = &mut row[x * 4..x * 4 + 4];
                if acc[3] > 0.0 {
                    for k in 0..3 {
                        o[k] = (acc[k] / acc[3]).round() as u8;
                    }
                }
                o[3] = (acc[3] / (ss * ss) as f32).round() as u8;
            }
        });
        Image { width: w as u32, height: h as u32, rgba }
    }
}

/// How a primitive's pixels are coloured.
struct Paint {
    /// The scale whose colours it takes, or None for one colour.
    lut: Option<usize>,
    levels: u32,
    /// 0..255.
    rgb: [f32; 3],
    /// 0..1.
    alpha: f32,
}

/// A vertex in clip space and, when it is in front of the camera and near the view, on the
/// screen.
#[derive(Clone, Copy, Default)]
struct Vert {
    clip: [f32; 4],
    /// Fixed point, [`SUB`] steps per pixel.
    sx: i32,
    sy: i32,
    z: f32,
    /// 1 / w, for perspective-correct values.
    iw: f32,
    /// Headlight intensity from the vertex normal (when the surface has normals).
    light: f32,
    inside: bool,
}

/// A vertex being clipped.
#[derive(Clone, Copy)]
struct ClipVert {
    c: [f32; 4],
    t: f32,
    light: f32,
}

/// A triangle ready to rasterise.
#[derive(Clone, Copy)]
struct Tri {
    x: [i32; 3],
    y: [i32; 3],
    z: [f32; 3],
    iw: [f32; 3],
    /// Scale positions (NaN = no value); unused for one colour.
    t: [f32; 3],
    light: [f32; 3],
    /// Pixels covered at most: x0, y0, x1, y1 (end exclusive), inside the scene.
    bbox: [i32; 4],
    paint: u32,
}

/// A line segment ready to rasterise, in work pixels.
#[derive(Clone, Copy)]
struct Seg {
    a: [f32; 2],
    d: [f32; 2],
    inv_len2: f32,
    za: f32,
    zb: f32,
    iwa: f32,
    iwb: f32,
    ta: f32,
    tb: f32,
    half_width: f32,
    bbox: [i32; 4],
    paint: u32,
    /// Which polyline of its line set.
    strip: u32,
}

/// Triangles or segments with, for each band of rows, the ones that reach it (in drawing order).
struct Batch<T> {
    items: Vec<T>,
    bands: Vec<Vec<u32>>,
}

impl<T> Batch<T> {
    fn new(items: Vec<T>, bbox: impl Fn(&T) -> [i32; 4], nbands: usize) -> Batch<T> {
        let mut bands = vec![Vec::new(); nbands];
        for (i, it) in items.iter().enumerate() {
            let b = bbox(it);
            let (first, last) = (b[1] as usize / BAND, (b[3] as usize - 1) / BAND);
            for band in &mut bands[first..=last.min(nbands - 1)] {
                band.push(i as u32);
            }
        }
        Batch { items, bands }
    }
}

/// Everything the passes share.
struct Ctx {
    m: Mat4,
    proj: Mat4,
    perspective: bool,
    /// Towards the eye: the headlight's direction.
    back: [f32; 3],
    /// Light every surface gets (the scene's ambient share); the headlight adds the rest.
    ambient: f32,
    /// Scene viewport in work pixels: x0, y0, x1, y1.
    vp: [i32; 4],
    /// Work pixels per point (scale factor × supersampling).
    ui: f32,
    /// Colour lookup tables by scale (empty for unused scales), 0..255.
    luts: Vec<Vec<[f32; 3]>>,
    /// By primitive.
    paints: Vec<Option<Paint>>,
}

impl Ctx {
    fn new(d: &Drawing, cam: &Camera, m: Mat4, proj: Mat4, vp: [u32; 4], ui: f32) -> Ctx {
        let paints: Vec<Option<Paint>> = d
            .primitives
            .iter()
            .map(|p| {
                let (n, values, scale, color) = match p {
                    Primitive::Triangles(t) => (t.positions.len(), &t.values, t.scale, t.color),
                    Primitive::Lines(l) => (l.positions.len(), &l.values, l.scale, l.color),
                };
                let alpha = color[3].clamp(0.0, 1.0);
                // fully transparent primitives are not drawn
                (alpha > 0.0).then(|| {
                    let lut = scale.filter(|&s| s < d.scales.len() && !values.is_empty() && values.len() == n);
                    Paint { lut, levels: lut.map_or(0, |s| d.scales[s].levels), rgb: [0, 1, 2].map(|k| color[k].clamp(0.0, 1.0) * 255.0), alpha }
                })
            })
            .collect();
        let mut luts = vec![Vec::new(); d.scales.len()];
        for s in paints.iter().flatten().filter_map(|p| p.lut) {
            if luts[s].is_empty() {
                luts[s] = colormap::lut(&d.scales[s].map, LUT_SIZE).iter().map(|c| [c[0] as f32, c[1] as f32, c[2] as f32]).collect();
            }
        }
        let (_, _, back) = cam.basis();
        Ctx { m, proj, perspective: cam.fov_y > 0.0, back, ambient: d.light().ambient, vp: vp.map(|v| v as i32), ui, luts, paints }
    }

    /// Draw every primitive into `frame`: opaque triangles, then lines, then transparent
    /// triangles back to front.
    fn rasterise(&self, d: &Drawing, frame: &mut Frame) {
        let nbands = frame.h.div_ceil(BAND);
        // vertices of every visible surface, transformed once
        let verts: Vec<Vec<Vert>> = d
            .primitives
            .par_iter()
            .zip(&self.paints)
            .map(|(p, paint)| match (p, paint) {
                (Primitive::Triangles(s), Some(_)) => self.vertices(s),
                _ => Vec::new(),
            })
            .collect();
        // set up triangles in jobs of a few thousand, keeping the drawing order
        let mut jobs = Vec::new();
        for (pi, p) in d.primitives.iter().enumerate() {
            if let (Primitive::Triangles(s), Some(_)) = (p, &self.paints[pi]) {
                let n = s.indices.len() / 3;
                jobs.extend((0..n).step_by(JOB).map(|a| (pi, a, (a + JOB).min(n))));
            }
        }
        let set_up: Vec<(bool, Vec<Tri>)> = jobs
            .par_iter()
            .map(|&(pi, a, b)| {
                let Primitive::Triangles(s) = &d.primitives[pi] else { unreachable!() };
                let mut out = Vec::with_capacity(b - a);
                for k in a..b {
                    self.triangle(s, &verts[pi], k, pi as u32, &mut out);
                }
                (self.paints[pi].as_ref().is_some_and(|p| p.alpha < 1.0), out)
            })
            .collect();
        let bbox = |t: &Tri| t.bbox;
        let mut opaque = Vec::new();
        let mut clear = Vec::new();
        for (transparent, tris) in set_up {
            if transparent {
                clear.extend(tris);
            } else {
                opaque.push(tris);
            }
        }
        let opaque: Vec<Batch<Tri>> = opaque.into_par_iter().map(|t| Batch::new(t, bbox, nbands)).collect();
        // transparent triangles from far to near (ties in drawing order)
        let mut keyed: Vec<(f32, u32)> = clear.iter().enumerate().map(|(i, t)| (t.z[0] + t.z[1] + t.z[2], i as u32)).collect();
        keyed.par_sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let clear = Batch::new(keyed.iter().map(|&(_, i)| clear[i as usize]).collect(), bbox, nbands);
        let lines: Vec<Batch<Seg>> = d
            .primitives
            .par_iter()
            .enumerate()
            .filter_map(|(pi, p)| match (p, &self.paints[pi]) {
                (Primitive::Lines(l), Some(_)) => Some(Batch::new(self.segments(l, pi as u32), |s: &Seg| s.bbox, nbands)),
                _ => None,
            })
            .collect();
        let w = frame.w;
        frame.colour.par_chunks_mut(w * BAND).zip(frame.depth.par_chunks_mut(w * BAND)).enumerate().for_each(|(b, (colour, depth))| {
            let mut band = Band { y0: (b * BAND) as i32, y1: (b * BAND) as i32 + (colour.len() / w) as i32, w, colour, depth };
            for batch in &opaque {
                for &i in &batch.bands[b] {
                    self.fill(&batch.items[i as usize], &mut band, false);
                }
            }
            // lines, a polyline at a time (see `stroke`)
            let mut reached = Vec::new();
            let mut touched = Vec::new();
            for batch in lines.iter().filter(|l| !l.bands[b].is_empty()) {
                if reached.is_empty() {
                    reached = vec![0.0f32; band.colour.len()];
                }
                let mut strip = u32::MAX;
                for &i in &batch.bands[b] {
                    let s = &batch.items[i as usize];
                    if s.strip != strip {
                        touched.drain(..).for_each(|t: u32| reached[t as usize] = 0.0);
                        strip = s.strip;
                    }
                    self.stroke(s, &mut band, &mut reached, &mut touched);
                }
                touched.drain(..).for_each(|t: u32| reached[t as usize] = 0.0);
            }
            for &i in &clear.bands[b] {
                self.fill(&clear.items[i as usize], &mut band, true);
            }
        });
    }

    /// Clip-space and screen positions of a surface's vertices, and their headlight intensity.
    fn vertices(&self, s: &TriSurface) -> Vec<Vert> {
        let normals = (s.normals.len() == s.positions.len()).then_some(&s.normals);
        s.positions
            .par_iter()
            .enumerate()
            .with_min_len(4096)
            .map(|(i, p)| {
                let mut v = self.vertex(camera::transform(&self.m, *p));
                if let Some(n) = normals {
                    v.light = self.ambient + (1.0 - self.ambient) * camera::dot(camera::normalize(n[i]), self.back).abs().min(1.0);
                }
                v
            })
            .collect()
    }

    /// A clip-space position on the screen. `inside` says it is in front of the near plane and
    /// inside the guard band, so triangles of such vertices need no clipping; clipped vertices
    /// (on a plane, give or take rounding) get their screen position too.
    fn vertex(&self, c: [f32; 4]) -> Vert {
        let finite = c.iter().all(|x| x.is_finite());
        let inside = finite && c[2] >= 0.0 && c[3] > 0.0 && c[0].abs() <= GUARD * c[3] && c[1].abs() <= GUARD * c[3];
        let mut v = Vert { clip: c, inside, light: 1.0, ..Vert::default() };
        if finite && c[3] > 0.0 {
            let iw = 1.0 / c[3];
            let (x, y) = self.to_screen(c[0] * iw, c[1] * iw);
            v.sx = (x * SUB as f32).round() as i32;
            v.sy = (y * SUB as f32).round() as i32;
            v.z = c[2] * iw;
            v.iw = iw;
        }
        v
    }

    /// Normalised device x, y → work pixels.
    fn to_screen(&self, x: f32, y: f32) -> (f32, f32) {
        let [x0, y0, x1, y1] = self.vp.map(|v| v as f32);
        (x0 + (x + 1.0) * 0.5 * (x1 - x0), y0 + (1.0 - y) * 0.5 * (y1 - y0))
    }

    /// Set up triangle `k` of `s`: clip it if it crosses the near plane or the guard band.
    fn triangle(&self, s: &TriSurface, verts: &[Vert], k: usize, paint: u32, out: &mut Vec<Tri>) {
        let ix = [s.indices[3 * k] as usize, s.indices[3 * k + 1] as usize, s.indices[3 * k + 2] as usize];
        if ix.iter().any(|&i| i >= verts.len()) {
            return;
        }
        let v = ix.map(|i| verts[i]);
        let by_value = self.paints[paint as usize].as_ref().is_some_and(|p| p.lut.is_some());
        let t = if by_value { ix.map(|i| s.values[i]) } else { [0.0; 3] };
        let light = if s.normals.len() == s.positions.len() {
            v.map(|v| v.light)
        } else {
            let p = ix.map(|i| s.positions[i]);
            let n = camera::normalize(camera::cross(camera::sub(p[1], p[0]), camera::sub(p[2], p[0])));
            [self.ambient + (1.0 - self.ambient) * camera::dot(n, self.back).abs().min(1.0); 3]
        };
        if v.iter().all(|v| v.inside) {
            self.emit([v[0].sx, v[1].sx, v[2].sx], [v[0].sy, v[1].sy, v[2].sy], v.map(|v| v.z), v.map(|v| v.iw), t, light, paint, out);
            return;
        }
        if v.iter().any(|v| !v.clip.iter().all(|x| x.is_finite())) {
            return;
        }
        let mut poly: Vec<ClipVert> = (0..3).map(|j| ClipVert { c: v[j].clip, t: t[j], light: light[j] }).collect();
        for plane in 0..5 {
            poly = clip(&poly, plane);
            if poly.len() < 3 {
                return;
            }
        }
        let sv: Vec<Vert> = poly.iter().map(|p| self.vertex(p.c)).collect();
        if sv.iter().any(|v| v.iw.is_nan() || v.iw <= 0.0) {
            return;
        }
        for j in 1..poly.len() - 1 {
            let q = [0, j, j + 1];
            self.emit(q.map(|i| sv[i].sx), q.map(|i| sv[i].sy), q.map(|i| sv[i].z), q.map(|i| sv[i].iw), q.map(|i| poly[i].t), q.map(|i| poly[i].light), paint, out);
        }
    }

    /// Orient a screen triangle, find the pixels it may cover and keep it if it covers any.
    #[allow(clippy::too_many_arguments)]
    fn emit(&self, mut x: [i32; 3], mut y: [i32; 3], mut z: [f32; 3], mut iw: [f32; 3], mut t: [f32; 3], mut light: [f32; 3], paint: u32, out: &mut Vec<Tri>) {
        let area = (x[1] as i64 - x[0] as i64) * (y[2] as i64 - y[0] as i64) - (y[1] as i64 - y[0] as i64) * (x[2] as i64 - x[0] as i64);
        if area == 0 {
            return;
        }
        if area < 0 {
            x.swap(1, 2);
            y.swap(1, 2);
            z.swap(1, 2);
            iw.swap(1, 2);
            t.swap(1, 2);
            light.swap(1, 2);
        }
        // pixel centres sit at half steps: the first pixel whose centre is at or after the low edge
        let half = SUB / 2;
        let first = |lo: i32| (lo as i64 - half).div_euclid(SUB) + i64::from((lo as i64 - half).rem_euclid(SUB) != 0);
        let last = |hi: i32| (hi as i64 - half).div_euclid(SUB) + 1;
        let bx0 = first(*x.iter().min().unwrap_or(&0)).max(self.vp[0] as i64);
        let by0 = first(*y.iter().min().unwrap_or(&0)).max(self.vp[1] as i64);
        let bx1 = last(*x.iter().max().unwrap_or(&0)).min(self.vp[2] as i64);
        let by1 = last(*y.iter().max().unwrap_or(&0)).min(self.vp[3] as i64);
        if bx0 >= bx1 || by0 >= by1 {
            return;
        }
        out.push(Tri { x, y, z, iw, t, light, bbox: [bx0 as i32, by0 as i32, bx1 as i32, by1 as i32], paint });
    }

    /// Clip-space segments of a line set, clipped to the near plane and the guard band, on the
    /// screen with their biased depths.
    fn segments(&self, l: &LineSet, paint: u32) -> Vec<Seg> {
        let p = &l.positions;
        let by_value = self.paints[paint as usize].as_ref().is_some_and(|p| p.lut.is_some());
        let half_width = (0.5 * if l.width > 0.0 && l.width.is_finite() { l.width } else { 1.0 } * self.ui).clamp(0.5, 200.0);
        let mut out = Vec::new();
        let n = p.len();
        let strips: Vec<(usize, usize)> = if l.strips.len() >= 2 { l.strips.windows(2).map(|w| (w[0] as usize, (w[1] as usize).min(n))).collect() } else { vec![(0, n)] };
        for (strip, (a, b)) in strips.into_iter().enumerate() {
            for i in a..b.saturating_sub(1) {
                let ta = if by_value { l.values[i] } else { 0.0 };
                let tb = if by_value { l.values[i + 1] } else { 0.0 };
                let ca = ClipVert { c: camera::transform(&self.m, p[i]), t: ta, light: 1.0 };
                let cb = ClipVert { c: camera::transform(&self.m, p[i + 1]), t: tb, light: 1.0 };
                if let Some(s) = self.segment(ca, cb, half_width, paint, strip as u32) {
                    out.push(s);
                }
            }
        }
        out
    }

    fn segment(&self, mut a: ClipVert, mut b: ClipVert, half_width: f32, paint: u32, strip: u32) -> Option<Seg> {
        if !a.c.iter().chain(&b.c).all(|x| x.is_finite()) {
            return None;
        }
        for plane in 0..5 {
            let (da, db) = (plane_distance(&a.c, plane), plane_distance(&b.c, plane));
            if da < 0.0 && db < 0.0 {
                return None;
            }
            if da < 0.0 {
                a = lerp_clip(&a, &b, da / (da - db));
            } else if db < 0.0 {
                b = lerp_clip(&b, &a, db / (db - da));
            }
        }
        let (va, vb) = (self.vertex(a.c), self.vertex(b.c));
        if va.iw.is_nan() || vb.iw.is_nan() || va.iw <= 0.0 || vb.iw <= 0.0 {
            return None;
        }
        let pa = [va.sx as f32 / SUB as f32, va.sy as f32 / SUB as f32];
        let pb = [vb.sx as f32 / SUB as f32, vb.sy as f32 / SUB as f32];
        let d = [pb[0] - pa[0], pb[1] - pa[1]];
        let len2 = d[0] * d[0] + d[1] * d[1];
        let r = half_width + 1.0;
        let bbox = [
            ((pa[0].min(pb[0]) - r).floor() as i32).max(self.vp[0]),
            ((pa[1].min(pb[1]) - r).floor() as i32).max(self.vp[1]),
            ((pa[0].max(pb[0]) + r).ceil() as i32).min(self.vp[2]),
            ((pa[1].max(pb[1]) + r).ceil() as i32).min(self.vp[3]),
        ];
        if bbox[0] >= bbox[2] || bbox[1] >= bbox[3] {
            return None;
        }
        Some(Seg {
            a: pa,
            d,
            inv_len2: if len2 > 0.0 { 1.0 / len2 } else { 0.0 },
            za: self.biased_depth(&va),
            zb: self.biased_depth(&vb),
            iwa: va.iw,
            iwb: vb.iw,
            ta: a.t,
            tb: b.t,
            half_width,
            bbox,
            paint,
            strip,
        })
    }

    /// The depth of a line vertex moved a little towards the camera.
    fn biased_depth(&self, v: &Vert) -> f32 {
        if self.perspective {
            // z = -P22 + P32 / w for a view-space distance w
            let w = 1.0 / v.iw * (1.0 - LINE_BIAS);
            -self.proj[2][2] + self.proj[3][2] / w
        } else {
            v.z - LINE_BIAS
        }
    }

    /// The colour of a scale position on paint `p` (banded, NaN grey), 0..255.
    fn scale_colour(&self, p: &Paint, lut: usize, t: f32) -> [f32; 3] {
        if t.is_nan() {
            return colormap::NO_VALUE.map(|c| c as f32);
        }
        let t = colormap::banded(t.clamp(0.0, 1.0), p.levels);
        self.luts[lut][((t * (LUT_SIZE - 1) as f32 + 0.5) as usize).min(LUT_SIZE - 1)]
    }

    /// Rasterise a triangle into a band: depth-tested, writing depth, or blended over what is
    /// there without writing depth (`blend`). A blended triangle shows where it is as near as what
    /// is there, so a see-through tint over a surface (a highlight) shows on it.
    fn fill(&self, tri: &Tri, band: &mut Band, blend: bool) {
        let Some(paint) = &self.paints[tri.paint as usize] else { return };
        let (y0, y1) = (tri.bbox[1].max(band.y0), tri.bbox[3].min(band.y1));
        if y0 >= y1 {
            return;
        }
        let (x, y) = (tri.x.map(|v| v as i64), tri.y.map(|v| v as i64));
        // edge j runs between the two vertices other than j; e_j ≥ 0 inside; edges that are not
        // top or left need e_j > 0 (one is taken off them), so shared edges are filled once
        let edge = |a: usize, b: usize| {
            let (dx, dy) = (x[b] - x[a], y[b] - y[a]);
            let top_left = dy < 0 || (dy == 0 && dx > 0);
            (-dy, dx, a, if top_left { 0 } else { -1 })
        };
        let edges = [edge(1, 2), edge(2, 0), edge(0, 1)];
        // what is taken off is no part of a point's weights: they would add up to less than one,
        // by as much as the triangle is small, and with the near plane close to the eye that
        // brought what lies metres behind a surface out in front of it
        let off = edges.map(|(_, _, _, bias)| bias);
        let area = ((x[1] - x[0]) * (y[2] - y[0]) - (y[1] - y[0]) * (x[2] - x[0])) as f32;
        let inv_area = 1.0 / area;
        let px0 = tri.bbox[0] as i64 * SUB + SUB / 2;
        let lut = paint.lut;
        let nan = lut.is_some() && tri.t.iter().any(|t| t.is_nan());
        for py in y0..y1 {
            let sy = py as i64 * SUB + SUB / 2;
            let mut e = edges.map(|(a, b, v, bias)| a * (px0 - x[v]) + b * (sy - y[v]) + bias);
            let step = edges.map(|(a, _, _, _)| a * SUB);
            let row = (py - band.y0) as usize * band.w;
            for px in tri.bbox[0]..tri.bbox[2] {
                if (e[0] | e[1] | e[2]) >= 0 {
                    let l = [0, 1, 2].map(|j| (e[j] - off[j]) as f32 * inv_area);
                    let z = l[0] * tri.z[0] + l[1] * tri.z[1] + l[2] * tri.z[2];
                    let i = row + px as usize;
                    if z < band.depth[i] || (blend && z == band.depth[i]) {
                        // perspective-correct weights
                        let q = [l[0] * tri.iw[0], l[1] * tri.iw[1], l[2] * tri.iw[2]];
                        let s = 1.0 / (q[0] + q[1] + q[2]);
                        let q = q.map(|v| v * s);
                        let light = q[0] * tri.light[0] + q[1] * tri.light[1] + q[2] * tri.light[2];
                        let base = match lut {
                            None => paint.rgb,
                            Some(lut) if !nan => self.scale_colour(paint, lut, q[0] * tri.t[0] + q[1] * tri.t[1] + q[2] * tri.t[2]),
                            Some(lut) => self.scale_colour(paint, lut, nan_mix(tri.t, q)),
                        };
                        let rgb = base.map(|c| c * light);
                        if blend {
                            blend_into(&mut band.colour[i], rgb, paint.alpha);
                        } else {
                            band.depth[i] = z;
                            band.colour[i] = [rgb[0].round() as u8, rgb[1].round() as u8, rgb[2].round() as u8, 255];
                        }
                    }
                }
                e[0] += step[0];
                e[1] += step[1];
                e[2] += step[2];
            }
        }
    }

    /// Rasterise a line segment into a band: a capsule `half_width` round the segment with a
    /// soft edge, depth-tested; it writes depth where it covers most of a pixel. `reached` holds
    /// the opacity the segment's polyline has given each pixel so far (`touched` lists those
    /// pixels): a polyline of many short segments takes each pixel up to its largest coverage
    /// once, rather than blending its soft edge again for every segment.
    fn stroke(&self, s: &Seg, band: &mut Band, reached: &mut [f32], touched: &mut Vec<u32>) {
        let Some(paint) = &self.paints[s.paint as usize] else { return };
        let (y0, y1) = (s.bbox[1].max(band.y0), s.bbox[3].min(band.y1));
        for py in y0..y1 {
            let row = (py - band.y0) as usize * band.w;
            let cy = py as f32 + 0.5 - s.a[1];
            for px in s.bbox[0]..s.bbox[2] {
                let cx = px as f32 + 0.5 - s.a[0];
                let f = ((cx * s.d[0] + cy * s.d[1]) * s.inv_len2).clamp(0.0, 1.0);
                let (ex, ey) = (cx - f * s.d[0], cy - f * s.d[1]);
                let cover = (s.half_width + 0.5 - (ex * ex + ey * ey).sqrt()).min(1.0);
                if cover <= 0.0 {
                    continue;
                }
                let i = row + px as usize;
                let a = cover * paint.alpha;
                let before = reached[i];
                if a <= before {
                    continue;
                }
                let z = s.za + f * (s.zb - s.za);
                // a pixel the polyline reached already passed the depth test then
                if before == 0.0 && z > band.depth[i] {
                    continue;
                }
                let rgb = match paint.lut {
                    None => paint.rgb,
                    Some(lut) => {
                        let (qa, qb) = ((1.0 - f) * s.iwa, f * s.iwb);
                        let t =
                            if s.ta.is_nan() || s.tb.is_nan() { nan_mix([s.ta, s.tb, 0.0], [qa / (qa + qb), qb / (qa + qb), 0.0]) } else { (qa * s.ta + qb * s.tb) / (qa + qb) };
                        self.scale_colour(paint, lut, t)
                    }
                };
                // what takes the pixel from opacity `before` to `a`
                let step = (a - before) / (1.0 - before);
                if step >= 1.0 {
                    band.colour[i] = [rgb[0].round() as u8, rgb[1].round() as u8, rgb[2].round() as u8, 255];
                } else {
                    blend_into(&mut band.colour[i], rgb, step);
                }
                if before == 0.0 {
                    touched.push(i as u32);
                }
                reached[i] = a;
                if cover >= 0.5 && paint.alpha >= 1.0 {
                    band.depth[i] = band.depth[i].min(z);
                }
            }
        }
    }
}

/// Rows `y0..y1` of the work picture, `w` wide.
struct Band<'a> {
    y0: i32,
    y1: i32,
    w: usize,
    colour: &'a mut [[u8; 4]],
    depth: &'a mut [f32],
}

/// A scale position where some vertices have no value: no value where they weigh half or more,
/// else the others' weighted mean.
fn nan_mix(t: [f32; 3], q: [f32; 3]) -> f32 {
    let (mut sum, mut weight) = (0.0, 0.0);
    for k in 0..3 {
        if !t[k].is_nan() {
            sum += q[k] * t[k];
            weight += q[k];
        }
    }
    if weight > 0.5 {
        sum / weight
    } else {
        f32::NAN
    }
}

/// Paint `rgb` (0..255) over a pixel with opacity `a`.
fn blend_into(dst: &mut [u8; 4], rgb: [f32; 3], a: f32) {
    let da = dst[3] as f32 / 255.0;
    let out_a = a + da * (1.0 - a);
    if out_a <= 0.0 {
        return;
    }
    for k in 0..3 {
        dst[k] = ((rgb[k] * a + dst[k] as f32 * da * (1.0 - a)) / out_a).round().clamp(0.0, 255.0) as u8;
    }
    dst[3] = (out_a * 255.0).round() as u8;
}

/// Signed distance of a clip-space point from clipping plane `k` (≥ 0 inside): the near plane,
/// then the four sides of the guard band.
fn plane_distance(c: &[f32; 4], k: usize) -> f32 {
    match k {
        0 => c[2],
        1 => GUARD * c[3] - c[0],
        2 => GUARD * c[3] + c[0],
        3 => GUARD * c[3] - c[1],
        _ => GUARD * c[3] + c[1],
    }
}

fn lerp_clip(a: &ClipVert, b: &ClipVert, f: f32) -> ClipVert {
    ClipVert { c: std::array::from_fn(|k| a.c[k] + f * (b.c[k] - a.c[k])), t: a.t + f * (b.t - a.t), light: a.light + f * (b.light - a.light) }
}

/// Sutherland–Hodgman: the part of a convex polygon inside plane `k`.
fn clip(poly: &[ClipVert], k: usize) -> Vec<ClipVert> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for i in 0..poly.len() {
        let (a, b) = (&poly[i], &poly[(i + 1) % poly.len()]);
        let (da, db) = (plane_distance(&a.c, k), plane_distance(&b.c, k));
        if da >= 0.0 {
            out.push(*a);
        }
        if (da >= 0.0) != (db >= 0.0) {
            out.push(lerp_clip(a, b, da / (da - db)));
        }
    }
    out
}

#[cfg(test)]
mod tests;
